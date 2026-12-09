"""Calibration of the epoch score by a quantile regression forest.

The DR4 per-transit errors are used as published. For each star, the forest finds the certified APOGEE singles
that share its properties (FEATURES). The star's p is the share of them whose z is at least as large. It is
calibrated against singles the forest was not fitted on (cross-conformal, Vovk 2015)::

    The reference is split into K_FOLDS folds. A forest fitted on K - 1 folds gives a tail probability u for
    the left-out fold (its calibration scores) and for every star to be scored. Then
    p = (1 + sum over folds of #{calibration u <= the star's u from that fold's forest}) / (n_reference + 1).

Each forest is quantile_forest.RandomForestQuantileRegressor (Meinshausen 2006) with every training single kept
in its leaves (max_samples_leaf=None). TailScorer computes its quantile_ranks(kind="strict") faster.

rel is the star's median per-transit error over the median of all epoch stars in its BP-RP 0.1 x G_RVS 0.25
cell. The cell medians are stored with the forests.
"""
from concurrent.futures import ThreadPoolExecutor

import os

import numpy as np
import polars as pl

FEATURES = ("bp_rp", "mg", "external_apparent_grvs", "n_transits", "bit9_fraction", "time_span")
# rel is left out of FEATURES. p_single conditions on it instead.
N_TREES = 200
MIN_LEAF = 500
MAX_FEATURES = 0.5
K_FOLDS = 3
THREADS = os.cpu_count() or 8
THRESHOLD_ROWS = 2_000_000  # stars per slice in flag_threshold_z. Cached leaves take ~9.6 GB at 200 trees x 3 folds.
CHUNK = 1_000_000           # stars per tree-lookup batch
ROWS = 2_000_000            # stars per slice in ForestCalibration.p
GPU_CHUNK = 250_000         # stars per GPU searchsorted batch (trees x chunk int32 queries)
CELL_BP_RP, CELL_GRVS = 0.1, 0.25
FLAG_LEVEL = 0.005


def _device():
    """torch device for the tree-key searches, or None for the CPU path. PAIRED2_DEVICE=cpu, mps or cuda
    overrides. The default is mps or cuda if available. Keys, ranks and counts are integers on the device,
    so results are bit-identical to the CPU path."""
    want = os.environ.get("PAIRED2_DEVICE", "auto").lower()
    if want == "cpu":
        return None
    try:
        import torch
    except ImportError:
        if want != "auto":
            raise
        return None
    if want in ("mps", "cuda"):
        return torch.device(want)
    if torch.backends.mps.is_available():
        return torch.device("mps")
    if torch.cuda.is_available():
        return torch.device("cuda")
    return None


DEVICE = _device()


def _cells():
    return [(pl.col("bp_rp") / CELL_BP_RP).floor().cast(pl.Int64).alias("_cb"),
            (pl.col("external_apparent_grvs") / CELL_GRVS).floor().cast(pl.Int64).alias("_gb")]


def cell_medians(frame):
    """Median per-transit error in each BP-RP 0.1 x G_RVS 0.25 cell.

    Parameters
    ----------
    frame : polars.DataFrame or polars.LazyFrame
        Stars with bp_rp, external_apparent_grvs and sigma.

    Returns
    -------
    polars.DataFrame
        Cell keys and sigma_cell.
    """
    lf = frame.lazy() if isinstance(frame, pl.DataFrame) else frame
    return (lf.filter(pl.col("sigma").is_finite()).select(*_cells(), "sigma")
              .group_by("_cb", "_gb").agg(sigma_cell=pl.col("sigma").median())
              .collect(engine="streaming"))


def with_rel(frame, medians):
    """Add rel, the star's sigma over the median sigma of its cell.

    Parameters
    ----------
    frame : polars.DataFrame
        Stars with bp_rp, external_apparent_grvs and sigma.
    medians : polars.DataFrame
        Output of `cell_medians`.

    Returns
    -------
    polars.DataFrame
    """
    return (frame.with_columns(*_cells()).join(medians, on=["_cb", "_gb"], how="left")
                 .with_columns(rel=pl.col("sigma") / pl.col("sigma_cell"))
                 .drop("_cb", "_gb", "sigma_cell"))


def _matrix(frame, features=FEATURES):
    """Feature matrix and the mask of rows with every feature and z finite."""
    x = frame.select([pl.col(c).cast(pl.Float64) for c in features]).to_numpy()
    z = frame["z"].cast(pl.Float64).to_numpy()
    ok = np.isfinite(x).all(axis=1) & np.isfinite(z)
    return x, z, ok


def fit_forest(x, z, seed=0, n_jobs=THREADS):
    """Fit one quantile regression forest of z at the module settings.

    Parameters
    ----------
    x : numpy.ndarray
        Feature matrix.
    z : numpy.ndarray
        Scores.
    seed : int
    n_jobs : int

    Returns
    -------
    quantile_forest.RandomForestQuantileRegressor
    """
    from quantile_forest import RandomForestQuantileRegressor
    return RandomForestQuantileRegressor(
        n_estimators=N_TREES, min_samples_leaf=MIN_LEAF, max_samples_leaf=None, max_features=MAX_FEATURES,
        n_jobs=n_jobs, random_state=seed).fit(x, z)


class TailScorer:
    """Tail probability 1 - quantile_ranks(x, z, kind="strict") of a fitted forest, pooled over trees.

    Computed from the forest's leaf store. ``forest_.y_train_indices`` holds one-based indices into the sorted
    training z, so an index is also its value's rank. For each tree the keys leaf * n + rank are sorted once, and
    a star's count of stored values below its z is one searchsorted.

    Parameters
    ----------
    model : quantile_forest.RandomForestQuantileRegressor
    """

    def __init__(self, model):
        fo = model.forest_
        self.model = model
        self.ys = np.asarray(fo.y_train)[0]
        n = self.n = self.ys.size
        toff, loff = np.asarray(fo.tree_offsets), np.asarray(fo.leaf_offsets)
        idx = np.asarray(fo.y_train_indices)[0].astype(np.int64)
        nodes = loff.shape[1] - 1
        self.keys, self.starts = [], []
        for k in range(len(model.estimators_)):
            seg = idx[toff[k]:toff[k + 1]]
            leaf = np.repeat(np.arange(nodes), np.diff(loff[k]))
            ok = seg > 0
            keys = np.sort(leaf[ok] * n + (seg[ok] - 1))
            self.keys.append(keys)
            self.starts.append(np.searchsorted(keys, np.arange(nodes + 1, dtype=np.int64) * n))

    def prepare(self, x):
        """Cache the part of the computation that does not depend on z.

        Parameters
        ----------
        x : numpy.ndarray
            Feature matrix.

        Returns
        -------
        tuple
            Key base leaf * n per tree, and leaf start and leaf size summed over trees. Input to `score_prepared`.
        """
        leaves = self.model.apply(x).astype(np.int64).T.copy()
        start_sum = np.zeros(leaves.shape[1], np.int64)
        size_sum = np.zeros(leaves.shape[1], np.int64)
        for k, s in enumerate(self.starts):
            lo = s[leaves[k]]
            start_sum += lo
            size_sum += s[leaves[k] + 1] - lo
        leaves *= self.n
        if DEVICE is not None:                  # keys < nodes * n fit in int32
            import torch
            if leaves.max(initial=0) + self.n >= 2**31:
                raise OverflowError("tree keys exceed int32; run with PAIRED2_DEVICE=cpu")
            leaves = torch.from_numpy(leaves.astype(np.int32)).to(DEVICE)
        return leaves, start_sum, size_sum

    def effective_reference_stars(self, x, batch=1000):
        """Kish effective number of training singles behind each row's tail probability.

        With m_i the occurrences of training star i across the row's leaves, ESS = (sum m_i)^2 / sum m_i^2.

        Parameters
        ----------
        x : numpy.ndarray
            Feature matrix.
        batch : int
            Rows per batch.

        Returns
        -------
        numpy.ndarray
        """
        out = np.empty(len(x))
        n = self.n
        for i in range(0, len(x), batch):
            leaves = self.model.apply(x[i:i + batch]).astype(np.int64)        # rows x trees
            b = len(leaves)
            flat = []
            for k, s in enumerate(self.starts):
                lv = leaves[:, k]
                lo, ln = s[lv], s[lv + 1] - s[lv]
                rows = np.repeat(np.arange(b), ln)
                pos = np.repeat(lo - np.concatenate(([0], np.cumsum(ln)[:-1])), ln) + np.arange(ln.sum())
                flat.append(rows * n + (self.keys[k][pos] - np.repeat(lv, ln) * n))
            m = np.bincount(np.concatenate(flat), minlength=b * n).reshape(b, n).astype(np.float64)
            out[i:i + b] = m.sum(1) ** 2 / (m ** 2).sum(1)
        return out

    def _device_keys(self):
        if getattr(self, "_keys_dev", None) is None:
            import torch
            self._keys_dev = torch.from_numpy(np.stack(self.keys).astype(np.int32)).to(DEVICE)
        return self._keys_dev

    def score_prepared(self, prepared, z, pool):
        """Tail probabilities for z from the output of `prepare`.

        Parameters
        ----------
        prepared : tuple
            Output of `prepare`.
        z : numpy.ndarray
        pool : concurrent.futures.ThreadPoolExecutor

        Returns
        -------
        numpy.ndarray
        """
        base, start_sum, size_sum = prepared
        c = np.searchsorted(self.ys, z, side="left")      # float64 ranks on the CPU, as in __call__
        if DEVICE is None:
            total = np.sum(list(pool.map(lambda k: np.searchsorted(self.keys[k], base[k] + c), range(len(base)))),
                           axis=0)
        else:
            import torch
            keys, cg = self._device_keys(), torch.from_numpy(c.astype(np.int32)).to(DEVICE)
            total = np.empty(len(c), np.int64)
            for i in range(0, len(c), GPU_CHUNK):
                q = base[:, i:i + GPU_CHUNK] + cg[None, i:i + GPU_CHUNK]
                total[i:i + GPU_CHUNK] = (torch.searchsorted(keys, q, out_int32=True)
                                          .sum(0, dtype=torch.int64).cpu().numpy())
        below = total - start_sum
        return 1.0 - below / np.maximum(size_sum, 1)

    def __call__(self, x, z, threads=THREADS):
        """Tail probabilities for rows x with scores z.

        Parameters
        ----------
        x : numpy.ndarray
            Feature matrix.
        z : numpy.ndarray
        threads : int

        Returns
        -------
        numpy.ndarray
        """
        out = np.empty(len(z))
        with ThreadPoolExecutor(threads) as pool:
            for i in range(0, len(z), CHUNK):
                leaves = self.model.apply(x[i:i + CHUNK]).astype(np.int64)
                c = np.searchsorted(self.ys, z[i:i + CHUNK], side="left")

                def one(k):
                    lv, s = leaves[:, k], self.starts[k]
                    lo = s[lv]
                    return np.searchsorted(self.keys[k], lv * self.n + c) - lo, s[lv + 1] - lo

                res = list(pool.map(one, range(leaves.shape[1])))
                below = np.sum([r[0] for r in res], axis=0)
                size = np.sum([r[1] for r in res], axis=0)
                out[i:i + CHUNK] = 1.0 - below / np.maximum(size, 1)
        return out


class ForestCalibration:
    """Cross-conformal forest calibration.

    Parameters
    ----------
    models : list
        One forest per fold.
    cal_scores : list of numpy.ndarray
        Tail probabilities of each fold's left-out singles.
    medians : polars.DataFrame
        Cell medians for rel (`cell_medians`).
    n_reference : int
        Number of reference singles.
    features : sequence of str
        Forest properties.
    """
    def __init__(self, models, cal_scores, medians, n_reference, features=FEATURES):
        self.models, self.cal_scores, self.medians = models, cal_scores, medians
        self.n_reference = n_reference
        self.features = tuple(features)
        self._scorers = None

    @property
    def scorers(self):
        """One `TailScorer` per fold forest, built on first use."""
        if self._scorers is None:
            self._scorers = [TailScorer(m) for m in self.models]
        return self._scorers

    @classmethod
    def build(cls, ref, medians, seed=0, verbose=False, features=FEATURES):
        """Fit the calibration on certified singles.

        Parameters
        ----------
        ref : polars.DataFrame
            Certified APOGEE singles without environment astrometry, with z and the inputs of the features (sigma,
            not rel). Sorted by source_id before the folds are made.
        medians : polars.DataFrame
            Cell medians (`cell_medians`).
        seed : int
        verbose : bool
        features : sequence of str

        Returns
        -------
        ForestCalibration
        """
        x, z, ok = _matrix(with_rel(ref.sort("source_id"), medians), features)
        x, z = x[ok], z[ok]
        fold = np.random.default_rng(seed).integers(0, K_FOLDS, len(z))
        models, cal = [], []
        for k in range(K_FOLDS):
            m = fit_forest(x[fold != k], z[fold != k], seed=seed + k)
            cal.append(np.sort(TailScorer(m)(x[fold == k], z[fold == k])))
            models.append(m)
            if verbose:
                print(f"forest {k + 1}/{K_FOLDS}: fitted on {np.sum(fold != k)}, "
                      f"calibrated on {np.sum(fold == k)}", flush=True)
        return cls(models, cal, medians, int(len(z)), features)

    def p(self, frame, rows=ROWS, progress=None):
        """Cross-conformal p for each row.

        Parameters
        ----------
        frame : polars.DataFrame
            Stars with z and the inputs of the features.
        rows : int
            Stars per slice.
        progress : tqdm.tqdm, optional
            Advanced by one per star.

        Returns
        -------
        numpy.ndarray
            p. NaN where a feature or z is missing.
        """
        out = np.full(frame.height, np.nan)
        for i in range(0, frame.height, rows):
            x, z, ok = _matrix(with_rel(frame.slice(i, rows).select(self._need()), self.medians), self.features)
            counts = np.zeros(ok.sum())
            if DEVICE is None:
                for scorer, cal in zip(self.scorers, self.cal_scores):
                    counts += np.searchsorted(cal, scorer(x[ok], z[ok]), side="right")
            else:                               # same integers as __call__, searches on the device
                with ThreadPoolExecutor(THREADS) as pool:
                    for scorer, cal in zip(self.scorers, self.cal_scores):
                        u = scorer.score_prepared(scorer.prepare(x[ok]), z[ok], pool)
                        counts += np.searchsorted(cal, u, side="right")
            p = np.full(len(z), np.nan)
            p[ok] = (1.0 + counts) / (self.n_reference + 1.0)
            out[i:i + len(z)] = p
            if progress is not None:
                progress.update(len(z))
        return out

    def effective_reference_stars(self, frame):
        """Effective number of reference singles behind each row, averaged over the fold forests.

        Parameters
        ----------
        frame : polars.DataFrame

        Returns
        -------
        numpy.ndarray
            NaN where a feature is missing.
        """
        x, _, ok = _matrix(with_rel(frame.select(self._need()), self.medians), self.features)
        ok = np.isfinite(x).all(axis=1)
        out = np.full(len(x), np.nan)
        with ThreadPoolExecutor(len(self.scorers)) as pool:
            ess = list(pool.map(lambda sc: sc.effective_reference_stars(x[ok]), self.scorers))
        out[ok] = np.mean(ess, axis=0)
        return out

    def _need(self):
        return [c for c in self.features if c != "rel"] + ["sigma", "z"]

    def _p_xz(self, x, z):
        counts = np.zeros(len(z))
        for scorer, cal in zip(self.scorers, self.cal_scores):
            counts += np.searchsorted(cal, scorer(x, z), side="right")
        return (1.0 + counts) / (self.n_reference + 1.0)

    def flag_threshold_z(self, frame, level=FLAG_LEVEL, lo=-20.0, hi=500.0, iters=40, rows=None, progress=None):
        """Smallest z with p < level for each row's properties, by bisection.

        Parameters
        ----------
        frame : polars.DataFrame
        level : float
        lo, hi : float
            Search range in z.
        iters : int
            Bisection steps. The accuracy is (hi - lo) / 2**iters.
        rows : int, optional
            Stars per slice.
        progress : tqdm.tqdm, optional
            Advanced by one per star per forest evaluation.

        Returns
        -------
        numpy.ndarray
            inf if no z up to hi has p < level. NaN where a feature is missing.
        """
        rows = rows or THRESHOLD_ROWS
        if frame.height > rows:
            return np.concatenate([self.flag_threshold_z(frame.slice(i, rows), level, lo, hi, iters, rows, progress)
                                   for i in range(0, frame.height, rows)])
        x, _, _ = _matrix(with_rel(frame.select(self._need()), self.medians), self.features)
        ok = np.isfinite(x).all(axis=1)
        out = np.full(len(x), np.nan)
        xo = x[ok]
        a, b = np.full(len(xo), lo), np.full(len(xo), hi)
        with ThreadPoolExecutor(THREADS) as pool:
            prepared = [scorer.prepare(xo) for scorer in self.scorers]   # leaves do not depend on z

            def p_of(zz):
                counts = np.zeros(len(zz))
                for scorer, prep, cal in zip(self.scorers, prepared, self.cal_scores):
                    counts += np.searchsorted(cal, scorer.score_prepared(prep, zz, pool), side="right")
                return (1.0 + counts) / (self.n_reference + 1.0)
            never = p_of(b) >= level
            if progress is not None:
                progress.update(len(x))
            for _ in range(iters):
                mid = 0.5 * (a + b)
                flagged = p_of(mid) < level
                if progress is not None:
                    progress.update(len(x))
                b = np.where(flagged, mid, b)
                a = np.where(flagged, a, mid)
        out[ok] = np.where(never, np.inf, b)
        return out

    def save(self, path):
        """Write the calibration with joblib.

        Parameters
        ----------
        path : path
        """
        import joblib
        joblib.dump(dict(models=self.models, cal_scores=self.cal_scores,
                         medians=self.medians.to_dict(as_series=False), n_reference=self.n_reference,
                         features=list(self.features)), path)

    @classmethod
    def load(cls, path):
        """Read a calibration written by `save`.

        Parameters
        ----------
        path : path

        Returns
        -------
        ForestCalibration
        """
        import joblib
        d = joblib.load(path)
        for m in d["models"]:
            m.n_jobs = THREADS
        return cls(d["models"], d["cal_scores"], pl.DataFrame(d["medians"]), d["n_reference"],
                   d.get("features", FEATURES))


def held_out_check(ref, medians, seed=42, level=FLAG_LEVEL, features=FEATURES):
    """Flag rate of held-out certified singles.

    Fits on a random half of the certified singles (source_id order, given seed) and scores the other half's
    APOGEE stars. Stars with environment astrometry (column env) are removed from both halves.

    Parameters
    ----------
    ref : polars.DataFrame
        Certified singles with is_a, env, z and the inputs of the features.
    medians : polars.DataFrame
    seed : int
    level : float
    features : sequence of str

    Returns
    -------
    dict
        Pooled rate, flags and expected counts by G_RVS bin, by quarter of reported error within G_RVS bins and by
        transit-count quartile, and chi^2 over the G_RVS x error-quarter grid.
    """
    ref = ref.sort("source_id")
    half = pl.Series(np.random.default_rng(seed).random(ref.height) < 0.5)
    keep = ~pl.col("env").fill_null(False) if "env" in ref.columns else pl.lit(True)
    train = ref.filter(half).filter(keep & pl.col("is_a"))
    test = ref.filter(~half).filter(keep & pl.col("is_a"))
    fc = ForestCalibration.build(train, medians, features=features)
    t = with_rel(test, medians).with_columns(p=pl.Series(fc.p(test)))
    t = t.filter(pl.col("p").is_finite()).with_columns(f=pl.col("p") < level)
    g = pl.col("external_apparent_grvs").floor().clip(6, 13).alias("g")

    def table(by):
        r = t.group_by(by).agg(n=pl.len(), k=pl.col("f").sum()).with_columns(e=pl.col("n") * level).sort("g")
        return r

    by_g = table(g)
    eq = (t.with_columns(g).with_columns(
              rq=((pl.col("sigma").rank("ordinal").over("g") - 1) * 4 // pl.len().over("g")).cast(pl.Int64))
            .group_by("g", "rq").agg(n=pl.len(), k=pl.col("f").sum()).with_columns(e=pl.col("n") * level)
            .sort("g", "rq"))
    eq9 = eq.filter(pl.col("g").is_between(9, 13))
    chi = float((((eq9["k"] - eq9["e"]) ** 2) / eq9["e"]).sum())
    edges = np.quantile(t["n_transits"].to_numpy(), [0.25, 0.5, 0.75])
    tq = (t.with_columns(tq=pl.Series(np.digitize(t["n_transits"].to_numpy(), edges)))
           .group_by("tq").agg(n=pl.len(), k=pl.col("f").sum()).with_columns(e=pl.col("n") * level).sort("tq"))
    return dict(level=level, n_train=train.height, n_test=test.height, calibrated_fraction=t.height / test.height,
                flagged=int(t["f"].sum()), expected=float(level * t.height), pooled=float(t["f"].mean()),
                chi2_grvs9_13_x_error_quarter=chi, cells_grvs9_13_x_error_quarter=eq9.height,
                by_grvs=by_g.to_dicts(), by_grvs_error_quarter=eq.to_dicts(),
                transit_quartile_edges=edges.tolist(), by_transit_quartile=tq.to_dicts())
