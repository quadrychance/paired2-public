"""Per-star completeness. Gives the distribution of p_single for a star with a companion, through the same
chain as the catalogue. Used for the likelihood and for population models.

For a target star and an orbit (P, K, e, omega, phase):

1. Take the target's own DR4 transit times and per-transit errors (usable transits, see
   epoch_score.usable_transits).
2. Noise. Take the normalised residuals (v - vbar_w) / sigma of a matched certified single (NoiseLibrary) and
   scale them by the target's errors.
3. Add the companion's reflex RV (mock.rv_curve).
4. Response. Multiply the target's errors by a factor drawn from real DR4 SB1-type binaries in the same
   (period, K) cell (Response).
5. Score. Epoch z with 1/sigma^2 weights and the catalogue's transit drop (work/epoch_scores.json), then the
   catalogue forest p_raw, then p_single = F0(p_raw | rel, G_RVS, BP-RP).

Orbits are given as K. Callers convert mass ratio and separation with their own primary masses.
"""
import json
from dataclasses import dataclass

import numpy as np
import polars as pl

from . import epoch_score, forest, io, mock, pipeline

MIN_TRANSITS = 3
P_EDGES = np.array([0, 2, 5, 10, 30, 100, 300, 1000, np.inf])
K_EDGES = np.array([0, 3, 10, 20, 40, 80, np.inf])
EPOCH_BATCH = 60


# transits
def load_transits(data, ids):
    """Usable transits of the given stars.

    Parameters
    ----------
    data : path
        Data directory.
    ids : array_like of int
        DR4 source_ids.

    Returns
    -------
    polars.DataFrame
        source_id, obs_time_rv, radial_velocity, radial_velocity_error, sorted by source_id and time.
    """
    files = io.raw_files("epoch", data)
    cols = ["source_id", "obs_time_rv", "radial_velocity", "radial_velocity_error", "rv_invalid_reason"]
    idf = pl.DataFrame({"source_id": np.asarray(ids, np.int64)}).lazy()
    parts = [epoch_score.usable_transits(io.scan("epoch", columns=cols, data=data, files=files[i:i + EPOCH_BATCH]))
             .join(idf, on="source_id", how="semi").select(cols[:4]).collect(engine="streaming")
             for i in range(0, len(files), EPOCH_BATCH)]
    return pl.concat(parts).sort("source_id", "obs_time_rv")


def ragged(ep, ids, cols):
    """Columns of a long table as flat arrays with per-star offsets.

    Parameters
    ----------
    ep : polars.DataFrame
    ids : array_like of int
        Stars, in output order. Stars without rows get length 0.
    cols : sequence of str

    Returns
    -------
    flat : dict of numpy.ndarray
    off : numpy.ndarray
        Offsets, length len(ids) + 1.
    """
    g = (ep.group_by("source_id", maintain_order=True).agg([pl.col(c) for c in cols]))
    g = pl.DataFrame({"source_id": np.asarray(ids, np.int64)}).join(g, on="source_id", how="left")
    n = g[cols[0]].list.len().fill_null(0).to_numpy().astype(np.int64)
    off = np.concatenate([[0], np.cumsum(n)])
    flat = {c: g[c].explode().drop_nulls().to_numpy().astype(float) for c in cols}
    return flat, off


def padded_from_ragged(flat, off, rows, m=None):
    """Selected rows of ragged columns as NaN-padded 2-d arrays.

    Parameters
    ----------
    flat : dict of numpy.ndarray
    off : numpy.ndarray
    rows : numpy.ndarray of int
    m : int, optional
        Width. Default the longest selected row.

    Returns
    -------
    arrays : dict of numpy.ndarray
    mask : numpy.ndarray of bool
        True for real entries.
    """
    n = off[rows + 1] - off[rows]
    m = int(n.max()) if m is None else m
    out = {}
    idx = off[rows][:, None] + np.arange(m)[None, :]
    mask = np.arange(m)[None, :] < n[:, None]
    for c, a in flat.items():
        out[c] = np.where(mask, a[np.minimum(idx, len(a) - 1)], np.nan)
    return out, mask


# score
def epoch_settings(data):
    """Settings the catalogue epoch scores were made with, from work/epoch_scores.json.

    Parameters
    ----------
    data : path

    Returns
    -------
    dict
        drop_worst, min_transits, outlier_flag.

    Raises
    ------
    FileNotFoundError
        If epoch_scores has not written the file.
    NotImplementedError
        If the scores dropped flagged outlier transits. Injections do not reproduce that.
    """
    p = io.work_path("epoch_scores.json", data)
    if not p.exists():
        raise FileNotFoundError(f"{p} missing. Rerun the epoch_scores stage.")
    s = json.loads(p.read_text())
    if s["outlier_flag"] != "none":
        raise NotImplementedError("injections for epoch scores made with --outlier-flag")
    return s


def score(v, w, mask, drop_worst=1):
    """Epoch score z for each row, as in the catalogue.

    Parameters
    ----------
    v : numpy.ndarray
        RVs, one row per star, NaN padded.
    w : numpy.ndarray
        Weights 1 / sigma^2.
    mask : numpy.ndarray of bool
    drop_worst : int
        Most deviant transits dropped per star, as in `epoch_score.drop_worst_transits`.

    Returns
    -------
    numpy.ndarray
    """
    keep = mask.copy()
    rows = np.arange(len(v))
    v0 = np.nan_to_num(v)
    for i in range(drop_worst + 1):
        wk = np.where(keep, w, 0.0)
        vbar = (wk * v0).sum(1, keepdims=True) / wk.sum(1, keepdims=True)
        c = np.where(keep, w * (v0 - vbar) ** 2, -np.inf)
        if i < drop_worst:
            keep[rows, np.argmax(c, 1)] = False
    q = np.where(keep, c, 0.0).sum(1)
    n = keep.sum(1).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.where(q > 0, np.log(np.where(q > 0, q, np.nan)), np.nan)
    z = epoch_score.wh_from_x(x, n)
    return np.where(mask.sum(1) >= MIN_TRANSITS, z, np.nan)


# noise library
@dataclass
class NoiseLibrary:
    """Normalised residuals (v - vbar_w) / sigma of certified singles, for injections.

    A target is matched to its nearest singles in (log rel, bit-9 fraction, BP-RP, M_G) within its G_RVS 0.5-mag
    bin. Build with `NoiseLibrary.build`.
    """
    flat: np.ndarray            # concatenated (v - vbar_w) / sigma
    off: np.ndarray             # offsets, per single
    g_bin: np.ndarray           # G_RVS bin, per single
    feats: np.ndarray           # standardised (log rel, bit9_fraction, bp_rp, mg), per single
    scale: np.ndarray
    trees: dict                 # g_bin -> (sklearn KDTree, single indices)
    k: int = 40

    @classmethod
    def build(cls, data, singles, k=40):
        """Build the library from certified singles.

        Parameters
        ----------
        data : path
            Data directory.
        singles : polars.DataFrame
            source_id, external_apparent_grvs, rel, bit9_fraction, bp_rp, mg.
        k : int
            Number of nearest singles to draw from.

        Returns
        -------
        NoiseLibrary
        """
        from sklearn.neighbors import KDTree
        ids = singles["source_id"].to_numpy()
        ep = load_transits(data, ids)
        ep = ep.with_columns(w=1.0 / pl.col("radial_velocity_error") ** 2)
        vbar = (pl.col("w") * pl.col("radial_velocity")).sum().over("source_id") / pl.col("w").sum().over("source_id")
        ep = ep.with_columns(r=(pl.col("radial_velocity") - vbar) / pl.col("radial_velocity_error"))
        flat, off = ragged(ep, ids, ["r"])
        n = np.diff(off)
        gb = np.floor(singles["external_apparent_grvs"].to_numpy() / 0.5).astype(int)
        raw = np.column_stack([np.log(singles["rel"].to_numpy()), singles["bit9_fraction"].fill_null(0).to_numpy(),
                               singles["bp_rp"].to_numpy(), singles["mg"].to_numpy()])
        scale = np.nanstd(raw, axis=0)
        scale = np.where(scale > 0, scale, 1.0)
        feats = raw / scale
        trees = {}
        for g in np.unique(gb):
            idx = np.flatnonzero((gb == g) & (n >= MIN_TRANSITS) & np.isfinite(feats).all(1))
            if len(idx) >= k:
                trees[g] = (KDTree(feats[idx]), idx)
        return cls(flat["r"], off, gb, feats, scale, trees, k)

    def draw(self, g_bin, rel, bit9, bp_rp, mg, n_out, rng):
        """Noise vectors for targets.

        Each vector is a random subset, drawn without replacement, of one matched single's residuals. The single is
        drawn from the k nearest that have at least n_out transits, else the longest of the k. An empty G_RVS bin uses
        the nearest populated bin.

        Parameters
        ----------
        g_bin : numpy.ndarray of int
            G_RVS bin, floor(G_RVS / 0.5).
        rel, bit9, bp_rp, mg : numpy.ndarray
        n_out : numpy.ndarray of int
            Length of each vector.
        rng : numpy.random.Generator

        Returns
        -------
        numpy.ndarray
            One row per target, NaN padded.
        """
        keys = np.array(sorted(self.trees))
        nlen = np.diff(self.off)
        q = np.nan_to_num(np.column_stack([np.log(rel), np.nan_to_num(bit9), bp_rp, mg]) / self.scale)   # rows with a missing feature get no forest p
        out = np.full((len(g_bin), int(n_out.max())), np.nan)
        gg = np.where(np.isin(g_bin, keys), g_bin, keys[np.argmin(np.abs(keys[None, :] - g_bin[:, None]), 1)])
        for g in np.unique(gg):
            rows = np.flatnonzero(gg == g)
            tree, idx = self.trees[g]
            kk = min(self.k * 3, len(idx))
            _, nb = tree.query(q[rows], k=kk)
            for row, cand in zip(rows, nb):
                cand = idx[cand]
                n = n_out[row]
                ok = cand[nlen[cand] >= n][:self.k]
                j = ok[rng.integers(len(ok))] if len(ok) else cand[np.argmax(nlen[cand])]
                res = self.flat[self.off[j]:self.off[j + 1]]
                take = rng.permutation(len(res))[:n]
                out[row, :len(take)] = res[take]
                if len(take) < n:
                    out[row, len(take):n] = res[rng.integers(len(res), size=n - len(take))]
        return out


# response
@dataclass
class Response:
    """Log inflation of reported errors of real SB1-type binaries, by (period, K) cell. Build with
    `Response.build`.
    """
    cells: dict                 # (ip, ik) -> array of log inflations

    @classmethod
    def build(cls, binaries, control_median_rel=1.0):
        """Build from DR4 SB1-type binaries.

        Parameters
        ----------
        binaries : polars.DataFrame
            period, K1 and rel.
        control_median_rel : float
            rel of stars without a companion, to divide by.

        Returns
        -------
        Response
            Cells with fewer than 30 binaries are left out.
        """
        ip = np.digitize(binaries["period"].to_numpy(), P_EDGES[1:-1])
        ik = np.digitize(binaries["K1"].to_numpy(), K_EDGES[1:-1])
        lr = np.log(binaries["rel"].to_numpy() / control_median_rel)
        cells = {}
        for a in np.unique(ip):
            for b in np.unique(ik):
                m = (ip == a) & (ik == b) & np.isfinite(lr)
                if m.sum() >= 30:
                    cells[(a, b)] = lr[m]
        return cls(cells)

    def draw(self, period, K, rng):
        """Error inflation factors for injected orbits.

        One draw per orbit from its (period, K) cell. An empty cell uses the nearest K cell at that period. A period
        with no cells gives 1.

        Parameters
        ----------
        period, K : numpy.ndarray
        rng : numpy.random.Generator

        Returns
        -------
        numpy.ndarray
        """
        ip = np.digitize(period, P_EDGES[1:-1])
        ik = np.digitize(K, K_EDGES[1:-1])
        out = np.zeros(len(period))
        for i, (a, b) in enumerate(zip(ip, ik)):
            pool = self.cells.get((a, b))
            if pool is None:                       # use the nearest K cell at this period, or none
                cand = [kk for (aa, kk) in self.cells if aa == a]
                pool = self.cells[(a, min(cand, key=lambda kk: abs(kk - b)))] if cand else None
            out[i] = 0.0 if pool is None else pool[rng.integers(len(pool))]
        return np.exp(out)


# injection
class Completeness:
    """p_single of target stars under injected orbits.

    Parameters
    ----------
    data : path
        Data directory with the pipeline outputs.
    targets : polars.DataFrame
        Catalogue rows of the stars to inject into (source_id, forest features, sigma). rel is added if missing.
    library : NoiseLibrary
    response : Response, optional
    base : forest.ForestCalibration, optional
        Default ``work/forest_epoch.joblib``.
    f0 : forest.ForestCalibration, optional
        Default ``work/f0_model.joblib``.
    """

    def __init__(self, data, targets, library, response=None, base=None, f0=None):
        self.data = data
        self.targets = forest.with_rel(targets, forest.ForestCalibration.load(
            f"{data}/work/forest_epoch.joblib").medians) if "rel" not in targets.columns else targets
        self.base = base or forest.ForestCalibration.load(f"{data}/work/forest_epoch.joblib")
        self.f0 = f0 or forest.ForestCalibration.load(f"{data}/work/f0_model.joblib")
        self.library, self.response = library, response
        self.drop_worst = epoch_settings(data)["drop_worst"]
        ep = load_transits(data, self.targets["source_id"].to_numpy())
        self.flat, self.off = ragged(ep, self.targets["source_id"].to_numpy(),
                                     ["obs_time_rv", "radial_velocity_error"])
        self.n = np.diff(self.off)

    def p_single(self, rows, period, K, ecc, omega, phase, rng, response=True, batch=20_000):
        """p_single for injected orbits.

        Parameters
        ----------
        rows : numpy.ndarray of int
            Target row of each injection.
        period : numpy.ndarray
            Days.
        K : numpy.ndarray
            Semi-amplitude, km/s.
        ecc, omega, phase : numpy.ndarray
            Eccentricity, argument of periastron and mean anomaly at t = 0, radians.
        rng : numpy.random.Generator
        response : bool
            Inflate the errors with `Response`.
        batch : int
            Injections per batch.

        Returns
        -------
        numpy.ndarray
        """
        out = np.full(len(rows), np.nan)
        for i in range(0, len(rows), batch):
            sl = slice(i, i + batch)
            r = np.asarray(rows[sl])
            pad, mask = padded_from_ragged(self.flat, self.off, r)
            t, s = pad["obs_time_rv"], pad["radial_velocity_error"]
            tg = self.targets[r]
            gb = np.floor(tg["external_apparent_grvs"].to_numpy() / 0.5).astype(int)
            noise = self.library.draw(gb, tg["rel"].to_numpy(), tg["bit9_fraction"].to_numpy(),
                                      tg["bp_rp"].to_numpy(), tg["mg"].to_numpy(), self.n[r], rng)[:, :t.shape[1]]
            infl = (self.response.draw(np.asarray(period[sl]), np.asarray(K[sl]), rng)
                    if (response and self.response is not None) else np.ones(len(r)))
            rv = mock.rv_curve(np.nan_to_num(t), period[sl], K[sl], ecc[sl], omega[sl], phase[sl])
            s_obs = s * infl[:, None]
            v = np.where(mask, noise * s_obs + rv, np.nan)
            z = score(v, np.where(mask, 1.0 / s_obs ** 2, 0.0), mask, drop_worst=self.drop_worst)
            rows_f = tg.with_columns(z=pl.Series(z), sigma=pl.col("sigma") * pl.Series(infl),
                                     rel=pl.col("rel") * pl.Series(infl))
            p = self.base.p(rows_f)
            out[sl] = self.f0.p(rows_f.with_columns(z=-pl.Series(p).log10()))
        return out


SB1_TYPES = ("SB1", "AstroSpectroSB1", "EclipsingSpectroSB1")


def response_table(data):
    """DR4 SB1-type binaries with p_raw, their orbit period and K1, and rel.

    Parameters
    ----------
    data : path

    Returns
    -------
    polars.DataFrame
        source_id, solution_type, period, K1, rel, sorted by source_id. One row per star (the first SB1-type
        solution read).
    """
    med = forest.ForestCalibration.load(io.work_path("forest_epoch.joblib", data)).medians
    nss = (pl.scan_parquet(io.raw_files("nss", data)).filter(pl.col("solution_type").is_in(SB1_TYPES))
             .select("source_id", "solution_type", "period", K1="semi_amplitude_primary").collect()
             .unique("source_id", keep="first"))
    pv = (pl.scan_parquet(io.work_path("pvalues_epoch.parquet", data)).filter(pl.col("p_raw").is_finite())
            .select("source_id", "bp_rp", "external_apparent_grvs", "sigma"))
    d = pv.join(nss.lazy(), on="source_id", how="inner").collect()
    d = forest.with_rel(d, med).filter(pl.col("rel").is_finite() & (pl.col("rel") > 0))
    return d.select("source_id", "solution_type", "period", "K1", "rel").sort("source_id")


def singles(data):
    """Certified APOGEE singles without environment astrometry, with rel. The noise library is built from them.

    Parameters
    ----------
    data : path

    Returns
    -------
    polars.DataFrame
    """
    med = forest.ForestCalibration.load(io.work_path("forest_epoch.joblib", data)).medians
    ref = pipeline._with_environment(data, pipeline._reference(data, pipeline.FAMILY))
    return forest.with_rel(ref.filter(pl.col("is_a") & ~pl.col("env").fill_null(False)), med).filter(
        pl.col("rel").is_finite() & (pl.col("rel") > 0))


def load(data, targets, response=True):
    """Completeness for target stars, from the pipeline outputs in data.

    Parameters
    ----------
    data : path
    targets : polars.DataFrame
        Catalogue rows: source_id, the forest features and sigma.
    response : bool
        Use the SB1 error response from work/sb1_response.parquet.

    Returns
    -------
    Completeness
    """
    lib = NoiseLibrary.build(data, singles(data))
    resp = Response.build(pl.read_parquet(io.work_path("sb1_response.parquet", data))) if response else None
    return Completeness(data, targets, lib, response=resp)
