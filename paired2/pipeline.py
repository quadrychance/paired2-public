"""Run the paired2 pipeline on Gaia DR4 data (or the mock) under DATA::

    python -m paired2.pipeline [--data DIR] [--certified FILE] STAGE [STAGE ...]

Stages, in order. Each reads earlier stages' outputs from DATA/work::

    stars         Stars with a DR4 combined RV, with M_G. Writes work/stars.parquet. Parallaxes of
                  non-single-star astrometric solutions come from raw/nss_astrometry. Epoch RVs exist only
                  for external_apparent_grvs <= 14. Fainter stars get no score.
    crossmatch    Certified singles (DR3) matched to DR4 ids. Writes work/certified_dr4.parquet.
    epoch_scores  Score z per star from the epoch RVs. Writes work/epoch_scores.parquet.
    calibrate     Quantile regression forest calibration on the certified APOGEE singles. Writes
                  work/forest_epoch.joblib, out/gate_forest_epoch.json (held-out check) and
                  out/error_scale_epoch.json.
    pvalues       p_raw and cal_status for every scored star. Writes work/pvalues_epoch.parquet.
    null_model    Out-of-sample p_raw for the certified singles. Each half of the reference is scored by a
                  forest built on the other half. Cool broad-lined singles (vbroad >= 20 km/s and template
                  T_eff < 6200 K, from raw/vbroad) are removed. F0 is then fitted as the singles'
                  conditional distribution of p_raw given rel, G_RVS and BP-RP. Writes work/f0_model.joblib,
                  work/null_model_epoch.parquet and out/null_model_epoch.json.
    p_single      p_single = F0(p_raw | rel, G_RVS, BP-RP) for every star. It is uniform for single stars at
                  every rel, G_RVS and colour. f0_extrapolated marks rel above the singles' 99.5th percentile
                  in the star's G_RVS bin. Writes work/p_single_epoch.parquet.
    sb1_response  Period, K1 and rel of DR4 SB1-type binaries (raw/nss). completeness.Response draws the
                  error inflation of injected companions from it. Writes work/sb1_response.parquet.
    likelihood_grid
                  Injections into a grid of catalogue stars, tabulated as the density of p_single at each K
                  (likelihood.build_grid). Writes work/likelihood_grid.npz.
    catalog       Writes out/paired2_catalog.parquet.

rel is sigma divided by the median sigma of all epoch stars in the star's BP-RP 0.1 x G_RVS 0.25 cell
(forest.with_rel).

Every stage's inputs from outside the pipeline are checked before any stage runs (STAGE_INPUTS). After each
stage, out/provenance.json records those inputs with sha256, the code version, package versions and options.

Reruns. calibrate skips when its inputs (reference rows, environment flags, settings, cell medians) and the
model file are unchanged (work/calibration_epoch.json). pvalues then recomputes only stars whose inputs changed
or are new, if the model file is byte-identical to the previous run's (work/pvalues_epoch.json). --force
recomputes everything, which is needed after code changes.
"""
import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
import polars as pl

from . import crossmatch, epoch_score, io
from .constants import EPOCH_RV_MAX_GRVS, NSS_ID_TABLES

FAMILY = "epoch"
STAGES = ("stars", "crossmatch", "epoch_scores", "calibrate", "pvalues", "null_model", "p_single", "sb1_response",
          "likelihood_grid", "catalog")
NULL_SPLIT_SEED = 42                 # same split of the certified singles as forest.held_out_check
BROAD_VBROAD, BROAD_TEFF = 20.0, 6200.0
F0_FEATURES = ("rel", "external_apparent_grvs", "bp_rp")
CATALOG_COLUMNS = ("source_id", "p_raw", "p_single", "cal_status", "f0_extrapolated", "rel", "n_transits", "sigma",
                   "external_apparent_grvs", "bp_rp", "mg")


def _log(data, stage, info):
    p = io.out_path("run_log.jsonl", data)
    with open(p, "a") as f:
        f.write(json.dumps(dict(stage=stage, time=time.strftime("%Y-%m-%dT%H:%M:%S"), **info),
                           default=str) + "\n")
    print(f"[{stage}] " + ", ".join(f"{k}={v}" for k, v in info.items()), flush=True)


NSS_PARALLAX_SOLUTION = {"nss_acceleration_astro": None, "nss_two_body_orbit": "OrbitalPoorlyConstrained"}


def _with_nss_parallax(stars, data):
    """Fill parallaxes that gaia_source leaves null. That happens for every nss_acceleration_astro star and for
    nss_two_body_orbit stars whose solution is OrbitalPoorlyConstrained (each has exactly one). The values come
    from raw/nss_astrometry. Adds parallax_origin."""
    d = io.raw_dir("nss_astrometry", data)
    origin = pl.when(pl.col("parallax").is_not_null()).then(pl.lit("gaia_source"))
    parts = []
    for table, solution in NSS_PARALLAX_SOLUTION.items():
        t = pl.read_parquet(d / f"{table}.parquet")
        if solution is not None:
            t = t.filter(pl.col("solution_type") == solution)
        if t["source_id"].n_unique() != t.height:
            raise ValueError(f"{table}: more than one {solution or 'solution'} per source")
        parts.append(t.select("source_id", nss_parallax="parallax", nss_parallax_error="parallax_error",
                              astrometry_origin=pl.lit(table)))
    nss = pl.concat(parts)
    stars = stars.join(nss, on=["source_id", "astrometry_origin"], how="left", maintain_order="left")
    fill = pl.col("parallax").is_null() & pl.col("nss_parallax").is_not_null()
    return stars.with_columns(
        origin.when(fill).then(pl.col("astrometry_origin")).otherwise(None).alias("parallax_origin"),
        pl.when(fill).then(pl.col("nss_parallax")).otherwise(pl.col("parallax")).alias("parallax"),
        pl.when(fill).then(pl.col("nss_parallax") / pl.col("nss_parallax_error"))
          .otherwise(pl.col("parallax_over_error")).alias("parallax_over_error")).drop("nss_parallax",
                                                                                     "nss_parallax_error")


def stage_stars(data, **_):
    """Stars with a DR4 combined RV, with M_G. Writes ``work/stars.parquet``.

    Rows without a combined RV (stars DPAC assumes are SB2) are only counted.

    Parameters
    ----------
    data : path
        Data directory.
    """
    s = io.scan("summary", data=data)
    c = io.scan("cmd", data=data)
    joined = s.join(c, on="source_id", how="inner").collect(engine="streaming")
    has_rv = joined["radial_velocity_single_error"].is_not_null()
    aside = joined.filter(~has_rv)
    stars = _with_nss_parallax(joined.filter(has_rv), data)
    mg = epoch_score.absolute_g(stars["phot_g_mean_mag"].to_numpy(), stars["parallax"].to_numpy(),
                                stars["parallax_over_error"].to_numpy())
    stars = stars.with_columns(
        pl.Series("mg", mg),
        pl.when(pl.col("external_apparent_grvs") <= EPOCH_RV_MAX_GRVS)
          .then(pl.lit("epoch")).otherwise(pl.lit("summary")).alias("family"))
    stars.write_parquet(io.work_path("stars.parquet", data))
    _log(data, "stars", dict(n=stars.height, epoch=int((stars["family"] == "epoch").sum()),
                             no_mg=int(np.isnan(mg).sum()),
                             parallax_from_nss=int(stars["parallax_origin"].str.starts_with("nss").sum()),
                             no_combined_rv=aside.height,
                             no_combined_rv_assumed_sb2=int(aside["rv_assumed_sb2"].fill_null(False).sum())))


def stage_crossmatch(data, certified, **_):
    """Certified singles with DR4 ids, known binaries removed. Writes ``work/certified_dr4.parquet``.

    Parameters
    ----------
    data : path
    certified : path
        Certified-single reference.
    """
    ref, counts = crossmatch.certified_reference(certified, data)
    _log(data, "crossmatch", counts)


def stage_epoch_scores(data, batch_files=1, drop_worst=0, min_transits=0, outlier_flag="none", **_):
    """Score every star with epoch RVs. Writes ``work/epoch_scores.parquet``.

    Parameters
    ----------
    data : path
    batch_files, drop_worst, min_transits, outlier_flag
        See `epoch_score.epoch_scores`.
    """
    out = epoch_score.epoch_scores(data, batch_files=batch_files, drop_worst=drop_worst,
                                   min_transits=min_transits, outlier_flag=outlier_flag)
    io.work_path("epoch_scores.json", data).write_text(json.dumps(
        dict(drop_worst=drop_worst, min_transits=min_transits, outlier_flag=outlier_flag), indent=1))
    _log(data, "epoch_scores", dict(n=out.height, finite_z=int(np.isfinite(out["z"].to_numpy()).sum()),
                                    drop_worst=drop_worst, min_transits=min_transits,
                                    outlier_flag=outlier_flag))


def _scores(data, family=FAMILY):
    """LazyFrame of the epoch scores."""
    s = pl.scan_parquet(io.work_path("epoch_scores.parquet", data))
    names = s.collect_schema().names()
    opt = [pl.col(c) if c in names else pl.lit(None, pl.Float64).alias(c) for c in ("bit9_fraction", "time_span")]
    return s.select("source_id", pl.col("n_transits").cast(pl.Int64), "q", "z",
                    pl.col("sigma_median").alias("sigma"), *opt)


def _with_stars(data, family):
    """Stars of one family with their scores. Reads only the needed columns, because reading the full-sky
    stars.parquet at once takes about 8.6 GB."""
    stars = pl.scan_parquet(io.work_path("stars.parquet", data)).filter(pl.col("family") == family)
    return (stars.select("source_id", "bp_rp", "mg", "phot_g_mean_mag", "external_apparent_grvs", "family")
                 .join(_scores(data, family), on="source_id", how="inner")
                 .collect(engine="streaming"))


def _reference(data, family):
    cert = pl.read_parquet(io.work_path("certified_dr4.parquet", data))
    ref = _with_stars(data, family).join(
        cert.select("source_id", "cert", "astro_ok"), on="source_id", how="inner")
    return ref.with_columns(pl.col("cert").str.contains("a").alias("is_a"))


def _with_environment(data, ref):
    """Mark stars whose astrometry is the environment solution (astrometry_origin gaia_source_environment).
    They are left out of the forest fit."""
    env = (pl.scan_parquet(io.work_path("stars.parquet", data))
             .join(ref.select("source_id").lazy(), on="source_id", how="semi")
             .select("source_id", env=pl.col("astrometry_origin") == "gaia_source_environment")
             .collect(engine="streaming"))
    return ref.join(env, on="source_id", how="left")


def _sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def _sha_frame(frame):
    """Content hash of a frame, in the given row order. Uses polars row hashes, so a polars upgrade can change
    it and force a recompute."""
    h = hashlib.sha256(json.dumps([(c, str(t)) for c, t in frame.schema.items()]).encode())
    h.update(frame.hash_rows(seed=0).to_numpy().tobytes())
    return h.hexdigest()


def _sidecar(name, data):
    p = io.work_path(name, data)
    return json.loads(p.read_text()) if p.exists() else None


def _cell_medians(data):
    from . import forest
    return forest.cell_medians(pl.scan_parquet(io.work_path("stars.parquet", data))
                               .filter(pl.col("family") == "epoch")
                               .select("source_id", "bp_rp", "external_apparent_grvs")
                               .join(_scores(data, "epoch").select("source_id", "sigma"), on="source_id"))


def _calibrate_forest(data, ref):
    from . import forest
    medians = _cell_medians(data)
    ref = _with_environment(data, ref)
    fit_ref = ref.filter(pl.col("is_a") & ~pl.col("env").fill_null(False))
    fc = forest.ForestCalibration.build(fit_ref, medians, verbose=True)
    fc.save(io.work_path("forest_epoch.joblib", data))
    gate = forest.held_out_check(ref, medians)
    io.out_path("gate_forest_epoch.json", data).write_text(json.dumps(gate, indent=1))
    _log(data, "calibrate", dict(family="epoch", calibrator="forest", reference=fc.n_reference,
                                 environment_removed=int(ref.filter(pl.col("is_a"))["env"].fill_null(False).sum()),
                                 held_out_flagged=gate["flagged"], held_out_expected=round(gate["expected"], 1),
                                 chi2_grvs9_13_x_error_quarter=round(gate["chi2_grvs9_13_x_error_quarter"], 1),
                                 cells=gate["cells_grvs9_13_x_error_quarter"]))


def _error_scale_report(data, ref, family):
    """Check on certified singles whether the DR4 reported errors describe their scatter. f = 1 if they do
    (epoch_score.error_scale). Reported pooled, by G_RVS, by transit-count quartile and in
    G_RVS x colour x M_G cells, in out/error_scale_<family>.json. Diagnostic only."""
    q, T = ref["q"].to_numpy(), ref["n_transits"].to_numpy()
    f, lo, hi = epoch_score.error_scale(q, T)
    by_grvs = epoch_score.error_scale_table(ref, {"external_apparent_grvs": 1.0})
    quartile = np.digitize(T, np.quantile(T, [0.25, 0.5, 0.75]))
    by_transits = []
    for i in range(4):
        m = quartile == i
        if m.any():
            fi, li, hi_ = epoch_score.error_scale(q[m], T[m])
            by_transits.append(dict(transits_min=int(T[m].min()), transits_max=int(T[m].max()),
                                    n=int(m.sum()), error_scale=fi, error_scale_lo=li,
                                    error_scale_hi=hi_))
    report = dict(pooled=dict(n=int(np.isfinite(q).sum()), error_scale=f, error_scale_lo=lo,
                              error_scale_hi=hi),
                  by_grvs=by_grvs.to_dicts(), by_transit_quartile=by_transits,
                  cell_widths=epoch_score.ERROR_SCALE_BIN_WIDTHS,
                  cells=epoch_score.error_scale_table(ref).to_dicts())
    io.out_path(f"error_scale_{family}.json", data).write_text(json.dumps(report, indent=1))
    return dict(error_scale=round(f, 4), error_scale_68=[round(lo, 4), round(hi, 4)],
                error_scale_by_grvs={f"{r['external_apparent_grvs_lo']:g}": round(r["error_scale"], 3)
                                     for r in by_grvs.iter_rows(named=True)},
                error_scale_by_transits={f"{r['transits_min']}-{r['transits_max']}": round(r["error_scale"], 3)
                                         for r in by_transits})


def _calibration_fingerprint(ref, data):
    from . import forest
    env = _with_environment(data, ref.select("source_id")).sort("source_id")
    parts = dict(reference=_sha_frame(ref.sort("source_id")), environment=_sha_frame(env), calibrator="forest",
                 forest=dict(features=list(forest.FEATURES), trees=forest.N_TREES, min_leaf=forest.MIN_LEAF,
                             max_features=forest.MAX_FEATURES, folds=forest.K_FOLDS))
    if "rel" in forest.FEATURES:   # the cell medians enter only through rel
        parts["medians"] = _sha_frame(_cell_medians(data).pipe(lambda m: m.sort(m.columns)))
    return hashlib.sha256(json.dumps(parts, sort_keys=True, default=str).encode()).hexdigest()


def stage_calibrate(data, force=False, **_):
    """Fit the forest calibration on the certified APOGEE singles. Writes ``work/forest_epoch.joblib``,
    ``out/gate_forest_epoch.json`` and ``out/error_scale_epoch.json``.

    Parameters
    ----------
    data : path
    force : bool
        Refit even if inputs and model are unchanged.
    """
    if not io.work_path("epoch_scores.parquet", data).exists():
        raise FileNotFoundError("work/epoch_scores.parquet: run epoch_scores first")
    ref = _reference(data, FAMILY)
    if ref.height == 0:
        raise ValueError("no certified singles among the scored stars: run crossmatch first")
    fingerprint = _calibration_fingerprint(ref, data)
    files = ["forest_epoch.joblib"]
    prev = _sidecar("calibration_epoch.json", data)
    if (not force and prev and prev["fingerprint"] == fingerprint
            and all(io.work_path(f, data).exists() and prev["files"].get(f) == _sha_file(io.work_path(f, data))
                    for f in files)):
        _log(data, "calibrate", dict(family=FAMILY, skipped="inputs and models unchanged"))
        return
    _log(data, "calibrate", dict(family=FAMILY, **_error_scale_report(data, ref.filter(pl.col("is_a")), FAMILY)))
    _calibrate_forest(data, ref)
    io.work_path("calibration_epoch.json", data).write_text(json.dumps(
        dict(fingerprint=fingerprint, files={f: _sha_file(io.work_path(f, data)) for f in files}), indent=1))


def _forest_rows(d, fc):
    """p_raw and cal_status for the stars in d. cal_status is 0 for ok, 2 for no p, 3 for no M_G and 4 for
    no score."""
    from tqdm import tqdm
    mg, z = d["mg"].to_numpy(), d["z"].to_numpy()
    with tqdm(total=len(d), desc="p-values", unit="star", unit_scale=True, mininterval=30, smoothing=0.05) as pb:
        p = fc.p(d, progress=pb)
    status = np.full(len(d), 2, np.int8)
    status[np.isfinite(p)] = 0
    status[~np.isfinite(mg)] = 3
    status[~np.isfinite(z)] = 4
    return d.with_columns(pl.Series("p_raw", p), pl.Series("cal_status", status))


def _unchanged_ids(d, pp):
    """source_ids whose input columns (all of d's) equal those in the previous output, counting NaN and null
    as equal."""
    cols = [c for c in d.columns if c != "source_id"]
    prev = (pl.scan_parquet(pp).select("source_id", *cols)
              .rename({c: f"{c}__prev" for c in cols}).with_columns(pl.lit(True).alias("__prev")))
    same = pl.all_horizontal([pl.col(c).eq_missing(pl.col(f"{c}__prev")) for c in cols])
    return (d.lazy().join(prev, on="source_id", how="inner")
              .filter(pl.col("__prev") & same).select("source_id").collect(engine="streaming"))


def stage_pvalues(data, force=False, **_):
    """p_raw and cal_status for every scored star. Writes ``work/pvalues_epoch.parquet``.

    Parameters
    ----------
    data : path
    force : bool
        Recompute every star. Otherwise stars with unchanged inputs keep their previous values.
    """
    from . import forest
    fp = io.work_path("forest_epoch.joblib", data)
    if not fp.exists():
        raise FileNotFoundError(f"{fp}: run calibrate first")
    fc = forest.ForestCalibration.load(fp)
    models = dict(calibrator="forest", files={fp.name: _sha_file(fp)})
    pp = io.work_path("pvalues_epoch.parquet", data)
    d = _with_stars(data, FAMILY)
    if d["source_id"].n_unique() != d.height:
        raise ValueError("duplicate source_id")
    prev = _sidecar("pvalues_epoch.json", data)
    keep = (_unchanged_ids(d, pp) if not force and pp.exists() and prev and prev["models"] == models
            else d.head(0).select("source_id"))
    todo = d.join(keep, on="source_id", how="anti")
    parts = [] if keep.height == 0 else [pl.scan_parquet(pp).join(keep.lazy(), on="source_id", how="semi")
                                           .collect(engine="streaming")]
    if todo.height:
        parts.append(_forest_rows(todo, fc))
    if len(parts) == 2 and parts[0].columns != parts[1].columns:
        raise ValueError(f"pvalues_epoch: previous columns {parts[0].columns} != {parts[1].columns}")
    out = pl.concat(parts).sort("source_id")   # the streaming joins upstream do not keep a fixed order
    del d, parts
    out.write_parquet(pp)
    io.work_path("pvalues_epoch.json", data).write_text(json.dumps(dict(models=models), indent=1))
    _log(data, "pvalues", dict(family=FAMILY, n=out.height, reused=keep.height, computed=todo.height,
                               status=np.bincount(out["cal_status"].to_numpy(), minlength=5).tolist()))


def stage_null_model(data, **_):
    """Out-of-sample p_raw of the certified singles and the conditional null F0. Writes
    ``work/f0_model.joblib``, ``work/null_model_epoch.parquet`` and ``out/null_model_epoch.json``.

    Parameters
    ----------
    data : path
    """
    from . import forest
    fc_full = forest.ForestCalibration.load(io.work_path("forest_epoch.joblib", data))
    med = fc_full.medians
    ref = _with_environment(data, _reference(data, FAMILY)).sort("source_id")
    half = pl.Series(np.random.default_rng(NULL_SPLIT_SEED).random(ref.height) < 0.5)
    noenv = ~pl.col("env").fill_null(False)
    a, b = ref.filter(half).filter(noenv & pl.col("is_a")), ref.filter(~half).filter(noenv & pl.col("is_a"))
    parts = []
    for train, test, name in ((a, b, "b"), (b, a, "a")):
        p = forest.ForestCalibration.build(train, med).p(test)
        parts.append(forest.with_rel(test, med).with_columns(p_oos=pl.Series(p), half=pl.lit(name)))
    t = pl.concat(parts, how="diagonal_relaxed").filter(pl.col("p_oos").is_finite() & pl.col("rel").is_finite())
    t = t.with_columns(G_RVS=pl.col("external_apparent_grvs").floor().clip(9, 13).cast(pl.Int32))
    vb_path = io.raw_dir("vbroad", data) / "all_source_rvs_vbroad.parquet"
    if not vb_path.exists():
        raise FileNotFoundError(f"{vb_path} missing (vbroad from Gaia DR4 all_source_rvs)")
    vb = pl.read_parquet(vb_path).filter(pl.col("vbroad_is_valid")).select("source_id", "vbroad")
    teff = (pl.scan_parquet(io.work_path("stars.parquet", data)).filter(pl.col("family") == FAMILY)
              .select("source_id", "rv_template_teff").collect())
    t = t.join(vb, on="source_id", how="left").join(teff, on="source_id", how="left")
    broad = ((pl.col("vbroad") >= BROAD_VBROAD) & (pl.col("rv_template_teff") < BROAD_TEFF)).fill_null(False)
    n_broad = int(t.select(broad.sum()).item())
    t = t.filter(~broad).with_columns(z=-pl.col("p_oos").log10())
    f0 = forest.ForestCalibration.build(t, med, features=F0_FEATURES)
    f0.save(io.work_path("f0_model.joblib", data))
    hi = t.group_by("G_RVS").agg(rel_q995=pl.col("rel").quantile(0.995)).sort("G_RVS")
    t.select("source_id", "half", "G_RVS", "external_apparent_grvs", "bp_rp", "mg", "n_transits", "sigma", "rel",
             "p_oos").write_parquet(io.work_path("null_model_epoch.parquet", data))
    summary = dict(singles=t.height, broad_lined_removed=n_broad, split_seed=NULL_SPLIT_SEED,
                   rel_q995={str(g): v for g, v in hi.iter_rows()})
    io.out_path("null_model_epoch.json", data).write_text(json.dumps(summary, indent=1))
    _log(data, "null_model", summary)


def stage_p_single(data, **_):
    """p_single and f0_extrapolated for every star. Writes ``work/p_single_epoch.parquet``.

    Parameters
    ----------
    data : path
    """
    from . import forest
    med = forest.ForestCalibration.load(io.work_path("forest_epoch.joblib", data)).medians
    f0 = forest.ForestCalibration.load(io.work_path("f0_model.joblib", data))
    hi = pl.DataFrame([(int(g), float(v)) for g, v in json.loads(
        io.out_path("null_model_epoch.json", data).read_text())["rel_q995"].items()],
        schema=["G_RVS", "rel_q995"], orient="row").with_columns(pl.col("G_RVS").cast(pl.Int32))
    cat = (pl.scan_parquet(io.work_path("pvalues_epoch.parquet", data)).filter(pl.col("p_raw").is_finite())
             .select("source_id", "bp_rp", "external_apparent_grvs", "sigma", "p_raw").collect())
    cat = forest.with_rel(cat, med).with_columns(
        G_RVS=pl.col("external_apparent_grvs").floor().clip(9, 13).cast(pl.Int32)).join(hi, on="G_RVS", how="left")
    ps = f0.p(cat.with_columns(z=-pl.col("p_raw").log10()))
    out = cat.with_columns(p_single=pl.Series(ps), f0_extrapolated=pl.col("rel") > pl.col("rel_q995")).select(
        "source_id", "rel", "p_single", "f0_extrapolated")
    out.write_parquet(io.work_path("p_single_epoch.parquet", data))
    _log(data, "p_single", dict(n=out.height, finite=int(out["p_single"].is_finite().sum()),
                                extrapolated=int(out["f0_extrapolated"].sum())))


def stage_sb1_response(data, **_):
    """Period, K1 and rel of DR4 SB1-type binaries. Writes ``work/sb1_response.parquet``.

    Parameters
    ----------
    data : path
    """
    from . import completeness
    t = completeness.response_table(data)
    t.write_parquet(io.work_path("sb1_response.parquet", data))
    _log(data, "sb1_response", dict(n=t.height, by_type=dict(t.group_by("solution_type").len().iter_rows())))


def stage_likelihood_grid(data, grid_stars=10_000, grid_injections=200, **_):
    """Tabulated likelihood grid. Writes ``work/likelihood_grid.npz``.

    Parameters
    ----------
    data : path
    grid_stars : int
    grid_injections : int
        Per grid star and K.
    """
    from . import likelihood
    info = likelihood.build_grid(data, n_grid=grid_stars, n_injections=grid_injections,
                                 log=lambda m: print(f"[likelihood_grid] {m}", flush=True))
    _log(data, "likelihood_grid", info)


def stage_catalog(data, **_):
    """Write ``out/paired2_catalog.parquet``. Missing values are null.

    Parameters
    ----------
    data : path
    """
    d = pl.read_parquet(io.work_path("pvalues_epoch.parquet", data))
    ps = io.work_path("p_single_epoch.parquet", data)
    if ps.exists():
        d = d.join(pl.read_parquet(ps), on="source_id", how="left")
    cat = d.select([c for c in CATALOG_COLUMNS if c in d.columns]).fill_nan(None)
    cat.write_parquet(io.out_path("paired2_catalog.parquet", data))
    _log(data, "catalog", dict(n=cat.height, columns=cat.columns))


# Inputs each stage reads that no earlier stage writes, with a description of each.
# No stage starts unless all are present. Their sizes, times and sha256 go into out/provenance.json.
STAGE_INPUTS = {
    "stars": [("raw", "summary", "Gaia DR4 all_source_rvs"), ("raw", "cmd", "Gaia DR4 gaia_source"),
              ("file", "raw/nss_astrometry/nss_acceleration_astro.parquet", "nss_acceleration_astro parallaxes"),
              ("file", "raw/nss_astrometry/nss_two_body_orbit.parquet", "nss_two_body_orbit parallaxes")],
    "crossmatch": [("certified", None, "the certified-single reference distributed with paired2"),
                   ("raw", "neighbourhood", "Gaia DR4 dr3_neighbourhood for the certified singles"),
                   ("raw", "nss", "Gaia DR4 nss_two_body_orbit, every solution type")]
                  + [("file", f"raw/nss_ids/{t}.parquet", f"source_ids of Gaia DR4 {t}") for t in NSS_ID_TABLES],
    "epoch_scores": [("raw", "epoch", "Gaia DR4 rvs_epoch_parameters_single")],
    "null_model": [("file", "raw/vbroad/all_source_rvs_vbroad.parquet", "vbroad from Gaia DR4 all_source_rvs")],
    "sb1_response": [("raw", "nss", "Gaia DR4 nss_two_body_orbit, every solution type")],
}


def _inputs(stage, data, certified):
    """Files the stage reads from outside the pipeline, and the missing ones."""
    files, missing = [], []
    for kind, what, description in STAGE_INPUTS.get(stage, []):
        if kind == "raw":
            fs = io.raw_files(what, data) if io.raw_dir(what, data).exists() else []
            (files.extend(fs) if fs else missing.append(f"raw/{what}/ ({description})"))
        else:
            p = Path(certified) if kind == "certified" else Path(data) / what
            (files.append(p) if p.exists() else missing.append(f"{p} ({description})"))
    return files, missing


def _hash_inputs(files, data):
    """sha256, size and modification time of each input file. Hashes are cached in work/input_hashes.json,
    keyed by resolved path, size and mtime."""
    cache_p = io.work_path("input_hashes.json", data)
    cache = json.loads(cache_p.read_text()) if cache_p.exists() else {}
    out = []
    for f in files:
        r = Path(f).resolve()
        st = r.stat()
        key = f"{r}|{st.st_size}|{st.st_mtime_ns}"
        if key not in cache:
            cache[key] = _sha_file(r)
        out.append(dict(path=str(f), resolved=str(r), size=st.st_size,
                        mtime=time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(st.st_mtime)), sha256=cache[key]))
    cache_p.write_text(json.dumps(cache))
    return out


def _environment():
    import platform
    import subprocess
    from importlib import metadata
    from . import __version__
    here = Path(__file__).resolve().parent
    try:
        commit = subprocess.run(["git", "-C", str(here), "rev-parse", "HEAD"], capture_output=True, text=True,
                                check=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", str(here), "status", "--porcelain", "--", "."],
                                    capture_output=True, text=True).stdout.strip())
    except (OSError, subprocess.CalledProcessError):
        commit, dirty = None, None
    pkgs = {}
    for p in ("numpy", "scipy", "polars", "pyarrow", "scikit-learn", "quantile-forest", "joblib", "torch"):
        try:
            pkgs[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            pass
    return dict(paired2=__version__, git_commit=commit, git_dirty=dirty, python=platform.python_version(),
                packages=pkgs)


def _record(stage, data, inputs, options):
    p = io.out_path("provenance.json", data)
    prov = json.loads(p.read_text()) if p.exists() else {}
    prov[stage] = dict(time=time.strftime("%Y-%m-%dT%H:%M:%S"), environment=_environment(), options=options,
                       inputs=inputs)
    p.write_text(json.dumps(prov, indent=1))


RUNNERS = {s: globals()[f"stage_{s}"] for s in STAGES}


def main(argv=None):
    """Command-line entry point. See ``python -m paired2.pipeline --help``.

    Parameters
    ----------
    argv : list of str, optional
    """
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stages", nargs="+", choices=STAGES + ("all",))
    ap.add_argument("--data", default=None, help="data directory (default $PAIRED2_DATA or ./data)")
    ap.add_argument("--certified", default=None,
                    help="certified singles, DR3 union format (default DATA/reference/certified_singles.parquet)")
    ap.add_argument("--batch-files", type=int, default=1,
                    help="number of raw/epoch files epoch_scores reads at a time (default 1)")
    ap.add_argument("--drop-worst", type=int, default=1,
                    help="drop each star's N most deviant usable transits in epoch_scores (default 1)")
    ap.add_argument("--outlier-flag", choices=epoch_score.OUTLIER_FLAGS, default="none",
                    help="also drop transits flagged by rv_outlier_condition (rv) or outlier_status (any) in "
                         "epoch_scores")
    ap.add_argument("--min-transits", type=int, default=0,
                    help="no score for stars with fewer usable transits, counted before any drop")
    ap.add_argument("--grid-stars", type=int, default=10_000,
                    help="grid stars for likelihood_grid (default 10000)")
    ap.add_argument("--grid-injections", type=int, default=200,
                    help="injections per grid star and K for likelihood_grid (default 200)")
    ap.add_argument("--force", action="store_true",
                    help="recompute calibrate and pvalues even when inputs and models are unchanged. Needed after "
                         "code changes.")
    a = ap.parse_args(argv)
    data = Path(a.data) if a.data else io.raw_dir("x").parent.parent
    certified = a.certified or str(data / "reference" / "certified_singles.parquet")
    stages = STAGES if "all" in a.stages else a.stages
    options = dict(batch_files=a.batch_files, drop_worst=a.drop_worst, min_transits=a.min_transits,
                   outlier_flag=a.outlier_flag, grid_stars=a.grid_stars, grid_injections=a.grid_injections,
                   force=a.force)
    checked = {s: _inputs(s, data, certified) for s in stages}
    missing = [f"{s}: {m}" for s, (_, ms) in checked.items() for m in ms]
    if missing:
        raise FileNotFoundError("missing inputs:\n  " + "\n  ".join(missing))
    files = {s: f for s, (f, _) in checked.items()}
    for s in stages:
        t0 = time.perf_counter()
        RUNNERS[s](data=data, certified=certified, **options)
        _record(s, data, _hash_inputs(files[s], data), options)
        print(f"[{s}] {time.perf_counter() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
