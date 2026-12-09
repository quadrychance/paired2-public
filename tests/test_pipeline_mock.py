"""End-to-end: mock DR4 data through every pipeline stage, checked against truth.

Checks:
- The error-scale check finds f = 1. Mock errors are the true sigma.
- The forest held-out check flags certified singles at about the nominal rate.
- Strong injected binaries get small p_raw and p_single.
- True single field stars (not certified, not binary) have uniform p_single. The fractions below 0.01, 0.05,
  0.2 and 0.5 must be within binomial error.
- Forward model: on 20 random catalogue stars, a 100 d companion is detected with median probability at most
  0.05 at K = 0.3 km/s and at least 0.8 at K = 100 km/s.
- Likelihood: for strong binaries the posterior median K has rank correlation above 0.5 with the true K. For
  true single field stars the median ln L at K = 100 km/s is within 0.3 of ln(1 - D), where D is the median
  detection probability at K = 100 km/s over the orbit prior.

No pytest dependency. Takes several minutes. Needs the paired 1.5 catalogue and the certified-single
reference, given by the environment variables PAIRED15_CATALOG and PAIRED2_CERTIFIED. Run with

    python tests/test_pipeline_mock.py [data_dir]
"""
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import polars as pl

from paired2 import pipeline
from paired2.mock import make_mock_dr4

LEVEL = 0.005


def run(data):
    make_mock_dr4(data, n_field=30000, n_certified=40000, seed=7, catalog=os.environ["PAIRED15_CATALOG"],
                  certified=os.environ["PAIRED2_CERTIFIED"])
    pipeline.main(["--data", str(data), "--drop-worst", "0", "--grid-stars", "300", "--grid-injections", "50",
                   "all"])


def check(data):
    data = Path(data)
    failures = []
    es = json.loads((data / "out" / "error_scale_epoch.json").read_text())["pooled"]
    print(f"error scale of certified singles: {es['error_scale']:.4f} (n = {es['n']})")
    if not 0.98 <= es["error_scale"] <= 1.02:
        failures.append(f"error scale {es['error_scale']:.4f} outside 0.98-1.02")
    g = json.loads((data / "out" / "gate_forest_epoch.json").read_text())
    print(f"forest held-out check: {g['flagged']} flagged, {g['expected']:.1f} expected at {LEVEL}")
    if abs(g["flagged"] - g["expected"]) > 4 * np.sqrt(g["expected"]) + 2:
        failures.append(f"held-out flagged {g['flagged']} vs expected {g['expected']:.1f}")
    cat = pl.read_parquet(data / "out" / "paired2_catalog.parquet")
    truth = pl.read_parquet(data / "truth.parquet")
    cert = set(pl.read_parquet(data / "work" / "certified_dr4.parquet")["source_id"].to_list())
    d = cat.join(truth, on="source_id").filter(pl.col("cal_status") == 0)
    k = d["true_semiamplitude"].to_numpy()
    snr = k / (d["sigma"].to_numpy() / np.sqrt(d["n_transits"].to_numpy()))
    strong = d["is_binary"].to_numpy() & (snr > 30) & (d["true_period"].to_numpy() < 1000)
    for col in ("p_raw", "p_single"):
        rate = float((d[col].to_numpy()[strong] < LEVEL).mean())
        print(f"strong binaries (K / (sigma/sqrt T) > 30, P < 1000 d): {strong.sum()}, {col} < {LEVEL}: {rate:.3f}")
        if rate < 0.8:
            failures.append(f"strong-binary {col} rate {rate:.3f} < 0.8")
    single = ~d["is_binary"].to_numpy() & ~d["source_id"].is_in(list(cert)).to_numpy()
    ps = d["p_single"].to_numpy()[single]
    ps = ps[np.isfinite(ps)]
    for lev in (0.01, 0.05, 0.2, 0.5):
        f = float((ps < lev).mean())
        sd = np.sqrt(lev * (1 - lev) / len(ps))
        print(f"true single field stars: p_single < {lev}: {f:.4f} (expected {lev}, sd {sd:.4f}, n {len(ps)})")
        if abs(f - lev) > 4 * sd + 0.002:
            failures.append(f"p_single < {lev}: {f:.4f} vs {lev}")

    from paired2 import completeness, forward, likelihood
    rng = np.random.default_rng(3)
    lc = likelihood.catalogue(data).join(truth, on="source_id")
    tg = lc.sample(20, seed=3)
    comp = completeness.load(data, tg)
    rows = np.arange(tg.height)
    lo = np.nanmedian(forward.detection_probability(comp, rows, 100.0, 0.3, n_draws=50, rng=rng))
    hi = np.nanmedian(forward.detection_probability(comp, rows, 100.0, 100.0, n_draws=50, rng=rng))
    print(f"forward model, P = 100 d: median detection probability {lo:.3f} at K = 0.3 km/s, {hi:.3f} at "
          f"K = 100 km/s")
    if lo > 0.05 or hi < 0.8:
        failures.append(f"P = 100 d detection probability {lo:.3f} at K = 0.3, {hi:.3f} at K = 100")
    curve = forward.detection_curve(comp, rows, k_grid=np.array([100.0]), n_draws=200, rng=rng)
    D = float(np.nanmedian(curve[:, 0]))

    grid = likelihood.Grid.load(data)
    ll = grid.log_likelihood(lc)
    ok = np.isfinite(ll).all(1)
    kl = lc["true_semiamplitude"].to_numpy()
    snr_l = kl / (lc["sigma"].to_numpy() / np.sqrt(lc["n_transits"].to_numpy()))
    det = (lc["is_binary"].to_numpy() & (snr_l > 30) & (lc["true_period"].to_numpy() < 1000) & ok
           & (lc["p_single"].to_numpy() < LEVEL))
    med = np.array([likelihood.posterior_percentiles(row, levels=(0.5,))[0] for row in ll[det]])
    from scipy.stats import spearmanr
    rho = spearmanr(med, kl[det]).statistic
    print(f"likelihood: {det.sum()} strong binaries, rank correlation of posterior median K with true K {rho:.2f}")
    if not rho > 0.5:
        failures.append(f"posterior median K rank correlation {rho:.2f}")
    single_l = ~lc["is_binary"].to_numpy() & ~lc["source_id"].is_in(list(cert)).to_numpy()
    ls = np.median(ll[single_l & ok, -1])
    print(f"likelihood: true single field stars, median ln L at K = 100 km/s {ls:.2f}; ln(1 - D) = "
          f"{np.log(1 - D):.2f} (D = {D:.3f})")
    if abs(ls - np.log(1 - D)) > 0.3:
        failures.append(f"singles median ln L at K = 100 km/s {ls:.2f} vs ln(1 - D) {np.log(1 - D):.2f}")
    return failures


if __name__ == "__main__":
    data = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="paired2_mock_"))
    if not (data / "out" / "paired2_catalog.parquet").exists():
        run(data)
    fails = check(data)
    print("FAILED:\n  " + "\n  ".join(fails) if fails else "ok")
    sys.exit(1 if fails else 0)
