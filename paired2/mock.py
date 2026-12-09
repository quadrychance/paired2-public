"""Simulated per-transit RVs for a star with or without a companion, and a mock DR4 data set.

make_mock_dr4 writes DR4-format raw tables, a certified-single reference and the truth, built from real
paired 1.5 stars. The end-to-end test runs the pipeline on it.
"""
from pathlib import Path

import numpy as np
import polars as pl

from .constants import DR4_END_DAYS, DR4_START_DAYS, RV_FLOOR, EPOCH_RV_MAX_GRVS
from .epochs import OBMT_TICK_NS

FOV_SEPARATION_DAYS = 106.5 / 1440.0     # preceding to following field of view
SPIN_PERIOD_DAYS = 0.25                  # 6 h rotation
GRAVITATIONAL_K = 212.9                  # (2 pi G / P)^(1/3) in km/s for P in days and masses in Msun


def eccentric_anomaly(mean_anomaly, eccentricity, iterations=12):
    """Eccentric anomaly from Kepler's equation by Newton iteration.

    Parameters
    ----------
    mean_anomaly, eccentricity : array_like
    iterations : int

    Returns
    -------
    numpy.ndarray
    """
    m = np.mod(mean_anomaly, 2 * np.pi)
    e = np.asarray(eccentricity, float)
    ecc = np.where(e > 0.8, np.pi * np.ones_like(m), m)
    for _ in range(iterations):
        ecc = ecc - (ecc - e * np.sin(ecc) - m) / (1 - e * np.cos(ecc))
    return ecc


def rv_curve(times, period, semiamplitude, eccentricity=0.0, omega=0.0, mean_anomaly0=0.0):
    """Reflex radial velocity.

    Arguments broadcast, with times on the last axis.

    Parameters
    ----------
    times : array_like
        Days.
    period : array_like
        Days.
    semiamplitude : array_like
        km/s.
    eccentricity, omega, mean_anomaly0 : array_like
        omega and mean_anomaly0 in radians. mean_anomaly0 is the mean anomaly at t = 0.

    Returns
    -------
    numpy.ndarray
        km/s.
    """
    times = np.asarray(times, float)
    p, k, e, w, m0 = (np.asarray(a, float)[..., None] if np.ndim(a) else a
                      for a in (period, semiamplitude, eccentricity, omega, mean_anomaly0))
    m = 2 * np.pi * times / p + m0
    if np.all(np.asarray(e) == 0):
        f = m
    else:
        ea = eccentric_anomaly(m, e)
        f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(ea / 2), np.sqrt(1 - e) * np.cos(ea / 2))
    return k * (np.cos(f + w) + e * np.cos(w))


def simulate_transit_rvs(transit_times_days, per_transit_noise_kms,
                         companion=None, rng=None, student_t_nu=None):
    """RVs at the given transit times.

    Parameters
    ----------
    transit_times_days : array_like
    per_transit_noise_kms : array_like
        Standard deviation of the noise.
    companion : dict, optional
        period, semiamplitude, eccentricity, omega, mean_anomaly0. None for a single star.
    rng : numpy.random.Generator, optional
    student_t_nu : float, optional
        Student-t noise with this many degrees of freedom. Default Gaussian.

    Returns
    -------
    numpy.ndarray
    """
    rng = rng or np.random.default_rng()
    t = np.asarray(transit_times_days, float)
    sigma = np.broadcast_to(np.asarray(per_transit_noise_kms, float), t.shape)
    if student_t_nu is None:
        noise = rng.standard_normal(t.shape)
    else:
        noise = rng.standard_t(student_t_nu, t.shape) * np.sqrt((student_t_nu - 2) / student_t_nu)
    v = noise * sigma
    if companion is not None:
        v = v + rv_curve(t, companion["period"], companion["semiamplitude"],
                         companion.get("eccentricity", 0.0), companion.get("omega", 0.0),
                         companion.get("mean_anomaly0", 0.0))
    return v


def gaia_like_transit_times(n_transits, rng, start=DR4_START_DAYS, end=DR4_END_DAYS):
    """Mock transit times.

    Visits at uniform random times, each with 1-4 transits at the two fields of view on consecutive 6 h
    revolutions. An approximation of the scanning law.

    Parameters
    ----------
    n_transits : int
    rng : numpy.random.Generator
    start, end : float
        Observing window, obs_time_rv units.

    Returns
    -------
    numpy.ndarray
        Sorted times.
    """
    offsets = np.array([0.0, FOV_SEPARATION_DAYS, SPIN_PERIOD_DAYS,
                        SPIN_PERIOD_DAYS + FOV_SEPARATION_DAYS])
    fov = np.array([1, 2, 1, 2])
    times, fovs = [], []
    while len(times) < n_transits:
        t0 = rng.uniform(start, end - 1.0)
        k = rng.integers(1, 5)
        times.extend(t0 + offsets[:k]); fovs.extend(fov[:k])
    order = np.argsort(times[:n_transits])
    return np.asarray(times[:n_transits])[order], np.asarray(fovs[:n_transits])[order]


def _transit_ids(times, fovs, rng):
    ticks = ((times - DR4_START_DAYS) * 86400e9 / OBMT_TICK_NS).astype(np.int64)
    rows = rng.integers(1, 8, len(times))
    pixels = rng.integers(0, 4096, len(times))
    return (ticks << 17) | ((fovs.astype(np.int64) - 1) << 15) | (rows << 12) | pixels


def _draw_companion(rng, primary_mass=1.0):
    """Mock binary. Log-normal period (Raghavan et al. 2010), q uniform in 0.1-1, isotropic inclination,
    e uniform in 0-0.6 and 0 below 10 d."""
    period = 10 ** np.clip(rng.normal(5.03, 2.28), 0.0, 5.0)
    q = rng.uniform(0.1, 1.0)
    e = 0.0 if period < 10 else rng.uniform(0.0, 0.6)
    sin_i = np.sqrt(1 - rng.uniform(0, 1) ** 2)
    m2 = q * primary_mass
    k = (GRAVITATIONAL_K * period ** (-1 / 3) * m2 * sin_i
         / (primary_mass + m2) ** (2 / 3) / np.sqrt(1 - e ** 2))
    return dict(period=period, semiamplitude=k, eccentricity=e,
                omega=rng.uniform(0, 2 * np.pi), mean_anomaly0=rng.uniform(0, 2 * np.pi),
                mass_ratio=q)


def make_mock_dr4(data_dir, n_field=30000, n_certified=10000, binary_fraction=0.3,
                  faint_fraction=0.5, sigma_scatter=0.18, student_t_nu=None, invalid_fraction=0.02,
                  seed=20261128, *, catalog, certified):
    """Write a DR4-format mock data set built from real paired 1.5 stars.

    Writes raw/<kind>/ for summary, cmd, epoch, nss, neighbourhood, nss_astrometry, nss_ids and vbroad,
    reference/certified_singles.parquet and truth.parquet.

    Simplifications:

    - Transit counts are twice DR3's. The cadence comes from `gaia_like_transit_times`.
    - Reported per-transit errors equal the true per-transit sigma, which scatters around exp(rv_ln_uncert) by
      sigma_scatter in ln sigma.
    - The summary error of every star uses the median-method formula on the simulated RVs.
    - rv_expected_sig_to_noise is a smooth function of G_RVS.
    - NSS SB1 orbits are the truth for strong, short-period binaries.
    - A faint_fraction of stars is moved past G_RVS 14. G and G_RVS increase by dm, parallax and
      parallax_over_error are multiplied by 10^(-0.2 dm) to keep M_G, and per-transit sigma by 10^(0.2 dm).

    Parameters
    ----------
    data_dir : path
    n_field : int
        Field stars.
    n_certified : int
        Certified singles.
    binary_fraction : float
        Fraction of field stars given a companion.
    faint_fraction : float
    sigma_scatter : float
    student_t_nu : float, optional
        Student-t per-transit noise. Default Gaussian.
    invalid_fraction : float
        Fraction of transits flagged invalid.
    seed : int
    catalog : path
        paired 1.5 catalogue (paired_v1.5_catalog.parquet).
    certified : path
        Certified-single reference (DR3 union format).

    Returns
    -------
    pathlib.Path
        data_dir.
    """
    rng = np.random.default_rng(seed)
    data_dir = Path(data_dir)
    cols = ["source_id", "bp_rp", "phot_g_mean_mag", "parallax", "parallax_over_error",
            "rv_ln_uncert", "rv_nb_transits", "grvs_magnitude_estimate",
            "rv_template_teff", "rv_template_logg", "cal_status"]
    cat = (pl.scan_parquet(catalog).select(cols)
           .filter((pl.col("cal_status") == 0) & pl.col("rv_ln_uncert").is_finite()
                   & pl.col("grvs_magnitude_estimate").is_finite()
                   & (pl.col("rv_nb_transits") >= 4))
           .collect(engine="streaming"))
    cert = pl.read_parquet(certified)
    cert_ids = set(cert["gid"].to_list())
    in_cert = cat.filter(pl.col("source_id").is_in(list(cert_ids)))
    field = cat.filter(~pl.col("source_id").is_in(list(cert_ids)))
    take_c = in_cert[np.sort(rng.choice(len(in_cert), min(n_certified, len(in_cert)), replace=False))]
    take_f = field[np.sort(rng.choice(len(field), min(n_field, len(field)), replace=False))]
    stars = pl.concat([take_c.with_columns(pl.lit(True).alias("certified")),
                       take_f.with_columns(pl.lit(False).alias("certified"))])

    summary, cmd, epochs, nss, neigh, truth = [], [], [], [], [], []
    for s in stars.iter_rows(named=True):
        dr3_id = int(s["source_id"])
        dr4_id = dr3_id + 7                      # DR4 ids differ from DR3's
        grvs = float(s["grvs_magnitude_estimate"])
        dm = 0.0
        if rng.random() < faint_fraction:
            dm = max(EPOCH_RV_MAX_GRVS + 0.2 - grvs, 0.0) + rng.uniform(0.0, 1.5)
        grvs += dm
        n_tr = max(4, int(rng.poisson(2 * s["rv_nb_transits"])))
        times, fovs = gaia_like_transit_times(n_tr, rng)
        sigma = float(np.exp(s["rv_ln_uncert"] + rng.normal(0, sigma_scatter))) * 10 ** (0.2 * dm)
        comp = None if s["certified"] or rng.random() > binary_fraction else _draw_companion(rng)
        v = 20.0 + simulate_transit_rvs(times, sigma, comp, rng, student_t_nu)
        sample_var = v.var(ddof=1)
        err = np.sqrt(np.pi / (2 * n_tr) * sample_var + RV_FLOOR ** 2)
        bright = grvs <= EPOCH_RV_MAX_GRVS
        summary.append(dict(
            source_id=dr4_id, external_apparent_grvs=grvs,
            radial_velocity_single_error=err,
            raw_rad_vel_single_error=np.sqrt(max(err ** 2 - RV_FLOOR ** 2, 0.0)),
            rv_single_method_used=1 if grvs <= 11 else 2, rv_nb_transits=n_tr,
            rv_expected_sig_to_noise=float(10 ** (-0.2 * (grvs - 14)) * 5),
            rv_time_duration=float(times[-1] - times[0]) if bright else None,
            rv_template_teff=s["rv_template_teff"], rv_template_logg=s["rv_template_logg"],
            rv_assumed_sb2=False, fraction_double_lined=0.0))
        cmd.append(dict(source_id=dr4_id, phot_g_mean_mag=s["phot_g_mean_mag"] + dm,
                        bp_rp=s["bp_rp"], parallax=s["parallax"] * 10 ** (-0.2 * dm),
                        parallax_over_error=s["parallax_over_error"] * 10 ** (-0.2 * dm),
                        ruwe=float(1 + abs(rng.normal(0, 0.05))),
                        astrometry_origin="all_source_astrometry",
                        radial_velocity_origin="all_source_rvs", has_systemic_rv=False))
        neigh.append(dict(source_id=dr4_id, dr3_source_id=dr3_id,
                          angular_distance=float(abs(rng.normal(0, 1.0))),
                          magnitude_difference=float(rng.normal(0, 0.01)), probable_match=True))
        if bright:
            invalid = rng.random(n_tr) < invalid_fraction
            epochs.append(pl.DataFrame(dict(
                source_id=np.full(n_tr, dr4_id, np.int64),
                transit_id=_transit_ids(times, fovs, rng), obs_time_rv=times,
                radial_velocity=v, radial_velocity_error=np.full(n_tr, sigma),
                raw_radial_velocity_error=np.full(n_tr, sigma),
                rv_validity_flag=~invalid,
                rv_invalid_reason=np.where(invalid, np.int64(1) << 8, np.int64(0)))))
        if comp is not None and bright and comp["period"] < 1000 \
                and comp["semiamplitude"] > 5 * sigma / np.sqrt(n_tr):
            nss.append(dict(source_id=dr4_id, solution_type="SB1", period=comp["period"],
                            eccentricity=comp["eccentricity"],
                            semi_amplitude_primary=comp["semiamplitude"],
                            semi_amplitude_secondary=None))
        truth.append(dict(source_id=dr4_id, dr3_source_id=dr3_id, certified=s["certified"],
                          is_binary=comp is not None, sigma_true=sigma, n_transits=n_tr,
                          **{f"true_{k}": (comp or {}).get(k) for k in
                             ("period", "semiamplitude", "eccentricity", "omega",
                              "mean_anomaly0", "mass_ratio")}))
    # One decoy neighbour per hundred stars, a second DR4 match that is not probable.
    for row in neigh[::100]:
        neigh.append(dict(source_id=row["source_id"] + 1, dr3_source_id=row["dr3_source_id"],
                          angular_distance=900.0, magnitude_difference=2.5, probable_match=False))
    for kind, rows in (("summary", summary), ("cmd", cmd), ("nss", nss),
                       ("neighbourhood", neigh)):
        d = data_dir / "raw" / kind
        d.mkdir(parents=True, exist_ok=True)
        pl.DataFrame(rows, infer_schema_length=None).write_parquet(d / "mock.parquet")
    d = data_dir / "raw" / "epoch"
    d.mkdir(parents=True, exist_ok=True)
    pl.concat(epochs).write_parquet(d / "mock.parquet")
    # Non-single-star astrometric parallaxes. The mock has none.
    d = data_dir / "raw" / "nss_astrometry"
    d.mkdir(parents=True, exist_ok=True)
    for t in ("nss_acceleration_astro", "nss_two_body_orbit"):
        pl.DataFrame({"source_id": pl.Series([], dtype=pl.Int64), "solution_type": pl.Series([], dtype=pl.String),
                      "parallax": pl.Series([], dtype=pl.Float64), "parallax_error": pl.Series([], dtype=pl.Float64)}
                     ).write_parquet(d / f"{t}.parquet")
    # The other non-single-star id tables. The mock has none.
    d = data_dir / "raw" / "nss_ids"
    d.mkdir(parents=True, exist_ok=True)
    from .constants import NSS_ID_TABLES
    for t in NSS_ID_TABLES:
        pl.DataFrame({"source_id": pl.Series([], dtype=pl.Int64)}).write_parquet(d / f"{t}.parquet")
    # Line broadening for the null_model stage. Every star is narrow, so none is excluded.
    d = data_dir / "raw" / "vbroad"
    d.mkdir(parents=True, exist_ok=True)
    pl.DataFrame({"source_id": [r["source_id"] for r in summary]}).with_columns(
        vbroad=pl.lit(5.0), vbroad_is_valid=pl.lit(True)).write_parquet(d / "all_source_rvs_vbroad.parquet")
    (data_dir / "reference").mkdir(parents=True, exist_ok=True)
    cert.filter(pl.col("gid").is_in(take_c["source_id"].to_list())).write_parquet(
        data_dir / "reference" / "certified_singles.parquet")
    pl.DataFrame(truth, infer_schema_length=None).write_parquet(data_dir / "truth.parquet")
    return data_dir
