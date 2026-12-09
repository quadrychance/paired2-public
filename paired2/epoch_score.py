"""Per-star score from epoch RVs, for external_apparent_grvs <= 14.

The statistic is q = sum w_i (v_i - vbar_w)^2 with w_i = 1 / radial_velocity_error^2. For a single star with
correct errors it is chi-squared with T - 1 degrees of freedom. The score is x = ln q and
z = Wilson-Hilferty(x, T), the paired 1.5 standardisation.

Transits used are those DPAC used for the combined RV, minus transits with rv_invalid_reason bit 6
(error above 1000 km/s) or bit 9 (CCF-shape or time-series outliers, data model p. 985). Star-level flags for
scan-angle (bit 10) and template-mismatch (bit 13) transits are kept as columns.
"""
import numpy as np
import polars as pl
from scipy import stats

from . import io
from .constants import EPOCH_RV_COLUMNS, RV_INVALID_BITS_EXCLUDED_FROM_MEAN, RV_INVALID_BIT_SCAN_ANGLE_SIGNAL



def wh_from_x(x, T):
    """Wilson-Hilferty score.

    z is standard normal for a single star with correct errors, for any T. Copied from
    paired.dof_score.wh_from_x (Chance et al. 2025, https://github.com/quadrychance/paired, MIT licence).

    Parameters
    ----------
    x : array_like
        ln q.
    T : array_like
        Number of transits.

    Returns
    -------
    numpy.ndarray
        z. NaN where x is not finite or T < 2.
    """
    x = np.asarray(x, float)
    k = np.asarray(T, float) - 1.0
    bad = ~np.isfinite(x) | ~np.isfinite(k) | (k < 1)
    k_safe = np.where(k < 1, np.nan, k)
    with np.errstate(invalid="ignore", over="ignore"):
        # (xi^2/k)^(1/3) computed in log form for stability. xi^2/k = s^2/sigma^2.
        cube = np.exp((x - np.log(k_safe)) / 3.0)
        mu = 1.0 - 2.0 / (9.0 * k_safe)
        sd = np.sqrt(2.0 / (9.0 * k_safe))
        z = (cube - mu) / sd
    return np.where(bad, np.nan, z)


def absolute_g(gmag, parallax, parallax_over_error):
    """Absolute G magnitude, as in paired 1.5.

    Parameters
    ----------
    gmag, parallax, parallax_over_error : array_like

    Returns
    -------
    numpy.ndarray
        M_G. NaN unless parallax > 0 and parallax_over_error > 5.
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((parallax > 0) & (parallax_over_error > 5),
                        gmag + 5 * np.log10(np.where(parallax > 0, parallax, np.nan)) - 10,
                        np.nan)


DROP_BITS = RV_INVALID_BITS_EXCLUDED_FROM_MEAN + (6, 9)
TEMPLATE_MISMATCH_BIT = 13
BIT9_CCF_OUTLIER = 9         # the share of a star's epoch rows with this bit (bit9_fraction) is a forest property
ERROR_SCALE_BIN_WIDTHS = {"external_apparent_grvs": 1.0, "bp_rp": 0.3, "mg": 1.5}


def _mask(bits):
    m = 0
    for b in bits:
        m |= 1 << b
    return m


# DR4 transit outlier flags (Lobel et al. 2026, sect. 3.1).
# rv_outlier_condition is 0, or 0.70-0.98 for the RV outlier test cases (IQR plus CCF quality).
# outlier_status 1-15 marks an outlier in any of the RV, Vbroad, G_RVS and CcfMax series (Table E.3).
# outlier_status -1 marks an unused transit.
OUTLIER_FLAGS = ("none", "rv", "any")


def usable_transits(epochs, outlier_flag="none"):
    """Transits that enter the score.

    Drops transits with a non-finite RV or error, and transits with an excluded-from-mean bit, bit 6 or bit 9 set
    in ``rv_invalid_reason``.

    Parameters
    ----------
    epochs : polars.LazyFrame
        Epoch rows.
    outlier_flag : {"none", "rv", "any"}
        "rv" also drops transits with ``rv_outlier_condition`` >= 0.7. "any" also drops transits with
        ``outlier_status`` != 0. Both need those columns.

    Returns
    -------
    polars.LazyFrame
    """
    drop = _mask(DROP_BITS)
    keep = (pl.col("radial_velocity").is_finite()
            & pl.col("radial_velocity_error").is_finite()
            & (pl.col("radial_velocity_error") > 0)
            & ((pl.col("rv_invalid_reason").cast(pl.Int64) & drop) == 0))
    if outlier_flag == "rv":
        keep = keep & (pl.col("rv_outlier_condition").fill_null(0) < 0.7)
    elif outlier_flag == "any":
        keep = keep & (pl.col("outlier_status").fill_null(0) == 0)
    elif outlier_flag != "none":
        raise ValueError(f"outlier_flag must be one of {OUTLIER_FLAGS}")
    return epochs.filter(keep)


def epoch_scores(data=None, batch_files=1, drop_worst=0, min_transits=0, outlier_flag="none"):
    """Score every star with epoch RVs and write ``work/epoch_scores.parquet``.

    Parameters
    ----------
    data : path, optional
        Data directory.
    batch_files : int or None
        Number of raw epoch files scored at a time. None scores all at once. Larger batches are much slower.
        A star's transits must not be split across files, which is checked.
    drop_worst : int
        Number of most deviant usable transits dropped per star before scoring. The most deviant has the largest
        w (v - vbar_w)^2, and the mean is re-estimated after each drop.
    min_transits : int
        Stars with fewer usable transits get x = z = NaN. Counted before any drop.
    outlier_flag : {"none", "rv", "any"}
        See `usable_transits`.

    Returns
    -------
    polars.DataFrame
        One row per star: source_id, n_transits (kept), n_transits_usable, q, x, z, sigma_median, time_span,
        n_post_invalid, scan_angle_flag, template_mismatch_flag and bit9_fraction (share of all the star's epoch
        rows with bit 9).
    """
    files = io.raw_files("epoch", data)
    if batch_files is None or batch_files >= len(files):
        out = _epoch_scores(data, files, drop_worst, min_transits, outlier_flag)
    else:
        _check_disjoint(files)
        from tqdm import tqdm
        chunks = [files[i:i + batch_files] for i in range(0, len(files), batch_files)]
        out = pl.concat([_epoch_scores(data, c, drop_worst, min_transits, outlier_flag) for c in tqdm(chunks, desc="epoch_scores", mininterval=10)])
    out.write_parquet(io.work_path("epoch_scores.parquet", data))
    return out


def _check_disjoint(files):
    import pyarrow.parquet as pq
    iv = []
    for f in files:
        md = pq.ParquetFile(f).metadata
        i = md.schema.names.index("source_id")
        st = [md.row_group(r).column(i).statistics for r in range(md.num_row_groups)]
        iv.append((min(x.min for x in st), max(x.max for x in st)))
    iv.sort()
    if any(b[0] <= a[1] for a, b in zip(iv, iv[1:])):
        raise ValueError("epoch files overlap in source_id; batch_files would split stars")


def drop_worst_transits(ep, k):
    """Remove each star's k most deviant transits.

    Transits are removed one at a time by largest w (v - vbar_w)^2, and vbar_w is re-estimated after each.

    Parameters
    ----------
    ep : polars.LazyFrame
        Usable transits with column w.
    k : int

    Returns
    -------
    polars.LazyFrame
    """
    for _ in range(k):
        vbar = (pl.col("w") * pl.col("radial_velocity")).sum().over("source_id") / pl.col("w").sum().over("source_id")
        c = pl.col("w") * (pl.col("radial_velocity") - vbar) ** 2
        ep = ep.filter(c.rank("ordinal", descending=True).over("source_id") > 1)
    return ep


def _epoch_scores(data, files, drop_worst=0, min_transits=0, outlier_flag="none"):
    cols = None if outlier_flag == "none" else (*EPOCH_RV_COLUMNS, "rv_outlier_condition", "outlier_status")
    ep = usable_transits(io.scan("epoch", columns=cols, data=data, files=files), outlier_flag).with_columns(
        (1.0 / pl.col("radial_velocity_error") ** 2).alias("w"),
        pl.len().over("source_id").alias("n_transits_usable"))
    ep = drop_worst_transits(ep, drop_worst)
    reason = pl.col("rv_invalid_reason").cast(pl.Int64)
    mean = ep.group_by("source_id").agg(
        ((pl.col("w") * pl.col("radial_velocity")).sum() / pl.col("w").sum()).alias("vbar"))
    per = (ep.join(mean, on="source_id")
             .group_by("source_id")
             .agg(pl.len().alias("n_transits"),
                  pl.col("n_transits_usable").first(),
                  (pl.col("w") * (pl.col("radial_velocity") - pl.col("vbar")) ** 2).sum().alias("q"),
                  pl.col("radial_velocity_error").median().alias("sigma_median"),
                  (pl.col("obs_time_rv").max() - pl.col("obs_time_rv").min()).alias("time_span"),
                  (~pl.col("rv_validity_flag").cast(pl.Boolean)).sum().alias("n_post_invalid"),
                  ((reason & (1 << RV_INVALID_BIT_SCAN_ANGLE_SIGNAL)) != 0).any().alias("scan_angle_flag"),
                  ((reason & (1 << TEMPLATE_MISMATCH_BIT)) != 0).any().alias("template_mismatch_flag"))
             .collect(engine="streaming"))
    q = per["q"].to_numpy()
    n = per["n_transits"].to_numpy().astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.where(q > 0, np.log(np.where(q > 0, q, np.nan)), np.nan)
    z = wh_from_x(x, n)
    few = per["n_transits_usable"].to_numpy() < min_transits
    x, z = np.where(few, np.nan, x), np.where(few, np.nan, z)
    out = per.with_columns(pl.Series("x", x), pl.Series("z", z))
    flagged = (io.scan("epoch", data=data, files=files).group_by("source_id")
                 .agg(((pl.col("rv_invalid_reason").cast(pl.Int64) & (1 << BIT9_CCF_OUTLIER)) != 0)
                      .mean().alias("bit9_fraction"))
                 .collect(engine="streaming"))
    return out.join(flagged, on="source_id", how="left")


def error_scale(q, n_transits):
    """Factor f by which single stars' scatter exceeds their reported errors.

    For a single star q ~ f^2 chi2(T - 1). The median over stars of q / median(chi2(T - 1)) estimates f^2.

    Parameters
    ----------
    q : array_like
    n_transits : array_like

    Returns
    -------
    f, lo, hi : float
        f and its 68% interval from the order statistics of the median.
    """
    q = np.asarray(q, float)
    k = np.asarray(n_transits, float) - 1
    ok = np.isfinite(q) & (k >= 1)
    r = np.sort(q[ok] / stats.chi2.median(k[ok]))
    n = len(r)
    if n == 0:
        return np.nan, np.nan, np.nan
    half = 0.5 * np.sqrt(n)
    lo = int(max(np.floor(n / 2 - half), 0))
    hi = int(min(np.ceil(n / 2 + half), n - 1))
    return float(np.sqrt(np.median(r))), float(np.sqrt(r[lo])), float(np.sqrt(r[hi]))


def error_scale_table(ref, widths=ERROR_SCALE_BIN_WIDTHS, min_stars=30):
    """`error_scale` per bin of the given columns.

    Parameters
    ----------
    ref : polars.DataFrame
        Certified singles with q, n_transits and the bin columns.
    widths : dict
        Bin width per column. The lower edge goes in ``<column>_lo``.
    min_stars : int
        Bins with fewer stars are dropped.

    Returns
    -------
    polars.DataFrame
    """
    cols = list(widths)
    keys = [f"{c}_lo" for c in cols]
    d = ref.filter(pl.col("q").is_finite() & (pl.col("n_transits") >= 2)
                   & pl.all_horizontal([pl.col(c).is_finite() for c in cols]))
    d = d.with_columns([((pl.col(c) / w).floor() * w).alias(f"{c}_lo") for c, w in widths.items()])
    rows = []
    for key, g in d.group_by(keys):
        if g.height < min_stars:
            continue
        f, lo, hi = error_scale(g["q"].to_numpy(), g["n_transits"].to_numpy())
        rows.append(dict(zip(keys, key), n=g.height, error_scale=f,
                         error_scale_lo=lo, error_scale_hi=hi))
    schema = {**{k: pl.Float64 for k in keys}, "n": pl.Int64, "error_scale": pl.Float64,
              "error_scale_lo": pl.Float64, "error_scale_hi": pl.Float64}
    return pl.DataFrame(rows, schema=schema).sort(keys)
