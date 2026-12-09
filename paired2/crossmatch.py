"""DR4 to DR3 source matching through dr3_neighbourhood.

DR3 source_ids must not be used as DR4 ids (DR4 content page, table 07.03). The matching carries the
certified-single reference, which is keyed on DR3 ids, to DR4.
"""
import polars as pl

from . import io
from pathlib import Path

from .constants import CERTIFIED_MAX_FDL, CERTIFIED_MAX_RUWE, NSS_ID_TABLES


def resolve(neighbourhood):
    """One DR4 source per DR3 source.

    Uses probable matches only and takes the nearest. DR3 sources whose best match is shared with another DR3
    source are dropped.

    Parameters
    ----------
    neighbourhood : polars.DataFrame
        dr3_neighbourhood rows.

    Returns
    -------
    matched : polars.DataFrame
        dr3_source_id, source_id, angular_distance.
    counts : dict
    """
    nb = neighbourhood.filter(pl.col("probable_match").cast(pl.Boolean))
    best = (nb.sort("angular_distance")
              .group_by("dr3_source_id", maintain_order=True).first())
    shared = best.group_by("source_id").len().filter(pl.col("len") > 1)["source_id"]
    out = best.filter(~pl.col("source_id").is_in(shared.to_list()))
    counts = dict(dr3_with_probable_match=best.height,
                  dropped_shared_dr4_match=best.height - out.height)
    return out.select("dr3_source_id", "source_id", "angular_distance"), counts


def match_same_id(cert, data=None):
    """Match by equal source_id, for use without dr3_neighbourhood.

    DR3 ids are not guaranteed to carry over, so the G difference of matched pairs is reported. No cut is applied.

    Parameters
    ----------
    cert : polars.DataFrame
        Certified singles with gid and phot_g_mean_mag.
    data : path, optional
        Data directory.

    Returns
    -------
    matched : polars.DataFrame
    counts : dict
    """
    dr4 = (io.scan("cmd", data=data).select("source_id", "phot_g_mean_mag")
             .join(io.scan("summary", data=data).select("source_id"), on="source_id", how="semi")
             .collect())
    m = (cert.select(pl.col("gid").cast(pl.Int64).alias("source_id"),
                     pl.col("phot_g_mean_mag").alias("g_dr3"))
             .join(dr4, on="source_id", how="inner"))
    dg = (m["phot_g_mean_mag"] - m["g_dr3"]).abs()
    counts = dict(match="same source_id (no raw/neighbourhood)",
                  abs_delta_g_median=dg.median(), abs_delta_g_over_0p1=int((dg > 0.1).sum()),
                  abs_delta_g_over_0p5=int((dg > 0.5).sum()))
    out = m.select(pl.col("source_id").alias("dr3_source_id"), "source_id",
                   pl.lit(None, pl.Float64).alias("angular_distance"))
    return out, counts


def dr4_nss_ids(data=None):
    """source_ids with a solution in a DR4 non-single-star table.

    Parameters
    ----------
    data : path, optional
        Data directory. Reads raw/nss and raw/nss_ids/<table>.parquet for each of ``NSS_ID_TABLES``.

    Returns
    -------
    dict of polars.Series
        source_ids per table.

    Raises
    ------
    FileNotFoundError
        If a table is missing.
    """
    ids = {"two_body": io.scan("nss", columns=["source_id"], data=data).collect()["source_id"]}
    missing = []
    for t in NSS_ID_TABLES:
        f = io.raw_dir("nss_ids", data) / f"{t}.parquet"
        if f.exists():
            ids[t] = pl.read_parquet(f, columns=["source_id"])["source_id"]
        else:
            missing.append(str(f))
    if missing:
        raise FileNotFoundError(f"missing DR4 non-single-star id tables {missing}")
    return ids


def drop_dr4_binaries(ref, data=None):
    """Remove certified singles that DR4 shows to be binaries.

    The criteria are listed in ``constants.py`` above ``CERTIFIED_MAX_RUWE``. astro_known and astro_ok are
    recomputed from DR4.

    Parameters
    ----------
    ref : polars.DataFrame
        Certified singles with DR4 source_id.
    data : path, optional
        Data directory.

    Returns
    -------
    kept : polars.DataFrame
    counts : dict
        Stars removed per criterion.
    """
    ev = (io.scan("cmd", data=data)
            .select("source_id", "ruwe", "astrometry_origin", "radial_velocity_origin", "has_systemic_rv")
            .join(ref.select("source_id").lazy(), on="source_id", how="semi").collect())
    sb = (io.scan("summary", data=data).select("source_id", "rv_assumed_sb2", "fraction_double_lined")
            .join(ref.select("source_id").lazy(), on="source_id", how="semi").collect())
    ev = ev.join(sb, on="source_id", how="full", coalesce=True)
    rv_orbit = (pl.col("radial_velocity_origin").fill_null("all_source_rvs") != "all_source_rvs") \
        | pl.col("has_systemic_rv").cast(pl.Boolean).fill_null(False)
    astro_nss = pl.col("astrometry_origin").cast(pl.String).fill_null("").str.starts_with("nss")
    high_ruwe = pl.col("ruwe") > CERTIFIED_MAX_RUWE
    double = pl.col("rv_assumed_sb2").cast(pl.Boolean).fill_null(False) \
        | (pl.col("fraction_double_lined") > CERTIFIED_MAX_FDL).fill_null(False)
    nss = dr4_nss_ids(data)
    in_nss = {k: pl.col("source_id").is_in(v.implode()) for k, v in nss.items()}
    ev = ev.with_columns(rv_orbit.alias("rv_orbit"), astro_nss.alias("astro_nss"),
                         high_ruwe.fill_null(False).alias("high_ruwe"), double.alias("double_lined"),
                         *[e.alias(f"nss_{k}") for k, e in in_nss.items()])
    nss_cols = [f"nss_{k}" for k in nss]
    ev = ev.with_columns((pl.any_horizontal(nss_cols) if nss_cols else pl.lit(False)).alias("in_dr4_nss"))
    bad = ev.filter(pl.col("rv_orbit") | pl.col("astro_nss") | pl.col("high_ruwe")
                    | pl.col("double_lined") | pl.col("in_dr4_nss"))
    counts = dict(dropped_dr4_rv_orbit=int(ev["rv_orbit"].sum()), dropped_dr4_astrometric_nss=int(ev["astro_nss"].sum()),
                  dropped_ruwe=int(ev["high_ruwe"].sum()), dropped_double_lined=int(ev["double_lined"].sum()),
                  **{f"dropped_{c}": int(ev[c].sum()) for c in nss_cols},
                  dropped_dr4_binary_any=bad.height)
    kept = ref.join(bad.select("source_id"), on="source_id", how="anti")
    known = ev.select("source_id", pl.col("ruwe").is_not_null().alias("astro_known_dr4"))
    kept = (kept.join(known, on="source_id", how="left")
                .with_columns(pl.col("astro_known_dr4").fill_null(False).alias("astro_known"))
                .with_columns(pl.col("astro_known").alias("astro_ok"))
                .drop("astro_known_dr4"))
    counts.update(astro_ok_dr3=int(ref["astro_ok"].fill_null(False).sum()) if "astro_ok" in ref.columns else None,
                  astro_ok_dr4=int(kept["astro_ok"].sum()))
    return kept, counts


def certified_reference(certified_path, data=None):
    """Certified singles with DR4 ids, known binaries removed. Writes ``work/certified_dr4.parquet``.

    Parameters
    ----------
    certified_path : path
        Certified-single reference in DR3 union format, keyed on gid.
    data : path, optional
        Data directory.

    Returns
    -------
    ref : polars.DataFrame
    counts : dict
        Match and removal counts.

    Raises
    ------
    RuntimeError
        If no certified single matches a DR4 source.
    """
    cert = pl.read_parquet(certified_path)
    ids = cert.select(pl.col("gid").cast(pl.Int64).alias("dr3_source_id")).unique().lazy()
    try:
        nb = (io.scan("neighbourhood", data=data)
                .join(ids, on="dr3_source_id", how="semi").collect(engine="streaming"))
        matched, counts = resolve(nb)
    except FileNotFoundError:
        matched, counts = match_same_id(cert, data)
    ref = (cert.rename({"gid": "dr3_source_id"})
               .join(matched, on="dr3_source_id", how="inner"))
    counts.update(certified_in=cert.height, certified_matched=ref.height)
    ref, dropped = drop_dr4_binaries(ref, data)
    counts.update(dropped)
    if ref.height == 0:
        raise RuntimeError("no certified single matched a DR4 source")
    ref.write_parquet(io.work_path("certified_dr4.parquet", data))
    return ref, counts
