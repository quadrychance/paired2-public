"""Data layout and table readers.

Layout under DATA (see paths.py)::

    raw/<kind>/     input tables. Any mix of .parquet, .csv(.gz), .ecsv(.gz), .fits and .vot/.xml. Kinds read
                    through scan() are summary (all_source_rvs), cmd
                    (gaia_source), epoch (rvs_epoch_parameters_single), nss (nss_two_body_orbit) and
                    neighbourhood (dr3_neighbourhood). raw/nss_ids, raw/nss_astrometry and raw/vbroad are read
                    directly by the stages that use them.
    work/           stage outputs (parquet)
    out/            catalogue, logs and checks
"""
from pathlib import Path

import polars as pl

from .constants import (CMD_COLUMNS, EPOCH_RV_COLUMNS, NEIGHBOURHOOD_COLUMNS,
                        NSS_COLUMNS, SUMMARY_RV_COLUMNS)
from .paths import DATA

KIND_COLUMNS = {
    "summary": SUMMARY_RV_COLUMNS,
    "cmd": CMD_COLUMNS,
    "epoch": EPOCH_RV_COLUMNS,
    "nss": NSS_COLUMNS,
    "neighbourhood": NEIGHBOURHOOD_COLUMNS,
}


def raw_dir(kind, data=None):
    """Directory of one input kind.

    Parameters
    ----------
    kind : str
        Input kind, e.g. "summary" or "epoch".
    data : path, optional
        Data directory. Default ``paths.DATA``.

    Returns
    -------
    pathlib.Path
        ``DATA/raw/<kind>``.
    """
    return Path(data or DATA) / "raw" / kind


def work_path(name, data=None):
    """Path of a stage output. Creates ``DATA/work`` if needed.

    Parameters
    ----------
    name : str
        File name.
    data : path, optional
        Data directory. Default ``paths.DATA``.

    Returns
    -------
    pathlib.Path
        ``DATA/work/<name>``.
    """
    p = Path(data or DATA) / "work" / name
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def out_path(name, data=None):
    """Path of a catalogue, log or check file. Creates ``DATA/out`` if needed.

    Parameters
    ----------
    name : str
        File name.
    data : path, optional
        Data directory. Default ``paths.DATA``.

    Returns
    -------
    pathlib.Path
        ``DATA/out/<name>``.
    """
    p = Path(data or DATA) / "out" / name
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def _scan_one(path):
    name = path.name.lower()
    if name.endswith(".parquet"):
        return pl.scan_parquet(path)
    if name.endswith((".csv", ".csv.gz", ".ecsv", ".ecsv.gz")):
        return pl.scan_csv(path, comment_prefix="#", null_values=["", "null", "NULL"])
    if name.endswith((".fits", ".fits.gz", ".vot", ".xml", ".vot.gz")):
        from astropy.table import Table
        t = Table.read(path)
        return pl.from_pandas(t.to_pandas()).lazy()
    raise ValueError(f"unsupported file type: {path}")


def raw_files(kind, data=None):
    """Input files of one kind, sorted, without hidden files.

    Parameters
    ----------
    kind : str
        Input kind.
    data : path, optional
        Data directory. Default ``paths.DATA``.

    Returns
    -------
    list of pathlib.Path
    """
    d = raw_dir(kind, data)
    return sorted(p for p in d.glob("*") if p.is_file() and not p.name.startswith("."))


def scan(kind, columns=None, data=None, files=None):
    """Lazy table over the input files of one kind.

    Float32 columns are cast to Float64.

    Parameters
    ----------
    kind : str
        Input kind. Selects the default columns from ``KIND_COLUMNS``.
    columns : sequence of str, optional
        Columns to keep instead of the default ones.
    data : path, optional
        Data directory. Default ``paths.DATA``.
    files : sequence of path, optional
        Read only these files.

    Returns
    -------
    polars.LazyFrame

    Raises
    ------
    FileNotFoundError
        If there are no input files.
    KeyError
        If a file lacks one of the columns.
    """
    d = raw_dir(kind, data)
    files = raw_files(kind, data) if files is None else list(files)
    if not files:
        raise FileNotFoundError(f"no input files in {d}")
    want = list(columns or KIND_COLUMNS[kind])
    frames = []
    for f in files:
        lf = _scan_one(f)
        have = set(lf.collect_schema().names())
        missing = [c for c in want if c not in have]
        if missing:
            raise KeyError(f"{f} lacks columns {missing}")
        schema = lf.collect_schema()
        # DR4 files store RVs and errors as Float32. Scores are summed in Float64.
        frames.append(lf.select([pl.col(c).cast(pl.Float64) if schema[c] == pl.Float32 else pl.col(c)
                                 for c in want]))
    return pl.concat(frames, how="vertical_relaxed")
