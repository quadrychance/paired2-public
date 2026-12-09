"""Data directory for paired2.

$PAIRED2_DATA if set, otherwise ./data in the current working directory.
"""
import os
from pathlib import Path

DATA = Path(os.environ.get("PAIRED2_DATA", Path.cwd() / "data"))


def require(name):
    """Path of a file under ``DATA``.

    Parameters
    ----------
    name : str
        File name relative to ``DATA``.

    Returns
    -------
    pathlib.Path

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    """
    p = DATA / name
    if not p.exists():
        raise FileNotFoundError(
            f"{p} not found. Set $PAIRED2_DATA or create ./data "
            f"(missing: {name}).")
    return p
