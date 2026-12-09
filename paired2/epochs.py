"""Per-transit RV handling. Decodes transit_id and selects transits.

The transit_id bit layout is from the DR4 draft data model, p. 974 (Portell et al. 2020).
"""
import numpy as np

from .constants import RV_INVALID_BITS_EXCLUDED_FROM_MEAN

OBMT_TICK_NS = 204800


def onboard_mission_time_ns(transit_id):
    """On-board mission time of each transit.

    Parameters
    ----------
    transit_id : array_like of int

    Returns
    -------
    numpy.ndarray of int
        Time in ns.
    """
    t = np.asarray(transit_id, dtype=np.int64)
    return OBMT_TICK_NS * ((t >> 17) & 0x000003FFFFFFFFFF)


def field_of_view(transit_id):
    """Field of view of each transit.

    Parameters
    ----------
    transit_id : array_like of int

    Returns
    -------
    numpy.ndarray of int
        1 for preceding, 2 for following.
    """
    t = np.asarray(transit_id, dtype=np.int64)
    return 1 + ((t >> 15) & 0x03)


def ccd_row(transit_id):
    """CCD row of each transit.

    Parameters
    ----------
    transit_id : array_like of int

    Returns
    -------
    numpy.ndarray of int
        Row number, 1 to 7.
    """
    t = np.asarray(transit_id, dtype=np.int64)
    return (t >> 12) & 0x07


def af1_across_scan_pixel(transit_id):
    """Across-scan reference acquisition pixel in strip AF1.

    Parameters
    ----------
    transit_id : array_like of int

    Returns
    -------
    numpy.ndarray of int
    """
    t = np.asarray(transit_id, dtype=np.int64)
    return t & 0x0FFF


def excluded_from_mean(rv_invalid_reason):
    """Whether DPAC excluded each transit from the combined RV.

    Parameters
    ----------
    rv_invalid_reason : array_like of int

    Returns
    -------
    numpy.ndarray of bool
    """
    r = np.asarray(rv_invalid_reason, dtype=np.int64)
    mask = 0
    for bit in RV_INVALID_BITS_EXCLUDED_FROM_MEAN:
        mask |= 1 << bit
    return (r & mask) != 0
