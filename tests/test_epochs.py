"""transit_id decoding, transit exclusion bits, error-scale estimator.

No pytest dependency:
    python tests/test_epochs.py
"""
import numpy as np

from paired2.epochs import (OBMT_TICK_NS, af1_across_scan_pixel, ccd_row,
                            excluded_from_mean, field_of_view,
                            onboard_mission_time_ns)
from paired2.epoch_score import error_scale


def encode(obmt_ticks, fov, row, pixel):
    return (obmt_ticks << 17) | ((fov - 1) << 15) | (row << 12) | pixel


def test_transit_id_round_trip():
    ticks = np.array([1, 123456789, 2**41], dtype=np.int64)
    fov = np.array([1, 2, 2])
    row = np.array([1, 4, 7])
    pixel = np.array([0, 1001, 0x0FFF])
    tid = encode(ticks, fov, row, pixel)
    assert np.array_equal(onboard_mission_time_ns(tid), OBMT_TICK_NS * ticks)
    assert np.array_equal(field_of_view(tid), fov)
    assert np.array_equal(ccd_row(tid), row)
    assert np.array_equal(af1_across_scan_pixel(tid), pixel)


def test_excluded_from_mean():
    reasons = np.array([0, 1 << 3, 1 << 8, 1 << 15, 1 << 62, 1 << 9,
                        (1 << 9) | (1 << 8)], dtype=np.int64)
    expected = np.array([False, True, True, True, True, False, True])
    assert np.array_equal(excluded_from_mean(reasons), expected)


def test_error_scale():
    """q = f^2 chi2(T - 1) with mixed transit counts: f recovered inside
    its interval, and the interval about the right width."""
    rng = np.random.default_rng(3)
    hits = 0
    for f_true in (1.0, 1.2, 1.5):
        T = rng.integers(5, 80, 20000)
        q = f_true ** 2 * rng.chisquare(T - 1)
        f, lo, hi = error_scale(q, T)
        assert abs(f - f_true) < 0.02, (f_true, f)
        hits += lo <= f_true <= hi
    assert hits >= 2
    q = rng.chisquare(29, 5000)
    q[:100] *= 50                      # 2% companions among the singles
    assert abs(error_scale(q, np.full(5000, 30))[0] - 1) < 0.02


if __name__ == "__main__":
    test_transit_id_round_trip()
    test_excluded_from_mean()
    test_error_scale()
    print("ok")
