"""Forward model: the probability that a companion around a catalogue star gives p_single below a threshold.

Each companion is injected on the star's own transits and scored through the catalogue chain
(completeness.Completeness). Build the Completeness for your stars with ``completeness.load(data, targets)``
and pass row indices into its targets.
"""
import numpy as np

from .likelihood import K_GRID, orbit_prior

THRESHOLD = 0.005


def flag_probability(comp, rows, period, semiamplitude, eccentricity=0.0, n_draws=200, threshold=THRESHOLD,
                     rng=None):
    """Flag outcome (1 if p_single < threshold, else 0) of each injected companion. Argument of periastron and
    phase are random.

    Parameters
    ----------
    comp : completeness.Completeness
    rows : int or numpy.ndarray of int
        Target rows. Each gets n_draws injections.
    period, semiamplitude, eccentricity : float or numpy.ndarray
        Days, km/s. Scalars or arrays of length len(rows) * n_draws, in row-major order.
    n_draws : int
    threshold : float
    rng : numpy.random.Generator, optional

    Returns
    -------
    numpy.ndarray
        Shape (len(rows), n_draws). NaN for stars with fewer than completeness.MIN_TRANSITS usable transits.
    """
    rng = rng or np.random.default_rng()
    rows = np.atleast_1d(rows)
    r = np.repeat(rows, n_draws)
    n = len(r)
    P, K, e = (np.broadcast_to(np.asarray(v, float), n).copy() for v in (period, semiamplitude, eccentricity))
    p = comp.p_single(r, P, K, e, rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n), rng)
    return np.where(np.isfinite(p), (p < threshold).astype(float), np.nan).reshape(len(rows), n_draws)


def detection_probability(comp, rows, period, semiamplitude, eccentricity=0.0, n_draws=200, threshold=THRESHOLD,
                          rng=None):
    """Probability that a companion of given period, K and eccentricity gives p_single < threshold,
    averaged over argument of periastron and phase.

    Parameters
    ----------
    See `flag_probability`.

    Returns
    -------
    numpy.ndarray
        Shape (len(rows),).
    """
    return flag_probability(comp, rows, period, semiamplitude, eccentricity, n_draws, threshold, rng).mean(1)


def detection_curve(comp, rows, k_grid=K_GRID, n_draws=200, threshold=THRESHOLD, rng=None):
    """Detection probability at each K, with period, eccentricity, argument of periastron and phase drawn
    from likelihood.orbit_prior.

    Parameters
    ----------
    comp : completeness.Completeness
    rows : int or numpy.ndarray of int
    k_grid : numpy.ndarray
        km/s.
    n_draws : int
        Orbits per star and K.
    threshold : float
    rng : numpy.random.Generator, optional

    Returns
    -------
    numpy.ndarray
        Shape (len(rows), len(k_grid)).
    """
    rng = rng or np.random.default_rng()
    rows = np.atleast_1d(rows)
    r = np.repeat(rows, len(k_grid) * n_draws)
    K = np.tile(np.repeat(k_grid, n_draws), len(rows))
    P, e, om, ph = orbit_prior(len(r), rng)
    p = comp.p_single(r, P, K, e, om, ph, rng)
    f = np.where(np.isfinite(p), (p < threshold).astype(float), np.nan)
    return f.reshape(len(rows), len(k_grid), n_draws).mean(-1)


def upper_limit(curve, k_grid=K_GRID, probability=0.9):
    """Smallest K detected with at least the given probability.

    Parameters
    ----------
    curve : numpy.ndarray
        Output of `detection_curve` for one star.
    k_grid : numpy.ndarray
    probability : float

    Returns
    -------
    float
        inf if no K reaches the probability. NaN if the curve is not finite.
    """
    curve = np.asarray(curve, float)
    if not np.isfinite(curve).all():
        return np.nan
    above = curve >= probability
    return float(k_grid[np.argmax(above)]) if above.any() else np.inf


__all__ = ["flag_probability", "detection_probability", "detection_curve", "upper_limit"]
