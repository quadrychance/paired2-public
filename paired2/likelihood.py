"""Per-star likelihood of p_single over companion semi-amplitude K.

p_single is uniform for single stars, so its density under a companion of semi-amplitude K is the likelihood
ratio L(K) = f_K(x) / f_0(x), with x = -log10 p_single and f_0(x) = ln(10) 10^-x. f_K is measured by injecting
companions into a grid of representative catalogue stars (completeness.Completeness) and smoothing the
resulting x with a Gaussian kernel. Injections that land at the forest floor (p_single at the catalogue
minimum) are kept as a separate probability. A catalogue star uses the mean density of its nearest grid stars
in (log n_transits, time_span, G_RVS, log rel, BP-RP).

At each K the orbit is drawn from `orbit_prior`. The grid is built by the pipeline stage likelihood_grid and
stored in work/likelihood_grid.npz.
"""
import time
from dataclasses import dataclass

import numpy as np
import polars as pl

from . import completeness, io

K_GRID = np.geomspace(0.3, 100.0, 32)                # km/s
X_GRID = np.arange(0, 8.0001, 0.05)                  # x = -log10 p_single
BANDWIDTH = 0.1                                      # kernel width in x
N_NEIGHBOURS = 8
GRID_VARS = ("log_n", "time_span", "external_apparent_grvs", "log_rel", "bp_rp")
GRID_COLUMNS = ("source_id", "bp_rp", "mg", "phot_g_mean_mag", "external_apparent_grvs", "n_transits", "sigma",
                "bit9_fraction", "time_span")
SUBSAMPLE = 500_000                                  # catalogue stars the grid is drawn from


def orbit_prior(n, rng):
    """Orbits at fixed K. Period from the Raghavan et al. (2010) log-normal, at least 0.3 d. Eccentricity
    uniform on [0, 0.9]. Argument of periastron and phase uniform.

    Parameters
    ----------
    n : int
    rng : numpy.random.Generator

    Returns
    -------
    period, ecc, omega, phase : numpy.ndarray
    """
    period = np.maximum(10 ** rng.normal(5.03, 2.28, n), 0.3)
    return period, rng.uniform(0, 0.9, n), rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)


def _with_grid_vars(d):
    return d.with_columns(log_n=pl.col("n_transits").log(), log_rel=pl.col("rel").log())


def catalogue(data):
    """Catalogue stars that can get a likelihood: p_single finite, at least completeness.MIN_TRANSITS transits
    and all grid variables finite.

    Parameters
    ----------
    data : path

    Returns
    -------
    polars.DataFrame
    """
    c = (pl.scan_parquet(io.work_path("pvalues_epoch.parquet", data)).select(GRID_COLUMNS)
         .join(pl.scan_parquet(io.work_path("p_single_epoch.parquet", data)).select("source_id", "rel", "p_single"),
               on="source_id")
         .filter(pl.col("n_transits") >= completeness.MIN_TRANSITS)
         .pipe(_with_grid_vars)
         .collect())
    return c.filter(pl.all_horizontal(pl.col(list(GRID_VARS) + ["p_single"]).is_finite())).sort("source_id")


def inject(comp, n_per, rng, chunk=500, log=None):
    """p_single of injections at every K_GRID value.

    Parameters
    ----------
    comp : completeness.Completeness
    n_per : int
        Injections per star and K.
    rng : numpy.random.Generator
    chunk : int
        Stars per batch.
    log : callable, optional
        Called with a progress string after each batch.

    Returns
    -------
    numpy.ndarray
        Shape (n_star, len(K_GRID), n_per). NaN for stars with fewer than completeness.MIN_TRANSITS usable
        transits.
    """
    out = np.full((comp.targets.height, len(K_GRID), n_per), np.nan)
    usable = np.flatnonzero(comp.n >= completeness.MIN_TRANSITS)
    t0 = time.time()
    for c0 in range(0, len(usable), chunk):
        u = usable[c0:c0 + chunk]
        rows = np.repeat(u, len(K_GRID) * n_per)
        K = np.tile(np.repeat(K_GRID, n_per), len(u))
        P, e, om, ph = orbit_prior(len(rows), rng)
        out[u] = comp.p_single(rows, P, K, e, om, ph, rng, response=True).reshape(len(u), len(K_GRID), n_per)
        if log:
            log(f"{min(c0 + chunk, len(usable))}/{len(usable)} stars, {time.time() - t0:.0f} s")
    return out


def density_tables(p, floor):
    """Kernel density in x on X_GRID and the probability of landing at the floor.

    Parameters
    ----------
    p : numpy.ndarray
        Injected p_single, shape (n_star, n_K, n_per).
    floor : float
        Smallest p_single in the catalogue.

    Returns
    -------
    dens : numpy.ndarray
        Shape (n_star, n_K, len(X_GRID)). Integrates to the fraction of injections above the floor.
    p_floor : numpy.ndarray
        Shape (n_star, n_K).
    """
    at_floor = p <= floor * (1 + 1e-9)
    x = -np.log10(np.where(at_floor | ~np.isfinite(p), np.nan, p))
    n = np.isfinite(p).sum(-1)
    p_floor = at_floor.sum(-1) / np.maximum(n, 1)
    dens = np.zeros(p.shape[:2] + (len(X_GRID),), np.float32)
    g = X_GRID[None, :]
    for i in range(p.shape[0]):
        for k in range(p.shape[1]):
            xi = x[i, k][np.isfinite(x[i, k])][:, None]
            if n[i, k] == 0 or len(xi) == 0:
                continue
            ker = np.exp(-0.5 * ((g - xi) / BANDWIDTH) ** 2) + np.exp(-0.5 * ((g + xi) / BANDWIDTH) ** 2)
            dens[i, k] = ker.sum(0) / (len(xi) * BANDWIDTH * np.sqrt(2 * np.pi)) * (len(xi) / n[i, k])
    return dens, p_floor


def build_grid(data, n_grid=10_000, n_injections=200, seed=32, log=print):
    """Inject into a grid of catalogue stars and write work/likelihood_grid.npz.

    Grid stars are drawn without replacement from a random subsample of the catalogue, with weights
    proportional to r^5, where r is the distance to the 50th neighbour in the standardised grid variables.
    This spreads the grid evenly over the five variables.

    Parameters
    ----------
    data : path
    n_grid : int
    n_injections : int
        Per grid star and K.
    seed : int
    log : callable
    """
    from sklearn.neighbors import KDTree
    rng = np.random.default_rng(seed)
    cat = catalogue(data)
    floor = float(cat["p_single"].min())
    sub = cat.sample(min(SUBSAMPLE, cat.height), seed=1)
    X = sub.select(GRID_VARS).to_numpy()
    mu, sd = X.mean(0), X.std(0)
    Z = (X - mu) / sd
    r50 = KDTree(Z).query(Z, k=51)[0][:, -1]
    w = r50 ** len(GRID_VARS)
    grid = sub[rng.choice(sub.height, min(n_grid, sub.height), replace=False, p=w / w.sum())]
    comp = completeness.load(data, grid.select(list(GRID_COLUMNS) + ["rel"]))
    p = inject(comp, n_injections, rng, log=log)
    dens, p_floor = density_tables(p, floor)
    np.savez_compressed(io.work_path("likelihood_grid.npz", data), source_id=grid["source_id"].to_numpy(),
                        Z=(grid.select(GRID_VARS).to_numpy() - mu) / sd, mu=mu, sd=sd, vars=np.array(GRID_VARS),
                        K=K_GRID, x=X_GRID, dens=dens, p_floor=p_floor, floor=floor,
                        usable=np.isfinite(p).any((1, 2)), n_injections=n_injections)
    return dict(grid_stars=grid.height, usable=int(np.isfinite(p).any((1, 2)).sum()), floor=floor,
                injections=int(np.isfinite(p).sum()))


@dataclass
class Grid:
    """The tabulated likelihood grid. Load with `Grid.load`."""
    Z: np.ndarray
    mu: np.ndarray
    sd: np.ndarray
    dens: np.ndarray
    p_floor: np.ndarray
    floor: float
    n_injections: int

    @classmethod
    def load(cls, data):
        """Read work/likelihood_grid.npz.

        Parameters
        ----------
        data : path

        Returns
        -------
        Grid
        """
        g = np.load(io.work_path("likelihood_grid.npz", data))
        ok = g["usable"]
        return cls(g["Z"][ok], g["mu"], g["sd"], g["dens"][ok], g["p_floor"][ok], float(g["floor"]),
                   int(g["n_injections"]))

    def tables(self, stars):
        """Mean density table and floor probability of each star's nearest grid stars, with the density floor
        applied.

        The density floor is half the peak density of one injection, 0.5 / (n_injections bandwidth sqrt(2 pi)).
        The floor probability is at least 0.5 / n_injections.

        Parameters
        ----------
        stars : polars.DataFrame
            n_transits, time_span, external_apparent_grvs, rel and bp_rp.

        Returns
        -------
        dens : numpy.ndarray
            Shape (n_star, len(K_GRID), len(X_GRID)).
        p_floor : numpy.ndarray
            Shape (n_star, len(K_GRID)).
        """
        from sklearn.neighbors import KDTree
        Zs = (_with_grid_vars(stars).select(GRID_VARS).to_numpy() - self.mu) / self.sd
        nb = KDTree(self.Z).query(Zs, k=N_NEIGHBOURS)[1]
        d_min = 0.5 / (self.n_injections * BANDWIDTH * np.sqrt(2 * np.pi))
        return (np.maximum(self.dens[nb].mean(1), d_min),
                np.maximum(self.p_floor[nb].mean(1), 0.5 / self.n_injections))

    def log_likelihood(self, stars):
        """ln L(K) on K_GRID for each star, relative to no companion.

        Parameters
        ----------
        stars : polars.DataFrame
            p_single, n_transits, time_span, external_apparent_grvs, rel and bp_rp.

        Returns
        -------
        numpy.ndarray
            Shape (n_star, len(K_GRID)). NaN where p_single or a grid variable is not finite.
        """
        dens, pf = self.tables(stars.fill_nan(None).fill_null(1.0))
        x = -np.log10(stars["p_single"].to_numpy())
        at_floor = x >= -np.log10(self.floor) - 1e-9
        fx = np.empty(dens.shape[:2])
        for k in range(dens.shape[1]):
            fx[:, k] = [np.interp(xi, X_GRID, dens[i, k]) for i, xi in enumerate(x)]
        ll = np.log(fx) - (np.log(np.log(10)) - x * np.log(10))[:, None]
        llf = np.log(pf) - np.log(self.floor)
        out = np.where(at_floor[:, None], llf, ll)
        bad = ~np.isfinite(_with_grid_vars(stars).select(list(GRID_VARS) + ["p_single"]).to_numpy()).all(1)
        out[bad] = np.nan
        return out


def posterior_percentiles(log_like, k_grid=K_GRID, levels=(0.05, 0.16, 0.5, 0.84, 0.95)):
    """K percentiles under a log-uniform prior on K. Grid points are bin centres in ln K.

    Parameters
    ----------
    log_like : numpy.ndarray
        ln L on k_grid, shape (len(k_grid),).
    k_grid : numpy.ndarray
    levels : sequence of float

    Returns
    -------
    numpy.ndarray
    """
    post = np.exp(log_like - log_like.max())
    post /= post.sum()
    lk = np.log(k_grid)
    half = 0.5 * (lk[1] - lk[0])
    edges = np.concatenate([[lk[0] - half], lk + half])
    cdf = np.concatenate([[0.0], np.cumsum(post)])
    return np.exp(np.interp(levels, cdf, edges))
