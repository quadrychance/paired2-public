Method
======

This page describes how the p-values and likelihoods are computed. The paper gives the reasons for each
choice and the validation.

Score
-----

For a star with :math:`T` usable transits, radial velocities :math:`v_i` and reported errors :math:`\sigma_i`,

.. math::

   q = \sum_i w_i (v_i - \bar v_w)^2, \qquad w_i = 1/\sigma_i^2.

:math:`q` is standardised with the Wilson-Hilferty transform, :math:`z = \mathrm{WH}(\ln q, T)`, as in
paired 1.5.

Transit selection
-----------------

Transits are those Gaia used for the combined radial velocity, minus transits with ``rv_invalid_reason`` bit 6
(error above 1000 km/s) or bit 9 (CCF-shape or time-series outliers). By default the most deviant remaining
transit of each star is also dropped.

Reference stars
---------------

The calibration uses the certified-single reference of paired 1.5. These are Gaia DR3 stars whose survey
spectroscopy shows no sign of a companion, matched to DR4 through ``dr3_neighbourhood``. Stars that DR4 shows
to be binaries are removed: orbit-based radial velocities, non-single-star astrometric solutions, RUWE above
1.4, any solution in the DR4 non-single-star tables, and double-lined spectra. None of these use the
radial-velocity scatter. Some binaries remain in the reference.

The forests are fitted on the APOGEE-certified part of the reference, without stars whose astrometry is the
environment solution.

Absolute magnitude
------------------

``gaia_source`` leaves the parallax null for stars with non-single-star astrometric solutions. For these stars
the parallax is taken from the non-single-star tables.

p_raw
-----

``p_raw`` is the share of comparable certified singles whose score is at least as large as the star's.
"Comparable" is decided by a cross-conformal quantile regression forest on BP-RP, M_G, external G_RVS, number
of transits, the fraction of the star's epoch rows with bit 9, and the time span of the transits. The
reference is split into three folds. A forest fitted on two folds scores the third fold and every catalogue
star, and

.. math::

   p = \frac{1 + \sum_{\rm folds} \#\{u_{\rm cal} \le u_\star\}}{n_{\rm ref} + 1}.

Relative error is not a forest property.

p_single
--------

Relative error (``rel``) is the star's median per-transit error over the median of all epoch stars in its
BP-RP 0.1 x G_RVS 0.25 cell.

``p_single = F0(p_raw | rel, G_RVS, BP-RP)``, where F0 is the conditional distribution of ``p_raw`` for single
stars. F0 is a forest fitted to out-of-sample ``p_raw`` of the certified singles. ``p_single`` is uniform for
single stars at every relative error, G_RVS and colour. Cool broad-lined singles (``vbroad`` >= 20 km/s and
template T_eff < 6200 K) are left out of the F0 fit.

``f0_extrapolated`` marks stars whose relative error is above the 99.5th percentile of the singles in the same
G_RVS bin. The smallest attainable ``p_single`` is set by the size of the reference.

Injections
----------

``paired2.completeness`` computes ``p_single`` for a star with a given companion orbit, through the same chain
as the catalogue, on the star's own transit times and errors. The noise is the normalised residuals of a
matched certified single, drawn without replacement and scaled by the star's errors. The star's errors are
multiplied by a factor drawn from real DR4 SB1-type binaries with similar period and K.

Likelihood
----------

``p_single`` is uniform for single stars, so the likelihood of a companion with semi-amplitude K is the density
of ``p_single`` under injected companions divided by the null density. The density of :math:`-\log_{10}`
``p_single`` is tabulated for a grid of catalogue stars chosen to cover number of transits, time span, G_RVS,
relative error and colour, on a log grid of K. At each K the orbit's period, eccentricity, argument of
periastron and phase are drawn from ``likelihood.orbit_prior``. A catalogue star uses the mean table of its
nearest grid stars. A density floor keeps the likelihood finite where no injection landed.
