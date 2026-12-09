paired2
=======

paired2 asks a simple question of every star with Gaia DR4 epoch radial velocities (external G_RVS <= 14):
does its radial-velocity scatter exceed the amount expected for similar-looking single stars? We score the
scatter of each star's per-transit velocities and calibrate the score against spectroscopically certified
single stars with similar properties. Fainter stars have only summary statistics in DR4 and receive no p-value
in this version. We will add them in a later version.

The catalogue gives two p-values per star:

``p_raw``
    The calibrated p-value of the scatter score.

``p_single``
    ``p_raw`` recalibrated to be uniform for single stars at every relative error, G_RVS and colour.

It is important to note that neither value is the probability that a star is single. ``p_single`` is the
probability that a single star with the same relative error, G_RVS and colour would show radial-velocity
scatter at least as large as the star's. A small value therefore means the scatter is unusual for a single
star. Turning it into the probability that a star is single requires two further ingredients: the fraction of
stars with companions, and how likely the star's scatter is under a companion. ``paired2.likelihood`` provides
the second.

For population
studies, paired2 also provides a forward model and a per-star likelihood over companion semi-amplitude.

paired2 extends paired (Chance et al. 2025, ApJ 992, 131) and its Gaia DR3 update, paired 1.5, to Gaia DR4.

.. toctree::
   :maxdepth: 1
   :caption: Tutorial

   tutorial

.. toctree::
   :maxdepth: 1
   :caption: How-to guides

   howto/install
   howto/run_dr4
   howto/likelihood

.. toctree::
   :maxdepth: 1
   :caption: Reference

   reference/inputs
   reference/stages
   reference/catalog
   reference/cli
   reference/api

.. toctree::
   :maxdepth: 1
   :caption: Explanation

   explanation/method

.. toctree::
   :maxdepth: 1
   :caption: About

   acknowledgements
