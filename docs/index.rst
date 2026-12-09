paired2
=======

paired2 finds binary star candidates in Gaia DR4 epoch radial velocities. Each star with epoch radial
velocities (external G_RVS <= 14) gets a score for the scatter of its per-transit velocities. Fainter stars
have only summary statistics in DR4 and get no p-value in this version. A later version will add them.

The score is calibrated against spectroscopically certified single stars with similar properties. The
catalogue gives two p-values per star.

``p_raw``
    The calibrated p-value of the scatter score.

``p_single``
    ``p_raw`` recalibrated to be uniform for single stars at every relative error, G_RVS and colour.

paired2 extends paired (Chance et al. 2025, ApJ 992, 131) and its Gaia DR3 update paired 1.5 to Gaia
DR4.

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
