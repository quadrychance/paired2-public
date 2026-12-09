Catalogue columns
=================

``out/paired2_catalog.parquet``, one row per star with DR4 epoch radial velocities. Missing values are null.

==========================  ==========================================================================
column                      description
==========================  ==========================================================================
``source_id``               Gaia DR4 source_id
``p_raw``                   forest-calibrated p-value of the scatter score
``p_single``                ``p_raw`` recalibrated to be uniform for single stars at every relative error,
                            G_RVS and BP-RP
``cal_status``              0 calibrated. 2 no p-value from the forest. 3 no M_G (parallax missing or
                            parallax_over_error <= 5). 4 no score.
``f0_extrapolated``         relative error above the singles' 99.5th percentile in the star's G_RVS bin
``rel``                     median per-transit error over the median of all epoch stars in the star's
                            BP-RP 0.1 x G_RVS 0.25 cell
``n_transits``              usable transits after the worst-transit drop
``sigma``                   median reported per-transit error (km/s)
``external_apparent_grvs``  external G_RVS
``bp_rp``                   BP-RP colour
``mg``                      absolute G magnitude
==========================  ==========================================================================

.. warning::

   ``p_single`` is not the probability that a star is single or binary.
