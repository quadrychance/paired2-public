Inputs
======

The pipeline needs these Gaia DR4 tables under ``DATA``. Directories marked ``<kind>/`` can hold any number of
parquet, CSV/ECSV, FITS or VOTable files with at least the listed columns.

============================================  ======================================================================
path                                          contents
============================================  ======================================================================
``raw/summary/``                              ``all_source_rvs``: ``source_id``, ``external_apparent_grvs``,
                                              ``radial_velocity_single_error``, ``raw_rad_vel_single_error``,
                                              ``rv_single_method_used``, ``rv_nb_transits``,
                                              ``rv_expected_sig_to_noise``, ``rv_time_duration``,
                                              ``rv_template_teff``, ``rv_template_logg``, ``rv_assumed_sb2``,
                                              ``fraction_double_lined``
``raw/cmd/``                                  ``gaia_source``: ``source_id``, ``phot_g_mean_mag``, ``bp_rp``,
                                              ``parallax``, ``parallax_over_error``, ``ruwe``,
                                              ``astrometry_origin``, ``radial_velocity_origin``,
                                              ``has_systemic_rv``
``raw/epoch/``                                ``rvs_epoch_parameters_single`` for stars with external G_RVS <= 14:
                                              ``source_id``, ``transit_id``, ``obs_time_rv``,
                                              ``radial_velocity``, ``radial_velocity_error``,
                                              ``raw_radial_velocity_error``, ``rv_validity_flag``,
                                              ``rv_invalid_reason``. A star's transits must not be split across
                                              files.
``raw/neighbourhood/``                        ``dr3_neighbourhood`` rows for the certified singles' DR3 ids:
                                              ``source_id``, ``dr3_source_id``, ``angular_distance``,
                                              ``magnitude_difference``, ``probable_match``
``raw/nss/``                                  ``nss_two_body_orbit``, every solution type: ``source_id``,
                                              ``solution_type``, ``period``, ``eccentricity``,
                                              ``semi_amplitude_primary``, ``semi_amplitude_secondary``
``raw/nss_ids/<table>.parquet``               ``source_id`` of ``nss_non_linear_spectro``,
                                              ``nss_acceleration_astro`` and ``nss_multiple_orbits``, one file each
``raw/nss_astrometry/<table>.parquet``        ``source_id``, ``solution_type``, ``parallax``, ``parallax_error`` of
                                              ``nss_acceleration_astro`` and ``nss_two_body_orbit``
``raw/vbroad/all_source_rvs_vbroad.parquet``  ``source_id``, ``vbroad``, ``vbroad_is_valid`` from
                                              ``all_source_rvs``
``reference/certified_singles.parquet``       the certified-single reference, from the paired2 catalogue record on
                                              Zenodo (https://doi.org/10.5281/zenodo.25020632)
============================================  ======================================================================
