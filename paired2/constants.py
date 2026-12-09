"""Gaia DR4 constants used across paired2.

Page numbers refer to the DR4 draft data model of 2026-06-26, kept in reference/. Check each against the
release documentation.
"""

# Calibration floor added in quadrature to radial_velocity_single_error, in km/s (p. 135).
# The DR3 paired code used 0.11.
RV_FLOOR = 0.112

# Epoch radial velocities exist only for external_apparent_grvs <= 14 (p. 973).
# Fainter stars get no score.
EPOCH_RV_MAX_GRVS = 14.0

# radial_velocity_single is the median of the epoch RVs only for external_apparent_grvs <= 11
# (rv_single_method_used = 1). Fainter stars use combined cross-correlation functions (p. 135).
MEDIAN_METHOD_MAX_GRVS = 11.0

# rv_invalid_reason bits set during processing. Gaia excludes these transits from the combined RV
# (p. 975-977).
RV_INVALID_BITS_EXCLUDED_FROM_MEAN = (3, 8, 15, 62)

# rv_invalid_reason bit for a scan-angle signal (rv_single_method_used = 5).
RV_INVALID_BIT_SCAN_ANGLE_SIGNAL = 10

# rv_invalid_reason bit set when no epoch RV was computed (external_apparent_grvs > 14).
RV_INVALID_BIT_NOT_COMPUTED = 11

# rvs_epoch_parameters_single columns read by paired2 (p. 973-982).
EPOCH_RV_COLUMNS = (
    "source_id",
    "transit_id",
    "obs_time_rv",
    "radial_velocity",
    "radial_velocity_error",
    "raw_radial_velocity_error",
    "rv_validity_flag",
    "rv_invalid_reason",
)

# all_source_rvs columns read by paired2 (section 2.5).
SUMMARY_RV_COLUMNS = (
    "source_id",
    "external_apparent_grvs",
    "radial_velocity_single_error",
    "raw_rad_vel_single_error",
    "rv_single_method_used",
    "rv_nb_transits",
    "rv_expected_sig_to_noise",
    "rv_time_duration",
    "rv_template_teff",
    "rv_template_logg",
    "rv_assumed_sb2",
    "fraction_double_lined",
)

# gaia_source columns for the CMD position (section 1.1). The last four are DR4 binary evidence used to clean
# the certified singles (crossmatch.drop_dr4_binaries).
CMD_COLUMNS = (
    "source_id",
    "phot_g_mean_mag",
    "bp_rp",
    "parallax",
    "parallax_over_error",
    "ruwe",
    "astrometry_origin",
    "radial_velocity_origin",
    "has_systemic_rv",
)

# A certified single is removed from the reference if DR4 shows it to be a binary. That is the case if
# - its RV is orbit-based (radial_velocity_origin other than all_source_rvs, or has_systemic_rv),
# - its astrometry is a non-single-star solution (astrometry_origin nss_*),
# - its RUWE is above CERTIFIED_MAX_RUWE (the DR3 convention, not yet checked for DR4),
# - it has a solution in nss_two_body_orbit (raw/nss, every solution type) or in NSS_ID_TABLES (raw/nss_ids),
# - or it is double-lined (rv_assumed_sb2, or fraction_double_lined above CERTIFIED_MAX_FDL).
# astro_known and astro_ok are recomputed from DR4. known means a DR4 RUWE exists. ok means known and kept.
CERTIFIED_MAX_RUWE = 1.4
NSS_ID_TABLES = ("nss_non_linear_spectro", "nss_acceleration_astro", "nss_multiple_orbits")
CERTIFIED_MAX_FDL = 0.0

# dr3_neighbourhood columns, matching DR4 source_id to DR3 source_id (section 7).
NEIGHBOURHOOD_COLUMNS = (
    "source_id",
    "dr3_source_id",
    "angular_distance",
    "magnitude_difference",
    "probable_match",
)

# nss_two_body_orbit columns kept in raw/nss (section 10.8).
NSS_COLUMNS = (
    "source_id",
    "solution_type",
    "period",
    "eccentricity",
    "semi_amplitude_primary",
    "semi_amplitude_secondary",
)

# DR4 observing window in obs_time_rv units (BJD TCB - 2455197.5, days). 2014-07-25 to 2020-01-20, 66 months.
# Used only by the mock. Check against the release documentation.
DR4_START_DAYS = 1666.0
DR4_END_DAYS = 3671.0
