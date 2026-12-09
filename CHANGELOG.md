# Changelog

## 0.1.0 (2026-12)

First release.

- Epoch radial-velocity score for Gaia DR4 stars with external G_RVS <= 14.
- `p_raw`: score calibrated with a quantile regression forest on certified single stars.
- `p_single`: `p_raw` recalibrated to be uniform for single stars at every relative error, G_RVS and colour.
- Forward model (`paired2.completeness`, `paired2.forward`): companions injected on each star's own transits
  and scored through the catalogue chain.
- Per-star likelihood over companion semi-amplitude from a tabulated injection grid (`paired2.likelihood`).
- Not included: stars with only summary radial-velocity statistics (external G_RVS > 14).
