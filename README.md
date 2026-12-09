# paired2

Binary star candidates from Gaia DR4 epoch radial velocities. paired2 extends paired
(Chance et al. 2025, ApJ 992, 131) and its Gaia DR3 update paired 1.5 to Gaia DR4.

The documentation source is in `docs/`.

## Why paired2

Gaia DR4 publishes epoch radial velocities for about 31 million stars. paired2 gives each of them a
p-value for its radial-velocity scatter, calibrated against reference stars with no sign of a companion
in survey spectroscopy or in DR4. These reference stars are mostly single, but some binaries remain among
them.

**Compared with the Gaia non-single-star tables.** A spectroscopic orbit is only published when it passes
DPAC's acceptance filters, which include at least 50 good radial velocities. About 85% of stars with epoch
radial velocities have fewer transits than that. A star missing from the non-single-star tables is
therefore not known to be single. paired2 scores every star, so a non-detection is also a measurement.

**Compared with a chi-squared on the epoch velocities.** The reported per-transit errors are too small.
For certified single stars at G_RVS = 13 the scatter is 1.6 times the errors, so a chi-squared test flags
many single stars. paired2 calibrates against the reference stars instead of trusting the errors.
`p_single` is uniform for the reference stars at every magnitude, colour and error level, so a threshold
or a likelihood means the same thing across the sample. Binaries left in the reference make the
calibration conservative. They widen the scatter treated as normal, so p-values for real binaries are
somewhat larger than they would be with a pure reference.

**For population studies.** paired2 includes a forward model that passes simulated companions through the
same scoring and calibration as the catalogue. This gives the probability that a given companion would be
detected around a given star. With it you can:

- compare binary fractions between a stellar population and a matched control, and turn a non-detection
  into an upper limit over a stated period and mass-ratio range
- include binarity in occurrence-rate studies, for example planet host multiplicity
- screen astrometric companion candidates for unresolved near-equal-mass binaries
- use the per-star likelihood over companion semi-amplitude as a term in joint orbit fits

**When to use the non-single-star tables instead.** paired2 does not fit orbits. For the orbital
parameters of a specific system, use the Gaia orbit solutions or fit the epoch velocities directly.

## Scope

paired2 0.1 covers stars with DR4 epoch radial velocities (external G_RVS <= 14). Fainter stars have only
summary statistics in DR4 and get no p-value in this version. A later version will add them.

## Installing

From a clone of this repository:

```
pip install .
pip install ".[gpu]"        # PyTorch, for forest scoring on a GPU
pip install ".[fits]"       # astropy and pandas, for FITS or VOTable inputs
```

Python 3.11 or later.

## Running

The inputs are Gaia DR4 tables and the certified-single reference, under one data directory. The tables and
columns needed are listed in the documentation (Reference, Inputs).

```
python -m paired2.pipeline --data DATA all
```

The pipeline checks that every input is present before it starts. The catalogue is
`DATA/out/paired2_catalog.parquet`. `DATA/out/provenance.json` records the inputs, code version and options of
each stage.

## Catalogue

One row per star with epoch radial velocities. The main columns:

- `p_raw`: p-value of the radial-velocity scatter, calibrated on the reference stars.
- `p_single`: `p_raw` recalibrated to be uniform for the reference stars at every relative error, G_RVS and
  colour. `p_single` is not the probability that a star is single.
- `cal_status`: 0 if the star has a p-value.
- `f0_extrapolated`: the star's relative error is above the range of the reference stars.

## Tests

```
python tests/test_epochs.py
python tests/test_pipeline_mock.py
```

The second builds a DR4-format mock from real paired 1.5 stars, runs every stage and checks the result against
the injected truth. It needs the paired 1.5 catalogue and the certified-single reference, given by the
environment variables `PAIRED15_CATALOG` and `PAIRED2_CERTIFIED`. paired 1.5 is on Zenodo
(https://doi.org/10.5281/zenodo.6677444).

## Citing

See `CITATION.cff`. Please cite the software and Chance et al. (2025).

## Licence

MIT.
