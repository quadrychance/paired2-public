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

## Acknowledgements

paired2 uses Gaia DR4 data and a certified-single reference built from APOGEE DR17 and LAMOST DR11
spectroscopy. If you use paired2 or its catalogue, please also cite the Gaia, APOGEE and SDSS papers below and
include the Gaia, SDSS and LAMOST acknowledgements.

Quadry Chance's research was supported by an appointment to the NASA Postdoctoral Program at the NASA Goddard
Space Flight Center, administered by Oak Ridge Associated Universities under contract with NASA.

This project was developed in part at the 2026 Gaia Relay in New York City, hosted by the Center for
Computational Astrophysics of the Flatiron Institute.

This work used computing resources and data services provided by the Flatiron Institute, including the Gaia
DR4 mirror and computing infrastructure supported by the Scientific Computing Core at the Flatiron Institute,
a division of the Simons Foundation.

This work has made use of data from the European Space Agency (ESA) mission Gaia
(https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC,
https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national
institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

Funding for the Sloan Digital Sky Survey IV has been provided by the Alfred P. Sloan Foundation, the U.S.
Department of Energy Office of Science, and the Participating Institutions. SDSS-IV acknowledges support and
resources from the Center for High Performance Computing at the University of Utah. The SDSS website is
www.sdss4.org. SDSS-IV is managed by the Astrophysical Research Consortium for the Participating Institutions
of the SDSS Collaboration including the Brazilian Participation Group, the Carnegie Institution for Science,
Carnegie Mellon University, Center for Astrophysics | Harvard & Smithsonian, the Chilean Participation Group,
the French Participation Group, Instituto de Astrofísica de Canarias, The Johns Hopkins University, Kavli
Institute for the Physics and Mathematics of the Universe (IPMU) / University of Tokyo, the Korean
Participation Group, Lawrence Berkeley National Laboratory, Leibniz Institut für Astrophysik Potsdam (AIP),
Max-Planck-Institut für Astronomie (MPIA Heidelberg), Max-Planck-Institut für Astrophysik (MPA Garching),
Max-Planck-Institut für Extraterrestrische Physik (MPE), National Astronomical Observatories of China, New
Mexico State University, New York University, University of Notre Dame, Observatório Nacional / MCTI, The Ohio
State University, Pennsylvania State University, Shanghai Astronomical Observatory, United Kingdom
Participation Group, Universidad Nacional Autónoma de México, University of Arizona, University of Colorado
Boulder, University of Oxford, University of Portsmouth, University of Utah, University of Virginia,
University of Washington, University of Wisconsin, Vanderbilt University, and Yale University.

Guoshoujing Telescope (the Large Sky Area Multi-Object Fiber Spectroscopic Telescope LAMOST) is a National
Major Scientific Project built by the Chinese Academy of Sciences. Funding for the project has been provided
by the National Development and Reform Commission. LAMOST is operated and managed by the National Astronomical
Observatories, Chinese Academy of Sciences.

Papers to cite:

- Gaia Collaboration et al. 2016, A&A, 595, A1 (The Gaia mission)
- Gaia Collaboration et al. 2026, Gaia Data Release 4: content and properties
- Majewski et al. 2017, AJ, 154, 94 (APOGEE)
- Abdurro'uf et al. 2022, ApJS, 259, 35 (SDSS DR17)
- Blanton et al. 2017, AJ, 154, 28 (SDSS-IV)

## Licence

MIT.
