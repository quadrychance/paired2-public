# Notes for coding agents

paired2 scores Gaia DR4 epoch radial velocities, calibrates the score on certified single stars, and provides
a forward model and per-star likelihoods for population studies.

## Setup and tests

```
pip install -e ".[gpu,fits,docs]"
python tests/test_epochs.py
PAIRED15_CATALOG=... PAIRED2_CERTIFIED=... python tests/test_pipeline_mock.py
sphinx-build -W -b html docs docs/_build/html
```

The mock test needs the paired 1.5 catalogue and the certified-single reference. Run it after any change to
the pipeline, `completeness`, `likelihood` or `forward`.

## Layout

- `paired2/pipeline.py`: the stages, their declared inputs (`STAGE_INPUTS`) and provenance.
- `paired2/epoch_score.py`, `epochs.py`: transit selection and the epoch score.
- `paired2/forest.py`: the quantile regression forest calibration.
- `paired2/completeness.py`: injections through the catalogue chain.
- `paired2/likelihood.py`, `forward.py`: likelihood grid and detection probabilities, built on `completeness`.
- `paired2/mock.py`: the only simulator of DR4-format data.
- `docs/`: Sphinx, in the Diataxis layout (tutorial, how-to, reference, explanation).

## Rules

- Every stage declares the files it reads from outside the pipeline in `STAGE_INPUTS`. Missing inputs stop the
  run before any stage starts. Do not add silent fallbacks or placeholder values.
- Injections must go through `completeness.Completeness`, so they match the catalogue chain. Do not write a
  second scoring or simulation path.
- `p_single` is uniform for single stars. It is not the probability that a star is single. Do not add a
  `1 - p` column.
- DR4 constants live in `paired2/constants.py`. Import them.
- A change that alters catalogue values needs a check against the previous catalogue before it is merged.

## Writing style

Docs, docstrings and code comments are plain. Short sentences. Say what the code does, its inputs and
outputs. No rhetorical flair. Do not state the obvious or hedge against things no reader would suspect.
Justifications and measured numbers go in `docs/explanation/method.rst`, not in code. Docstrings use the
numpydoc format.
