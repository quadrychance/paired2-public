Stages and outputs
==================

Stages run in this order. Each reads earlier stages' outputs from ``DATA/work``.

===============  ===========================================================================================
stage            outputs
===============  ===========================================================================================
stars            ``work/stars.parquet``. Stars with a DR4 combined RV, with M_G.
crossmatch       ``work/certified_dr4.parquet``. Certified singles with DR4 ids, known binaries removed.
epoch_scores     ``work/epoch_scores.parquet``. Score z and transit statistics per star.
calibrate        ``work/forest_epoch.joblib``. Checks in ``out/gate_forest_epoch.json`` and
                 ``out/error_scale_epoch.json``.
pvalues          ``work/pvalues_epoch.parquet``. ``p_raw`` and ``cal_status``.
null_model       ``work/f0_model.joblib``, ``work/null_model_epoch.parquet``, ``out/null_model_epoch.json``.
p_single         ``work/p_single_epoch.parquet``. ``p_single`` and ``f0_extrapolated``.
sb1_response     ``work/sb1_response.parquet``. Period, K1 and rel of DR4 SB1-type binaries.
likelihood_grid  ``work/likelihood_grid.npz``. Density of ``p_single`` at each K for the grid stars.
catalog          ``out/paired2_catalog.parquet``.
===============  ===========================================================================================

Input check
-----------

Before any stage runs, the pipeline checks that every input the requested stages need is present. If any are
missing it stops and lists them.

Provenance
----------

After each stage, ``out/provenance.json`` records under the stage name:

- the stage's inputs, with path, resolved path, size, modification time and sha256
- the paired2 version, git commit and whether the working tree had uncommitted changes
- the Python and package versions
- the options

Each stage also appends a line to ``out/run_log.jsonl``.

Reruns
------

``calibrate`` is skipped when its inputs and model file are unchanged (``work/calibration_epoch.json``).
``pvalues`` then recomputes only stars whose inputs changed or are new (``work/pvalues_epoch.json``).
``--force`` recomputes both.
