Tutorial: a run on mock data
============================

In this tutorial we build a small mock DR4 data set, run the full pipeline on it and check the catalogue against
the injected truth. It takes a few minutes on a laptop.

The mock is built from real paired 1.5 stars. The user needs the paired 1.5 catalogue
(``paired_v1.5_catalog.parquet``, https://doi.org/10.5281/zenodo.6677444) and the certified-single reference
(``certified_singles.parquet``, https://doi.org/10.5281/zenodo.25020632).

Build the mock
--------------

.. code-block:: python

   from paired2.mock import make_mock_dr4

   make_mock_dr4("mock_data", n_field=30000, n_certified=40000, seed=7,
                 catalog="paired_v1.5_catalog.parquet",
                 certified="certified_singles.parquet")

This writes the raw tables, ``reference/certified_singles.parquet`` and ``truth.parquet`` under
``mock_data/``.

Run the pipeline
----------------

.. code-block:: bash

   python -m paired2.pipeline --data mock_data --drop-worst 0 --grid-stars 300 --grid-injections 50 all

The mock has no outlying transits, so we drop no transit. A small likelihood grid is enough for the mock. Each
stage prints one line, and the catalogue is ``mock_data/out/paired2_catalog.parquet``.

Look at the result
------------------

.. code-block:: python

   import polars as pl

   cat = pl.read_parquet("mock_data/out/paired2_catalog.parquet")
   truth = pl.read_parquet("mock_data/truth.parquet")
   d = cat.join(truth, on="source_id").filter(pl.col("cal_status") == 0)

   singles = d.filter(~pl.col("is_binary"))
   print((singles["p_single"] < 0.05).mean())      # about 0.05

   binaries = d.filter(pl.col("is_binary"))
   print((binaries["p_single"] < 0.005).mean())    # depends on the companions' amplitudes

For single stars ``p_single`` is uniform, so about 5% fall below 0.05. Binaries with large reflex amplitudes have
very small ``p_single``.
