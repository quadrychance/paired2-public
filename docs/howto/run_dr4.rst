Run the pipeline on DR4
=======================

1. Place the inputs listed in :doc:`../reference/inputs` under one data directory.

2. Run every stage.

   .. code-block:: bash

      python -m paired2.pipeline --data DATA all

   The pipeline first checks that all inputs are present and lists any that are missing.

3. The pipeline writes the catalogue to ``DATA/out/paired2_catalog.parquet``. ``DATA/out/provenance.json``
   records the inputs, code version and options of each stage.

On a 48 GB laptop with a GPU, epoch scoring of the whole sky takes about 15 minutes, the p-values a few minutes
and the likelihood grid about half an hour. The other stages take minutes.

Run stages separately
---------------------

Each stage reads the outputs of earlier stages from ``DATA/work``, so the user can run them one at a time.

.. code-block:: bash

   python -m paired2.pipeline --data DATA stars crossmatch epoch_scores
   python -m paired2.pipeline --data DATA calibrate pvalues null_model p_single
   python -m paired2.pipeline --data DATA sb1_response likelihood_grid catalog

``calibrate`` and ``pvalues`` reuse earlier results when their inputs have not changed. After any change to the
code, ``--force`` recomputes them.

Use a GPU
---------

Forest scoring uses an MPS or CUDA device if PyTorch finds one. Setting ``PAIRED2_DEVICE=cpu`` forces the CPU.
