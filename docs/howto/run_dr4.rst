Run the pipeline on DR4
=======================

1. Put the inputs listed in :doc:`../reference/inputs` under one data directory.

2. Run every stage.

   .. code-block:: bash

      python -m paired2.pipeline --data DATA all

   The pipeline first checks that all inputs are present and lists any that are missing.

3. The catalogue is ``DATA/out/paired2_catalog.parquet``. ``DATA/out/provenance.json`` records the inputs,
   code version and options of each stage.

On a 48 GB laptop, epoch scoring of the whole sky takes about 20 minutes and the p-values about an hour. The
other stages take minutes.

Run stages separately
---------------------

Stages read earlier stages' outputs from ``DATA/work``, so they can be run one at a time.

.. code-block:: bash

   python -m paired2.pipeline --data DATA stars crossmatch epoch_scores
   python -m paired2.pipeline --data DATA calibrate pvalues null_model p_single
   python -m paired2.pipeline --data DATA sb1_response likelihood_grid catalog

``calibrate`` and ``pvalues`` reuse earlier results when their inputs have not changed. Use ``--force`` after
changing the code.

Use a GPU
---------

Forest scoring uses an MPS or CUDA device if PyTorch finds one. Set ``PAIRED2_DEVICE=cpu`` to use the CPU.
