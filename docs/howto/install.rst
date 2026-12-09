Install paired2
===============

paired2 needs Python 3.11 or later.

.. code-block:: bash

   pip install -e .               # from a clone of the repository

GPU forest scoring is optional. It uses PyTorch with an MPS or CUDA device, and gives the same results as the
CPU path. Install PyTorch from conda-forge. The pip wheel bundles a second OpenMP runtime.

.. code-block:: bash

   conda install -c conda-forge pytorch

Set ``PAIRED2_DEVICE=cpu`` to force the CPU path.
