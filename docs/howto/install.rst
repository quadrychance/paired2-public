Install paired2
===============

paired2 requires Python 3.11 or later. The user can install it from a clone of the repository.

.. code-block:: bash

   pip install -e .

Forest scoring on a GPU is optional. It uses PyTorch with an MPS or CUDA device and gives the same results as the
CPU path. We recommend PyTorch from conda-forge, because the pip wheel bundles a second OpenMP runtime.

.. code-block:: bash

   conda install -c conda-forge pytorch

Setting ``PAIRED2_DEVICE=cpu`` forces the CPU path.
