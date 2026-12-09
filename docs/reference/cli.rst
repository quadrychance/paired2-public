Command line
============

.. code-block:: text

   python -m paired2.pipeline [--data DIR] [--certified FILE] [options] STAGE [STAGE ...]

``STAGE``
    One or more of ``stars``, ``crossmatch``, ``epoch_scores``, ``calibrate``, ``pvalues``, ``null_model``,
    ``p_single``, ``sb1_response``, ``likelihood_grid``, ``catalog``, or ``all``.
``--data DIR``
    Data directory. Default ``$PAIRED2_DATA``, else ``./data``.
``--certified FILE``
    Certified-single reference. Default ``DATA/reference/certified_singles.parquet``.
``--drop-worst N``
    Number of most deviant usable transits dropped per star before scoring. Default 1.
``--min-transits N``
    Stars with fewer usable transits get no score. Counted before any drop. Default 0.
``--outlier-flag {none,rv,any}``
    Also drop transits with ``rv_outlier_condition`` >= 0.7 (``rv``) or ``outlier_status`` != 0 (``any``).
    Default ``none``.
``--batch-files N``
    Number of raw epoch files scored at a time. Default 1.
``--grid-stars N``
    Grid stars for ``likelihood_grid``. Default 10000.
``--grid-injections N``
    Injections per grid star and K for ``likelihood_grid``. Default 200.
``--force``
    Recompute ``calibrate`` and ``pvalues`` even when inputs and models are unchanged.

Environment variables
---------------------

``PAIRED2_DATA``
    Default data directory.
``PAIRED2_DEVICE``
    ``cpu``, ``mps`` or ``cuda`` for forest scoring. Default: a GPU if available.
