Get likelihoods and detection probabilities
===========================================

These need a data directory where the pipeline has run through ``likelihood_grid``.

Star rows
---------

Both tools take rows with the forest features, ``sigma``, ``rel``, ``time_span`` and ``p_single``.
``likelihood.catalogue`` returns them for every star that can get a likelihood.

.. code-block:: python

   import polars as pl
   from paired2 import likelihood

   cat = likelihood.catalogue("DATA")
   stars = cat.filter(pl.col("source_id").is_in(my_ids))

Likelihood over K
-----------------

.. code-block:: python

   grid = likelihood.Grid.load("DATA")
   lnL = grid.log_likelihood(stars)              # shape (n_star, 32), on likelihood.K_GRID
   likelihood.posterior_percentiles(lnL[0])      # K percentiles for the first star, log-uniform prior

``lnL`` is relative to no companion, so it can be multiplied into a population model directly. At each K the
period, eccentricity, argument of periastron and phase follow ``likelihood.orbit_prior``.

Detection probability
---------------------

.. code-block:: python

   from paired2 import completeness, forward

   comp = completeness.load("DATA", stars)
   rows = list(range(stars.height))

   forward.detection_probability(comp, rows, period=50.0, semiamplitude=10.0)   # one orbit per star
   curve = forward.detection_curve(comp, rows)                                  # orbit prior, every K
   forward.upper_limit(curve[0])                                                # K detected 90% of the time

A detection means ``p_single`` below ``threshold`` (default 0.005). Orbits are given as K. Convert mass ratio
and separation to K with your own primary masses.

Building ``comp`` reads the epoch transits of the stars and of the certified singles. Build it once for all
the stars you need.
