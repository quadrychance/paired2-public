Get likelihoods and detection probabilities
===========================================

Both tools require a data directory where the pipeline has run through ``likelihood_grid``.

Star rows
---------

Both tools take rows with the forest features, ``sigma``, ``rel``, ``time_span`` and ``p_single``.
``likelihood.catalogue`` returns these rows for every star that can receive a likelihood.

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

``lnL`` is relative to no companion, so the user can multiply it into a population model directly. At each K,
the period, eccentricity, argument of periastron and phase follow ``likelihood.orbit_prior``.

Detection probability
---------------------

.. code-block:: python

   from paired2 import completeness, forward

   comp = completeness.load("DATA", stars)
   rows = list(range(stars.height))

   forward.detection_probability(comp, rows, period=50.0, semiamplitude=10.0)   # one orbit per star
   curve = forward.detection_curve(comp, rows)                                  # orbit prior, every K
   forward.upper_limit(curve[0])                                                # K detected 90% of the time

We define a "detection" as ``p_single`` below ``threshold`` (0.005 by default). Orbits are given as K, and the
user converts mass ratio and separation to K with their own primary masses.

Building ``comp`` reads the epoch transits of the stars and of the certified singles, so it is best built once
for all the stars of interest.
