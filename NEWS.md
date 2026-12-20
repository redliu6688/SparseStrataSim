# SparseStrataSim 0.6.0.9001

Use a compact vignette format, document strategy and preset arguments, resolve the parallel worker inside the package namespace and test both factor names and level counts. The statistical estimators and simulation settings are unchanged.

# SparseStrataSim 0.6.0.9000

Development build based on 0.6.0.

* Use the Cox formula special strata() with an explicit namespace import.
* Separate primary and null seeds above 100,000 replicates and check integer bounds before starting.
* Record the number of attempts to reach the target. Include retry rates in the full summary.
* Supply a reproducible 48-stratum example and regression tests for allocation, pooling, seed separation and estimation.
