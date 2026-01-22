22/10/26
- Generalized parameter scan function to scan over any couple of allowed parameters
- Hard-coded: if one of the parameters used for the scan is mB, then mG gets dynamically updated to 0.3*mB

Quick highlights of older improvements
- Fixed plotting function: a nan is not plotted
- Introduced completion checks for the Boltzmann equations: if integration fails, the output is nan
- Bessel function caching (`functools.lru_cache`) to avoid repeated `kn` evaluations.
- Non-disruptive `parallelize` option in `parameter_scan()` so you can opt out of parallel runs.
- Introduced inflaton decay check