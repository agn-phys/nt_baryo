# simplified_model change log

## 27/11/26
- Documentation pass: README, `API_DOC.md`, `QUICKSTART.md` and `PARALLEL_SCAN_GUIDE.md` updated to match the current code, file layout, function signatures, output paths and known limitations.

## 22/10/26
- Generalized parameter scan function to scan over any couple of allowed parameters.
- Hard-coded update: when `mB` is the first scan parameter (`x_param`), `mG` is set dynamically to `0.3 * mB`.

## Earlier changes
- Fixed the plotting function so `NaN` values are not plotted.
- Introduced completion checks for the Boltzmann equations: if integration fails, the output is `NaN`.
- Added Bessel function caching (`functools.lru_cache`) to avoid repeated `kn` evaluations.
- Added a non-disruptive `parallelize` option to `parameter_scan()` so parallel runs are optional.
- Added the inflaton decay check.
