# API reference — `simplified_model.py`

The public functions live in `simplified_model.py`. Run scripts from the `simplified_model/` directory, because `load_parameters()` resolves paths relative to `benchmarks_in/`.

## Solver

### `boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR, n_eval=500, stop_at_inflaton_decay=False, stop_at_XG_decay=False)`

Solve the 5-component Boltzmann system.

Parameters
- `tf` — final integration time.
- `lpB`, `lpG` — coupling constants.
- `mG`, `mB` — masses of the BSM states.
- `md` — mass parameter of the squarks.
- `BxB` — branching-ratio parameter for the `xB` component.
- `TR` — reheating temperature parameter.
- `n_eval` — number of points in the dense output grid. Set to `0` or `None` to let the solver choose its own steps.
- `stop_at_inflaton_decay` — stop when `phi` drops through zero (terminal event).
- `stop_at_XG_decay` — accepted by the signature, but currently wired to the same phi-based event as `stop_at_inflaton_decay`.

Returns
- Normally a `scipy.integrate.OdeResult`.
- If the fallback chunked integrator is used, an object with the same `.t`, `.y` and `.sol` attributes.

Result conventions
- `sol.t` is physical time.
- `sol.y` has shape `(5, len(sol.t))`.
- On the normal solver path, `sol.sol(x)` is the dense-output callable and expects logarithmic time `x = ln(t)`.
- The chunked fallback builds a different interpolator, and its `sol.sol(t)` expects physical time.
- Use `YBL_final(sol)` for the final yield; it works for both paths. On the normal path, `YBL(sol.sol, t)` gives a time series for physical time `t`.

Solver behaviour
- The default attempt is `Radau`.
- On failure, the solver retries `Radau` with relaxed tolerances and then `BDF`.
- If all attempts fail, the time domain is split into chunks and the solutions are stitched together with a linear interpolator.
- A `RuntimeWarning` is emitted if the inflaton has not decayed to 1% of its initial value by `tf`.

## Parameter loading

### `load_parameters(filename)`

Load a JSON benchmark from `benchmarks_in/`.

`filename` must include the `.json` extension, for example:

```python
params = load_parameters("benchmark_obs_yield_mB1000_mG500_m010000.json")
```

## Parameter scans

### `parameter_scan(TR_vals, BxB_vals, params, folder_out, filename_out, parallelize=False, stop_at_inflaton_decay=False, stop_at_XG_decay=False)`

Scan over a `TR` × `BxB` grid and write one row per solve.

Parameters
- `TR_vals`, `BxB_vals` — iterables of parameter values.
- `params` — parameter dictionary, usually from `load_parameters()`.
- `folder_out` — existing output directory.
- `filename_out` — suffix used in the output name.
- `parallelize` — if `True`, use `ProcessPoolExecutor` with up to 4 workers. Default `False`.
- `stop_at_inflaton_decay`, `stop_at_XG_decay` — forwarded to `boltzmann()` in sequential mode. They are not forwarded in parallel mode.

Output
- Writes `{folder_out}/yield_{filename_out}.csv` with columns `TR`, `BxB`, `Y_final`.
- Returns the CSV path as a string.
- The CSV is created with a header and then appended to as each solve completes.
- In parallel mode, failed solves are written as `NaN` yields. In sequential mode, solver exceptions propagate to the caller.

### `parameter_scan_generalized(x_vals, y_vals, x_param, y_param, params, folder_out, filename_out, parallelize=True, stop_at_inflaton_decay=False, stop_at_XG_decay=False)`

Scan over any two parameter names present in `params`.

Parameters
- `x_vals`, `y_vals` — values for the two scan parameters.
- `x_param`, `y_param` — names of the scan parameters, for example `"TR"`, `"BxB"`, `"mB"` or `"md"`.
- `params` — parameter dictionary.
- `folder_out`, `filename_out` — as in `parameter_scan()`.
- `parallelize` — default `True`, unlike `parameter_scan()`.
- `stop_at_inflaton_decay`, `stop_at_XG_decay` — only forwarded in sequential mode.

Output
- Writes `{folder_out}/yield_{filename_out}.csv` with columns `{x_param}`, `{y_param}`, `Y_final`.
- Returns the CSV path.

Special behaviour
- When `x_param == "mB"`, `mG` is updated to `0.3 * mB` for each point. The same update is not applied when `mB` is used as `y_param`.

Limitation
- The parallel worker `_solve_single_point()` always returns `TR`/`BxB` keys. Parallel generalized scans are therefore only directly correct for `TR` × `BxB`. For other parameter pairs, use `parallelize=False` or adapt the worker.

### `_solve_single_point(args)`

Internal worker used by the parallel scan paths.

- `args` is `(x, y, local_params, tf)`.
- Returns `{"TR": x, "BxB": y, "Y_final": ...}`.
- Exceptions are converted to `Y_final = NaN`.

## Plotting and yields

### `plot_yield_comparison(folder_in, filename_in, tolerance=1e-3)`

Plot the points in `{folder_in}/yield_{filename_in}.csv`.

- Points within `tolerance` of the reference value `Y_observed = 7.6e-11` are black.
- Lower yields are red and higher yields are blue.
- `NaN` yields are skipped.
- The function does not save the figure; call `plt.savefig()` or `plt.show()` yourself.

### `components_plot(params, soln=None)`

Plot the five components (`phi`, `xB`, `xG`, `T`, `DeltaBL`) against physical time.

- If `soln` is omitted, the function calls `boltzmann(**params)` first.
- `params` must contain the full set of solver arguments, including `tf`.

### `equilibrium_abundances_plot(tf, lpB, lpG, mG, mB, md, BxB, TR)`

Solve the system and plot the equilibrium abundances, the Hubble rate and the departures from equilibrium.

### `contributions_plot(tf, lpB, lpG, mG, mB, md, BxB, TR)`

Solve the system and plot the individual contributions to the B-L yield.

### `YBL_final(boltzmann_soln)`

Return the final absolute B-L yield from a solver result.

### `YBL(y_func, t)`

Return the B-L yield at physical time `t`.

- `y_func` is the log-time dense-output callable, normally `sol.sol` from the normal solver path.
- The function internally converts `t` to `ln(t)` before calling `y_func`.
- Returns `NaN` if the temperature component is non-finite or non-positive.
- For results from the chunked fallback, use `YBL_final(sol)` instead.

### `XB_yield(y_func, t)` and `XG_yield(y_func, t)`

Return the `xB` and `xG` yields at physical time `t`, using the same normalization and the same physical-time convention as `YBL()`.

## Constants and reference values

- `Y_observed = 7.6e-11` — reference B-L yield used by `plot_yield_comparison()`.
- `Mpl = 1.22e19` GeV.
- `mPhi = 1e6` GeV.
- `Tscal = 1e6`.
- `BxG = 0`.

## Performance notes

- Bessel `kn` calls are cached with `functools.lru_cache(maxsize=256)`.
- Frequently used expressions are precomputed inside the ODE right-hand side.
- `Radau` is the primary solver; `LSODA` is not in the active fallback chain.
- Parallel scans use separate processes, so each worker has its own cache and memory space.
