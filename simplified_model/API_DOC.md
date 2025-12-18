API Reference — simplified_model.py

This file documents the main public functions and usage patterns.

Functions
---------

boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR)
    Solve the Boltzmann ODE system and return a `scipy.integrate.OdeResult`.

    Parameters
    - `tf` : float — final integration time
    - `lpB`, `lpG` : float — coupling constants
    - `mG`, `mB`, `md` : float — mass parameters
    - `BxB` : float — branching ratio of xB particle parameter
    - `TR` : float — reheating temperature parameter

    Returns
    - `OdeResult` (the `scipy.integrate` result object). The solver uses `method='Radau'` by default.

    Notes
    - The returned object has `.t` and `.y` arrays (time and solution), and `.sol` (dense output callable).
    - Use `YBL(sol.sol, np.log10(tf))` to compute the final B-L yield.

parameter_scan(TR_vals, BxB_vals, params, filename, parallelize=False)
    Run a parameter scan over `TR_vals` × `BxB_vals` and save yields to CSV.

    Parameters
    - `TR_vals`, `BxB_vals`: iterables of parameter values
    - `params`: parameter dict (use `load_parameters(filename)` to load from `benchmarks_in/*.json`)
    - `filename`: string suffix for `parameter_scans/yield_{filename}.csv`
    - `parallelize`: bool, default `False`. When `True` uses `ProcessPoolExecutor` to run multiple solves concurrently.

    Output
    - Returns the CSV path (string) and writes the results with columns `TR`, `BxB`, `Y_final`.

plot_yield_comparison(filename, yield_color, tolerance=1e-3, only_close=False)
    Plot parameter-space points whose yields are close to an observed value.

Utilities
- `load_parameters(filename)` — load a benchmark JSON from `benchmarks_in/`.
- `YBL(y_func, log_tf)` — compute the B-L yield from solver dense output.

Notes on performance and numerical stability
- The code uses cached Bessel `kn` calls to accelerate repeated thermal-average evaluations.
- For stiff problems, `Radau` is used; `LSODA` is known to fail for some parameter choices (convergence warnings).
- The code includes a `parallelize` option to speed up large scans; keep it `False` when debugging.

Files
- `simplified_model.py` — core API and physics code.
- `contour_plot_simplified_model.py` — example script that calls `parameter_scan()` and plotting.
- `evolution_plots_simplified_model.py` — example script to generate evolution plots using `components_plot()`.

If you want, I can add per-function expanded docstrings (type hints and examples) and auto-generate a Sphinx site.
