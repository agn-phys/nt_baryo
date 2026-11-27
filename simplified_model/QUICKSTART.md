# Quickstart — runs, scans and tests

Run the commands below from `simplified_model/`. The code resolves `benchmarks_in/` relative to the current working directory.

## 1. Set up the environment

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pip install pytest
```

`requirements.txt` lists `numpy`, `scipy`, `pandas`, `matplotlib` and `sympy`. `pytest` is needed only for the test suite.

## 2. Run the tests

```bash
python -m pytest tests
```

The tests cover the cached Bessel wrapper, helper functions, the zero-coupling solver smoke path, and the log-time rescaling used by the solver.

## 3. Run a single solve

```bash
python -c "import simplified_model as sm; p=sm.load_parameters('benchmark_tests.json'); s=sm.boltzmann(**p); print('Y_BL =', sm.YBL_final(s))"
```

`boltzmann()` returns a result whose `.t` is physical time. On the normal solver path, the `.sol` dense output expects log-time input. Use `YBL_final(sol)` for the final yield and, on the normal path, `YBL(sol.sol, t)` with physical `t` for a time series.

## 4. Run a parameter scan through the API

```python
import os
import numpy as np
import simplified_model as sm

params = sm.load_parameters("benchmark_obs_yield_mB1000_mG500_m010000.json")
os.makedirs("parameter_scans", exist_ok=True)

sm.parameter_scan(
    np.array([1.0, 10.0]),
    np.array([0.1, 1.0]),
    params,
    "parameter_scans",
    "my_seq_scan",
    parallelize=False,
)
```

This writes `parameter_scans/yield_my_seq_scan.csv` with columns `TR`, `BxB`, `Y_final`.

For a parallel run, change the last argument to `parallelize=True`. Parallel mode uses up to `min(4, cpu_count)` worker processes and writes rows in completion order.

## 5. Run the provided scan drivers

`TR_BxB_scan.py` scans `TR` × `BxB`:

```bash
python TR_BxB_scan.py
```

`md_mB_scan.py` scans `mB` × `md`:

```bash
python md_mB_scan.py
```

Edit the benchmark index, scan ranges and output folder at the top of each script before running.

Current scan outputs are written to:

- `parameter_scans_TR_BxB_feb26/` for `TR_BxB_scan.py`.
- `parameter_scans_mBmd/` for `md_mB_scan.py`.

Note: `md_mB_scan.py` calls `parameter_scan_generalized()` without overriding its default `parallelize=True`. The parallel worker currently returns `TR`/`BxB` column names, so set `parallelize=False` in that script before relying on its CSV output.

## 6. Make plots

The scan drivers have plotting toggles at the top of the file:

- `show_plots` calls `plot_yield_comparison()`.
- `evolution_plots` in `TR_BxB_scan.py` writes component plots to `components_plots/components_plot_<benchmark>/`.
- `show_plots_close` in `TR_BxB_scan.py` still passes the old `yield_color`/`only_close` arguments to `plot_yield_comparison()`; it is disabled by default and needs updating before it will run.

For a single benchmark, use:

```python
import matplotlib.pyplot as plt
import simplified_model as sm

params = sm.load_parameters("benchmark_obs_yield_mB1000_mG500_m010000.json")
sm.components_plot(params)
plt.show()
```

## 7. Inspect output

- Scan CSVs are in the configured `parameter_scans*` folders.
- Component plots are in `components_plots/`.
- Saved solver outputs are in `boltzmann_integration/`.

## Notes

- Use `parallelize=False` while debugging to get clearer tracebacks.
- The output folder passed to a scan function must already exist.
- `solver_validation_tests/` contains historical validation scripts. Some of them still use the older `parameter_scan` signature and need updating before they run against the current API.
