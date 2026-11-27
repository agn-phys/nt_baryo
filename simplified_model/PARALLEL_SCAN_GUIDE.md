# Parallel parameter scans

`parameter_scan()` and `parameter_scan_generalized()` can run each ODE solve in a separate process. Sequential mode remains available for debugging and for parameter pairs that the parallel worker does not currently support.

## How it works

- Each grid point is packaged as `(x, y, local_params, tf)`.
- `ProcessPoolExecutor` submits the tasks to worker processes.
- The worker function is `_solve_single_point()`, defined at module level so it can be pickled.
- The worker calls `boltzmann()` and returns `{"TR": x, "BxB": y, "Y_final": ...}`.
- Failed solves return `Y_final = NaN` and do not stop the scan.
- Results are appended to the CSV as tasks complete, so row order is not deterministic.

Worker count
- The implementation uses `min(4, multiprocessing.cpu_count())` workers.
- Each worker has its own Python process, memory space and Bessel cache.

## Usage

### `TR` × `BxB`

```python
import os
import numpy as np
import simplified_model as sm

params = sm.load_parameters("benchmark_obs_yield_mB1000_mG500_m010000.json")
os.makedirs("parameter_scans", exist_ok=True)

sm.parameter_scan(
    np.array([1.0, 10.0, 20.0]),
    np.array([0.1, 0.5, 1.0]),
    params,
    "parameter_scans",
    "tr_bxb_example",
    parallelize=True,
)
```

Output: `parameter_scans/yield_tr_bxb_example.csv`.

### General parameter pair

```python
sm.parameter_scan_generalized(
    np.array([1e3, 3e3, 1e4]),
    np.array([1e3, 1e4]),
    "mB",
    "md",
    params,
    "parameter_scans_mBmd",
    "mB_md_example",
    parallelize=False,
)
```

`parameter_scan_generalized()` defaults to `parallelize=True`, but the parallel worker always returns `TR`/`BxB` column names. Use `parallelize=False` for parameter pairs other than `TR` × `BxB`, or adapt `_solve_single_point()` first.

## Current limitations

- `stop_at_inflaton_decay` and `stop_at_XG_decay` are only forwarded to `boltzmann()` in sequential mode.
- The parallel worker returns `TR`/`BxB` keys regardless of the requested parameter names.
- The output folder must already exist.
- Process-pool startup and teardown add a small fixed cost, which is noticeable for very small grids.
- Floating-point results can differ slightly between sequential and parallel runs because task scheduling changes the order of independent solves.

## When to use each mode

Use `parallelize=False` when:
- debugging the solver or a scan driver;
- running a scan over parameter names other than `TR`/`BxB`;
- running a very small grid where process startup dominates;
- deterministic row ordering is useful.

Use `parallelize=True` when:
- running a production `TR` × `BxB` scan;
- multiple CPU cores are available;
- individual solves take long enough to dominate process startup.

## Validation scripts

The `solver_validation_tests/` folder contains historical scripts for timing and comparing sequential and parallel runs:

- `benchmark_single_solve.py`
- `benchmark_radau_timing.py`
- `benchmark_solver_comparison.py`
- `benchmark_solver_methods.py`
- `test_parallel_scan.py`
- `test_parallel_quick.py`

Some of the parallel test scripts still call the older `parameter_scan` signature without `folder_out` and `filename_out`. Update those calls before running them against the current API.
