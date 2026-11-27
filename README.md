# Non-thermal baryogenesis solver

This repository contains scripts to solve a stiff system of coupled Boltzmann equations describing non-thermal baryo/leptogenesis through inflaton decay and decay/scattering of BSM states.

The Python implementation in `simplified_model/` covers the 5-component case (inflaton, two BSM states, radiation and B-L abundance) introduced in Ref. arXiv:1507.05584v1.

## Repository layout

- `simplified_model/` — Python solver, scan drivers, benchmarks, tests and generated output.
- `mathematica_notebooks/` — Mathematica notebooks used for derivations and cross-checks.
- `benchmarks_out/` — archived benchmark plots (PDF/PNG), grouped by mass or coupling parameters.
- `plots_from_mathematica/` — figures exported from the Mathematica notebooks.
- `references/` — reference papers and notes.
- `04.05.26-meeting_minutes.txt` — meeting notes from 4 May 2026.

## simplified_model

Purpose
- Provide a numerically robust Python solver for a 5-component stiff ODE system.
- Support parameter scans over `TR`/`BxB` and, in sequential mode, over arbitrary parameter pairs.
- Provide both sequential and multi-process parallel parameter scanning.

Current contents
- `simplified_model.py` — core physics and API: ODE right-hand side (`deriv`), `boltzmann()` solver wrapper, `parameter_scan()`, `parameter_scan_generalized()`, plotting helpers, yield helpers and utility functions.
- `TR_BxB_scan.py` — scan driver for `TR` × `BxB`. Select the benchmark, scan ranges, parallel mode and optional plotting at the top of the script.
- `md_mB_scan.py` — scan driver for `mB` × `md`.
- `boltzmann_tests.py` — manual diagnostic script. It runs a solve and produces component/yield plots when executed.
- `scatter_tests.py` — quick scatter plot of one yield CSV.
- `tests/` — pytest tests for core helper functions, the solver smoke path and log-time rescaling.
- `solver_validation_tests/` — historical scripts used to validate solver choice and parallel speedup. Some of these still call the older `parameter_scan` signature and need updating before they run against the current API.
- `benchmarks_in/` — JSON benchmark parameter sets used by the scan drivers and `load_parameters()`.
- `parameter_scans_TR_BxB_feb26/` — current `TR` × `BxB` scan output.
- `parameter_scans_mBmd/` — `mB` × `md` scan output.
- `parameter_scans_jan26/`, `parameter_scans/`, `parameter_scans_small/`, `parameter_scans_LSODA/`, `parameter_scans_old/` — earlier scan outputs kept for reference.
- `components_plots/` — evolution plots generated for selected benchmarks.
- `contour_plots/` — solver-comparison documents and plots.
- `boltzmann_integration/` — saved solver outputs for selected `TR`/`BxB` points.
- `Figure_1.png` — figure used with the model documentation.
- `requirements.txt` — Python dependencies (unpinned).
- `API_DOC.md`, `QUICKSTART.md`, `PARALLEL_SCAN_GUIDE.md`, `log_simplified_model.md` — documentation.
- `simplified_model copy.py`, `simplified_model_nolog_BROKEN.py`, `simplified_model_200226.zip` — archival snapshots. They are not imported by the current code.

Requirements
- Python 3.10+ recommended.
- Main packages: `numpy`, `scipy`, `pandas`, `matplotlib`, `sympy`.
- The test suite also requires `pytest`, which is not listed in `requirements.txt`.

Installation
```bash
cd simplified_model
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pip install pytest
```

Quickstart
1. Edit a benchmark in `benchmarks_in/*.json` if needed.
2. In `TR_BxB_scan.py` or `md_mB_scan.py`, choose the benchmark, scan range and parallel mode.
3. Run the script from `simplified_model/`:

```bash
python TR_BxB_scan.py
```

For a direct API call:

```python
import os
import numpy as np
import simplified_model as sm

params = sm.load_parameters("benchmark_obs_yield_mB1000_mG500_m010000.json")
os.makedirs("parameter_scans", exist_ok=True)

path = sm.parameter_scan(
    np.array([1.0, 10.0]),
    np.array([0.1, 1.0]),
    params,
    "parameter_scans",
    "example_scan",
    parallelize=True,
)
print(path)
```

This writes `parameter_scans/yield_example_scan.csv` with columns `TR`, `BxB`, `Y_final`.

Run the tests from `simplified_model/`:

```bash
python -m pytest tests
```

### boltzmann()

`boltzmann()` does the following:
- Defines a system of 5 coupled Boltzmann equations tracking the inflaton energy density (`phi`), the radiation bath temperature (`T`), the comoving abundances of the auxiliary fields (`xB`, `xG`) and the B-L abundance (`DeltaBL`).
- Evolves the equations in logarithmic time `x = ln(A)`, where `A` is the scale factor.
- Uses a stiff implicit solver (`Radau`) with a fallback chain that includes relaxed tolerances and `BDF`.
- If those attempts still fail, chunks the time domain and stitches the solutions together.
- Returns results in physical time. On the normal solver path, the dense-output callable expects log-time input; the chunked fallback uses a physical-time interpolator.
- Issues a warning if the inflaton has not decayed by the final time.

Use `YBL_final(sol)` for the final B-L yield. On the normal solver path, `YBL(sol.sol, t)` gives a time series for physical time `t`.

### Notes and limitations

- `parameter_scan()` and `parameter_scan_generalized()` write results incrementally to CSV. The output folder must already exist.
- Parallel mode uses up to `min(4, cpu_count)` worker processes. Row order in the CSV follows task completion, not the input order.
- In parallel mode the `stop_at_inflaton_decay` and `stop_at_XG_decay` flags are not forwarded to the worker.
- `parameter_scan_generalized()` defaults to `parallelize=True`, but its parallel worker currently returns `TR`/`BxB` column names. Parallel generalized scans are therefore only directly correct for `TR` × `BxB`; use `parallelize=False` for other parameter pairs, or adapt `_solve_single_point()`.
- The `stop_at_XG_decay` flag currently uses the same phi-based event as `stop_at_inflaton_decay`; treat it as a placeholder.
- Use `parallelize=False` when debugging to get clearer tracebacks.
- For large scans, parallel mode usually gives near-linear speedup until CPU or I/O is saturated.
