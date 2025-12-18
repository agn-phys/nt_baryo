# Non-thermal baryogenesis solver (nonth_baryo)

This repository contains a simplified model and utilities to solve a stiff system of coupled Boltzmann equations describing non-thermal baryo/leptogenesis (inflaton decay, particle abundances, temperature evolution and B-L asymmetry).

Purpose
- Provide a numerically robust Python solver for a 5-component stiff ODE system.
- Support parameter scans across reheating temperature (`TR`) and baryon parameter (`BxB`) and export yields.
- Provide both single-threaded (sequential) and multi-process parallel parameter scanning.

Contents
- `simplified_model.py` — Core physics code: ODE RHS (`deriv`), `boltzmann()` solver wrapper, `parameter_scan()` (sequential + parallel), plotting helpers and utility functions.
- `contour_plot_simplified_model.py` — Example script to run a parameter scan and (optionally) plot results.
- `evolution_plots_simplified_model.py` — Example script to generate evolution plots for chosen parameters.
- `benchmark_*` — Small scripts used to time single solves and compare solver settings.
- `PARALLEL_SCAN_GUIDE.md` — Guide describing how parallel scans work (created earlier).

Quick highlights of recent improvements
- Bessel function caching (`functools.lru_cache`) to avoid repeated `kn` evaluations.
- Non-disruptive `parallelize` option in `parameter_scan()` so you can opt into parallel runs.
- Fixed `dgR()` input mismatch and removed a source of `RuntimeWarning: invalid value encountered in log`.

Requirements
- Python 3.10+ recommended
- See `requirements.txt` for the main Python packages used.

Installation
```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Quickstart
1. Edit benchmarks in `benchmarks_in/*.json` if needed.
2. Run a single solve benchmark:
```bash
python3 benchmark_radau_timing.py
```
3. Run a small parameter scan (sequential):
```bash
python3 -c "from simplified_model import load_parameters, parameter_scan; params=load_parameters('benchmark_tests.json'); parameter_scan([10,20],[0.5,0.6],params,'my_scan', parallelize=False)"
```
4. Run the same scan in parallel:
```bash
python3 -c "from simplified_model import load_parameters, parameter_scan; params=load_parameters('benchmark_tests.json'); parameter_scan([10,20],[0.5,0.6],params,'my_scan', parallelize=True)"
```

Notes & tips
- Use `parallelize=False` when debugging; parallel mode spawns processes and can make tracebacks less direct.
- `parameter_scan(..., parallelize=True)` uses up to 4 workers by default (bounded by CPU count).
- For large scans, parallel mode will usually give near-linear speedup until you saturate CPU or I/O.

Where to look next
- `simplified_model.py`: start here for algorithm, physics constants and main API.
- `PARALLEL_SCAN_GUIDE.md`: details on parallel execution and expected speedups.

If you want, I can generate a Sphinx-style HTML site next or add docstrings to every function for automated extraction.
