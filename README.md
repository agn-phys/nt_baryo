# Non-thermal baryogenesis solver

This repository contains scripts to solve a stiff system of coupled Boltzmann equations, describing non-thermal baryo/leptogenesis proceeding through inflaton decay and decay/scattering of BSM states.

## simplified_model
Contains scripts for the 5-component case (inflaton, 2 BSM states, radiation and B-L abundance), introduced in Ref. arXiv:1507.05584v1

Purpose
- Provide a numerically robust Python solver for a 5-component stiff ODE system.
- Support parameter scans
- Provide both single-threaded (sequential) and multi-process parallel parameter scanning.

Contents
- `simplified_model.py` — Core physics code: ODE RHS (`deriv`), `boltzmann()` solver wrapper, `parameter_scan()` (sequential or parallel), plotting helpers and utility functions.
- `parameter_scans_simplified_model.py` — Script to run a parameter scan, given an input benchmark (choice of parameters, in benchmark_in subfolder) and (optionally) plot results.
- `PARALLEL_SCAN_GUIDE.md` — Guide describing how parallel scans work (created earlier).

Quick highlights of recent improvements
- Bessel function caching (`functools.lru_cache`) to avoid repeated `kn` evaluations.
- Non-disruptive `parallelize` option in `parameter_scan()` so you can opt into parallel runs.
- Fixed `dgR()` input mismatch and removed a source of `RuntimeWarning: invalid value encountered in log`.
- Introduced inflaton decay check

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
1. Edit benchmarks in `benchmarks_in/*.json` if needed. Some example benchmarks are already included in the folder and in parameter_scans_simplified_model.py for ease of use
2. In parameter_scans_simplified_model.py, 
- Choose benchmark
- Choose parameter scan range (default: TR_vals = np.linspace(1, 30, num=10), BxB_vals = np.linspace(1e-1, 1, num=10))
- Activate desired process

Notes & tips
- Use `parallelize=False` when debugging; parallel mode spawns processes and can make tracebacks less direct.
- `parameter_scan(..., parallelize=True)` uses up to 4 workers by default (bounded by CPU count).
- For large scans, parallel mode will usually give near-linear speedup until you saturate CPU or I/O.

## Non thermal baryogenesis + dark matter

