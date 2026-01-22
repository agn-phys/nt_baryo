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

### boltzmann()
The function boltzmann() does the following
- Defines a system of 5 differential coupled Boltzmann equations, tracking the evolution of the inflaton energy density (phi), the radiation bath termperature (T), the comoving abundances of the auxiliary fields (xB and xG) and the B-L abundance (DeltaBL).
- Evolves the equations in logarithmic time x = ln(A), where A is the scale factor
- Uses a stiff implicit solver (Radau) with multiple fallbacks
- If that still fails, it chunks the time domain and stitches solutions together
- Converts everything back to physical time for the caller
- Issues a physics-level warning if the inflaton has not decayed


## Non thermal baryogenesis + dark matter

