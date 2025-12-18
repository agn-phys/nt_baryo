Quickstart — run benchmarks and scans

1) Create and activate virtualenv (recommended)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

2) Run a single-solve benchmark (Radau)

```bash
python3 benchmark_radau_timing.py
```

This prints single-solve timings and extrapolates timings for larger scans.

3) Run a small sequential parameter scan

```bash
python3 -c "from simplified_model import load_parameters, parameter_scan; params=load_parameters('benchmark_tests.json'); parameter_scan([10,20],[0.5,0.6],params,'my_seq_scan', parallelize=False)"
```

4) Run the same scan in parallel (faster on multi-core machines)

```bash
python3 -c "from simplified_model import load_parameters, parameter_scan; params=load_parameters('benchmark_tests.json'); parameter_scan([10,20],[0.5,0.6],params,'my_par_scan', parallelize=True)"
```

5) Generate evolution plots (single-run)

```bash
python3 evolution_plots_simplified_model.py
```

6) Inspect output CSV files in `parameter_scans/` and plots in `contour_plots/` or `components_plot_benchmark_*`.

Notes
- Use `parallelize=False` during development to get clearer tracebacks.
- For large scans, use `parallelize=True` and ensure enough CPU cores / memory.

