import numpy as np
import matplotlib.pyplot as plt

from simplified_model import load_parameters, parameter_scan, plot_yield_comparison

chosen_benchmark = 'benchmark_obs_yield_mB5000_mG1000_m020000'

"""Generate parameter scan data for yield plots."""
params = load_parameters(f"{chosen_benchmark}.json")
print("Imported params:", params)
# Parameter range
TR_vals = np.linspace(1, 30, num = 10)
BxB_vals = np.linspace(1e-1, 1, num = 10)


run_parameter_scan = False

# Set use_parallel=True to run on multiple cores (~4x faster)
# Set use_parallel=False (default) to run sequentially (safer/simpler debugging)
use_parallel = True

if run_parameter_scan:
    """Run parameter scan and save results to CSV."""
    print(f"Running parameter scan ({'parallel' if use_parallel else 'sequential'} mode)...")
    parameter_scan(TR_vals, BxB_vals, params, chosen_benchmark, parallelize=use_parallel)
    print("Parameter scan complete.")

show_plots = True

if show_plots:
    plt.figure(figsize=(8, 6))
    cmap = plt.cm.plasma #gist_ncar
    colors = cmap(np.linspace(0, 1, 7))
    tolerance = 0.85
    plot_yield_comparison(chosen_benchmark, 'red', tolerance=tolerance, only_close=True)

    plt.show()
