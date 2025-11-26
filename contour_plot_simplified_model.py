import numpy as np
import matplotlib.pyplot as plt

from simplified_model import load_parameters, parameter_scan, plot_yield_comparison

chosen_benchmark = 'benchmark_obs_yield'

"""Generate parameter scan data for yield plots."""
params = load_parameters(f"{chosen_benchmark}.json")
print("Imported params:", params)
# Parameter range
TR_vals = np.linspace(1, 30, num = 10)
BxB_vals = np.linspace(1e-1, 1, num = 10)


run_parameter_scan = False 

if run_parameter_scan:

    """Run parameter scan and save results to CSV."""
    parameter_scan(TR_vals, BxB_vals, params, chosen_benchmark)

# data = f"parameter_scans/yield_{chosen_benchmark}.csv"  
# plot_yield_comparison(data, tolerance=tolerance, only_close=True)

plt.figure(figsize=(8, 6))
cmap = plt.cm.plasma #gist_ncar
colors = cmap(np.linspace(0, 1, 7))
tolerance = 0.4
plot_yield_comparison("benchmark_obs_yield_mB3e4_mG1e4_m01e5", colors[0], tolerance=tolerance, only_close=True)
plot_yield_comparison("benchmark_obs_yield", colors[1], tolerance=tolerance, only_close=True)
plot_yield_comparison("benchmark_obs_yield_mB1e4_mG5e3_m05e4", colors[2], tolerance=tolerance, only_close=True)
plot_yield_comparison("benchmark_obs_yield_mB400_mG100_m02000", colors[3], tolerance=tolerance, only_close=True)
plot_yield_comparison("benchmark_obs_yield_mB1000_mG500_m020000", colors[4], tolerance=tolerance, only_close=True)
plot_yield_comparison("benchmark_obs_yield_mB2000_mG1000_m010000", colors[5], tolerance=tolerance, only_close=True)
plot_yield_comparison("benchmark_obs_yield_mB5000_mG1000_m020000", colors[6], tolerance=tolerance, only_close=True)

plt.show()

