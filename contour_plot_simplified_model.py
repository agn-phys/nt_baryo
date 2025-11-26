import numpy as np
import matplotlib.pyplot as plt

from simplified_model import load_parameters, run_parameter_scan, plot_yield_comparison

chosen_benchmark = 'benchmark_obs_yield'
params = load_parameters(f"{chosen_benchmark}.json")
print("Imported params:", params)

# Parameter range
TR_vals = np.linspace(1, 30)
BxB_vals = np.linspace(1e-1, 1)

# This takes a long time to run. Un-comment only when needed.
# Careful also that it will overwrite an existing 
# "yield_benchmark_obs_yield.csv' file.
# run_parameter_scan(TR_vals, BxB_vals, params, chosen_benchmark)

data = f"parameter_scans/yield_{chosen_benchmark}.csv"  
print(data)  
plot_yield_comparison(data, tolerance=0.05)

