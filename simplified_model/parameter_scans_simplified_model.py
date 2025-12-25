import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from simplified_model import load_parameters, parameter_scan, plot_yield_comparison, components_plot, boltzmann
import os
from multiprocessing import Pool

benchmarks_list =['benchmark_obs_yield_mB200_mG80_m01000', # Doesn't run to completion for high TR
                    'benchmark_obs_yield_mB4e2_mG8e1_m01e3', # Doesn't run to completion for high TR
                    'benchmark_obs_yield_mB3e4_mG1e4_m01e5', # Okay
                    'benchmark_obs_yield_mB1e4_mG5e3_m05e4', # Okay
                    'benchmark_obs_yield_mB400_mG100_m02000', # Doesn't run to completion for high TR
                    'benchmark_obs_yield_mB1000_mG500_m05000', # Okay
                    'benchmark_obs_yield_mB1000_mG500_m010000', # Okay
                    'benchmark_obs_yield_mB1000_mG500_m020000', # Okay
                    'benchmark_obs_yield_mB2000_mG1000_m010000', # Okay
                    'benchmark_obs_yield_mB5000_mG1000_m020000'] # Okay

chosen_benchmark = benchmarks_list[0]

"""Generate parameter scan data for yield plots."""
params = load_parameters(f"{chosen_benchmark}.json")
local_params = params.copy()
local_params.update({'tf': 10**15}) # Set final time to a large value to ensure convergence
# print("Used params:", local_params)

test_params = params.copy()
test_params.update({'tf': 10**15, 'TR': 8, 'BxB': 0.1})
print("Testing boltzmann integration with params:", test_params)

# output = boltzmann(**test_params, n_eval = 10**5)
# with open(f"boltzmann_integration/TR{test_params['TR']:.1f}_BxB{test_params['BxB']:.1f}.txt", "w") as f:
#     f.write(str(output))
# print(np.any(np.isnan(output.y)))
# print(np.any(np.isinf(output.y)))

# Parameter range
TR_vals = np.linspace(8, 30, num=1)
BxB_vals = np.linspace(1e-1, 1, num=1)

run_parameter_scan = False
show_plots = False
show_plots_close = False
evolution_plots = True

folder_out = "parameter_scans_small"
filename_out = chosen_benchmark

# Set use_parallel=True to run on multiple cores (~4x faster)
# Set use_parallel=False (default) to run sequentially (safer/simpler debugging)
use_parallel = True

################################################################################

if run_parameter_scan:
    """Run parameter scan and save results to CSV."""
    print(f"Running parameter scan ({'parallel' if use_parallel else 'sequential'} mode)...")
    parameter_scan(TR_vals, BxB_vals, local_params, folder_out, filename_out, parallelize=use_parallel)
    print("Parameter scan complete.")

if show_plots:
    plt.figure(figsize=(8, 6))
    tolerance = 0.8
    plt.xlim(TR_vals[0], TR_vals[-1])
    plt.ylim(BxB_vals[0], BxB_vals[-1])
    plot_yield_comparison(folder_out, filename_out, 'red', tolerance=tolerance, only_close=False)

    plt.show()
    

if show_plots_close:
    plt.figure(figsize=(8, 6))
    cmap = plt.cm.gist_ncar #plasma #gist_ncar
    colors = cmap(np.linspace(0, 1, 7))
    tolerance = 0.8
    plt.xlim(TR_vals[0], TR_vals[-1])
    plt.ylim(BxB_vals[0], BxB_vals[-1])
    benchmarks_list =['benchmark_obs_yield_mB200_mG80_m01000',
                      'benchmark_obs_yield_mB4e2_mG8e1_m01e3',
                      'benchmark_obs_yield_mB3e4_mG1e4_m01e5',
                      'benchmark_obs_yield_mB1e4_mG5e3_m05e4']
    for i, benchmark in enumerate(benchmarks_list):
        folder_out = "parameter_scans"
        filename_out = benchmark
        color = colors[i]
        plot_yield_comparison(folder_out, filename_out, color, tolerance=tolerance, only_close=True)

    plt.show()
    
if evolution_plots:
    """Generate evolution plots for chosen benchmark."""
    print("Generating evolution plots...")
    folder_name = f"components_plots/components_plot_{chosen_benchmark}"
    os.makedirs(folder_name, exist_ok=True)
    
    
    def generate_and_save_plot(args):
        i, j, TR, BxB, local_params, folder_name = args
        local_params_copy = local_params.copy()
        local_params_copy.update({'TR': TR, 'BxB': BxB})
        components_plot(local_params_copy)
        plt.savefig(f"{folder_name}/plot_TR{TR:.1f}_BxB{BxB:.1f}.png")
        plt.close()
    
    tasks = [(i, j, TR, BxB, local_params, folder_name) 
             for i, TR in enumerate(TR_vals) 
             for j, BxB in enumerate(BxB_vals)]
    
    if use_parallel:
        with Pool() as pool:
            pool.map(generate_and_save_plot, tasks)
    else:
        for task in tasks:
            generate_and_save_plot(task)
    
    print(f"Evolution plots saved to {folder_name}/")
