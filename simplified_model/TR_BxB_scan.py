import numpy as np
import matplotlib.pyplot as plt

import simplified_model as sm
import os
from multiprocessing import Pool

benchmarks_list =['benchmark_obs_yield_mB200_mG80_m01000', # 0
                    'benchmark_obs_yield_mB4e2_mG8e1_m01e3', # 1
                    'benchmark_obs_yield_mB3e4_mG1e4_m01e5', # 2
                    'benchmark_obs_yield_mB3e4_mG1e4_m02e5', # 3
                    'benchmark_obs_yield_mB1e4_mG5e3_m05e4', # 4
                    'benchmark_obs_yield_mB400_mG100_m02000', # 5
                    'benchmark_obs_yield_mB1000_mG500_m05000', # 6
                    'benchmark_obs_yield_mB1000_mG500_m010000', # 7
                    'benchmark_obs_yield_mB1000_mG500_m020000', # 8
                    'benchmark_obs_yield_mB2000_mG1000_m010000', # 9
                    'benchmark_obs_yield_mB5000_mG1000_m020000'] # 10

chosen_benchmark = benchmarks_list[1]  # Select benchmark to run
folder_out = "parameter_scans_TR_BxB_feb26" # Folder in which to save parameter scan results
os.makedirs(folder_out, exist_ok=True)
filename_out = chosen_benchmark # Filename for parameter scan results

"""Generate parameter scan data for yield plots."""
params = sm.load_parameters(f"{chosen_benchmark}.json")
local_params = params.copy()
local_params.update({'tf': 10**17}) # Set final time to a large value to ensure convergence
print("Used params:", local_params)

# Parameter range
# Set num to higher values for finer scans
TR_vals = np.linspace(1, 30, num=2)
BxB_vals = np.linspace(1e-1, 1, num=2)
# TR_vals = [3.36734693877551, 4.551020408163265, 5.142857142857142, 6.326530612244898]
# BxB_vals = [0.11836734693877551, 0.15510204081632656, 0.9816326530612246, 0.3204081632653062, 0.5959183673469388]

run_parameter_scan = True
show_plots = False
show_plots_close = False
evolution_plots = False

# Set use_parallel=True to run on multiple cores (~4x faster)
# Set use_parallel=False (default) to run sequentially
use_parallel = True

################################################################################

if run_parameter_scan:
    """Run parameter scan and save results to CSV."""
    print(f"Running parameter scan ({'parallel' if use_parallel else 'sequential'} mode)...")
    sm.parameter_scan_generalized(TR_vals, BxB_vals, 'TR', 'BxB', local_params, 
                                  folder_out, filename_out, parallelize=use_parallel,
                                  stop_at_inflaton_decay=False, stop_at_XG_decay=False)
    print("Parameter scan complete.")

if show_plots:
    plt.figure(figsize=(8, 6))
    tol = 0.98
    # plt.xlim(TR_vals[0], TR_vals[-1])
    # plt.ylim(BxB_vals[0], BxB_vals[-1])
    sm.plot_yield_comparison(folder_out, filename_out, tolerance=tol)

    plt.show()
    # plt.savefig(f"{folder_out}/figs/{chosen_benchmark}.png")   

if show_plots_close:
    plt.figure(figsize=(8, 6))
    cmap = plt.cm.plasma #plasma #gist_ncar
    shown_benchmarks = benchmarks_list[1:2]
    colors = cmap(np.linspace(0.1, 1, len(shown_benchmarks)))
    tolerance = 0.5
    plt.xlim(TR_vals[0], TR_vals[-1])
    plt.ylim(BxB_vals[0], BxB_vals[-1])
    for i, benchmark in enumerate(shown_benchmarks):
        filename_out = benchmark
        color = colors[i]
        sm.plot_yield_comparison(folder_out, filename_out, color, tolerance=tolerance, only_close=True)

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
        sm.components_plot(local_params_copy)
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
