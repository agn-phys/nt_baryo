import numpy as np
import matplotlib.pyplot as plt

import simplified_model as sm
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

chosen_benchmark = benchmarks_list[3]  # Select benchmark to run
folder_out = "parameter_scans_mBmd" # Folder in which to save parameter scan results
filename_out = chosen_benchmark # Filename for parameter scan results

"""Generate parameter scan data for yield plots."""
params = sm.load_parameters(f"{chosen_benchmark}.json")
local_params = params.copy()
local_params.update({'tf': 10**13}) # Set final time to a large value to ensure convergence
print("Used params:", local_params)

# Parameter range
# Set num to higher values for finer scans
mB_vals = [1e3, 3e3, 3e4]#np.linspace(1000, 1001, num=2)
md_vals = [1e3, 1e4, 1e5] #np.linspace(10000, 10001, num=2)

run_parameter_scan = True
show_plots = False

################################################################################

if run_parameter_scan:
    """Run parameter scan and save results to CSV."""
    sm.parameter_scan_generalized(mB_vals, md_vals, 'mB', 'md', local_params, folder_out, filename_out)
    print("Parameter scan complete.")

if show_plots:
    plt.figure(figsize=(8, 6))
    tolerance = 1
    sm.plot_yield_comparison(folder_out, filename_out, 'red', tolerance=tolerance, only_close=False)

    plt.show()    
