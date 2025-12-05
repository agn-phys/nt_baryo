import time
import numpy as np
from simplified_model import load_parameters, boltzmann, YBL

# Load benchmark parameters
params = load_parameters('benchmark_giorgio.json')
print("Benchmark parameters:", params)
print("\nRunning a single ODE solve to benchmark timing...\n")

# Time a single solve (default solver options)
start_time = time.time()
soln = boltzmann(**params)
solve_time = time.time() - start_time

print(f"Default solve time: {solve_time:.2f} seconds")
print(f"Solver finished: success={soln.success}, message='{soln.message}'")
print(f"nfev={getattr(soln, 'nfev', None)}, njev={getattr(soln, 'njev', None)}, number of timesteps={len(soln.t)}")

# Calculate YBL value
y_func = soln.sol
tf = params['tf']
y_final = YBL(y_func, np.log10(tf))
print(f"Final Y_BL: {y_final:.6e}")

print('\n--- Extrapolated timing for 10x10 parameter scan (100 points) ---')
total_points = 100  # 10x10 grid
sequential_time = solve_time * total_points
parallel_time_4workers = sequential_time / 4

print(f"Sequential: {sequential_time:.0f} seconds = {sequential_time/60:.1f} minutes")
print(f"Parallel (4 workers): {parallel_time_4workers:.0f} seconds = {parallel_time_4workers/60:.1f} minutes")
