"""
Benchmark timing with current Radau solver and Bessel caching enabled.
Compare to baseline to see speedup from caching optimization.
"""
import time
import numpy as np
from simplified_model import load_parameters, boltzmann, YBL

# Load benchmark parameters
params = load_parameters('benchmark_giorgio.json')
print("Benchmark parameters (giorgio):", params)
print("\nTiming Radau solver with Bessel caching enabled...\n")

# Run single solve (takes ~20s)
start_time = time.time()
soln = boltzmann(**params)
solve_time = time.time() - start_time

print(f"Single solve: {solve_time:.2f} seconds")
print(f"  Solver finished: success={soln.success}, message='{soln.message}'")
print(f"  nfev={getattr(soln, 'nfev', None)}, njev={getattr(soln, 'njev', None)}, steps={len(soln.t)}")

# Calculate YBL value
y_func = soln.sol
tf = params['tf']
y_final = YBL(y_func, np.log10(tf))
print(f"  Final Y_BL: {y_final:.6e}\n")

# Extrapolate for parameter scan
total_points = 100  # 10x10 grid
sequential_time = solve_time * total_points
parallel_time_4workers = sequential_time / 4

print(f"--- Extrapolated timing for 10x10 parameter scan (100 points) ---")
print(f"Sequential: {sequential_time:.0f} seconds = {sequential_time/60:.1f} minutes")
print(f"Parallel (4 workers): {parallel_time_4workers:.0f} seconds = {parallel_time_4workers/60:.1f} minutes")
