"""
Quick test of parallel implementation with smaller grid.
"""
import time
import numpy as np
from simplified_model import load_parameters, parameter_scan

params = load_parameters('benchmark_giorgio.json')
print("Quick test: 1x2 = 2 solves\n")

TR_vals = np.array([10])
BxB_vals = np.array([0.5, 0.6])

# Sequential
print("Sequential mode:")
start = time.time()
parameter_scan(TR_vals, BxB_vals, params, 'test_seq_quick', parallelize=False)
seq_time = time.time() - start
print(f"Time: {seq_time:.1f}s\n")

# Parallel
print("Parallel mode:")
start = time.time()
parameter_scan(TR_vals, BxB_vals, params, 'test_par_quick', parallelize=True)
par_time = time.time() - start
print(f"Time: {par_time:.1f}s\n")

print(f"Speedup: {seq_time/par_time:.2f}x")
