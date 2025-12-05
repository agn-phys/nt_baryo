"""
Test the new parallelize parameter in parameter_scan.
Compare sequential vs parallel execution on a small grid.
"""
import time
import numpy as np
from simplified_model import load_parameters, parameter_scan

# Load parameters
params = load_parameters('benchmark_giorgio.json')
print("Testing parallel parameter_scan implementation\n")

# Small test grid: 2x2 = 4 solves
TR_vals = np.linspace(10, 20, num=2)
BxB_vals = np.linspace(0.5, 0.6, num=2)

print(f"Test grid: {len(TR_vals)} TR values × {len(BxB_vals)} BxB values = {len(TR_vals)*len(BxB_vals)} solves")
print(f"Expected time per solve: ~20s\n")

# Test SEQUENTIAL (default)
print("="*60)
print("TEST 1: Sequential mode (parallelize=False, default)")
print("="*60)
start = time.time()
result_seq = parameter_scan(TR_vals, BxB_vals, params, 'test_seq', parallelize=False)
seq_time = time.time() - start
print(f"Sequential time: {seq_time:.1f} seconds\n")

# Test PARALLEL
print("="*60)
print("TEST 2: Parallel mode (parallelize=True)")
print("="*60)
start = time.time()
result_par = parameter_scan(TR_vals, BxB_vals, params, 'test_par', parallelize=True)
par_time = time.time() - start
print(f"Parallel time: {par_time:.1f} seconds\n")

# Compare
print("="*60)
print("COMPARISON")
print("="*60)
print(f"Sequential:  {seq_time:.1f}s")
print(f"Parallel:    {par_time:.1f}s")
print(f"Speedup:     {seq_time/par_time:.2f}x faster with parallel")
print(f"Overhead:    {par_time - seq_time:.1f}s (ProcessPool startup/teardown)")
