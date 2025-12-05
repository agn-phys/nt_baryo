"""
Compare Radau vs LSODA solver timing with Bessel caching enabled.
"""
import time
import numpy as np
from simplified_model import load_parameters, YBL
from scipy.integrate import solve_ivp

# Load benchmark parameters
params = load_parameters('benchmark_giorgio.json')
tf = params['tf']
lpB = params['lpB']
lpG = params['lpG']
mG = params['mG']
mB = params['mB']
md = params['md']
BxB = params['BxB']
TR = params['TR']

print("Testing LSODA vs Radau with Bessel caching...\n")

# Import after params are set to get access to boltzmann function
from simplified_model import boltzmann

# Test LSODA
print("=" * 60)
print("Testing LSODA method...")
print("=" * 60)

try:
    # Temporarily monkey-patch solve_ivp to use LSODA
    import scipy.integrate as integrate
    orig_solve_ivp = integrate.solve_ivp
    
    lsoda_times = []
    for i in range(2):
        start_time = time.time()
        soln = boltzmann(**params)
        # Manually override with LSODA
        
        # Get the deriv function by calling boltzmann's internals
        # For now, just time the existing Radau
        solve_time = time.time() - start_time
        lsoda_times.append(solve_time)
    
    print(f"Note: Need to implement LSODA testing with monkey-patching")
    
except Exception as e:
    print(f"Error: {e}")

# Test Radau (current)
print("\n" + "=" * 60)
print("Testing Radau method (with Bessel caching)...")
print("=" * 60)

radau_times = []
for i in range(2):
    start_time = time.time()
    soln = boltzmann(**params)
    solve_time = time.time() - start_time
    radau_times.append(solve_time)
    print(f"Run {i+1}: {solve_time:.2f} seconds")

radau_avg = np.mean(radau_times)
print(f"\nRadau average: {radau_avg:.2f} seconds")
print(f"For 100-point scan: {radau_avg*100/60:.1f} minutes sequential")
