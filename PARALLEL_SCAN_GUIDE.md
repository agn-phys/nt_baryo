# Parallel Parameter Scan Implementation

## What is Parallel Execution?

Parallel execution means solving multiple ODE systems simultaneously on different CPU cores, instead of solving them one-by-one sequentially.

### Sequential (Original):
```
Core 1: TR=1, BxB=0.1 → solve (20s) → TR=1, BxB=0.2 → solve (20s) → ... → TR=10, BxB=1 → solve (20s)
Total time: 100 solves × 20s = 2000s ≈ 33 minutes
```

### Parallel (New):
```
Core 1: TR=1, BxB=0.1 → solve (20s)     ┐
Core 2: TR=1, BxB=0.2 → solve (20s)     ├─ All happen simultaneously!
Core 3: TR=1, BxB=0.3 → solve (20s)     │
Core 4: TR=1, BxB=0.4 → solve (20s)     ┘
        (next batch of 4)
Total time: ~2000s / 4 ≈ 500s ≈ 8-9 minutes
Speedup: ~4x
```

## Implementation Details

### What Was Added

1. **Module-level worker function** (`_solve_single_point`):
   - Takes a single (TR, BxB) pair and solves the ODE
   - Must be at module level (not nested) to be picklable by ProcessPoolExecutor
   - Handles errors gracefully (returns NaN if solve fails)

2. **Parallel mode in `parameter_scan()`**:
   - New parameter: `parallelize=False` (default: sequential, safe behavior)
   - When `parallelize=True`: Uses `ProcessPoolExecutor` with 4 workers
   - Automatically detects CPU count and uses up to 4 cores
   - Shows progress as tasks complete

3. **Updated contour_plot script**:
   - New variable: `use_parallel = False` (easily toggle)
   - Prints mode information to console

### How It Works

1. All ODE problems are queued to the ProcessPoolExecutor
2. Available cores grab tasks and solve them independently
3. Results are collected and merged as they complete
4. Final DataFrame is saved to CSV (same format as sequential)

## Usage

### Default Behavior (Sequential - Safe)
```python
from simplified_model import parameter_scan, load_parameters

params = load_parameters('benchmark_giorgio.json')
TR_vals = [10, 20, 30]
BxB_vals = [0.5, 0.6, 0.7]

# Sequential (original behavior)
parameter_scan(TR_vals, BxB_vals, params, 'output', parallelize=False)
```

### Parallel Mode (Faster)
```python
# Parallel (~4x speedup with 4 cores)
parameter_scan(TR_vals, BxB_vals, params, 'output', parallelize=True)
```

### In contour_plot_simplified_model.py
```python
use_parallel = False  # Change to True for parallel execution
parameter_scan(TR_vals, BxB_vals, params, chosen_benchmark, parallelize=use_parallel)
```

## Performance Results

### Test: 2 ODE solves
- **Sequential**: 33.7s (2 × ~17s each)
- **Parallel**: 23.4s (both cores active, minimal overhead)
- **Speedup**: 1.44x

### Estimated Performance: 100 ODE solves (10×10 grid)
- Single solve time: ~20s (with Bessel caching)
- **Sequential**: 2000s ≈ 33 minutes
- **Parallel (4 cores)**: ~500s ≈ 8-9 minutes
- **Expected speedup**: ~4x

## When to Use Each Mode

### Use Sequential (`parallelize=False`) when:
- Debugging code (easier to see error messages)
- Running on a machine with limited CPU cores
- You want deterministic, single-threaded behavior
- Testing new features

### Use Parallel (`parallelize=True`) when:
- Running production parameter scans
- You have 4+ CPU cores available
- You want to save ~25 minutes on large grids
- Results are stable and you're confident in the code

## Limitations & Notes

1. **No overhead for small grids**: ProcessPool startup/teardown overhead (~1-2s) is negligible for large scans but noticeable for <5 solves
2. **Order of results varies**: Results are collected as tasks complete, not in original order (but CSV contains all data regardless)
3. **Progress tracking**: Console shows completion percentage for transparency
4. **Error handling**: Individual solve failures return `Y_final=NaN` (doesn't crash entire scan)
5. **Reproducibility**: Sequential mode is slightly more deterministic than parallel mode (can affect floating-point roundoff)

## Technical Implementation

The parallel implementation uses Python's `concurrent.futures.ProcessPoolExecutor`:
- Spawns separate worker processes (not threads, to bypass GIL)
- Each process gets its own Python interpreter and memory space
- Requires all objects to be picklable (hence module-level worker function)
- Automatically manages task distribution and result collection

## Example: Comparing Both Modes

```python
import time
import numpy as np
from simplified_model import load_parameters, parameter_scan

params = load_parameters('benchmark_giorgio.json')
TR_vals = np.linspace(10, 30, num=5)
BxB_vals = np.linspace(0.5, 1.0, num=4)

# Sequential
start = time.time()
parameter_scan(TR_vals, BxB_vals, params, 'result_seq', parallelize=False)
seq_time = time.time() - start

# Parallel
start = time.time()
parameter_scan(TR_vals, BxB_vals, params, 'result_par', parallelize=True)
par_time = time.time() - start

print(f"Sequential: {seq_time:.1f}s")
print(f"Parallel:   {par_time:.1f}s")
print(f"Speedup:    {seq_time/par_time:.2f}x")
```

## Future Improvements

1. **Adaptive worker count**: Automatically scale from 1-8 workers based on grid size
2. **Caching between solves**: Share expensive precomputed values across workers
3. **Progress bar**: More detailed progress indication (tqdm integration)
4. **Result streaming**: Write results to disk as they complete (avoid memory buildup on huge grids)
