import numpy as np

from simplified_model import load_parameters, components_plot

chosen_benchmark = 'benchmark_tests'
params = load_parameters(f"{chosen_benchmark}.json")
print("Imported params:", params)

# Parameter range
TR_vals = np.linspace(1, 30, num = 10)
BxB_vals = np.linspace(1e-1, 1, num = 10)

# Generate all evolution plots in parallel
components_plot(params, use_jacobian=True)