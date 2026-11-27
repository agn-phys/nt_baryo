import os
import json
import numpy as np
import pandas as pd
import sympy as sym
import matplotlib.pyplot as plt
import functools
import warnings

from scipy.special import kn
from scipy.integrate import solve_ivp
from scipy.interpolate import griddata
from concurrent.futures import ProcessPoolExecutor, as_completed

import decimal
decimal.getcontext().prec = 100

# Cached Bessel function to avoid repeated expensive evaluations
# kn(n, x) is called repeatedly with overlapping argument values during ODE integration
@functools.lru_cache(maxsize=256)
def kn_cached(n, x):
    """Cached wrapper for scipy.special.kn. Stores up to 256 unique (n,x) pairs."""
    return kn(int(n), float(x))

# Define the number of relativistic degrees of freedom
a0R = 1.21
a1R = np.array([0.572, 0.330, 0.579, 0.138, 0.108])
a2R = np.array([-8.77, -2.95, -1.80, -0.162, 3.76])
a3R = np.array([0.682, 1.01, 0.165, 0.934, 0.869])

def gR(logT):
    """
    Effective number of relativistic degrees of freedom as a function of t.
    Takes log(T) as input (not raw temperature).
    """
    
    return np.exp(a0R + sum(a1R[i]*(1+np.tanh((logT-a2R[i])/a3R[i]))
                            for i in range(5)))
    
# Define symbols
tSym = sym.Symbol('tSym')
a0RSym = sym.Symbol('a0RSym')
a1RSym = sym.symbols('a1RSym:5')  # Creates (a1R0, a1R1, ..., a1R4)
a2RSym = sym.symbols('a2RSym:5')
a3RSym = sym.symbols('a3RSym:5')

# Define symbolic expression for gR(t)
# gRSym = sym.exp(a0RSym+sum(a1RSym[i]*(1+sym.tanh((tSym-a2RSym[i])/a3RSym[i])) for i in range(5)))
gRSym = sym.exp(a0RSym+sum(a1RSym[i]*(1+sym.tanh((sym.log(tSym)-a2RSym[i])/a3RSym[i])) for i in range(5)))

# Compute derivative w.r.t tSym
dgRSym = sym.diff(gRSym, tSym)

# Convert to a numerical function
params = (tSym, a0RSym, *a1RSym, *a2RSym, *a3RSym)
gR_derivative_func = sym.lambdify(params, dgRSym, 'numpy')

# Define a function equivalent to gR'(t)
def dgR(t):
    # """
    # Derivative of gR with respect to log(T).
    # Takes log(T) as input (same as gR), not raw temperature.
    # """
    """
    Derivative of gR wrt T dgR
    Takes T as input (not Log(T)), for coherence with Mathematica
    """
    
    return gR_derivative_func(t, a0R, *a1R, *a2R, *a3R)

a0S = 1.36
a1S = np.array([0.498, 0.327, 0.579, 0.140, 0.109])
a2S = np.array([-8.74, -2.89, -1.79, -0.102, 3.82])
a3S = np.array([0.693, 1.01, 0.155, 0.963, 0.907])

def gS(logT):
    
    return np.exp(a0S + sum(a1S[i]*(1+np.tanh((logT-a2S[i])/a3S[i]))
                            for i in range(5)))

# Thermal averages
## 1. B-conserving annihilation processes 
### NrNr->qqbar
def IBB(x):
   
   if kn_cached(2,x) == 0 or np.isnan(kn_cached(2,x)):
       return 6*(8/x + 4/x**2)
   return 6*((kn_cached(3,x)/kn_cached(2,x))**2-(kn_cached(1,x)/kn_cached(2,x))**2)

def sigSM(mr, m0, l, x): # sigma_r in the draft
    
    return 9*l**4*mr**2*IBB(x)/(256*np.pi*m0**4)

### N1N2->qqbar
def F12(x):
    
    if kn_cached(2,x) == 0 or np.isnan(kn_cached(2,x)):
       return 3+12/x+30/x**2
    return 2*kn_cached(4,x)/kn_cached(2,x)+1

def sig12(mr, m0, l, x):
    
    return 9*l**4*mr**2*F12(x)/(64*np.pi*m0**4)

### N2q->N1q & N1q->N2q
def Fq(x):
    
    if kn_cached(2,x) == 0 or np.isnan(kn_cached(2,x)):
       return 4*(9+48/x+120/x*2)
    return 4*(8*kn_cached(4,x)/kn_cached(2,x)+1)

def sigq(mr, m0, l, x):
    
    return l**4*mr**2*Fq(x)/(512*np.pi*m0**4)

## 2. B-violating annihilation processes 
### Nrqbar -> qq & Nrq -> qbarqbar
def Frq(x):
    
    if kn_cached(2,x) == 0 or np.isnan(kn_cached(2,x)):
       return 4*(6 + 30/x + 75/x**2)
    return 4*(5*kn_cached(4,x)/kn_cached(2,x)+1)

def sigrq(mr, m0, l, x):
    
    return 117*l**4*mr**2*Frq(x)/(2304*np.pi*m0**4)

## 3. Decays
### Nr -> qqq & Nr -> qbarqbarqbar (B-violating)
def Gammar(mr, m0, l, x):
    
    if kn_cached(2,x) == 0 or np.isnan(kn_cached(2,x)):
       return (117*l**4*mr**5)/((1024*np.pi**3)*m0**4)
    return 117*l**4*mr**5*kn_cached(1,x)/(1024*np.pi**3*m0**4*kn_cached(2,x))

### N2->N1qqbar (B-conserving)
def Gamma12(mr, m0, l, x):
    
    if kn_cached(2,x) == 0 or np.isnan(kn_cached(2,x)):
       return (9*l**4*mr**5)/((1024*np.pi**3)*m0**4)
    return 9*l**4*mr**5*kn_cached(1,x)/(1024*np.pi**3*m0**4*kn_cached(2,x))

## 4. Asymmetries in B-violating processes
### DeltaGamma
def DeltaGamma(mr, m0, l, x):
    
    if kn_cached(2,x) == 0 or np.isnan(kn_cached(2,x)):
       return (9*l**6*mr**7)/((40960*np.pi**4)*m0**6)
    return 9*l**6*mr**7*kn_cached(1,x)/(40960*np.pi**4*m0**6*kn_cached(2,x))

### Deltasigma2
def Fsig2(x):
    
    if kn_cached(2,x) == 0 or np.isnan(kn_cached(2,x)):
       return 1 + 12/x + 78/x**2
    return kn_cached(4,x)/kn_cached(2,x)+6*kn_cached(5,x)/(x*kn_cached(2,x))

def delsig2(mr, m0, l, x):
    
    return 3*l**6*mr**4*Fsig2(x)/(1024*np.pi**2*m0**6)

# Equilibrium distributions
def Neq(y, mdm):
    """Compute equilibrium number density for BSM states"""
    
    return mdm**2*y*kn_cached(2,mdm/y)/(2*np.pi**2)

def NSMeq(y):
    """Compute equilibrium number density for SM states"""
    
    return 2/(2*np.pi**2)*y**3

def radeq(x, y):
    
    if kn_cached(2,y) == 0 or np.isnan(kn_cached(2,y)) or np.isnan(kn_cached(2,x)):
       return (x/y)**2*kn_cached(2, 300)
    return (x/y)**2*kn_cached(2,x)/kn_cached(2,y)

# Constants
Mpl = 1.22e19 # GeV
hbar = 6.58e-25
mPhi = 1e6 # GeV

# Fixed params
Tscal = 1e6
BxG = 0
TT = 1e6


def GammaPhi(T):
    logT = np.log(T)
    return np.sqrt(np.pi**2*gR(logT)/90)*T**2/Mpl

def aI(T):
    
    return 1/T

def Lambda(T):
    
    return T


def boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR, n_eval=500, 
              stop_at_inflaton_decay=False, 
              stop_at_XG_decay=False):
    """
    Solve the baryo/leptogenesis Boltzmann equations.
    
    Parameters
    ----------
    tf : float
        Integration time (in natural units)
    lpB, lpG : float
        Coupling parameters
    mG, mB : float
        Mass parameters for BSM states
    md : float
        Mass parameter for squarks
    BxB : float
        xB branching ratio parameter
    TR : float
        Reheating temperature parameter
        
    n_eval : int, optional
        Number of evaluation points for dense output (default is 500)   
    """
    
    def deriv(A, y):
        
        # Define components
        phi, xB, xG, T, DeltaBL = y
        
        # Precompute frequently-used expressions to avoid redundant work
        T_Tscal = T * Tscal
        if T_Tscal <= 0 :
            T_Tscal = 1e-20 # Ensure positive values in log
        logT = np.log(T_Tscal)
        gR_log = gR(logT)
        gS_log = gS(logT)
        dgR_val = dgR(T_Tscal)  

        ai_TT = aI(TT)
        A_aiT_cubed = (A * ai_TT) ** 3
        sqrt_A_aiT_cubed = np.sqrt(A * ai_TT ** 3)
        sqrt_A_inv5_aiT_inv3 = np.sqrt(A ** -5 * ai_TT ** -3)

        # Hubble parameter
        Hcal = np.sqrt(np.abs(1 / (3 * Mpl ** 2) *
                             (mB * xB
                              + mG * xG
                              + 1 / 90 * np.pi ** 2 * gR_log * (T_Tscal) ** 4 * A_aiT_cubed
                              + Lambda(TT) * phi * Mpl)))

        # Equilibrium abundances (reuse A_aiT_cubed)
        xBeq = Neq(T_Tscal, mB) * A_aiT_cubed
        xGeq = Neq(T_Tscal, mG) * A_aiT_cubed
        xSMeq = NSMeq(T_Tscal) * A_aiT_cubed

        # Precompute cross-section / rate function arguments
        x_arg_B = mB / T_Tscal
        x_arg_G = mG / T_Tscal
        sqrt_lp_prod = np.sqrt(lpB * lpG)

        sigSM_B = sigSM(mB, md, lpB, x_arg_B)
        sigrq_B = sigrq(mB, md, lpB, x_arg_B)
        sigq_B = sigq(mB, md, sqrt_lp_prod, x_arg_B)
        sig12_B = sig12(mB, md, sqrt_lp_prod, x_arg_B)
        Gammar_B = Gammar(mB, md, lpB, x_arg_B)
        Gamma12_B = Gamma12(mB, md, sqrt_lp_prod, x_arg_B)

        sigSM_G = sigSM(mG, md, lpG, x_arg_G)
        sigrq_G = sigrq(mG, md, lpG, x_arg_G)
        Gammar_G = Gammar(mG, md, lpG, x_arg_G)

        radeq_val = radeq(x_arg_B, x_arg_G)

        # Boltzmann equations
        phidot = -GammaPhi(TR) * phi * sqrt_A_aiT_cubed / Hcal

        xBdot = (
            -sigSM_B * sqrt_A_inv5_aiT_inv3 * (xB ** 2 - xBeq ** 2)
            -sigrq_B * sqrt_A_inv5_aiT_inv3 * xSMeq * (xB - xBeq)
            -sigq_B * sqrt_A_inv5_aiT_inv3 * xSMeq * (xB - xG * radeq_val)
            -sig12_B * sqrt_A_inv5_aiT_inv3 * (xB * xG - xBeq * xGeq)
            -Gammar_B * sqrt_A_aiT_cubed * (xB - xBeq)
            -Gamma12_B * sqrt_A_aiT_cubed * (xB - xG * radeq_val)
            +Lambda(TT) * sqrt_A_aiT_cubed * BxB * GammaPhi(TR) * phi * Mpl / mPhi
        ) / Hcal

        xGdot = (
            -sigSM_G * sqrt_A_inv5_aiT_inv3 * (xG ** 2 - xGeq ** 2)
            -sigrq_G * sqrt_A_inv5_aiT_inv3 * xSMeq * (xG - xGeq)
            +sigq_B * sqrt_A_inv5_aiT_inv3 * xSMeq * (xB - xG * radeq_val)
            -sig12_B * sqrt_A_inv5_aiT_inv3 * (xB * xG - xBeq * xGeq)
            -Gammar_G * sqrt_A_aiT_cubed * (xG - xGeq)
            +Gamma12_B * sqrt_A_aiT_cubed * (xB - xG * radeq_val)
            +Lambda(TT) * sqrt_A_aiT_cubed * BxG * GammaPhi(TR) * phi * Mpl / mPhi
        ) / Hcal

        denom_Tdot = 1 + T_Tscal * dgR_val / (4 * gR_log)
        Tdot = 1 / denom_Tdot * (
            -T / A * gS_log / gR_log
            + (gS_log * GammaPhi(TR) * Lambda(TT) * sqrt_A_inv5_aiT_inv3 * phi * Mpl
               / (3 / 45 * gR_log * 2 * np.pi ** 2 * gS_log * (T_Tscal) ** 3 * Hcal * Tscal))
        )

        DeltaBLdot = (
            DeltaGamma(mB, md, sqrt_lp_prod, x_arg_B) * (xB - xBeq) * sqrt_A_aiT_cubed
            +sqrt_A_inv5_aiT_inv3 * xSMeq * delsig2(mB, md, sqrt_lp_prod, x_arg_B) * (xB - xG * radeq_val)
            -3 * DeltaBL * sqrt_A_aiT_cubed * (3 * Gammar_B * xBeq + 3 * Gammar_G * xGeq) / (2 * xSMeq)
            -3 * DeltaBL * sqrt_A_inv5_aiT_inv3 * (sigrq_B * (xB + 2 * xBeq) + sigrq_G * (xG + 2 * xGeq)) / 2
        ) / Hcal
        
        system = np.array([phidot, xBdot, xGdot, Tdot, DeltaBLdot])
        # smooth cutoff for phi to avoid derivative discontinuity at phi=0
        # use a tanh-based smooth step: factor ~1 for phi>>0 and ~0 for phi<<0
        # scale is chosen relative to initial phi0 to be very sharp but smooth
        phi_scale = max(1e-12, 1e-6 * (phi0 if 'phi0' in locals() else 1.0))
        phi_factor = 0.5 * (1.0 + np.tanh(phi / phi_scale))
        phidot_cutoff = phidot * phi_factor

        if phidot_cutoff == phidot * 0.5:
            # xB and xG cutoffs: only apply after t_half
            xB_scale = 1e-12
            xG_scale = 1e-12
            xB_factor = 0.5 * (1.0 + np.tanh(xB / xB_scale))
            xG_factor = 0.5 * (1.0 + np.tanh(xG / xG_scale))
            xBdot_cutoff = xBdot * xB_factor
            xGdot_cutoff = xGdot * xG_factor
        else:
            xBdot_cutoff = xBdot
            xGdot_cutoff = xGdot
            
        system = np.array([phidot_cutoff, xBdot_cutoff, xGdot_cutoff, Tdot, DeltaBLdot])
        return system
    
    
    # Initial conditions
    t0 = 1
    phi0 = mPhi**2*Mpl*aI(TT)**3/(2*Lambda(TT))
    y0 = (
        phi0,                                   #phi
        0,                                      # xB
        0,                                      # xG 
        1e6/Tscal,                              # T
        0                                       # DeltaBL
        )
    
    # Simple solve in linear time variable t
    # This is useful to check against log-time solver 
    # and to diagnose issues with the log-time approach
    # but it offers a less robust integration
    # sol = solve_ivp(deriv, (t0, tf), y0, method='Radau', dense_output=True)
    
    # LOGARITHMIC TIME INTEGRATION 
    # Integrate using logarithmic time variable x = ln(t): the ODE solver operates in log-time,
    # and the wrapper rescales the derivatives so that dy/dx = A * dy/dA, with A = exp(x).
    # This ensures the solver steps in log-time, while the physical equations are in terms of A.
    def deriv_log(x, y):
        A = np.exp(x)
        return deriv(A, y) * A

    x0 = np.log(t0)
    xf = np.log(tf)
    
    # Event handler to stop at inflaton decay ---
    if stop_at_inflaton_decay:
        
        def inflaton_decay_event(x, y):
            """Stop integration when phi < 1% of initial value"""
            return y[0] 
        
        # Mark as terminal so integration stops
        inflaton_decay_event.terminal = True
        inflaton_decay_event.direction = -1  # trigger on decreasing crossing
        
        events = [inflaton_decay_event]
    else:
        events = None
    
    # Event handler to stop at XG decay decay ---
    if stop_at_XG_decay:
        
        def XG_decay_event(x, y):
            """Stop integration when phi < 1% of initial value"""
            return y[0] 
        
        # Mark as terminal so integration stops
        XG_decay_event.terminal = True
        XG_decay_event.direction = -1  # trigger on decreasing crossing
        
        events = [XG_decay_event]
    else:
        events = None

    # prepare log-spaced evaluation points in x (ln t) if requested
    t_eval_x = None
    if n_eval and int(n_eval) > 0:
        t_eval_x = np.linspace(x0, xf, int(n_eval))

    # SEQUENCE OF SOLVER ATTEMPTS WITH INCREASING ROBUSTNESS
    # Try a sequence of solver attempts with increasing robustness
    def try_solve(method='Radau', rtol=None, atol=None, t_eval_x=None, events=events):
        kwargs = dict(fun=deriv_log, t_span=(x0, xf), y0=y0, method=method)
        if t_eval_x is not None:
            kwargs['t_eval'] = t_eval_x
        if events is not None:
            kwargs['events'] = events
        if rtol is not None:
            kwargs['rtol'] = rtol
        if atol is not None:
            kwargs['atol'] = atol
        kwargs['dense_output'] = True
        return solve_ivp(**kwargs)

    attempts = [
        # ('LSODA', None, None),
        ('Radau', None, None),
        ('Radau', 1e-5, 1e-6),
        ('Radau', 1e-2, 1e-8),
        ('Radau', 1e-1, 1e-6),
        ('BDF', None, None)
    ]

    orig_sol = None
    last_exc = None
    for method, rtol_try, atol_try in attempts:
        try:
            orig_sol = try_solve(method=method, rtol=rtol_try, atol=atol_try,
                                 t_eval_x=t_eval_x)
            if orig_sol.success:
                print(f"Solver {method} succeeded with rtol={rtol_try} and atol={atol_try}.")
                break
            else:
                last_exc = RuntimeError(f"Solver {method} failed: {orig_sol.message}")
        except Exception as e:
            last_exc = e
            # Continue to next attempt
    # If all attempts failed or solver not successful, try chunked integration
    if orig_sol is None or not getattr(orig_sol, 'success', False):
        warnings.warn("Initial solver attempts failed; trying chunked integration.")
        # Split x-range into chunks small enough to avoid tiny step requests
        chunk_size_max = 5.0
        n_chunks = max(1, int(np.ceil((xf - x0) / chunk_size_max)))
        x_edges = np.linspace(x0, xf, n_chunks + 1)

        ts_all = []
        ys_all = []
        y_curr = y0
        success_all = True
        for i in range(n_chunks):
            xa, xb = x_edges[i], x_edges[i + 1]
            # allocate t_eval for this chunk proportional to n_eval
            if n_eval and int(n_eval) > 0:
                n_chunk_eval = max(2, int(np.ceil(n_eval / n_chunks)))
                t_eval_chunk = np.linspace(xa, xb, n_chunk_eval)
            else:
                t_eval_chunk = None

            chunk_sol = None
            # try methods for each chunk as well
            for method, rtol_try, atol_try in attempts:
                try:
                    kwargs = dict(fun=deriv_log, t_span=(xa, xb), y0=y_curr, method=method, dense_output=True)
                    if t_eval_chunk is not None:
                        kwargs['t_eval'] = t_eval_chunk
                    if rtol_try is not None:
                        kwargs['rtol'] = rtol_try
                    if atol_try is not None:
                        kwargs['atol'] = atol_try
                    chunk_sol = solve_ivp(**kwargs)
                    if chunk_sol.success:
                        break
                except Exception:
                    chunk_sol = None
                    continue

            if chunk_sol is None or not getattr(chunk_sol, 'success', False):
                warnings.warn(f"Chunk {i+1}/{n_chunks} failed; aborting chunked integration.")
                success_all = False
                break

            # accumulate results: convert x->t immediately
            if hasattr(chunk_sol, 't') and chunk_sol.t is not None:
                t_chunk = np.exp(chunk_sol.t)
                ts_all.append(t_chunk)
                ys_all.append(chunk_sol.y)
            else:
                # dense output only: evaluate at t_eval_chunk if provided
                if t_eval_chunk is not None:
                    t_chunk = np.exp(t_eval_chunk)
                    y_chunk = chunk_sol.sol(t_eval_chunk)
                    ts_all.append(t_chunk)
                    ys_all.append(y_chunk)
                else:
                    warnings.warn("Chunk solver returned no time points; aborting.")
                    success_all = False
                    break

            # prepare initial condition for next chunk
            y_curr = chunk_sol.y[:, -1]

        if success_all and len(ts_all) > 0:
            # concatenate, avoiding duplicate boundaries
            t_cat = np.concatenate([ts_all[0]] + [t[1:] for t in ts_all[1:]])
            y_cat = np.concatenate([ys_all[0]] + [y[:, 1:] for y in ys_all[1:]], axis=1)
            class SimpleSol:
                pass
            orig_sol = SimpleSol()
            orig_sol.t = t_cat
            orig_sol.y = y_cat
            # create a dense-like callable that evaluates via interpolation in log-space
            def dense_call(T):
                # convert T to log space and call chunked dense outputs via interpolation
                xq = np.log(T)
                # linear interpolation on t_cat (physical time)
                from scipy.interpolate import interp1d
                f = interp1d(t_cat, y_cat, kind='linear', axis=1, bounds_error=False, fill_value=np.nan)
                return f(T)
            print(f"Chunked integration with {method} succeeded with rtol={rtol_try} and atol={atol_try}.")
            orig_sol.sol = dense_call
        else:
            # if all fallback failed, raise last exception
            raise last_exc

    # Map solver outputs back to physical time t = exp(x) so callers remain compatible.
    # If orig_sol.t already in physical time (chunked flow) don't exp again
    if np.all(orig_sol.t > 0) and np.max(orig_sol.t) > 1e-12 and np.min(orig_sol.t) > 0:
        print("Output times appear to be in physical time; skipping exp transformation.")
        # Heuristic: if times look like physical times (not in log-space), assume chunked path
        # Otherwise, convert from log-space
        if np.mean(orig_sol.t) < 1000 and np.mean(np.log(orig_sol.t)) > 0:
            # likely already physical; do nothing
            pass
        else:
            try:
                # try detecting if values are in log-space (monotonic small values)
                # if any value > 1000 assume it's already physical
                orig_sol.t = np.array(orig_sol.t)
                if np.max(orig_sol.t) < 1000:
                    # treat as log-space
                    orig_sol.t = np.exp(orig_sol.t)
            except Exception:
                orig_sol.t = np.exp(orig_sol.t)
    else:
        orig_sol.t = np.exp(orig_sol.t)

    # _orig_dense = orig_sol.sol
    # orig_sol.sol = lambda T, _d=_orig_dense: _d(np.log(T))

    sol = orig_sol
    
    # --- INFLATON DECAY CHECK ---
    # Check phi decay at final time
    phi_final = sol.y[0, -1]
    decay_ratio = phi_final / phi0

     # TODO: parameterize warning threshold
     
    if decay_ratio > 1e-2:
        warnings.warn(
            f"Inflaton has not fully decayed by t = {tf:.2e} (TR={TR:.1e}, BxB={BxB:.1e}).",
            RuntimeWarning,
        )
    elif stop_at_inflaton_decay and decay_ratio <= 1e-2:
        print(f"Integration stopped early: inflaton decayed to {decay_ratio*100:.2f}% at t={sol.t[-1]:.2e}.")
    
    return sol

# Parameters
def load_parameters(filename):
    path = fr"benchmarks_in/{filename}" #os.path.join("benchmarks_in", filename)
    with open(path, 'r') as f:
        params = json.load(f)
    return params

# Functions for evolution plots
##############################################################################
##############################################################################

def components_plot(params, soln=None):
    """
    Plot the evolution of the components of the Boltzmann equations
    """
    
    if soln is None:
        soln = boltzmann(**params)
    else: soln = soln    
        
    tf = params['tf']
    
    # Components
    plt.loglog(soln.t, soln.y[0], label='Phi')
    plt.loglog(soln.t, soln.y[1], label='XB')
    plt.loglog(soln.t, soln.y[2], label='XG')
    plt.loglog(soln.t, soln.y[3], label='T')
    plt.loglog(soln.t, np.abs(soln.y[4]), label='DeltaBL')
    
    plt.title(fr"[$m_B=${params['mB']:.2e}, $m_G=${params['mG']:.2e}," 
              fr"$m_0=${params['md']}, $T_R$={params['TR']}] (GeV), $BxB$={params['BxB']}")
    
    plt.legend()
    # plt.ylim(,1e30)
    # plt.xlim(1, tf)

def equilibrium_abundances_plot(tf, lpB, lpG, mG, mB, md, BxB, TR):
    """
    Plot the equilibrium abundances
    """
       
    soln = boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR)
    y_func = soln.sol
    
        # Hubble parameter
    Hcal = np.sqrt(np.abs(1/(3*Mpl**2)*
                                (mB*soln.y[1]
                                +mG*soln.y[2]
                                +1/90*np.pi**2*gR(np.log(soln.y[3]*Tscal))*(soln.y[3]*Tscal)**4*(soln.t*aI(TT))**3
                                +Lambda(TT)*soln.y[0]*Mpl)))
    
    # Equilibrium abundances
    xBeq = Neq(soln.y[3]*Tscal,mB)*(soln.t*aI(TT))**3
    xGeq = Neq(soln.y[3]*Tscal,mG)*(soln.t*aI(TT))**3
    xSMeq = NSMeq(soln.y[3]*Tscal)*(soln.t*aI(TT))**3
    
    plt.loglog(soln.t, xBeq, label="XBeq")
    plt.loglog(soln.t, xGeq, label="XGeq")
    plt.loglog(soln.t, xSMeq, label='xSMeq')
    plt.loglog(soln.t, Hcal, label='Hcal')
    plt.loglog(soln.t, np.abs(soln.y[1]-xBeq), label='xB-xBeq')
    plt.loglog(soln.t, np.abs(soln.y[2]-xGeq), label='xG-xGeq')
    
    plt.legend()
    plt.show() 

def contributions_plot(tf, lpB, lpG, mG, mB, md, BxB, TR):
    """
    Plot the evolution of different contributions to the B-L yield
    """
    
    
    soln = boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR, n_eval=10**4)
    y_func = soln.sol
    
    # Hubble parameter
    Hcal = np.sqrt(np.abs(1/(3*Mpl**2)*
                                (mB*soln.y[1]
                                +mG*soln.y[2]
                                +1/90*np.pi**2*gR(np.log(soln.y[3]*Tscal))*(soln.y[3]*Tscal)**4*(soln.t*aI(TT))**3
                                +Lambda(TT)*soln.y[0]*Mpl)))
    
    # Equilibrium abundances
    xBeq = Neq(soln.y[3]*Tscal,mB)*(soln.t*aI(TT))**3
    xGeq = Neq(soln.y[3]*Tscal,mG)*(soln.t*aI(TT))**3
    xSMeq = NSMeq(soln.y[3]*Tscal)*(soln.t*aI(TT))**3
    
    # Contributions to Y_{B-L}
    plt.loglog(soln.t, np.abs(DeltaGamma(mB, md, np.sqrt(lpB*lpG), mB/(soln.y[3]*Tscal))*(soln.y[1]-xBeq)*np.sqrt(soln.t*aI(TT)**3)/Hcal), label='DeltaBL:DeltaGamma')
    plt.loglog(soln.t, np.abs(np.sqrt(soln.t**-5*aI(TT)**-3)*xSMeq*delsig2(mB, md, np.sqrt(lpB*lpG), mB/(soln.y[3]*Tscal))*(soln.y[1]-soln.y[2]*radeq(mB/(soln.y[3]*Tscal), mG/(soln.y[3]*Tscal)))/Hcal), label='DeltaBL:Deltasigma')
    plt.loglog(soln.t, np.abs(3*soln.y[4]*np.sqrt(soln.t*aI(TT)**3)*(3*Gammar(mB, md, lpB, mB/(soln.y[3]*Tscal))*xBeq+
                                                        3*Gammar(mG, md, lpG, mG/(soln.y[3]*Tscal))*xGeq)/(2*xSMeq)/Hcal), label='DeltaBL:Gammar')
    plt.loglog(soln.t, np.abs((3*soln.y[4]*np.sqrt(soln.t**-5*aI(TT)**-3)*(sigrq(mB, md, lpB, mB/(soln.y[3]*Tscal))*(soln.y[1]+2*xBeq)
                                                                +sigrq(mG, md, lpG, mG/(soln.y[3]*Tscal))*(soln.y[2]+2*xGeq))/2)/Hcal), label='DeltaBL:sigmar')
    plt.loglog(soln.t,  np.abs(DeltaGamma(mB, md, np.sqrt(lpB*lpG), mB/(soln.y[3]*Tscal))*(soln.y[1]-xBeq)*np.sqrt(soln.t*aI(TT)**3)
                               +np.sqrt(soln.t**-5*aI(TT)**-3)*xSMeq*delsig2(mB, md, np.sqrt(lpB*lpG), mB/(soln.y[3]*Tscal))*(soln.y[1]-soln.y[2]*radeq(mB/(soln.y[3]*Tscal), mG/(soln.y[3]*Tscal))))/Hcal, label="gamma+sigma")

    plt.legend()
    plt.show() 


def YBL_final(boltzmann_soln):
    
    Y = boltzmann_soln.y[4,-1]
    T = boltzmann_soln.y[3,-1]
    t = boltzmann_soln.t[-1]
    
    denom = (
        (1 / 45) * t **3 * aI(TT) ** 3 * 2 * np.pi ** 2
        * gS(np.log(T*Tscal)) * (T*Tscal) ** 3
    )

    return np.abs(Y / denom)

def YBL(y_func, t):
    """
    Compute B-L yield at physical time t.
    
    Parameters
    ----------
    y_func : callable
        Dense output function from boltzmann solver (expects log-time input)
    t : float
        Physical time at which to evaluate
    
    Returns
    -------
    float
        B-L yield at time t
    """
    # Convert physical time to log-time for the solver
    x = np.log(t)
    y = y_func(x) 
    
    # y[3] is the dimensionless/comoving temperature; scale to physical T
    Tval = y[3] * Tscal

    if not np.isfinite(Tval) or Tval <= 0:
        return np.nan

    denom = (
        (1 / 45) * t ** 3 * aI(TT) ** 3 * 2 * np.pi ** 2
        * gS(np.log(Tval)) * (Tval) ** 3
    )

    return np.abs(y[4] / denom)

def XB_yield(y_func, t):
    """
    Compute B-L yield at physical time t.
    
    Parameters
    ----------
    y_func : callable
        Dense output function from boltzmann solver (expects log-time input)
    t : float
        Physical time at which to evaluate
    
    Returns
    -------
    float
        B-L yield at time t
    """
    # Convert physical time to log-time for the solver
    x = np.log(t)
    y = y_func(x) 
    
    # y[3] is the dimensionless/comoving temperature; scale to physical T
    Tval = y[3] * Tscal

    if not np.isfinite(Tval) or Tval <= 0:
        return np.nan

    denom = (
        (1 / 45) * t ** 3 * aI(TT) ** 3 * 2 * np.pi ** 2
        * gS(np.log(Tval)) * (Tval) ** 3
    )

    return np.abs(y[1] / denom)

def XG_yield(y_func, t):
    """
    Compute B-L yield at physical time t.
    
    Parameters
    ----------
    y_func : callable
        Dense output function from boltzmann solver (expects log-time input)
    t : float
        Physical time at which to evaluate
    
    Returns
    -------
    float
        B-L yield at time t
    """
    # Convert physical time to log-time for the solver
    x = np.log(t)
    y = y_func(x) 
    
    # y[3] is the dimensionless/comoving temperature; scale to physical T
    Tval = y[3] * Tscal

    if not np.isfinite(Tval) or Tval <= 0:
        return np.nan

    denom = (
        (1 / 45) * t ** 3 * aI(TT) ** 3 * 2 * np.pi ** 2
        * gS(np.log(Tval)) * (Tval) ** 3
    )

    return np.abs(y[2] / denom)

# Functions for contour plot
##############################################################################
##############################################################################

# Observed B-L yield
Y_observed = 7.6*10**-11

def _solve_single_point(args):
    """
    Worker function for parallel parameter_scan.
    Solves a single ODE point and returns result dict.
    Must be at module level to be picklable by ProcessPoolExecutor.
    
    Parameters
    ----------
    args : tuple
        (TR, BxB, local_params, tf) where local_params is a dict with all params
    
    Returns
    -------
    dict
        Result dict with keys: TR, BxB, Y_final
    """
    TR, BxB, local_params, tf = args
    try:
        soln = boltzmann(**local_params)
        y_final = YBL_final(soln)
        return {'TR': TR, 'BxB': BxB, 'Y_final': float(y_final)}
    except Exception as e:
        warnings.warn(f"Error at TR={TR}, BxB={BxB}: {e}")
        return {'TR': TR, 'BxB': BxB, 'Y_final': np.nan}

def parameter_scan_generalized(x_vals, y_vals, x_param, y_param, params, 
                               folder_out, filename_out, parallelize=True,
                               stop_at_inflaton_decay=False, stop_at_XG_decay=False):
    """
    Run parameter scan over x and y values, solving ODE for each combination.
    
    Parameters
    ----------
    x_vals : array-like
        First parameter values to scan
    y_vals : array-like
        Second parameter values to scan
    x_param : str
        Name of the first parameter (e.g., 'TR', 'mB')
    y_param : str
        Name of the second parameter (e.g., 'BxB', 'm0')
    params : dict
        Physics parameters
    folder_out : str
        Output folder
    filename : str
        Output filename
    parallelize : bool, default=False
        If True, use ProcessPoolExecutor to solve multiple ODE systems simultaneously
        on different CPU cores (~4x speedup with 4 cores). If False, use sequential
        solving (original behavior).
    
    Returns
    -------
    str
        Path to saved CSV file with columns: TR, BxB, Y_final
    """
    
    tf = params['tf']
    
    if isinstance(x_param, str):
        if x_param not in params:
            raise ValueError(f"Parameter '{x_param}' not found in params dict.")
        elif not isinstance(x_param, str):
            raise ValueError("x_param must be a string representing a parameter name.")
    if isinstance(y_param, str):
        if y_param not in params:
            raise ValueError(f"Parameter '{y_param}' not found in params dict.")
        elif not isinstance(y_param, str):
            raise ValueError("y_param must be a string representing a parameter name.")
    
    csv_filename = f"{folder_out}/yield_{filename_out}.csv"
    # Create empty CSV with header
    pd.DataFrame(columns=[x_param, y_param, 'Y_final']).to_csv(csv_filename, index=False)
    
    if not parallelize:
        # Original sequential implementation
        for x in x_vals:
            for y in y_vals:
                local_params = params.copy()
                local_params.update({x_param: x, y_param: y})
                # Dynamic parameter update: mG = 0.3 * mB if scanning mB
                if x_param == 'mB':
                    local_params.update({'mG': 0.3 * x})

                soln = boltzmann(**local_params, stop_at_inflaton_decay=stop_at_inflaton_decay, stop_at_XG_decay=stop_at_XG_decay)
                y_final = YBL_final(soln)

                result = {x_param: x, y_param: y, 'Y_final': float(y_final)}
                pd.DataFrame([result]).to_csv(csv_filename, mode='a', header=False, index=False)
                
    else:
        # Parallel implementation using ProcessPoolExecutor
        
        # Prepare all tasks
        tasks = []
        for x in x_vals:
            for y in y_vals:
                local_params = params.copy()
                local_params.update({x_param: x, y_param: y})
                # Dynamic parameter update: mG = 0.3 * mB if scanning mB
                if x_param == 'mB':
                    local_params.update({'mG': 0.3 * x})
                tasks.append((x, y, local_params, tf))
        
        # Execute in parallel with progress tracking
        import multiprocessing
        n_workers = min(4, multiprocessing.cpu_count())
        
        print(f"Running parameter scan in parallel with {n_workers} workers ({len(tasks)} task(s))...")
        
        with ProcessPoolExecutor(max_workers=n_workers) as executor:
            futures = {executor.submit(_solve_single_point, task): task for task in tasks}
            
            for i, future in enumerate(as_completed(futures)):
                result = future.result()
                pd.DataFrame([result]).to_csv(csv_filename, mode='a', header=False, index=False)
                if (i + 1) % max(1, len(tasks) // 10) == 0:
                    print(f"  Completed {i+1}/{len(tasks)} tasks")

    return csv_filename

def parameter_scan(TR_vals, BxB_vals, params, folder_out, filename_out, 
                   parallelize=False, stop_at_inflaton_decay=False, stop_at_XG_decay=False):
    """
    Run parameter scan over TR and BxB values, solving ODE for each combination.
    
    Parameters
    ----------
    TR_vals : array-like
        Reheating temperature values to scan
    BxB_vals : array-like
        Baryon asymmetry values to scan
    params : dict
        Physics parameters (tf, lpB, lpG, mG, mB, md, etc.)
    folder_out : str
        Output folder
    filename : str
        Output filename
    parallelize : bool, default=False
        If True, use ProcessPoolExecutor to solve multiple ODE systems simultaneously
        on different CPU cores (~4× speedup with 4 cores). If False, use sequential
        solving (original behavior).
    
    Returns
    -------
    str
        Path to saved CSV file with columns: TR, BxB, Y_final
    """
    
    tf = params['tf']
    
    csv_filename = f"{folder_out}/yield_{filename_out}.csv"
    # Create empty CSV with header
    pd.DataFrame(columns=['TR', 'BxB', 'Y_final']).to_csv(csv_filename, index=False)
    
    if not parallelize:
        # Original sequential implementation
        for TR in TR_vals:
            for BxB in BxB_vals:
                local_params = params.copy()
                local_params.update({'TR': TR, 'BxB': BxB})

                soln = boltzmann(**local_params, stop_at_inflaton_decay=stop_at_inflaton_decay, stop_at_XG_decay=stop_at_XG_decay)
                y_final = YBL_final(soln)

                result = {'TR': TR, 'BxB': BxB, 'Y_final': float(y_final)}
                pd.DataFrame([result]).to_csv(csv_filename, mode='a', header=False, index=False)
                
    else:
        # Parallel implementation using ProcessPoolExecutor
        
        # Prepare all tasks
        tasks = []
        for TR in TR_vals:
            for BxB in BxB_vals:
                local_params = params.copy()
                local_params.update({'TR': TR, 'BxB': BxB})
                tasks.append((TR, BxB, local_params, tf))
        
        # Execute in parallel with progress tracking
        import multiprocessing
        n_workers = min(4, multiprocessing.cpu_count())
        
        print(f"Running parameter scan in parallel with {n_workers} workers ({len(tasks)} task(s))...")
        
        with ProcessPoolExecutor(max_workers=n_workers) as executor:
            futures = {executor.submit(_solve_single_point, task): task for task in tasks}
            
            for i, future in enumerate(as_completed(futures)):
                result = future.result()
                pd.DataFrame([result]).to_csv(csv_filename, mode='a', header=False, index=False)
                if (i + 1) % max(1, len(tasks) // 10) == 0:
                    print(f"  Completed {i+1}/{len(tasks)} tasks")

    return csv_filename


def plot_yield_comparison(folder_in, filename_in, tolerance=1e-3):
    """
    Plot yield comparison.
    
    Parameters
    ----------
    folder_in : str
        Input folder (Same as output folder of parameter_scan)
    filename_in : str
        CSV file with TR, BxB, Y_final columns (output of parameter_scan)
    tolerance : float
        Fractional tolerance around Y_observed (default 1e-3)
    # only_close : bool
    #     If True, only plot points close to Y_observed (black); default False plots all.
    """
    
    # params = load_parameters(f"{filename_in}.json")
    yield_path = f"{folder_in}/yield_{filename_in}.csv"
    df = pd.read_csv(yield_path)
    print(f"Loaded yield data from {yield_path}, {len(df)} points.")
    print(df)

    # if only_close:
    # # Filter to only points within tolerance of observed yield
    # mask = (df['Y_final'].apply(lambda y: abs(y - Y_observed) <= tolerance * Y_observed))
    # df_plot = df[mask]
    # # Ensure the color argument matches number of points when a sequence is passed
    # c_arg = yield_color
    # n_pts = len(df_plot)
    # try:
    #     # treat string scalars as single color
    #     if isinstance(yield_color, str) or np.isscalar(yield_color):
    #         c_arg = yield_color
    #     else:
    #         arr = np.asarray(yield_color)
    #         if arr.ndim == 0:
    #             c_arg = arr.item()
    #         else:
    #             if arr.size != n_pts:
    #                 # repeat or truncate to match length
    #                 if arr.size < n_pts:
    #                     c_arg = np.resize(arr, n_pts)
    #                 else:
    #                     c_arg = arr[:n_pts]
    #             else:
    #                 c_arg = arr
    # except Exception:
    #     c_arg = yield_color

    # plt.scatter(df_plot['TR'], df_plot['BxB'], c=c_arg, s=50, 
    #             label=fr"{params['mB']:.1e}, {params['mG']:.1e}, {params['md']:.1e}")
    # plt.xlabel('TR')
    # plt.ylabel('BxB')
    # plt.title(f'Final Yield (close to observed, ±{tolerance*100:.1f}%)')
    # plt.legend(title='mB, mG, md (GeV)')

    # # else:
    # Plot all points, color-coded by proximity to observed yield
    # Filter out NaN values
    df_valid = df[df['Y_final'].notna()]
    
    colors = []
    for y in df_valid['Y_final']:
        if abs(y - Y_observed) <= tolerance * Y_observed:
            colors.append('black')  # close to observed
        elif y < Y_observed:
            colors.append('red')    # too low
        else:
            colors.append('blue')   # too high
    
    plt.scatter(df_valid['TR'], df_valid['BxB'], c=colors, s=50)

    # plt.scatter(df['TR'], df['BxB'], c=colors, s=50)
    plt.xlabel('TR')
    plt.ylabel('BxB')
    plt.title('Final Yield')




