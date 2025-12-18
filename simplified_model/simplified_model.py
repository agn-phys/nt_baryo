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
from sympy.abc import x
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

def gR(t):
    """
    Effective number of relativistic degrees of freedom as a function of log(T).
    """
    
    return np.exp(a0R + sum(a1R[i]*(1+np.tanh((t-a2R[i])/a3R[i]))
                            for i in range(5)))
    
# Define symbols
tSym = sym.Symbol('tSym')
a0RSym = sym.Symbol('a0RSym')
a1RSym = sym.symbols('a1RSym:5')  # Creates (a1R0, a1R1, ..., a1R4)
a2RSym = sym.symbols('a2RSym:5')
a3RSym = sym.symbols('a3RSym:5')

# Define symbolic expression for gR(t)
gRSym = sym.exp(a0RSym+sum(a1RSym[i]*(1+sym.tanh((tSym-a2RSym[i])/a3RSym[i])) for i in range(5)))

# Compute derivative w.r.t tSym
dgRSym = sym.diff(gRSym, tSym)

# Convert to a numerical function
params = (tSym, a0RSym, *a1RSym, *a2RSym, *a3RSym)
gR_derivative_func = sym.lambdify(params, dgRSym, 'numpy')

# Define a function equivalent to gR'(t)
def dgR(t):
    """
    Derivative of gR with respect to log(T).
    Takes log(T) as input (same as gR), not raw temperature.
    """
    return gR_derivative_func(t, a0R, *a1R, *a2R, *a3R)
    
a0S = 1.36
a1S = np.array([0.498, 0.327, 0.579, 0.140, 0.109])
a2S = np.array([-8.74, -2.89, -1.79, -0.102, 3.82])
a3S = np.array([0.693, 1.01, 0.155, 0.963, 0.907])


def gS(t):
    
    return np.exp(a0S + sum(a1S[i]*(1+np.tanh((t-a2S[i])/a3S[i]))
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
    
    if kn_cached(2,x) == 0 or np.isnan(kn_cached(2,x)):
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


def boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR):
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
    """
    
    def deriv(A, y):
        
        # Define components
        phi, xB, xG, T, DeltaBL = y
        
        # Precompute frequently-used expressions to avoid redundant work
        T_Tscal = T * Tscal # Rescale temperature
        logT = np.log(T_Tscal) # log(T) for gR, gS functions
        gR_log = gR(logT) # Effective relativistic degrees of freedom
        gS_log = gS(logT) # Effective entropic degrees of freedom
        dgR_val = dgR(logT)   # Derivative of gR w.r.t log(T)

        ai_TT = aI(TT) # Scale factor at temperature TT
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

        # Cross-sections and rates
        sigSM_B = sigSM(mB, md, lpB, x_arg_B)
        sigrq_B = sigrq(mB, md, lpB, x_arg_B)
        sigq_B = sigq(mB, md, sqrt_lp_prod, x_arg_B)
        sig12_B = sig12(mB, md, sqrt_lp_prod, x_arg_B)
        Gammar_B = Gammar(mB, md, lpB, x_arg_B)
        Gamma12_B = Gamma12(mB, md, sqrt_lp_prod, x_arg_B)

        sigSM_G = sigSM(mG, md, lpG, x_arg_G)
        sigrq_G = sigrq(mG, md, lpG, x_arg_G)
        Gammar_G = Gammar(mG, md, lpG, x_arg_G)

        # Equilibrium ratio
        radeq_val = radeq(x_arg_B, x_arg_G)

        # Boltzmann equations
        #######################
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

        denom_Tdot = 1 + (T * Tscal * dgR_val / (4 * gR_log))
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
        # zero out derivatives if phi<0
        system = np.where(phi>0, system, 0)
    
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
    
    sol = solve_ivp(
        deriv, 
        (t0, tf), 
        y0, 
        method='Radau',  # More robust for stiff systems; LSODA fails on convergence
        dense_output=True
        )
    
    # --- Check phi decay at final time ---
    phi_final = sol.y[0, -1]
    decay_ratio = phi_final / phi0

    if decay_ratio > 1e-2: # TODO: parameterize warning threshold
        warnings.warn(
            f"Inflaton has not fully decayed by t = {tf:.2e} (TR={TR:.1e}, BxB={BxB:.1e}).",
            RuntimeWarning,
        )
    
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

def components_plot(params):
    """
    Plot the evolution of the components of the Boltzmann equations
    """
    
    soln = boltzmann(**params)
    tf = params['tf']
    
    # Components
    plt.loglog(soln.t, soln.y[0], label='Phi')
    plt.loglog(soln.t, soln.y[1], label='XB')
    plt.loglog(soln.t, soln.y[2], label='XG')
    plt.loglog(soln.t, soln.y[3], label='T')
    plt.loglog(soln.t, np.abs(soln.y[4]), label='DeltaBL')
    
    plt.title(fr"$m_B=${params['mB']:.2e}, $m_G=${params['mG']:.2e}," 
              fr"$m_0=${params['md']}, $T_R$={params['TR']}  (GeV), $BxB$={params['BxB']}")
    
    plt.legend()
    plt.ylim(1e-5,1e30)
    plt.xlim(1, tf)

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


def YBL(y_func, x):
    
    return np.abs(y_func(10**x)[4]
                  /(1/45*(10**x)**3*aI(TT)**3*2*np.pi**2
                    *gS(np.log(y_func(10**x)[3]*Tscal))*(y_func(10**x)[3]*Tscal)**3))


# Functions for contour plot
##############################################################################
##############################################################################

# Observed B-L yield
Y_observed = 8.6*10**-10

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
        y_func = soln.sol
        y_final = YBL(y_func, np.log10(tf))
        return {'TR': TR, 'BxB': BxB, 'Y_final': float(y_final)}
    except Exception as e:
        warnings.warn(f"Error at TR={TR}, BxB={BxB}: {e}")
        return {'TR': TR, 'BxB': BxB, 'Y_final': np.nan}

def parameter_scan(TR_vals, BxB_vals, params, folder_out, filename_out, parallelize=False):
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
    
    if not parallelize:
        # Original sequential implementation
        results = []
        for TR in TR_vals:
            for BxB in BxB_vals:
                local_params = params.copy()
                local_params.update({'TR': TR, 'BxB': BxB})

                soln = boltzmann(**local_params)
                y_func = soln.sol
                y_final = YBL(y_func, np.log10(tf))

                results.append({'TR': TR, 'BxB': BxB, 'Y_final': float(y_final)})
    else:
        # Parallel implementation using ProcessPoolExecutor
        results = []
        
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
        
        print(f"Running parameter scan in parallel with {n_workers} workers ({len(tasks)} tasks)...")
        
        with ProcessPoolExecutor(max_workers=n_workers) as executor:
            futures = {executor.submit(_solve_single_point, task): task for task in tasks}
            
            for i, future in enumerate(as_completed(futures)):
                result = future.result()
                results.append(result)
                if (i + 1) % max(1, len(tasks) // 10) == 0:
                    print(f"  Completed {i+1}/{len(tasks)} tasks")

    # Save to CSV
    csv_filename = f"{folder_out}/yield_{filename_out}.csv"
    df = pd.DataFrame(results)
    df.to_csv(csv_filename, index=False)

    return csv_filename


def plot_yield_comparison(folder_in, filename_in, yield_color, tolerance=1e-3, only_close=False):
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
    only_close : bool
        If True, only plot points close to Y_observed (black); default False plots all.
    """
    
    params = load_parameters(f"{filename_in}.json")
    yield_path = f"{folder_in}/yield_{filename_in}.csv"
    df = pd.read_csv(yield_path)

    if only_close:
        # Filter to only points within tolerance of observed yield
        mask = (df['Y_final'].apply(lambda y: abs(y - Y_observed) <= tolerance * Y_observed))
        df_plot = df[mask]
        
        plt.scatter(df_plot['TR'], df_plot['BxB'], c=yield_color, s=50, 
                    label=fr"{params['mB']:.1e}, {params['mG']:.1e}, {params['md']:.1e}")
        plt.xlabel('TR')
        plt.ylabel('BxB')
        plt.title(f'Final Yield (close to observed, ±{tolerance*100:.1f}%)')
        plt.legend(title='mB, mG, md (GeV)')

    else:
        # Plot all points, color-coded by proximity to observed yield
        colors = []
        for y in df['Y_final']:
            if abs(y - Y_observed) <= tolerance * Y_observed:
                colors.append('black')  # close to observed
            elif y < Y_observed:
                colors.append('red')    # too low
            else:
                colors.append('blue')   # too high

        plt.scatter(df['TR'], df['BxB'], c=colors, s=50)
        plt.xlabel('TR')
        plt.ylabel('BxB')
        plt.title('Final Yield')



################################################################################
################################################################################

# From here: code needs to be updated

# m_x vs Y plot
################################################################################
################################################################################

# soln = boltzmann(**params)
# y_func = soln.sol

# def mX(y_func, x):
#     """
#     Define the evolution variable
#     """
#     mB = params['mB']

#     return mB/(y_func(10**x)[3]*Tscal)

# # # Running over TR
# # ##################
# x_values = np.linspace(1, np.log10(tf), num=10000)

# for x in x_values:
#     T_val = y_func(10**x)[3] * Tscal
#     if T_val <= 0 or np.isnan(T_val):
#         print(f"Invalid T at x={x}: T={T_val}")

# # TR_values = np.array([1/20*mB, 10, 1, 1e-1, 1e-2]) # np.array([10, 5, 1, 0.1, 0.01]) 
# # tf_values = np.array([4*10**15, 5*10**15, 5*10**16, 10**18, 1.9999*10**19]) 

# #heavy masses benchmark
# # TR_values = np.array([1/10*mB, 500, 100, 10, 1, 1e-1])
# # tf_values = np.array([2*10**12, 5*10**12, 5*10**12, 5*10**15, 5*10**16, 3*10**18])

# TR_values = np.array([20, 5, 1, 0.1, 0.01]) 
# tf_values = np.array([10**15, 10**15, 10**15, 10**15, 10**15])

# # Evolution plots for all components -> to check that Y_{B-L} reaches plateau
# # for TR, tf in zip(TR_values, tf_values):
# #     soln = boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR)
# #     y_func = soln.sol  
# #     # Components
# #     plt.loglog(soln.t, soln.y[0], label='Phi')
# #     plt.loglog(soln.t, soln.y[1], label='XB')
# #     plt.loglog(soln.t, soln.y[2], label='XG')
# #     plt.loglog(soln.t, soln.y[3], label='T')
# #     plt.loglog(soln.t, np.abs(soln.y[4]), label='DeltaBL')
# #     # Plots
# #     plt.ylim(1e-5,1e30)
# #     plt.xlim(1, tf)
# #     plt.legend()
# #     plt.text(0.5, 1.02, fr"$T_R$={TR}", ha="center", va="bottom", transform=plt.gca().transAxes)
# #     plt.show()

# cmap = plt.cm.plasma #gist_ncar
# colors = cmap(np.linspace(0, 0.9, len(TR_values)))  # one color per TR

# # Run over reheating temperatures
# # For different reheating temperatures, different values of tf are required
# # for the code to run without errors and reach plateau; extrapolate then
# # the plataeu value to mx_extension for better graphical display
# for (TR, tf), color in zip(zip(TR_values, tf_values), colors):
#     soln = boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR)
#     y_func = soln.sol
    
#     x_values = np.linspace(1, np.log10(tf), 1000)
#     mx_values = np.array([mX(y_func, x) for x in x_values])
#     y_values = np.array([YBL(y_func, x) for x in x_values])
    
#     mx_extension = 5*10**6
#     mx_plateau = np.linspace(mx_values[-1], mx_extension, 1000)
#     y_plateau = np.full_like(mx_plateau, y_values[-1]) 

#     mx_extended = np.concatenate((mx_values, mx_plateau))
#     y_extended = np.concatenate((y_values, y_plateau))

#     plt.loglog(mx_extended, y_extended, label=TR, color=color)
#     # plt.loglog(mx_values, y_values, label=TR, color=color)

# plt.legend(title=r"$T_R$ (GeV)")
# plt.xlabel(r"$x=M_{X_2}/T$", fontsize=20)
# plt.ylabel(r"$\vert Y_{B-L}\vert$", fontsize=20)
# plt.xticks(fontsize=12)
# plt.yticks(fontsize=12, rotation=45)
# plt.xlim(0.5, mx_extension)
# plt.ylim(1e-19, 1e-8) 
# plt.gcf().set_size_inches(6, 6)  # width, height
# mphi_mant, mphi_exp = f"{mPhi:.1e}".split("e")
# md_mant, md_exp = f"{md:.1e}".split("e")
# mB_mant, mB_exp = f"{mB:.1e}".split("e")
# mG_mant, mG_exp = f"{mG:.1e}".split("e")
# plot_title = (
#     fr"$\lambda$={l}, $M_\phi={mphi_mant}\times10^{{{int(mphi_exp)}}}$ GeV, "
#     fr"$M_{{X_2}}={mB_mant}\times10^{{{int(mB_exp)}}}$ GeV," \
#             "\n"  # <-- line break here
#     fr"$M_{{X_1}}={mG_mant}\times10^{{{int(mG_exp)}}}$ GeV, $B_{{X_2}}$={BxB}, " \
#     fr"$m_0={md_mant}\times10^{{{int(md_exp)}}}$ GeV"
# )
# plt.text(0.5, 1.02, plot_title, ha="center", va="bottom", transform=plt.gca().transAxes,
#          fontsize=15)

# # Draw a horizontal line for the observed Y_{B-L} value
# plt.hlines(8.6*10**-10, 2e-2, mx_extension, color="gray")

# # Create a folder for the md value
# # Export plots as pdf files, names for lambda values
# dir_name = os.path.join("benchmarks_out", f"md_{md:.0e}")
# os.makedirs(dir_name, exist_ok=True)
# full_path = os.path.join(dir_name, f"lambda_{l:.0e}.pdf")

# plt.tight_layout()
# # plt.savefig(full_path, format="pdf", bbox_inches="tight")

# plt.show()


################################################################################
################################################################################

# # Running over BxB
# ##################

# mPhi = 1e6
# mB = 30e4
# mG = 1e2
# TR = 10
# BxB = 100
# md = 3e5 #m_0
# l = 0.5
# lpB = l
# lpG = l

# BxB_values = np.array([1, 0.1, 0.01, 1e-4, 1e-6])
# tf_values = np.array([10**14, 10**14, 10**14, 10**14, 10**14])

# # # Evolution plots for all components -> to check that Y_{B-L} reaches plateau
# # for BxB, tf in zip(BxB_values, tf_values):
# #     soln = boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR)
# #     y_func = soln.sol  
# #     # Components
# #     plt.loglog(soln.t, soln.y[0], label='Phi')
# #     plt.loglog(soln.t, soln.y[1], label='XB')
# #     plt.loglog(soln.t, soln.y[2], label='XG')
# #     plt.loglog(soln.t, soln.y[3], label='T')
# #     plt.loglog(soln.t, np.abs(soln.y[4]), label='DeltaBL')
# #     # Plots
# #     plt.ylim(1e-5,1e30)
# #     plt.xlim(1, tf)
# #     plt.legend()
# #     plt.text(0.5, 1.02, fr"$B_{X_2}$={BxB}", ha="center", va="bottom", transform=plt.gca().transAxes)
# #     plt.show()

# colors_BxB = cmap(np.linspace(0, 0.9, len(BxB_values)))  # one color per BxB

# # Run over BxB values
# for (BxB, tf), color in zip(zip(BxB_values, tf_values), colors_BxB):
#     soln = boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR)
#     y_func = soln.sol
    
#     x_values = np.linspace(1, np.log10(tf), 1000)
#     mx_values = np.array([mX(y_func, x) for x in x_values])
#     y_values = np.array([YBL(y_func, x) for x in x_values])
    
#     mx_extension = 1e5
#     mx_plateau = np.linspace(mx_values[-1], mx_extension, 1000)
#     y_plateau = np.full_like(mx_plateau, y_values[-1]) 

#     mx_extended = np.concatenate((mx_values, mx_plateau))
#     y_extended = np.concatenate((y_values, y_plateau))

#     plt.loglog(mx_extended, y_extended, label=BxB, color=color)
#     # plt.loglog(mx_values, y_values, label=BxB, color=color)

# plt.legend(title=r"$B_{X_2}$ (GeV)")
# plt.xlabel(r"$x=M_{X_2}/T$", fontsize=20)
# plt.ylabel(r"$\vert Y_{B-L}\vert$", fontsize=20)
# plt.xticks(fontsize=12)
# plt.yticks(fontsize=12, rotation=45)
# plt.xlim(1e-1, mx_extension)
# plt.ylim(1e-21, 1e-5) 
# plt.gcf().set_size_inches(6, 6)  # width, height
# mphi_mant, mphi_exp = f"{mPhi:.1e}".split("e")
# md_mant, md_exp = f"{md:.1e}".split("e")
# mB_mant, mB_exp = f"{mB:.1e}".split("e")
# mG_mant, mG_exp = f"{mG:.1e}".split("e")
# plot_title = (
#     fr"$\lambda$={l}, $M_\phi={mphi_mant}\times10^{{{int(mphi_exp)}}}$ GeV, "
#     fr"$M_{{X_2}}={mB_mant}\times10^{{{int(mB_exp)}}}$ GeV," \
#             "\n"  # <-- line break here
#     fr"$M_{{X_1}}={mG_mant}\times10^{{{int(mG_exp)}}}$ GeV, $T_{{R}}$={TR}, " \
#     fr"$m_0={md_mant}\times10^{{{int(md_exp)}}}$ GeV"
# )
# plt.text(0.5, 1.02, plot_title, ha="center", va="bottom", transform=plt.gca().transAxes,
#          fontsize=15)

# # Draw a horizontal line for the observed Y_{B-L} value
# # ax=plt.subplot(111)
# # ax.axhspan(8.59*10**-10, 8.61*10**-11, facecolor="tab:gray")
# plt.hlines(8.6*10**-10, 1e-1, mx_extension, color="gray")
# # plt.hlines(8.6*10**-10, 2e-2, mx_values, color="gray")

# # Create a folder for the m_phi value
# # Export plots as pdf files, names for TR values
# parent_dir = "Documents/nonth_baryo/benchmarks_out"
# dir_name = os.path.join(parent_dir, f"mPhi_{mPhi:.0e}")
# # os.makedirs(dir_name, exist_ok=True)
# full_path = os.path.join(dir_name, f"TR_{TR:.0e}.pdf")

# plt.tight_layout()
# # plt.savefig(full_path, format="pdf", bbox_inches="tight")

# plt.show()

################################################################################
################################################################################

# # Running over lambda
# ##################
# mPhi = 3e5
# mB = 1e3
# mG = 4e2
# TR = 10
# BxB = 1
# md = 3e5 #m_0
# l = 0.1
# lpB = l
# lpG = l

# lambda_values = np.array([1, 0.5, 0.1, 0.05, 0.01, 0.005])
# tf_values = np.array([10**15, 10**15, 2*10**15, 5*10**14, 10**15, 3*10**15])
# # tf_values = np.array([4*10**16, 4*10**16, 4*10**16, 4*10**16, 4*10**16, 4*10**16])

# # # Evolution plots for all components -> to check that Y_{B-L} reaches plateau
# # for l, tf in zip(lambda_values, tf_values):
# #     soln = boltzmann(tf, l, l, mG, mB, md, BxB, TR)
# #     y_func = soln.sol  
# #     # Components
# #     plt.loglog(soln.t, soln.y[0], label='Phi')
# #     plt.loglog(soln.t, soln.y[1], label='XB')
# #     plt.loglog(soln.t, soln.y[2], label='XG')
# #     plt.loglog(soln.t, soln.y[3], label='T')
# #     plt.loglog(soln.t, np.abs(soln.y[4]), label='DeltaBL')
# #     # Plots
# #     plt.ylim(1e-5,1e30)
# #     plt.xlim(1, tf)
# #     plt.legend()
# #     plt.text(0.5, 1.02, fr"$\lambda$={l}", ha="center", va="bottom", transform=plt.gca().transAxes)
# #     plt.show()

# colors_lambda = cmap(np.linspace(0, 0.9, len(lambda_values)))  # one color per lambda

# # Run over lambda values
# for (l, tf), color in zip(zip(lambda_values, tf_values), colors_lambda):
#     soln = boltzmann(tf, l, l, mG, mB, md, BxB, TR)
#     y_func = soln.sol
    
#     x_values = np.linspace(1, np.log10(tf), 1000)
#     mx_values = np.array([mX(y_func, x) for x in x_values])
#     y_values = np.array([YBL(y_func, x) for x in x_values])
    
#     mx_extension = 1e5
#     mx_plateau = np.linspace(mx_values[-1], mx_extension, 1000)
#     y_plateau = np.full_like(mx_plateau, y_values[-1]) 

#     mx_extended = np.concatenate((mx_values, mx_plateau))
#     y_extended = np.concatenate((y_values, y_plateau))

#     plt.loglog(mx_extended, y_extended, label=l, color=color)
    
# plt.legend(title=r"$\lambda$ (GeV)")
# plt.xlabel(r"$x=M_{X_2}/T$", fontsize=20)
# plt.ylabel(r"$\vert Y_{B-L}\vert$", fontsize=20)
# plt.xticks(fontsize=12)
# plt.yticks(fontsize=12, rotation=45)
# plt.xlim(1e-1, mx_extension)
# plt.ylim(1e-21, 1e-5) 
# plt.gcf().set_size_inches(6, 6)  # width, height
# mphi_mant, mphi_exp = f"{mPhi:.1e}".split("e")
# md_mant, md_exp = f"{md:.1e}".split("e")
# mB_mant, mB_exp = f"{mB:.1e}".split("e")
# mG_mant, mG_exp = f"{mG:.1e}".split("e")
# plot_title = (
#     fr"$M_\phi={mphi_mant}\times10^{{{int(mphi_exp)}}}$ GeV, "
#     fr"$M_{{X_2}}={mB_mant}\times10^{{{int(mB_exp)}}}$ GeV, " 
#             "\n"  # <-- line break here
#     fr"$M_{{X_1}}={mG_mant}\times10^{{{int(mG_exp)}}}$ GeV, $T_{{R}}$={TR} GeV, " 
#             "\n"  # <-- line break here
#     fr"$B_{{X_2}}$={BxB} GeV, $m_0={md_mant}\times10^{{{int(md_exp)}}}$ GeV"
# )
# plt.text(0.5, 1.02, plot_title, ha="center", va="bottom", transform=plt.gca().transAxes,
#          fontsize=15)

# # Draw a horizontal line for the observed Y_{B-L} value
# # ax=plt.subplot(111)
# # ax.axhspan(8.59*10**-10, 8.61*10**-11, facecolor="tab:gray")
# plt.hlines(8.6*10**-10, 1e-1, mx_extension, color="gray")
# # plt.hlines(8.6*10**-10, 2e-2, mx_values, color="gray")

# # Export plots as pdf files, names for TR values
# dir_name = os.path.join("benchmarks_out", "lambda_benchmarks")
# os.makedirs(dir_name, exist_ok=True)
# full_path = os.path.join(dir_name, f"TR_{TR:.0e}.pdf")

# plt.tight_layout()
# # plt.savefig(full_path, format="pdf", bbox_inches="tight")

# plt.show()

# # END OF FILE
