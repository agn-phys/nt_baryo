import os
import json
import numpy as np
import pandas as pd
import sympy as sym
import matplotlib.pyplot as plt
# import matplotlib.patches as mpatches
# import scipy.integrate as integrate
# import matplotlib.cm as cm
# import scipy.special as sp

from scipy.special import kn
from scipy.integrate import solve_ivp
from scipy.interpolate import griddata
from sympy.abc import x
from concurrent.futures import ProcessPoolExecutor, as_completed

import decimal
decimal.getcontext().prec = 100

# Define the number of relativistic degrees of freedom

a0R = 1.21
a1R = np.array([0.572, 0.330, 0.579, 0.138, 0.108])
a2R = np.array([-8.77, -2.95, -1.80, -0.162, 3.76])
a3R = np.array([0.682, 1.01, 0.165, 0.934, 0.869])


def gR(t):
    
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
    
    T = np.log(t)
    
    return 1/t*gR_derivative_func(T, a0R, *a1R, *a2R, *a3R)
    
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
   
   if kn(2,x) == 0 or np.isnan(kn(2,x)):
       return 6*(8/x + 4/x**2)
   return 6*((kn(3,x)/kn(2,x))**2-(kn(1,x)/kn(2,x))**2)

def sigSM(mr, m0, l, x):
    
    return 9*l**4*mr**2*IBB(x)/(256*np.pi*m0**4)

### N1N2->qqbar
def F12(x):
    
    if kn(2,x) == 0 or np.isnan(kn(2,x)):
       return 3+12/x+30/x**2
    return 2*kn(4,x)/kn(2,x)+1

def sig12(mr, m0, l, x):
    
    return 9*l**4*mr**2*F12(x)/(64*np.pi*m0**4)

### N2q->N1q & N1q->N2q
def Fq(x):
    
    if kn(2,x) == 0 or np.isnan(kn(2,x)):
       return 4*(9+48/x+120/x*2)
    return 4*(8*kn(4,x)/kn(2,x)+1)

def sigq(mr, m0, l, x):
    
    return l**4*mr**2*Fq(x)/(512*np.pi*m0**4)

## 2. B-violating annihilation processes 
### Nrqbar -> qq & Nrq -> qbarqbar
def Frq(x):
    
    if kn(2,x) == 0 or np.isnan(kn(2,x)):
       return 4*(6 + 30/x + 75/x**2)
    return 4*(5*kn(4,x)/kn(2,x)+1)

def sigrq(mr, m0, l, x):
    
    return 117*l**4*mr**2*Frq(x)/(2304*np.pi*m0**4)

## 3. Decays
### Nr -> qqq & Nr -> qbarqbarqbar (B-violating)
def Gammar(mr, m0, l, x):
    
    if kn(2,x) == 0 or np.isnan(kn(2,x)):
       return (117*l**4*mr**5)/((1024*np.pi**3)*m0**4)
    return 117*l**4*mr**5*kn(1,x)/(1024*np.pi**3*m0**4*kn(2,x))

### N2->N1qqbar (B-conserving)
def Gamma12(mr, m0, l, x):
    
    if kn(2,x) == 0 or np.isnan(kn(2,x)):
       return (9*l**4*mr**5)/((1024*np.pi**3)*m0**4)
    return 9*l**4*mr**5*kn(1,x)/(1024*np.pi**3*m0**4*kn(2,x))

## 4. Asymmetries in B-violating processes
### DeltaGamma
def DeltaGamma(mr, m0, l, x):
    
    if kn(2,x) == 0 or np.isnan(kn(2,x)):
       return (9*l**6*mr**7)/((40960*np.pi**4)*m0**6)
    return 9*l**6*mr**7*kn(1,x)/(40960*np.pi**4*m0**6*kn(2,x))

### Deltasigma2
def Fsig2(x):
    
    if kn(2,x) == 0 or np.isnan(kn(2,x)):
       return 1 + 12/x + 78/x**2
    return kn(4,x)/kn(2,x)+6*kn(5,x)/(x*kn(2,x))

def delsig2(mr, m0, l, x):
    
    return 3*l**6*mr**4*Fsig2(x)/(1024*np.pi**2*m0**6)

# Equilibrium distributions
def Neq(y, mdm):
    
    return mdm**2*y*kn(2,mdm/y)/(2*np.pi**2)

def NSMeq(y):
    
    return 2/(2*np.pi**2)*y**3

def radeq(x, y):
    
    if kn(2,x) == 0 or np.isnan(kn(2,x)):
       return (x/y)**2*kn(2, 300)
    return (x/y)**2*kn(2,x)/kn(2,y)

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
    
    def deriv(A, y):
        
        # Define components
        phi, xB, xG, T, DeltaBL = y
        
        # Define functions
        Hcal = np.sqrt(np.abs(1/(3*Mpl**2)*
                            (mB*xB
                            +mG*xG
                            +1/90*np.pi**2*gR(np.log(T*Tscal))*(T*Tscal)**4*(A*aI(TT))**3
                            +Lambda(TT)*phi*Mpl)))
        xBeq = Neq(T*Tscal,mB)*(A*aI(TT))**3
        xGeq = Neq(T*Tscal,mG)*(A*aI(TT))**3
        xSMeq = NSMeq(T*Tscal)*(A*aI(TT))**3
        
        # Boltzmann equations
        phidot = -GammaPhi(TR)*phi*np.sqrt(A*aI(TT)**3)/Hcal
        xBdot = (-sigSM(mB, md, lpB, mB/(T*Tscal))*np.sqrt(A**-5*aI(TT)**-3)*(xB**2-xBeq**2)
                -sigrq(mB, md, lpB, mB/(T*Tscal))*np.sqrt(A**-5*aI(TT)**-3)*xSMeq*(xB-xBeq)
                -sigq(mB, md, np.sqrt(lpB*lpG), mB/(T*Tscal))*np.sqrt(A**-5*aI(TT)**-3)*xSMeq*(xB-xG*radeq(mB/(T*Tscal), mG/(T*Tscal)))
                -sig12(mB, md, np.sqrt(lpB*lpG), mB/(T*Tscal))*np.sqrt(A**-5*aI(TT)**-3)*(xB*xG-xBeq*xGeq)
                -Gammar(mB, md, lpB, mB/(T*Tscal))*np.sqrt(A*aI(TT)**3)*(xB-xBeq)
                -Gamma12(mB, md, np.sqrt(lpB*lpG), mB/(T*Tscal))*np.sqrt(A*aI(TT)**3)*(xB-xG*radeq(mB/(T*Tscal), mG/(T*Tscal)))
                +Lambda(TT)*np.sqrt(A*aI(TT)**3)*BxB*GammaPhi(TR)*phi*Mpl/mPhi
                )/Hcal
        xGdot = (-sigSM(mG, md, lpG, mG/(T*Tscal))*np.sqrt(A**-5*aI(TT)**-3)*(xG**2-xGeq**2)
                -sigrq(mG, md, lpG, mG/(T*Tscal))*np.sqrt(A**-5*aI(TT)**-3)*xSMeq*(xG-xGeq)
                +sigq(mB, md, np.sqrt(lpB*lpG), mB/(T*Tscal))*np.sqrt(A**-5*aI(TT)**-3)*xSMeq*(xB-xG*radeq(mB/(T*Tscal), mG/(T*Tscal)))
                -sig12(mB, md, np.sqrt(lpB*lpG), mB/(T*Tscal))*np.sqrt(A**-5*aI(TT)**-3)*(xB*xG-xBeq*xGeq) # check
                -Gammar(mG, md, lpG, mG/(T*Tscal))*np.sqrt(A*aI(TT)**3)*(xG-xGeq)
                +Gamma12(mB, md, np.sqrt(lpB*lpG), mB/(T*Tscal))*np.sqrt(A*aI(TT)**3)*(xB-xG*radeq(mB/(T*Tscal), mG/(T*Tscal)))
                +Lambda(TT)*np.sqrt(A*aI(TT)**3)*BxG*GammaPhi(TR)*phi*Mpl/mPhi
                )/Hcal
        Tdot = 1/(1+(T*Tscal*dgR(T*Tscal)/(4*gR(np.log(T*Tscal)))))*(
            -T/A*gS(np.log(T*Tscal))/gR(np.log(T*Tscal))
            +(gS(np.log(T*Tscal))*GammaPhi(TR)*Lambda(TT)*np.sqrt(A**-5*aI(TT)**-3)*phi*Mpl/
                (3/45*gR(np.log(T*Tscal))*2*np.pi**2*gS(np.log(T*Tscal))*(T*Tscal)**3*Hcal*Tscal)))
        DeltaBLdot = (DeltaGamma(mB, md, np.sqrt(lpB*lpG), mB/(T*Tscal))*(xB-xBeq)*np.sqrt(A*aI(TT)**3)
                    +np.sqrt(A**-5*aI(TT)**-3)*xSMeq*delsig2(mB, md, np.sqrt(lpB*lpG), mB/(T*Tscal))*(xB-xG*radeq(mB/(T*Tscal), mG/(T*Tscal)))
                    -3*DeltaBL*np.sqrt(A*aI(TT)**3)*(3*Gammar(mB, md, lpB, mB/(T*Tscal))*xBeq+
                                                    3*Gammar(mG, md, lpG, mG/(T*Tscal))*xGeq)/(2*xSMeq)
                    -3*DeltaBL*np.sqrt(A**-5*aI(TT)**-3)*(sigrq(mB, md, lpB, mB/(T*Tscal))*(xB+2*xBeq)
                                                            +sigrq(mG, md, lpG, mG/(T*Tscal))*(xG+2*xGeq))/2
                    )/Hcal
        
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
        method='BDF', # Slower than LSODA but behaves better when stiff
        dense_output=True
        )
    
    # --- Check phi decay at final time ---
    phi_final = sol.y[0, -1]
    decay_ratio = phi_final / phi0

    if decay_ratio > phi0*1e-2:
        print(f"Warning: inflaton has not fully decayed by t = {tf:.2e}.")
    
    return sol

# Parameters
def load_parameters(filename):
    path = os.path.join("benchmarks_init", filename)
    with open(path, 'r') as f:
        params = json.load(f)
    return params

chosen_benchmark = 'benchmark_obs_yield.json'
params = load_parameters(chosen_benchmark)
print("Imported params:", params)

def components_plot(tf, lpB, lpG, mG, mB, md, BxB, TR):
    """
    Plot the evolution of the components of the Boltzmann equations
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
    
    # Components
    plt.loglog(soln.t, soln.y[0], label='Phi')
    plt.loglog(soln.t, soln.y[1], label='XB')
    plt.loglog(soln.t, soln.y[2], label='XG')
    plt.loglog(soln.t, soln.y[3], label='T')
    plt.loglog(soln.t, np.abs(soln.y[4]), label='DeltaBL')
    
    plt.legend()
    plt.ylim(1e-5,1e30)
    plt.xlim(1, tf)
    plt.show()  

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

# # Plot the evolution of the components for the imported benchmark
test_params = params.copy()
test_params.update({'BxB': 1e-2})
components_plot(**test_params)

def mX(y_func, x):
    
    mB = params['mB']
    
    return mB/(y_func(10**x)[3]*Tscal)


def YBL(y_func, x):
    
    return np.abs(y_func(10**x)[4]/(1/45*(10**x)**3*aI(TT)**3*2*np.pi**2*gS(np.log(y_func(10**x)[3]*Tscal))*(y_func(10**x)[3]*Tscal)**3))


# contour plot
##############################################################################
##############################################################################

# Parameter ranges
TR_vals = np.linspace(1, 30)
BxB_vals = np.linspace(1e-2, 1)


# Observed B-L yield
Y_observed = 8.6*10**-10
        
def run_parameter_scan(TR_vals, BxB_vals, params, filename_prefix="yield"):
    results = []
    
    tf = params['tf']

    for TR in TR_vals:
        for BxB in BxB_vals:
            local_params = params.copy()
            local_params.update({'TR': TR, 'BxB': BxB})

            soln = boltzmann(**local_params)
            y_func = soln.sol
            y_final = YBL(y_func, np.log10(tf))

            results.append({'TR': TR, 'BxB': BxB, 'Y_final': float(y_final)})

    # Save to CSV
    filename = f"{filename_prefix}_{chosen_benchmark}.csv"
    df = pd.DataFrame(results)
    df.to_csv(filename, index=False)

    return filename

run_parameter_scan(TR_vals, BxB_vals, params)

def plot_yield_comparison(filename, tolerance=1e-3):
    df = pd.read_csv(filename)

    colors = []
    for y in df['Y_final']:
        if abs(y - Y_observed) <= tolerance * Y_observed:
            colors.append('black')  # close to observed
        elif y < Y_observed:
            colors.append('red')    # too low
        else:
            colors.append('blue')   # too high

    plt.figure(figsize=(8, 6))
    plt.scatter(df['TR'], df['BxB'], c=colors, s=50)
    plt.xlabel('TR')
    plt.ylabel('BxB')
    plt.title('Final Yield')
    plt.show()
    
data = f"yield_{chosen_benchmark}.csv"    
# plot_yield_comparison(data, tolerance=0.05)


################################################################################

# Initialize storage
# Y_vals = np.zeros((len(BxB_vals), len(TR_vals)))

# def run_single_point(args):
#     i, j, BxB, TR = args
#     try:
#         soln = boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR)
#         y_func = soln.sol
#         Y = YBL(y_func, np.log10(tf))
#         return (i, j, Y)
#     except Exception as e:
#         # Return NaN if the solver fails
#         print(f"Warning: failed for BxB={BxB:.2e}, TR={TR:.2f} ({e})")
#         return (i, j, np.nan)

# tasks = [(i, j, BxB, TR) for i, BxB in enumerate(BxB_vals) for j, TR in enumerate(TR_vals)]

# with ProcessPoolExecutor() as executor:
#     for res in as_completed([executor.submit(run_single_point, t) for t in tasks]):
#         i, j, Y = res.result()
#         Y_vals[i, j] = Y

# # for i, BxB in enumerate(BxB_vals):
# #     for j, TR in enumerate(TR_vals):
# #         soln = boltzmann(tf, lpB, lpG, mG, mB, md, BxB, TR)
# #         y_func = soln.sol
# #         Y_vals[i, j] = YBL(y_func, np.log10(tf))
        
# Y_ratio = Y_vals / Y_observed

# fig, ax = plt.subplots(figsize=(7, 5))

# valid = np.isfinite(Y_ratio)
# levels = [-np.inf, -0.1, 0.1, np.inf]
# colors = ['blue', 'lightgray', 'red']

# c = ax.contourf(
#     TR_vals, BxB_vals, np.log10(Y_ratio, where=valid),
#     levels=levels,  # slightly smooth near the equality
#     colors=colors,
#     alpha=0.7
# )

# try:
#     cs = ax.contour(TR_vals, BxB_vals, Y_ratio, levels=[1], colors='black', linewidths=2)
#     # ax.clabel(cs, inline=True, fontsize=10, fmt='Observed value')
# except Exception:
#     print("No contour found for observed value (no crossing detected).")


# # cs = ax.contour(TR_vals, BxB_vals, Y_ratio, levels=[1], colors='black', linewidths=2)
# # ax.clabel(cs, inline=True, fontsize=10, fmt='Observed value')

# ax.set_yscale('log')
# ax.set_xlabel(r"$T_R$")
# ax.set_ylabel(r"$B_{X_2}$")
# ax.set_title("Final yield $Y_{B-L}$ relative to observed value")

# sm = plt.cm.ScalarMappable(cmap='coolwarm')
# sm.set_array([])
# plt.colorbar(sm, ax=ax, label=r"$\log_{10}(Y/Y_{\mathrm{obs}})$")

# plt.show()

################################################################################

# YBL_vec = np.vectorize(YBL_relic, otypes=[float])
# x, y = np.meshgrid(TR_vals, BxB_vals)

# for (TR, tf) in zip(TR_vals, tf_vals):
#     for BxB in BxB_vals:
#         soln = boltzmann(tf, l, l, mG, mB, md, BxB, TR)
#         y_func = soln.sol
#         YBL_matrix = YBL_vec(tf, lpB, lpG, mG, mB, md, BxB, TR)
        
#         plt.contourf(x, y, YBL_vec(tf, lpB, lpG, mG, mB, md, y, x))

# plt.show()

# ################################################################################
# ################################################################################

# TR_values = np.linspace(1, 30, 10) 
# lambda_values = np.linspace(0.7, 1, 5)
# tf_values = np.array([10**15, 10**15, 10**15, 10**15, 10**15])

# TR_match = []
# lambda_match = []

# points, values = [], []
# y_observed = 8.6*10**-10
# for (TR, tf) in zip(TR_values, tf_values):
#     for l in lambda_values:
#         soln = boltzmann(tf, l, l, mG, mB, md, BxB, TR)
#         y_func = soln.sol
        
#         try:
#             y_yield = YBL(y_func, np.log10(tf))
#             points.append((TR, l))
#             values.append(y_yield)
#         except Exception as e:
#             print(f"Failed for TR={TR}, lambda={l}: {e}")
#             continue
    
#     #     if np.isclose(y_yield, y_observed, atol=7e-10): 
#     #         TR_match.append(TR)
#     #         lambda_match.append(l)


#     # plt.scatter(lambda_match, TR_match, color='red')

# points = np.array(points)
# values = np.array(values)

# TR_grid, L_grid = np.meshgrid(
#     np.linspace(min(TR_values), max(TR_values), 100),
#     np.linspace(min(lambda_values), max(lambda_values), 100)
# )
# Y_grid = griddata(points, values, (TR_grid, L_grid), method='linear')

# cs = plt.contourf(Y_grid, levels=[10**-11, 8.6*10**-10, 10**-9],
#     colors=['#808080', '#A0A0A0', '#C0C0C0'], extend='both')
# cs.cmap.set_over('red')
# cs.cmap.set_under('blue')
# cs.changed()

# plt.show()


# plt.figure(figsize=(7, 5))
# contours = plt.contour(TR_grid, L_grid, Y_grid, levels=[y_observed], colors='r')
# plt.clabel(contours, inline=True, fontsize=10)
# plt.pcolormesh(TR_grid, L_grid, Y_grid, shading='auto', cmap='viridis')
# plt.colorbar(label=r'$Y_{BL}$')
# plt.xlabel(r'$T_R$')
# plt.ylabel(r'$\lambda$')
# plt.title(r'Contour where $Y_{BL} = %.1e$' % y_observed)
# plt.tight_layout()
# plt.show()


# m_x vs Y plot
################################################################################
################################################################################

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