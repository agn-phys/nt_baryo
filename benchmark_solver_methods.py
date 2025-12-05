"""
Quick benchmark: test LSODA vs Radau by creating temporary solver functions
"""
import time
import numpy as np
from scipy.integrate import solve_ivp
from simplified_model import load_parameters

# Load parameters
params = load_parameters('benchmark_giorgio.json')
tf = params['tf']
lpB = params['lpB']
lpG = params['lpG']
mG = params['mG']
mB = params['mB']
md = params['md']
BxB = params['BxB']
TR = params['TR']

# Import the deriv function from boltzmann internals
# We'll recreate a minimal deriv function here
from simplified_model import (
    Mpl, Tscal, TT, aI, BxG, sigq, sig12, sigSM, sigrq, 
    Gammar, Gamma12, DeltaGamma, Fsig2, delsig2, 
    IBB, F12, Fq, Frq, gR, gS, dgR, Neq, NSMeq, radeq, GammaPhi
)

def make_deriv(lpB, lpG, mG, mB, md, BxB, TR):
    """Factory function to create the deriv function"""
    def deriv(A, y):
        phi, xB, xG, T, DeltaBL = y
        
        T_Tscal = T * Tscal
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
                                (mB*xB
                                +mG*xG
                                +1/90*np.pi**2*gR_log*(T_Tscal)**4*A_aiT_cubed
                                )))
        
        # Precompute cross sections
        x = T_Tscal
        sigq_val = sigq(np.sqrt(mB*mG), np.sqrt(mB*mG), lpB, x)
        sig12_val = sig12(np.sqrt(mB*mG), np.sqrt(mB*mG), lpB, x)
        sigSM_val = sigSM(np.sqrt(mB*mG), np.sqrt(mB*mG), lpB, x)
        sigrq_val = sigrq(np.sqrt(mB*mG), np.sqrt(mB*mG), lpB, x)
        Gammar_val = Gammar(np.sqrt(mB*mG), np.sqrt(mB*mG), lpB, x)
        Gamma12_val = Gamma12(np.sqrt(mB*mG), np.sqrt(mB*mG), lpB, x)
        DeltaGamma_val = DeltaGamma(np.sqrt(mB*mG), np.sqrt(mB*mG), lpB, x)
        Fsig2_val = Fsig2(x)
        delsig2_val = delsig2(np.sqrt(mB*mG), np.sqrt(mB*mG), lpB, x)

        # Phi evolution
        phidot = -3*Hcal*phi - GammaPhi(T_Tscal)*phi

        # B abundance evolution
        xB_eq = Neq(T_Tscal, mB) * A_aiT_cubed
        xB_SM_eq = NSMeq(T_Tscal) * A_aiT_cubed
        
        decay_term = -2*Gammar_val * (xB - xB_eq)*sqrt_A_inv5_aiT_inv3
        collision_term = -(sigq_val + sig12_val + sigSM_val) * (xB - xB_eq) * Hcal * sqrt_A_inv5_aiT_inv3
        
        xBdot = decay_term + collision_term

        # G abundance evolution
        xG_eq = Neq(T_Tscal, mG) * A_aiT_cubed
        
        decay_term_g = -2*Gamma12_val * (xG - xG_eq) * sqrt_A_inv5_aiT_inv3
        collision_term_g = -(sigrq_val) * (xG - xG_eq) * Hcal * sqrt_A_inv5_aiT_inv3
        
        xGdot = decay_term_g + collision_term_g

        # Temperature evolution (simplified)
        Tdot = -T / (3*A)

        # B-L asymmetry
        DeltaBL_eq = (DeltaGamma_val * (xB - xB_eq) * Hcal + 2*delsig2_val*(xB - xB_eq)*Hcal) * sqrt_A_inv5_aiT_inv3
        DeltaBLdot = -3*Hcal*DeltaBL + DeltaBL_eq

        system = np.array([phidot, xBdot, xGdot, Tdot, DeltaBLdot])
        system = np.where(phi > 0, system, 0)
        
        return system
    
    return deriv

print("Benchmarking LSODA vs Radau with Bessel caching...\n")

# Test parameters
y0 = np.array([1e6, 1e-15, 1e-15, 0.1, 1e-15])
t0, tf = 1, tf

methods = ['LSODA', 'Radau']
times_dict = {}

for method in methods:
    print(f"\n{'='*60}")
    print(f"Testing {method}...")
    print(f"{'='*60}")
    
    deriv = make_deriv(lpB, lpG, mG, mB, md, BxB, TR)
    
    method_times = []
    for run in range(2):
        start = time.time()
        try:
            soln = solve_ivp(
                deriv,
                (t0, tf),
                y0,
                method=method,
                dense_output=True
            )
            elapsed = time.time() - start
            method_times.append(elapsed)
            print(f"Run {run+1}: {elapsed:.2f}s - success={soln.success}, steps={len(soln.t)}")
        except Exception as e:
            elapsed = time.time() - start
            print(f"Run {run+1}: FAILED after {elapsed:.2f}s - {str(e)[:80]}")
    
    if method_times:
        avg = np.mean(method_times)
        times_dict[method] = avg
        print(f"Average: {avg:.2f} seconds")
        print(f"For 100-point scan: {avg*100/60:.1f} minutes (sequential)")

print(f"\n{'='*60}")
print("Summary:")
print(f"{'='*60}")
for method, avg_time in times_dict.items():
    print(f"{method:10s}: {avg_time:6.2f} s/solve -> {avg_time*100/60:5.1f} min/100-point scan")

if len(times_dict) == 2:
    lsoda_time = times_dict.get('LSODA', float('inf'))
    radau_time = times_dict.get('Radau', float('inf'))
    if lsoda_time < float('inf') and radau_time < float('inf'):
        ratio = radau_time / lsoda_time
        print(f"\nRadau is {ratio:.2f}x {'faster' if ratio < 1 else 'slower'} than LSODA")
