"""Published JUNO detector-response approximation; no experimental data."""
import math

def sigma_log(E):
    if not math.isfinite(E) or E <= 0:
        raise ValueError("Energy must be finite and positive")
    return math.sqrt(0.033**2/E + 0.01**2)

def retention(E, k):
    return math.exp(-0.5*(k*sigma_log(E))**2)

def modulation(E, A, k, phi, E0=1.0):
    return A*retention(E,k)*math.cos(k*math.log(E/E0)+phi)

def minimum_amplitude(E, k, beta=0.015):
    return beta/retention(E,k)

def k_half(E):
    return math.sqrt(2*math.log(2))/sigma_log(E)

if __name__ == "__main__":
    print("E_MeV,sigma_log,k_half,A_min_k20,exceeds_envelope_A016")
    for i in range(1,25):
        E=i/2
        a=minimum_amplitude(E,20)
        print(f"{E},{sigma_log(E):.8f},{k_half(E):.8f},{a:.8f},{0.016>=a}")
