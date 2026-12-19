"""Backward-compatible entry point: published analytic detector-response approximations.

Prints analytical sensitivity values (no experimental data).  Implementation lives in
``juno_wct.paper``.
"""
from juno_wct.paper import k_half, minimum_amplitude, modulation, retention, sigma_log  # noqa: F401

if __name__ == "__main__":
    print("E_MeV,sigma_log,k_half,A_min_k20,exceeds_envelope_A016")
    for i in range(1, 25):
        E = i / 2
        a = minimum_amplitude(E, 20)
        print(f"{E},{sigma_log(E):.8f},{k_half(E):.8f},{a:.8f},{0.016 >= a}")
