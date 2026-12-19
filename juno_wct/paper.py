"""Equations of the historical paper (Zenodo 17715872), implemented verbatim.

These are analytic approximations; they contain no experimental data.
"""
import math

A_RES, B_RES = 0.033, 0.01


def sigma_log(E):
    """Eq. (1)-(3): sigma_l(E) ≈ sigma_E/E = sqrt(a²/E + b²)."""
    if not math.isfinite(E) or E <= 0:
        raise ValueError("Energy must be finite and positive")
    return math.sqrt(A_RES**2 / E + B_RES**2)


def retention(E, k):
    """Eq. (14): A_eff/A_g = exp(-k² sigma_l²/2)."""
    return math.exp(-0.5 * (k * sigma_log(E)) ** 2)


def modulation(E, A, k, phi, E0=1.0):
    """Eq. (15): smeared fractional modulation."""
    return A * retention(E, k) * math.cos(k * math.log(E / E0) + phi)


def minimum_amplitude(E, k, beta=0.015, c=1.0):
    """Eq. (28): A_g >= c beta_max exp(k² sigma_l²/2).  A heuristic envelope, not a significance."""
    return c * beta / retention(E, k)


def k_half(E):
    """Eq. (18)/(31): 50% retention bound sqrt(2 ln 2)/sigma_l."""
    return math.sqrt(2 * math.log(2)) / sigma_log(E)


def detectability_crossover(k=20.0, beta=0.015, A=0.016):
    """Energy above which A >= minimum_amplitude(E, k, beta) (solves Eq. 28 for E)."""
    x = 2.0 * math.log(A / beta) / k**2 - B_RES**2
    if x <= 0:
        return math.inf
    return A_RES**2 / x
