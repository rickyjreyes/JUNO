"""Detector response: energy non-linearity, Gaussian resolution, exact bin integration.

Resolution model (published WCT paper Eq. 1, JUNO-like): sigma/E = sqrt(a²/E + b² + c²/E²).
The response matrix maps true deposited-energy cells to reconstructed bins and integrates
the Gaussian analytically over each reconstructed bin (erf), so the folded spectrum is
the bin-integrated expectation.  Column sums equal the probability of reconstruction
inside the analysis window (<= 1).
"""
from __future__ import annotations

import numpy as np
from scipy.special import erf

DEFAULT_RES = dict(a=0.033, b=0.010, c=0.0)


def visible_energy(E_dep, s0=0.0, s1=0.0, nl_curve=None):
    """Non-linearity nuisance: E_vis = E_dep * NL(E_dep) * (1 + s0 + s1*ln(E_dep/1 MeV)).

    NL = 1 by default (frozen v1 synthetic model).  ``nl_curve`` = (E vertices, NL vertices)
    gives a nominal curve, linearly interpolated and held constant outside the vertices."""
    E_dep = np.asarray(E_dep, float)
    nl = 1.0 if nl_curve is None else np.interp(E_dep, nl_curve[0], nl_curve[1])
    return E_dep * nl * (1.0 + s0 + s1 * np.log(E_dep))


def sigma_E(E_vis, a=0.033, b=0.010, c=0.0, res_scale=1.0):
    E_vis = np.asarray(E_vis, float)
    return E_vis * np.sqrt((res_scale * a) ** 2 / E_vis + b**2 + c**2 / E_vis**2)


def response_matrix(E_true_centres, reco_edges, s0=0.0, s1=0.0, res_scale=1.0, nl_curve=None, **res):
    p = dict(DEFAULT_RES, **res)
    mu = visible_energy(E_true_centres, s0, s1, nl_curve)
    sig = sigma_E(mu, res_scale=res_scale, **p)
    z = (np.asarray(reco_edges)[:, None] - mu[None, :]) / (np.sqrt(2.0) * sig[None, :])
    cdf = 0.5 * (1.0 + erf(z))
    return np.diff(cdf, axis=0)  # (n_reco, n_true)
