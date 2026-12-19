"""Gaussian-covariance spectral scan for verified, response-folded inputs.

Independent second engine (see DATA_FORMAT.md).  It is used (a) to score official inputs
that come as a folded spectrum with a covariance matrix and (b) as a numerical
cross-check of the Poisson engine in ``juno_wct.fit``.  In the linear-Gaussian model the
profiled chi-square is exactly quadratic in (c, s) = (A cos φ, −A sin φ):

    chi2(c, s) = chi2_min + (a − â)ᵀ H (a − â),  H = XᵀPX,  â = H⁻¹ XᵀP r

where P projects out the Gaussian nuisance templates (whitened by the covariance).
"""
import argparse
import hashlib
import json

import numpy as np
from scipy.optimize import minimize

DEFAULT_GRID = np.linspace(5, 25, 201)


def prepare(d):
    y, signal, background, energy, response, cov = [np.asarray(d[k], float) for k in ("observed", "signal_true", "background_reco", "energy_true_mev", "response", "covariance")]
    if y.ndim != 1 or energy.ndim != 1 or signal.shape != energy.shape or background.shape != y.shape or response.shape != (len(y), len(energy)) or cov.shape != (len(y), len(y)):
        raise ValueError("Inconsistent input dimensions")
    if not all(np.all(np.isfinite(x)) for x in (y, signal, background, energy, response, cov)):
        raise ValueError("Nonfinite input")
    if np.any(energy <= 0) or np.any(signal < 0) or np.any(background < 0) or np.any(response < 0) or np.any(response.sum(axis=0) > 1 + 1e-8):
        raise ValueError("Invalid energies, yields or response probabilities")
    if not np.allclose(cov, cov.T):
        raise ValueError("Covariance must be symmetric")
    L = np.linalg.cholesky(cov)
    baseline = response @ signal + background
    nuisance = np.asarray(d.get("nuisance_templates", np.empty((len(y), 0))), float)
    if nuisance.ndim != 2 or nuisance.shape[0] != len(y) or not np.all(np.isfinite(nuisance)):
        raise ValueError("Invalid nuisance templates")
    # Templates represent one-standard-deviation shifts with independent Gaussian priors.
    W = np.linalg.solve(L, nuisance)
    P = np.eye(len(y)) - W @ np.linalg.solve(np.eye(W.shape[1]) + W.T @ W, W.T)
    return y, baseline, L, P, signal, energy, response


def _templates(L, R, s, E, grid, E0=1.0):
    out = []
    for k in grid:
        arg = k * np.log(E / E0)
        X = R @ (s[:, None] * np.column_stack((np.cos(arg), np.sin(arg))))
        out.append(np.linalg.solve(L, X))
    return out


def _best_constrained(H, g, amax):
    v = np.linalg.lstsq(H, g, rcond=None)[0]
    if np.linalg.norm(v) > amax:
        opt = minimize(lambda a: a @ H @ a - 2 * g @ a, v * amax / np.linalg.norm(v), jac=lambda a: 2 * (H @ a - g),
                       constraints=[{"type": "ineq", "fun": lambda a: amax**2 - a @ a, "jac": lambda a: -2 * a}],
                       method="SLSQP", options={"ftol": 1e-12})
        if not opt.success or np.linalg.norm(opt.x) > amax * (1 + 1e-5):
            raise RuntimeError("Constrained fit failed")
        v = opt.x
    return v


def scan(d, simulations=1000, seed=20261218, grid=None, amax=0.02):
    grid = DEFAULT_GRID if grid is None else np.asarray(grid, float)
    y, b, L, P, s, E, R = prepare(d)
    templates = _templates(L, R, s, E, grid)

    def fit(residual):
        r = np.linalg.solve(L, residual)
        best = (0., None, 0., None)
        for k, X in zip(grid, templates):
            H = X.T @ P @ X
            g = X.T @ P @ r
            v = _best_constrained(H, g, amax)
            improvement = float(2 * g @ v - v @ H @ v)
            if improvement > best[0]:
                best = (improvement, float(k), float(np.linalg.norm(v)), float(np.arctan2(-v[1], v[0]) % (2 * np.pi)))
        return best

    observed = fit(y - b)
    rng = np.random.default_rng(seed)
    N = np.asarray(d.get("nuisance_templates", np.empty((len(y), 0))), float)
    exceed = 0
    for _ in range(simulations):
        residual = L @ rng.standard_normal(len(y)) + N @ rng.standard_normal(N.shape[1])
        exceed += fit(residual)[0] >= observed[0]
    return dict(delta_chi2=observed[0], k=observed[1], amplitude=observed[2], phase=observed[3], global_p=(exceed + 1) / (simulations + 1),
                exceedances=int(exceed), simulations=simulations, seed=seed,
                amplitude_band_compatible_point_estimate=0.015 <= observed[2] <= 0.0169)


def amplitude_profile(d, k, A_grid, nphi=1440):
    """Exact profiled Δchi2(A) at fixed k (phase and nuisances profiled), relative to the
    unconstrained minimum.  Returns (A_grid, dchi2, a_hat, H)."""
    y, b, L, P, s, E, R = prepare(d)
    X = _templates(L, R, s, E, [k])[0]
    r = np.linalg.solve(L, y - b)
    H = X.T @ P @ X
    a_hat = np.linalg.solve(H, X.T @ P @ r)
    phis = np.linspace(0, 2 * np.pi, nphi, endpoint=False)
    dirs = np.column_stack([np.cos(phis), -np.sin(phis)])
    out = []
    for A in A_grid:
        dl = A * dirs - a_hat
        out.append(np.min(np.einsum("ij,jk,ik->i", dl, H, dl)))
    return np.asarray(A_grid, float), np.asarray(out), a_hat, H


def upper_limits(d, grid, A_grid=None, thr=2.71):
    A_grid = np.round(np.arange(0, 0.1001, 0.0002), 6) if A_grid is None else A_grid
    res = []
    for k in grid:
        A, q, a_hat, _ = amplitude_profile(d, k, A_grid)
        q = q - q.min()
        Ahat = A[np.argmin(q)]
        idx = np.where((A > Ahat) & (q >= thr))[0]
        res.append(float(A[idx[0]]) if idx.size else float("inf"))
    return np.asarray(res)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("input")
    p.add_argument("--simulations", type=int, default=1000)
    p.add_argument("--seed", type=int, default=20261218)
    a = p.parse_args()
    if a.simulations < 1:
        p.error("Positive simulation count required")
    raw = open(a.input, "rb").read()
    d = json.loads(raw)
    if d.get("data_kind") not in ("synthetic", "experimental"):
        p.error("Explicit data_kind required")
    if d["data_kind"] == "experimental" and not d.get("source_manifest"):
        p.error("Experimental provenance manifest required")
    print(json.dumps(dict(data_kind=d["data_kind"], input_sha256=hashlib.sha256(raw).hexdigest(), **scan(d, a.simulations, a.seed)), indent=2))
