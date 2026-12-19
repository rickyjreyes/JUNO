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
from scipy.optimize import minimize_scalar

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
    """argmin aᵀHa − 2gᵀa subject to |a| ≤ amax (exact; boundary solved on the circle)."""
    v = np.linalg.lstsq(H, g, rcond=None)[0]
    if np.linalg.norm(v) <= amax:
        return v
    th = np.linspace(0, 2 * np.pi, 1440, endpoint=False)
    U = amax * np.column_stack([np.cos(th), np.sin(th)])
    f = np.einsum("ij,jk,ik->i", U, H, U) - 2 * U @ g
    t0 = th[np.argmin(f)]
    res = minimize_scalar(lambda t: amax**2 * np.array([np.cos(t), np.sin(t)]) @ H @ np.array([np.cos(t), np.sin(t)])
                          - 2 * amax * np.array([np.cos(t), np.sin(t)]) @ g,
                          bounds=(t0 - 2 * np.pi / 1440, t0 + 2 * np.pi / 1440), method="bounded", options={"xatol": 1e-10})
    return amax * np.array([np.cos(res.x), np.sin(res.x)])


def scan(d, simulations=1000, seed=20261218, grid=None, amax=0.02):
    grid = DEFAULT_GRID if grid is None else np.asarray(grid, float)
    y, b, L, P, s, E, R = prepare(d)
    templates = _templates(L, R, s, E, grid)

    def fit(residual):
        r = np.linalg.solve(L, residual)
        best = (-1.0, None, 0., None)
        for k, X in zip(grid, templates):
            H = X.T @ P @ X
            g = X.T @ P @ r
            v = _best_constrained(H, g, amax)
            improvement = float(2 * g @ v - v @ H @ v)
            if improvement > best[0]:
                best = (improvement, float(k), float(np.linalg.norm(v)), float(np.arctan2(-v[1], v[0]) % (2 * np.pi)))
        return best

    observed = fit(y - b)
    observed = (max(observed[0], 0.0),) + observed[1:]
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


def expected_upper_limits(d, grid, ntoys=200, seed=20261219, thr=2.71, A_grid=None, nphi=360):
    """Median (and 16/84%) one-sided 95% upper limit on A under the null, from toys.

    In the linear-Gaussian model the profiled estimator is exactly â ~ N(0, H⁻¹) under A = 0,
    so toys are drawn directly in (c, s).  Unlike the Asimov limit, this accounts for the
    Rayleigh-like fluctuation of the amplitude when the phase is profiled."""
    A_grid = np.round(np.arange(0, 0.1201, 0.0005), 6) if A_grid is None else np.asarray(A_grid)
    y, b, L, P, s, E, R = prepare(d)
    templates = _templates(L, R, s, E, grid)
    rng = np.random.default_rng(seed)
    phis = np.linspace(0, 2 * np.pi, nphi, endpoint=False)
    U = np.column_stack([np.cos(phis), -np.sin(phis)])
    med, lo, hi = [], [], []
    for X in templates:
        H = X.T @ P @ X
        C = np.linalg.cholesky(np.linalg.inv(H))
        ahat = rng.standard_normal((ntoys, 2)) @ C.T
        uls = np.empty(ntoys)
        for t in range(ntoys):
            pts = A_grid[:, None, None] * U[None, :, :] - ahat[t]
            q = np.einsum("apj,jk,apk->ap", pts, H, pts).min(axis=1)
            q -= q.min()
            Ahat = A_grid[np.argmin(q)]
            idx = np.where((A_grid > Ahat) & (q >= thr))[0]
            uls[t] = A_grid[idx[0]] if idx.size else np.inf
        med.append(float(np.median(uls)))
        lo.append(float(np.quantile(uls, 0.16)))
        hi.append(float(np.quantile(uls, 0.84)))
    return np.array(med), np.array(lo), np.array(hi)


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
