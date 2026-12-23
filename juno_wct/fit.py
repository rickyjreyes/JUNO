"""Binned Poisson profile-likelihood engine for the ghost-mode search.

Test statistic
--------------
D(z) = 2 Σ_i [μ_i − n_i + n_i ln(n_i/μ_i)]  +  Σ_{constrained j} (z_j − g_j)²

(Baker–Cousins Poisson deviance plus unit-Gaussian penalties; every nuisance is
expressed in units of its prior width, so the penalty centres g are the global
observables).  The ghost mode adds  μ → μ + c·T_c(k) + s·T_s(k) with
c = A cos φ, s = −A sin φ, i.e. a multiplicative modulation
1 + A cos(k ln(E/E0) + φ) of the true-energy signal before detector folding.

Null fit: full non-linear Fisher-scoring / Levenberg–Marquardt minimisation over all
nuisances (oscillation parameters, normalisation, energy scale and non-linearity,
resolution, background rates, reactor fine-structure modes).

Scan: for each k, the alternative is profiled with all nuisances linearised around the
null best fit (Jacobian evaluated there) and the Poisson deviance minimised exactly in
that linear model by iterated Fisher scoring.  The amplitude constraint A ≤ A_max is
imposed exactly on the profiled 2×2 quadratic form and the boundary solution is
re-optimised.  ``full_fit_at_k`` performs a completely non-linear refit and is used as
an independent numerical cross-check in the tests.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .forward import PARAMS, ForwardModel

NAMES = list(PARAMS)
NOM = np.array([PARAMS[n][0] for n in NAMES])
SCALE = np.array([PARAMS[n][1] for n in NAMES])
CONSTRAINED = np.array([PARAMS[n][2] is not None for n in NAMES])


def deviance(n, mu):
    mu = np.clip(mu, 1e-12, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(n > 0, n * np.log(n / mu), 0.0)
    return float(2.0 * np.sum(mu - n + t))


def to_params(u):
    return dict(zip(NAMES, NOM + SCALE * np.asarray(u)))


@dataclass
class NullFit:
    z: np.ndarray  # [u (12), eta (K)]
    mu: np.ndarray
    D: float
    J: np.ndarray  # dμ/dz at z
    converged: bool
    iterations: int


class Fitter:
    def __init__(self, model: ForwardModel, observed, global_obs=None, amax=0.03):
        self.m = model
        self.names = model.names
        self.nu = len(self.names)
        self.n = np.asarray(observed, float)
        if self.n.shape != model.reco_centres.shape:
            raise ValueError("observed spectrum does not match the model binning")
        if np.any(self.n < 0) or not np.all(np.isfinite(self.n)):
            raise ValueError("observed counts must be finite and non-negative")
        self.K = model._shape_templates_true.shape[1]
        self.dim = self.nu + self.K
        self.pen_mask = np.concatenate([model.constrained, np.ones(self.K, bool)])
        self.g = np.zeros(self.dim) if global_obs is None else np.asarray(global_obs, float)
        self.P = np.diag(self.pen_mask.astype(float))
        self.amax = amax

    # ------------------------------------------------------------------ model
    def mu(self, z, k=None, a=None):
        p = self.m.to_params(z[: self.nu])
        out = self.m.expected(p)
        if self.K:
            out = out + self.m.shape_templates(p) @ z[self.nu:]
        if k is not None and a is not None:
            out = out + self.m.ghost_templates(p, k) @ a
        return out

    def penalty(self, z):
        d = (z - self.g)[self.pen_mask]
        return float(d @ d)

    def objective(self, z, k=None, a=None):
        return deviance(self.n, self.mu(z, k, a)) + self.penalty(z)

    def jacobian(self, z, mu0=None, h=0.05):
        mu0 = self.mu(z) if mu0 is None else mu0
        nu = self.nu
        J = np.empty((self.n.size, self.dim))
        for j in range(nu):
            zz = z.copy()
            zz[j] += h
            J[:, j] = (self.mu(zz) - mu0) / h
        if self.K:
            J[:, nu:] = self.m.shape_templates(self.m.to_params(z[:nu]))
        return J

    # ------------------------------------------------------------------ null fit
    def fit_null(self, z0=None, max_iter=30, tol=1e-6):
        z = np.zeros(self.dim) if z0 is None else np.asarray(z0, float).copy()
        mu = self.mu(z)
        D = deviance(self.n, mu) + self.penalty(z)
        lam = 1e-3
        converged = False
        it = 0
        for it in range(1, max_iter + 1):
            J = self.jacobian(z, mu)
            w = 1.0 / np.clip(mu, 1e-9, None)
            H = 2.0 * (J.T * w) @ J + 2.0 * self.P
            g = 2.0 * J.T @ (1.0 - self.n / np.clip(mu, 1e-9, None)) + 2.0 * self.P @ (z - self.g)
            accepted = False
            for _ in range(12):
                step = np.linalg.solve(H + lam * np.diag(np.diag(H)), -g)
                zn = z + step
                mun = self.mu(zn)
                if np.any(mun <= 0):
                    lam *= 10
                    continue
                Dn = deviance(self.n, mun) + self.penalty(zn)
                if Dn <= D + 1e-10:
                    accepted = True
                    break
                lam *= 10
            if not accepted:
                converged = abs(g @ np.linalg.solve(H, g)) < 1e-3  # Newton decrement
                break
            dD = D - Dn
            z, mu, D = zn, mun, Dn
            lam = max(lam / 10, 1e-7)
            if dD < tol and np.max(np.abs(step)) < 1e-3:
                converged = True
                break
        J = self.jacobian(z, mu)
        return NullFit(z=z, mu=mu, D=D, J=J, converged=converged, iterations=it)

    # ------------------------------------------------------------------ linearised alternative
    def _linear_solve(self, nf: NullFit, T, a_fixed=None, iters=8):
        """Minimise D(μ0 + Jδ + T a) + penalty(z0+δ) by Fisher scoring.

        Returns (D, delta, a, H) where H is the final Fisher Hessian in (δ, a)."""
        J, mu0 = nf.J, nf.mu
        nz = self.dim
        X = J if a_fixed is not None else np.hstack([J, T])
        Pfull = np.zeros((X.shape[1], X.shape[1]))
        Pfull[:nz, :nz] = self.P
        beta = np.zeros(X.shape[1])
        off = mu0 + (T @ a_fixed if a_fixed is not None else 0.0)
        gc = np.zeros(X.shape[1])
        gc[:nz] = self.g - nf.z
        H = None
        for _ in range(iters):
            mu = np.clip(off + X @ beta, 1e-9, None)
            w = 1.0 / mu
            H = 2.0 * (X.T * w) @ X + 2.0 * Pfull
            grad = 2.0 * X.T @ (1.0 - self.n / mu) + 2.0 * Pfull @ (beta - gc)
            step = np.linalg.solve(H, -grad)
            # backtracking to keep μ positive and decrease the objective
            f0 = deviance(self.n, mu) + (beta - gc)[: nz][self.pen_mask] @ (beta - gc)[: nz][self.pen_mask]
            t = 1.0
            for _ in range(20):
                bn = beta + t * step
                mun = off + X @ bn
                if np.all(mun > 0):
                    fn = deviance(self.n, mun) + (bn - gc)[: nz][self.pen_mask] @ (bn - gc)[: nz][self.pen_mask]
                    if fn <= f0 + 1e-12:
                        break
                t *= 0.5
            beta = bn
            if np.max(np.abs(t * step)) < 1e-8:
                break
        mu = np.clip(off + X @ beta, 1e-12, None)
        d = (beta - gc)[:nz][self.pen_mask]
        Dv = deviance(self.n, mu) + float(d @ d)
        if a_fixed is not None:
            return Dv, beta, np.asarray(a_fixed, float), H
        return Dv, beta[:nz], beta[nz:], H

    @staticmethod
    def _profiled_ab(H, nz):
        Hdd, Hda, Haa = H[:nz, :nz], H[:nz, nz:], H[nz:, nz:]
        return Haa - Hda.T @ np.linalg.solve(Hdd, Hda)  # Hessian of D in (c, s)

    def fit_k(self, nf: NullFit, k, amax=None):
        """Profiled best fit at fixed k with 0 ≤ A ≤ amax.  Returns dict."""
        amax = self.amax if amax is None else amax
        T = self.m.ghost_templates(self.m.to_params(nf.z[: self.nu]), k)
        D, delta, a, H = self._linear_solve(nf, T)
        D_unc = D
        M = self._profiled_ab(H, self.dim)
        A_unc = float(np.hypot(*a))
        if A_unc > amax:
            phis = np.linspace(0, 2 * np.pi, 2048, endpoint=False)
            cand = amax * np.column_stack([np.cos(phis), -np.sin(phis)])
            dlt = cand - a
            q = 0.5 * np.einsum("ij,jk,ik->i", dlt, M, dlt)
            a_b = cand[np.argmin(q)]
            D, _, a, _ = self._linear_solve(nf, T, a_fixed=a_b)
        A = float(np.hypot(*a))
        phi = float(np.arctan2(-a[1], a[0]) % (2 * np.pi))
        cov = np.linalg.inv(M / 2.0)  # Fisher covariance of (c, s)
        return dict(k=float(k), q=max(nf.D - D, 0.0), D=D, A=A, phi=phi, c=float(a[0]), s=float(a[1]),
                    A_unconstrained=A_unc, q_unconstrained=max(nf.D - D_unc, 0.0), cov_cs=cov.tolist(), at_boundary=A_unc > amax)

    def scan(self, nf: NullFit, kgrid, amax=None):
        return [self.fit_k(nf, k, amax) for k in kgrid]

    def profile_amplitude(self, nf: NullFit, k, A_grid, nphi=720):
        """q(A) − q_min at fixed k, profiled over φ and all nuisances (A ≥ 0)."""
        T = self.m.ghost_templates(self.m.to_params(nf.z[: self.nu]), k)
        D_free, _, a_hat, H = self._linear_solve(nf, T)
        M = self._profiled_ab(H, self.dim)
        phis = np.linspace(0, 2 * np.pi, nphi, endpoint=False)
        dirs = np.column_stack([np.cos(phis), -np.sin(phis)])
        out = []
        for A in A_grid:
            if A == 0:
                Dv = nf.D
            else:
                cand = A * dirs
                dlt = cand - a_hat
                qq = 0.5 * np.einsum("ij,jk,ik->i", dlt, M, dlt)
                Dv, _, _, _ = self._linear_solve(nf, T, a_fixed=cand[np.argmin(qq)])
            out.append(Dv)
        out = np.array(out)
        Dmin = min(D_free, out.min()) if np.hypot(*a_hat) <= max(A_grid) else out.min()
        return np.asarray(A_grid, float), out - Dmin

    # ------------------------------------------------------------------ full non-linear cross-check
    def full_fit_at_k(self, k, z0, a0, max_iter=40):
        """Non-linear minimisation over (z, a) at fixed k without linearisation."""
        z = np.concatenate([np.asarray(z0, float), np.asarray(a0, float)])
        nz = self.dim

        def f(zz):
            mu = self.mu(zz[:nz], k, zz[nz:])
            if np.any(mu <= 0):
                return np.inf, mu
            return deviance(self.n, mu) + self.penalty(zz[:nz]), mu

        D, mu = f(z)
        lam = 1e-3
        for _ in range(max_iter):
            J = np.empty((self.n.size, nz + 2))
            J[:, :nz] = self.jacobian(z[:nz], self.mu(z[:nz]))
            J[:, nz:] = self.m.ghost_templates(self.m.to_params(z[: self.nu]), k)
            # ghost contribution to nuisance derivatives (second order) is included
            # numerically for the 12 physics parameters:
            for j in range(self.nu):
                zz = z.copy()
                zz[j] += 0.05
                J[:, j] = (self.mu(zz[:nz], k, zz[nz:]) - mu) / 0.05
            w = 1.0 / np.clip(mu, 1e-9, None)
            Pf = np.zeros((nz + 2, nz + 2))
            Pf[:nz, :nz] = self.P
            gc = np.concatenate([self.g, [0, 0]])
            H = 2.0 * (J.T * w) @ J + 2.0 * Pf
            g = 2.0 * J.T @ (1.0 - self.n / np.clip(mu, 1e-9, None)) + 2.0 * Pf @ (z - gc)
            ok = False
            for _ in range(12):
                st = np.linalg.solve(H + lam * np.diag(np.diag(H)), -g)
                Dn, mun = f(z + st)
                if Dn <= D + 1e-10:
                    ok = True
                    break
                lam *= 10
            if not ok:
                break
            dD = D - Dn
            z, D, mu = z + st, Dn, mun
            lam = max(lam / 10, 1e-7)
            if dD < 1e-7 and np.max(np.abs(st)) < 1e-4:
                break
        return D, z


def toy_counts(model: ForwardModel, rng, ghost=None, nuisance_truth="prior", free_truth=None):
    """Generate one SYNTHETIC Poisson spectrum.

    Constrained nuisances are drawn from their priors (hybrid frequentist toys) and the
    penalty centres stay at zero; free oscillation parameters are fixed at the truth
    (the model nominal, or ``free_truth`` = {name: value}, e.g. the null best fit)."""
    K = model._shape_templates_true.shape[1]
    u = np.zeros(len(model.names))
    eta = np.zeros(K)
    if nuisance_truth == "prior":
        u[model.constrained] = rng.standard_normal(model.constrained.sum())
        eta = rng.standard_normal(K)
    p = model.to_params(u)
    if free_truth:
        for key, val in free_truth.items():
            if model.params[key][2] is not None:
                raise ValueError(f"{key} is constrained; only free parameters can be fixed")
            p[key] = val
    # Truncated priors: rate normalisations cannot be negative in the simulated truth.
    for key in p:
        if key == "norm" or key.startswith("b_"):
            p[key] = max(p[key], 0.0)
    S = model.signal_cells(p, ghost)
    if K:
        S = S * (1.0 + model._shape_templates_true @ eta)
    mu = model.response(p) @ S + model.background(p)
    return rng.poisson(np.clip(mu, 0.0, None)).astype(float)


def asimov_counts(model: ForwardModel, ghost=None):
    """Noise-free SYNTHETIC expectation at nominal nuisances."""
    return model.expected(model.nominal(), ghost)
