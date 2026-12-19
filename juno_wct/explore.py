"""EXPLORATORY, POST-UNBLINDING analysis of the JUNO 207.2-day spectrum (amendment v1.3).

Nothing here changes the frozen v1.2 test (juno_wct/official.py, scripts/score_official.py), whose
result is reported separately and first.  This module adds, after unblinding:

* likelihood tiers that differ only in the covariance (the 15 fit parameters and their pulls are
  identical in every tier):
    'stat'        CNP statistical term only
    'stat_b2b'    + background bin-to-bin prescription (no reactor/detector covariance)
    'diag_sys'    + diagonal of the released C_sys (all bin-to-bin correlations discarded)
    'gp_sys'      a SUBSTITUTE reactor fine-structure covariance (1 %, 0.15 MeV correlation length in
                  E_nu, the v1 assumption) in place of C_sys, + bin-to-bin -- what an analysis without
                  the ancillary release would have used.  An ASSUMPTION, not collaboration information.
    'official'    the collaboration's chi^2 (C_sys + bin-to-bin), identical to the frozen v1.2 engine
* region fits for the hypotheses of the v1.3 note (standard; original A in [1, 2] %; Appendix B
  A in [1.50, 1.69] % and the Table B.1 curve A_B(k); unrestricted A >= 0), via the exact quadratic
  profile in (c, s) = (A cos phi, -A sin phi)
* the same with all 15 parameters held at the null best fit ("unprofiled" matched filter)
* a fast linearised toy engine for large null ensembles (validated toy-by-toy against the full
  Gauss-Newton engine by scripts/explore_official.py validate)

The generalised-least-squares likelihood ratio used throughout is the optimally weighted matched
filter: with W = V^-1 and nuisance directions projected out, q(k) = b^T M^-1 b with
b = T^T W r_perp and M = T^T W T - (J^T W T)^T H^-1 (J^T W T).  "Unprofiled" drops the projection.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import cholesky, solve_triangular

from . import official as O

TIERS = ("stat", "stat_b2b", "diag_sys", "gp_sys", "official")

# Appendix B, Table B.1 of the 2025-11-25 release (Zenodo 17715872): calibrated intrinsic amplitude A_g(k)
TABLE_B1_K = np.array([5.0, 10.0, 15.0, 20.0, 25.0])
TABLE_B1_A = np.array([0.01507, 0.01528, 0.01564, 0.01616, 0.01686])


def table_b1_amplitude(k):
    """Linear interpolation of Table B.1 (defined only for 5 <= k <= 25)."""
    return np.interp(np.asarray(k, float), TABLE_B1_K, TABLE_B1_A)


# hypothesis regions: (k_min, k_max, A_min, A_max); A bounds may be the string 'B1' (Table B.1 curve)
REGIONS = {
    "frozen_appendix_b": (5.0, 25.0, 0.0, 0.03),   # = frozen v1.2 statistic T
    "frozen_original": (5.0, 30.0, 0.0, 0.03),     # = frozen v1.2 statistic T30
    "H_orig": (5.0, 30.0, 0.010, 0.020),           # original main text: 1-2 %, k <~ 20-30
    "H_orig_core": (5.0, 20.0, 0.010, 0.020),
    "H_B": (5.0, 25.0, 0.0150, 0.0169),            # Appendix B band (Eq. 61)
    "H_B_curve": (5.0, 25.0, "B1", "B1"),           # Appendix B Table B.1, A fixed to A_g(k)
    "H_free_25": (5.0, 25.0, 0.0, np.inf),
    "H_free_30": (5.0, 30.0, 0.0, np.inf),
    "H_free_60": (5.0, 60.0, 0.0, np.inf),          # broad scan: k_l <~ 30-60 detectability envelope (Eqs. 19-20)
}


def tier_extra(model: O.OfficialModel, p, tier, gp=None):
    """Non-statistical part of the covariance for ``tier`` (n_bins x n_bins)."""
    b2b = np.diag(model.b2b_var(p))
    if tier == "stat":
        return np.zeros((model.nb, model.nb))
    if tier == "stat_b2b":
        return b2b
    if tier == "diag_sys":
        return np.diag(np.diag(model.Csys)) + b2b
    if tier == "gp_sys":
        return (gp if gp is not None else gp_covariance(model, p)) + b2b
    if tier == "official":
        return model.Csys + b2b
    raise ValueError(tier)


def gp_covariance(model: O.OfficialModel, p, sigma=0.01, corr_mev=0.15):
    """Substitute fine-structure covariance of the reactor signal in prompt bins (ASSUMPTION, v1 values):
    multiplicative Gaussian-process fluctuation of the E_nu spectrum, propagated through R."""
    E = model.enu
    a = model.arrival(p) * (1 + p["a_D"])
    idx = np.arange(0, E.size, 10)  # 20 keV coarse grid
    Ec = E[idx]
    Kc = np.exp(-0.5 * ((Ec[:, None] - Ec[None, :]) / corr_mev) ** 2) * sigma**2
    G = np.zeros((model.nb, idx.size))
    for j, i0 in enumerate(idx):
        G[:, j] = model.K[:, i0:i0 + 10] @ a[i0:i0 + 10]
    return G @ Kc @ G.T


class TierFit(O.Fit):
    """official.Fit with the covariance replaced according to ``tier``."""

    def __init__(self, model, D, tier="official", centres=None, amax=0.03, gp=None):
        if tier not in TIERS:
            raise ValueError(tier)
        super().__init__(model, D, centres=centres, amax=amax)
        self.tier, self._gp = tier, gp

    def _V(self, mu, p):
        m = self.m
        return np.diag(m.cnp(self.D, mu)) + tier_extra(m, p, self.tier, self._gp) + 1e-10 * np.eye(m.nb)

    def unprofiled_ghost(self, ks):
        """(a_hat, M) per k with all 15 parameters held at the null best fit (no profiling)."""
        T = self.m.ghost_templates(self.p_hat, ks, self.arr)
        Wr = self.W @ self._r
        out = []
        for Tk in T:
            M = Tk.T @ self.W @ Tk
            out.append((np.linalg.solve(M, Tk.T @ Wr), M))
        return out


# ---------------------------------------------------------------------- vectorised region algebra
_PHI16 = np.linspace(0, 2 * np.pi, 16, endpoint=False)


def pack(ghost):
    """list of (a_hat, M) -> dict of per-k arrays (ac, as_, bc, bs, Mcc, Mcs, Mss, q_unc, A_unc)."""
    ah = np.array([g[0] for g in ghost])
    M = np.array([g[1] for g in ghost])
    return _mk(ah[:, 0], ah[:, 1], M[:, 0, 0], M[:, 0, 1], M[:, 1, 1])


def _mk(ac, as_, Mcc, Mcs, Mss):
    bc = Mcc * ac + Mcs * as_
    bs = Mcs * ac + Mss * as_
    return dict(ac=ac, as_=as_, bc=bc, bs=bs, Mcc=Mcc, Mcs=Mcs, Mss=Mss, q_unc=ac * bc + as_ * bs, A_unc=np.hypot(ac, as_))


def _qphi(g, A, phi):
    """q(A, phi) and its first two phase derivatives (A, phi broadcastable to per-k arrays)."""
    c, s, c2, s2 = np.cos(phi), np.sin(phi), np.cos(2 * phi), np.sin(2 * phi)
    bc, bs = g["bc"], g["bs"]
    h, d, x = (g["Mcc"] + g["Mss"]) / 2, (g["Mcc"] - g["Mss"]) / 2, g["Mcs"]
    q = 2 * A * (bc * c - bs * s) - A**2 * (h + d * c2 - x * s2)
    q1 = 2 * A * (-bc * s - bs * c) - A**2 * (-2 * d * s2 - 2 * x * c2)
    q2 = 2 * A * (-bc * c + bs * s) - A**2 * (-4 * d * c2 + 4 * x * s2)
    return q, q1, q2


def circle_q(g, A, newton=3):
    """max over phase of q(A, phi) = 2A u.b - A^2 u^T M u, u = (cos phi, -sin phi); A scalar or per-k.
    Newton refinement started from every point of a 16-point phase grid (all local maxima found)."""
    A = np.broadcast_to(np.asarray(A, float), g["bc"].shape)[:, None]
    gb = {k: g[k][:, None] for k in ("bc", "bs", "Mcc", "Mss", "Mcs")}
    phi = np.broadcast_to(_PHI16, (A.shape[0], _PHI16.size))
    for _ in range(newton):
        _, q1, q2 = _qphi(gb, A, phi)
        step = np.where(q2 < 0, -q1 / np.where(q2 < 0, q2, -1.0), np.sign(q1) * 0.05)
        phi = phi + np.clip(step, -0.15, 0.15)
    q = _qphi(gb, A, phi)[0]
    j = q.argmax(axis=1)
    r = np.arange(q.shape[0])
    return q[r, j], phi[r, j] % (2 * np.pi)


def _circle_cached(g, A, cache):
    if cache is None:
        return circle_q(g, A)
    key = np.asarray(A, float).tobytes()
    if key not in cache:
        cache[key] = circle_q(g, A)
    return cache[key]


def region_q(g, ks, region, cache=None):
    """Best q (Dchi2 improvement over the standard fit) inside a region; returns dict(q, k, A, phi, i).
    ``cache`` (a dict, one per g) shares the phase maximisation between regions with equal radii."""
    kmin, kmax, amin, amax = REGIONS[region] if isinstance(region, str) else region
    ks = np.asarray(ks, float)
    if isinstance(amin, str):
        amin = amax = table_b1_amplitude(ks)
    amin = np.broadcast_to(np.asarray(amin, float), ks.shape)
    amax = np.broadcast_to(np.asarray(amax, float), ks.shape)
    Au, qu = g["A_unc"], g["q_unc"]
    phi_u = np.arctan2(-g["as_"], g["ac"]) % (2 * np.pi)
    q, A, phi = qu.copy(), Au.copy(), phi_u.copy()
    lo = Au < amin
    if lo.any():
        ql, pl = _circle_cached(g, amin, cache)
        q, A, phi = np.where(lo, ql, q), np.where(lo, amin, A), np.where(lo, pl, phi)
    hi = Au > amax
    if hi.any():
        qh, ph = _circle_cached(g, np.where(np.isfinite(amax), amax, 0.0), cache)
        q, A, phi = np.where(hi, qh, q), np.where(hi, amax, A), np.where(hi, ph, phi)
    mask = (ks >= kmin - 1e-9) & (ks <= kmax + 1e-9)
    qm = np.where(mask, q, -np.inf)
    i = int(np.argmax(qm))
    return dict(q=float(q[i]), k=float(ks[i]), A=float(A[i]), phi=float(phi[i]), i=i,
                A_unconstrained=float(Au[i]), q_unconstrained=float(qu[i]))


def region_q_fast(g, ks, region, cache=None):
    """As region_q but returns only the best q (used inside toy loops)."""
    return region_q(g, ks, region, cache)["q"]


def profile_delta(g, A):
    """Profile Dchi2(A) relative to the unconstrained minimum (phase and nuisances profiled), per k."""
    return g["q_unc"] - circle_q(g, A)[0]


def upper_limit(g, thr=2.71, iters=50):
    """One-sided limit: A above A_unc where the profile Dchi2 reaches thr, per k (bisection)."""
    Au = g["A_unc"]
    tr = (g["Mcc"] + g["Mss"]) / 2
    lam_min = tr - np.sqrt(((g["Mcc"] - g["Mss"]) / 2) ** 2 + g["Mcs"] ** 2)
    lo, hi = Au.copy(), Au + 1.05 * np.sqrt(thr / lam_min) + 1e-6
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        above = profile_delta(g, mid) > thr
        hi, lo = np.where(above, mid, hi), np.where(above, lo, mid)
    return hi


def interval(g, thr, iters=50):
    """Profile-likelihood interval [lo, hi] in A per k (lo = 0 when Dchi2(0) <= thr)."""
    up = upper_limit(g, thr, iters)
    Au = g["A_unc"]
    lo_b, hi_b = np.zeros_like(Au), Au.copy()
    zero_ok = g["q_unc"] <= thr
    for _ in range(iters):
        mid = 0.5 * (lo_b + hi_b)
        above = profile_delta(g, mid) > thr
        lo_b, hi_b = np.where(above, mid, lo_b), np.where(above, hi_b, mid)
    return np.where(zero_ok, 0.0, hi_b), up


def fisher_sigma(g):
    """sqrt(trace(M^-1)/2): average 1-sigma Fisher uncertainty on (c, s)."""
    det = g["Mcc"] * g["Mss"] - g["Mcs"] ** 2
    return np.sqrt((g["Mcc"] + g["Mss"]) / det / 2)


# ---------------------------------------------------------------------- toy generation
class ToyGen:
    """Synthetic spectra for the 'global_obs' ensemble with an arbitrary non-statistical covariance.

    With cov_extra = C_sys + diag(sigma_b2b^2) the distribution equals official.toy(ensemble='global_obs').
    Never experimental."""

    def __init__(self, model, truth, cov_extra):
        self.m, self.truth = model, dict(truth)
        self.mu = model.expected(truth)
        w, U = np.linalg.eigh(cov_extra)
        self.L = U * np.sqrt(np.clip(w, 0, None))[None, :]
        self._cache = {}

    def draw(self, rng, ghost=None):
        m, t = self.m, self.truth
        centres = {}
        for n in m.names:
            mu0, s = m.prior[n]
            if s is not None:
                centres[n] = t[n] + s * rng.standard_normal()
        for j, (m0, s) in enumerate(m.dm31_pulls):
            centres[f"dm31_pull{j}"] = t["dm2_31"] + s * rng.standard_normal()
        if ghost is None:
            mu = self.mu
        else:
            key = tuple(ghost)
            if key not in self._cache:
                self._cache[key] = m.expected(t, ghost)
            mu = self._cache[key]
        lam = np.clip(mu + self.L @ rng.standard_normal(self.L.shape[1]), 0.0, None)
        return rng.poisson(lam).astype(float), centres


# ---------------------------------------------------------------------- fast toy engine
class FastNull:
    """Linearised toy engine around a fixed truth.

    Jacobian and ghost templates are computed once at the truth.  For each toy the null fit is the
    GLS solution of the linear model with V = CNP(D_toy, mu) + extra (two re-weighting passes), and
    the ghost profile is exact in the same linear model.
    """

    def __init__(self, model, truth, ks, tier="official", gp=None):
        self.m, self.truth, self.ks = model, dict(truth), np.asarray(ks, float)
        f = TierFit(model, model.expected(truth), tier=tier, gp=gp)
        self.sc = f.sc
        self.P = f.P * np.outer(f.sc, f.sc)
        self.mu0 = model.expected(truth)
        a = model.arrival(truth)
        self.J = model.jacobian(truth, a) * f.sc[None, :]
        T = model.ghost_templates(truth, self.ks, a)  # (nk, nb, 2)
        self.T = np.concatenate([T[:, :, 0].T, T[:, :, 1].T], axis=1)  # (nb, 2nk)
        self.nk = self.ks.size
        self.extra = tier_extra(model, truth, tier, gp)
        self.th0 = model.vec(truth) / f.sc

    def ghost(self, D, centres, unprofiled=False):
        """Per-k packed profile dicts; with unprofiled=True returns (profiled, unprofiled)."""
        m = self.m
        _, b = m.penalty_quadratic(centres)
        Pg = b * self.sc  # P_scaled @ centre_scaled
        mu = self.mu0
        for _ in range(2):
            V = np.diag(m.cnp(D, mu)) + self.extra + 1e-10 * np.eye(m.nb)
            L = cholesky(V, lower=True, check_finite=False)
            Jw = solve_triangular(L, self.J, lower=True, check_finite=False)
            rw = solve_triangular(L, D - self.mu0, lower=True, check_finite=False)
            H = Jw.T @ Jw + self.P
            g = Jw.T @ rw - (self.P @ self.th0 - Pg)
            beta = np.linalg.solve(H, g)
            mu = self.mu0 + self.J @ beta
        Tw = solve_triangular(L, self.T, lower=True, check_finite=False)
        r_perp = rw - Jw @ beta
        bvec = Tw.T @ r_perp
        JT = Jw.T @ Tw
        HinvJT = np.linalg.solve(H, JT)
        nk = self.nk
        ci, si = np.arange(nk), nk + np.arange(nk)
        TT_cc = np.einsum("ij,ij->j", Tw[:, ci], Tw[:, ci])
        TT_ss = np.einsum("ij,ij->j", Tw[:, si], Tw[:, si])
        TT_cs = np.einsum("ij,ij->j", Tw[:, ci], Tw[:, si])
        Mcc = TT_cc - np.einsum("ij,ij->j", JT[:, ci], HinvJT[:, ci])
        Mss = TT_ss - np.einsum("ij,ij->j", JT[:, si], HinvJT[:, si])
        Mcs = TT_cs - np.einsum("ij,ij->j", JT[:, ci], HinvJT[:, si])
        bc, bs = bvec[ci], bvec[si]

        def solve(cc, cs, ss):
            det = cc * ss - cs**2
            return _mk((ss * bc - cs * bs) / det, (cc * bs - cs * bc) / det, cc, cs, ss)
        prof = solve(Mcc, Mcs, Mss)
        if not unprofiled:
            return prof
        return prof, solve(TT_cc, TT_cs, TT_ss)

    def stats(self, D, centres, regions=REGIONS):
        g = self.ghost(D, centres)
        cache = {}
        return {r: region_q_fast(g, self.ks, r, cache) for r in regions}
