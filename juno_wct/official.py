"""OFFICIAL JUNO 207.2-day release (arXiv:2609.37895v2 ancillary files): model and chi^2.

SOURCE STATUS
-------------
Input class OFFICIAL (amendment v1.2).  The JUNO Collaboration attached a numerical release to
the 2026-12-16 revision of arXiv:2609.37895 (supplementary_material.tar.gz, SHA-256 registered
below).  The archive has no redistribution licence and is not committed; scripts/fetch_official.py
downloads it, checks the hash and extracts the five fit-input tables, config.yaml and the note.

This module is an INDEPENDENT implementation of the prediction and test statistic described in
the collaboration's supplementary-material note (Eqs. 1-13).  It does not import the
collaboration's fitter.  The survival probability is the exact constant-density three-flavour
result (numerical diagonalisation, as juno_wct.oscillation.pee_matter), not the
Khan-Nunokawa-Parke approximation used by the collaboration's fitter; the difference is checked by
reproducing the released best-fit signal column (tests/test_official.py).

Blinding
--------
``load()`` never reads the ``Nobs``/``Nobserr`` columns of prompt_energy_spectrum.csv.  Only
``observed_counts()`` does, and only scripts/score_official.py calls it, after the v1.2 freeze
record verifies.

Ghost mode
----------
Phi_c(E_nu) -> Phi_c(E_nu) [1 + c cos(k ln(E/1 MeV)) + s sin(k ln(E/1 MeV))], c = A cos(phi),
s = -A sin(phi), applied to every core before the response matrix.  E is the deposited energy
E_nu - 0.782 MeV (primary convention of protocol v1) or E_nu (registered robustness variant).
"""
from __future__ import annotations

import os

import numpy as np

from . import reactor
from .oscillation import A_MATTER_COEFF, K_OSC, pmns_real
from .protocol import ROOT, sha256_file

DIR = os.path.join(ROOT, "data", "official", "juno207d_v2")
TITLE = "Measurement of Neutrino Oscillation Parameters at JUNO and Indication of the Neutrino Mass Ordering"
TARBALL_URL = "https://arxiv.org/src/2609.37895v2/anc/supplementary_material.tar.gz"
TARBALL_SHA256 = "c66f2f47aad95ee2ff4dd70aac58becfcee4f4ad86cad60b552a3beeddeed9a9"
LIVE_DAYS = 207.2186
N_CANDIDATES_PUBLISHED = 8294

F_PROMPT = "prompt_energy_spectrum.csv"
F_OTHER = "other_background_spectra.csv"
F_CORE = "expected_nu_spectrum_per_core.csv"
F_KERNEL = "combined_response_matrix.csv"
F_COV = "systematics_covariance_matrix.csv"
EXTRACT = tuple(f"data_juno207day/{f}" for f in (F_PROMPT, F_OTHER, F_CORE, F_KERNEL, F_COV)) + (
    "config.yaml", "juno_supplementary_material_note.pdf")
# SHA-256 of the extracted files (registered in amendment v1.2; checked by fetch_official.py and load()).
FILE_SHA256 = {
    F_PROMPT: "a63355057bd1ceed2f92cef1b1d39197d8a397c89168a0fee8af66666ed16302",
    F_OTHER: "293ec0c34273987063765b179f9d6290ddca57cfeaa92b6a633ae3f338e36037",
    F_CORE: "be848a29de77c27b7971b34870ef2448d72286bf283efec3e8d9fa7338425fdd",
    F_KERNEL: "d5d3e6e7578542a6e74dc3de24e63a7f5963a0799bc31e38f5990a1094342894",
    F_COV: "a9b4d83760e51e5210143c169cb3945bce1618b39dd7cd5fa4745777c819bd98",
    "config.yaml": "5fafc3c7e0b0b65a6fcf7e5e45f82c8e6cf3f08560f7f9ea3e1cb27f900ea900",
    "juno_supplementary_material_note.pdf": "e23d48852b110dfa70100018fb16074dd7954fe0a3576b0c860802a469fd27aa",
}

# ---------------------------------------------------------------- note, Tables 1, 2, 3, 5
BKG_NAMES = ("Acc", "Fn", "DoubleN", "Li9", "AlphaN", "GeoNu", "WorldRea", "Atm", "Bi214")
BKG_PREFIT = np.array([0.0700, 0.0200, 0.1000, 1.0500, 0.0466, 1.2952, 0.9177, 0.0888, 0.4200])
BKG_POSTFIT = np.array([0.0700, 0.0235, 0.1292, 1.4142, 0.0473, 2.1235, 0.9170, 0.1076, 0.5687])
BKG_SIGMA = (0.04286, 1.0, 1.0, 0.25714, 0.5, None, 0.1, 0.5, 0.738)  # None = free (geo-neutrinos)
B2B_R = np.array([0.0532, 0.6, 0.5, 0.2, 0.5, 0.05, 0.05, 0.0, 0.05])
B2B_WREF = (0.1, 0.1, 0.1, 0.1, None, None, None, None, 0.1)
B2B_SKIP = ("Atm",)
# which released column holds each component: (file, column index)
_PROMPT_COLS = ("Ec", "Ewid", "Nobs", "Nobserr", "Npred_best_fit", "Npred_unosc", "Npred_signal",
                "Npred_9Li8He", "Npred_Geonu", "Npred_WorldRea", "Npred_Bipo", "Npred_OtherBkg")
_OTHER_COLS = ("Ec", "Ewid", "N_alphaN", "N_fastN", "N_doubleN", "N_atmNu", "N_acc")
BKG_COLUMN = {"Acc": ("other", "N_acc"), "Fn": ("other", "N_fastN"), "DoubleN": ("other", "N_doubleN"),
              "Li9": ("prompt", "Npred_9Li8He"), "AlphaN": ("other", "N_alphaN"), "GeoNu": ("prompt", "Npred_Geonu"),
              "WorldRea": ("prompt", "Npred_WorldRea"), "Atm": ("other", "N_atmNu"), "Bi214": ("prompt", "Npred_Bipo")}
SIN2TH13 = (0.02170, 0.00063)
DM2_31_PULLS = {"DYB": {"NO": (2.5413e-3, 6.0e-5), "IO": (-2.4957e-3, 6.0e-5)},
                "LBL": {"NO": (2.517e-3, 2.65e-5), "IO": (-2.408e-3, 2.75e-5)}}
OSC_SETS = {"DYB": ("DYB",), "DYB+LBL": ("DYB", "LBL"), "none": ()}
SIGMA_RHO = 0.061224
SIGMA_D = 0.014
RHO0 = 2.45
ALPHA_D_RELEASED = 8.1012575581e-04
RELEASED_POINT = {"NO": dict(dm2_31=2.5090e-3, sin2_th12=0.3036, dm2_21=7.388e-5, sin2_th13=0.0217),
                  "IO": dict(dm2_31=-2.4824e-3, sin2_th12=0.3036, dm2_21=7.388e-5, sin2_th13=0.0217)}

OSC = ("dm2_31", "sin2_th12", "dm2_21", "sin2_th13", "a_rho")
NAMES = OSC + ("a_D",) + tuple(f"a_{b}" for b in BKG_NAMES)
STEP = dict(dm2_31=2e-6, sin2_th12=2e-3, dm2_21=2e-7, sin2_th13=2e-4, a_rho=0.02)


class BlindingError(RuntimeError):
    pass


def available(directory=DIR):
    return all(os.path.exists(os.path.join(directory, os.path.basename(f))) for f in EXTRACT)


def verify_hashes(directory=DIR):
    bad = []
    for name, h in FILE_SHA256.items():
        p = os.path.join(directory, name)
        if h is not None and (not os.path.exists(p) or sha256_file(p) != h):
            bad.append(name)
    return bad


def _prompt_model_columns(directory):
    keep = [i for i, c in enumerate(_PROMPT_COLS) if c not in ("Nobs", "Nobserr")]
    t = np.loadtxt(os.path.join(directory, F_PROMPT), delimiter=",", comments="#", usecols=keep, ndmin=2)
    return {_PROMPT_COLS[i]: t[:, j] for j, i in enumerate(keep)}


def _per_core(directory):
    import re
    rx = re.compile(r"core\s+(\d+)\s*=\s*(\S+)\s+L\s*=\s*([0-9.]+)\s*km")
    cores = []
    with open(os.path.join(directory, F_CORE), encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            m = rx.search(line)
            if m:
                cores.append((int(m.group(1)), m.group(2), float(m.group(3))))
    cores.sort()
    t = np.loadtxt(os.path.join(directory, F_CORE), delimiter=",", comments="#", usecols=(1, 2))
    n = len(cores)
    t = t.reshape(n, -1, 2)
    enu = t[0, :, 0]
    if not all(np.allclose(t[i, :, 0], enu, atol=1e-9) for i in range(n)):
        raise ValueError("per-core E_nu grids differ")
    names = []
    with open(os.path.join(directory, F_CORE), encoding="utf-8") as fh:  # block order check
        seen = []
        for line in fh:
            if line.startswith("#"):
                continue
            nm = line.split(",", 1)[0].strip()
            if not seen or seen[-1] != nm:
                seen.append(nm)
        names = seen
    if names != [c[1] for c in cores]:
        raise ValueError(f"core block order {names} differs from the header list")
    return enu, np.array([c[2] for c in cores]), t[:, :, 1], names


def load(directory=DIR, check_hashes=True):
    """Model inputs (never the observed counts)."""
    if not available(directory):
        raise FileNotFoundError(f"official release not present in {directory}: run scripts/fetch_official.py")
    if check_hashes:
        bad = verify_hashes(directory)
        if bad:
            raise ValueError(f"official files differ from the registered SHA-256: {bad}")
    pr = _prompt_model_columns(directory)
    ot = np.loadtxt(os.path.join(directory, F_OTHER), delimiter=",", comments="#", ndmin=2)
    ot = {c: ot[:, i] for i, c in enumerate(_OTHER_COLS)}
    enu, L_km, flux, core_names = _per_core(directory)
    K = np.loadtxt(os.path.join(directory, F_KERNEL), delimiter=",", comments="#", ndmin=2)
    C = np.loadtxt(os.path.join(directory, F_COV), delimiter=",", comments="#", ndmin=2)
    bkg_post = np.vstack([(pr if BKG_COLUMN[b][0] == "prompt" else ot)[BKG_COLUMN[b][1]] for b in BKG_NAMES])
    edges = np.r_[pr["Ec"][0] - pr["Ewid"][0] / 2, pr["Ec"] + pr["Ewid"] / 2]
    return dict(Ec=pr["Ec"], Ewid=pr["Ewid"], edges=edges, enu=enu, L_m=L_km * 1e3, core_names=core_names,
                flux=flux, K=K, Csys=0.5 * (C + C.T), bkg_post=bkg_post, released=pr, other=ot)


def observed_counts(directory=DIR, _caller_ok=False):
    """UNBLINDING: the released Nobs column.  Only scripts/score_official.py may call this."""
    if not _caller_ok:
        raise BlindingError("observed counts are read only by scripts/score_official.py after the v1.2 freeze verifies")
    bad = verify_hashes(directory)
    if bad:
        raise ValueError(f"official files differ from the registered SHA-256: {bad}")
    t = np.loadtxt(os.path.join(directory, F_PROMPT), delimiter=",", comments="#", usecols=(2,), ndmin=1)
    if not np.allclose(t, np.round(t)) or t.min() < 0:
        raise ValueError("Nobs must be non-negative integers")
    if int(round(t.sum())) != N_CANDIDATES_PUBLISHED:
        raise ValueError(f"Nobs sums to {t.sum()}, not the published {N_CANDIDATES_PUBLISHED}")
    return np.round(t)


def pee_cores(E, L_m, sin2_th12, sin2_th13, dm2_21, dm2_31, density=RHO0, ye=0.5):
    """Exact constant-density antineutrino P_ee for all baselines at once: shape (n_L, n_E)."""
    E = np.asarray(E, float)
    U = pmns_real(sin2_th12, sin2_th13)
    M0 = U @ np.diag([0.0, dm2_21, dm2_31]) @ U.T
    A = -A_MATTER_COEFF * ye * density * (E * 1e-3)
    M = np.broadcast_to(M0, (E.size, 3, 3)).copy()
    M[:, 0, 0] += A
    w, V = np.linalg.eigh(M)
    v2 = V[:, 0, :] ** 2  # (n_E, 3)
    out = np.empty((len(L_m), E.size))
    for i, L in enumerate(L_m):
        ph = 2.0 * K_OSC * w * L / E[:, None]
        amp = (v2 * np.exp(-1j * ph)).sum(axis=1)
        out[i] = np.abs(amp) ** 2
    return out


class OfficialModel:
    """Prediction mu(theta, alpha) of the note's Eq. (1)-(9), plus the ghost mode."""

    def __init__(self, inputs=None, mo="NO", osc_set="DYB", convention="deposited", directory=DIR, check_hashes=True):
        self.inp = load(directory, check_hashes) if inputs is None else inputs
        self.mo, self.osc_set, self.convention = mo, osc_set, convention
        i = self.inp
        self.nb = i["Ec"].size
        self.K = i["K"]
        self.flux = i["flux"]
        self.enu = i["enu"]
        self.L = i["L_m"]
        self.Csys = i["Csys"]
        self.bkg_unit = i["bkg_post"] * (BKG_PREFIT / BKG_POSTFIT)[:, None]
        self._b2b_coef = np.zeros((len(BKG_NAMES), self.nb))
        for k, b in enumerate(BKG_NAMES):
            if b in B2B_SKIP:
                continue
            self._b2b_coef[k] = B2B_R[k] ** 2 * ((B2B_WREF[k] / i["Ewid"]) if B2B_WREF[k] else 1.0)
        Eg = self.enu - reactor.PROMPT_OFFSET if convention == "deposited" else self.enu
        if convention not in ("deposited", "neutrino"):
            raise ValueError("convention must be 'deposited' or 'neutrino'")
        self.lnE = np.log(Eg)
        # parameters: prior centre, sigma (None = free)
        self.names = list(NAMES)
        pri = {n: (None, None) for n in NAMES}
        pulls = [DM2_31_PULLS[s][mo] for s in OSC_SETS[osc_set]]
        self.dm31_pulls = pulls
        pri["sin2_th13"] = SIN2TH13
        pri["a_rho"] = (0.0, SIGMA_RHO)
        pri["a_D"] = (0.0, SIGMA_D)
        for b, s in zip(BKG_NAMES, BKG_SIGMA):
            pri[f"a_{b}"] = (0.0, s) if s is not None else (None, None)
        self.prior = pri

    # ---------------------------------------------------------------- points
    def released_point(self):
        p = dict(RELEASED_POINT[self.mo])
        p.update(a_rho=0.0, a_D=ALPHA_D_RELEASED)
        for b, pre, post in zip(BKG_NAMES, BKG_PREFIT, BKG_POSTFIT):
            p[f"a_{b}"] = post / pre - 1.0
        return p

    def nominal_point(self):
        p = dict(RELEASED_POINT[self.mo])
        p.update(a_rho=0.0, a_D=0.0, **{f"a_{b}": 0.0 for b in BKG_NAMES})
        return p

    def vec(self, p):
        return np.array([p[n] for n in self.names], float)

    def dic(self, v):
        return dict(zip(self.names, map(float, v)))

    # ---------------------------------------------------------------- physics
    def arrival(self, p):
        P = pee_cores(self.enu, self.L, p["sin2_th12"], p["sin2_th13"], p["dm2_21"], p["dm2_31"], RHO0 * (1 + p["a_rho"]))
        return (P * self.flux).sum(axis=0)

    def signal(self, p, ghost=None, arrival=None):
        a = self.arrival(p) if arrival is None else arrival
        if ghost is not None:
            A, k, phi = ghost
            a = a * (1.0 + A * np.cos(k * self.lnE + phi))
        return (1.0 + p["a_D"]) * (self.K @ a)

    def bkg_components(self, p):
        f = np.array([1.0 + p[f"a_{b}"] for b in BKG_NAMES])
        return self.bkg_unit * f[:, None]

    def expected(self, p, ghost=None):
        return self.signal(p, ghost) + self.bkg_components(p).sum(axis=0)

    def b2b_var(self, p):
        return (self._b2b_coef * self.bkg_components(p) ** 2).sum(axis=0)

    def ghost_templates(self, p, ks, arrival=None):
        """d mu / d(c, s) for each k: array (n_k, n_bins, 2)."""
        a = self.arrival(p) if arrival is None else arrival
        ks = np.atleast_1d(np.asarray(ks, float))
        X = ks[None, :] * self.lnE[:, None]
        G = np.concatenate([a[:, None] * np.cos(X), a[:, None] * np.sin(X)], axis=1)  # (nE, 2nk)
        T = (1.0 + p["a_D"]) * (self.K @ G)
        nk = ks.size
        return np.stack([T[:, :nk].T, T[:, nk:].T], axis=-1)

    def jacobian(self, p, arrival=None):
        """d mu / d theta (n_bins, n_par), oscillation parameters by central differences."""
        J = np.empty((self.nb, len(self.names)))
        for j, n in enumerate(OSC):
            h = STEP[n]
            pp, pm = dict(p), dict(p)
            pp[n] += h
            pm[n] -= h
            J[:, j] = (self.signal(pp) - self.signal(pm)) / (2 * h)
        a = self.arrival(p) if arrival is None else arrival
        J[:, len(OSC)] = self.K @ a
        for k, b in enumerate(BKG_NAMES):
            J[:, len(OSC) + 1 + k] = self.bkg_unit[k]
        return J

    # ---------------------------------------------------------------- chi^2 pieces
    @staticmethod
    def cnp(D, mu):
        mu = np.maximum(mu, 1e-12)
        D = np.asarray(D, float)
        with np.errstate(divide="ignore"):
            return np.where(D > 0, 3.0 / (1.0 / np.maximum(D, 1e-300) + 2.0 / mu), 2.0 * mu)

    def covariance(self, D, mu, p, csys_scale=1.0, b2b_scale=1.0):
        return csys_scale * self.Csys + np.diag(self.cnp(D, mu) + b2b_scale * self.b2b_var(p)) + 1e-10 * np.eye(self.nb)

    def penalty_terms(self, p, centres=None):
        """Gaussian penalties; ``centres`` overrides prior centres (global observables of toys)."""
        c = {} if centres is None else centres
        out = 0.0
        for n in self.names:
            mu0, s = self.prior[n]
            if s is not None:
                out += ((p[n] - c.get(n, mu0)) / s) ** 2
        for j, (m0, s) in enumerate(self.dm31_pulls):
            out += ((p["dm2_31"] - c.get(f"dm31_pull{j}", m0)) / s) ** 2
        return out

    def chi2_full(self, D, p, ghost=None, centres=None):
        """The note's Eq. (11) with V evaluated at the current prediction (diagnostic)."""
        mu = self.expected(p, ghost)
        V = self.covariance(D, mu, p)
        r = D - mu
        return float(r @ np.linalg.solve(V, r)) + self.penalty_terms(p, centres)

    # penalty as quadratic form in theta: (theta - g)^T P (theta - g) + const
    def penalty_quadratic(self, centres=None):
        c = {} if centres is None else centres
        n = len(self.names)
        P = np.zeros((n, n))
        b = np.zeros(n)  # P g
        for j, nm in enumerate(self.names):
            mu0, s = self.prior[nm]
            if s is not None:
                m = c.get(nm, mu0)
                P[j, j] += 1 / s**2
                b[j] += m / s**2
        jd = self.names.index("dm2_31")
        for j, (m0, s) in enumerate(self.dm31_pulls):
            m = c.get(f"dm31_pull{j}", m0)
            P[jd, jd] += 1 / s**2
            b[jd] += m / s**2
        return P, b


class Fit:
    """Null fit and linearised ghost-mode scan with the note's chi^2 (amendment v1.2, B2-B4).

    Null fit: Gauss-Newton iteration in which V = C_sys + diag(CNP(D, mu) + sigma_b2b^2(theta)) is
    re-evaluated at every step; it converges to the fixed point theta_hat at which the
    linearised, frozen-V chi^2 is stationary.  The ghost scan is then exact in the linear
    model around theta_hat with V frozen there: q(k) = chi2_null - min_{theta, |a| <= A_max} chi2.
    """

    def __init__(self, model: OfficialModel, D, centres=None, amax=0.03, csys_scale=1.0, b2b_scale=1.0):
        self.m = model
        self.D = np.asarray(D, float)
        self.centres = centres
        self.amax = amax
        self.csys_scale, self.b2b_scale = csys_scale, b2b_scale
        self.P, self.Pg = model.penalty_quadratic(centres)
        # parameter scaling for conditioning
        sc = []
        for n in model.names:
            s = model.prior[n][1]
            sc.append(s if s is not None else {"dm2_31": 3e-5, "sin2_th12": 6e-3, "dm2_21": 8e-7, "a_GeoNu": 0.25}[n])
        self.sc = np.array(sc)

    def _V(self, mu, p):
        return self.m.covariance(self.D, mu, p, self.csys_scale, self.b2b_scale)

    def fit_null(self, p0=None, max_iter=25, tol=1e-4):
        m = self.m
        p = dict(m.released_point() if p0 is None else p0)
        conv = False
        for it in range(max_iter):
            a = m.arrival(p)
            mu = m.signal(p, arrival=a) + m.bkg_components(p).sum(axis=0)
            J = m.jacobian(p, a) * self.sc[None, :]
            V = self._V(mu, p)
            W = np.linalg.inv(V)
            th = m.vec(p) / self.sc
            Ps = self.P * np.outer(self.sc, self.sc)
            bs = self.Pg * self.sc
            r = self.D - mu
            H = J.T @ W @ J + Ps
            g = J.T @ W @ r - (Ps @ th - bs)
            step = np.linalg.solve(H, g)
            # line search on the full chi^2
            f0 = m.chi2_full(self.D, p, centres=self.centres)
            t = 1.0
            for _ in range(12):
                pn = m.dic((th + t * step) * self.sc)
                fn = m.chi2_full(self.D, pn, centres=self.centres)
                if fn <= f0 + 1e-9:
                    break
                t *= 0.5
            p = pn
            if np.max(np.abs(t * step)) < tol:
                conv = True
                break
        self.p_hat, self.converged, self.iterations = p, conv, it + 1
        a = m.arrival(p)
        self.arr = a
        self.mu = m.signal(p, arrival=a) + m.bkg_components(p).sum(axis=0)
        self.J = m.jacobian(p, a) * self.sc[None, :]
        self.W = np.linalg.inv(self._V(self.mu, p))
        th = m.vec(p) / self.sc
        Ps = self.P * np.outer(self.sc, self.sc)
        bs = self.Pg * self.sc
        r = self.D - self.mu
        # linear frozen-V null solution (beta in scaled units, ~0 at the fixed point)
        self._Hdd = self.J.T @ self.W @ self.J + Ps
        self._bd = self.J.T @ self.W @ r - (Ps @ th - bs)
        beta = np.linalg.solve(self._Hdd, self._bd)
        res = r - self.J @ beta
        dth = th + beta
        self.chi2_null = float(res @ self.W @ res + dth @ Ps @ dth - 2 * bs @ dth + self._pen_const())
        self.chi2_null_full = m.chi2_full(self.D, p, centres=self.centres)
        self._r = r
        return self

    def _pen_const(self):
        m, c = self.m, ({} if self.centres is None else self.centres)
        s = 0.0
        for n in m.names:
            mu0, sg = m.prior[n]
            if sg is not None:
                s += (c.get(n, mu0) / sg) ** 2
        for j, (m0, sg) in enumerate(m.dm31_pulls):
            s += (c.get(f"dm31_pull{j}", m0) / sg) ** 2
        return s

    def profiled_ghost(self, ks):
        """For each k: (a_hat (2,), M (2,2)) with q_unc = a^T M a and Dchi2(a) = (a-a_hat)^T M (a-a_hat)."""
        T = self.m.ghost_templates(self.p_hat, ks, self.arr)  # (nk, nb, 2)
        WJ = self.W @ self.J
        Hinv_b = np.linalg.solve(self._Hdd, self._bd)
        Hinv_JW = np.linalg.solve(self._Hdd, WJ.T)  # (npar, nb)
        out = []
        Wr = self.W @ self._r
        for Tk in T:
            Haa = Tk.T @ self.W @ Tk
            Hda = WJ.T @ Tk  # (npar, 2)
            M = Haa - Hda.T @ (Hinv_JW @ Tk)
            b = Tk.T @ Wr - Hda.T @ Hinv_b
            ah = np.linalg.solve(M, b)
            out.append((ah, M))
        return out

    def scan(self, ks, amax=None):
        amax = self.amax if amax is None else amax
        phis = np.linspace(0, 2 * np.pi, 1440, endpoint=False)
        dirs = np.column_stack([np.cos(phis), -np.sin(phis)])
        res = []
        for k, (ah, M) in zip(np.atleast_1d(ks), self.profiled_ghost(ks)):
            q_unc = float(ah @ M @ ah)
            A_unc = float(np.hypot(*ah))
            if A_unc > amax:
                d = amax * dirs - ah
                qq = q_unc - np.einsum("ij,jk,ik->i", d, M, d)
                j = int(np.argmax(qq))
                a, q = amax * dirs[j], float(qq[j])
            else:
                a, q = ah, q_unc
            res.append(dict(k=float(k), q=max(q, 0.0), A=float(np.hypot(*a)), phi=float(np.arctan2(-a[1], a[0]) % (2 * np.pi)),
                            A_unconstrained=A_unc, q_unconstrained=q_unc, at_boundary=A_unc > amax,
                            sigma_A_fisher=float(np.sqrt(np.trace(np.linalg.inv(M)) / 2))))
        return res

    def profile_amplitude(self, k, A_grid, nphi=1440):
        """Dchi2(A) relative to the unconstrained minimum, profiled over phi and nuisances."""
        (ah, M), = self.profiled_ghost([k])
        phis = np.linspace(0, 2 * np.pi, nphi, endpoint=False)
        dirs = np.column_stack([np.cos(phis), -np.sin(phis)])
        A_grid = np.asarray(A_grid, float)
        out = np.empty(A_grid.size)
        for i, A in enumerate(A_grid):
            d = A * dirs - ah
            out[i] = np.einsum("ij,jk,ik->i", d, M, d).min()
        return A_grid, out


def ul_from_profile(A, q, thr=2.71):
    i0 = int(np.argmin(q))
    idx = np.where((np.arange(A.size) > i0) & (q >= thr))[0]
    if idx.size == 0:
        return float("inf")
    i = idx[0]
    return float(A[i - 1] + (thr - q[i - 1]) * (A[i] - A[i - 1]) / (q[i] - q[i - 1]))


def interval(A, q, thr):
    inside = A[q <= thr]
    return [float(inside.min()), float(inside.max()) if inside.max() < A.max() else float("inf")]


# ---------------------------------------------------------------- synthetic toys
def toy(model: OfficialModel, truth, rng, ghost=None, ensemble="global_obs", csys_scale=1.0):
    """Synthetic 207.2-day spectrum (never experimental).

    ensemble 'global_obs' (primary, S1/S2): truth fixed; systematic spectrum fluctuation drawn from
      N(0, C_sys) and N(0, sigma_b2b^2); Poisson counts; every Gaussian pull centre (global observable)
      drawn from N(truth, sigma).
    ensemble 'prior_truth' (cross-check S3): constrained nuisances' truth drawn from their priors
      around the nominal centres (free parameters at ``truth``); pull centres nominal.
    Returns (counts, centres-or-None).
    """
    t = dict(truth)
    centres = None
    if ensemble == "global_obs":
        centres = {}
        for n in model.names:
            mu0, s = model.prior[n]
            if s is not None:
                centres[n] = t[n] + s * rng.standard_normal()
        for j, (m0, s) in enumerate(model.dm31_pulls):
            centres[f"dm31_pull{j}"] = t["dm2_31"] + s * rng.standard_normal()
    elif ensemble == "prior_truth":
        for n in model.names:
            mu0, s = model.prior[n]
            if s is not None:
                v = mu0 + s * rng.standard_normal()
                if n.startswith("a_") and n not in ("a_rho", "a_D"):
                    v = max(v, -1.0)
                t[n] = v
    else:
        raise ValueError(ensemble)
    mu = model.expected(t, ghost)
    w, U = _csys_eig(model)
    dsys = U @ (np.sqrt(np.clip(w, 0, None) * csys_scale) * rng.standard_normal(w.size))
    db2b = np.sqrt(model.b2b_var(t)) * rng.standard_normal(model.nb)
    lam = np.clip(mu + dsys + db2b, 0.0, None)
    return rng.poisson(lam).astype(float), centres


_EIG = {}


def _csys_eig(model):
    key = id(model.Csys)
    if key not in _EIG:
        _EIG[key] = np.linalg.eigh(model.Csys)
    return _EIG[key]
