"""Forward model: reactor flux x IBD x P_ee (x ghost mode) -> detector response -> bins.

Everything produced by ``ForwardModel`` with default inputs is a SYNTHETIC expectation.
It is used for the baseline reproduction, injection/recovery, null calibration and
power studies.  Experimental scoring requires official JUNO inputs (see ``juno_wct.io``).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import detector, oscillation, reactor

# Nuisance / physics parameters: name -> (nominal, scale, prior_sigma or None for free)
PARAMS = {
    "sin2_th12": (oscillation.REFERENCE["sin2_th12"], 0.01, None),
    "dm2_21": (oscillation.REFERENCE["dm2_21"], 1.0e-6, None),
    "dm2_31": (oscillation.REFERENCE["dm2_31"], 3.0e-5, 3.0e-5),
    "sin2_th13": (oscillation.REFERENCE["sin2_th13"], 7.0e-4, 7.0e-4),
    "norm": (1.0, 0.02, 0.02),
    "s0": (0.0, 0.005, 0.005),
    "s1": (0.0, 0.003, 0.003),
    "res_scale": (1.0, 0.05, 0.05),
    "b_acc": (1.0, 0.01, 0.01),
    "b_li9": (1.0, 0.20, 0.20),
    "b_fastn": (1.0, 0.50, 0.50),
    "b_geo": (1.0, 0.30, 0.30),
}
NONLINEAR = ["sin2_th12", "dm2_21", "dm2_31", "sin2_th13", "s0", "s1", "res_scale"]

# Synthetic background rates (events/day) and shapes; design-like assumptions only.
BKG_RATES = {"b_acc": 0.8, "b_li9": 0.8, "b_fastn": 0.1, "b_geo": 1.2}

_GL_X, _GL_W = np.polynomial.legendre.leggauss(3)


def _bkg_shape(name, E):
    if name == "b_acc":
        s = np.exp(-(E - 0.8) / 0.45)
    elif name == "b_li9":
        s = np.clip(E - 0.8, 0, None) ** 2 * np.clip(12.5 - E, 0, None) ** 2
    elif name == "b_fastn":
        s = np.ones_like(E)
    elif name == "b_geo":
        s = np.exp(-0.5 * ((E - 1.3) / 0.25) ** 2) + 0.3 * np.exp(-0.5 * ((E - 2.1) / 0.2) ** 2)
    else:
        raise KeyError(name)
    return s / s.sum()


@dataclass
class ForwardModel:
    reco_edges: np.ndarray = field(default_factory=lambda: np.round(np.arange(0.8, 12.0001, 0.05), 6))
    cell_width: float = 0.01
    e_dep_min: float = 2 * reactor.M_E
    e_dep_max: float = 12.6
    signal_per_day: float = 47.0  # design-like selected IBD rate (synthetic assumption)
    days: float = 59.1
    convention: str = "deposited"  # ghost-mode energy: 'deposited' (primary) or 'neutrino'
    density: float = 2.45
    shape_sigma: float = 0.01  # reactor fine-structure uncertainty (fractional, per correlated mode)
    shape_corr_mev: float = 0.15
    shape_modes: int = 60
    res: dict = field(default_factory=lambda: dict(detector.DEFAULT_RES))
    E0: float = 1.0
    # Optional overrides (defaults reproduce the frozen v1 synthetic model exactly)
    cores: list = None  # [(thermal GW, baseline km), ...]; default reactor.CORES
    nl_curve: tuple = None  # (E_dep vertices, NL vertices): nominal E_vis = NL(E_dep) * E_dep
    bkg_templates: dict = None  # name -> expected counts per reco bin for this exposure
    params: dict = None  # name -> (nominal, scale, prior sigma or None); default PARAMS
    flux_corr: tuple = None  # (knots, coefficients, degree): B-spline multiplying flux x sigma in E_nu (constant beyond the knots)

    def __post_init__(self):
        self.params = dict(PARAMS) if self.params is None else dict(self.params)
        self.names = list(self.params)
        self.nom = np.array([self.params[n][0] for n in self.names])
        self.scale = np.array([self.params[n][1] for n in self.names])
        self.constrained = np.array([self.params[n][2] is not None for n in self.names])
        self.reco_edges = np.asarray(self.reco_edges, float)
        self.reco_centres = 0.5 * (self.reco_edges[1:] + self.reco_edges[:-1])
        self.cell_edges = np.arange(self.e_dep_min, self.e_dep_max + 1e-12, self.cell_width)
        self.cell_centres = 0.5 * (self.cell_edges[1:] + self.cell_edges[:-1])
        h = np.diff(self.cell_edges)
        # Gauss-Legendre (3-pt) quadrature nodes inside each true-energy cell
        self.q_edep = self.cell_centres[:, None] + 0.5 * h[:, None] * _GL_X[None, :]
        self.q_w = 0.5 * h[:, None] * _GL_W[None, :]
        self.q_enu = self.q_edep + reactor.PROMPT_OFFSET
        # Unoscillated rate per baseline (flux / L²) x cross section, per core
        base = reactor.mixed_spectrum(self.q_enu) * reactor.ibd_cross_section(self.q_enu)
        if self.flux_corr is not None:
            from scipy.interpolate import BSpline
            kn, coef, deg = self.flux_corr
            kn = np.asarray(kn, float)  # held constant outside the knot range
            base = base * BSpline(kn, np.asarray(coef), int(deg), extrapolate=False)(np.clip(self.q_enu, kn[0], kn[-1]))
        cores = reactor.CORES if self.cores is None else self.cores
        self._core_w = np.array([p / L**2 for p, L in cores])
        self._core_L = np.array([L * 1e3 for p, L in cores])
        self._base = base
        self._ghost_E = self.q_edep if self.convention == "deposited" else self.q_enu
        if self.convention not in ("deposited", "neutrino"):
            raise ValueError("convention must be 'deposited' or 'neutrino'")
        # Normalisation: nominal unoscillated-in-window x P to signal_per_day*days
        self._scale = 1.0
        nominal = self.signal_cells(self.nominal())
        self._scale = self.signal_per_day * self.days / nominal.sum()
        if self.bkg_templates is None:
            self._bkg = {k: BKG_RATES[k] * self.days * _bkg_shape(k, self.reco_centres) for k in BKG_RATES}
        else:
            self._bkg = {k: np.asarray(v, float) for k, v in self.bkg_templates.items()}
            for k, v in self._bkg.items():
                if k not in self.params or v.shape != self.reco_centres.shape:
                    raise ValueError(f"background template {k} needs a parameter and one value per reco bin")
        self._shape_templates_true = self._build_shape_modes()
        self._resp_cache = {}

    # ------------------------------------------------------------------ helpers
    def nominal(self):
        return {k: v[0] for k, v in self.params.items()}

    def to_params(self, u):
        return dict(zip(self.names, self.nom + self.scale * np.asarray(u)))

    def _pee(self, p):
        key = (p["sin2_th12"], p["sin2_th13"], p["dm2_21"], p["dm2_31"])
        cache = self.__dict__.setdefault("_pee_cache", {})
        if key in cache:
            return cache[key]
        if len(cache) > 64:
            cache.clear()
        cache[key] = val = self._pee_eval(p)
        return val

    def _pee_eval(self, p):
        osc = dict(sin2_th12=p["sin2_th12"], sin2_th13=p["sin2_th13"], dm2_21=p["dm2_21"], dm2_31=p["dm2_31"])
        flat = self.q_enu.ravel()
        out = np.zeros_like(flat)
        for w, L in zip(self._core_w, self._core_L):
            if self.density > 0:
                out += w * oscillation.pee_matter(flat, L, density=self.density, **osc)
            else:
                out += w * oscillation.pee_vacuum(flat, L, **osc)
        return (out / self._core_w.sum()).reshape(self.q_enu.shape)

    def quad_rate(self, p):
        """Rate density at quadrature nodes times weights (before ghost/shape)."""
        return self._scale * p["norm"] * self._base * self._pee(p) * self.q_w

    def signal_cells(self, p, ghost=None):
        r = self.quad_rate(p)
        if ghost is not None:
            A, k, phi = ghost
            r = r * (1.0 + A * np.cos(k * np.log(self._ghost_E / self.E0) + phi))
        return r.sum(axis=1)

    def ghost_cells(self, p, k):
        """Cell yields of the cos and sin ghost templates (linear in c=A cos φ, s=-A sin φ)."""
        r = self.quad_rate(p)
        arg = k * np.log(self._ghost_E / self.E0)
        return (r * np.cos(arg)).sum(axis=1), (r * np.sin(arg)).sum(axis=1)

    def response(self, p):
        key = (round(p["s0"], 12), round(p["s1"], 12), round(p["res_scale"], 12))
        R = self._resp_cache.get(key)
        if R is None:
            if len(self._resp_cache) > 64:
                self._resp_cache.clear()
            R = detector.response_matrix(self.cell_centres, self.reco_edges, p["s0"], p["s1"], p["res_scale"],
                                         nl_curve=self.nl_curve, **self.res)
            self._resp_cache[key] = R
        return R

    def background(self, p):
        return sum(p[k] * v for k, v in self._bkg.items())

    def expected(self, p, ghost=None):
        return self.response(p) @ self.signal_cells(p, ghost) + self.background(p)

    def _build_shape_modes(self):
        if self.shape_sigma <= 0 or self.shape_modes <= 0:
            return np.zeros((self.cell_centres.size, 0))
        e = self.cell_centres + reactor.PROMPT_OFFSET
        C = self.shape_sigma**2 * np.exp(-0.5 * ((e[:, None] - e[None, :]) / self.shape_corr_mev) ** 2)
        w, V = np.linalg.eigh(C)
        idx = np.argsort(w)[::-1][: self.shape_modes]
        w, V = np.clip(w[idx], 0, None), V[:, idx]
        self.shape_variance_captured = float(w.sum() / np.trace(C))
        return V * np.sqrt(w)[None, :]  # each column = 1σ fractional distortion mode

    def shape_templates(self, p):
        """Reco-bin templates of the reactor fine-structure modes (1σ each)."""
        S = self.signal_cells(p)
        return self.response(p) @ (S[:, None] * self._shape_templates_true)

    def ghost_templates(self, p, k):
        c, s = self.ghost_cells(p, k)
        R = self.response(p)
        return np.column_stack([R @ c, R @ s])
