"""Analysis configuration for the JUNO 207.2-day release (arXiv:2609.37895).

SOURCE STATUS — read before use
-------------------------------
The numbers loaded here come from a THIRD-PARTY extraction of arXiv:2609.37895v1
figures (Newtrinos.jl, MIT licence, commit 1ac741f4; files vendored unchanged under
data/third_party/newtrinos_juno_207d/ with SHA-256 sums).  The extraction reads the
PDF's vector graphics, not a raster image; the README of the source states that the data
points are exact integers to 1e-3 and sum to the paper's 8,294 IBD candidates.  They have
NOT been compared with the arXiv PDF in this session (arxiv.org is outside the network
allowlist), and the 2026-12-16 revision (v2 per the audit request) has not been seen.

What is used for what
* bin edges, nominal positron non-linearity (Fig. 1b), resolution (Fig. 2b), background
  templates (Fig. 3a, post-fit) and the post-fit signal total  -> MODEL INPUTS
  (``config()``), used for synthetic calibration and for scoring.
* observed counts (Fig. 3a data points) -> ``observed_counts()`` only.  Called solely by
  scripts/score_j207.py, which refuses to run unless the v1.1 amendment freeze record
  verifies.  No other module reads them.
"""
from __future__ import annotations

import os

import numpy as np

from .forward import PARAMS, ForwardModel
from .protocol import ROOT, sha256_file

DIR = os.path.join(ROOT, "data", "third_party", "newtrinos_juno_207d")
LIVE_DAYS = 207.2
N_CANDIDATES_PUBLISHED = 8294  # as stated by the audit request and by the third-party source header
SIGNAL_CPD_POSTFIT = 34.62  # Table II post-fit, as restated by the third-party source (not verified here)

# Reactor cores (GW_th, km): Taishan 1-2, Yangjiang 1-6, Daya Bay complex.  Restated by the
# third-party source; agrees with juno_wct.reactor.CORES to <= 0.02 km and identical powers.
CORES_J207 = [(4.6, 52.77), (4.6, 52.64), (2.9, 52.74), (2.9, 52.82), (2.9, 52.41), (2.9, 52.49),
              (2.9, 52.11), (2.9, 52.19), (17.37, 215.0)]

# Background components: column name -> (parameter name, relative prior sigma).
# Priors as restated by the third-party source from the paper's pre-fit table (Li9/He8 1.05+-0.27,
# world reactors 0.92+-0.09, Bi-Po 0.42+-0.31, other 0.33+-0.11 cpd; geo-neutrinos free in the paper:
# here a broad 50 % prior).  Relative widths are applied around the post-fit template totals.
BKG = {"Li9He8": ("b_li9", 0.26), "geo": ("b_geo", 0.50), "world_reac": ("b_world", 0.10),
       "BiPo214": ("b_bipo", 0.74), "other": ("b_other", 0.33)}

# JUNO 207.2-day best fit as restated by the third-party source (Fig. 6 header): used only as the
# truth of synthetic toys.
BEST_FIT_RESTATED = dict(sin2_th12=0.30361, dm2_21=7.3879e-5)  # Delta m^2_31: see dm2_31_restated()

_COLS = ["E_lo", "E_hi", "E_c", "data", "data_err", "counts", "signal", "Li9He8", "geo", "world_reac", "BiPo214", "other"]


def _table():
    rows = []
    with open(os.path.join(DIR, "data_207_days.txt"), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            rows.append([float(x) for x in line.split()[: len(_COLS)]])
    t = np.array(rows)
    return {c: t[:, i] for i, c in enumerate(_COLS)}


def edges():
    t = _table()
    return np.r_[t["E_lo"], t["E_hi"][-1]]


def _per_bin(col):
    t = _table()
    return t[col] * (t["E_hi"] - t["E_lo"]) / 0.04  # events/40 keV -> events per bin


def templates():
    """Post-fit predicted signal and background counts per bin (model inputs, not data)."""
    return {c: _per_bin(c) for c in ["signal"] + list(BKG)}


def nl_curve():
    a = np.loadtxt(os.path.join(DIR, "lsnl_nom_coarse.txt"), comments="#")
    return a[:, 0], a[:, 1]


def resolution_fit():
    """Fit sigma/E = sqrt(a^2/E + b^2 + c^2/E^2) to the volume-weighted Fig. 2b curve."""
    from scipy.optimize import least_squares
    a = np.loadtxt(os.path.join(DIR, "eres_207_days.txt"), comments="#")
    E, s = a[:, 0], a[:, 2] / 100.0
    f = lambda p: np.sqrt(p[0] ** 2 / E + p[1] ** 2 + p[2] ** 2 / E**2) / s - 1.0
    r = least_squares(f, [0.03, 0.01, 0.01])
    return dict(a=float(abs(r.x[0])), b=float(abs(r.x[1])), c=float(abs(r.x[2])), max_rel_dev=float(np.max(np.abs(r.fun))))


def dm2_31_restated():
    """NO Delta m^2_31 with the Daya Bay pull, as quoted for Fig. 5 by the third-party source header of
    fig_4_chi2.txt (+2.509e-3 eV^2).  The JUNO-only Fig. 4 curve has an aliased global minimum at 1.958e-3."""
    return 2.509e-3


def params(truth=False):
    """Parameter table: frozen v1 oscillation/detector nuisances + the five J207 background rates."""
    P = {k: v for k, v in PARAMS.items() if not k.startswith("b_")}
    for _, (name, rel) in BKG.items():
        P[name] = (1.0, rel, rel)
    if truth:
        P["sin2_th12"] = (BEST_FIT_RESTATED["sin2_th12"],) + P["sin2_th12"][1:]
        P["dm2_21"] = (BEST_FIT_RESTATED["dm2_21"],) + P["dm2_21"][1:]
    return P


FLUX_KNOT_EMAX_MEV = 8.8  # above this E_nu (prompt > ~9 MeV) the correction is held constant
FLUX_KNOT_SPACING_MEV = 1.0  # registered in amendment v1.1 (see protocols/juno_ghost_mode_v1.1_amendment.json)


def _bspline_basis(knot_spacing):
    t = np.arange(1.8, FLUX_KNOT_EMAX_MEV + 1e-9, knot_spacing)
    deg = 3
    return np.r_[[t[0]] * deg, t, [t[-1]] * deg], deg


def fit_flux_correction(m, p, target, knot_spacing):
    """Smooth E_nu correction (cubic B-spline) making the folded model signal reproduce ``target``
    (JUNO's post-fit predicted signal per bin, a model input).  Linear weighted least squares."""
    from scipy.interpolate import BSpline
    kn, deg = _bspline_basis(knot_spacing)
    nb = len(kn) - deg - 1
    R, r = m.response(p), m.quad_rate(p)
    X = np.empty((target.size, nb))
    for j in range(nb):
        c = np.zeros(nb)
        c[j] = 1.0
        X[:, j] = R @ (r * BSpline(kn, c, deg, extrapolate=False)(np.clip(m.q_enu, kn[0], kn[-1]))).sum(axis=1)
    w = 1.0 / np.sqrt(np.clip(target, 1.0, None))
    coef = np.linalg.lstsq(X * w[:, None], target * w, rcond=None)[0]
    return kn, coef, deg


def config(truth=False, knot_spacing=None, days=LIVE_DAYS, **over):
    """ForwardModel for the 207.2-day configuration.  ``over`` overrides ForwardModel fields.

    ``days`` != 207.2 scales signal and background templates linearly (SYNTHETIC projection only)."""
    T = {c: v * days / LIVE_DAYS for c, v in templates().items()}
    kw = dict(reco_edges=edges(), days=days, cores=CORES_J207, nl_curve=nl_curve(),
              res=resolution_fit(), bkg_templates={BKG[c][0]: T[c] for c in BKG}, params=params(truth))
    kw["res"] = {k: kw["res"][k] for k in ("a", "b", "c")}
    kw.update(over)
    ks = FLUX_KNOT_SPACING_MEV if knot_spacing is None else knot_spacing
    m = ForwardModel(**{k: v for k, v in kw.items() if k != "flux_corr"})
    p = m.nominal()
    p.update(BEST_FIT_RESTATED, dm2_31=dm2_31_restated())
    if ks and ks > 0:
        # Shape AND normalisation: the in-window signal at the restated best fit reproduces JUNO's
        # post-fit predicted signal (smoothly, through the B-spline in E_nu).
        kw["flux_corr"] = fit_flux_correction(m, p, T["signal"], ks)
        m = ForwardModel(**kw)
    target = float(T["signal"].sum())
    got = float((m.response(p) @ m.signal_cells(p)).sum())
    kw["signal_per_day"] = m.signal_per_day * target / got
    return ForwardModel(**kw)


def provenance():
    sums = {}
    with open(os.path.join(DIR, "SHA256SUMS"), encoding="utf-8") as fh:
        for line in fh:
            h, f = line.split()
            sums[f] = h
    ok = {f: sha256_file(os.path.join(DIR, f)) == h for f, h in sums.items()}
    return dict(directory=os.path.relpath(DIR, ROOT), sha256_ok=ok, all_ok=all(ok.values()))


def observed_counts():
    """OBSERVED IBD candidate counts per bin (third-party extraction).  Scorer use only."""
    prov = provenance()
    if not prov["all_ok"]:
        raise RuntimeError(f"third-party file checksum mismatch: {prov}")
    c = _table()["counts"]
    if np.max(np.abs(c - np.round(c))) > 1e-3:
        raise RuntimeError("extracted counts are not integers to 1e-3")
    c = np.round(c)
    if int(c.sum()) != N_CANDIDATES_PUBLISHED:
        raise RuntimeError(f"extracted counts sum to {int(c.sum())}, not {N_CANDIDATES_PUBLISHED}")
    return c
