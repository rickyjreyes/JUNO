#!/usr/bin/env python
"""SYNTHETIC validation suite for the JUNO ghost-mode engine.

Every output of this script is written under results/synthetic/ and carries
"data_kind": "synthetic".  No experimental JUNO observation is read or produced.

Sub-commands
  baseline     three-flavour baseline closure and 59.1-day precision benchmark
  nulls        null toys -> distribution of the global statistic (calibration, FPR)
  injection    injection/recovery over (A, k, phi) incl. amplitude-interval coverage
  power        median expected UL95(k) (Asimov) for exposures and systematics variants
  crosscheck   independent numerical cross-checks
"""
from __future__ import annotations

import os

# One BLAS thread per worker process: multi-threaded BLAS across a process pool
# oversubscribes the cores and slows the small dense solves by ~100x.
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from juno_wct import detector, oscillation  # noqa: E402
from juno_wct.fit import NAMES, Fitter, asimov_counts, to_params, toy_counts  # noqa: E402
from juno_wct.forward import ForwardModel  # noqa: E402
from juno_wct.protocol import EXPOSURES, ROOT, kgrid, load_protocol  # noqa: E402

OUT = os.path.join(ROOT, "results", "synthetic")
PROTO = load_protocol()
K_PRIMARY = kgrid(PROTO["primary_test"])
K_30 = kgrid(PROTO["secondary_tests"][0])
AMAX = PROTO["primary_test"]["amplitude_bounds"][1]
BAND = PROTO["historical_prediction"]["appendix_b_amplitude"]


def dump(name, obj):
    os.makedirs(OUT, exist_ok=True)
    obj = dict(data_kind="synthetic", generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), **obj)
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(obj, fh, indent=1)
    print("wrote", os.path.join(OUT, name))


def upper_limit(A, q, A_hat, thr=2.71):
    """Smallest A > A_hat with q(A) >= thr (linear interpolation on the grid)."""
    idx = np.where((A > A_hat) & (q >= thr))[0]
    if idx.size == 0:
        return float("inf")
    i = idx[0]
    if i == 0:
        return float(A[0])
    return float(A[i - 1] + (thr - q[i - 1]) * (A[i] - A[i - 1]) / (q[i] - q[i - 1]))


def interval(A, q, thr):
    inside = A[q <= thr]
    if inside.size == 0:
        return [float("nan"), float("nan")]
    lo = float(inside.min())
    hi = float(inside.max())
    return [lo, hi if hi < A.max() else float("inf")]


_MODEL_CACHE = {}


def make_model(cfg):
    key = json.dumps(cfg, sort_keys=True)
    if key not in _MODEL_CACHE:
        _MODEL_CACHE[key] = _make_model(cfg)
    return _MODEL_CACHE[key]


def _make_model(cfg):
    return ForwardModel(days=cfg.get("days", 59.1), convention=cfg.get("convention", "deposited"),
                        shape_sigma=cfg.get("shape_sigma", 0.01), shape_corr_mev=cfg.get("shape_corr", 0.15))


# ---------------------------------------------------------------------- baseline
def cmd_baseline(args):
    m = make_model(dict(days=59.1))
    p0 = m.nominal()
    n = asimov_counts(m)
    f = Fitter(m, n)
    nf = f.fit_null(z0=np.r_[np.full(len(NAMES), 0.3), np.zeros(f.K)])  # displaced start
    rec = to_params(nf.z[: len(NAMES)])
    closure = {k: dict(truth=p0[k], fitted=rec[k]) for k in ("sin2_th12", "dm2_21", "dm2_31", "sin2_th13")}
    # Fisher (Asimov) uncertainties at 59.1 d and design exposures
    prec = {}
    for label, days in EXPOSURES.items():
        mm = make_model(dict(days=days))
        ff = Fitter(mm, asimov_counts(mm))
        nn = ff.fit_null()
        H = 2.0 * (nn.J.T / nn.mu) @ nn.J + 2.0 * ff.P
        cov = np.linalg.inv(H / 2.0)
        sd = np.sqrt(np.diag(cov))[:4] * np.array([0.01, 1e-6, 3e-5, 7e-4])
        prec[label] = dict(sigma_sin2_th12=sd[0], sigma_dm2_21=sd[1], sigma_dm2_31=sd[2], sigma_sin2_th13=sd[3],
                           ibd_signal=float(mm.signal_cells(mm.nominal()).sum()))
    # Toy spread at 59.1 d
    rng = np.random.default_rng(PROTO["primary_test"]["seed"] + 1)
    vals = []
    for _ in range(args.toys):
        t = toy_counts(m, rng)
        r = Fitter(m, t).fit_null()
        pp = to_params(r.z[: len(NAMES)])
        vals.append([pp["sin2_th12"], pp["dm2_21"]])
    vals = np.array(vals)
    spectrum = dict(
        reco_centres=m.reco_centres.tolist(),
        expected_total=m.expected(p0).tolist(),
        signal=(m.response(p0) @ m.signal_cells(p0)).tolist(),
        background=m.background(p0).tolist(),
        unoscillated=(m.response(p0) @ (m.quad_rate(p0) / m._pee(p0) * 1.0).sum(axis=1)).tolist(),
    )
    E = np.linspace(1.8, 12, 600)
    pee = dict(E_nu=E.tolist(),
               vacuum=oscillation.pee_vacuum(E, 52500.0, **oscillation.REFERENCE).tolist(),
               matter=oscillation.pee_matter(E, 52500.0, **oscillation.REFERENCE).tolist())
    dump("baseline.json", dict(
        description="Standard three-flavour baseline reproduced on synthetic JUNO-like inputs (no WCT term).",
        asimov_closure=closure, null_fit_converged=nf.converged,
        asimov_precision=prec,
        toys_59d=dict(n=int(args.toys), std_sin2_th12=float(vals[:, 0].std(ddof=1)), std_dm2_21=float(vals[:, 1].std(ddof=1)),
                      mean_sin2_th12=float(vals[:, 0].mean()), mean_dm2_21=float(vals[:, 1].mean())),
        official_reference=dict(source="JUNO collaboration, NuPhys 2026 talk (Zenodo 10.5281/zenodo.19764302), quoting arXiv:2511.14593",
                                sin2_th12="0.3092 +- 0.0087", dm2_21="(7.50 +- 0.12)e-5 eV2", live_days=59.1,
                                note="Official fit additionally uses Daya Bay reactor spectrum and flux constraints; uncertainties are not directly comparable to this synthetic model."),
        spectrum=spectrum, pee=pee))


# ---------------------------------------------------------------------- nulls
def _null_worker(task):
    try:
        return _null_worker_impl(task)
    except Exception as exc:  # recorded, never silently dropped
        return dict(error=repr(exc), seed=task[1])


def _null_worker_impl(task):
    cfg, seed = task
    m = make_model(cfg)
    rng = np.random.default_rng(seed)
    n = toy_counts(m, rng)
    f = Fitter(m, n, amax=cfg.get("amax", AMAX))
    nf = f.fit_null()
    sc = f.scan(nf, K_30)
    q = np.array([r["q"] for r in sc])
    prim = K_30 <= 25 + 1e-9
    ib = int(np.argmax(np.where(prim, q, -1)))
    i15 = int(np.argmin(np.abs(K_30 - 15.0)))
    return dict(T=float(q[prim].max()), T30=float(q.max()), k_hat=float(K_30[ib]), A_hat=sc[ib]["A"],
                q_k15=float(q[i15]), converged=bool(nf.converged), q_curve=q[prim].round(5).tolist() if seed % 50 == 0 else None)


def cmd_nulls(args):
    cfg = dict(days=args.days, shape_sigma=args.shape_sigma, convention=args.convention, amax=args.amax)
    seeds = [PROTO["primary_test"]["seed"] * 10 + i for i in range(args.toys)]
    t0 = time.time()
    with Pool(args.procs) as pool:
        res = pool.map(_null_worker, [(cfg, s) for s in seeds], chunksize=4)
    errors = [r for r in res if "error" in r]
    res = [r for r in res if "error" not in r]
    T = np.array([r["T"] for r in res])
    T30 = np.array([r["T30"] for r in res])
    q15 = np.array([r["q_k15"] for r in res])
    half = len(T) // 2
    cal, tst = np.sort(T[:half]), T[half:]

    def crit(sample, alpha):
        return float(np.quantile(sample, 1 - alpha))

    fpr = {str(a): float(np.mean(tst >= crit(cal, a))) for a in (0.32, 0.10, 0.05, 0.01)}
    # Gross–Vitells upcrossing extrapolation for chi2(2 dof) fields
    curves = [np.array(r["q_curve"]) for r in res if r["q_curve"] is not None]
    u0 = 1.0
    ups = np.mean([np.sum((c[1:] > u0) & (c[:-1] <= u0)) for c in curves]) if curves else float("nan")
    tag = args.tag or f"{args.days:g}d_shape{args.shape_sigma:g}_{args.convention}_amax{args.amax:g}"
    dump(f"nulls_{tag}.json", dict(
        config=cfg, n_toys=len(T), n_failed=len(errors), failures=errors, seeds=[seeds[0], seeds[-1]], runtime_s=time.time() - t0,
        converged_fraction=float(np.mean([r["converged"] for r in res])),
        T=T.round(6).tolist(), T30=T30.round(6).tolist(), q_k15=q15.round(6).tolist(),
        k_hat=[r["k_hat"] for r in res], A_hat=[r["A_hat"] for r in res],
        T_quantiles={str(qq): float(np.quantile(T, qq)) for qq in (0.5, 0.68, 0.9, 0.95, 0.99, 0.99865)},
        local_fixed_k15=dict(mean=float(q15.mean()), frac_above_5p99=float(np.mean(q15 > 5.991)),
                             chi2_2dof_expectation=dict(mean=2.0, frac_above_5p99=0.05)),
        split_half_false_positive_rate=fpr,
        gross_vitells=dict(u0=u0, mean_upcrossings=float(ups), n_curves=len(curves),
                           note="p_global(u) ≈ P(chi2_2>u) + N(u0) exp(-(u-u0)/2)"),
    ))


# ---------------------------------------------------------------------- injection
def _inj_worker(task):
    try:
        return _inj_worker_impl(task)
    except Exception as exc:
        return dict(error=repr(exc), A=task[1], k=task[2], seed=task[3])


def _inj_worker_impl(task):
    cfg, A, k, seed = task
    rng = np.random.default_rng(seed)
    phi = float(rng.uniform(0, 2 * np.pi))
    m = make_model(cfg)
    n = toy_counts(m, rng, ghost=(A, k, phi) if A > 0 else None)
    f = Fitter(m, n, amax=AMAX)
    nf = f.fit_null()
    sc = f.scan(nf, K_PRIMARY)
    q = np.array([r["q"] for r in sc])
    ib = int(np.argmax(q))
    Ag = np.round(np.arange(0, 0.0601, 0.0005), 6)
    Aq, prof = f.profile_amplitude(nf, k, Ag)
    Ahat_true_k = float(Ag[np.argmin(prof)])
    ul = upper_limit(Aq, prof, Ahat_true_k)
    i68 = interval(Aq, prof, 1.0)
    i95 = interval(Aq, prof, 3.84)
    rt = f.fit_k(nf, k, amax=1.0)
    return dict(A=A, k=k, phi=phi, T=float(q.max()), k_hat=float(K_PRIMARY[ib]), A_hat=sc[ib]["A"], phi_hat=sc[ib]["phi"],
                A_hat_true_k=rt["A"], phi_hat_true_k=rt["phi"], q_true_k=float(q[np.argmin(np.abs(K_PRIMARY - k))]),
                ul95_true_k=ul, ci68=i68, ci95=i95,
                cover68=bool(i68[0] <= A <= i68[1]), cover95=bool(i95[0] <= A <= i95[1]), ul_covers=bool(A <= ul))


def cmd_injection(args):
    cfg = dict(days=args.days)
    tasks = []
    s = PROTO["primary_test"]["seed"] * 100
    for A in (0.0, 0.01, 0.015, 0.0169, 0.02, 0.03):
        for k in (5.0, 10.0, 15.0, 20.0, 25.0):
            for _ in range(args.toys):
                s += 1
                tasks.append((cfg, A, k, s))
    t0 = time.time()
    with Pool(args.procs) as pool:
        res = pool.map(_inj_worker, tasks, chunksize=2)
    errors = [r for r in res if "error" in r]
    res = [r for r in res if "error" not in r]
    summary = []
    for A in sorted({r["A"] for r in res}):
        for k in sorted({r["k"] for r in res}):
            rr = [r for r in res if r["A"] == A and r["k"] == k]
            ah = np.array([r["A_hat_true_k"] for r in rr])
            dphi = np.angle(np.exp(1j * (np.array([r["phi_hat_true_k"] for r in rr]) - np.array([r["phi"] for r in rr]))))
            khat = np.array([r["k_hat"] for r in rr])
            summary.append(dict(A=A, k=k, n=len(rr), mean_A_hat_at_true_k=float(ah.mean()), sd_A_hat=float(ah.std(ddof=1)),
                                median_T=float(np.median([r["T"] for r in rr])),
                                frac_k_hat_within_1=float(np.mean(np.abs(khat - k) <= 1.0)),
                                phase_rms_rad=float(np.sqrt(np.mean(dphi**2))),
                                coverage68=float(np.mean([r["cover68"] for r in rr])),
                                coverage95=float(np.mean([r["cover95"] for r in rr])),
                                ul95_coverage=float(np.mean([r["ul_covers"] for r in rr])),
                                median_ul95=float(np.median([r["ul95_true_k"] for r in rr]))))
    dump(f"injection_{args.days:g}d.json", dict(config=cfg, toys_per_point=args.toys, n_failed=len(errors), failures=errors, runtime_s=time.time() - t0,
                                                 summary=summary, toys=res))


# ---------------------------------------------------------------------- power
def _power_worker(cfg):
    m = make_model(cfg)
    n = asimov_counts(m)
    f = Fitter(m, n, amax=1.0)
    nf = f.fit_null()
    Ag = np.round(np.arange(0, 0.0801, 0.0005), 6)
    ks = K_30[::5]
    ul, sig_band = [], []
    for k in ks:
        A, q = f.profile_amplitude(nf, k, Ag)
        ul.append(upper_limit(A, q, 0.0))
        sig_band.append(float(np.interp(BAND[0], A, q)))
    # Asimov discovery statistic for an injected band-edge signal (A = 0.0150, phi = 0)
    disc = []
    for k in ks:
        na = asimov_counts(m, ghost=(BAND[0], k, 0.0))
        fa = Fitter(m, na, amax=AMAX)
        nfa = fa.fit_null()
        disc.append(fa.fit_k(nfa, k)["q"])
    return dict(config=cfg, k=ks.tolist(), median_ul95=ul, asimov_q_exclusion_of_A0150=sig_band,
                asimov_q_discovery_A0150_fixed_k=disc)


def cmd_power(args):
    cfgs = []
    for label, days in EXPOSURES.items():
        for sh in (0.0, 0.01, 0.02):
            cfgs.append(dict(label=label, days=days, shape_sigma=sh))
    cfgs.append(dict(label="6yr_corr0.3", days=EXPOSURES["6yr"], shape_sigma=0.01, shape_corr=0.3))
    cfgs.append(dict(label="6yr_neutrino_conv", days=EXPOSURES["6yr"], shape_sigma=0.01, convention="neutrino"))
    with Pool(args.procs) as pool:
        res = pool.map(_power_worker, cfgs)
    dump("power.json", dict(description="Median expected (Asimov) one-sided 95% upper limits on the intrinsic amplitude and Asimov discovery q, profiled over phase and nuisances.",
                            band=BAND, results=res))


# ---------------------------------------------------------------------- toy-based power
POWER_K = (5.0, 10.0, 15.0, 20.0, 25.0)


def _ptoy_worker(task):
    try:
        cfg, seed = task
        m = make_model(cfg)
        rng = np.random.default_rng(seed)
        f = Fitter(m, toy_counts(m, rng), amax=1.0)
        nf = f.fit_null()
        Ag = np.round(np.arange(0, 0.1201, 0.0005), 6)
        uls = []
        for k in POWER_K:
            A, q = f.profile_amplitude(nf, k, Ag)
            uls.append(upper_limit(A, q, float(A[np.argmin(q)])))
        return dict(label=cfg["label"], ul=uls)
    except Exception as exc:
        return dict(error=repr(exc), seed=task[1])


def cmd_power_toys(args):
    tasks, s = [], PROTO["primary_test"]["seed"] * 1000
    for label, days in EXPOSURES.items():
        for _ in range(args.toys):
            s += 1
            tasks.append((dict(label=label, days=days), s))
    t0 = time.time()
    with Pool(args.procs) as pool:
        res = pool.map(_ptoy_worker, tasks, chunksize=2)
    errors = [r for r in res if "error" in r]
    out = {}
    for label in EXPOSURES:
        U = np.array([r["ul"] for r in res if r.get("label") == label])
        out[label] = dict(n=int(len(U)), k=list(POWER_K), median_ul95=np.median(U, axis=0).tolist(),
                          q16_ul95=np.quantile(U, 0.16, axis=0).tolist(), q84_ul95=np.quantile(U, 0.84, axis=0).tolist(),
                          prob_ul_below_band=(U < BAND[0]).mean(axis=0).tolist(),
                          prob_all5_k_excluded=float(np.mean((U < BAND[0]).all(axis=1))))
    dump("power_toys.json", dict(description="Toy-based expected one-sided 95% upper limits on A under the null (A = 0); the Asimov 'median' underestimates the typical limit in a phase-free amplitude search because the amplitude estimator is Rayleigh-like.",
                                  band=BAND, toys_per_exposure=args.toys, n_failed=len(errors), failures=errors,
                                  runtime_s=time.time() - t0, results=out))


# ---------------------------------------------------------------------- cross-checks
def cmd_crosscheck(args):
    out = {}
    # 1. Vacuum closed form vs numerical Hamiltonian diagonalisation
    E = np.linspace(1.8, 12, 2000)
    out["pee_vacuum_vs_numeric_maxabs"] = float(np.max(np.abs(oscillation.pee_vacuum(E, 52500, **oscillation.REFERENCE)
                                                             - oscillation.pee_matter(E, 52500, density=0.0, **oscillation.REFERENCE))))
    out["matter_effect_max_relative"] = float(np.max(np.abs(oscillation.pee_matter(E, 52500, **oscillation.REFERENCE)
                                                             / oscillation.pee_vacuum(E, 52500, **oscillation.REFERENCE) - 1)))
    # 2. Response-folded damping vs paper Eq. 14 on a flat spectrum
    edges = np.linspace(0.5, 14, 13501)
    cells = 0.5 * (edges[1:] + edges[:-1])
    reco = np.linspace(1.0, 12.0, 1101)
    R = detector.response_matrix(cells, reco)
    rc = 0.5 * (reco[1:] + reco[:-1])
    rows = []
    for k in (5, 10, 15, 20, 25, 30):
        base = R @ np.ones_like(cells)
        mod = R @ (1 + 0.015 * np.cos(k * np.log(cells)))
        frac = mod / base - 1
        for E0 in (2.0, 4.0, 8.0):
            sel = (rc > E0 * np.exp(-np.pi / k)) & (rc < E0 * np.exp(np.pi / k))
            X = np.column_stack([np.cos(k * np.log(rc[sel])), np.sin(k * np.log(rc[sel]))])
            c = np.linalg.lstsq(X, frac[sel], rcond=None)[0]
            sl = np.sqrt(0.033**2 / E0 + 0.01**2)
            rows.append(dict(k=k, E=E0, folded_Aeff=float(np.hypot(*c)), eq14_Aeff=float(0.015 * np.exp(-0.5 * k**2 * sl**2))))
    out["damping_eq14_vs_folded"] = rows
    # 3. Bin/cell integration convergence
    m1, m2 = ForwardModel(cell_width=0.01), ForwardModel(cell_width=0.0025)
    p = m1.nominal()
    out["cell_convergence_max_rel_spectrum"] = float(np.max(np.abs(m1.expected(p) / m2.expected(p) - 1)[m2.expected(p) > 1]))
    t1, t2 = m1.ghost_templates(p, 25.0), m2.ghost_templates(p, 25.0)
    out["cell_convergence_ghost_template_k25_max_abs_over_signal"] = float(np.max(np.abs(t1 - t2)) / np.max(m2.expected(p)))
    # 4. Linearised vs fully non-linear profile (noisy toys, 59.1 d)
    m = ForwardModel()
    rng = np.random.default_rng(99)
    lin = []
    for _ in range(args.toys):
        n = toy_counts(m, rng)
        f = Fitter(m, n)
        nf = f.fit_null()
        k = float(rng.uniform(5, 25))
        r = f.fit_k(nf, k)
        D, z = f.full_fit_at_k(k, nf.z, [r["c"], r["s"]])
        lin.append(dict(k=k, q_linearised=r["q_unconstrained"], q_full=float(nf.D - D),
                        A_linearised=r["A_unconstrained"], A_full=float(np.hypot(*z[-2:]))))
    out["linearised_vs_full"] = lin
    out["linearised_vs_full_max_abs_dq"] = float(max(abs(x["q_linearised"] - x["q_full"]) for x in lin))
    # 5. Independent Gaussian-covariance engine (analysis.py) vs Poisson engine, high-count Asimov
    import analysis  # repository root
    m6 = ForwardModel(days=EXPOSURES["6yr"], shape_sigma=0.0)
    p = m6.nominal()
    n = asimov_counts(m6, ghost=(0.015, 12.0, 1.0))
    f = Fitter(m6, n, amax=0.02)
    nf0 = Fitter(m6, asimov_counts(m6)).fit_null()  # nuisance templates at the truth
    J = nf0.J
    widths = np.where(f.pen_mask, 1.0, 30.0)  # free parameters: very wide Gaussian
    d = dict(observed=n.tolist(), signal_true=m6.signal_cells(p).tolist(), background_reco=m6.background(p).tolist(),
             energy_true_mev=m6.cell_centres.tolist(), response=m6.response(p).tolist(),
             covariance=np.diag(m6.expected(p)).tolist(), nuisance_templates=(J * widths).tolist())
    r_cov = analysis.scan(d, simulations=1)
    nf = f.fit_null()
    sc = f.scan(nf, K_PRIMARY)
    b = max(sc, key=lambda x: x["q"])
    out["poisson_vs_covariance_engine"] = dict(
        injected=dict(A=0.015, k=12.0, phi=1.0),
        poisson=dict(q=b["q"], k=b["k"], A=b["A"], phi=b["phi"]),
        covariance=dict(q=r_cov["delta_chi2"], k=r_cov["k"], A=r_cov["amplitude"], phi=r_cov["phase"]),
        note="covariance engine uses cell-midpoint templates and a fixed Gaussian statistical covariance; small differences are expected")
    dump("crosscheck.json", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("baseline"); b.add_argument("--toys", type=int, default=200)
    nl = sub.add_parser("nulls")
    nl.add_argument("--toys", type=int, default=PROTO["primary_test"]["null_toys"])
    nl.add_argument("--days", type=float, default=59.1)
    nl.add_argument("--shape-sigma", type=float, default=0.01)
    nl.add_argument("--convention", default="deposited")
    nl.add_argument("--amax", type=float, default=AMAX)
    nl.add_argument("--tag", default="")
    nl.add_argument("--procs", type=int, default=os.cpu_count())
    ij = sub.add_parser("injection"); ij.add_argument("--toys", type=int, default=20)
    ij.add_argument("--days", type=float, default=EXPOSURES["6yr"]); ij.add_argument("--procs", type=int, default=os.cpu_count())
    pw = sub.add_parser("power"); pw.add_argument("--procs", type=int, default=os.cpu_count())
    pt = sub.add_parser("power_toys"); pt.add_argument("--toys", type=int, default=60); pt.add_argument("--procs", type=int, default=os.cpu_count())
    cc = sub.add_parser("crosscheck"); cc.add_argument("--toys", type=int, default=10)
    a = ap.parse_args()
    dict(baseline=cmd_baseline, nulls=cmd_nulls, injection=cmd_injection, power=cmd_power, power_toys=cmd_power_toys, crosscheck=cmd_crosscheck)[a.cmd](a)


if __name__ == "__main__":
    main()
