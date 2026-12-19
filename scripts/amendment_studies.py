#!/usr/bin/env python
"""SYNTHETIC studies registered with protocol amendment v1.1 (audit items 4-8).

All outputs go to results/synthetic/amendment_v1.1/ with "data_kind": "synthetic".
No observed JUNO count is read: the 207.2-day configuration uses only the model inputs of
juno_wct.j207 (bin edges, non-linearity, resolution, background templates, post-fit predicted
signal), never the observed-count loader of juno_wct.j207.

Sub-commands
  mismatch     scan JUNO's own noise-free post-fit prediction with our model (model-mismatch floor)
  absorption   Fisher information retained by the ghost mode after profiling each nuisance group,
               over k = 1..35 (original region k <~ 20-30) and phases; Asimov non-linear spot checks
  nulls        null toys, J207 configuration, statistics for k in [5,25] and [5,30]; --set A|B
  calibration  independent calibration: thresholds from set A applied to set B (and vice versa)
  injection    injection/recovery over A in {1,1.5,2}% and k in 5..30 (J207)
  power        toy-based expected UL95 at 207.2 d (primary/original bands)
  sensitivity  dependence of projected limits on exposure, nuisance and covariance assumptions
"""
from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import sys
import time
from multiprocessing import Pool

import numpy as np
from scipy.stats import chi2, kstest, norm

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from juno_wct import j207  # noqa: E402
from juno_wct.fit import Fitter, asimov_counts, toy_counts  # noqa: E402
from juno_wct.forward import ForwardModel  # noqa: E402
from juno_wct.protocol import ROOT  # noqa: E402

OUT = os.path.join(ROOT, "results", "synthetic", "amendment_v1.1")
K_ALL = np.round(np.arange(5.0, 30.0001, 0.1), 6)  # superset grid; primary = k <= 25
AMAX = 0.03
SEED = 20261219
BAND_B = (0.0150, 0.0169)
BAND_ORIG = (0.010, 0.020)


def dump(name, obj):
    os.makedirs(OUT, exist_ok=True)
    obj = dict(data_kind="synthetic", observed_counts_read=False,
               generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), **obj)
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(obj, fh, indent=1)
    print("wrote", os.path.join(OUT, name))


_CACHE = {}


def model(cfg):
    key = json.dumps(cfg, sort_keys=True)
    if key not in _CACHE:
        c = dict(cfg)
        c.pop("label", None)
        kind = c.pop("kind", "j207")
        if kind == "j207":
            _CACHE[key] = j207.config(truth=c.pop("truth", True), **c)
        else:
            _CACHE[key] = ForwardModel(**c)
    return _CACHE[key]


def upper_limit(A, q, thr=2.71):
    i0 = int(np.argmin(q))
    idx = np.where((np.arange(A.size) > i0) & (q >= thr))[0]
    if idx.size == 0:
        return float("inf")
    i = idx[0]
    return float(A[i - 1] + (thr - q[i - 1]) * (A[i] - A[i - 1]) / (q[i] - q[i - 1]))


def interval(A, q, thr):
    inside = A[q <= thr]
    return [float(inside.min()), float(inside.max()) if inside.max() < A.max() else float("inf")]


# ---------------------------------------------------------------------------- mismatch
def cmd_mismatch(args):
    T = j207.templates()
    juno_pred = T["signal"] + sum(T[c] for c in j207.BKG)
    out = []
    for ks in (0.0, 2.0, 1.0, 0.75):
        m = j207.config(truth=True, knot_spacing=ks)
        f = Fitter(m, juno_pred, amax=AMAX)
        nf = f.fit_null()
        sc = f.scan(nf, K_ALL)
        q = np.array([r["q"] for r in sc])
        i = int(np.argmax(q))
        ip = int(np.argmax(np.where(K_ALL <= 25 + 1e-9, q, -1)))
        out.append(dict(knot_spacing_mev=ks, registered=(ks == j207.FLUX_KNOT_SPACING_MEV), null_deviance=nf.D,
                        converged=bool(nf.converged), T_primary=float(q[ip]), k_primary=float(K_ALL[ip]),
                        A_primary=sc[ip]["A"], T_orig30=float(q[i]), k_orig30=float(K_ALL[i]), A_orig30=sc[i]["A"],
                        q_curve_k_step1=q[::10].round(4).tolist()))
        print(out[-1]["knot_spacing_mev"], out[-1]["T_primary"], out[-1]["A_primary"])
    dump("model_mismatch.json", dict(
        description="Noise-free 'data' = JUNO post-fit predicted signal + backgrounds (Fig. 3a templates, a model input). "
                    "Fitted with this pipeline's forward model; any q > 0 is spurious structure from model mismatch.",
        k_grid_step1=K_ALL[::10].tolist(), results=out))


# ---------------------------------------------------------------------------- absorption
GROUPS = {
    "oscillation (free + constrained)": ["sin2_th12", "dm2_21", "dm2_31", "sin2_th13"],
    "normalisation": ["norm"],
    "energy scale + non-linearity": ["s0", "s1"],
    "resolution": ["res_scale"],
    "backgrounds": None,  # all b_* parameters
    "reactor fine structure (GP modes)": "eta",
}


def _fisher_parts(m):
    f = Fitter(m, asimov_counts(m), amax=1.0)
    nf = f.fit_null()
    w = 1.0 / nf.mu
    return f, nf, w


def _retained(f, nf, w, k, idx_prof):
    T = f.m.ghost_templates(f.m.to_params(nf.z[: f.nu]), k)
    J = nf.J[:, idx_prof]
    Pm = np.diag(f.pen_mask[idx_prof].astype(float))
    Igg = (T.T * w) @ T
    if J.shape[1]:
        Inn = (J.T * w) @ J + Pm
        Ing = (J.T * w) @ T
        Ip = Igg - Ing.T @ np.linalg.solve(Inn, Ing)
    else:
        Ip = Igg
    return Igg, Ip


PHIS = np.linspace(0, np.pi, 180, endpoint=False)  # phase and phase+pi give the same ratio


def cmd_absorption(args):
    ks = np.round(np.arange(1.0, 35.0001, 0.5), 6)
    configs = {"J207 (207.2 d, JUNO-like inputs, 1 MeV flux spline)": dict(kind="j207"),
               "synthetic design, 6 yr": dict(kind="synthetic", days=6 * 365.25),
               "synthetic design, 59.1 d": dict(kind="synthetic", days=59.1)}
    res = {}
    for label, cfg in configs.items():
        m = model(cfg)
        f, nf, w = _fisher_parts(m)
        names = f.names
        groups = {}
        for g, sel in GROUPS.items():
            if sel == "eta":
                idx = list(range(f.nu, f.dim))
            elif sel is None:
                idx = [i for i, n in enumerate(names) if n.startswith("b_")]
            else:
                idx = [names.index(n) for n in sel]
            groups[g] = idx
        all_idx = list(range(f.dim))
        rows = []
        for k in ks:
            Igg, Ip = _retained(f, nf, w, k, all_idx)
            ev0 = np.linalg.eigvalsh(Igg)
            evp = np.linalg.eigvalsh(Ip)
            # per-phase retention u^T Ip u / u^T Igg u for u = (cos phi, -sin phi); <= 1 since Ip <= Igg
            U = np.column_stack([np.cos(PHIS), -np.sin(PHIS)])
            ratio = np.einsum("ij,jk,ik->i", U, Ip, U) / np.einsum("ij,jk,ik->i", U, Igg, U)
            row = dict(k=float(k),
                       sigmaA_fixed=float(1 / np.sqrt(np.mean(ev0))),  # phase-averaged 1-sigma on A (Fisher)
                       sigmaA_profiled=float(1 / np.sqrt(max(np.mean(evp), 1e-30))),
                       retained_fraction_mean=float(np.trace(Ip) / np.trace(Igg)),
                       retained_fraction_worst_phase=float(ratio.min()),
                       retained_fraction_best_phase=float(ratio.max()))
            # one group profiled at a time; and all-but-one (leave-one-out) to attribute losses
            row["only_group_profiled"] = {g: float(np.trace(_retained(f, nf, w, k, idx)[1]) / np.trace(Igg)) for g, idx in groups.items()}
            row["all_but_group_profiled"] = {g: float(np.trace(_retained(f, nf, w, k, [i for i in all_idx if i not in idx])[1]) / np.trace(Igg))
                                             for g, idx in groups.items()}
            for A in (0.01, 0.015, 0.02):
                row[f"asimov_q_profiled_A{A}"] = float(A**2 * np.trace(Ip) / 2)  # phase-averaged Asimov q
                row[f"asimov_q_fixed_A{A}"] = float(A**2 * np.trace(Igg) / 2)
            rows.append(row)
        # non-linear spot checks: injected Asimov, full profiled scan fit at the true k
        spots = []
        for k in (5.0, 10.0, 15.0, 20.0, 25.0, 30.0):
            for A in (0.01, 0.015, 0.02):
                for phi in (0.0, np.pi / 2, np.pi):
                    n = asimov_counts(m, ghost=(A, k, phi))
                    ff = Fitter(m, n, amax=1.0)
                    nn = ff.fit_null()
                    r = ff.fit_k(nn, k)
                    spots.append(dict(k=k, A_true=A, phi_true=float(phi), A_hat=r["A"], phi_hat=r["phi"], q=r["q"],
                                      q_linear_fisher_phase_avg=float(A**2 * np.trace(_retained(f, nf, w, k, all_idx)[1]) / 2)))
        res[label] = dict(rows=rows, nonlinear_spot_checks=spots, n_nuisances=f.dim)
        print(label, "done")
    dump("absorption.json", dict(
        description="How much of an injected log-periodic modulation survives nuisance profiling. retained_fraction = "
                    "Fisher information on (A cos phi, A sin phi) after profiling / before profiling (1 = nothing absorbed, "
                    "0 = fully absorbed). Phase-averaged (trace) and extreme-phase (eigenvalue) values. Asimov q values give the "
                    "expected local significance of a true signal with all nuisances profiled vs fixed at truth.",
        groups={g: (v if isinstance(v, (list, type(None))) else v) for g, v in GROUPS.items()},
        original_region=dict(A=list(BAND_ORIG), k_max=[20, 30]), appendix_b=dict(A=list(BAND_B), k=[5, 25]),
        results=res))


# ---------------------------------------------------------------------------- nulls
def _null_worker(task):
    cfg, seed = task
    try:
        m = model(cfg)
        rng = np.random.default_rng(seed)
        f = Fitter(m, toy_counts(m, rng), amax=AMAX)
        nf = f.fit_null()
        sc = f.scan(nf, K_ALL)
        q = np.array([r["q"] for r in sc])
        prim = K_ALL <= 25 + 1e-9
        ip = int(np.argmax(np.where(prim, q, -1)))
        io = int(np.argmax(q))
        return dict(seed=seed, T=float(q[ip]), T30=float(q[io]), k_hat=float(K_ALL[ip]), A_hat=sc[ip]["A"],
                    k_hat30=float(K_ALL[io]), A_hat30=sc[io]["A"], q_k15=float(q[np.argmin(np.abs(K_ALL - 15))]),
                    converged=bool(nf.converged), q_curve=q[::5].round(4).tolist() if seed % 25 == 0 else None)
    except Exception as exc:
        return dict(error=repr(exc), seed=seed)


def cmd_nulls(args):
    base = {"A": SEED * 100 + 1_000_000, "B": SEED * 100 + 5_000_000}[args.set]
    cfg = dict(kind="j207", days=args.days)
    seeds = [base + i for i in range(args.toys)]
    t0 = time.time()
    with Pool(args.procs) as pool:
        res = pool.map(_null_worker, [(cfg, s) for s in seeds], chunksize=2)
    err = [r for r in res if "error" in r]
    ok = [r for r in res if "error" not in r]
    T = np.array([r["T"] for r in ok])
    T30 = np.array([r["T30"] for r in ok])
    dump(f"nulls_j207_{args.days:g}d_set{args.set}.json", dict(
        config=cfg, set=args.set, seed_range=[seeds[0], seeds[-1]], n_toys=len(ok), n_failed=len(err), failures=err,
        runtime_s=time.time() - t0, converged_fraction=float(np.mean([r["converged"] for r in ok])),
        k_grid=dict(min=5.0, max=30.0, step=0.1), primary="k in [5,25]", orig="k in [5,30]",
        T=T.round(6).tolist(), T30=T30.round(6).tolist(), q_k15=[r["q_k15"] for r in ok],
        k_hat=[r["k_hat"] for r in ok], A_hat=[r["A_hat"] for r in ok], k_hat30=[r["k_hat30"] for r in ok],
        A_hat30=[r["A_hat30"] for r in ok],
        q_curves=[r["q_curve"] for r in ok if r["q_curve"] is not None],
        T_quantiles={str(p): float(np.quantile(T, p)) for p in (0.5, 0.9, 0.95, 0.99)},
        T30_quantiles={str(p): float(np.quantile(T30, p)) for p in (0.5, 0.9, 0.95, 0.99)}))


# ---------------------------------------------------------------------------- calibration
def _p_emp(sample, t):
    s = np.sort(sample)
    return (1.0 + (s.size - np.searchsorted(s, t, side="left"))) / (1.0 + s.size)


def gv_anchored(sample, u0=1.0, alpha_anchor=0.05):
    """Gross-Vitells p(u) = P(chi2_2 > u) + N exp(-(u-u0)/2), N fixed by the empirical (1-alpha) quantile."""
    u_a = float(np.quantile(sample, 1 - alpha_anchor))
    N = (alpha_anchor - chi2.sf(u_a, 2)) / np.exp(-(u_a - u0) / 2)
    return (lambda u: np.minimum(1.0, chi2.sf(u, 2) + N * np.exp(-(np.asarray(u) - u0) / 2))), float(N), u_a


def _calib(cal, tst, label):
    alphas = (0.32, 0.10, 0.05, 0.01, 0.00135)
    p_tst = np.array([_p_emp(cal, t) for t in tst])
    gv, N, ua = gv_anchored(cal)
    us = np.linspace(0.5, 60, 11901)
    thr_emp = {str(a): float(np.quantile(cal, 1 - a)) for a in alphas if a * cal.size >= 10}
    thr_gv = {str(a): float(us[np.argmax(gv(us) <= a)]) for a in alphas}
    fpr_emp = {a: float(np.mean(tst >= t)) for a, t in thr_emp.items()}
    fpr_gv = {a: float(np.mean(tst >= t)) for a, t in thr_gv.items()}
    se = {a: float(np.sqrt(float(a) * (1 - float(a)) / tst.size)) for a in map(str, alphas)}
    ks = kstest(p_tst, "uniform")
    # Gross-Vitells p for the test set vs empirical test-set exceedance, in the tail
    tail = {str(t): dict(gv_p_from_cal=float(gv(t)), empirical_fraction_test=float(np.mean(tst >= t))) for t in (6, 8, 10, 12, 14)}
    return dict(direction=label, n_cal=int(cal.size), n_test=int(tst.size), thresholds_empirical=thr_emp,
                thresholds_gv_anchored=thr_gv, gv_N=N, gv_anchor_T95=ua, test_exceedance_at_empirical=fpr_emp,
                test_exceedance_at_gv=fpr_gv, binomial_se=se, ks_uniform_p_values=dict(stat=float(ks.statistic), p=float(ks.pvalue)),
                p_value_histogram_test=np.histogram(p_tst, bins=10, range=(0, 1))[0].tolist(), gv_tail_check=tail)


def cmd_calibration(args):
    A = json.load(open(os.path.join(OUT, f"nulls_j207_{args.days:g}d_setA.json")))
    B = json.load(open(os.path.join(OUT, f"nulls_j207_{args.days:g}d_setB.json")))
    out = {}
    for stat in ("T", "T30"):
        a, b = np.array(A[stat]), np.array(B[stat])
        out[stat] = dict(A_to_B=_calib(a, b, "thresholds from set A, tested on set B"),
                         B_to_A=_calib(b, a, "thresholds from set B, tested on set A"),
                         two_sample_ks=dict(zip(("stat", "p"), map(float, __import__("scipy.stats").stats.ks_2samp(a, b)))))
    dump(f"calibration_j207_{args.days:g}d.json", dict(
        description="Independent calibration of the global significance: thresholds and Gross-Vitells extrapolation are built from one "
                    "toy set and evaluated on a statistically independent set (disjoint seeds). Calibrated if the test-set exceedance "
                    "fraction matches alpha within binomial errors and the p-values are uniform.",
        set_A_seeds=A["seed_range"], set_B_seeds=B["seed_range"], results=out))


# ---------------------------------------------------------------------------- injection
def _inj_worker(task):
    cfg, A, k, seed = task
    try:
        m = model(cfg)
        rng = np.random.default_rng(seed)
        phi = float(rng.uniform(0, 2 * np.pi))
        f = Fitter(m, toy_counts(m, rng, ghost=(A, k, phi)), amax=AMAX)
        nf = f.fit_null()
        sc = f.scan(nf, K_ALL)
        q = np.array([r["q"] for r in sc])
        prim = K_ALL <= 25 + 1e-9
        ip = int(np.argmax(np.where(prim, q, -1)))
        io = int(np.argmax(q))
        f.amax = 1.0
        Ag = np.round(np.arange(0, 0.1001, 0.0005), 6)
        Aq, qq = f.profile_amplitude(nf, k, Ag)
        rt = f.fit_k(nf, k)
        return dict(A=A, k=k, phi=phi, seed=seed, T=float(q[ip]), T30=float(q[io]), k_hat=float(K_ALL[ip]), k_hat30=float(K_ALL[io]),
                    A_hat_true_k=rt["A"], q_true_k=rt["q"], ul95_true_k=upper_limit(Aq, qq), ci68_true_k=interval(Aq, qq, 1.0),
                    ci95_true_k=interval(Aq, qq, 3.84))
    except Exception as exc:
        return dict(error=repr(exc), A=A, k=k, seed=seed)


def cmd_injection(args):
    cfg = dict(kind="j207", days=args.days)
    tasks, s = [], SEED * 100 + 9_000_000
    for A in (0.01, 0.015, 0.02):
        for k in (5.0, 10.0, 15.0, 20.0, 25.0, 30.0):
            for _ in range(args.toys):
                s += 1
                tasks.append((cfg, A, k, s))
    t0 = time.time()
    with Pool(args.procs) as pool:
        res = pool.map(_inj_worker, tasks, chunksize=1)
    err = [r for r in res if "error" in r]
    ok = [r for r in res if "error" not in r]
    cal = {}
    for fn in ("nulls_j207_207.2d_setA.json",):
        p = os.path.join(OUT, fn)
        if os.path.exists(p):
            d = json.load(open(p))
            cal = dict(T95=float(np.quantile(d["T"], 0.95)), T95_30=float(np.quantile(d["T30"], 0.95)))
    summ = []
    for A in (0.01, 0.015, 0.02):
        for k in (5.0, 10.0, 15.0, 20.0, 25.0, 30.0):
            r = [x for x in ok if x["A"] == A and x["k"] == k]
            if not r:
                continue
            ah = np.array([x["A_hat_true_k"] for x in r])
            c68 = np.mean([x["ci68_true_k"][0] <= A <= x["ci68_true_k"][1] for x in r])
            c95 = np.mean([x["ci95_true_k"][0] <= A <= x["ci95_true_k"][1] for x in r])
            ulc = np.mean([x["ul95_true_k"] >= A for x in r])
            stat = "T" if k <= 25 else "T30"
            thr = cal.get("T95" if k <= 25 else "T95_30", float("nan"))
            summ.append(dict(A=A, k=k, n=len(r), A_hat_median=float(np.median(ah)), A_hat_mean=float(ah.mean()),
                             A_hat_bias_rel=float(ah.mean() / A - 1), coverage68=float(c68), coverage95=float(c95), ul95_coverage=float(ulc),
                             median_q_true_k=float(np.median([x["q_true_k"] for x in r])),
                             frac_global_T_above_null_T95=float(np.mean([x[stat] >= thr for x in r])) if np.isfinite(thr) else None,
                             frac_k_hat_within_1=float(np.mean([abs((x["k_hat"] if k <= 25 else x["k_hat30"]) - k) <= 1 for x in r]))))
    dump(f"injection_j207_{args.days:g}d.json", dict(config=cfg, toys_per_point=args.toys, n_failed=len(err), failures=err,
                                                     runtime_s=time.time() - t0, null_thresholds_used=cal, summary=summ, toys=ok))


# ---------------------------------------------------------------------------- power
POWER_K = (5.0, 7.5, 10.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0, 27.5, 30.0)


def _ptoy(task):
    cfg, seed = task
    try:
        m = model(cfg)
        rng = np.random.default_rng(seed)
        f = Fitter(m, toy_counts(m, rng), amax=1.0)
        nf = f.fit_null()
        Ag = np.round(np.arange(0, 0.1501, 0.0005), 6)
        return dict(label=cfg.get("label", ""), ul=[upper_limit(*f.profile_amplitude(nf, k, Ag)) for k in POWER_K])
    except Exception as exc:
        return dict(error=repr(exc), seed=seed)


def _summ_ul(U):
    return dict(n=int(len(U)), k=list(POWER_K), median_ul95=np.median(U, axis=0).tolist(),
                q16=np.quantile(U, 0.16, axis=0).tolist(), q84=np.quantile(U, 0.84, axis=0).tolist(),
                prob_ul_below_1p50=(U < BAND_B[0]).mean(axis=0).tolist(), prob_ul_below_1p00=(U < BAND_ORIG[0]).mean(axis=0).tolist())


def cmd_power(args):
    cfg = dict(kind="j207", days=args.days, label="j207")
    tasks = [(cfg, SEED * 100 + 13_000_000 + i) for i in range(args.toys)]
    with Pool(args.procs) as pool:
        res = pool.map(_ptoy, tasks, chunksize=1)
    err = [r for r in res if "error" in r]
    U = np.array([r["ul"] for r in res if "error" not in r])
    dump(f"power_j207_{args.days:g}d.json", dict(config=cfg, n_failed=len(err), failures=err, **_summ_ul(U),
                                                 note="Toy-based expected one-sided 95% UL on A under A = 0 (J207 configuration)."))


# ---------------------------------------------------------------------------- sensitivity
def _asimov_ul(task):
    label, cfg = task
    m = model(cfg)
    f = Fitter(m, asimov_counts(m), amax=1.0)
    nf = f.fit_null()
    Ag = np.round(np.arange(0, 0.1501, 0.0002), 6)
    out = []
    for k in POWER_K:
        A, q = f.profile_amplitude(nf, k, Ag)
        out.append(upper_limit(A, q))
    return dict(label=label, config=cfg, asimov_ul95=out)


def cmd_sensitivity(args):
    six = 6 * 365.25
    V = {
        "baseline: synthetic design 6 yr (sigma_GP 1%, 0.15 MeV)": dict(kind="synthetic", days=six),
        "GP sigma 0 (no reactor fine structure)": dict(kind="synthetic", days=six, shape_sigma=0.0),
        "GP sigma 0.5%": dict(kind="synthetic", days=six, shape_sigma=0.005),
        "GP sigma 2%": dict(kind="synthetic", days=six, shape_sigma=0.02),
        "GP correlation 0.10 MeV": dict(kind="synthetic", days=six, shape_corr_mev=0.10),
        "GP correlation 0.30 MeV": dict(kind="synthetic", days=six, shape_corr_mev=0.30),
        "GP correlation 0.60 MeV": dict(kind="synthetic", days=six, shape_corr_mev=0.60),
        "resolution a=2.91% (J207 fit) instead of 3.3%": dict(kind="synthetic", days=six, res=dict(a=0.0291, b=0.0103, c=0.0095)),
        "J207 inputs scaled to 6 yr (1 MeV flux spline)": dict(kind="j207", days=six),
        "J207 inputs scaled to 6 yr, GP sigma 0.5%": dict(kind="j207", days=six, shape_sigma=0.005),
        "J207 inputs scaled to 6 yr, GP sigma 2%": dict(kind="j207", days=six, shape_sigma=0.02),
        "J207 inputs, 207.2 d": dict(kind="j207"),
        "synthetic design, 207.2 d": dict(kind="synthetic", days=207.2),
        "synthetic design, 10 yr": dict(kind="synthetic", days=10 * 365.25),
    }
    with Pool(args.procs) as pool:
        res = pool.map(_asimov_ul, list(V.items()))
    # toy/Asimov ratio from existing toy studies (median toy UL / Asimov UL) to translate Asimov numbers
    ratio = None
    pt = os.path.join(ROOT, "results", "synthetic", "power_toys.json")
    pw = os.path.join(ROOT, "results", "synthetic", "power.json")
    if os.path.exists(pt) and os.path.exists(pw):
        toys = json.load(open(pt))["results"].get("6yr")
        ratio = dict(source="results/synthetic/power_toys.json (6yr toys) vs this study's Asimov baseline", toy_median_6yr=toys["median_ul95"] if toys else None)
    dump("sensitivity.json", dict(
        description="Projected one-sided 95% upper limits (Asimov, A = 0) under alternative simulated inputs, nuisance assumptions and "
                    "covariance structures. Asimov limits are biased LOW for a phase-profiled amplitude (toy medians are ~1.3-1.7x higher, "
                    "see power_toys.json); use them for RELATIVE dependence only. None of these is a measured experimental limitation.",
        k=list(POWER_K), variants=res, toy_reference=ratio))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("mismatch")
    sub.add_parser("absorption")
    n = sub.add_parser("nulls"); n.add_argument("--set", choices=["A", "B"], required=True); n.add_argument("--toys", type=int, default=2000)
    n.add_argument("--days", type=float, default=207.2); n.add_argument("--procs", type=int, default=os.cpu_count())
    c = sub.add_parser("calibration"); c.add_argument("--days", type=float, default=207.2)
    i = sub.add_parser("injection"); i.add_argument("--toys", type=int, default=40); i.add_argument("--days", type=float, default=207.2)
    i.add_argument("--procs", type=int, default=os.cpu_count())
    p = sub.add_parser("power"); p.add_argument("--toys", type=int, default=200); p.add_argument("--days", type=float, default=207.2)
    p.add_argument("--procs", type=int, default=os.cpu_count())
    s = sub.add_parser("sensitivity"); s.add_argument("--procs", type=int, default=os.cpu_count())
    a = ap.parse_args()
    {"mismatch": cmd_mismatch, "absorption": cmd_absorption, "nulls": cmd_nulls, "calibration": cmd_calibration,
     "injection": cmd_injection, "power": cmd_power, "sensitivity": cmd_sensitivity}[a.cmd](a)


if __name__ == "__main__":
    main()
