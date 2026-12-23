#!/usr/bin/env python
"""Pre-unblinding studies for amendment v1.2 on the OFFICIAL JUNO 207.2-day model inputs.

Every spectrum generated here is SYNTHETIC (Asimov or Poisson toys built from the official
prediction).  The observed counts are never read: juno_wct.official.load() skips the Nobs column
and observed_counts() refuses callers other than the frozen scorer.

Subcommands (outputs under results/synthetic/amendment_v1.2/, all with observed_counts_read=False):
  verify       J207 third-party and v1 synthetic inputs vs the official release (model columns only)
  absorption   Fisher-information retention of the ghost mode, stage by stage
               (stat -> +pulls -> +C_sys -> +bin-to-bin), per phase, plus covariance-scale and
               TAO-segment proxy variants
  nulls --set S1|S2|S3   null toys at the released best-fit point (S1, S2: global-observable
               ensemble, independent seeds; S3: prior-truth ensemble), T, T30, UL95(k)
  calibration  thresholds from S1, exceedance and KS comparisons in S2 and S3
  injection    injected ghost modes over the original region (A 1-2 %, k 5-30, random phase)
  sensitivity  Asimov sigma_A / UL95 vs exposure and covariance assumptions (forecasts, not limits)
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
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from juno_wct import official as O  # noqa: E402
from juno_wct.protocol import ROOT  # noqa: E402

OUT = os.path.join(ROOT, "results", "synthetic", "amendment_v1.2")
K_ALL = np.round(np.arange(5.0, 30.0001, 0.1), 6)
K_UL = np.round(np.arange(5.0, 30.0001, 0.5), 6)
A_GRID = np.round(np.arange(0, 0.150001, 0.0005), 6)
AMAX = 0.03
SEEDS = {"S1": 2026121931_000000, "S2": 2026121935_000000, "S3": 2026121939_000000}
ENSEMBLE = {"S1": "global_obs", "S2": "global_obs", "S3": "prior_truth"}
SEED_INJ = 2026121943_000000
LABEL = dict(data_kind="synthetic", observed_counts_read=False,
             note="SYNTHETIC: toys/Asimov spectra built from the official JUNO 207.2-day prediction; no observed counts used")

_M = {}


def model(**kw):
    key = json.dumps(kw, sort_keys=True)
    if key not in _M:
        _M[key] = O.OfficialModel(**kw)
    return _M[key]


def dump(name, obj):
    os.makedirs(OUT, exist_ok=True)
    obj = dict(LABEL, generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), **obj)
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(obj, fh, indent=1)
    print("wrote", os.path.join(OUT, name))


def stats_from_fit(f, with_ul=True):
    sc = f.scan(K_ALL, AMAX)
    q = np.array([r["q"] for r in sc])
    prim = K_ALL <= 25 + 1e-9
    ip = int(np.argmax(np.where(prim, q, -1)))
    io = int(np.argmax(q))
    out = dict(T=float(q[ip]), k_hat=float(K_ALL[ip]), A_hat=sc[ip]["A"], T30=float(q[io]), k_hat30=float(K_ALL[io]),
               A_hat30=sc[io]["A"], at_bound=bool(sc[ip]["at_boundary"]), chi2_null=f.chi2_null, converged=bool(f.converged))
    if with_ul:
        ul = []
        for k in K_UL:
            A, qq = f.profile_amplitude(k, A_GRID, nphi=360)
            ul.append(O.ul_from_profile(A, qq))
        out["ul95"] = ul
    return out


# ------------------------------------------------------------------ verify
def cmd_verify(a):
    from juno_wct import j207
    m = model()
    R = m.inp["released"]
    out = {}
    # bins
    e_j = j207.edges()
    out["bins"] = dict(official_n=int(m.nb), j207_n=int(e_j.size - 1), max_edge_diff_mev=float(np.max(np.abs(e_j - m.inp["edges"]))) if e_j.size == m.inp["edges"].size else None,
                       official_range=[float(m.inp["edges"][0]), float(m.inp["edges"][-1])])
    # exposure and totals
    sig = float(R["Npred_signal"].sum())
    bkg = m.inp["bkg_post"].sum(axis=1)
    out["exposure"] = dict(live_days_official=O.LIVE_DAYS, live_days_j207=j207.LIVE_DAYS, live_days_v1_design=59.1)
    out["signal"] = dict(official_postfit_total=sig, official_cpd=sig / O.LIVE_DAYS, v1_design_cpd=47.0,
                         v1_over_official=47.0 / (sig / O.LIVE_DAYS))
    T = j207.templates()
    j207_sig = float(np.sum(T["signal"]))
    out["signal"]["j207_template_total"] = j207_sig
    out["signal"]["j207_over_official"] = j207_sig / sig
    # signal shape per bin (J207 template vs official post-fit signal)
    if e_j.size == m.inp["edges"].size:
        out["signal"]["max_rel_bin_diff_j207_vs_official"] = float(np.max(np.abs(T["signal"] - R["Npred_signal"]) / np.maximum(R["Npred_signal"], 1)))
    out["backgrounds_cpd_postfit"] = {b: float(v / O.LIVE_DAYS) for b, v in zip(O.BKG_NAMES, bkg)}
    out["backgrounds_cpd_prefit"] = dict(zip(O.BKG_NAMES, map(float, O.BKG_PREFIT)))
    out["background_total_cpd"] = dict(official_postfit=float(bkg.sum() / O.LIVE_DAYS), official_prefit=float(O.BKG_PREFIT.sum()), v1_design=2.9)
    comp = {}
    jmap = {"Li9He8": ["Li9"], "geo": ["GeoNu"], "world_reac": ["WorldRea"], "BiPo214": ["Bi214"], "other": ["Acc", "Fn", "DoubleN", "AlphaN", "Atm"]}
    for jn, ons in jmap.items():
        o = sum(m.inp["bkg_post"][O.BKG_NAMES.index(n)] for n in ons)
        jt = np.asarray(T[jn])
        comp[jn] = dict(j207_total=float(jt.sum()), official_total=float(o.sum()), ratio=float(jt.sum() / o.sum()),
                        max_abs_bin_diff=float(np.max(np.abs(jt - o))) if jt.shape == o.shape else None)
    out["background_templates_j207_vs_official"] = comp
    # cores
    out["cores"] = dict(official=[dict(name=n, L_km=float(L / 1e3)) for n, L in zip(m.inp["core_names"], m.L)],
                        j207=[dict(GW=p, L_km=L) for p, L in j207.CORES_J207],
                        note="official release has 11 effective cores incl. Fangchenggang (411 km) and Taipingling (261.4 km); "
                             "J207 and v1 models omit these two")
    # priors
    out["priors"] = dict(official={b: s for b, s in zip(O.BKG_NAMES, O.BKG_SIGMA)},
                         j207={v[0]: v[1] for v in j207.BKG.values()},
                         note="official priors are on PRE-FIT rates (Table 1); J207 applied relative widths around post-fit totals")
    # oscillation reference
    out["oscillation"] = dict(official_released=O.RELEASED_POINT["NO"], j207_restated=dict(j207.BEST_FIT_RESTATED, dm2_31=j207.dm2_31_restated()))
    # reproduction of the released prediction by the independent model
    p = m.released_point()
    S = m.signal(p)
    B = m.bkg_components(p).sum(axis=0)
    out["independent_reproduction"] = dict(
        signal_total=float(S.sum()), released_signal_total=sig,
        signal_max_rel_dev=float(np.max(np.abs(S - R["Npred_signal"])) / R["Npred_signal"].max()),
        background_max_abs_dev=float(np.max(np.abs(B - (R["Npred_best_fit"] - R["Npred_signal"])))),
        unosc_max_rel_dev=float(np.max(np.abs((1 + p["a_D"]) * (m.K @ m.flux.sum(0)) - R["Npred_unosc"])) / R["Npred_unosc"].max()),
        b2b_total_events2=float(m.b2b_var(p).sum()), b2b_total_note=138.93,
        csys_trace=float(np.trace(m.Csys)), csys_effective_rank=int((np.linalg.eigvalsh(m.Csys) > 1e-6 * np.linalg.eigvalsh(m.Csys)[-1]).sum()))
    # detector response: mean and width of the official response-matrix columns vs the J207 inputs
    from juno_wct import reactor
    x, nl = j207.nl_curve()
    rr = j207.resolution_fit()
    det = []
    E, w = m.inp["Ec"], m.inp["Ewid"]
    for en in (2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0):
        j = int(np.argmin(np.abs(m.enu - en)))
        pdf = m.K[:, j] / m.K[:, j].sum()
        mean = float((pdf * E).sum())
        sd = float(np.sqrt((pdf * (E - mean) ** 2).sum() - (pdf * w**2 / 12).sum()))
        ed = m.enu[j] - reactor.PROMPT_OFFSET
        ed_recoil = ed - (m.enu[j] - reactor.DELTA_NP) * m.enu[j] / 939.565  # mean neutron recoil (approx.)
        ev = float(np.interp(ed, x, nl) * ed)
        ev_r = float(np.interp(ed_recoil, x, nl) * ed_recoil)
        sj = float(ev * np.sqrt(rr["a"] ** 2 / ev + rr["b"] ** 2 + rr["c"] ** 2 / ev**2))
        det.append(dict(E_nu=float(m.enu[j]), official_mean_prompt=mean, official_sd_prompt=sd, j207_Evis_no_recoil=ev,
                        j207_Evis_with_mean_recoil=ev_r, j207_sigma=sj, rel_mean_diff_no_recoil=(ev - mean) / mean,
                        rel_mean_diff_with_recoil=(ev_r - mean) / mean, sigma_ratio_official_over_j207=sd / sj))
    out["detector_response_check"] = dict(rows=det, note="official column moments include IBD kinematics (recoil, angle), C-14 pile-up and "
                                                         "bin-width correction w^2/12; J207 = Fig. 1b non-linearity and Fig. 2b resolution")
    dump("input_verification.json", dict(results=out))


# ------------------------------------------------------------------ absorption
def fisher_cs(m, p, k, V, profile, mu):
    T = m.ghost_templates(p, [k])[0]
    W = np.linalg.inv(V)
    Iaa = T.T @ W @ T
    if not profile:
        return Iaa
    f = O.Fit(m, mu)
    J = m.jacobian(p) * f.sc[None, :]
    Ps = f.P * np.outer(f.sc, f.sc)
    Hdd = J.T @ W @ J + Ps
    Hda = J.T @ W @ T
    return Iaa - Hda.T @ np.linalg.solve(Hdd, Hda)


def phase_info(I):
    phis = np.linspace(0, np.pi, 180, endpoint=False)
    u = np.column_stack([np.cos(phis), -np.sin(phis)])
    return np.einsum("ij,jk,ik->i", u, I, u)


def cmd_absorption(a):
    m = model()
    p = m.released_point()
    mu = m.expected(p)
    stat = np.diag(mu) + 1e-10 * np.eye(m.nb)  # Asimov: CNP(mu, mu) = mu
    b2b = np.diag(m.b2b_var(p))
    ks = np.round(np.arange(5.0, 30.0001, 0.5), 6)
    stages = {"stat_only_fixed": (stat, False), "stat_pulls_profiled": (stat, True),
              "stat_csys_profiled": (stat + m.Csys, True), "official_full": (stat + m.Csys + b2b, True),
              "official_csys_x0.5": (stat + 0.5 * m.Csys + b2b, True), "official_csys_x2": (stat + 2 * m.Csys + b2b, True),
              "official_b2b_x2": (stat + m.Csys + 2 * b2b, True)}
    res = {s: dict(mean=[], min=[], max=[], sigma_A=[]) for s in stages}
    for k in ks:
        base = phase_info(fisher_cs(m, p, k, stat, False, mu))
        for s, (V, prof) in stages.items():
            I = fisher_cs(m, p, k, V, prof, mu)
            pi = phase_info(I)
            r = pi / base
            res[s]["mean"].append(float(pi.mean() / base.mean()))
            res[s]["min"].append(float(r.min()))
            res[s]["max"].append(float(r.max()))
            res[s]["sigma_A"].append(float(np.sqrt(np.trace(np.linalg.inv(I)) / 2)))
    # TAO-segment proxy: a modulation common to TAO/Daya Bay and JUNO would be partly absorbed by the
    # nineteen segment normalisations of the near-detector flux fit.  Segment boundaries are not
    # released; proxy = 19 equal-width segments in E_nu over 1.8-8.0 MeV (ASSUMPTION), plus 10 and 30.
    proxy = {}
    a0 = m.arrival(p)
    for nseg in (10, 19, 30):
        edges = np.linspace(1.8, 8.0, nseg + 1)
        Bm = np.zeros((m.enu.size, nseg + 1))
        idx = np.clip(np.searchsorted(edges, m.enu) - 1, 0, nseg)
        Bm[np.arange(m.enu.size), idx] = 1.0  # last column: everything above 8 MeV
        SB = (1 + p["a_D"]) * (m.K @ (a0[:, None] * Bm))  # segment templates in prompt bins
        V = stat + m.Csys + b2b
        W = np.linalg.inv(V)
        f = O.Fit(m, mu)
        J = np.hstack([m.jacobian(p) * f.sc[None, :], SB])
        Ps = np.zeros((J.shape[1],) * 2)
        Ps[: len(m.names), : len(m.names)] = f.P * np.outer(f.sc, f.sc)
        Hdd = J.T @ W @ J + Ps
        ret = []
        for k in ks:
            T = m.ghost_templates(p, [k])[0]
            Iaa = T.T @ W @ T
            Hda = J.T @ W @ T
            I = Iaa - Hda.T @ np.linalg.solve(Hdd, Hda)
            base = phase_info(fisher_cs(m, p, k, stat, False, mu))
            ret.append(float(phase_info(I).mean() / base.mean()))
        proxy[f"{nseg}_segments_free"] = ret
    dump("absorption.json", dict(k=ks.tolist(), stages=res, tao_segment_proxy=proxy,
                                 definitions=dict(retention="phase-averaged Fisher information on (c,s) relative to stat-only with all nuisances fixed",
                                                  min_max="per-phase ratio over 180 phases",
                                                  sigma_A="sqrt(trace(I^-1)/2): Fisher standard deviation of the amplitude components",
                                                  tao_proxy="ASSUMPTION: equal-width free segment normalisations in E_nu 1.8-8 MeV; boundaries of the collaboration's 19 segments are not released")))


# ------------------------------------------------------------------ toys
def _null_toy(task):
    setname, seed = task
    try:
        m = model()
        truth = m.released_point()
        rng = np.random.default_rng(seed)
        D, cen = O.toy(m, truth, rng, ensemble=ENSEMBLE[setname])
        f = O.Fit(m, D, centres=cen, amax=AMAX).fit_null(truth)
        r = stats_from_fit(f)
        r["seed"] = seed
        return r
    except Exception as exc:  # recorded, never silently dropped
        return dict(error=repr(exc), seed=seed)


def cmd_nulls(a):
    s = a.set
    with Pool(a.procs) as pool:
        res = pool.map(_null_toy, [(s, SEEDS[s] + i) for i in range(a.n)], chunksize=4)
    ok = [r for r in res if "error" not in r]
    err = [r for r in res if "error" in r]
    T = np.array([r["T"] for r in ok])
    T30 = np.array([r["T30"] for r in ok])
    ul = np.array([r["ul95"] for r in ok])
    dump(f"nulls_{s}.json", dict(set=s, ensemble=ENSEMBLE[s], seed0=SEEDS[s], n=len(ok), failed=len(err), errors=err[:20],
                                 converged_fraction=float(np.mean([r["converged"] for r in ok])),
                                 bound_active_fraction=float(np.mean([r["at_bound"] for r in ok])),
                                 T=T.tolist(), T30=T30.tolist(), k_hat=[r["k_hat"] for r in ok],
                                 quantiles=dict(T={q: float(np.quantile(T, q)) for q in (0.5, 0.9, 0.95, 0.99, 0.997)},
                                                T30={q: float(np.quantile(T30, q)) for q in (0.5, 0.9, 0.95, 0.99, 0.997)}),
                                 ul95=dict(k=K_UL.tolist(), median=np.median(ul, 0).tolist(), q16=np.quantile(ul, 0.16, 0).tolist(),
                                           q84=np.quantile(ul, 0.84, 0).tolist(),
                                           p_below_0p010=(ul < 0.010).mean(0).tolist(), p_below_0p015=(ul < 0.015).mean(0).tolist(),
                                           p_below_0p020=(ul < 0.020).mean(0).tolist())))


def load_set(s):
    return json.load(open(os.path.join(OUT, f"nulls_{s}.json")))


def cmd_calibration(a):
    S = {s: load_set(s) for s in ("S1", "S2", "S3")}
    out = {}
    for stat in ("T", "T30"):
        t1 = np.array(S["S1"][stat])
        thr = {al: float(np.quantile(t1, 1 - al)) for al in (0.05, 0.01, 0.003)}
        o = dict(thresholds_from_S1=thr)
        for s in ("S2", "S3"):
            ts = np.array(S[s][stat])
            exc = {al: float(np.mean(ts >= thr[al])) for al in thr}
            se = {al: float(np.sqrt(al * (1 - al) / ts.size)) for al in thr}
            p_vals = (1 + np.searchsorted(np.sort(t1), ts, side="left").astype(float))
            p_vals = 1 - (p_vals - 1) / t1.size  # empirical global p of each S-toy w.r.t. S1
            o[s] = dict(n=int(ts.size), exceedance=exc, binomial_se=se,
                        ks_two_sample_p=float(stats.ks_2samp(t1, ts).pvalue),
                        uniformity_ks_p=float(stats.kstest(np.clip(p_vals, 0, 1), "uniform").pvalue))
        out[stat] = o
    dump("calibration.json", dict(results=out, note="thresholds are set on S1 only; S2 (independent seeds, same ensemble) and S3 "
                                                    "(different ensemble) test them. Asymptotic chi2 and Gross-Vitells are not used."))


def _inj_toy(task):
    A, k, seed = task
    try:
        m = model()
        truth = m.released_point()
        rng = np.random.default_rng(seed)
        phi = rng.uniform(0, 2 * np.pi)
        D, cen = O.toy(m, truth, rng, ghost=(A, k, phi), ensemble="global_obs")
        f = O.Fit(m, D, centres=cen, amax=AMAX).fit_null(truth)
        r = stats_from_fit(f, with_ul=False)
        Ag, qq = f.profile_amplitude(k, A_GRID, nphi=360)
        sc1 = f.scan([k], amax=1.0)[0]
        r.update(A_true=A, k_true=k, phi_true=phi, A_hat_at_ktrue=sc1["A"], q_at_ktrue=sc1["q"],
                 ci68=O.interval(Ag, qq, 1.0), ci95=O.interval(Ag, qq, 3.84), ul95=O.ul_from_profile(Ag, qq), seed=seed)
        return r
    except Exception as exc:
        return dict(error=repr(exc), seed=seed, A_true=A, k_true=k)


def cmd_injection(a):
    t1 = np.array(load_set("S1")["T"])
    t1_30 = np.array(load_set("S1")["T30"])
    T95, T99 = np.quantile(t1, 0.95), np.quantile(t1, 0.99)
    T95_30 = np.quantile(t1_30, 0.95)
    tasks = []
    grid_A = (0.010, 0.015, 0.0169, 0.020)
    grid_k = (5.0, 7.5, 10.0, 15.0, 20.0, 25.0, 30.0)
    i = 0
    for A in grid_A:
        for k in grid_k:
            for _ in range(a.n):
                tasks.append((A, k, SEED_INJ + i))
                i += 1
    with Pool(a.procs) as pool:
        res = pool.map(_inj_toy, tasks, chunksize=4)
    rows = []
    for A in grid_A:
        for k in grid_k:
            rr = [r for r in res if "error" not in r and r["A_true"] == A and r["k_true"] == k]
            ne = sum(1 for r in res if "error" in r and r["A_true"] == A and r["k_true"] == k)
            Ah = np.array([r["A_hat_at_ktrue"] for r in rr])
            rows.append(dict(A=A, k=k, n=len(rr), failed=ne,
                             p_detect_T95=float(np.mean([r["T"] >= T95 for r in rr])) if k <= 25 else None,
                             p_detect_T99=float(np.mean([r["T"] >= T99 for r in rr])) if k <= 25 else None,
                             p_detect_T30_95=float(np.mean([r["T30"] >= T95_30 for r in rr])),
                             A_hat_median=float(np.median(Ah)), A_hat_mean=float(Ah.mean()),
                             A_hat_bias_rel=float((Ah.mean() - A) / A),
                             coverage68=float(np.mean([r["ci68"][0] <= A <= r["ci68"][1] for r in rr])),
                             coverage95=float(np.mean([r["ci95"][0] <= A <= r["ci95"][1] for r in rr])),
                             ul95_coverage=float(np.mean([A <= r["ul95"] for r in rr])),
                             k_hat_within_1=float(np.mean([abs(r["k_hat30"] - k) <= 1 for r in rr]))))
    dump("injection.json", dict(thresholds=dict(T95=float(T95), T99=float(T99), T30_95=float(T95_30)), rows=rows))


def cmd_sensitivity(a):
    """Asimov forecasts: sigma_A and median UL95 ~ sqrt(2.71) sigma_A (Gaussian approximation, A
    unbounded) as functions of exposure and of the covariance model.  FORECASTS, not limits."""
    m = model()
    p = m.released_point()
    mu = m.expected(p)
    b2b = m.b2b_var(p)
    ks = np.round(np.arange(5.0, 30.0001, 1.0), 6)
    days = (207.2186, 365.25, 2 * 365.25, 6 * 365.25)
    variants = {"Csys x f^2 (fully correlated, scales with rate)": (2, 2), "Csys x f (statistically limited calibration)": (1, 2),
                "Csys x 0 (stat + b2b only)": (None, 2), "b2b x f (instead of f^2)": (2, 1)}
    out = {}
    for name, (cs_pow, b_pow) in variants.items():
        rows = {}
        for d in days:
            fct = d / O.LIVE_DAYS
            V = np.diag(fct * mu) + (0 if cs_pow is None else fct**cs_pow) * m.Csys + np.diag(fct**b_pow * b2b) + 1e-10 * np.eye(m.nb)
            sig = []
            for k in ks:
                T = fct * m.ghost_templates(p, [k])[0]
                W = np.linalg.inv(V)
                f = O.Fit(m, mu)
                J = fct * m.jacobian(p) * f.sc[None, :]
                Ps = f.P * np.outer(f.sc, f.sc)
                I = T.T @ W @ T - (J.T @ W @ T).T @ np.linalg.solve(J.T @ W @ J + Ps, J.T @ W @ T)
                sig.append(float(np.sqrt(np.trace(np.linalg.inv(I)) / 2)))
            rows[f"{d:.1f}d"] = dict(sigma_A=sig, asimov_ul95_approx=[float(np.sqrt(2.71) * s) for s in sig])
        out[name] = rows
    dump("sensitivity_forecast.json", dict(k=ks.tolist(), results=out,
                                           caveats=["exposure scaling assumes the 207.2-day detector, backgrounds and reactor duty cycle persist",
                                                    "how C_sys and the bin-to-bin term scale with exposure is an assumption (variants shown)",
                                                    "sigma_A is a Fisher (Gaussian) quantity; the bounded, phase-profiled statistic is non-Gaussian at low counts",
                                                    "a modulation common to TAO and JUNO may be absorbed by the near-detector flux fit (see absorption.json)"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["verify", "absorption", "nulls", "calibration", "injection", "sensitivity"])
    ap.add_argument("--set", default="S1", choices=list(SEEDS))
    ap.add_argument("--n", type=int, default=2000)
    ap.add_argument("--procs", type=int, default=os.cpu_count())
    a = ap.parse_args()
    globals()["cmd_" + a.cmd](a)


if __name__ == "__main__":
    main()
