#!/usr/bin/env python
"""EXPLORATORY, POST-UNBLINDING fits of the official JUNO 207.2-day spectrum (amendment v1.3).

This script is NOT the frozen test.  The frozen v1.2 result (scripts/score_official.py,
results/experimental/official_207d/score.json) is the pre-registered answer and is reported first.
Everything here was chosen after the observed counts were read; it does not select k or phi for
the WCT prediction and nothing it finds may be described as predicted.

Sub-commands (all write to results/experimental/official_207d/exploratory_v1.3/):
  observed   fits of the observed spectrum in five covariance tiers, with and without nuisance
             profiling, for every hypothesis region of juno_wct.explore.REGIONS; amplitude intervals,
             UL95(k), Fisher sigma_A(k), information retained, smearing / dilution factors,
             phase-profiled Dchi2(k, A) maps, energy-convention variant, Fig. 3 cross-check
  validate   fast linearised engine vs the full Gauss-Newton engine, toy by toy (synthetic)
  nulls      >= 100 000 fast null toys (official tier, global-observable ensemble at the observed
             null fit) for global p of every region statistic, + per-tier self-consistent and
             mis-specified ensembles, + expected UL95(k) bands (synthetic)
  refit      full-engine re-evaluation of every fast toy near/above the observed value (exact tail)
  compat     compatibility of each restricted hypothesis with the unrestricted fit, by toys
             injected at the hypothesis' best fit (synthetic)
"""
from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import csv
import json
import sys
import time
from multiprocessing import Pool

import numpy as np
from scipy.stats import chi2, norm

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from juno_wct import explore as X, official as O  # noqa: E402
from juno_wct.protocol import ROOT  # noqa: E402

OUT = os.path.join(ROOT, "results", "experimental", "official_207d", "exploratory_v1.3")
FIG3 = os.path.join(ROOT, "data", "experimental", "juno_207d_arxiv_2609.37895v2", "fig3_extracted.csv")
K = np.round(np.arange(5.0, 60.0001, 0.1), 6)
K_UL = np.round(np.arange(5.0, 60.0001, 0.5), 6)
I_UL = np.searchsorted(K, K_UL)
A_MAP = np.round(np.arange(0.0, 0.150001, 0.0025), 6)
SEED_NULL = 2026121913_000000
SEED_TIER = 2026121917_000000
SEED_VAL = 2026121921_000000
SEED_COMPAT = 2026121925_000000
LABEL = "EXPLORATORY / POST-UNBLINDING (amendment v1.3) -- not the frozen test; nothing here is a prediction"
CLAIM = dict(k=12.50, A=0.0504, dchi2=6.10, local_Z=1.67, global_Z=0.69,
             source="unverified exploratory result quoted in the task statement; checked here, not used for selection")


def _save(name, obj):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(obj, fh, indent=1, default=float)


def _load(name):
    return json.load(open(os.path.join(OUT, name)))


def _r(x, n=5):
    return [round(float(v), n) if np.isfinite(v) else None for v in np.asarray(x, float)]


def _sub(g, idx):
    return {k: v[idx] for k, v in g.items()}


def Z(p):
    return float(norm.isf(p))


# ------------------------------------------------------------------------------------- observed
def fit_tier(m, D, tier, gp):
    f = X.TierFit(m, D, tier=tier, gp=gp).fit_null()
    gP = X.pack(f.profiled_ghost(K))
    gU = X.pack(f.unprofiled_ghost(K))
    return f, gP, gU


def summarise(g, label):
    regs = {r: X.region_q(g, K, r) for r in X.REGIONS}
    for r, v in regs.items():
        v.pop("i")
    out = dict(regions=regs)
    for r in ("H_free_25", "H_free_30", "H_free_60"):
        v = regs[r]
        v["local_p_chi2_2dof"] = float(chi2.sf(v["q"], 2))
        v["local_Z"] = Z(v["local_p_chi2_2dof"])
        i = int(np.argmin(np.abs(K - v["k"])))
        gi = _sub(g, [i])
        lo68, hi68 = X.interval(gi, 1.0)
        lo95, hi95 = X.interval(gi, 3.84)
        v["ci68"] = [float(lo68[0]), float(hi68[0])]
        v["ci95"] = [float(lo95[0]), float(hi95[0])]
        v["fisher_sigma_A"] = float(X.fisher_sigma(gi)[0])
    ul = X.upper_limit(_sub(g, I_UL))
    out["ul95"] = dict(k=K_UL.tolist(), value=_r(ul))
    out["fisher_sigma_A"] = dict(k=K_UL.tolist(), value=_r(X.fisher_sigma(_sub(g, I_UL))))
    out["q_scan"] = dict(k=K.tolist(), q_unconstrained=_r(g["q_unc"], 4), A_unconstrained=_r(g["A_unc"]),
                         q_bounded_A3=_r(np.where(g["A_unc"] > 0.03, X.circle_q(g, 0.03)[0], g["q_unc"]), 4))
    # claim check at k = 12.5
    i = int(np.argmin(np.abs(K - CLAIM["k"])))
    out["at_k_12p5"] = dict(q_unconstrained=float(g["q_unc"][i]), A_unconstrained=float(g["A_unc"][i]),
                            phi=float(np.arctan2(-g["as_"][i], g["ac"][i]) % (2 * np.pi)))
    out["label"] = label
    return out


def smearing_factors(m, p):
    """Fraction of an intrinsic fractional modulation that survives the response (r_signal) and that
    remains after dilution by backgrounds (r_total), per k; phase-averaged rms definition."""
    a = m.arrival(p)
    T = m.ghost_templates(p, K_UL, a)  # (nk, nb, 2)
    S = m.signal(p, arrival=a)
    tot = m.expected(p)
    amp2 = T[:, :, 0] ** 2 + T[:, :, 1] ** 2
    w = S / S.sum()
    r_sig = np.sqrt((amp2 / S[None, :] ** 2 * w[None, :]).sum(axis=1))
    r_tot = np.sqrt((amp2 / tot[None, :] ** 2 * w[None, :]).sum(axis=1))
    return dict(k=K_UL.tolist(), r_signal=_r(r_sig, 4), r_total=_r(r_tot, 4),
                signal_fraction=float(S.sum() / tot.sum()),
                definition="r_signal(k) = sqrt(sum_b w_b (T_c,b^2 + T_s,b^2) / S_b^2), w = S/sum(S); 1 without smearing. "
                           "r_total uses the total prediction (signal + backgrounds) in the denominator.")


def simplified_pdf_fits(rows):
    """Attempt to reproduce the unverified claim with the simplest PDF-only residual fits: Fig. 3 counts minus the
    plotted best fit, Gaussian weights, NO response smearing, NO nuisance profiling, template = plotted signal (or
    total) x cos(k ln E + phi), k = 5-30 step 0.05.  Variants of the energy variable and weights are all reported;
    none is preferred."""
    g = lambda c: np.array([float(r[c]) for r in rows])  # noqa: E731
    N, mu, S, Ep = g("N_obs"), g("Npred_best_fit"), g("Npred_signal"), g("E_c")
    ks = np.round(np.arange(5.0, 30.0001, 0.05), 4)
    out = []
    for elab, E in (("E_prompt", Ep), ("E_prompt+0.782 (~E_nu)", Ep + 0.782)):
        for tlab, tm in (("signal", S), ("total", mu)):
            for wlab, var in (("sigma^2 = mu", mu), ("sigma^2 = N_obs", N)):
                w, r = 1 / var, N - mu
                best = (-1, 0, 0)
                for k in ks:
                    T = np.stack([tm * np.cos(k * np.log(E)), tm * np.sin(k * np.log(E))], 1)
                    M = T.T @ (w[:, None] * T)
                    b = T.T @ (w * r)
                    aa = np.linalg.solve(M, b)
                    if aa @ b > best[0]:
                        best = (float(aa @ b), float(k), float(np.hypot(*aa)))
                out.append(dict(energy=elab, template=tlab, weights=wlab, dchi2=best[0], k=best[1], A=best[2],
                                local_Z_chi2_2=Z(chi2.sf(best[0], 2))))
    return out


def cmd_observed(a):
    t0 = time.time()
    m = O.OfficialModel()
    D = O.observed_counts(_caller_ok=True)
    rec = dict(label=LABEL, generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               k_grid=[float(K[0]), float(K[-1]), 0.1], regions={r: [v if not isinstance(v, float) or np.isfinite(v) else "inf" for v in X.REGIONS[r]] for r in X.REGIONS},
               table_b1=dict(k=X.TABLE_B1_K.tolist(), A=X.TABLE_B1_A.tolist()), claim_checked=CLAIM)
    # Fig. 3 vector extraction feeds the same engine
    if os.path.exists(FIG3):
        lines = open(FIG3).read().splitlines()
        hdr = [ln for ln in lines if ln.startswith("#")][-1].lstrip("# ").split(",")
        rows = list(csv.DictReader([ln for ln in lines if not ln.startswith("#")], fieldnames=hdr))
        Dx = np.array([float(r["N_obs"]) for r in rows])
        rec["fig3_extraction_check"] = dict(n_bins=len(rows), max_abs_diff_vs_official=float(np.max(np.abs(np.round(Dx) - D))),
                                            sum_extracted_rounded=float(np.round(Dx).sum()), sum_official=float(D.sum()),
                                            identical=bool(np.array_equal(np.round(Dx), D)))
        rec["claim_check_simplified_pdf_fits"] = simplified_pdf_fits(rows)
    gp = X.gp_covariance(m, m.released_point())
    tiers = {}
    arrays = {}
    for tier in X.TIERS:
        f, gP, gU = fit_tier(m, D, tier, gp)
        info_ret = (gP["Mcc"] + gP["Mss"]) / (gU["Mcc"] + gU["Mss"])
        tiers[tier] = dict(chi2_null=f.chi2_null, chi2_null_full=f.chi2_null_full, n_bins=int(m.nb), converged=bool(f.converged),
                           p_hat={k: float(v) for k, v in f.p_hat.items()},
                           profiled=summarise(gP, "nuisances profiled"), unprofiled=summarise(gU, "15 parameters fixed at the null best fit"),
                           information_retained=dict(k=K_UL.tolist(), value=_r(info_ret[I_UL], 4),
                                                     definition="tr(M_profiled)/tr(M_unprofiled): fraction of ghost information surviving the 15-parameter profile"))
        arrays[tier] = dict(f=f, gP=gP, gU=gU)
        print(f"[{time.time() - t0:6.0f}s] {tier}: chi2_null {f.chi2_null:.2f}  free30 q={tiers[tier]['profiled']['regions']['H_free_30']['q']:.2f}"
              f" k={tiers[tier]['profiled']['regions']['H_free_30']['k']:.1f} A={tiers[tier]['profiled']['regions']['H_free_30']['A']:.4f}", flush=True)
    rec["tiers"] = tiers
    # information lost to C_sys correlations: official vs diag_sys vs stat (unprofiled and profiled Fisher)
    rec["missing_correlation_effect"] = {
        t: dict(sigma_A_ratio_to_official=_r(np.array(tiers[t]["profiled"]["fisher_sigma_A"]["value"], float) /
                                             np.array(tiers["official"]["profiled"]["fisher_sigma_A"]["value"], float), 4),
                ul95_ratio_to_official=_r(np.array(tiers[t]["profiled"]["ul95"]["value"], float) /
                                          np.array(tiers["official"]["profiled"]["ul95"]["value"], float), 4))
        for t in X.TIERS}
    # Dchi2(k, A) maps, phase and nuisances profiled, k step 0.2
    km = slice(0, None, 2)
    maps = {}
    for tier in ("official", "stat", "gp_sys"):
        g = _sub(arrays[tier]["gP"], np.arange(K.size)[km])
        q = np.array([X.circle_q(g, A)[0] for A in A_MAP]).T  # (nk, nA) improvement over null
        maps[tier] = dict(k=K[km].tolist(), A=A_MAP.tolist(), q=[_r(row, 3) for row in q])
    _save("maps.json", dict(label=LABEL, definition="q(k, A) = chi2_standard - min_{phi, nuisances} chi2(k, A); "
                            "Dchi2 relative to the best fit is q_max - q(k, A)", maps=maps))
    # energy convention variant (official tier): E = E_nu instead of deposited E_nu - 0.782 MeV
    mn = O.OfficialModel(convention="neutrino")
    fn = O.Fit(mn, D).fit_null()
    rec["convention_neutrino_energy"] = summarise(X.pack(fn.profiled_ghost(K)), "official tier, E = E_nu")
    for key in ("q_scan", "ul95", "fisher_sigma_A"):
        rec["convention_neutrino_energy"].pop(key)
    rec["smearing_dilution"] = smearing_factors(m, arrays["official"]["f"].p_hat)
    # residuals for the plot (official tier)
    f = arrays["official"]["f"]
    V = f._V(f.mu, f.p_hat)
    ld = O.load()
    best = tiers["official"]["profiled"]["regions"]
    ghost_curves = {}
    for r in ("H_free_30", "H_B", "H_orig", "H_free_60"):
        b = best[r]
        Tk = m.ghost_templates(f.p_hat, [b["k"]], f.arr)[0]
        ghost_curves[r] = _r(Tk @ np.array([b["A"] * np.cos(b["phi"]), -b["A"] * np.sin(b["phi"])]), 4)
    rec["residuals_official"] = dict(edges=_r(ld["edges"], 4), mu_null=_r(f.mu, 4), sigma_diag=_r(np.sqrt(np.diag(V)), 4),
                                     ghost_shift_linear=ghost_curves,
                                     note="ghost_shift_linear = T_k (c, s) at the region best fit, without re-profiling the nuisances")
    rec["runtime_s"] = time.time() - t0
    _save("observed.json", rec)
    print("written observed.json", flush=True)


# ------------------------------------------------------------------------------------- toys
_W = {}


def _worker_setup(tier, gen_tier, truth, gp_key):
    key = (tier, gen_tier, json.dumps(truth, sort_keys=True))
    if key not in _W:
        if "m" not in _W:
            _W["m"] = O.OfficialModel()
        m = _W["m"]
        gp = X.gp_covariance(m, m.released_point()) if "gp_sys" in (tier, gen_tier) else None
        fn = X.FastNull(m, truth, K, tier=tier, gp=gp)
        gen = X.ToyGen(m, truth, X.tier_extra(m, truth, gen_tier, gp))
        _W[key] = (fn, gen)
    return _W[key]


def _toy_batch(task):
    tier, gen_tier, truth, seed0, n, ghost, regions, unprof, ul = task
    fn, gen = _worker_setup(tier, gen_tier, truth, None)
    rows = []
    for i in range(n):
        rng = np.random.default_rng(seed0 + i)
        D, cen = gen.draw(rng, ghost)
        if unprof:
            gP, gU = fn.ghost(D, cen, unprofiled=True)
        else:
            gP, gU = fn.ghost(D, cen), None
        cP, cU = {}, {}
        row = {r: X.region_q(gP, K, reg, cP)["q"] for r, reg in regions.items()}
        if gU is not None:
            for r in ("frozen_original", "H_free_30", "H_free_60", "H_B"):
                row["U_" + r] = X.region_q(gU, K, r, cU)["q"]
        if ul:
            row["ul95"] = X.upper_limit(_sub(gP, I_UL), iters=32)
        rows.append(row)
    return rows


def run_toys(tier, gen_tier, truth, seed0, n, procs, ghost=None, regions=None, unprof=False, ul_first=0, batch=250):
    regions = regions or dict(X.REGIONS)
    tasks = []
    for s in range(0, n, batch):
        tasks.append((tier, gen_tier, truth, seed0 + s, min(batch, n - s), ghost, regions, unprof, s < ul_first))
    with Pool(procs) as pool:
        res = pool.map(_toy_batch, tasks, chunksize=1)
    rows = [r for b in res for r in b]
    cols = {k: np.array([r[k] for r in rows]) for k in rows[0] if k != "ul95"}
    ul = np.array([r["ul95"] for r in rows if "ul95" in r]) if ul_first else None
    return cols, ul


def p_emp(sample, t):
    return float((1 + np.sum(sample >= t - 1e-12)) / (1 + sample.size))


def _qobs(obs, tier, prof, r):
    return obs["tiers"][tier]["profiled" if prof else "unprofiled"]["regions"][r]["q"]


def cmd_nulls(a):
    obs = _load("observed.json")
    t0 = time.time()
    truth = obs["tiers"]["official"]["p_hat"]
    out = dict(label=LABEL + " -- SYNTHETIC null toys", generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               engine="juno_wct.explore.FastNull (linearised; see validation.json)", ensemble="global_obs (as v1.2 S1) at the observed official null fit")
    regions = dict(X.REGIONS)
    reg_obs = obs["tiers"]["official"]["profiled"]["regions"]
    for r in ("H_B", "H_B_curve", "H_orig", "H_free_30", "H_free_60"):
        kmin, kmax, amin, amax = X.REGIONS[r]
        kh = reg_obs[r]["k"]
        regions["local_" + r] = (kh, kh, amin, amax)  # same statistic at the observed k_hat only (local p)
    cols, ul = run_toys("official", "official", truth, SEED_NULL, a.n, a.procs, regions=regions, unprof=True, ul_first=a.n_ul)
    np.savez_compressed(os.path.join(OUT, "nulls_official.npz"), **{k: v.astype(np.float32) for k, v in cols.items()})
    res = {}
    for r, v in cols.items():
        prof = not r.startswith("U_")
        rn = r[2:] if r.startswith("U_") else r
        rn = rn[6:] if rn.startswith("local_") else rn
        qo = _qobs(obs, "official", prof, rn)
        p = p_emp(v, qo)
        res[r] = dict(q_obs=qo, global_p=p, global_Z=Z(p), n=int(v.size), n_ge=int(np.sum(v >= qo - 1e-12)),
                      quantiles={str(qq): float(np.quantile(v, qq)) for qq in (0.5, 0.9, 0.95, 0.99, 0.99865, 0.999)})
    out["official"] = dict(seed0=SEED_NULL, n=a.n, results=res)
    if ul is not None:
        out["expected_ul95"] = dict(k=K_UL.tolist(), n=int(ul.shape[0]), median=_r(np.median(ul, 0)), q16=_r(np.quantile(ul, 0.16, 0)),
                                    q84=_r(np.quantile(ul, 0.84, 0)), q025=_r(np.quantile(ul, 0.025, 0)), q975=_r(np.quantile(ul, 0.975, 0)),
                                    P_below={str(t): _r((ul < t).mean(0), 4) for t in (0.01, 0.015, 0.02)})
    print(f"[{time.time() - t0:6.0f}s] official {a.n} toys done", flush=True)
    # per-tier: self-consistent ensembles (generated with the tier's own covariance) and
    # mis-specified ensembles (generated with the official covariance, analysed with the tier)
    out["tiers"] = {}
    regs = {r: X.REGIONS[r] for r in ("frozen_appendix_b", "frozen_original", "H_orig", "H_B", "H_B_curve", "H_free_30", "H_free_60")}
    for j, tier in enumerate(t for t in X.TIERS if t != "official"):
        tr = obs["tiers"][tier]["p_hat"]
        d = {}
        for gen_tier, lab in ((tier, "self_consistent"), ("official", "generated_with_official_covariance")):
            c, _ = run_toys(tier, gen_tier, tr, SEED_TIER + 10_000_000 * j + (0 if gen_tier == tier else 5_000_000), a.n_tier, a.procs, regions=regs)
            d[lab] = {r: dict(q_obs=_qobs(obs, tier, True, r), global_p=p_emp(v, _qobs(obs, tier, True, r)),
                              global_Z=Z(p_emp(v, _qobs(obs, tier, True, r))), q95=float(np.quantile(v, 0.95)), q99865=float(np.quantile(v, 0.99865)))
                      for r, v in c.items()}
        out["tiers"][tier] = dict(n=a.n_tier, **d)
        print(f"[{time.time() - t0:6.0f}s] tier {tier} done", flush=True)
    out["runtime_s"] = time.time() - t0
    _save("nulls.json", out)


# ------------------------------------------------------------------------------------- validation
def _full_task(task):
    truth, seed = task
    m = _W.setdefault("m", O.OfficialModel())
    D, cen = O.toy(m, truth, np.random.default_rng(seed))
    f = O.Fit(m, D, centres=cen).fit_null(truth)
    g = X.pack(f.profiled_ghost(K))
    full = {r: X.region_q(g, K, r)["q"] for r in X.REGIONS}
    fn, _ = _worker_setup("official", "official", truth, None)
    gf = fn.ghost(D, cen)
    fast = {r: X.region_q(gf, K, r)["q"] for r in X.REGIONS}
    return dict(seed=seed, full=full, fast=fast)


def cmd_validate(a):
    obs = _load("observed.json")
    truth = obs["tiers"]["official"]["p_hat"]
    t0 = time.time()
    with Pool(a.procs) as pool:
        res = pool.map(_full_task, [(truth, SEED_VAL + i) for i in range(a.n)], chunksize=2)
    out = dict(label="SYNTHETIC validation of the fast engine", n=a.n, seed0=SEED_VAL, truth="observed official null fit", stats={})
    for r in X.REGIONS:
        fu = np.array([x["full"][r] for x in res])
        fa = np.array([x["fast"][r] for x in res])
        d = fa - fu
        out["stats"][r] = dict(corr=float(np.corrcoef(fu, fa)[0, 1]), mean_diff=float(d.mean()), sd_diff=float(d.std()),
                               max_abs_diff=float(np.abs(d).max()), q99_abs_diff=float(np.quantile(np.abs(d), 0.99)),
                               quantiles_full={str(q): float(np.quantile(fu, q)) for q in (0.5, 0.9, 0.95, 0.99)},
                               quantiles_fast={str(q): float(np.quantile(fa, q)) for q in (0.5, 0.9, 0.95, 0.99)})
    # full-engine global p for the observed values (independent of the fast engine; n = a.n)
    out["full_engine_global_p"] = {}
    for r in X.REGIONS:
        fu = np.array([x["full"][r] for x in res])
        qo = _qobs(obs, "official", True, r)
        out["full_engine_global_p"][r] = dict(q_obs=qo, p=p_emp(fu, qo), n=int(fu.size))
    out["per_toy"] = {r: dict(full=_r([x["full"][r] for x in res], 4), fast=_r([x["fast"][r] for x in res], 4)) for r in X.REGIONS}
    out["runtime_s"] = time.time() - t0
    _save("validation.json", out)
    print(json.dumps({r: (round(v["mean_diff"], 3), round(v["sd_diff"], 3), round(v["max_abs_diff"], 3)) for r, v in out["stats"].items()}), flush=True)


def _refit_task(task):
    truth, seed = task
    m = _W.setdefault("m", O.OfficialModel())
    fn, gen = _worker_setup("official", "official", truth, None)
    D, cen = gen.draw(np.random.default_rng(seed))
    f = O.Fit(m, D, centres=cen).fit_null(truth)
    g = X.pack(f.profiled_ghost(K))
    return {r: X.region_q(g, K, r)["q"] for r in X.REGIONS}


def cmd_refit(a):
    """Exact tail: every fast toy with q_fast >= q_obs - margin is re-fitted with the full engine.
    margin = 3 x the validated max |fast - full| (at least 1.0)."""
    obs, val = _load("observed.json"), _load("validation.json")
    truth = obs["tiers"]["official"]["p_hat"]
    z = np.load(os.path.join(OUT, "nulls_official.npz"))
    out = dict(label="SYNTHETIC: hybrid exact tail (full engine re-fit near and above the observed value)", results={})
    for r in a.regions:
        qo = _qobs(obs, "official", True, r)
        margin = max(1.0, 3 * val["stats"][r]["max_abs_diff"])
        v = z[r]
        idx = np.where(v >= qo - margin)[0]
        if idx.size > a.max_refit:
            out["results"][r] = dict(skipped=f"{idx.size} toys within margin > max_refit {a.max_refit}: tail not rare; fast-engine p stands",
                                     q_obs=qo, margin=margin)
            continue
        with Pool(a.procs) as pool:
            res = pool.map(_refit_task, [(truth, SEED_NULL + int(i)) for i in idx], chunksize=1)
        qf = np.array([x[r] for x in res]) if res else np.array([])
        n_ge = int(np.sum(qf >= qo - 1e-12))
        p = (1 + n_ge) / (1 + v.size)
        out["results"][r] = dict(q_obs=qo, margin=margin, n_refit=int(idx.size), n_ge_full=n_ge, n_ge_fast=int(np.sum(v >= qo)),
                                 n_total=int(v.size), global_p=float(p), global_Z=Z(p))
        print(r, out["results"][r], flush=True)
    _save("refit.json", out)


# ------------------------------------------------------------------------------------- compatibility
def cmd_compat(a):
    obs = _load("observed.json")
    truth = obs["tiers"]["official"]["p_hat"]
    reg = obs["tiers"]["official"]["profiled"]["regions"]
    out = dict(label=LABEL + " -- SYNTHETIC injected toys", n=a.n, tests={})
    pairs = (("H_B", "H_free_25"), ("H_B_curve", "H_free_25"), ("H_orig", "H_free_30"), ("H_orig_core", None))
    for j, (h, free) in enumerate(pairs):
        if free is None:
            continue
        b = reg[h]
        t_obs = reg[free]["q"] - b["q"]
        ghost = (b["A"], b["k"], b["phi"])
        regions = {h: X.REGIONS[h], free: X.REGIONS[free]}
        c, _ = run_toys("official", "official", truth, SEED_COMPAT + 1_000_000 * j, a.n, a.procs, ghost=ghost, regions=regions)
        t = c[free] - c[h]
        p = p_emp(t, t_obs)
        out["tests"][h] = dict(vs=free, injected=dict(A=b["A"], k=b["k"], phi=b["phi"]), t_obs=t_obs, p_value=p, Z=Z(p),
                               p_asymptotic_chi2_1=float(chi2.sf(t_obs, 1)), t_quantiles={str(q): float(np.quantile(t, q)) for q in (0.5, 0.9, 0.95, 0.99)},
                               interpretation="p = probability, if the hypothesis' best-fit signal were true, of a preference for the unrestricted fit at least as large as observed")
        print(h, out["tests"][h]["t_obs"], p, flush=True)
    _save("compat.json", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("observed", "validate", "nulls", "refit", "compat"))
    ap.add_argument("--procs", type=int, default=os.cpu_count())
    ap.add_argument("--n", type=int, default=None)
    ap.add_argument("--n-tier", type=int, default=20000)
    ap.add_argument("--n-ul", type=int, default=5000)
    ap.add_argument("--max-refit", type=int, default=6000)
    ap.add_argument("--regions", nargs="*", default=["frozen_appendix_b", "frozen_original", "H_free_30", "H_free_60", "H_B", "H_orig"])
    a = ap.parse_args()
    if a.n is None:
        a.n = dict(observed=0, validate=400, nulls=100000, refit=0, compat=5000)[a.cmd]
    os.makedirs(OUT, exist_ok=True)
    dict(observed=cmd_observed, validate=cmd_validate, nulls=cmd_nulls, refit=cmd_refit, compat=cmd_compat)[a.cmd](a)


if __name__ == "__main__":
    main()
