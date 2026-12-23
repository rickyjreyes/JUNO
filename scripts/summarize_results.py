#!/usr/bin/env python
"""Collect committed result files into results/summary.json (machine-readable)."""
from __future__ import annotations

import json
import os

import numpy as np
from scipy.stats import chi2, norm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results")


def load(*p):
    path = os.path.join(R, *p)
    return json.load(open(path)) if os.path.exists(path) else None


def null_summary(d):
    if not d:
        return None
    T = np.array(d["T"])
    out = dict(n_toys=d["n_toys"], converged_fraction=d["converged_fraction"], T_quantiles=d["T_quantiles"],
               fixed_k15_mean_q=d["local_fixed_k15"]["mean"], fixed_k15_frac_above_5p99=d["local_fixed_k15"]["frac_above_5p99"],
               split_half_false_positive_rate=d["split_half_false_positive_rate"])
    # thresholds for global significance levels: empirical where resolvable, GV extrapolation beyond
    gv = d["gross_vitells"]
    N0, u0 = gv["mean_upcrossings"], gv["u0"]

    def p_gv(u):
        return float(chi2.sf(u, 2) + N0 * np.exp(-(u - u0) / 2))
    out["gross_vitells_N_u0"] = N0
    out["T_crit_empirical"] = {str(a): float(np.quantile(T, 1 - a)) for a in (0.05, 0.01)}
    us = np.linspace(2, 60, 5801)
    out["T_crit_gross_vitells"] = {str(a): float(us[np.argmax([p_gv(u) <= a for u in us])]) for a in (0.05, 0.01, 0.00135)}
    out["gv_vs_empirical_p_at_T95"] = dict(empirical=0.05, gv=p_gv(out["T_crit_empirical"]["0.05"]))
    out["trials_factor_at_local_3sigma"] = float(p_gv(chi2.isf(0.0027, 2)) / 0.0027)
    # Gross–Vitells anchored to the empirical 95% quantile (more reliable than the sparse upcrossing count)
    u95 = out["T_crit_empirical"]["0.05"]
    N_cal = float((0.05 - chi2.sf(u95, 2)) / np.exp(-(u95 - u0) / 2))

    def p_cal(u):
        return float(chi2.sf(u, 2) + N_cal * np.exp(-(u - u0) / 2))
    if N_cal <= 0:
        out["gv_anchored"] = "not applicable: amplitude bound active in most toys, statistic not chi2(2)-like; use empirical quantiles only"
        return out
    out["gv_anchored_N_u0"] = N_cal
    out["T_crit_gv_anchored"] = {str(a): float(us[np.argmax([p_cal(u) <= a for u in us])]) for a in (0.05, 0.01, 0.00135)}
    out["gv_anchored_check_p_at_empirical_T99"] = p_cal(out["T_crit_empirical"]["0.01"])
    return out


def _empirical_verdict():
    sc = load("experimental", "official_207d", "score.json")
    if not sc:
        return "OPEN: official 207.2-day release obtained and verified; amendment v1.2 frozen; spectrum not yet scored"
    b = sc["best"]
    return ("STATISTICALLY INCONCLUSIVE (frozen amendment v1.2, official 207.2-day spectrum, retrospective): "
            f"Appendix B test {sc['verdicts']['appendix_b']['headline']}, global p = {b['appendix_b']['global_p']:.2f}; "
            f"original test {sc['verdicts']['original']['headline']}, global p = {b['original']['global_p']:.2f}; "
            "no detection, no exclusion (power gate fails); neither supported nor excluded")


def main():
    s = dict(
        empirical_status=(load("experimental", "score_status.json") or {}).get("status", "NOT_RUN"),
        empirical_verdict=_empirical_verdict(),
        provisional_207d="RETIRED by amendment v1.2 (not run)",
        official_207d=(load("experimental", "official_207d", "score.json") or {}).get("status", "NOT_RUN (awaiting unblinding decision)"),
        paper_audit=(load("paper_audit.json") or {}).get("summary"),
    )
    cc = load("synthetic", "crosscheck.json")
    if cc:
        s["crosschecks"] = {k: v for k, v in cc.items() if k not in ("damping_eq14_vs_folded", "linearised_vs_full", "generated_utc")}
        s["crosschecks"]["damping_eq14_max_rel_dev"] = max(abs(r["folded_Aeff"] / r["eq14_Aeff"] - 1) for r in cc["damping_eq14_vs_folded"])
    b = load("synthetic", "baseline.json")
    if b:
        s["baseline"] = dict(asimov_closure=b["asimov_closure"], asimov_precision=b["asimov_precision"], toys_59d=b["toys_59d"],
                             official_reference=b["official_reference"])
    s["nulls_59.1d"] = null_summary(load("synthetic", "nulls_primary_59.1d.json"))
    s["nulls_6yr"] = null_summary(load("synthetic", "nulls_primary_6yr.json"))
    inj = load("synthetic", "injection_2191.5d.json")
    if inj:
        S = inj["summary"]
        s["injection_6yr"] = dict(
            toys_per_point=inj["toys_per_point"],
            coverage68_mean=float(np.mean([r["coverage68"] for r in S if r["A"] > 0])),
            coverage95_mean=float(np.mean([r["coverage95"] for r in S if r["A"] > 0])),
            ul95_coverage_mean=float(np.mean([r["ul95_coverage"] for r in S])),
            by_point=S)
    pw = load("synthetic", "power.json")
    if pw:
        tab = {}
        for r in pw["results"]:
            c = r["config"]
            key = f"{c['label']}_shape{c.get('shape_sigma', 0.01):g}" + (f"_{c['convention']}" if "convention" in c else "")
            ul = np.array(r["median_ul95"])
            k = np.array(r["k"])
            prim = (k >= 5) & (k <= 25)
            tab[key] = dict(median_ul95_min=float(ul[prim].min()), median_ul95_max=float(ul[prim].max()),
                            frac_k_band_excludable=float(np.mean(ul[prim] < 0.0150)),
                            asimov_discovery_q_A0150_range=[float(min(r["asimov_q_discovery_A0150_fixed_k"])), float(max(r["asimov_q_discovery_A0150_fixed_k"]))],
                            asimov_local_Z_A0150_range=[float(norm.isf(chi2.sf(min(r["asimov_q_discovery_A0150_fixed_k"]), 2))),
                                                        float(norm.isf(chi2.sf(max(r["asimov_q_discovery_A0150_fixed_k"]), 2)))])
        s["power"] = tab
    am = {}
    A = load("synthetic", "amendment_v1.1", "nulls_j207_207.2d_setA.json")
    B = load("synthetic", "amendment_v1.1", "nulls_j207_207.2d_setB.json")
    if A:
        am["nulls_207.2d_setA"] = dict(n=A["n_toys"], failed=A["n_failed"], T_quantiles=A["T_quantiles"], T30_quantiles=A["T30_quantiles"],
                                       frac_amplitude_at_bound=float(np.mean(np.array(A["A_hat"]) > 0.0299)))
    if B:
        am["nulls_207.2d_setB"] = dict(n=B["n_toys"], failed=B["n_failed"], T_quantiles=B["T_quantiles"], T30_quantiles=B["T30_quantiles"])
    cal = load("synthetic", "amendment_v1.1", "calibration_j207_207.2d.json")
    if cal:
        am["independent_calibration"] = {st: dict(A_to_B_exceedance_empirical=v["A_to_B"]["test_exceedance_at_empirical"],
                                                  A_to_B_exceedance_gv=v["A_to_B"]["test_exceedance_at_gv"],
                                                  B_to_A_exceedance_empirical=v["B_to_A"]["test_exceedance_at_empirical"],
                                                  ks_uniform_p=v["A_to_B"]["ks_uniform_p_values"]["p"], two_sample_ks_p=v["two_sample_ks"]["p"])
                                         for st, v in cal["results"].items()}
    for name, key in (("power_j207_207.2d.json", "power_207.2d_toys"), ("injection_j207_207.2d.json", "injection_207.2d"),
                      ("model_mismatch.json", "model_mismatch"), ("sensitivity.json", "sensitivity")):
        d = load("synthetic", "amendment_v1.1", name)
        if d:
            am[key] = {k: v for k, v in d.items() if k not in ("toys", "generated_utc", "failures")}
    ab = load("synthetic", "amendment_v1.1", "absorption.json")
    if ab:
        am["absorption"] = {lab: [dict(k=r["k"], retained_mean=r["retained_fraction_mean"], retained_worst_phase=r["retained_fraction_worst_phase"])
                                  for r in v["rows"] if r["k"] in (1, 2, 3, 5, 7.5, 10, 15, 20, 25, 30, 35)] for lab, v in ab["results"].items()}
    if am:
        s["amendment_v1.1"] = am
    v12 = {}
    for name in ("input_verification.json", "calibration.json", "injection.json"):
        d = load("synthetic", "amendment_v1.2", name)
        if d:
            v12[name[:-5]] = {k: v for k, v in d.items() if k not in ("generated_utc",)}
    for s_ in ("S1", "S2", "S3"):
        d = load("synthetic", "amendment_v1.2", f"nulls_{s_}.json")
        if d:
            v12[f"nulls_{s_}"] = dict(n=d["n"], failed=d["failed"], ensemble=d["ensemble"], quantiles=d["quantiles"],
                                      bound_active_fraction=d["bound_active_fraction"], ul95=d["ul95"])
    ab = load("synthetic", "amendment_v1.2", "absorption.json")
    if ab:
        v12["absorption"] = dict(k=ab["k"], official_full=ab["stages"]["official_full"], tao_segment_proxy=ab["tao_segment_proxy"])
    if v12:
        sc = load("experimental", "official_207d", "score.json")
        v12["status"] = ("amendment v1.2 frozen before unblinding; official 207.2-day spectrum scored once at " + sc["generated_utc"]
                         if sc else "amendment v1.2 frozen before unblinding; official 207.2-day spectrum NOT yet scored")
        s["amendment_v1.2_official_207d"] = v12
    sc = load("experimental", "official_207d", "score.json")
    if sc:
        s["official_207d_frozen_result"] = dict(
            generated_utc=sc["generated_utc"], classification=sc["classification"], scope=sc["interpretation_scope"],
            null_fit_chi2=sc["null_fit"]["chi2"], n_bins=sc["null_fit"]["n_bins"],
            tests={k: dict(headline=v["headline"], detection=v["detection"], flags=v["flags"], k_hat=sc["best"][k]["k_hat"],
                           A_hat_bounded=sc["best"][k]["A_hat"], A_hat_unconstrained=sc["best"][k]["A_hat_unconstrained"],
                           q_local=sc["best"][k]["q_local"], global_p=sc["best"][k]["global_p"], ci95=sc["best"][k]["ci95"],
                           ul95_at_k_hat=sc["best"][k]["ul95"]) for k, v in sc["verdicts"].items()},
            calibration=sc["calibration"], robustness=sc["robustness"])
    ex = {n: load("experimental", "official_207d", "exploratory_v1.3", n + ".json") for n in ("observed", "nulls", "validation", "compat")}
    if ex["observed"]:
        o = ex["observed"]
        e = dict(label=o["label"])
        e["observed"] = {t: {pr: {r: {kk: v[pr]["regions"][r][kk] for kk in ("q", "k", "A")} for r in v[pr]["regions"]}
                             for pr in ("profiled", "unprofiled")} for t, v in o["tiers"].items()}
        if ex["nulls"]:
            e["global_p_official"] = {r: dict(q_obs=v["q_obs"], global_p=v["global_p"], n=v["n"]) for r, v in ex["nulls"]["official"]["results"].items()}
        if ex["compat"]:
            e["compatibility"] = {h: dict(t_obs=v["t_obs"], p=v["p_value"]) for h, v in ex["compat"]["tests"].items()}
        s["official_207d_exploratory_v1.3"] = e
    with open(os.path.join(R, "summary.json"), "w") as fh:
        json.dump(s, fh, indent=1)
    print(json.dumps({k: v for k, v in s.items() if k not in ("injection_6yr",)}, indent=1)[:6000])


if __name__ == "__main__":
    main()
