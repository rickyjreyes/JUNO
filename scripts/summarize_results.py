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


def main():
    s = dict(
        empirical_status=(load("experimental", "score_status.json") or {}).get("status", "NOT_RUN"),
        empirical_verdict="NOT_TESTED (official JUNO numerical inputs unavailable in this environment)",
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
    with open(os.path.join(R, "summary.json"), "w") as fh:
        json.dump(s, fh, indent=1)
    print(json.dumps({k: v for k, v in s.items() if k not in ("injection_6yr",)}, indent=1)[:6000])


if __name__ == "__main__":
    main()
