#!/usr/bin/env python
"""Publication figures from committed result files (SVG + PNG under figures/).

Every figure built from synthetic results says "SYNTHETIC" in its title.
"""
from __future__ import annotations

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from juno_wct import paper  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "figures")
RES = os.path.join(ROOT, "results")
C1, C2, C3, GREY, INK, INK2 = "#257de0", "#f47230", "#00b894", "#9c9c9c", "#191919", "#666666"
BAND = (0.0150, 0.0169)

plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "lines.linewidth": 2,
                     "legend.frameon": False, "savefig.bbox": "tight"})


def load(*p):
    path = os.path.join(RES, *p)
    return json.load(open(path)) if os.path.exists(path) else None


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".svg"))
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=200)
    plt.close(fig)
    print("figure", name)


def fig_audit():
    d = load("paper_audit.json")
    if not d:
        return
    E = np.linspace(0.5, 12, 500)
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    ax.plot(E, [100 * paper.minimum_amplitude(e, 20) for e in E], color=C1, label="Eq. 28, k = 20, β = 1.5% (recomputed)")
    ax.axhline(1.6, color=INK2, lw=1, ls="--")
    ax.text(11.9, 1.61, "A_g = 1.6%", ha="right", va="bottom", color=INK2, fontsize=9)
    rows = d["table3"]
    yes = [r for r in rows if r["flag_published"].startswith("Yes")]
    no = [r for r in rows if not r["flag_published"].startswith("Yes")]
    wrong = [r for r in rows if not r["flag_ok"]]
    ax.scatter([r["E_mev"] for r in yes], [r["Amin_published_pct"] for r in yes], s=36, color=C3, zorder=3, label='printed "Yes"', edgecolor="white", linewidth=1)
    ax.scatter([r["E_mev"] for r in no], [r["Amin_published_pct"] for r in no], s=36, color=GREY, zorder=3, label='printed "No"', edgecolor="white", linewidth=1)
    ax.scatter([r["E_mev"] for r in wrong], [r["Amin_published_pct"] for r in wrong], s=110, facecolor="none", edgecolor=C2, linewidth=1.6, zorder=4, label="flag contradicts Eq. 28")
    xc = d["summary"]["detectability_crossover_mev_recomputed"]
    ax.axvline(xc, color=C2, lw=1)
    ax.text(xc + 0.15, 1.75, f"true crossover {xc:.2f} MeV\n(paper: ≈1.1 MeV)", color=INK, fontsize=9)
    ax.set_xlabel("Deposited energy E [MeV]")
    ax.set_ylabel("Minimum intrinsic amplitude A_min [%]")
    ax.set_title("Audit of paper Table 3 detectability flags (analytic)", loc="left", fontsize=11)
    ax.legend(fontsize=8, loc="upper right")
    save(fig, "fig1_paper_table3_audit")


def fig_damping():
    d = load("synthetic", "crosscheck.json")
    if not d:
        return
    rows = d["damping_eq14_vs_folded"]
    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    for E0, c in zip((2.0, 4.0, 8.0), (C1, C2, C3)):
        rr = [r for r in rows if r["E"] == E0]
        k = [r["k"] for r in rr]
        ax.plot(k, [100 * r["eq14_Aeff"] for r in rr], color=c, lw=1.5)
        ax.scatter(k, [100 * r["folded_Aeff"] for r in rr], color=c, s=40, zorder=3, edgecolor="white", linewidth=1)
        ax.text(k[-1] + 0.6, 100 * rr[-1]["eq14_Aeff"], f"E = {E0:g} MeV", color=INK, va="center", fontsize=9)
    ax.set_xlim(3, 36)
    ax.set_xlabel("Log-frequency k")
    ax.set_ylabel("Effective amplitude A_eff [%]  (A_g = 1.5%)")
    ax.set_title("Eq. 14 damping (lines) vs full response folding (dots)", loc="left", fontsize=11)
    save(fig, "fig2_damping_crosscheck")


def fig_baseline():
    d = load("synthetic", "baseline.json")
    if not d:
        return
    s = d["spectrum"]
    x = np.array(s["reco_centres"])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    a1.plot(x, np.array(s["unoscillated"]) + np.array(s["background"]), color=GREY, lw=1.5, label="no oscillation")
    a1.plot(x, s["expected_total"], color=C1, label="three-flavour + backgrounds")
    a1.fill_between(x, 0, s["background"], color=C2, alpha=0.35, lw=0, label="backgrounds")
    a1.set_xlabel("Reconstructed prompt energy [MeV]")
    a1.set_ylabel("Expected events / 50 keV (59.1 d)")
    a1.set_title("SYNTHETIC JUNO-like baseline expectation", loc="left", fontsize=11)
    a1.legend(fontsize=8)
    p = d["pee"]
    a2.plot(p["E_nu"], p["vacuum"], color=GREY, lw=1.2, label="vacuum (closed form)")
    a2.plot(p["E_nu"], p["matter"], color=C1, lw=1.2, label="matter (numerical, ρ = 2.45 g/cm³)")
    a2.set_xlabel("Antineutrino energy [MeV]")
    a2.set_ylabel("P(ν̄e → ν̄e), L = 52.5 km")
    a2.set_title("Three-flavour survival probability", loc="left", fontsize=11)
    a2.legend(fontsize=8)
    save(fig, "fig3_baseline_synthetic")


def fig_nulls():
    a = load("synthetic", "nulls_primary_59.1d.json")
    b = load("synthetic", "nulls_primary_6yr.json")
    if not a:
        return
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    bins = np.linspace(0, 25, 51)
    for d, c, lab in ((a, C1, "59.1 d"), (b, C2, "6 yr")):
        if d:
            a1.hist(d["T"], bins=bins, density=True, histtype="step", color=c, lw=1.8, label=f"{lab}: N = {d['n_toys']}")
    from scipy.stats import chi2
    xx = np.linspace(0, 25, 300)
    a1.plot(xx, chi2.pdf(xx, 2), color=GREY, lw=1.2, ls="--", label="χ²(2), single k (no trials)")
    a1.set_yscale("log")
    a1.set_ylim(1e-4, 1)
    a1.set_xlabel("Global statistic T = max_k Δ(−2 ln L)")
    a1.set_ylabel("Density")
    a1.set_title("SYNTHETIC null calibration (look-elsewhere)", loc="left", fontsize=11)
    a1.legend(fontsize=8)
    q = np.sort(a["q_k15"])
    a2.plot(chi2.ppf((np.arange(1, q.size + 1) - 0.5) / q.size, 2), q, color=C1, lw=1.5, label="59.1 d, k = 15")
    if b:
        qb = np.sort(b["q_k15"])
        a2.plot(chi2.ppf((np.arange(1, qb.size + 1) - 0.5) / qb.size, 2), qb, color=C2, lw=1.5, label="6 yr, k = 15")
    a2.plot([0, 15], [0, 15], color=GREY, lw=1, ls="--")
    a2.set_xlabel("χ²(2) quantile")
    a2.set_ylabel("Toy q at fixed k")
    a2.set_title("Local statistic vs χ²(2) (A ≤ 3% bound active)", loc="left", fontsize=11)
    a2.legend(fontsize=8)
    save(fig, "fig4_null_calibration_synthetic")


def fig_injection():
    d = load("synthetic", "injection_2191.5d.json")
    if not d:
        return
    S = d["summary"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8))
    for k, c in zip((5.0, 15.0, 25.0), (C1, C2, C3)):
        rr = [r for r in S if r["k"] == k]
        A = np.array([r["A"] for r in rr]) * 100
        m = np.array([r["mean_A_hat_at_true_k"] for r in rr]) * 100
        e = np.array([r["sd_A_hat"] for r in rr]) * 100
        a1.errorbar(A + (k - 15) * 0.01, m, yerr=e, fmt="o", color=c, ms=5, capsize=2, lw=1.2, label=f"k = {k:g}")
    a1.plot([0, 3.2], [0, 3.2], color=GREY, lw=1, ls="--")
    a1.axvspan(BAND[0] * 100, BAND[1] * 100, color=C2, alpha=0.12, lw=0)
    a1.set_xlabel("Injected A_g [%]")
    a1.set_ylabel("Recovered Â at true k [%] (mean ± sd)")
    a1.set_title("SYNTHETIC injection–recovery, 6 yr", loc="left", fontsize=11)
    a1.legend(fontsize=8)
    A_vals = sorted({r["A"] for r in S if r["A"] > 0})
    cov68 = [np.mean([r["coverage68"] for r in S if r["A"] == A]) for A in A_vals]
    cov95 = [np.mean([r["coverage95"] for r in S if r["A"] == A]) for A in A_vals]
    a2.plot(np.array(A_vals) * 100, cov68, "o-", color=C1, label="68% interval")
    a2.plot(np.array(A_vals) * 100, cov95, "o-", color=C2, label="95% interval")
    a2.axhline(0.68, color=C1, lw=1, ls=":")
    a2.axhline(0.95, color=C2, lw=1, ls=":")
    a2.set_ylim(0.4, 1.02)
    a2.set_xlabel("Injected A_g [%]")
    a2.set_ylabel("Empirical coverage (fixed true k)")
    a2.set_title("Profile-likelihood amplitude interval coverage", loc="left", fontsize=11)
    a2.legend(fontsize=8, loc="lower right")
    save(fig, "fig5_injection_recovery_synthetic")


def fig_power():
    d = load("synthetic", "power.json")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    cols = {"first_release_like_59.1d": C1, "1yr": C2, "3yr": C3, "6yr": INK}
    for r in d["results"]:
        lab = r["config"]["label"]
        if lab not in cols or r["config"].get("shape_sigma") != 0.01:
            continue
        ul = np.array(r["median_ul95"]) * 100
        ax.plot(r["k"], ul, color=cols[lab], lw=1.8)
        ax.text(r["k"][-1] + 0.3, ul[-1], lab.replace("first_release_like_", ""), color=INK, va="center", fontsize=9)
    pt = load("synthetic", "power_toys.json")
    if pt:
        for lab, r in pt["results"].items():
            if lab in cols:
                ax.errorbar(r["k"], np.array(r["median_ul95"]) * 100,
                            yerr=[np.array(r["median_ul95"]) * 100 - np.array(r["q16_ul95"]) * 100,
                                  np.array(r["q84_ul95"]) * 100 - np.array(r["median_ul95"]) * 100],
                            fmt="o", color=cols[lab], ms=5, capsize=2, lw=1, mec="white", mew=0.8)
        ax.text(33.3, 0.42, "lines: Asimov (optimistic)\ndots: toy median, 16–84%", ha="right", fontsize=8, color=INK2)
    ax.axhspan(BAND[0] * 100, BAND[1] * 100, color=C2, alpha=0.18, lw=0)
    ax.text(25.6, BAND[1] * 100 + 0.04, "Appendix B band\n1.50–1.69%", fontsize=8, color=INK)
    ax.axvspan(5, 25, color=GREY, alpha=0.06, lw=0)
    ax.set_yscale("log")
    ax.set_xlim(4.5, 33.5)
    ax.set_xlabel("Log-frequency k")
    ax.set_ylabel("Median expected 95% UL on A_g [%]")
    ax.set_title("SYNTHETIC expected 95% limits under A = 0, 1% reactor fine structure", loc="left", fontsize=11)
    save(fig, "fig6_expected_sensitivity_synthetic")


if __name__ == "__main__":
    for f in (fig_audit, fig_damping, fig_baseline, fig_nulls, fig_injection, fig_power):
        f()
