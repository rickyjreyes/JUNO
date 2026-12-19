#!/usr/bin/env python
"""Figures for amendment v1.1 studies (all SYNTHETIC; no observed JUNO count is plotted)."""
from __future__ import annotations

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from juno_wct import j207  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results", "synthetic", "amendment_v1.1")
F = os.path.join(ROOT, "figures")
TAG = "SYNTHETIC / MODEL INPUTS ONLY"


def load(n):
    p = os.path.join(R, n)
    return json.load(open(p)) if os.path.exists(p) else None


def save(fig, name):
    os.makedirs(F, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(F, f"{name}.{ext}"), dpi=150 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def fig_mismatch():
    d = load("model_mismatch.json")
    T = j207.templates()
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    for ks, lab in ((0, "Huber-Mueller, no correction"), (j207.FLUX_KNOT_SPACING_MEV, "with 1 MeV E$_\\nu$ spline (registered)")):
        m = j207.config(truth=True, knot_spacing=ks)
        p = m.nominal()
        p.update(j207.BEST_FIT_RESTATED, dm2_31=j207.dm2_31_restated())
        ours = m.response(p) @ m.signal_cells(p)
        ax[0].step(m.reco_centres, ours / T["signal"], where="mid", label=lab)
    ax[0].axhline(1, color="k", lw=0.6)
    ax[0].set(xlim=(0.9, 8.5), ylim=(0.85, 1.15), xlabel="reconstructed prompt energy [MeV]",
              ylabel="this model / JUNO post-fit prediction", title="Signal-model mismatch (J207 inputs)")
    ax[0].legend(fontsize=8)
    if d:
        k = np.array(d["k_grid_step1"])
        for r in d["results"]:
            ax[1].plot(k, r["q_curve_k_step1"], label=f"knots {r['knot_spacing_mev']:g} MeV" + (" (registered)" if r["registered"] else "")
                       if r["knot_spacing_mev"] else "no correction")
    null = load("nulls_j207_207.2d_setA.json")
    if null:
        ax[1].axhline(np.quantile(null["T"], 0.95), color="grey", ls="--", label="null 95% of T (k 5-25)")
    ax[1].set(xlabel="k", ylabel="q(k) on JUNO's noise-free prediction", title="Spurious ghost statistic from model mismatch")
    ax[1].legend(fontsize=8)
    fig.suptitle(TAG, fontsize=8, color="grey")
    save(fig, "fig7_model_mismatch_j207")


def fig_absorption():
    d = load("absorption.json")
    if not d:
        return
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    for label, r in d["results"].items():
        k = np.array([x["k"] for x in r["rows"]])
        ret = np.array([x["retained_fraction_mean"] for x in r["rows"]])
        lo = np.array([x["retained_fraction_worst_phase"] for x in r["rows"]])
        l, = ax[0].plot(k, ret, label=label)
        ax[0].plot(k, lo, color=l.get_color(), ls=":", lw=0.8)
    ax[0].axvspan(5, 25, color="C2", alpha=0.08, label="Appendix B k = 5-25")
    ax[0].axvspan(25, 30, color="C3", alpha=0.08, label="original k up to 30")
    ax[0].set(xlabel="k", ylabel="Fisher information retained after profiling", ylim=(0, 1.02),
              title="Absorption of the ghost mode by nuisances (dotted: worst phase)")
    ax[0].legend(fontsize=7)
    lab0 = next(iter(d["results"]))
    rows = d["results"][lab0]["rows"]
    k = np.array([x["k"] for x in rows])
    for g in rows[0]["only_group_profiled"]:
        ax[1].plot(k, [x["only_group_profiled"][g] for x in rows], label=g)
    ax[1].set(xlabel="k", ylabel="retained fraction, only this group profiled", ylim=(0, 1.02), title=lab0)
    ax[1].legend(fontsize=7)
    fig.suptitle(TAG, fontsize=8, color="grey")
    save(fig, "fig8_absorption")


def fig_calibration():
    d = load("calibration_j207_207.2d.json")
    A, B = load("nulls_j207_207.2d_setA.json"), load("nulls_j207_207.2d_setB.json")
    if not (d and A and B):
        return
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for stat, lab in (("T", "k 5-25"), ("T30", "k 5-30")):
        a, b = np.sort(A[stat]), np.sort(B[stat])
        ax[0].step(a, 1 - np.arange(a.size) / a.size, where="post", label=f"set A, {lab}")
        ax[0].step(b, 1 - np.arange(b.size) / b.size, where="post", ls="--", label=f"set B, {lab}")
    ax[0].set(yscale="log", xlabel="global statistic", ylabel="P(T >= t)", title="Null survival functions (independent sets)")
    ax[0].legend(fontsize=7)
    h = d["results"]["T"]["A_to_B"]["p_value_histogram_test"]
    ax[1].bar(np.arange(10) / 10 + 0.05, h, width=0.09)
    ax[1].axhline(sum(h) / 10, color="k", ls="--")
    ax[1].set(xlabel="p-value of set-B toys from set-A calibration", ylabel="toys", title=f"Uniformity (KS p = {d['results']['T']['A_to_B']['ks_uniform_p_values']['p']:.2f})")
    for stat, mk in (("T", "o"), ("T30", "s")):
        r = d["results"][stat]["A_to_B"]
        al = [float(x) for x in r["test_exceedance_at_gv"]]
        ex = [r["test_exceedance_at_gv"][x] for x in r["test_exceedance_at_gv"]]
        se = [r["binomial_se"][x] for x in r["test_exceedance_at_gv"]]
        ax[2].errorbar(al, ex, yerr=se, fmt=mk, label=f"{stat}: GV thresholds from A, tested on B")
        al2 = [float(x) for x in r["test_exceedance_at_empirical"]]
        ax[2].plot(al2, list(r["test_exceedance_at_empirical"].values()), mk, mfc="none", label=f"{stat}: empirical thresholds")
    xx = np.logspace(-3.5, 0, 10)
    ax[2].plot(xx, xx, "k--", lw=0.7)
    ax[2].set(xscale="log", yscale="log", xlabel="nominal alpha", ylabel="exceedance in independent set", title="Calibration closure")
    ax[2].legend(fontsize=7)
    fig.suptitle(TAG, fontsize=8, color="grey")
    save(fig, "fig9_independent_calibration_j207")


def fig_sensitivity():
    d = load("sensitivity.json")
    pw = load("power_j207_207.2d.json")
    if not d:
        return
    fig, ax = plt.subplots(figsize=(10, 5))
    k = np.array(d["k"])
    for v in d["variants"]:
        ul = np.array(v["asimov_ul95"])
        ls = "-" if "6 yr" in v["label"] else ("--" if "207.2" in v["label"] else ":")
        ax.plot(k, ul * 100, ls, label=v["label"])
    if pw:
        ax.fill_between(pw["k"], np.array(pw["q16"]) * 100, np.array(pw["q84"]) * 100, color="k", alpha=0.12,
                        label="J207 207.2 d: toy 16-84% expected UL95")
        ax.plot(pw["k"], np.array(pw["median_ul95"]) * 100, "k-", lw=2, label="J207 207.2 d: toy median expected UL95")
    ax.axhspan(1.50, 1.69, color="C3", alpha=0.25, label="Appendix B band")
    ax.axhspan(1.0, 2.0, color="C1", alpha=0.10, label="original 1-2%")
    ax.set(yscale="log", xlabel="k", ylabel="expected one-sided 95% UL on A [%]",
           title="Projected limits depend on simulated inputs and nuisance assumptions (Asimov: relative use only)")
    ax.legend(fontsize=7, bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.suptitle(TAG, fontsize=8, color="grey")
    save(fig, "fig10_sensitivity_dependence")


if __name__ == "__main__":
    fig_mismatch()
    fig_absorption()
    fig_calibration()
    fig_sensitivity()
