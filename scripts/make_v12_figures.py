#!/usr/bin/env python
"""Figures for amendment v1.2 (official JUNO 207.2-day inputs).  Every curve is SYNTHETIC
(Asimov or toys built from the official prediction); no observed counts are shown."""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from juno_wct.protocol import ROOT  # noqa: E402

R = os.path.join(ROOT, "results", "synthetic", "amendment_v1.2")
F = os.path.join(ROOT, "figures")
TAG = "SYNTHETIC — official JUNO 207.2-day prediction, no observed counts"


def load(n):
    return json.load(open(os.path.join(R, n)))


def save(fig, name):
    os.makedirs(F, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(F, f"{name}.{ext}"), dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def fig_absorption():
    d = load("absorption.json")
    k = np.array(d["k"])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    lab = {"stat_pulls_profiled": "stat + 15 pulls profiled", "stat_csys_profiled": "+ released C_sys",
           "official_full": "+ bin-to-bin (official χ²)", "official_csys_x2": "official, C_sys × 2"}
    for s, l in lab.items():
        v = d["stages"][s]
        ax[0].plot(k, v["mean"], label=l)
        if s == "official_full":
            ax[0].fill_between(k, v["min"], v["max"], alpha=0.2, color="C2", label="official: phase min–max")
    for s, v in d["tao_segment_proxy"].items():
        ax[0].plot(k, v, ls="--", label=f"TAO proxy: {s.split('_')[0]} free segments (assumption)")
    ax[0].set(xlabel="k", ylabel="information retained", ylim=(0, 1.05), title="Ghost-mode absorption by nuisances")
    ax[0].legend(fontsize=7)
    ax[1].plot(k, 100 * np.array(d["stages"]["stat_only_fixed"]["sigma_A"]), label="stat only, nuisances fixed")
    ax[1].plot(k, 100 * np.array(d["stages"]["official_full"]["sigma_A"]), label="official χ², profiled")
    ax[1].axhspan(1.0, 2.0, color="orange", alpha=0.2, label="original band 1–2 %")
    ax[1].set(xlabel="k", ylabel="Fisher σ_A [%]", title="207.2 d amplitude resolution")
    ax[1].legend(fontsize=8)
    fig.suptitle(TAG, fontsize=8)
    save(fig, "fig11_official_absorption")


def fig_calibration():
    S = {s: load(f"nulls_{s}.json") for s in ("S1", "S2", "S3")}
    c = load("calibration.json")["results"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for i, st in enumerate(("T", "T30")):
        bins = np.linspace(0, 14, 57)
        for s, v in S.items():
            ax[i].hist(v[st], bins=bins, histtype="step", density=True, label=f"{s} ({v['ensemble']}, n={v['n']})")
        thr = c[st]["thresholds_from_S1"]
        for al, t in thr.items():
            ax[i].axvline(t, ls=":", color="k")
        ax[i].set(yscale="log", xlabel=st, title=f"{st}: thresholds from S1; exceedance S2 "
                  + ", ".join(f"{float(a):g}:{c[st]['S2']['exceedance'][a]:.3f}" for a in thr))
        ax[i].legend(fontsize=7)
    fig.suptitle(TAG, fontsize=8)
    save(fig, "fig12_official_calibration")


def fig_injection():
    d = load("injection.json")
    rows = d["rows"]
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for A in sorted({r["A"] for r in rows}):
        rr = [r for r in rows if r["A"] == A]
        k = [r["k"] for r in rr]
        ax[0].plot(k, [r["p_detect_T30_95"] for r in rr], "o-", label=f"A = {100*A:.2f} %")
        ax[1].plot(k, [r["A_hat_median"] / A for r in rr], "o-")
        ax[2].plot(k, [r["coverage95"] for r in rr], "o-")
    ax[0].axhline(0.05, color="k", ls=":")
    ax[0].set(xlabel="k (injected)", ylabel="P(T30 > null 95 %)", title="detection probability, 207.2 d")
    ax[1].axhline(1, color="k", ls=":")
    ax[1].set(xlabel="k", ylabel="median Â / A (at true k)", title="amplitude bias")
    ax[2].axhline(0.95, color="k", ls=":")
    ax[2].set(xlabel="k", ylabel="coverage", ylim=(0.5, 1.02), title="95 % profile interval coverage")
    ax[0].legend(fontsize=8)
    fig.suptitle(TAG, fontsize=8)
    save(fig, "fig13_official_injection")


def fig_forecast():
    d = load("sensitivity_forecast.json")
    k = np.array(d["k"])
    fig, ax = plt.subplots(figsize=(6.5, 4))
    for i, (name, rows) in enumerate(d["results"].items()):
        for j, (days, v) in enumerate(rows.items()):
            if days.startswith("207") and i > 0:
                continue
            ax.plot(k, 100 * np.array(v["asimov_ul95_approx"]), color=f"C{j}", ls=["-", "--", ":", "-."][i],
                    label=f"{days}" + (f" — {name}" if j == 3 else ""))
    ax.axhspan(1.0, 2.0, color="orange", alpha=0.2)
    ax.set(xlabel="k", ylabel="Asimov UL95 ≈ 1.65 σ_A [%]", title="Forecasts (conditional, not limits)")
    ax.legend(fontsize=6)
    fig.suptitle(TAG, fontsize=8)
    save(fig, "fig14_official_forecast")


if __name__ == "__main__":
    fig_absorption()
    fig_forecast()
    if os.path.exists(os.path.join(R, "calibration.json")):
        fig_calibration()
    if os.path.exists(os.path.join(R, "injection.json")):
        fig_injection()
