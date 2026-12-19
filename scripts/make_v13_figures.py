#!/usr/bin/env python
"""Figures 15-18 for the EXPLORATORY post-unblinding analysis (amendment v1.3).

Reads results/experimental/official_207d/exploratory_v1.3/{observed,maps,nulls}.json and writes
figures/fig15-18_*.png.  Every figure is stamped EXPLORATORY / POST-UNBLINDING.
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
from juno_wct import explore as X  # noqa: E402
from juno_wct.protocol import ROOT  # noqa: E402

D = os.path.join(ROOT, "results", "experimental", "official_207d", "exploratory_v1.3")
FIG = os.path.join(ROOT, "figures")
# reference categorical palette (validated slots, fixed order)
C1, C2, C3, C4, C5, C6, C7, C8 = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"
INK, INK2 = "#191919", "#666666"
STAMP = "EXPLORATORY / POST-UNBLINDING (v1.3) - official JUNO 207.2 d data - not the frozen test"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.6, "legend.frameon": False})


def _load(n):
    p = os.path.join(D, n)
    return json.load(open(p)) if os.path.exists(p) else None


def _stamp(fig):
    fig.text(0.5, 0.995, STAMP, ha="center", va="top", fontsize=7.5, color=INK2)


def _bands(ax, kmax_draw):
    ax.fill_between([5, 30], 1.0, 2.0, color=C2, alpha=0.22, lw=0, label="original: A 1-2 %, k 5-30")
    ax.fill_between([5, 25], 1.50, 1.69, color=C3, alpha=0.55, lw=0, label="Appendix B: A 1.50-1.69 %, k 5-25")


def fig15(obs):
    r = obs["residuals_official"]
    e = np.array(r["edges"])
    Ec = 0.5 * (e[1:] + e[:-1])
    from juno_wct import official as O
    Dobs = O.observed_counts(_caller_ok=True)
    mu, s = np.array(r["mu_null"]), np.array(r["sigma_diag"])
    fig, ax = plt.subplots(2, 1, figsize=(7.5, 5.6), sharex=True, gridspec_kw=dict(height_ratios=[1.3, 1]))
    ax[0].axhline(0, color=INK2, lw=0.8)
    ax[0].plot(Ec, (Dobs - mu) / s, "o", ms=3.2, color=INK, label="data - standard 3-flavour fit (official chi^2)")
    best = obs["tiers"]["official"]["profiled"]["regions"]
    for key, col, lab in (("H_free_30", C2, "unrestricted best fit, k 5-30"), ("H_B", C3, "Appendix B band best fit"),
                          ("H_free_60", C7, "unrestricted, broad k 5-60")):
        if key in r["ghost_shift_linear"]:
            b = best[key]
            ax[0].plot(Ec, np.array(r["ghost_shift_linear"][key]) / s, color=col,
                       label=f"{lab}: k={b['k']:.1f}, A={100 * b['A']:.2f} %, dchi2={b['q']:.2f}")
    ax[0].set_ylabel("residual / sigma_diag")
    ax[0].legend(fontsize=7, loc="upper right")
    ax[0].set_ylim(-4, 4.6)
    ratio = Dobs / mu
    ax[1].axhline(1, color=INK2, lw=0.8)
    ax[1].errorbar(Ec, ratio, yerr=s / mu, fmt="o", ms=2.6, color=INK, elinewidth=0.6)
    ax[1].set_ylabel("data / standard fit")
    ax[1].set_xlabel("prompt energy [MeV]")
    ax[1].set_ylim(0.5, 1.5)
    _stamp(fig)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(os.path.join(FIG, "fig15_v13_residuals.png"), dpi=150)
    plt.close(fig)


def fig16(obs, nulls):
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    t = obs["tiers"]
    k = np.array(t["official"]["profiled"]["q_scan"]["k"])
    ax.axvspan(5, 25, color=C3, alpha=0.08, lw=0)
    ax.axvspan(25, 30, color=C2, alpha=0.08, lw=0)
    for tier, col, ls, lab in (("official", C1, "-", "official chi^2, nuisances profiled"),
                               ("stat", C2, "--", "statistical only, profiled"),
                               ("gp_sys", C6, ":", "substitute systematics (assumed), profiled")):
        ax.plot(k, t[tier]["profiled"]["q_scan"]["q_unconstrained"], color=col, ls=ls, lw=1.3 if tier == "official" else 1.1, label=lab)
    ax.plot(k, t["official"]["unprofiled"]["q_scan"]["q_unconstrained"], color=C7, lw=0.9, alpha=0.8, label="official chi^2, nuisances fixed")
    if nulls:
        res = nulls["official"]["results"]
        for key, xs, col in (("H_free_30", (5, 30), INK2), ("H_free_60", (5, 60), INK)):
            q95, q3 = res[key]["quantiles"]["0.95"], res[key]["quantiles"]["0.99865"]
            ax.hlines([q95], *xs, colors=col, linestyles="--", lw=0.8)
            ax.hlines([q3], *xs, colors=col, linestyles="-.", lw=0.8)
            ax.text(xs[1], q3, f" 3 sigma global, k {xs[0]}-{xs[1]}", fontsize=6.5, color=col, va="bottom", ha="right")
            ax.text(xs[1], q95, f" 95 % global, k {xs[0]}-{xs[1]}", fontsize=6.5, color=col, va="bottom", ha="right")
    ax.set_xlabel("log-frequency k")
    ax.set_ylabel("dchi2 vs standard (phase, A free)")
    ax.set_xlim(5, 60)
    ax.text(15, -1.6, "Appendix B k range", fontsize=6.5, color=INK2, ha="center")
    ax.text(27.5, -1.6, "orig. to 30", fontsize=6.5, color=INK2, ha="center")
    ax.set_ylim(-2.2, 23)
    fig.legend(*ax.get_legend_handles_labels(), fontsize=7, loc="lower center", ncol=2)
    _stamp(fig)
    fig.tight_layout(rect=(0, 0.1, 1, 0.97))
    fig.savefig(os.path.join(FIG, "fig16_v13_frequency_scan.png"), dpi=150)
    plt.close(fig)


def fig17(obs, maps, nulls):
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.8), gridspec_kw=dict(width_ratios=[1.5, 1]))
    for ax, kmax in ((axs[0], 60), (axs[1], 30)):
        mp = maps["maps"]["official"]
        k, A, q = np.array(mp["k"]), 100 * np.array(mp["A"]), np.array(mp["q"], float).T
        sel = k <= kmax + 1e-9
        dq = q[:, sel].max() - q[:, sel]
        cs = ax.contourf(k[sel], A, dq, levels=[0, 2.30, 6.18, 11.83, 1e9], colors=[C1, "#7fb2ec", "#d3e5f8", "#ffffff"], alpha=0.85)
        ax.contour(k[sel], A, dq, levels=[2.30, 6.18, 11.83], colors=[C1], linewidths=0.7)
        _bands(ax, kmax)
        kb = np.linspace(5, 25, 50)
        ax.plot(kb, 100 * X.table_b1_amplitude(kb), color=C6, lw=1.4, label="Appendix B Table B.1 A_g(k)")
        ul = obs["tiers"]["official"]["profiled"]["ul95"]
        ku, uu = np.array(ul["k"]), 100 * np.array(ul["value"], float)
        ax.plot(ku[ku <= kmax], uu[ku <= kmax], color=C8, lw=1.3, label="observed UL95(k) (profile, dchi2 = 2.71)")
        if nulls and "expected_ul95" in nulls:
            e = nulls["expected_ul95"]
            ke = np.array(e["k"])
            m = ke <= kmax
            ax.plot(ke[m], 100 * np.array(e["median"])[m], color=C8, ls="--", lw=1.0, label="expected UL95 median (null toys)")
        b = obs["tiers"]["official"]["profiled"]["regions"]["H_free_30" if kmax == 30 else "H_free_60"]
        ax.plot([b["k"]], [100 * b["A"]], marker="x", color=INK, ms=7, mew=1.6, ls="none", label=f"best fit k={b['k']:.1f}, A={100 * b['A']:.1f} %")
        ax.set_xlim(5, kmax)
        ax.set_ylim(0, 15)
        ax.set_xlabel("log-frequency k")
        ax.set_ylabel("amplitude A [%]")
    axs[0].set_title("dchi2(k, A) vs best fit, k 5-60 (shading: 2.30 / 6.18 / 11.83)", fontsize=8)
    axs[1].set_title("zoom: k 5-30 (best fit within k 5-30)", fontsize=8)
    h, lab = axs[1].get_legend_handles_labels()
    fig.legend(h, lab, fontsize=7, loc="lower center", ncol=3)
    _stamp(fig)
    fig.tight_layout(rect=(0, 0.11, 1, 0.97))
    fig.savefig(os.path.join(FIG, "fig17_v13_amplitude_frequency.png"), dpi=150)
    plt.close(fig)


def fig18(obs, nulls):
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.9))
    t = obs["tiers"]
    k = np.array(t["official"]["profiled"]["ul95"]["k"])
    if nulls and "expected_ul95" in nulls:
        e = nulls["expected_ul95"]
        ax[0].fill_between(k, 100 * np.array(e["q16"]), 100 * np.array(e["q84"]), color=C1, alpha=0.18, lw=0, label="expected 16-84 % (null toys)")
        ax[0].plot(k, 100 * np.array(e["median"]), color=C1, ls="--", lw=1.1, label="expected median")
    for tier, col, lab in (("official", INK, "observed, official chi^2"), ("stat", C2, "observed, statistical only"),
                           ("gp_sys", C6, "observed, substitute systematics")):
        ax[0].plot(k, 100 * np.array(t[tier]["profiled"]["ul95"]["value"], float), color=col, lw=1.2 if tier == "official" else 0.9, label=lab)
    ax[0].fill_between([5, 30], 1.0, 2.0, color=C2, alpha=0.22, lw=0, label="original 1-2 %")
    ax[0].fill_between([5, 25], 1.50, 1.69, color=C3, alpha=0.55, lw=0, label="Appendix B 1.50-1.69 %")
    ax[0].set_xlabel("log-frequency k")
    ax[0].set_ylabel("UL95 on A [%]")
    ax[0].set_ylim(0, 16)
    ax[0].set_xlim(5, 60)
    ax[0].legend(fontsize=6.5, loc="upper left")
    sm = obs["smearing_dilution"]
    ks = np.array(sm["k"])
    ax[1].plot(ks, sm["r_signal"], color=C1, label="modulation surviving response (smearing, binning)")
    ax[1].plot(ks, sm["r_total"], color=C2, label="... and background dilution")
    ax[1].plot(k, t["official"]["information_retained"]["value"], color=C7, label="information kept after 15-parameter profile")
    sg = np.array(t["official"]["profiled"]["fisher_sigma_A"]["value"], float)
    sg0 = np.array(t["official"]["unprofiled"]["fisher_sigma_A"]["value"], float)
    ax[1].plot(k, sg0 / sg, color=C6, ls="--", label="sigma_A(fixed) / sigma_A(profiled)")
    ax[1].set_ylim(0, 1.05)
    ax[1].set_xlim(5, 60)
    ax[1].set_xlabel("log-frequency k")
    ax[1].set_ylabel("fraction")
    ax[1].legend(fontsize=6.5, loc="lower left")
    _stamp(fig)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(FIG, "fig18_v13_sensitivity_absorption.png"), dpi=150)
    plt.close(fig)


def main():
    obs, maps, nulls = _load("observed.json"), _load("maps.json"), _load("nulls.json")
    os.makedirs(FIG, exist_ok=True)
    fig15(obs)
    fig16(obs, nulls)
    fig17(obs, maps, nulls)
    fig18(obs, nulls)
    print("figures 15-18 written")


if __name__ == "__main__":
    main()
