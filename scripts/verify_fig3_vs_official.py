#!/usr/bin/env python
"""Independent verification of the Fig. 3 vector extraction against the official numerical release.

Compares data/experimental/juno_207d_arxiv_2609.37895v2/fig3_extracted.csv (from the PDF's vector
graphics, scripts/extract_fig3.py) with prompt_energy_spectrum.csv of the arXiv:2609.37895v2
ancillary release (scripts/fetch_official.py).  POST-UNBLINDING: reads the released Nobs column.
Writes results/experimental/official_207d/fig3_vs_official.json.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from juno_wct import official as O  # noqa: E402
from juno_wct.protocol import ROOT  # noqa: E402

CSV = os.path.join(ROOT, "data", "experimental", "juno_207d_arxiv_2609.37895v2", "fig3_extracted.csv")
OUT = os.path.join(ROOT, "results", "experimental", "official_207d", "fig3_vs_official.json")


def read_extraction(path=CSV):
    lines = open(path).read().splitlines()
    hdr = [ln for ln in lines if ln.startswith("#")][-1].lstrip("# ").split(",")
    data = np.loadtxt([ln for ln in lines if not ln.startswith("#")], delimiter=",", ndmin=2)
    return {c: data[:, i] for i, c in enumerate(hdr)}


def compare(x, official_dir=O.DIR):
    t = np.loadtxt(os.path.join(official_dir, O.F_PROMPT), delimiter=",", comments="#", ndmin=2)
    off = {c: t[:, i] for i, c in enumerate(O._PROMPT_COLS)}
    out = dict(n_bins=int(t.shape[0]))
    out["edges_max_abs_diff_MeV"] = float(max(np.abs(x["E_lo"] - (off["Ec"] - off["Ewid"] / 2)).max(),
                                             np.abs(x["E_hi"] - (off["Ec"] + off["Ewid"] / 2)).max()))
    out["Nobs_identical_after_rounding"] = bool(np.array_equal(np.round(x["N_obs"]), off["Nobs"]))
    out["Nobs_max_abs_diff_unrounded"] = float(np.abs(x["N_obs"] - off["Nobs"]).max())
    out["Nobs_sum_extracted"] = float(np.round(x["N_obs"]).sum())
    out["Nobs_sum_official"] = float(off["Nobs"].sum())
    out["stat_err_max_abs_diff"] = float(np.abs(0.5 * (x["stat_err_up"] + x["stat_err_dn"]) - off["Nobserr"]).max())
    cmp = {}
    for ce, co in (("Npred_best_fit", "Npred_best_fit"), ("Npred_signal", "Npred_signal"), ("Npred_unosc", "Npred_unosc"),
                   ("Npred_9Li8He", "Npred_9Li8He"), ("Npred_Geonu", "Npred_Geonu"), ("Npred_WorldRea", "Npred_WorldRea"),
                   ("Npred_Bipo", "Npred_Bipo"), ("Npred_OtherBkg", "Npred_OtherBkg")):
        d = x[ce] - off[co]
        ok = np.isfinite(d)
        cmp[ce] = dict(max_abs=float(np.abs(d[ok]).max()), rms=float(np.sqrt(np.mean(d[ok] ** 2))),
                       sum_extracted=float(np.nansum(x[ce])), sum_official=float(off[co].sum()), worst_bin_E=float(x["E_c"][ok][np.argmax(np.abs(d[ok]))]))
    out["curves"] = cmp
    resid_off = (off["Nobs"] - off["Npred_best_fit"]) / np.sqrt(off["Nobs"])
    out["residual_panel_b_vs_official_max_abs"] = float(np.nanmax(np.abs(x["resid_panel_b"] - resid_off)))
    return out


def main():
    x = read_extraction()
    if not os.path.exists(os.path.join(O.DIR, O.F_PROMPT)):
        print("official release not fetched (python scripts/fetch_official.py); nothing to compare")
        return 0
    out = dict(label="POST-UNBLINDING verification: PDF vector extraction vs official numerical release", **compare(x))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(out, open(OUT, "w"), indent=1)
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
