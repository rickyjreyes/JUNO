#!/usr/bin/env python
"""One-shot scoring of OFFICIAL JUNO data under the frozen protocol.

Refuses to run unless (1) the frozen protocol and engine files match
protocols/FREEZE_RECORD.json and (2) data/official/manifest.json passes provenance
checks (SHA-256 of every file, collaboration source, public date, not digitised).
When the official inputs are absent it writes a BLOCKED record that lists the exact
missing inputs and never substitutes synthetic or digitised values.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import analysis  # noqa: E402
from juno_wct.io import OFFICIAL_DIR, ProvenanceError, classify_release, load_official  # noqa: E402
from juno_wct.protocol import PROTOCOL_PATH, ROOT, kgrid, load_protocol, sha256_file  # noqa: E402

FREEZE = os.path.join(ROOT, "protocols", "FREEZE_RECORD.json")
OUTDIR = os.path.join(ROOT, "results", "experimental")

BLOCKER = {
    "summary": "Official JUNO numerical spectra, bin edges, response, background predictions, covariance or likelihood were not obtainable from this environment.",
    "required_inputs": [
        "observed IBD candidate counts per reconstructed prompt-energy bin, with bin edges",
        "live time / exposure and reactor operating history for the released dataset",
        "official no-oscillation or best-fit predicted signal spectrum (true or reconstructed energy)",
        "detector response (energy non-linearity, resolution, response matrix or folding prescription)",
        "background spectra and rate uncertainties per component",
        "covariance matrices (statistical and systematic) or the collaboration likelihood",
    ],
    "searched": {
        "zenodo.org (allowed)": "API searches for JUNO collaboration data: only conference talks/posters found (e.g. 10.5281/zenodo.19764302, figures only, no numerical tables).",
        "github.com (allowed)": "repository search: no official JUNO data release found.",
        "arxiv.org, hepdata.net, nature.com": "not reachable: outside this session's network allowlist (DNS/proxy refusal).",
    },
    "candidate_official_sources": [
        "JUNO, First measurement of reactor neutrino oscillations at JUNO, arXiv:2511.14593 / Nature (2026), doi:10.1038/s41586-026-10538-z",
        "JUNO, Measurement of neutrino oscillation parameters at JUNO and indication of the neutrino mass ordering, arXiv:2609.37895 (2026-09)",
        "HEPData records of the above, if published",
    ],
    "policy": "No synthetic, digitised or approximated observation has been substituted.",
}


def verify_freeze():
    if not os.path.exists(FREEZE):
        return False, "protocols/FREEZE_RECORD.json missing"
    rec = json.load(open(FREEZE))
    bad = []
    for rel, h in rec["sha256"].items():
        p = os.path.join(ROOT, rel)
        if not os.path.exists(p) or sha256_file(p) != h:
            bad.append(rel)
    return (not bad), (f"hash mismatch: {bad}" if bad else rec)


def write(obj, name):
    os.makedirs(OUTDIR, exist_ok=True)
    path = os.path.join(OUTDIR, name)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1)
    print("wrote", path)
    return path


def decide(proto, best, global_p, ul, ul_expected, band, kmin, kmax):
    rules = []
    det = global_p < 0.00135
    if det:
        rules.append("DETECTION_CANDIDATE")
    excluded = np.asarray(ul) < band[0]
    if excluded.all():
        verdict = "BAND_EXCLUDED"
    elif det and best["ci95"][0] <= band[1] and best["ci95"][1] >= band[0] and kmin <= best["k"] <= kmax:
        verdict = "BAND_SUPPORTED"
    elif excluded.any():
        verdict = "BAND_PARTIALLY_EXCLUDED"
    else:
        verdict = "INCONCLUSIVE"
    underpowered = float(np.mean(np.asarray(ul_expected) > band[0])) > 0.5
    return verdict, rules, underpowered


def score_input(d, proto, simulations=None):
    """Apply the frozen primary test to one analysis input (dict in DATA_FORMAT.md form)."""
    from scipy.stats import chi2, norm
    pt = proto["primary_test"]
    grid = kgrid(pt)
    amax = pt["amplitude_bounds"][1]
    band = proto["historical_prediction"]["appendix_b_amplitude"]
    sims = simulations or pt["null_toys"]
    res = analysis.scan(d, simulations=sims, seed=pt["seed"], grid=grid, amax=amax)
    A_grid = np.round(np.arange(0, 0.1001, 0.0002), 6)
    A, q, a_hat, _ = analysis.amplitude_profile(d, res["k"], A_grid)
    q = q - q.min()
    ci68 = [float(A[q <= 1.0].min()), float(A[q <= 1.0].max())]
    ci95 = [float(A[q <= 3.84].min()), float(A[q <= 3.84].max())]
    ul = analysis.upper_limits(d, grid, A_grid)
    # Power gate: toy-based median expected UL95 under the null (computed without the observed counts)
    ul_exp, ul_exp_lo, ul_exp_hi = analysis.expected_upper_limits(d, grid[::5], ntoys=200, seed=pt["seed"])
    ul_exp = np.interp(grid, grid[::5], ul_exp)
    best = dict(k=res["k"], A=res["amplitude"], phi=res["phase"], q_local=res["delta_chi2"], ci68=ci68, ci95=ci95)
    p_loc = float(chi2.sf(res["delta_chi2"], 2))
    verdict, rules, underpowered = decide(proto, best, res["global_p"], ul, ul_exp, band, *proto["historical_prediction"]["appendix_b_k"])
    return dict(engine="gaussian-covariance (analysis.py)", best_fit=best, local_p_asymptotic=p_loc,
                local_Z=float(norm.isf(p_loc)), global_p=res["global_p"], global_Z=float(norm.isf(res["global_p"])),
                simulations=sims, ul95=dict(k=grid.tolist(), observed=ul.tolist(), expected_median_toys=ul_exp.tolist(),
                          expected_band_k=grid[::5].tolist(), expected_16=ul_exp_lo.tolist(), expected_84=ul_exp_hi.tolist()),
                verdict=verdict, flags=rules + (["UNDERPOWERED"] if underpowered else []),
                note="Statistical significance is not a spectral amplitude; amplitudes are intrinsic fractional modulations A_g.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--official-dir", default=OFFICIAL_DIR)
    ap.add_argument("--simulations", type=int, default=None)
    a = ap.parse_args()
    proto = load_protocol()
    ok, info = verify_freeze()
    stamp = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    if not ok:
        write(dict(status="REFUSED_PROTOCOL_NOT_FROZEN", detail=info, generated_utc=stamp), "score_status.json")
        sys.exit(2)
    try:
        man, d = load_official(a.official_dir)
    except FileNotFoundError as exc:
        write(dict(status="BLOCKED_NO_OFFICIAL_DATA", data_kind="none", detail=str(exc), blocker=BLOCKER,
                   protocol_sha256=sha256_file(PROTOCOL_PATH), generated_utc=stamp,
                   empirical_verdict="NOT_TESTED"), "score_status.json")
        print("BLOCKED: no official JUNO inputs; nothing scored.")
        return 0
    except ProvenanceError as exc:
        write(dict(status="REFUSED_PROVENANCE", detail=str(exc), generated_utc=stamp, empirical_verdict="NOT_TESTED"), "score_status.json")
        sys.exit(3)

    cls = classify_release(man["release"]["public_date"], proto["frozen_utc"])
    out = score_input(d, proto, a.simulations)
    verdict, underpowered = out["verdict"], "UNDERPOWERED" in out["flags"]
    out = dict(status="SCORED", data_kind="experimental", release=man["release"], classification=cls,
               protocol_id=proto["protocol_id"], protocol_sha256=sha256_file(PROTOCOL_PATH), freeze_record=info,
               generated_utc=stamp, **out)
    if cls == "prospective":
        if underpowered:
            out["prospective_verdict"] = "NOT_ELIGIBLE_UNDERPOWERED (scored and reported; cannot by itself pass or fail)"
        else:
            out["prospective_verdict"] = {"BAND_SUPPORTED": "PASS_PROSPECTIVE", "BAND_EXCLUDED": "FAIL_PROSPECTIVE",
                                          "BAND_PARTIALLY_EXCLUDED": "PARTIAL_FALSIFICATION"}.get(verdict, "INCONCLUSIVE_PROSPECTIVE")
    else:
        out["prospective_verdict"] = "NOT_APPLICABLE (retrospective release)"
    write(out, f"score_{cls}_{man['release']['public_date']}.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
