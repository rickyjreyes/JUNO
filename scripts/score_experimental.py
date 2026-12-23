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
from juno_wct import decision  # noqa: E402
from juno_wct.io import OFFICIAL_DIR, ProvenanceError, classify_release, load_official  # noqa: E402
from juno_wct.protocol import PROTOCOL_PATH, ROOT, kgrid, load_protocol, sha256_file  # noqa: E402

FREEZE = os.path.join(ROOT, "protocols", "FREEZE_RECORD_v1.1.json")  # v1 record kept for history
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
        "zenodo.org (allowed)": "API searches for JUNO collaboration data incl. '207.2', '8294', '2609.37895': only conference talks/posters (e.g. 10.5281/zenodo.19764302), no numerical tables.",
        "github.com (allowed)": "no official JUNO data release. One third-party vector extraction of arXiv:2609.37895v1 Fig. 3a (Newtrinos.jl, MIT) exists; it is not official and is handled only by scripts/score_j207.py as PROVISIONAL (amendment v1.1).",
        "arxiv.org, export.arxiv.org, hepdata.net, inspirehep.net, global-nu.org, nature.com": "not reachable: outside this session's network allowlist (proxy 403 / DNS refusal).",
    },
    "candidate_official_sources": [
        "JUNO, First measurement of reactor neutrino oscillations at JUNO, arXiv:2511.14593 / Nature (2026), doi:10.1038/s41586-026-10538-z",
        "JUNO, Measurement of neutrino oscillation parameters at JUNO and indication of the neutrino mass ordering, arXiv:2609.37895 (2026-09; revised 2026-12-16), 207.2 live days, 8,294 IBD candidates",
        "HEPData records of the above, if published",
    ],
    "policy": "No synthetic, digitised or approximated observation has been substituted.",
}


def verify_freeze():
    if not os.path.exists(FREEZE):
        return False, "protocols/FREEZE_RECORD_v1.1.json missing"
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


def score_input(d, proto, simulations=None):
    """Apply the frozen primary test, as amended by v1.1, to one analysis input (DATA_FORMAT.md form).

    v1.1: (i) the Appendix-B test (k 5-25) and the original main-text test (k 5-30, A 1-2 %) are
    evaluated separately, each with its own global calibration; (ii) every global p is checked on an
    independent validation toy set (disjoint seed); (iii) detection verdicts are never gated by the
    expected exclusion power; only exclusion verdicts are (juno_wct.decision)."""
    from scipy.stats import chi2, norm
    pt = proto["primary_test"]
    amax = pt["amplitude_bounds"][1]
    sims = simulations or pt["null_toys"]
    g30 = np.round(np.arange(5.0, 30.0001, 0.1), 6)
    A_grid = np.round(np.arange(0, 0.1001, 0.0002), 6)
    ul = analysis.upper_limits(d, g30, A_grid)
    ul_exp, ul_exp_lo, ul_exp_hi = analysis.expected_upper_limits(d, g30[::5], ntoys=200, seed=pt["seed"])
    ul_exp_full = np.interp(g30, g30[::5], ul_exp)
    out = dict(engine="gaussian-covariance (analysis.py)", simulations=sims, tests={},
               ul95=dict(k=g30.tolist(), observed=ul.tolist(), expected_median_toys=ul_exp_full.tolist(),
                         expected_band_k=g30[::5].tolist(), expected_16=ul_exp_lo.tolist(), expected_84=ul_exp_hi.tolist()),
               note="Statistical significance is not a spectral amplitude; amplitudes are intrinsic fractional modulations A_g.")
    for name, kmax, seed in (("appendix_b", 25.0, pt["seed"]), ("original", 30.0, pt["seed"] + 30)):
        grid = g30[g30 <= kmax + 1e-9]
        res = analysis.scan(d, simulations=sims, seed=seed, grid=grid, amax=amax)
        val = analysis.scan(d, simulations=sims, seed=seed + 1_000_003, grid=grid, amax=amax)  # independent validation set
        A, q, _, _ = analysis.amplitude_profile(d, res["k"], A_grid)
        q = q - q.min()
        ci95 = [float(A[q <= 3.84].min()), float(A[q <= 3.84].max())]
        best = dict(k=res["k"], A=res["amplitude"], phi=res["phase"], q_local=res["delta_chi2"],
                    ci68=[float(A[q <= 1.0].min()), float(A[q <= 1.0].max())], ci95=ci95)
        p_loc = float(chi2.sf(res["delta_chi2"], 2))
        v = decision.decide_test(name, res["global_p"], res["k"], ci95, g30, ul, ul_exp_full)
        v["headline"] = decision.headline(v)
        se = np.sqrt(res["global_p"] * (1 - res["global_p"]) / sims * 2)
        out["tests"][name] = dict(best_fit=best, local_p_asymptotic=p_loc, local_Z=float(norm.isf(p_loc)),
                                  global_p=res["global_p"], global_Z=float(norm.isf(res["global_p"])),
                                  validation_global_p=val["global_p"],
                                  calibration_consistent=bool(abs(res["global_p"] - val["global_p"]) <= 3 * se + 2.0 / sims),
                                  verdict=v)
    out["verdict"] = out["tests"]["appendix_b"]["verdict"]["headline"]
    out["verdict_original_prediction"] = out["tests"]["original"]["verdict"]["headline"]
    out["flags"] = sorted(set(sum((t["verdict"]["flags"] for t in out["tests"].values()), [])))
    return out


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
    out = dict(status="SCORED", data_kind="experimental", release=man["release"], classification=cls,
               protocol_id=proto["protocol_id"] + "+AMENDMENT-v1.1", protocol_sha256=sha256_file(PROTOCOL_PATH), freeze_record=info,
               generated_utc=stamp, **out)
    out["prospective_verdict"] = {n: decision.prospective(t["verdict"], cls, official=True) for n, t in out["tests"].items()}
    write(out, f"score_{cls}_{man['release']['public_date']}.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
