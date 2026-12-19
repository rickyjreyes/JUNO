"""Decision rules of protocol amendment v1.1 (pure functions, unit-tested).

Changes relative to v1 (registered before any experimental residual was inspected):

* Detection eligibility and exclusion eligibility are SEPARATE.  The signal search and the
  detection-type verdicts (DETECTION_CANDIDATE, *_SUPPORTED, PASS_PROSPECTIVE) never depend
  on the expected exclusion power.  Only exclusion-type verdicts (*_EXCLUDED,
  FAIL_PROSPECTIVE, PARTIAL_FALSIFICATION) require the power gate.
* The original main-text prediction (A = 1-2 %, k <~ 20-30) is evaluated by its own test,
  independently of Appendix B's conditional calibration (A = 1.50-1.69 %, k = 5-25).

Thresholds, statistic, k grids and amplitude bounds are those of v1.
"""
from __future__ import annotations

import numpy as np

P_3SIGMA = 0.00135

TESTS = {
    # name: (k range of the scan / global statistic, amplitude band, k sub-ranges for exclusion)
    "appendix_b": dict(k=(5.0, 25.0), band=(0.0150, 0.0169), exclusion_ranges={"full": (5.0, 25.0)},
                       status="conditional, data-informed calibration (Nov 25 revision); primary statistic of v1"),
    "original": dict(k=(5.0, 30.0), band=(0.010, 0.020), exclusion_ranges={"core_k5_20": (5.0, 20.0), "extended_k5_30": (5.0, 30.0)},
                     status="original main-text prediction (Nov 20 first release): A = 1-2 %, k <~ 20-30"),
}


def power_gate(k, ul_expected_median, band_lo, krange):
    """True if the median EXPECTED UL95 (null toys, computed before the data are fitted) lies below the
    band's lower edge for at least half of the k grid inside ``krange``."""
    k = np.asarray(k, float)
    e = np.asarray(ul_expected_median, float)
    sel = (k >= krange[0] - 1e-9) & (k <= krange[1] + 1e-9)
    return bool(np.mean(e[sel] < band_lo) >= 0.5) if sel.any() else False


def decide_test(name, global_p, k_hat, ci95_at_k_hat, k, ul_observed, ul_expected_median):
    """Verdict for one test.  Returns dict(detection=..., exclusion=..., flags=[...])."""
    t = TESTS[name]
    lo, hi = t["band"]
    k = np.asarray(k, float)
    ul = np.asarray(ul_observed, float)
    out = dict(test=name, band=list(t["band"]), k_range=list(t["k"]), flags=[])
    # ---- detection branch: never gated by power
    det = bool(global_p < P_3SIGMA)
    if det:
        out["flags"].append("DETECTION_CANDIDATE")
        in_band = ci95_at_k_hat[0] <= hi and ci95_at_k_hat[1] >= lo
        in_k = t["k"][0] <= k_hat <= t["k"][1]
        out["detection"] = "SUPPORTED" if (in_band and in_k) else "DETECTION_OUTSIDE_PREDICTED_REGION"
    else:
        out["detection"] = "NO_DETECTION"
    # ---- exclusion branch: per k sub-range, gated by the pre-computed expected power
    excl = {}
    for rname, rr in t["exclusion_ranges"].items():
        sel = (k >= rr[0] - 1e-9) & (k <= rr[1] + 1e-9)
        below = ul[sel] < lo
        gate = power_gate(k, ul_expected_median, lo, rr)
        if below.all():
            state = "EXCLUDED"
        elif below.any():
            state = "PARTIALLY_EXCLUDED"
        else:
            state = "NOT_EXCLUDED"
        if state != "NOT_EXCLUDED" and not gate:
            state += "_UNDERPOWERED_NOT_CLAIMED"
        excl[rname] = dict(state=state, power_gate_passed=gate, excluded_k=k[sel][below].tolist())
    out["exclusion"] = excl
    if not all(v["power_gate_passed"] for v in excl.values()):
        out["flags"].append("UNDERPOWERED_FOR_EXCLUSION")
    return out


def headline(res):
    """One label per test, detection taking precedence (a detection is never blocked by low power)."""
    if res["detection"] == "SUPPORTED":
        return "BAND_SUPPORTED"
    if res["detection"] == "DETECTION_OUTSIDE_PREDICTED_REGION":
        return "DETECTION_OUTSIDE_PREDICTED_REGION"
    states = [v["state"] for v in res["exclusion"].values()]
    if any(s == "EXCLUDED" for s in states):
        return "BAND_EXCLUDED" if states[-1] == "EXCLUDED" else "BAND_EXCLUDED_IN_" + [n for n, v in res["exclusion"].items() if v["state"] == "EXCLUDED"][0].upper()
    if any(s == "PARTIALLY_EXCLUDED" for s in states):
        return "BAND_PARTIALLY_EXCLUDED"
    return "INCONCLUSIVE"


def prospective(res, classification, official):
    """Prospective verdict.  PASS needs no power gate; FAIL/PARTIAL need it (already encoded in states)."""
    if classification != "prospective":
        return "NOT_APPLICABLE (retrospective release)"
    if not official:
        return "NOT_APPLICABLE (non-official numerical input; provisional only)"
    h = headline(res)
    if h == "BAND_SUPPORTED":
        return "PASS_PROSPECTIVE"
    if h == "BAND_EXCLUDED":
        return "FAIL_PROSPECTIVE"
    if h.startswith("BAND_EXCLUDED_IN_") or h == "BAND_PARTIALLY_EXCLUDED":
        return "PARTIAL_FALSIFICATION"
    return "INCONCLUSIVE_PROSPECTIVE"
