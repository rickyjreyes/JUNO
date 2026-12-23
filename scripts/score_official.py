#!/usr/bin/env python
"""Score the OFFICIAL JUNO 207.2-day spectrum (arXiv:2609.37895v2 ancillary release) under amendment v1.2.

Input class OFFICIAL.  Classification RETROSPECTIVE (the release, 2026-12-16, precedes the
protocol freeze).  Refuses to run unless protocols/FREEZE_RECORD_v1.2.json verifies and
--i-understand-this-unblinds is given.  Every step below was fixed before the observed counts
were read (amendment v1.2, section B):

  1. null fit with the collaboration's chi^2 (note Eq. 11: CNP statistical term, released C_sys,
     background bin-to-bin prescription, 11 Gaussian pulls; NO, Daya Bay Delta m^2_31 pull;
     15 parameters), Gauss-Newton with V re-evaluated at each step (juno_wct.official.Fit)
  2. ghost scan k in [5, 30] step 0.1, 0 <= A <= 0.03, phase free, linear in (c, s) about the
     null fit with V frozen there; T = max over k in [5, 25] (Appendix B test),
     T30 = max over [5, 30] (original test)
  3. global p from calibration set S1 (global-observable ensemble at the observed null fit,
     N = 2000, extended to 20000 if p < 0.01); independent validation set S2 (same ensemble,
     disjoint seeds, N = 2000); cross-ensemble set S3 (prior-truth ensemble, N = 2000).
     The detection decision uses S1 only; S2/S3 must agree (otherwise CALIBRATION_INCONSISTENT)
  4. profile-likelihood amplitude intervals at k_hat; one-sided UL95 (Dchi2 = 2.71) on the
     k grid 5, 5.5, ..., 30
  5. verdicts with juno_wct.decision (detection never power-gated; exclusion gated by the
     pre-registered expected UL95 of results/synthetic/amendment_v1.2/nulls_S1.json)
  6. robustness variants (local statistics only; they do not change the verdict)
"""
from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import sys
import time
from multiprocessing import Pool

import numpy as np
from scipy.stats import chi2, norm

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from juno_wct import decision, official as O  # noqa: E402
from juno_wct.protocol import ROOT, sha256_file  # noqa: E402

FREEZE = os.path.join(ROOT, "protocols", "FREEZE_RECORD_v1.2.json")
OUTDIR = os.path.join(ROOT, "results", "experimental", "official_207d")
NULLS_S1 = os.path.join(ROOT, "results", "synthetic", "amendment_v1.2", "nulls_S1.json")
K_ALL = np.round(np.arange(5.0, 30.0001, 0.1), 6)
K_UL = np.round(np.arange(5.0, 30.0001, 0.5), 6)
A_GRID = np.round(np.arange(0, 0.150001, 0.0002), 6)
AMAX = 0.03
SEED_S1 = 2026121951_000000
SEED_S2 = 2026121955_000000
SEED_S3 = 2026121959_000000
SCOPE = ("The released reactor flux is the TAO + Daya Bay near-detector best fit and the released covariance is "
         "conditional on it. A log-periodic modulation present in the reactor emission itself would be seen by TAO "
         "and largely absorbed into the flux model (absorption.json, TAO-segment proxy). This test therefore "
         "constrains a modulation in JUNO's spectrum relative to the near-detector-constrained flux; it does not "
         "test a modulation common to TAO and JUNO.")


def verify_freeze():
    if not os.path.exists(FREEZE):
        return False, "FREEZE_RECORD_v1.2.json missing"
    rec = json.load(open(FREEZE))
    bad = [rel for rel, h in rec["sha256"].items() if not os.path.exists(os.path.join(ROOT, rel)) or sha256_file(os.path.join(ROOT, rel)) != h]
    bad += O.verify_hashes()
    return (not bad), (f"hash mismatch: {bad}" if bad else rec)


def scan_stats(f):
    sc = f.scan(K_ALL, AMAX)
    q = np.array([r["q"] for r in sc])
    prim = K_ALL <= 25 + 1e-9
    ip = int(np.argmax(np.where(prim, q, -1)))
    io = int(np.argmax(q))
    return sc, q, ip, io


_MODEL = {}


def _model(**kw):
    key = json.dumps(kw, sort_keys=True)
    if key not in _MODEL:
        _MODEL[key] = O.OfficialModel(**kw)
    return _MODEL[key]


def _toy(task):
    truth, ensemble, seed = task
    try:
        m = _model()
        D, cen = O.toy(m, truth, np.random.default_rng(seed), ensemble=ensemble)
        f = O.Fit(m, D, centres=cen, amax=AMAX).fit_null(truth)
        _, q, ip, io = scan_stats(f)
        return dict(T=float(q[ip]), T30=float(q[io]))
    except Exception as exc:
        return dict(error=repr(exc), seed=seed)


def run_toys(truth, ensemble, seed0, n, procs):
    with Pool(procs) as pool:
        res = pool.map(_toy, [(truth, ensemble, seed0 + i) for i in range(n)], chunksize=4)
    err = [r for r in res if "error" in r]
    ok = [r for r in res if "error" not in r]
    return np.array([r["T"] for r in ok]), np.array([r["T30"] for r in ok]), err


def p_emp(sample, t):
    return float((1 + np.sum(sample >= t)) / (1 + sample.size))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--toys", type=int, default=2000)
    ap.add_argument("--procs", type=int, default=os.cpu_count())
    ap.add_argument("--i-understand-this-unblinds", action="store_true",
                    help="required: reads the official observed counts; the protocol cannot be changed afterwards")
    ap.add_argument("--dry-run-synthetic", type=int, metavar="SEED", default=None,
                    help="exercise every step on a SYNTHETIC toy spectrum (released best fit, no ghost); never reads Nobs; "
                         "writes results/synthetic/amendment_v1.2/scorer_dry_run.json")
    a = ap.parse_args()
    global OUTDIR
    dry = a.dry_run_synthetic is not None
    if dry:
        OUTDIR = os.path.join(ROOT, "results", "synthetic", "amendment_v1.2")
    stamp = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    os.makedirs(OUTDIR, exist_ok=True)
    ok, info = verify_freeze()
    if dry:
        ok, info = True, "dry run: freeze not required (synthetic input)"
    if not ok:
        json.dump(dict(status="REFUSED_AMENDMENT_NOT_FROZEN", detail=info, generated_utc=stamp), open(os.path.join(OUTDIR, "status.json"), "w"), indent=1)
        print("REFUSED:", info)
        return 2
    if not a.i_understand_this_unblinds and not dry:
        print("Refusing: pass --i-understand-this-unblinds (reads the official observed 207.2-day counts).")
        return 2
    t0 = time.time()
    m = _model()
    if dry:
        D, _ = O.toy(m, m.released_point(), np.random.default_rng(a.dry_run_synthetic))
    else:
        D = O.observed_counts(_caller_ok=True)  # <-- unblinding point
    f = O.Fit(m, D, amax=AMAX).fit_null()
    sc, q, ip, io = scan_stats(f)
    T, T30 = float(q[ip]), float(q[io])
    truth = dict(f.p_hat)
    # ---------------- calibration
    T1, T1_30, e1 = run_toys(truth, "global_obs", SEED_S1, a.toys, a.procs)
    p1, p1_30 = p_emp(T1, T), p_emp(T1_30, T30)
    extended = False
    if min(p1, p1_30) < 0.01:
        Tx, Tx30, ex = run_toys(truth, "global_obs", SEED_S1 + a.toys, 9 * a.toys, a.procs)
        T1, T1_30, e1 = np.r_[T1, Tx], np.r_[T1_30, Tx30], e1 + ex
        p1, p1_30 = p_emp(T1, T), p_emp(T1_30, T30)
        extended = True
    T2, T2_30, e2 = run_toys(truth, "global_obs", SEED_S2, a.toys, a.procs)
    T3, T3_30, e3 = run_toys(truth, "prior_truth", SEED_S3, a.toys, a.procs)
    p2, p2_30, p3, p3_30 = p_emp(T2, T), p_emp(T2_30, T30), p_emp(T3, T), p_emp(T3_30, T30)

    def consistent(pa, na, pb, nb):
        se = np.sqrt(pa * (1 - pa) / na + pb * (1 - pb) / nb)
        return bool(abs(pa - pb) <= 3 * se + 2.0 / min(na, nb))
    calib = dict(S1=dict(seed0=SEED_S1, n=int(T1.size), failed=len(e1), extended=extended, p_primary=p1, p_original=p1_30),
                 S2=dict(seed0=SEED_S2, n=int(T2.size), failed=len(e2), p_primary=p2, p_original=p2_30),
                 S3=dict(seed0=SEED_S3, ensemble="prior_truth", n=int(T3.size), failed=len(e3), p_primary=p3, p_original=p3_30),
                 consistent=dict(S2_primary=consistent(p1, T1.size, p2, T2.size), S2_original=consistent(p1_30, T1.size, p2_30, T2.size),
                                 S3_primary=consistent(p1, T1.size, p3, T3.size), S3_original=consistent(p1_30, T1.size, p3_30, T3.size)))
    flags = [] if all(calib["consistent"].values()) else ["CALIBRATION_INCONSISTENT"]
    # ---------------- amplitude intervals and UL95(k)
    ul = np.array([O.ul_from_profile(*f.profile_amplitude(k, A_GRID)) for k in K_UL])
    best = {}
    for name, idx, Tval, p in (("appendix_b", ip, T, p1), ("original", io, T30, p1_30)):
        A, qq = f.profile_amplitude(K_ALL[idx], A_GRID)
        best[name] = dict(k_hat=float(K_ALL[idx]), A_hat=sc[idx]["A"], phi_hat=sc[idx]["phi"], at_bound=sc[idx]["at_boundary"],
                          A_hat_unconstrained=sc[idx]["A_unconstrained"], q_local=Tval,
                          local_p_asymptotic_chi2_2=float(chi2.sf(Tval, 2)), global_p=p, global_Z=float(norm.isf(p)),
                          ci68=O.interval(A, qq, 1.0), ci95=O.interval(A, qq, 3.84), ul95=O.ul_from_profile(A, qq))
    pw = json.load(open(NULLS_S1))
    ul_exp = np.asarray(pw["ul95"]["median"])
    verdicts = {}
    for name in ("appendix_b", "original"):
        b = best[name]
        r = decision.decide_test(name, b["global_p"], b["k_hat"], b["ci95"], K_UL, ul, ul_exp)
        r["headline"] = decision.headline(r)
        r["prospective"] = decision.prospective(r, "retrospective", official=True)
        verdicts[name] = r
    # ---------------- robustness (local statistics only)
    rob = {}
    for label, kw, fkw in (("inverted ordering (DYB pull)", dict(mo="IO"), {}), ("DYB + NuFit-LBL pulls", dict(osc_set="DYB+LBL"), {}),
                           ("neutrino-energy convention", dict(convention="neutrino"), {}), ("C_sys x 2", {}, dict(csys_scale=2.0)),
                           ("bin-to-bin x 2", {}, dict(b2b_scale=2.0)), ("A_max 0.02", {}, dict(amax=0.02))):
        mm = _model(**kw)
        ff = O.Fit(mm, D, **dict(dict(amax=AMAX), **fkw)).fit_null(mm.released_point())
        sc_r = ff.scan(K_ALL)
        qq = np.array([r["q"] for r in sc_r])
        jp = int(np.argmax(np.where(K_ALL <= 25 + 1e-9, qq, -1)))
        jo = int(np.argmax(qq))
        rob[label] = dict(T=float(qq[jp]), k_hat=float(K_ALL[jp]), T30=float(qq[jo]), k_hat30=float(K_ALL[jo]), chi2_null=ff.chi2_null)
    # non-linear check at k_hat: full chi^2 (V re-evaluated) with the fitted ghost vs null
    nl = {}
    for name in ("appendix_b", "original"):
        b = best[name]
        pg = dict(f.p_hat)
        nl[name] = dict(chi2_null_full=f.chi2_null_full,
                        chi2_full_at_linear_solution_nuisances_fixed=m.chi2_full(D, pg, ghost=(b["A_hat"], b["k_hat"], b["phi_hat"])))
    out = dict(
        status="DRY_RUN_SYNTHETIC" if dry else "SCORED_OFFICIAL", data_kind="synthetic" if dry else "experimental",
        observed_counts_read=not dry, input_class="SYNTHETIC_TOY" if dry else "OFFICIAL",
        release=dict(identifier="arXiv:2609.37895v2 ancillary supplementary_material.tar.gz", tarball_sha256=O.TARBALL_SHA256,
                     public_date="2026-12-16", live_days=O.LIVE_DAYS, candidates=int(D.sum())),
        classification="retrospective", interpretation_scope=SCOPE,
        freeze_record=info, generated_utc=stamp, runtime_s=time.time() - t0,
        null_fit=dict(chi2=f.chi2_null, chi2_full=f.chi2_null_full, n_bins=int(D.size), converged=bool(f.converged),
                      parameters=f.p_hat),
        best=best, calibration=calib, flags=flags, ul95=dict(k=K_UL.tolist(), observed=ul.tolist(), expected_median_S1=ul_exp.tolist()),
        q_curve=q.round(5).tolist(), verdicts=verdicts, robustness=rob, nonlinear_check=nl,
        note="Statistical significance is not a spectral amplitude. A is the intrinsic fractional modulation of the true-energy reactor flux.")
    json.dump(out, open(os.path.join(OUTDIR, "scorer_dry_run.json" if dry else "score.json"), "w"), indent=1, default=float)
    print(json.dumps(dict(best=best, verdicts={k: v["headline"] for k, v in verdicts.items()}, calibration=calib, flags=flags), indent=1, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())
