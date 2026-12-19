#!/usr/bin/env python
"""PROVISIONAL scoring of the JUNO 207.2-day spectrum (arXiv:2609.37895) under amendment v1.1.

Input class: THIRD_PARTY_VECTOR_EXTRACTION (amendment v1.1, A1).  The observed counts are the
integer data points of arXiv:2609.37895v1 Fig. 3a as extracted from the PDF's vector graphics by
a third party (data/third_party/newtrinos_juno_207d/).  Results are labelled PROVISIONAL: they
are not the collaboration's numerical release, the 2026-12-16 revision has not been compared, and
the empirical verdict of the project stays OPEN until an official numerical spectrum is scored.

Refuses to run unless protocols/FREEZE_RECORD_v1.1.json verifies (protocol, amendment, engine,
third-party inputs and the pre-registered power/mismatch results all unchanged).

Procedure (all fixed by the amendment before unblinding):
  1. null fit (Poisson deviance + penalties, J207 model, all nuisances profiled)
  2. scan k in [5, 30] step 0.1, A in [0, 0.03], phi free; T = max over [5, 25], T30 = max over [5, 30]
  3. global p from calibration toy set S1 (seed 20261219*100+21e6), N=2000 (extended to 20000 if p < 0.01),
     generated at the null best fit (free parameters) with constrained nuisances drawn from priors;
     independent validation set S2 (seed 20261219*100+25e6), N=2000: p_S2 reported and compared
  4. profile-likelihood amplitude intervals at k_hat and one-sided UL95 at every k
  5. verdicts with juno_wct.decision (detection never power-gated; exclusion gated by the
     pre-registered toy power study results/synthetic/amendment_v1.1/power_j207_207.2d.json)
  6. robustness variants (local statistics only)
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

from juno_wct import decision, j207  # noqa: E402
from juno_wct.fit import Fitter, toy_counts  # noqa: E402
from juno_wct.protocol import ROOT, sha256_file  # noqa: E402

FREEZE = os.path.join(ROOT, "protocols", "FREEZE_RECORD_v1.1.json")
OUTDIR = os.path.join(ROOT, "results", "experimental", "provisional_j207")
K_ALL = np.round(np.arange(5.0, 30.0001, 0.1), 6)
AMAX = 0.03
A_GRID = np.round(np.arange(0, 0.1001, 0.0002), 6)
SEED_S1 = 20261219 * 100 + 21_000_000
SEED_S2 = 20261219 * 100 + 25_000_000
POWER = os.path.join(ROOT, "results", "synthetic", "amendment_v1.1", "power_j207_207.2d.json")
MISMATCH = os.path.join(ROOT, "results", "synthetic", "amendment_v1.1", "model_mismatch.json")


def verify_freeze():
    if not os.path.exists(FREEZE):
        return False, "FREEZE_RECORD_v1.1.json missing"
    rec = json.load(open(FREEZE))
    bad = [rel for rel, h in rec["sha256"].items() if not os.path.exists(os.path.join(ROOT, rel)) or sha256_file(os.path.join(ROOT, rel)) != h]
    return (not bad), (f"hash mismatch: {bad}" if bad else rec)


def ul_from_profile(A, q, thr=2.71):
    i0 = int(np.argmin(q))
    idx = np.where((np.arange(A.size) > i0) & (q >= thr))[0]
    if idx.size == 0:
        return float("inf")
    i = idx[0]
    return float(A[i - 1] + (thr - q[i - 1]) * (A[i] - A[i - 1]) / (q[i] - q[i - 1]))


def interval(A, q, thr):
    inside = A[q <= thr]
    return [float(inside.min()), float(inside.max()) if inside.max() < A.max() else float("inf")]


def scan_stats(f, nf):
    sc = f.scan(nf, K_ALL)
    q = np.array([r["q"] for r in sc])
    prim = K_ALL <= 25 + 1e-9
    ip = int(np.argmax(np.where(prim, q, -1)))
    io = int(np.argmax(q))
    return sc, q, ip, io


_M = {}


def _model(knots=None, **over):
    key = json.dumps(dict(knots=knots, **over), sort_keys=True)
    if key not in _M:
        _M[key] = j207.config(truth=True, knot_spacing=knots, **over)
    return _M[key]


def _toy(task):
    free_truth, seed = task
    try:
        m = _model()
        f = Fitter(m, toy_counts(m, np.random.default_rng(seed), free_truth=free_truth), amax=AMAX)
        nf = f.fit_null()
        _, q, ip, io = scan_stats(f, nf)
        return dict(T=float(q[ip]), T30=float(q[io]))
    except Exception as exc:
        return dict(error=repr(exc), seed=seed)


def run_toys(free_truth, seed0, n, procs):
    with Pool(procs) as pool:
        res = pool.map(_toy, [(free_truth, seed0 + i) for i in range(n)], chunksize=2)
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
                    help="required: scoring reads the observed counts; the protocol cannot be changed afterwards")
    a = ap.parse_args()
    stamp = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    os.makedirs(OUTDIR, exist_ok=True)
    ok, info = verify_freeze()
    if not ok:
        json.dump(dict(status="REFUSED_AMENDMENT_NOT_FROZEN", detail=info, generated_utc=stamp), open(os.path.join(OUTDIR, "status.json"), "w"), indent=1)
        print("REFUSED:", info)
        return 2
    if not a.i_understand_this_unblinds:
        print("Refusing: pass --i-understand-this-unblinds (reads the observed 207.2-day counts).")
        return 2
    t0 = time.time()
    n_obs = j207.observed_counts()  # <-- unblinding point
    m = _model()
    f = Fitter(m, n_obs, amax=AMAX)
    nf = f.fit_null()
    bf = m.to_params(nf.z[: f.nu])
    sc, q, ip, io = scan_stats(f, nf)
    T, T30 = float(q[ip]), float(q[io])
    free_truth = {k: bf[k] for k in ("sin2_th12", "dm2_21")}
    # ---------------- global p: calibration set S1, independent validation set S2
    T1, T1_30, e1 = run_toys(free_truth, SEED_S1, a.toys, a.procs)
    p1, p1_30 = p_emp(T1, T), p_emp(T1_30, T30)
    extended = False
    if min(p1, p1_30) < 0.01:  # pre-registered adaptive extension
        Tx, Tx30, ex = run_toys(free_truth, SEED_S1 + a.toys, 9 * a.toys, a.procs)
        T1, T1_30, e1 = np.r_[T1, Tx], np.r_[T1_30, Tx30], e1 + ex
        p1, p1_30 = p_emp(T1, T), p_emp(T1_30, T30)
        extended = True
    T2, T2_30, e2 = run_toys(free_truth, SEED_S2, a.toys, a.procs)
    p2, p2_30 = p_emp(T2, T), p_emp(T2_30, T30)

    def consistent(pa, na, pb, nb):
        se = np.sqrt(pa * (1 - pa) / na + pb * (1 - pb) / nb)
        return bool(abs(pa - pb) <= 3 * se + 2.0 / min(na, nb))
    calib = dict(S1=dict(seed0=SEED_S1, n=int(T1.size), failed=len(e1), extended=extended, p_primary=p1, p_original=p1_30),
                 S2=dict(seed0=SEED_S2, n=int(T2.size), failed=len(e2), p_primary=p2, p_original=p2_30),
                 consistent_primary=consistent(p1, T1.size, p2, T2.size), consistent_original=consistent(p1_30, T1.size, p2_30, T2.size))
    flags = [] if (calib["consistent_primary"] and calib["consistent_original"]) else ["CALIBRATION_INCONSISTENT"]
    # ---------------- amplitude intervals and UL95(k)
    f.amax = 1.0
    ul = np.empty(K_ALL.size)
    prof = {}
    for i, k in enumerate(K_ALL):
        A, qq = f.profile_amplitude(nf, k, A_GRID)
        ul[i] = ul_from_profile(A, qq)
        if i in (ip, io):
            prof[i] = (A, qq)
    best = {}
    for name, idx, Tval, p in (("appendix_b", ip, T, p1), ("original", io, T30, p1_30)):
        A, qq = prof[idx]
        best[name] = dict(k_hat=float(K_ALL[idx]), A_hat=sc[idx]["A"], phi_hat=sc[idx]["phi"], q_local=Tval,
                          local_p_asymptotic_chi2_2=float(chi2.sf(Tval, 2)), global_p=p, global_Z=float(norm.isf(p)),
                          ci68=interval(A, qq, 1.0), ci95=interval(A, qq, 3.84), ul95=ul_from_profile(A, qq))
    pw = json.load(open(POWER))
    ul_exp = np.interp(K_ALL, pw["k"], pw["median_ul95"])
    verdicts = {}
    for name in ("appendix_b", "original"):
        b = best[name]
        r = decision.decide_test(name, b["global_p"], b["k_hat"], b["ci95"], K_ALL, ul, ul_exp)
        r["headline"] = decision.headline(r)
        r["prospective"] = decision.prospective(r, "retrospective", official=False)
        verdicts[name] = r
    # ---------------- robustness (local statistics only; no change to the verdict)
    rob = {}
    for label, kw in {"flux spline 0.75 MeV": dict(knots=0.75), "flux spline 2.0 MeV": dict(knots=2.0),
                      "GP sigma 0": dict(shape_sigma=0.0), "GP sigma 2%": dict(shape_sigma=0.02),
                      "GP correlation 0.30 MeV": dict(shape_corr_mev=0.30), "neutrino-energy convention": dict(convention="neutrino")}.items():
        mm = _model(**kw)
        ff = Fitter(mm, n_obs, amax=AMAX)
        nn = ff.fit_null()
        _, qq, jp, jo = scan_stats(ff, nn)
        rob[label] = dict(T=float(qq[jp]), k_hat=float(K_ALL[jp]), T30=float(qq[jo]), k_hat30=float(K_ALL[jo]), null_deviance=nn.D)
    ff = Fitter(m, n_obs, amax=0.02)
    _, qq, jp, jo = scan_stats(ff, nf)
    rob["A_max 0.02"] = dict(T=float(qq[jp]), k_hat=float(K_ALL[jp]), T30=float(qq[jo]))
    out = dict(
        status="SCORED_PROVISIONAL", data_kind="experimental (third-party vector extraction; provisional)",
        input_class="THIRD_PARTY_VECTOR_EXTRACTION", release=dict(identifier="arXiv:2609.37895v1, Fig. 3a", live_days=j207.LIVE_DAYS,
                                                               candidates=int(n_obs.sum())),
        classification="retrospective", empirical_verdict_project="OPEN (pending official numerical JUNO spectrum)",
        freeze_record=info, generated_utc=stamp, runtime_s=time.time() - t0,
        null_fit=dict(deviance=nf.D, n_bins=int(n_obs.size), converged=bool(nf.converged), sin2_th12=bf["sin2_th12"], dm2_21=bf["dm2_21"],
                      dm2_31=bf["dm2_31"], pulls={n: float(nf.z[i]) for i, n in enumerate(f.names) if m.params[n][2] is not None}),
        best=best, calibration=calib, flags=flags, ul95=dict(k=K_ALL.tolist(), observed=ul.tolist(), expected_median_toys=ul_exp.tolist()),
        q_curve=q.round(5).tolist(), verdicts=verdicts, robustness=rob,
        model_mismatch_systematic=json.load(open(MISMATCH))["results"] if os.path.exists(MISMATCH) else None,
        note="Statistical significance is not a spectral amplitude. A is the intrinsic fractional modulation of the true-energy signal.")
    json.dump(out, open(os.path.join(OUTDIR, "score.json"), "w"), indent=1)
    print(json.dumps(dict(best=best, verdicts={k: v["headline"] for k, v in verdicts.items()}, calibration=calib), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
