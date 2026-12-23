"""Tests of the independent model of the OFFICIAL JUNO 207.2-day release (amendment v1.2).

Skipped when the release has not been fetched (scripts/fetch_official.py).  None of these tests
reads the observed counts.
"""
import glob
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from juno_wct import official as O
from juno_wct.protocol import ROOT

pytestmark = pytest.mark.skipif(not O.available(), reason="official release not fetched (scripts/fetch_official.py)")


@pytest.fixture(scope="module")
def m():
    return O.OfficialModel()


def test_registered_hashes(m):
    assert O.verify_hashes() == []
    man = json.load(open(os.path.join(O.DIR, "manifest.json")))
    assert man["release"]["tarball_sha256"] == O.TARBALL_SHA256 and man["digitised"] is False


def test_loader_never_reads_observed_counts(m):
    assert "Nobs" not in m.inp["released"] and "Nobserr" not in m.inp["released"]
    with pytest.raises(O.BlindingError):
        O.observed_counts()


def test_reproduces_released_prediction(m):
    p = m.released_point()
    R = m.inp["released"]
    S = m.signal(p)
    assert np.max(np.abs(S - R["Npred_signal"])) / R["Npred_signal"].max() < 2e-4  # exact vs KNP P_ee
    B = m.bkg_components(p).sum(axis=0)
    assert np.allclose(B, R["Npred_best_fit"] - R["Npred_signal"], atol=1e-6)
    un = (1 + p["a_D"]) * (m.K @ m.flux.sum(0))
    assert np.allclose(un, R["Npred_unosc"], rtol=1e-8)
    assert abs(m.b2b_var(p).sum() - 138.93) < 0.01  # note, Section 2.4


def test_config_matches_note_tables(m):
    import re
    cfg = open(os.path.join(O.DIR, "config.yaml")).read()
    pre = [float(x) for x in re.search(r"prefit_rate:\s*\[([^\]]*)\]", cfg).group(1).split(",")]
    post = [float(x) for x in re.search(r"postfit_rate:\s*\[([^\]]*)\]", cfg).group(1).split(",")]
    assert np.allclose(pre, O.BKG_PREFIT) and np.allclose(post, O.BKG_POSTFIT)
    rel = m.inp["bkg_post"].sum(axis=1) / O.LIVE_DAYS
    assert np.max(np.abs(rel - O.BKG_POSTFIT) / O.BKG_POSTFIT) < 1e-3


def test_asimov_ghost_recovery(m):
    p = m.released_point()
    cen = {n: p[n] for n in m.names if m.prior[n][1] is not None}
    cen["dm31_pull0"] = p["dm2_31"]
    f0 = O.Fit(m, m.expected(p), centres=cen).fit_null()
    assert f0.chi2_null < 1e-6 and max(r["q"] for r in f0.scan([5, 12.3, 25])) < 1e-6
    for A, k, phi in [(0.015, 10.0, 1.0), (0.02, 25.0, 4.0)]:
        f = O.Fit(m, m.expected(p, ghost=(A, k, phi)), centres=cen).fit_null()
        r = f.scan([k], amax=1.0)[0]
        assert abs(r["A"] - A) < 2e-4 and abs((r["phi"] - phi + np.pi) % (2 * np.pi) - np.pi) < 0.02


def test_toys_are_synthetic_and_reproducible(m):
    p = m.released_point()
    a, _ = O.toy(m, p, np.random.default_rng(1))
    b, _ = O.toy(m, p, np.random.default_rng(1))
    assert np.array_equal(a, b) and a.shape == (156,)


V13 = os.path.join(ROOT, "protocols", "juno_ghost_mode_v1.3_exploratory.json")
SCORE = os.path.join(ROOT, "results", "experimental", "official_207d", "score.json")


def test_only_frozen_scorer_reads_observed_counts():
    """Before unblinding only the frozen scorer may read Nobs.  After the frozen score exists, the
    post-unblinding readers declared in the v1.3 exploratory record are also allowed, and each must
    label itself EXPLORATORY / POST-UNBLINDING."""
    users = []
    for f in glob.glob(os.path.join(ROOT, "**", "*.py"), recursive=True):
        if "/tests/" in f or f.endswith(os.path.join("juno_wct", "official.py")):
            continue
        if "observed_counts(_caller_ok=True)" in open(f, encoding="utf-8").read():
            users.append(os.path.relpath(f, ROOT))
    allowed = ["scripts/score_official.py"]
    if os.path.exists(SCORE) and os.path.exists(V13):
        rec = json.load(open(V13))
        assert rec["after_frozen_score_utc"] >= json.load(open(SCORE))["generated_utc"]
        for rel in rec["post_unblinding_readers"]:
            src = open(os.path.join(ROOT, rel), encoding="utf-8").read()
            assert "EXPLORATORY" in src and "POST-UNBLINDING" in src, rel
        allowed += rec["post_unblinding_readers"]
    assert sorted(users) == sorted(set(users) & set(allowed)) and "scripts/score_official.py" in users


def test_scorer_refuses_without_flag_or_freeze():
    before = os.path.getmtime(SCORE) if os.path.exists(SCORE) else None
    r = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "score_official.py")], capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 2
    assert "REFUSED" in r.stdout or "Refusing" in r.stdout
    after = os.path.getmtime(SCORE) if os.path.exists(SCORE) else None
    assert before == after  # a refused run never writes or rewrites the score
