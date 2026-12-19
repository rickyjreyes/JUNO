"""Fig. 3 vector extraction (arXiv:2609.37895v2, CC BY 4.0) and the exploratory v1.3 engine."""
import hashlib
import importlib.util
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from juno_wct import explore as X  # noqa: E402
from juno_wct import official as O  # noqa: E402

DDIR = os.path.join(ROOT, "data", "experimental", "juno_207d_arxiv_2609.37895v2")
PDF_SHA = "92c9621f9c78c55df8bcb22a0633ee3f1e230b8f5357678d5f7df4e1ea859745"


def _ext():
    from verify_fig3_vs_official import read_extraction
    return read_extraction()


def test_pdf_checksum_and_sums_file():
    h = hashlib.sha256(open(os.path.join(DDIR, "2609.37895v2.pdf"), "rb").read()).hexdigest()
    assert h == PDF_SHA
    sums = open(os.path.join(DDIR, "SHA256SUMS")).read()
    assert f"{PDF_SHA}  2609.37895v2.pdf" in sums
    lic = open(os.path.join(DDIR, "README.md")).read()
    assert "CC BY 4.0" in lic and "JUNO Collaboration" in lic


def test_extraction_bins_and_counts():
    x = _ext()
    assert x["E_lo"].size == 156
    assert np.allclose(x["E_hi"][:-1], x["E_lo"][1:])
    assert x["E_lo"][0] == pytest.approx(0.70) and x["E_hi"][-1] == pytest.approx(12.0)
    assert np.allclose(x["width"], x["E_hi"] - x["E_lo"])
    assert np.max(np.abs(x["N_obs_from_marker"] - np.round(x["N_obs_from_marker"]))) < 0.05
    assert np.array_equal(x["N_obs"], np.round(x["N_obs"]))
    assert x["N_obs"].sum() == 8294
    # two independent recoveries of the counts agree
    assert np.max(np.abs(x["N_obs_from_errorbar"] - x["N_obs"])) < 0.05
    # statistical error bars are sqrt(N) (normalisation per bin, not per 40 keV)
    assert np.allclose(0.5 * (x["stat_err_up"] + x["stat_err_dn"]), np.sqrt(x["N_obs"]), atol=0.01)


def test_extraction_panel_consistency():
    x = _ext()
    r = (x["N_obs"] - x["Npred_best_fit"]) / np.sqrt(x["N_obs"])
    assert np.nanmax(np.abs(x["resid_panel_b"] - r)) < 0.01
    bkg = x["Npred_9Li8He"] + x["Npred_Geonu"] + x["Npred_WorldRea"] + x["Npred_Bipo"] + x["Npred_OtherBkg"]
    assert np.nanmax(np.abs(x["Npred_best_fit"] - x["Npred_signal"] - bkg)) < 3.0
    assert abs(np.nansum(x["Npred_best_fit"]) - 8280.87) < 1.0


def test_extraction_reproducible_from_pdf(tmp_path, monkeypatch):
    if importlib.util.find_spec("pymupdf") is None:
        pytest.skip("pymupdf not installed")
    import extract_fig3 as E
    monkeypatch.setattr(E, "DIR", str(tmp_path))
    E.main()
    a = np.loadtxt(os.path.join(tmp_path, "fig3_extracted.csv"), delimiter=",")
    b = np.loadtxt(os.path.join(DDIR, "fig3_extracted.csv"), delimiter=",")
    assert np.allclose(a, b, equal_nan=True)


def test_extraction_matches_official_release_when_fetched():
    if not os.path.exists(os.path.join(O.DIR, O.F_PROMPT)):
        pytest.skip("official release not fetched")
    from verify_fig3_vs_official import compare
    c = compare(_ext())
    assert c["Nobs_identical_after_rounding"] and c["Nobs_max_abs_diff_unrounded"] == 0
    assert c["edges_max_abs_diff_MeV"] < 1e-9
    assert c["curves"]["Npred_best_fit"]["max_abs"] < 0.05
    assert c["curves"]["Npred_signal"]["max_abs"] < 0.05
    assert c["residual_panel_b_vs_official_max_abs"] < 0.01


# ------------------------------------------------------------------ exploratory engine (synthetic only)
@pytest.fixture(scope="module")
def m():
    if not os.path.exists(os.path.join(O.DIR, O.F_PROMPT)):
        pytest.skip("official release not fetched")
    return O.OfficialModel()


def test_table_b1_interpolation():
    assert X.table_b1_amplitude(5) == pytest.approx(0.01507)
    assert X.table_b1_amplitude(25) == pytest.approx(0.01686)
    assert 0.0150 <= X.table_b1_amplitude(17.3) <= 0.0169


def test_region_algebra_equals_frozen_engine(m):
    tr = m.released_point()
    D, cen = O.toy(m, tr, np.random.default_rng(7))
    f = O.Fit(m, D, centres=cen).fit_null(tr)
    K = np.round(np.arange(5, 30.0001, 0.5), 6)
    sc = f.scan(K)
    g = X.pack(f.profiled_ghost(K))
    q_frozen = max(r["q"] for r in sc)
    assert X.region_q(g, K, "frozen_original")["q"] == pytest.approx(q_frozen, abs=2e-3)
    assert X.region_q(g, K, "H_free_30")["q"] == pytest.approx(max(r["q_unconstrained"] for r in sc), rel=1e-9)
    A, qq = f.profile_amplitude(12.0, np.arange(0, 0.15, 0.0002))
    i = int(np.argmin(np.abs(K - 12.0)))
    assert X.upper_limit({k: v[[i]] for k, v in g.items()})[0] == pytest.approx(O.ul_from_profile(A, qq), abs=2e-4)
    # nested regions are ordered
    qs = {r: X.region_q(g, K, r)["q"] for r in ("H_B", "H_orig", "frozen_original", "H_free_30")}
    assert qs["H_B"] <= qs["H_orig"] + 1e-9 <= qs["frozen_original"] + 2e-9 <= qs["H_free_30"] + 3e-9


def test_fast_engine_close_to_full(m):
    tr = m.released_point()
    K = np.round(np.arange(5, 30.0001, 0.5), 6)
    fn = X.FastNull(m, tr, K)
    for s in range(2):
        D, cen = O.toy(m, tr, np.random.default_rng(100 + s))
        f = O.Fit(m, D, centres=cen).fit_null(tr)
        full = X.region_q(X.pack(f.profiled_ghost(K)), K, "H_free_30")["q"]
        fast = X.region_q(fn.ghost(D, cen), K, "H_free_30")["q"]
        assert abs(fast - full) < 1.0


def test_toygen_matches_official_toy_moments(m):
    tr = m.released_point()
    g = X.ToyGen(m, tr, X.tier_extra(m, tr, "official"))
    rng = np.random.default_rng(3)
    S = np.array([g.draw(rng)[0].sum() for _ in range(300)])
    T = np.array([O.toy(m, tr, rng)[0].sum() for _ in range(300)])
    assert abs(S.mean() - T.mean()) < 4 * np.hypot(S.std(), T.std()) / np.sqrt(300)
    assert 0.7 < S.std() / T.std() < 1.4


def test_exploratory_outputs_labelled():
    d = os.path.join(ROOT, "results", "experimental", "official_207d", "exploratory_v1.3")
    for p in [os.path.join(d, f) for f in os.listdir(d) if f.endswith(".json")] if os.path.isdir(d) else []:
        t = json.load(open(p))
        assert "EXPLORATORY" in t["label"] or "SYNTHETIC" in t["label"], p
