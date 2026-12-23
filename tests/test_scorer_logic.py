"""Code-path tests of the frozen scorer on SYNTHETIC inputs (never labelled experimental)."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from score_experimental import score_input  # noqa: E402

from juno_wct import decision  # noqa: E402

from juno_wct.fit import asimov_counts  # noqa: E402
from juno_wct.forward import ForwardModel  # noqa: E402
from juno_wct.protocol import load_protocol  # noqa: E402


def _input(m, n):
    p = m.nominal()
    return dict(data_kind="synthetic", observed=n.tolist(), signal_true=m.signal_cells(p).tolist(),
                background_reco=m.background(p).tolist(), energy_true_mev=m.cell_centres.tolist(),
                response=m.response(p).tolist(), covariance=np.diag(m.expected(p)).tolist())


@pytest.fixture(scope="module")
def m():
    return ForwardModel(days=6 * 365.25, shape_sigma=0.0, reco_edges=np.round(np.arange(0.8, 12.0001, 0.1), 6), cell_width=0.02)


def test_null_high_exposure_excludes_band(m):
    out = score_input(_input(m, asimov_counts(m)), load_protocol(), simulations=30)
    assert out["verdict"] in ("BAND_EXCLUDED", "BAND_PARTIALLY_EXCLUDED")
    assert "UNDERPOWERED_FOR_EXCLUSION" not in out["tests"]["appendix_b"]["verdict"]["flags"]
    assert set(out["tests"]) == {"appendix_b", "original"}


def test_large_injection_is_detection_candidate(m):
    out = score_input(_input(m, asimov_counts(m, ghost=(0.03, 12.0, 1.0))), load_protocol(), simulations=800)
    t = out["tests"]["appendix_b"]
    assert "DETECTION_CANDIDATE" in t["verdict"]["flags"]
    assert t["best_fit"]["k"] == pytest.approx(12.0, abs=0.15)
    assert out["verdict"] == "DETECTION_OUTSIDE_PREDICTED_REGION"  # 3% lies outside 1.50-1.69%
    assert out["verdict_original_prediction"] == "DETECTION_OUTSIDE_PREDICTED_REGION"  # and outside 1-2%
    assert t["calibration_consistent"]


def test_underpowered_low_exposure_blocks_only_exclusion():
    m = ForwardModel(days=59.1, shape_sigma=0.0, reco_edges=np.round(np.arange(0.8, 12.0001, 0.1), 6), cell_width=0.02)
    out = score_input(_input(m, asimov_counts(m)), load_protocol(), simulations=10)
    assert "UNDERPOWERED_FOR_EXCLUSION" in out["flags"] and out["verdict"] == "INCONCLUSIVE"


K = np.round(np.arange(5.0, 30.0001, 0.1), 6)


def test_detection_not_gated_by_power():
    """Audit item 4: insufficient expected exclusion power never blocks a signal search or a detection."""
    weak = np.full(K.size, 0.05)  # expected UL95 far above every band: no exclusion power at all
    r = decision.decide_test("appendix_b", 0.0005, 12.0, [0.012, 0.020], K, np.full(K.size, 0.03), weak)
    assert r["detection"] == "SUPPORTED" and decision.headline(r) == "BAND_SUPPORTED"
    assert "UNDERPOWERED_FOR_EXCLUSION" in r["flags"]
    assert decision.prospective(r, "prospective", official=True) == "PASS_PROSPECTIVE"


def test_exclusion_requires_power():
    low_obs = np.full(K.size, 0.008)  # observed limits below both bands (e.g. a downward fluctuation)
    weak, strong = np.full(K.size, 0.05), np.full(K.size, 0.009)
    r = decision.decide_test("appendix_b", 0.5, 12.0, [0, 0.01], K, low_obs, weak)
    assert decision.headline(r) == "INCONCLUSIVE"
    assert r["exclusion"]["full"]["state"] == "EXCLUDED_UNDERPOWERED_NOT_CLAIMED"
    assert decision.prospective(r, "prospective", official=True) == "INCONCLUSIVE_PROSPECTIVE"
    r = decision.decide_test("appendix_b", 0.5, 12.0, [0, 0.01], K, low_obs, strong)
    assert decision.headline(r) == "BAND_EXCLUDED"
    assert decision.prospective(r, "prospective", official=True) == "FAIL_PROSPECTIVE"


def test_original_prediction_evaluated_independently_of_appendix_b():
    """Audit item 7: the 1-2 % main-text band has its own k range, edges and verdict."""
    ul = np.where(K <= 20, 0.009, 0.012)  # below 1 % for k <= 20 only
    strong = np.full(K.size, 0.008)
    r = decision.decide_test("original", 0.5, 12.0, [0, 0.009], K, ul, strong)
    assert r["exclusion"]["core_k5_20"]["state"] == "EXCLUDED"
    assert r["exclusion"]["extended_k5_30"]["state"] == "PARTIALLY_EXCLUDED"
    assert decision.headline(r) == "BAND_EXCLUDED_IN_CORE_K5_20"
    rb = decision.decide_test("appendix_b", 0.5, 12.0, [0, 0.009], K, ul, strong)
    assert decision.headline(rb) == "BAND_EXCLUDED"  # 0.9-1.2 % < 1.50 % everywhere in k 5-25
    assert decision.TESTS["original"]["band"] == (0.010, 0.020) and decision.TESTS["original"]["k"] == (5.0, 30.0)


def test_provisional_inputs_never_give_prospective_verdicts():
    r = decision.decide_test("appendix_b", 0.0005, 12.0, [0.012, 0.020], K, np.full(K.size, 0.03), np.full(K.size, 0.009))
    assert decision.prospective(r, "prospective", official=False).startswith("NOT_APPLICABLE")
