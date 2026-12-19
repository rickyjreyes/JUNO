"""Code-path tests of the frozen scorer on SYNTHETIC inputs (never labelled experimental)."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from score_experimental import decide, score_input  # noqa: E402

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
    assert "UNDERPOWERED" not in out["flags"]


def test_large_injection_is_detection_candidate(m):
    out = score_input(_input(m, asimov_counts(m, ghost=(0.03, 12.0, 1.0))), load_protocol(), simulations=800)
    assert "DETECTION_CANDIDATE" in out["flags"]
    assert out["best_fit"]["k"] == pytest.approx(12.0, abs=0.15)
    assert out["verdict"] != "BAND_SUPPORTED"  # 3% lies outside the 1.50-1.69% band


def test_underpowered_flag_low_exposure():
    m = ForwardModel(days=59.1, shape_sigma=0.0, reco_edges=np.round(np.arange(0.8, 12.0001, 0.1), 6), cell_width=0.02)
    out = score_input(_input(m, asimov_counts(m)), load_protocol(), simulations=10)
    assert "UNDERPOWERED" in out["flags"] and out["verdict"] == "INCONCLUSIVE"


def test_decide_band_supported_requires_detection():
    proto = load_protocol()
    best = dict(k=12.0, ci95=[0.012, 0.020])
    v, rules, _ = decide(proto, best, 0.2, [0.02] * 3, [0.01] * 3, [0.015, 0.0169], 5, 25)
    assert v == "INCONCLUSIVE"
    v, rules, _ = decide(proto, best, 0.0005, [0.02] * 3, [0.01] * 3, [0.015, 0.0169], 5, 25)
    assert v == "BAND_SUPPORTED" and "DETECTION_CANDIDATE" in rules
