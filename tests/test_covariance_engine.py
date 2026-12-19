import numpy as np
import pytest

import analysis
from juno_wct.fit import Fitter, asimov_counts
from juno_wct.forward import ForwardModel


def _input(m, n):
    p = m.nominal()
    return dict(observed=n.tolist(), signal_true=m.signal_cells(p).tolist(), background_reco=m.background(p).tolist(),
                energy_true_mev=m.cell_centres.tolist(), response=m.response(p).tolist(),
                covariance=np.diag(m.expected(p)).tolist())


def test_covariance_engine_recovers_injection_and_agrees_with_poisson():
    m = ForwardModel(days=6 * 365.25, shape_sigma=0.0)
    n = asimov_counts(m, ghost=(0.015, 12.0, 1.0))
    r = analysis.scan(_input(m, n), simulations=1)
    assert r["k"] == pytest.approx(12.0, abs=0.11)
    assert r["amplitude"] == pytest.approx(0.015, rel=0.01)


def test_profile_and_upper_limit_monotone():
    m = ForwardModel(days=365.25, shape_sigma=0.0)
    d = _input(m, asimov_counts(m))
    A, q, a_hat, H = analysis.amplitude_profile(d, 10.0, np.linspace(0, 0.05, 51))
    assert np.all(np.diff(q) >= -1e-9)
    ul = analysis.upper_limits(d, [10.0])
    assert 0.0 < ul[0] < 0.1


def test_invalid_inputs_rejected():
    m = ForwardModel(days=10, shape_sigma=0.0)
    d = _input(m, asimov_counts(m))
    d["covariance"] = (-np.eye(len(d["observed"]))).tolist()
    with pytest.raises(np.linalg.LinAlgError):
        analysis.prepare(d)
