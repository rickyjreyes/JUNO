import numpy as np
import pytest

from juno_wct import detector, paper


def test_response_normalisation_and_moments():
    cells = np.linspace(2, 8, 61)
    edges = np.linspace(0, 12, 6001)
    R = detector.response_matrix(cells, edges)
    assert np.allclose(R.sum(axis=0), 1.0, atol=1e-10)
    c = 0.5 * (edges[1:] + edges[:-1])
    mean = c @ R
    var = (c**2) @ R - mean**2
    assert np.allclose(mean, cells, atol=1e-6)
    assert np.allclose(np.sqrt(var), detector.sigma_E(cells), rtol=2e-3)


def test_window_truncation_reduces_column_sum():
    R = detector.response_matrix(np.array([0.85, 11.9]), np.linspace(0.8, 12.0, 225))
    assert np.all(R.sum(axis=0) < 1.0)


@pytest.mark.parametrize("k,E", [(10, 2.0), (20, 4.0), (25, 8.0)])
def test_folded_damping_matches_eq14(k, E):
    edges = np.linspace(0.5, 14, 13501)
    cells = 0.5 * (edges[1:] + edges[:-1])
    reco = np.linspace(1.0, 12.0, 1101)
    R = detector.response_matrix(cells, reco)
    rc = 0.5 * (reco[1:] + reco[:-1])
    frac = (R @ (1 + 0.015 * np.cos(k * np.log(cells)))) / (R @ np.ones_like(cells)) - 1
    sel = (rc > E * np.exp(-np.pi / k)) & (rc < E * np.exp(np.pi / k))
    X = np.column_stack([np.cos(k * np.log(rc[sel])), np.sin(k * np.log(rc[sel]))])
    c = np.linalg.lstsq(X, frac[sel], rcond=None)[0]
    assert np.hypot(*c) == pytest.approx(0.015 * paper.retention(E, k), rel=5e-3)


def test_nonlinearity_and_resolution_nuisances():
    assert detector.visible_energy(1.0, 0.01, 0.5) == pytest.approx(1.01)
    assert detector.sigma_E(4.0, res_scale=1.1) > detector.sigma_E(4.0)
