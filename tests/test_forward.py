import numpy as np
import pytest

from juno_wct.forward import ForwardModel


@pytest.fixture(scope="module")
def m():
    return ForwardModel()


def test_signal_normalisation(m):
    assert m.signal_cells(m.nominal()).sum() == pytest.approx(47.0 * 59.1)


def test_zero_amplitude_ghost_is_null(m):
    p = m.nominal()
    assert np.allclose(m.expected(p, ghost=(0.0, 12.0, 0.3)), m.expected(p))


def test_ghost_is_linear_in_c_s(m):
    p = m.nominal()
    A, k, phi = 0.02, 13.7, 2.1
    T = m.ghost_templates(p, k)
    lin = m.expected(p) + T @ np.array([A * np.cos(phi), -A * np.sin(phi)])
    assert np.allclose(m.expected(p, ghost=(A, k, phi)), lin, rtol=1e-12, atol=1e-9)


def test_conventions_differ():
    a = ForwardModel(convention="deposited")
    b = ForwardModel(convention="neutrino")
    p = a.nominal()
    assert not np.allclose(a.ghost_templates(p, 10), b.ghost_templates(p, 10))
    with pytest.raises(ValueError):
        ForwardModel(convention="visible")


def test_shape_modes_capture_variance(m):
    assert m.shape_variance_captured > 0.97
    assert ForwardModel(shape_sigma=0.0)._shape_templates_true.shape[1] == 0


def test_cell_convergence():
    a, b = ForwardModel(cell_width=0.01), ForwardModel(cell_width=0.0025)
    p = a.nominal()
    ea, eb = a.expected(p), b.expected(p)
    assert np.max(np.abs(ea / eb - 1)[eb > 1]) < 2e-3
