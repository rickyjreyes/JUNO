import numpy as np
import pytest

from juno_wct.oscillation import REFERENCE, pee_matter, pee_vacuum


def test_vacuum_formula_equals_numerical_diagonalisation():
    E = np.linspace(1.8, 12, 500)
    for L in (1000.0, 52500.0, 215000.0):
        assert np.allclose(pee_vacuum(E, L, **REFERENCE), pee_matter(E, L, density=0.0, **REFERENCE), atol=1e-12)


def test_limits_and_bounds():
    E = np.linspace(1.8, 12, 200)
    assert np.allclose(pee_vacuum(E, 1e-3, **REFERENCE), 1.0)
    p = pee_matter(E, 52500.0, **REFERENCE)
    assert np.all((p >= 0) & (p <= 1))


def test_matter_effect_is_small_but_nonzero():
    E = np.linspace(2, 8, 100)
    r = pee_matter(E, 52500.0, **REFERENCE) / pee_vacuum(E, 52500.0, **REFERENCE) - 1
    assert 1e-4 < np.max(np.abs(r)) < 0.06


def test_solar_minimum_location():
    # first Δm²21 oscillation maximum at E ≈ 2*1.267*Δm²21*L/π
    E = np.linspace(1.8, 8, 20000)
    p = pee_vacuum(E, 52500.0, **dict(REFERENCE, sin2_th13=0.0))
    assert E[np.argmin(p)] == pytest.approx(2 * 1.266932 * REFERENCE["dm2_21"] * 52500 / np.pi, rel=1e-3)
