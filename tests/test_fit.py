"""Statistical-engine regression tests (all inputs SYNTHETIC)."""
import numpy as np
import pytest
from scipy.stats import chi2

from juno_wct.fit import NAMES, Fitter, asimov_counts, to_params, toy_counts
from juno_wct.forward import ForwardModel


@pytest.fixture(scope="module")
def m6():
    return ForwardModel(days=6 * 365.25)


def test_asimov_closure_from_displaced_start(m6):
    f = Fitter(m6, asimov_counts(m6))
    nf = f.fit_null(z0=np.r_[np.full(len(NAMES), 0.4), np.zeros(f.K)])
    assert nf.converged and nf.D < 1e-4
    p = to_params(nf.z[: len(NAMES)])
    assert p["sin2_th12"] == pytest.approx(0.3092, abs=1e-5)
    assert p["dm2_21"] == pytest.approx(7.5e-5, rel=1e-5)


@pytest.mark.parametrize("A,k,phi", [(0.015, 12.0, 1.0), (0.0169, 22.0, 4.0), (0.02, 6.0, 0.2)])
def test_asimov_injection_recovery(m6, A, k, phi):
    f = Fitter(m6, asimov_counts(m6, ghost=(A, k, phi)))
    nf = f.fit_null()
    sc = f.scan(nf, np.round(np.arange(5, 25.001, 0.1), 6))
    b = max(sc, key=lambda r: r["q"])
    assert b["k"] == pytest.approx(k, abs=0.11)
    assert b["A"] == pytest.approx(A, rel=0.02)
    assert np.angle(np.exp(1j * (b["phi"] - phi))) == pytest.approx(0, abs=0.05)


def test_linearised_matches_full_nonlinear_profile():
    m = ForwardModel()
    rng = np.random.default_rng(3)
    for _ in range(2):
        f = Fitter(m, toy_counts(m, rng))
        nf = f.fit_null()
        r = f.fit_k(nf, 14.2)
        D, z = f.full_fit_at_k(14.2, nf.z, [r["c"], r["s"]])
        assert r["q_unconstrained"] == pytest.approx(nf.D - D, abs=0.02)


def test_amplitude_constraint_respected():
    m = ForwardModel()
    f = Fitter(m, toy_counts(m, np.random.default_rng(5)), amax=0.01)
    nf = f.fit_null()
    for r in f.scan(nf, [5.0, 15.0, 25.0]):
        assert r["A"] <= 0.01 + 1e-9


def test_profile_minimum_at_injection(m6):
    f = Fitter(m6, asimov_counts(m6, ghost=(0.015, 15.0, 2.0)))
    nf = f.fit_null()
    A, q = f.profile_amplitude(nf, 15.0, np.round(np.arange(0, 0.04, 0.0005), 6))
    assert A[np.argmin(q)] == pytest.approx(0.015, abs=5e-4)
    assert q.min() == pytest.approx(0, abs=1e-3)


def test_toys_are_seed_reproducible():
    m = ForwardModel()
    a = toy_counts(m, np.random.default_rng(11))
    b = toy_counts(m, np.random.default_rng(11))
    assert np.array_equal(a, b)


def test_rejects_bad_input():
    m = ForwardModel()
    with pytest.raises(ValueError):
        Fitter(m, np.ones(3))
    with pytest.raises(ValueError):
        Fitter(m, -np.ones(m.reco_centres.size))


def test_fixed_k_statistic_roughly_chi2_2dof():
    """Small null calibration (fast config): mean of q at fixed k near 2."""
    m = ForwardModel(reco_edges=np.round(np.arange(0.8, 12.0001, 0.1), 6), shape_sigma=0.0, days=365.25)
    rng = np.random.default_rng(2026)
    qs = []
    for _ in range(40):
        f = Fitter(m, toy_counts(m, rng), amax=1.0)
        nf = f.fit_null()
        qs.append(f.fit_k(nf, 15.0)["q"])
    qs = np.array(qs)
    assert 1.2 < qs.mean() < 3.0
    assert np.mean(qs > chi2.isf(0.05, 2)) < 0.2
