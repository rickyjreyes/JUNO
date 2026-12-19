import math

import pytest

from juno_wct import paper


def test_crossover_is_4p89_not_1p1():
    assert paper.detectability_crossover(20, 0.015, 0.016) == pytest.approx(4.890, abs=1e-3)


@pytest.mark.parametrize("E", [1.2, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0])
def test_published_yes_flags_below_crossover_are_wrong(E):
    # Table 3 marks these "Yes"; Eq. 28 gives A_min > 1.6%.
    assert paper.minimum_amplitude(E, 20, 0.015) > 0.016


@pytest.mark.parametrize("E,s", [(1, 0.0345), (2, 0.0254), (4, 0.0193), (10, 0.0145)])
def test_table1_values_reproduce(E, s):
    assert round(paper.sigma_log(E), 4) == s


@pytest.mark.parametrize("E,printed", [(0.5, 0.0484), (0.7, 0.0417), (0.8, 0.0392), (0.9, 0.0371), (12.0, 0.0139)])
def test_table3_sigma_entries_inconsistent_with_eq1(E, printed):
    assert round(paper.sigma_log(E), 4) != printed


def test_table_b1_and_eq61():
    assert 0.015 * math.exp(0.5 * 25 * 0.0193**2) == pytest.approx(0.01507, abs=5e-6)
    assert 0.015 * math.exp(0.5 * 625 * 0.0193**2) == pytest.approx(0.016852, abs=2e-6)


def test_amin_is_heuristic_envelope_not_significance():
    # Eq. 28 contains no event count or exposure: it cannot be a significance.
    import inspect
    assert "exposure" not in inspect.signature(paper.minimum_amplitude).parameters
