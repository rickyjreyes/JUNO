"""J207 configuration: provenance, inputs and the separation of model inputs from observed counts."""
import os
import re

import numpy as np
import pytest

from juno_wct import j207
from juno_wct.protocol import ROOT


def test_third_party_files_verified():
    prov = j207.provenance()
    assert prov["all_ok"], prov
    assert os.path.exists(os.path.join(j207.DIR, "LICENSE_Newtrinos.jl_MIT"))


def test_binning_and_templates():
    e = j207.edges()
    assert e.size == 157 and e[0] == pytest.approx(0.70) and e[-1] == pytest.approx(12.0)
    T = j207.templates()
    assert T["signal"].sum() == pytest.approx(7161.6, abs=0.5)  # header: integrated signal 7161.7
    assert T["Li9He8"].sum() == pytest.approx(290.8, abs=0.5)


def test_observed_counts_checks():
    c = j207.observed_counts()
    assert c.sum() == j207.N_CANDIDATES_PUBLISHED == 8294 and c.size == 156


def test_observed_counts_only_read_by_scorer():
    """No analysis or calibration code may read the observed counts (blinding)."""
    users = []
    for d in ("juno_wct", "scripts", "analysis.py"):
        path = os.path.join(ROOT, d)
        files = [path] if path.endswith(".py") else [os.path.join(path, f) for f in os.listdir(path) if f.endswith(".py")]
        for f in files:
            src = open(f).read()
            if re.search(r"j207\.observed_counts\(", src) and os.path.relpath(f, ROOT) != os.path.join("juno_wct", "j207.py"):
                users.append(os.path.relpath(f, ROOT))
    assert users == ["scripts/score_j207.py"], users


def test_resolution_and_nl_inputs():
    r = j207.resolution_fit()
    assert 0.028 < r["a"] < 0.031 and r["max_rel_dev"] < 1e-3
    E, nl = j207.nl_curve()
    assert E[0] == pytest.approx(1.022, abs=1e-3) and 0.88 < nl.min() and nl.max() < 1.03


def test_model_reproduces_juno_prediction():
    m = j207.config(truth=True)
    p = m.nominal()
    p.update(j207.BEST_FIT_RESTATED, dm2_31=j207.dm2_31_restated())
    ours = m.response(p) @ m.signal_cells(p)
    jun = j207.templates()["signal"]
    Ec = m.reco_centres
    assert ours.sum() == pytest.approx(jun.sum(), rel=1e-6)
    for lo, hi in ((1.0, 2.5), (2.5, 4.0), (4.0, 5.5), (5.5, 6.66)):
        s = (Ec >= lo) & (Ec < hi)
        assert ours[s].sum() / jun[s].sum() == pytest.approx(1.0, abs=0.01)


def test_uncorrected_model_shows_reactor_bump_mismatch():
    m = j207.config(truth=True, knot_spacing=0)
    p = m.nominal()
    p.update(j207.BEST_FIT_RESTATED, dm2_31=j207.dm2_31_restated())
    ours = m.response(p) @ m.signal_cells(p)
    jun = j207.templates()["signal"]
    s = (m.reco_centres >= 4.5) & (m.reco_centres < 5.5)
    assert ours[s].sum() / jun[s].sum() < 0.96  # Huber-Mueller lacks the 5 MeV excess


def test_default_synthetic_model_unchanged():
    """Refactor guard: the default ForwardModel still has the v1 parameter set and normalisation."""
    from juno_wct.forward import PARAMS, ForwardModel
    m = ForwardModel(days=59.1)
    assert m.names == list(PARAMS) and m.flux_corr is None and m.nl_curve is None
    assert m.signal_cells(m.nominal()).sum() == pytest.approx(47.0 * 59.1, rel=1e-9)
