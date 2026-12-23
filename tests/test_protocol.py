import json
import os

from juno_wct.protocol import PROTOCOL_PATH, ROOT, kgrid, load_protocol, sha256_file


def test_protocol_preserves_historical_prediction():
    p = load_protocol()
    h = p["historical_prediction"]
    assert h["appendix_b_amplitude"] == [0.0150, 0.0169]
    assert h["appendix_b_k"] == [5, 25]
    assert h["main_text_amplitude"] == [0.01, 0.02]
    assert h["E0_mev"] == 1.0 and h["ghost_harmonic_n"] == 3
    assert h["source_primary"]["sha256"].startswith("dc37dd22")


def test_primary_grid_and_rules():
    p = load_protocol()
    g = kgrid(p["primary_test"])
    assert g[0] == 5.0 and g[-1] == 25.0 and len(g) == 201
    for rule in ("DETECTION_CANDIDATE", "BAND_SUPPORTED", "BAND_EXCLUDED", "INCONCLUSIVE", "UNDERPOWERED_FLAG"):
        assert rule in p["decision_rules"]
    assert "retrospective" in p["data_eligibility"] and "prospective" in p["data_eligibility"]


def test_v1_protocol_unchanged_since_v1_freeze():
    """The v1 protocol file itself is never edited; amendments live in a separate file."""
    rec = json.load(open(os.path.join(ROOT, "protocols", "FREEZE_RECORD.json")))
    assert rec["experimental_data_scored_before_freeze"] is False
    assert rec["sha256"]["protocols/juno_ghost_mode_v1.json"] == sha256_file(PROTOCOL_PATH)


def test_v1_1_freeze_record_matches_files():
    path = os.path.join(ROOT, "protocols", "FREEZE_RECORD_v1.1.json")
    rec = json.load(open(path))
    assert rec["experimental_data_scored_before_freeze"] is False
    assert rec["observed_counts_read_by_analysis_before_freeze"] is False
    for key in ("protocols/juno_ghost_mode_v1.json", "protocols/juno_ghost_mode_v1.1_amendment.json", "scripts/score_j207.py",
                "results/synthetic/amendment_v1.1/power_j207_207.2d.json"):
        assert key in rec["sha256"]
    for rel, h in rec["sha256"].items():
        assert sha256_file(os.path.join(ROOT, rel)) == h, rel


def test_amendment_keeps_statistic_and_prediction():
    am = json.load(open(os.path.join(ROOT, "protocols", "juno_ghost_mode_v1.1_amendment.json")))
    assert am["blinding_statement"]["experimental_residuals_inspected_before_this_amendment"] is False
    assert am["A4_original_prediction_test"]["band"] == [0.010, 0.020]
    assert "regardless of expected power" in am["A3_eligibility_split"]["rule"]


def test_v1_2_freeze_record_matches_files():
    """Committed files must match the v1.2 record; official inputs are checked when fetched."""
    path = os.path.join(ROOT, "protocols", "FREEZE_RECORD_v1.2.json")
    rec = json.load(open(path))
    assert rec["experimental_data_scored_before_freeze"] is False
    assert rec["observed_counts_read_by_analysis_before_freeze"] is False
    from juno_wct import official
    assert rec["official_tarball"]["sha256"] == official.TARBALL_SHA256
    for key in ("protocols/juno_ghost_mode_v1.json", "protocols/juno_ghost_mode_v1.1_amendment.json",
                "protocols/juno_ghost_mode_v1.2_amendment.json", "scripts/score_official.py", "juno_wct/official.py",
                "results/synthetic/amendment_v1.2/nulls_S1.json"):
        assert key in rec["sha256"]
    for rel, h in rec["sha256"].items():
        full = os.path.join(ROOT, rel)
        if rel.startswith("data/official/") and not os.path.exists(full):
            continue  # not committed (no redistribution licence); verified by the scorer and by CI after fetching
        assert sha256_file(full) == h, rel


def test_v1_2_amendment_preserves_prediction_and_rules():
    am = json.load(open(os.path.join(ROOT, "protocols", "juno_ghost_mode_v1.2_amendment.json")))
    assert am["blinding_statement"]["observed_counts_read_before_freeze"] is False
    assert am["blinding_statement"]["experimental_residuals_inspected_before_this_amendment"] is False
    assert am["B5_decision_rules"]["bands"] == {"appendix_b": [0.015, 0.0169], "original": [0.010, 0.020]}
    assert "never gated" in am["B5_decision_rules"]["detection"]
