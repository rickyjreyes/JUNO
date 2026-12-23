"""Scientific-integrity guards on the public-facing text and result files."""
import glob
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = ["README.md", "PROTOCOL.md", "PROVENANCE.md"] + glob.glob(os.path.join(ROOT, "docs", "*.md")) + glob.glob(
    os.path.join(ROOT, "validation", "*", "*.md"))
FORBIDDEN = ["juno confirms wct", "confirmed wct", "proof of wct", "wct is confirmed", "detected ghost mode",
             "ghost mode detected", "discovery of ghost", "juno detects"]


def _text(p):
    p = p if os.path.isabs(p) else os.path.join(ROOT, p)
    return open(p, encoding="utf-8").read()


def test_no_affirmative_overclaims():
    for p in DOCS:
        t = _text(p).lower()
        for f in FORBIDDEN:
            assert f not in t, (p, f)


def test_readme_states_empirical_status():
    t = _text("README.md")
    if os.path.exists(os.path.join(ROOT, "results", "experimental", "official_207d", "score.json")):
        # after the frozen score: the README must give the answer and its observed significance, and must
        # neither call underpowered data evidence against WCT nor call an unrestricted fit confirmation
        assert "statistically inconclusive" in t and "global p = 0.576" in t and "global p = 0.642" in t
        assert "not evidence against WCT" in t and "not predictions" in t
    else:
        assert "OPEN" in t and "not yet been tested on an official JUNO numerical spectrum" in t
    assert "does not prove WCT" in t
    assert "significance is not" in t.lower()


def test_synthetic_results_are_labelled():
    for p in glob.glob(os.path.join(ROOT, "results", "synthetic", "**", "*.json"), recursive=True):
        d = json.load(open(p))
        assert d["data_kind"] == "synthetic", p
        if "amendment_v1.1" in p or "amendment_v1.2" in p:
            assert d["observed_counts_read"] is False, p


def test_forecasts_not_called_experimental_limitations():
    t = _text("docs/PROSPECTIVE_PREDICTION.md")
    assert "not experimental limitations" in t.lower() or "not an experimental limitation" in t.lower()


def test_no_experimental_result_without_provenance():
    for p in glob.glob(os.path.join(ROOT, "results", "experimental", "*.json")):
        d = json.load(open(p))
        assert d.get("status") in ("BLOCKED_NO_OFFICIAL_DATA", "SCORED", "REFUSED_PROVENANCE", "REFUSED_PROTOCOL_NOT_FROZEN")
        assert d.get("empirical_verdict", "NOT_TESTED") == "NOT_TESTED" or d["status"] == "SCORED"
        if d["status"] == "SCORED":
            assert d["data_kind"] == "experimental" and d["release"]["public_date"]


def test_exploratory_doc_keeps_frozen_result_first_and_labels():
    t = _text("docs/AMENDMENT_v1.3_EXPLORATORY.md")
    assert t.index("frozen, pre-registered result") < t.index("## 4. Results")
    assert "EXPLORATORY / POST-UNBLINDING" in t and "nothing on it is a prediction" in t
    assert "not evidence against WCT" in t and "not confirmation of the original prediction" in t
