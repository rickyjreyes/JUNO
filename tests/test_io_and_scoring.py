import json
import os
import subprocess
import sys

import pytest

from juno_wct import io

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_missing_manifest_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        io.load_official(str(tmp_path))


def _write(tmp_path, man, payload=b'{"data_kind": "experimental"}'):
    (tmp_path / "spectrum.json").write_bytes(payload)
    (tmp_path / "manifest.json").write_text(json.dumps(man))


def _man(h):
    return dict(source="JUNO Collaboration", release=dict(public_date="2027-03-01", identifier="x"), energy_variable="prompt",
                exposure=dict(live_days=400), digitised=False, analysis_input="spectrum.json",
                files=[dict(path="spectrum.json", sha256=h, url="https://example.invalid", retrieved_utc="2027-03-02")])


def test_hash_mismatch_rejected(tmp_path):
    _write(tmp_path, _man("0" * 64))
    with pytest.raises(io.ProvenanceError):
        io.load_official(str(tmp_path))


def test_digitised_rejected(tmp_path):
    import hashlib
    payload = b'{"data_kind": "experimental"}'
    man = _man(hashlib.sha256(payload).hexdigest())
    man["digitised"] = True
    _write(tmp_path, man, payload)
    with pytest.raises(io.ProvenanceError):
        io.load_official(str(tmp_path))


def test_synthetic_labelled_input_rejected(tmp_path):
    import hashlib
    payload = b'{"data_kind": "synthetic"}'
    _write(tmp_path, _man(hashlib.sha256(payload).hexdigest()), payload)
    with pytest.raises(io.ProvenanceError):
        io.load_official(str(tmp_path))


def test_valid_manifest_accepted(tmp_path):
    import hashlib
    payload = b'{"data_kind": "experimental"}'
    _write(tmp_path, _man(hashlib.sha256(payload).hexdigest()), payload)
    man, d = io.load_official(str(tmp_path))
    assert d["data_kind"] == "experimental"


def test_release_classification():
    assert io.classify_release("2025-11-18", "2026-12-19") == "retrospective"
    assert io.classify_release("2026-12-19", "2026-12-19") == "retrospective"
    assert io.classify_release("2027-01-05", "2026-12-19") == "prospective"


def test_scorer_blocks_without_official_data(tmp_path):
    r = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "score_experimental.py"), "--official-dir", str(tmp_path)],
                       capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0, r.stderr
    st = json.load(open(os.path.join(ROOT, "results", "experimental", "score_status.json")))
    assert st["status"] == "BLOCKED_NO_OFFICIAL_DATA"
    assert st["empirical_verdict"] == "NOT_TESTED"
