"""Ingestion of OFFICIAL JUNO numerical inputs with provenance enforcement.

Nothing is downloaded or approximated here.  A user who has obtained the official
files places them under ``data/official/`` together with ``manifest.json``:

{
  "source": "JUNO Collaboration",
  "release": {"title": ..., "identifier": "arXiv:XXXX.XXXXX / HEPData insXXXX / DOI", "public_date": "YYYY-MM-DD"},
  "energy_variable": "reconstructed prompt energy (MeV)",
  "exposure": {"live_days": ..., "description": ...},
  "files": [{"path": "spectrum.json", "sha256": "...", "url": "...", "retrieved_utc": "..."}, ...],
  "analysis_input": "spectrum.json"
}

``analysis_input`` must follow DATA_FORMAT.md with ``data_kind = "experimental"``.
Digitised figures, synthetic spectra or values not distributed by the collaboration are
rejected by policy: the manifest must state ``"digitised": false``.
"""
from __future__ import annotations

import datetime as _dt
import json
import os

from .protocol import ROOT, sha256_file

OFFICIAL_DIR = os.path.join(ROOT, "data", "official")
REQUIRED_KEYS = ("source", "release", "energy_variable", "exposure", "files", "analysis_input", "digitised")


class ProvenanceError(RuntimeError):
    pass


def load_official(directory=OFFICIAL_DIR):
    """Return (manifest, analysis_input_dict) or raise ProvenanceError / FileNotFoundError."""
    mpath = os.path.join(directory, "manifest.json")
    if not os.path.exists(mpath):
        raise FileNotFoundError(f"no official manifest at {mpath}")
    with open(mpath, encoding="utf-8") as fh:
        man = json.load(fh)
    missing = [k for k in REQUIRED_KEYS if k not in man]
    if missing:
        raise ProvenanceError(f"manifest missing keys: {missing}")
    if man["digitised"] is not False:
        raise ProvenanceError("digitised or reconstructed values are not accepted as experimental data")
    if "JUNO" not in str(man["source"]):
        raise ProvenanceError("source must be the JUNO collaboration")
    try:
        _dt.date.fromisoformat(man["release"]["public_date"])
    except (KeyError, ValueError) as exc:
        raise ProvenanceError("release.public_date (YYYY-MM-DD) required") from exc
    listed = {}
    for f in man["files"]:
        for key in ("path", "sha256", "url", "retrieved_utc"):
            if not f.get(key):
                raise ProvenanceError(f"file entry missing {key}: {f}")
        p = os.path.join(directory, f["path"])
        if not os.path.exists(p):
            raise ProvenanceError(f"listed file missing: {f['path']}")
        got = sha256_file(p)
        if got != f["sha256"]:
            raise ProvenanceError(f"SHA-256 mismatch for {f['path']}: {got} != {f['sha256']}")
        listed[f["path"]] = f
    if man["analysis_input"] not in listed:
        raise ProvenanceError("analysis_input must be one of the hashed files")
    with open(os.path.join(directory, man["analysis_input"]), encoding="utf-8") as fh:
        d = json.load(fh)
    if d.get("data_kind") != "experimental":
        raise ProvenanceError("analysis input must declare data_kind = 'experimental'")
    return man, d


def classify_release(public_date, freeze_date):
    """'prospective' only for releases made public strictly after the protocol freeze."""
    pd = _dt.date.fromisoformat(public_date)
    fd = _dt.date.fromisoformat(freeze_date)
    return "prospective" if pd > fd else "retrospective"
