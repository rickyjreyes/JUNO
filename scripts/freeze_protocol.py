#!/usr/bin/env python
"""Record SHA-256 hashes of the frozen protocol and the scoring engine.

After this record is committed, scripts/score_experimental.py refuses to score if any
listed file changes.  A protocol change requires a new protocol version and a new
freeze record and must be disclosed; it can never be applied retroactively to a
release scored under an earlier version.
"""
import glob
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from juno_wct.protocol import ROOT, sha256_file  # noqa: E402

FILES = ["protocols/juno_ghost_mode_v1.json", "analysis.py", "scripts/score_experimental.py"] + sorted(
    os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, "juno_wct", "*.py")))


def main():
    try:
        parent = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    except Exception:
        parent = "unknown"
    rec = dict(protocol_id="JUNO-WCT-GHOST-MODE-v1", frozen_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               parent_commit=parent, experimental_data_scored_before_freeze=False,
               sha256={f: sha256_file(os.path.join(ROOT, f)) for f in FILES})
    with open(os.path.join(ROOT, "protocols", "FREEZE_RECORD.json"), "w") as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
