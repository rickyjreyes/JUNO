#!/usr/bin/env python
"""Freeze protocol amendment v1.1: record SHA-256 of the amendment, the unchanged v1 protocol, the
scoring engines, the J207 inputs and the pre-registered synthetic results it relies on.

scripts/score_j207.py and scripts/score_experimental.py refuse to score unless every hash matches.
The v1 record (protocols/FREEZE_RECORD.json) is kept unchanged as history.
"""
import glob
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from juno_wct.protocol import ROOT, sha256_file  # noqa: E402

TP = "data/third_party/newtrinos_juno_207d"
FILES = (["protocols/juno_ghost_mode_v1.json", "protocols/juno_ghost_mode_v1.1_amendment.json", "protocols/FREEZE_RECORD.json",
          "analysis.py", "scripts/score_experimental.py", "scripts/score_j207.py"]
         + sorted(os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, "juno_wct", "*.py")))
         + sorted(os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, TP, "*")))
         + ["results/synthetic/amendment_v1.1/" + f for f in (
             "power_j207_207.2d.json", "model_mismatch.json", "nulls_j207_207.2d_setA.json", "nulls_j207_207.2d_setB.json",
             "calibration_j207_207.2d.json")])


def main():
    missing = [f for f in FILES if not os.path.exists(os.path.join(ROOT, f))]
    if missing:
        sys.exit(f"cannot freeze, missing: {missing}")
    parent = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    rec = dict(protocol_id="JUNO-WCT-GHOST-MODE-v1+AMENDMENT-v1.1", frozen_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               parent_commit=parent, experimental_data_scored_before_freeze=False, observed_counts_read_by_analysis_before_freeze=False,
               sha256={f: sha256_file(os.path.join(ROOT, f)) for f in FILES})
    with open(os.path.join(ROOT, "protocols", "FREEZE_RECORD_v1.1.json"), "w") as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
