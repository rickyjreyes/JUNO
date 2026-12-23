#!/usr/bin/env python
"""Freeze protocol amendment v1.2 (official JUNO 207.2-day release) BEFORE the observed counts are read.

Records SHA-256 of: the unchanged v1 protocol and v1.1 amendment and their freeze records, the v1.2
amendment, the scorer, the engine, the official input files (extracted from the arXiv v2 ancillary
tarball, whose own hash is registered in juno_wct/official.py) and the pre-registered synthetic
studies the decision rules depend on.  scripts/score_official.py refuses to run unless every hash
matches.  Earlier records are kept unchanged as history.
"""
import glob
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from juno_wct import official as O  # noqa: E402
from juno_wct.protocol import ROOT, sha256_file  # noqa: E402

S = "results/synthetic/amendment_v1.2/"
FILES = (["protocols/juno_ghost_mode_v1.json", "protocols/FREEZE_RECORD.json", "protocols/juno_ghost_mode_v1.1_amendment.json",
          "protocols/FREEZE_RECORD_v1.1.json", "protocols/juno_ghost_mode_v1.2_amendment.json",
          "scripts/score_official.py", "scripts/official_studies.py", "scripts/fetch_official.py"]
         + sorted(os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, "juno_wct", "*.py")))
         + [os.path.relpath(os.path.join(O.DIR, n), ROOT) for n in O.FILE_SHA256]
         + [S + f for f in ("input_verification.json", "absorption.json", "nulls_S1.json", "nulls_S2.json", "nulls_S3.json",
                            "calibration.json", "injection.json", "sensitivity_forecast.json", "scorer_dry_run.json")])


def main():
    missing = [f for f in FILES if not os.path.exists(os.path.join(ROOT, f))]
    if missing:
        sys.exit(f"cannot freeze, missing: {missing}")
    if os.path.exists(os.path.join(ROOT, "results", "experimental", "official_207d", "score.json")):
        sys.exit("cannot freeze: an official score already exists (the freeze must precede unblinding)")
    parent = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    rec = dict(protocol_id="JUNO-WCT-GHOST-MODE-v1+AMENDMENT-v1.1+AMENDMENT-v1.2",
               frozen_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), parent_commit=parent,
               official_tarball=dict(url=O.TARBALL_URL, sha256=O.TARBALL_SHA256),
               experimental_data_scored_before_freeze=False, observed_counts_read_by_analysis_before_freeze=False,
               note="data/official/ files are not committed (no redistribution licence); fetch with scripts/fetch_official.py",
               sha256={f: sha256_file(os.path.join(ROOT, f)) for f in FILES})
    with open(os.path.join(ROOT, "protocols", "FREEZE_RECORD_v1.2.json"), "w") as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
