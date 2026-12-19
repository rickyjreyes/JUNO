#!/usr/bin/env python
"""Fetch the OFFICIAL JUNO 207.2-day numerical release (arXiv:2609.37895v2 ancillary files).

Source: the JUNO Collaboration's supplementary material attached to the 2026-12-16 revision of
arXiv:2609.37895 ("Measurement of Neutrino Oscillation Parameters at JUNO and Indication of the
Neutrino Mass Ordering"), https://arxiv.org/src/2609.37895v2/anc/supplementary_material.tar.gz.

The archive carries no redistribution licence, so it is NOT committed to this repository.  This
script downloads it (or takes a local copy with --tarball), verifies the SHA-256 registered in
amendment v1.2 and extracts ONLY:

  * the five fit-input tables listed by the collaboration's README
    (prompt_energy_spectrum, other_background_spectra, expected_nu_spectrum_per_core,
    combined_response_matrix, systematics_covariance_matrix);
  * config.yaml and the supplementary-material note (scalar inputs, priors, prescriptions).

The released RESULT tables (residuals, pee_measurement, dmsq31 profiles, solar map) and the
collaboration's code are deliberately not extracted: residuals are not part of any frozen test.

The observed counts live in prompt_energy_spectrum.csv next to the model columns.  Only
juno_wct.official.observed_counts() reads that column, and only scripts/score_official.py calls
it (after the v1.2 freeze record verifies).  A manifest with per-file SHA-256 is written to
data/official/juno207d_v2/manifest.json and compared with the hashes frozen in amendment v1.2.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import os
import shutil
import sys
import tarfile
import tempfile
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from juno_wct import official  # noqa: E402


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tarball", help="local copy of supplementary_material.tar.gz (otherwise downloaded)")
    a = ap.parse_args()
    os.makedirs(official.DIR, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        tb = os.path.join(tmp, "supplementary_material.tar.gz")
        if a.tarball:
            shutil.copy(a.tarball, tb)
        else:
            req = urllib.request.Request(official.TARBALL_URL, headers={"User-Agent": "juno-wct-audit/1.2"})
            with urllib.request.urlopen(req, timeout=120) as r, open(tb, "wb") as fh:
                shutil.copyfileobj(r, fh)
        got = sha256(tb)
        if got != official.TARBALL_SHA256:
            print(f"REFUSED: tarball SHA-256 {got} != registered {official.TARBALL_SHA256}")
            return 2
        with tarfile.open(tb, "r:gz") as tf:
            names = {m.name.lstrip("./"): m for m in tf.getmembers() if m.isfile()}
            for rel in official.EXTRACT:
                if rel not in names:
                    print(f"REFUSED: {rel} not in archive")
                    return 2
                src = tf.extractfile(names[rel])
                dst = os.path.join(official.DIR, os.path.basename(rel))
                with open(dst, "wb") as fh:
                    shutil.copyfileobj(src, fh)
    files = []
    now = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    bad = []
    for rel in official.EXTRACT:
        p = os.path.join(official.DIR, os.path.basename(rel))
        h = sha256(p)
        exp = official.FILE_SHA256.get(os.path.basename(rel))
        if exp is not None and h != exp:
            bad.append(os.path.basename(rel))
        files.append(dict(path=os.path.basename(rel), archive_member=rel, sha256=h, url=official.TARBALL_URL, retrieved_utc=now))
    man = dict(source="JUNO Collaboration", digitised=False, input_class="OFFICIAL",
               release=dict(title=official.TITLE, identifier="arXiv:2609.37895v2 ancillary supplementary_material.tar.gz",
                            public_date="2026-12-16", tarball_sha256=official.TARBALL_SHA256),
               energy_variable="reconstructed prompt energy (MeV)",
               exposure=dict(live_days=official.LIVE_DAYS, candidates_published=official.N_CANDIDATES_PUBLISHED),
               files=files, not_extracted="residuals, pee_measurement, dmsq31 profiles, solar map, fitter code")
    json.dump(man, open(os.path.join(official.DIR, "manifest.json"), "w"), indent=1)
    if bad:
        print(f"REFUSED: extracted files differ from the hashes registered in amendment v1.2: {bad}")
        return 2
    print(f"OK: {len(files)} official files in {official.DIR}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
