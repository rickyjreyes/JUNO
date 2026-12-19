#!/usr/bin/env bash
# Full reproduction of every committed result.  Deterministic given the seeds in
# protocols/juno_ghost_mode_v1.json.  Runtime ~45 min on 4 cores.
set -euo pipefail
cd "$(dirname "$0")"
python -m pip install -r requirements.txt
(cd papers && sha256sum -c SHA256SUMS)
python scripts/audit_paper.py
python scripts/validation_suite.py crosscheck --toys 10
python scripts/validation_suite.py baseline --toys 200
python scripts/validation_suite.py nulls --toys 2000 --days 59.1 --tag primary_59.1d
python scripts/validation_suite.py nulls --toys 600 --days 2191.5 --tag primary_6yr
python scripts/validation_suite.py injection --toys 20 --days 2191.5
python scripts/validation_suite.py power
python scripts/validation_suite.py power_toys --toys 60
python scripts/summarize_results.py
python scripts/score_experimental.py          # BLOCKED unless data/official/ is populated
python scripts/make_figures.py
python -m pytest -q
