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
# amendment v1.1 studies (207.2-day J207 configuration; synthetic, ~75 min on 4 cores)
python scripts/amendment_studies.py nulls --set A --toys 2000
python scripts/amendment_studies.py nulls --set B --toys 2000
python scripts/amendment_studies.py calibration
python scripts/amendment_studies.py injection --toys 40
python scripts/amendment_studies.py power --toys 200
python scripts/amendment_studies.py sensitivity
python scripts/amendment_studies.py mismatch
python scripts/amendment_studies.py absorption
python scripts/summarize_results.py
python scripts/score_experimental.py          # BLOCKED unless data/official/ is populated
# scripts/score_j207.py (provisional third-party scorer) is retired by amendment v1.2 and is not run
# amendment v1.2 (official 207.2-day inputs; synthetic studies, ~75 min on 4 cores)
python scripts/fetch_official.py
python scripts/official_studies.py verify
python scripts/official_studies.py absorption
python scripts/official_studies.py sensitivity
python scripts/official_studies.py nulls --set S1
python scripts/official_studies.py nulls --set S2
python scripts/official_studies.py nulls --set S3
python scripts/official_studies.py calibration
python scripts/official_studies.py injection --n 100
python scripts/score_official.py --dry-run-synthetic 7 --toys 40
# python scripts/score_official.py --i-understand-this-unblinds   # OFFICIAL 207.2-day scoring (run once on 2026-12-19; output committed)
# experimental PDF / Fig. 3 extraction and the exploratory post-unblinding analysis (v1.3, ~35 min on 4 cores)
(cd data/experimental/juno_207d_arxiv_2609.37895v2 && sha256sum -c SHA256SUMS)
python scripts/extract_fig3.py
python scripts/verify_fig3_vs_official.py
python scripts/explore_official.py observed
python scripts/explore_official.py validate --n 800
python scripts/explore_official.py nulls --n 100000 --n-tier 10000 --n-ul 5000
python scripts/explore_official.py compat --n 5000
python scripts/make_v13_figures.py
python scripts/make_figures.py
python scripts/make_amendment_figures.py
python scripts/make_v12_figures.py
python -m pytest -q
