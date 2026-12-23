# Reproduce

Python ≥ 3.10. Every stochastic step is seeded (protocol seed 20261219, with fixed per-toy
offsets), so reruns reproduce the committed JSON up to floating-point noise.

```bash
python -m pip install -r requirements.txt
```

## 1. Historical paper — integrity and audit (seconds)

```bash
(cd papers && sha256sum -c SHA256SUMS)
python scripts/audit_paper.py              # -> results/paper_audit.json, see docs/ERRATUM.md
python model.py                            # published analytic table (Eq. 1, 18, 28)
```

## 2. Synthetic validation (≈ 45 min on 4 cores)

All outputs go to `results/synthetic/` and carry `"data_kind": "synthetic"`.

```bash
python scripts/validation_suite.py crosscheck --toys 10      # independent numerical cross-checks
python scripts/validation_suite.py baseline --toys 200       # three-flavour baseline, no WCT term
python scripts/validation_suite.py nulls --toys 2000 --days 59.1 --tag primary_59.1d
python scripts/validation_suite.py nulls --toys 600 --days 2191.5 --tag primary_6yr
python scripts/validation_suite.py injection --toys 20       # 6 yr, A x k grid, random phases
python scripts/validation_suite.py power                     # Asimov expected limits
python scripts/summarize_results.py                          # -> results/summary.json
python scripts/make_figures.py                               # -> figures/*.svg|png
```

The validation driver forces one BLAS thread per worker process; without it, a process pool
oversubscribes the cores and runs about 40× slower.

## 2b. Amendment v1.1 studies (≈ 75 min on 4 cores)

The 207.2-day configuration (`juno_wct/j207.py`) uses only model inputs from the vendored third-party
extraction (`data/third_party/newtrinos_juno_207d/`, checked by `SHA256SUMS`). No observed count is
read. Outputs go to `results/synthetic/amendment_v1.1/`.

```bash
python scripts/amendment_studies.py nulls --set A --toys 2000   # calibration set
python scripts/amendment_studies.py nulls --set B --toys 2000   # independent validation set
python scripts/amendment_studies.py calibration                 # A->B and B->A closure (audit item 8)
python scripts/amendment_studies.py injection --toys 40         # A = 1, 1.5, 2 %, k = 5..30
python scripts/amendment_studies.py power --toys 200            # pre-registered exclusion power gate
python scripts/amendment_studies.py sensitivity                 # forecast dependence (audit item 5)
python scripts/amendment_studies.py mismatch                    # model-mismatch floor
python scripts/amendment_studies.py absorption                  # nuisance absorption (audit item 6)
python scripts/make_amendment_figures.py
python scripts/freeze_amendment.py                              # only when re-freezing (new version)
```

## 2c. Amendment v1.2 studies on the official release (≈ 75 min on 4 cores)

```bash
python scripts/fetch_official.py                         # arXiv:2609.37895v2 ancillary; SHA-256 verified; not committed
python scripts/official_studies.py verify                # official vs J207 vs v1 inputs (audit item 1)
python scripts/official_studies.py absorption            # nuisance/covariance/TAO-proxy absorption (item 6)
python scripts/official_studies.py sensitivity           # conditional forecasts (item 5)
python scripts/official_studies.py nulls --set S1        # calibration set
python scripts/official_studies.py nulls --set S2        # independent seeds
python scripts/official_studies.py nulls --set S3        # different toy ensemble
python scripts/official_studies.py calibration           # thresholds from S1 tested on S2/S3 (item 8)
python scripts/official_studies.py injection --n 100     # A 1-2 %, k 5-30 (items 6, 7)
python scripts/score_official.py --dry-run-synthetic 7 --toys 40   # exercises the scorer on a toy
python scripts/make_v12_figures.py
python scripts/freeze_amendment_v12.py                   # only when re-freezing (refuses after unblinding)
```

All outputs go to `results/synthetic/amendment_v1.2/` and carry `observed_counts_read: false`.

## 3. Experimental scoring (one shot, frozen protocol)

**Official 207.2-day release (amendment v1.2; unblinds; run once):**

```bash
python scripts/score_official.py --i-understand-this-unblinds
```

It refuses to run unless `protocols/FREEZE_RECORD_v1.2.json` and the official file hashes verify. It
writes `results/experimental/official_207d/score.json`. It was run once, on 2026-12-19; the committed
output is unedited (commit 409335b).

**Experimental PDF and Fig. 3 extraction (arXiv:2609.37895v2, CC BY 4.0):**

```bash
(cd data/experimental/juno_207d_arxiv_2609.37895v2 && sha256sum -c SHA256SUMS)
python scripts/extract_fig3.py            # vector paths -> fig3_extracted.csv / fig3_extraction.json
python scripts/verify_fig3_vs_official.py # post-unblinding: extraction vs official release
```

**Exploratory, post-unblinding analysis (v1.3; not the frozen test; ~35 min on 4 cores):**

```bash
python scripts/explore_official.py observed                 # 5 covariance tiers x profiled/fixed, all hypothesis regions
python scripts/explore_official.py validate --n 800         # fast vs full engine, paired synthetic toys
python scripts/explore_official.py nulls --n 100000 --n-tier 10000 --n-ul 5000
python scripts/explore_official.py compat --n 5000          # restricted hypotheses vs unrestricted fit
python scripts/make_v13_figures.py
```

Seeds are fixed in `scripts/explore_official.py` and recorded in
`protocols/juno_ghost_mode_v1.3_exploratory.json`. `nulls_official.npz` (per-toy statistics) is
regenerated by the `nulls` step and is not committed.

**Historical (v1/v1.1):**

```bash
python scripts/score_experimental.py
```

Without official JUNO files in `data/official/` (see `PROVENANCE.md`) this writes
`results/experimental/score_status.json` with `BLOCKED_NO_OFFICIAL_DATA` and changes nothing
else. With files present, it verifies `protocols/FREEZE_RECORD_v1.1.json` and every SHA-256 in the
manifest, then scores the release once and labels it retrospective or prospective by its public date.

Provisional scoring of the 207.2-day spectrum (third-party vector extraction). **Retired by amendment v1.2; it will not be run:**

```bash
python scripts/score_j207.py --i-understand-this-unblinds
```

It refuses to run unless `protocols/FREEZE_RECORD_v1.1.json` verifies. It writes
`results/experimental/provisional_j207/score.json`, labelled PROVISIONAL. The project's empirical
verdict stays open until an official numerical spectrum is scored.

## 4. Tests

```bash
python -m pytest -q
```

Hosted CI (`.github/workflows/tests.yml`) runs the checksum verification, the audit and the full
test suite on every push and pull request.

`./run_all.sh` runs everything above in order.
