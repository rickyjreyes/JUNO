# JUNO — WCT Ghost-Mode Neutrino Validation

Richard J. Reyes | [ORCID](https://orcid.org/0009-0005-5975-8718)

Historical prediction: [*JUNO Energy Resolution and Detectability of WCT Ghost-Mode Neutrinos*](https://doi.org/10.5281/zenodo.17715872).
The PDF is committed byte-identical in [`papers/`](papers/README.md) (SHA-256 `dc37dd22…e09e6c5`, verified),
together with the November 20, 2025 first release (Zenodo 17665280).

## Verdict (2026-12-19, after amendment v1.1)

| Question | Answer |
|---|---|
| **Empirical support from JUNO data** | **OPEN. The prediction has not yet been tested on an official JUNO numerical spectrum.** None could be obtained in this environment: arxiv.org, HEPData, INSPIRE and global-nu.org are outside the network allowlist ([PROVENANCE.md](PROVENANCE.md)). `results/experimental/score_status.json` = `BLOCKED_NO_OFFICIAL_DATA`. |
| **207.2-day release (arXiv:2609.37895, 8,294 candidates)** | A third-party extraction of its Fig. 3a from the paper's vector graphics (integer counts summing to 8,294) is vendored. A frozen PROVISIONAL scorer is ready (`scripts/score_j207.py`). **It has not been run: scoring unblinds the data**, so it waits for an explicit go-ahead. Any result would be retrospective and provisional. |
| **Could the 207.2-day data exclude the band?** | **No (pre-registered, toy-based).** The median expected 95% upper limit on A is **5.4–8.8%** for k = 5–30, with P(UL95 < 1.5%) = 0. Under amendment v1.1 this blocks only *exclusion* claims; the signal search still runs, and a detection would count. A true 1–2% mode would exceed the null 95% threshold in only 3–15% of pseudo-experiments. |
| **Detector compatibility (paper's claim)** | Resolution-level compatibility holds: Eq. 14 is verified to < 0.3%. The paper's detectability tables contain errors (Table 3 flags at 1.2–4.0 MeV; the crossover is 4.89 MeV, not 1.1 MeV; [Erratum](docs/ERRATUM.md)). Resolution compatibility is not statistical detectability. |
| **Prospective validation** | **Pending.** One-shot rules are frozen for post-freeze official releases ([protocol](PROTOCOL.md), [amendment v1.1](docs/AMENDMENT_v1.1.md), [prospective prediction](docs/PROSPECTIVE_PREDICTION.md)). PASS needs no power gate; FAIL needs one. Forecasts of when JUNO could *exclude* the band are conditional on simulated inputs (reactor fine structure dominates) and are not experimental limitations. |

This repository **does not prove WCT** and does not claim any detection. Statistical
significance is not a spectral amplitude: amplitudes here are intrinsic fractional modulations
A_g, and significances are likelihood-ratio statements calibrated by pseudo-experiments.

## Key findings

1. **Source audit** ([docs/ERRATUM.md](docs/ERRATUM.md), `results/paper_audit.json`):
   * **Table 3:** seven "Yes" detectability flags (1.2–4.0 MeV) contradict the paper's own Eq. 28. Eight σ_ℓ/k_max rows are inconsistent with Eq. 1.
   * **Appendix B:** it converts a 1.5σ *parameter tension* into a 1.5% *amplitude*, which is unsupported. It appears only in the Nov 25 revision, after JUNO's first result was public. Amendment v1.1 therefore tests the **original 1–2%, k ≲ 20–30 prediction separately**.
   * **Section 5:** a constant Δm² shift is degenerate with the standard fit parameter.
   * **n = 3:** it has no numerical consequence in the equations.
2. **Input verification** ([docs/INPUT_VERIFICATION.md](docs/INPUT_VERIFICATION.md)). No input could be checked against an official JUNO source; every input is labelled synthetic or secondary. The v1 synthetic model has material discrepancies:
   * **Reactor spectrum:** Huber–Mueller lacks JUNO's 5 MeV excess (−6%). On JUNO's own noise-free prediction this alone gives a spurious ghost statistic of 6.1, against a null 95% threshold of 7.7.
   * **Rates:** the signal rate is 36% too high and the background 1.9× too low.
   * **Fix:** the J207 configuration repairs this before unblinding. The residual mismatch is T = 0.44.
3. **Statistical engine validated** (synthetic):
   * **Model:** Poisson profile likelihood with 72–73 nuisances.
   * **Calibration:** 2000-toy look-elsewhere calibration at 59.1 d, 600 toys at 6 yr, and **two independent 2000-toy sets at 207.2 d**. Thresholds from one set reproduce α = 5% / 1% in the other (5.2% / 1.3% and 4.85% / 0.9%).
   * **Gross–Vitells:** the tail extrapolation is *not* calibrated for this bounded statistic. It overstates p by 2.5–5×, so it is used for no decision.
   * **Cross-checks:** coverage, a second engine, and linearised-vs-full fits.
4. **Nuisance absorption** (`absorption.json`). At 207.2 days, profiling keeps 42% of the ghost-mode information at k = 5, 77–81% at k = 7.5–10 and ≥ 94% for k ≥ 15. Below k = 5 almost all of it is absorbed. At 6 years the reactor fine-structure modes absorb 20–45% for k = 7.5–30. Central values are preserved (Â = A in Asimov fits).
5. **Forecasts are conditional** (`sensitivity.json`). With JUNO-like inputs scaled to 6 years, the Asimov UL95 is 1.13–1.42% for k = 10–30, roughly a 1.7–2.6% toy median. The v1 design inputs give 0.96–1.01%. With fine structure at 0.5% vs 2%, the range is 1.0–1.8%. None of these is a measured limitation.

Full report: [validation/JUNO_20261219/VALIDATION_REPORT.md](validation/JUNO_20261219/VALIDATION_REPORT.md).

## Figures

| | |
|---|---|
| ![Table 3 audit](figures/fig1_paper_table3_audit.png) | ![Expected sensitivity](figures/fig6_expected_sensitivity_synthetic.png) |
| ![Null calibration](figures/fig4_null_calibration_synthetic.png) | ![Injection recovery](figures/fig5_injection_recovery_synthetic.png) |
| ![Model mismatch](figures/fig7_model_mismatch_j207.png) | ![Absorption](figures/fig8_absorption.png) |
| ![Independent calibration](figures/fig9_independent_calibration_j207.png) | ![Sensitivity dependence](figures/fig10_sensitivity_dependence.png) |

## Layout

| Path | Content |
|---|---|
| `papers/` | Historical PDFs (never edited), `SHA256SUMS` |
| `juno_wct/` | oscillation, reactor, detector, forward model, Poisson fitter, protocol, official-data loader |
| `analysis.py` | Gaussian-covariance engine (official folded spectra + covariance; cross-check) |
| `protocols/` | Frozen protocol v1 + `FREEZE_RECORD.json`; amendment v1.1 + `FREEZE_RECORD_v1.1.json` |
| `data/third_party/newtrinos_juno_207d/` | Vendored third-party extraction of the 207.2-day figures (MIT, SHA-256) |
| `scripts/` | audit, validation suite, scorer, summary, figures, freeze |
| `results/` | `paper_audit.json`, `summary.json`, `synthetic/*.json`, `synthetic/amendment_v1.1/*.json`, `experimental/score_status.json` |
| `docs/` | Erratum, prospective prediction, amendment v1.1, input verification |

Reproduce: see [REPRODUCE.md](REPRODUCE.md) or run `./run_all.sh`. Tests: `python -m pytest -q`.

## Unblocking the empirical test

* **Official data:** allow `arxiv.org`, `export.arxiv.org`, `www.hepdata.net`, `inspirehep.net` and
  `global-nu.org` in the environment's network settings, or download the official JUNO files manually.
  Place them with a hashed manifest in `data/official/` and run `python scripts/score_experimental.py`.
  Any release public on or before 2026-12-19, including both versions of arXiv:2609.37895, is
  **retrospective**.
* **Provisional 207.2-day score:** run `python scripts/score_j207.py --i-understand-this-unblinds` once.
  After that run the protocol can no longer change for this dataset.

Independent review and reproduction are invited.
