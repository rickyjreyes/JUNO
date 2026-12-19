# JUNO — WCT Ghost-Mode Neutrino Validation

Richard J. Reyes | [ORCID](https://orcid.org/0009-0005-5975-8718)

Historical prediction: [*JUNO Energy Resolution and Detectability of WCT Ghost-Mode Neutrinos*](https://doi.org/10.5281/zenodo.17715872).
The PDF is committed byte-identical in [`papers/`](papers/README.md) (SHA-256 `dc37dd22…e09e6c5`, verified),
together with the November 20, 2025 first release (Zenodo 17665280).

## Verdict (2026-12-19)

| Question | Answer |
|---|---|
| **Empirical support from JUNO data** | **NOT TESTED.** Official JUNO numerical spectra, response, covariance or likelihood could not be obtained in this environment ([PROVENANCE.md](PROVENANCE.md)). Nothing was substituted. `results/experimental/score_status.json` = `BLOCKED_NO_OFFICIAL_DATA`. |
| **Could the published JUNO data have tested the band?** | **No.** For the 59.1-day first release the median expected 95% upper limit on the intrinsic amplitude is **7.9–10.9%** across k = 5–25 (pseudo-experiments; 4.7–6.9% Asimov). The published band (A = 1.50–1.69%) is about 5× below the reach (synthetic power study). A non-detection in that release would be uninformative. |
| **Detector compatibility (paper's claim)** | Resolution-level compatibility holds: the damping law Eq. 14 is verified to < 0.3%. The paper's detectability tables contain errors, though: Table 3's flags are wrong at 1.2–4.0 MeV, and the crossover is 4.89 MeV, not 1.1 MeV ([Erratum](docs/ERRATUM.md)). Compatibility of resolution does not imply statistical detectability. |
| **Prospective validation** | **Pending.** A one-shot test is frozen ([protocol](PROTOCOL.md), [prospective prediction](docs/PROSPECTIVE_PREDICTION.md)) for post-freeze JUNO releases, with a power gate. Synthetic forecasts say JUNO is not expected to reach that gate within its 6-year design exposure (roughly 8–10 years or a sub-percent reactor-shape constraint would be needed). Even then, a true band signal is unlikely to reach discovery level. |

This repository **does not prove WCT** and does not claim any detection. Statistical
significance is not a spectral amplitude: amplitudes here are intrinsic fractional modulations
A_g, and significances are likelihood-ratio statements calibrated by pseudo-experiments.

## Key findings

1. **Source audit** ([docs/ERRATUM.md](docs/ERRATUM.md), `results/paper_audit.json`):
   * **Table 3:** seven "Yes" detectability flags (1.2–4.0 MeV) contradict the paper's own Eq. 28. Eight σ_ℓ/k_max rows are inconsistent with Eq. 1.
   * **Appendix B:** it converts a 1.5σ *parameter tension* into a 1.5% *amplitude*, which is unsupported. It appears only in the Nov 25 revision, after JUNO's first result was public.
   * **Section 5:** a constant Δm² shift is degenerate with the standard fit parameter.
   * **n = 3:** it has no numerical consequence in the equations.
2. **Standard baseline reproduced** on JUNO-like synthetic inputs:
   * The closed-form three-flavour vacuum probability and the numerical constant-density matter calculation agree to 1e-14 in vacuum.
   * Asimov closure is exact. 59.1-day precision benchmarks are in `results/synthetic/baseline.json`.
3. **Statistical engine validated** (synthetic, `results/synthetic/`):
   * **Model:** binned Poisson profile likelihood with 72 nuisances (oscillation parameters, normalisation, energy scale, non-linearity, resolution, backgrounds and 60 reactor fine-structure modes).
   * **Calibration:** look-elsewhere correction via 2000 null pseudo-experiments; split-half false-positive rates are 4.8% at α = 5% and 1.5% at α = 1%.
   * **Further checks:** injection–recovery and interval coverage (mean 0.67 / 0.98 for 68% / 95% intervals); an independent Gaussian-covariance engine that agrees to 5×10⁻⁶ in Δχ²; and linearised-vs-full non-linear profiles that agree to ≤ 0.018 in Δ(−2 ln L).
4. **Sensitivity (synthetic, toy-based):** at design rate with 1% reactor fine structure, the median expected 95% upper limit on A_g is 7.9–10.9% (59.1 d), 3.5–5.6% (1 yr) and 1.6–3.2% (6 yr). A true 1.5% mode would give only 1.1–1.8σ global significance after six years. The Asimov limits (0.96–2.0% at 6 yr) are optimistic for a phase-profiled amplitude.

Full report: [validation/JUNO_20261219/VALIDATION_REPORT.md](validation/JUNO_20261219/VALIDATION_REPORT.md).

## Figures

| | |
|---|---|
| ![Table 3 audit](figures/fig1_paper_table3_audit.png) | ![Expected sensitivity](figures/fig6_expected_sensitivity_synthetic.png) |
| ![Null calibration](figures/fig4_null_calibration_synthetic.png) | ![Injection recovery](figures/fig5_injection_recovery_synthetic.png) |

## Layout

| Path | Content |
|---|---|
| `papers/` | Historical PDFs (never edited), `SHA256SUMS` |
| `juno_wct/` | oscillation, reactor, detector, forward model, Poisson fitter, protocol, official-data loader |
| `analysis.py` | Gaussian-covariance engine (official folded spectra + covariance; cross-check) |
| `protocols/` | Frozen protocol v1 + `FREEZE_RECORD.json` (SHA-256 of protocol and engine) |
| `scripts/` | audit, validation suite, scorer, summary, figures, freeze |
| `results/` | `paper_audit.json`, `summary.json`, `synthetic/*.json`, `experimental/score_status.json` |
| `docs/` | Erratum, prospective prediction |

Reproduce: see [REPRODUCE.md](REPRODUCE.md) or run `./run_all.sh`. Tests: `python -m pytest -q`.

## Unblocking the empirical test

Allow `arxiv.org` and `www.hepdata.net` in the environment's network settings (or download the
official JUNO files manually), place them with a hashed manifest in `data/official/`, and run
`python scripts/score_experimental.py`. Any JUNO release public on or before 2026-12-19 will be
labelled **retrospective**.

Independent review and reproduction are invited.
