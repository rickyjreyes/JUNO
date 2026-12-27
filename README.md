# JUNO — WCT Ghost-Mode Neutrino Validation

Richard J. Reyes | [ORCID](https://orcid.org/0009-0005-5975-8718)

Historical prediction: [*JUNO Energy Resolution and Detectability of WCT Ghost-Mode Neutrinos*](https://doi.org/10.5281/zenodo.17715872).
The PDF is committed byte-identical in [`papers/`](papers/README.md) (SHA-256 `dc37dd22…e09e6c5`, verified),
together with the November 20, 2025 first release (Zenodo 17665280).

## Verdict (2026-12-19, official 207.2-day spectrum scored)

**Does the expanded JUNO dataset support, constrain, exclude, or remain statistically inconclusive
regarding the original WCT ghost-mode prediction?** It is **statistically inconclusive**: it neither
supports, constrains nor excludes the prediction.

* **Pre-registered significance:** global p = 0.58 (Appendix B test) and 0.64 (original test). The observed
  statistic is below the null median, so there is no excess.
* **Exploratory significance:** the largest excess anywhere in k = 5–60 has a global significance of
  0.92σ (p = 0.18).

| Question | Answer |
|---|---|
| **Frozen, pre-registered test** (amendment v1.2, official arXiv:2609.37895v2 release, run once; [`score.json`](results/experimental/official_207d/score.json)) | **INCONCLUSIVE / INCONCLUSIVE.** Appendix B test (A 1.50–1.69%, k 5–25): T = 4.23 at k̂ = 14.8, **global p = 0.576** (S1, 2000 toys; S2 0.551, S3 0.564). Original test (1–2%, k 5–30): T30 = 4.23, **global p = 0.642**. No detection. Exclusion is blocked by the pre-registered power gate. Retrospective: the release predates the freeze. |
| **Exploratory fits** ([v1.3](docs/AMENDMENT_v1.3_EXPLORATORY.md), post-unblinding, not predictions) | Official χ², nuisances profiled, 100,000 null toys: <br>• H_B 1.50–1.69%: Δχ² = 2.99, global p 0.54 <br>• Table B.1 curve: 2.82, p 0.56 <br>• original 1–2%: 3.37, p 0.61 <br>• unrestricted A, k 5–30: Δχ² = 4.54 at k 14.8, A 4.1% (local 1.26σ, global p 0.66) <br>• broad k 5–60: 9.98 at k 44.3, A 8.1% (outside every published range; local 2.47σ, global p 0.18 = 0.92σ) <br>These results are the same in statistical-only, approximate-systematics and official-likelihood tiers, with and without nuisance profiling. |
| **Could this dataset exclude the prediction?** | **No.** Observed UL95 is 4.2–7.2% for k 5–30 (expected 5.3–8.6%), with P(UL95 < 2%) = 0. The published amplitudes are fully compatible with the data (p = 0.65–0.76), as is A = 0. Insufficient power is not evidence against WCT. |
| **Earlier unverified claim** (k 12.50, A 5.04%, Δχ² 6.10) | **Not reproduced.** At k = 12.5 the fit gives Δχ² = 1.9 and A = 2.6%. No tier or simplified PDF-only variant gives k̂ = 12.5 or Δχ² ≥ 5.3 for k ≤ 30. |
| **Scope** | The test addresses a modulation of JUNO's spectrum **relative to the TAO + Daya Bay-constrained reactor flux** that the collaboration released. It does not test a modulation common to TAO and JUNO. |
| **Detector compatibility (paper's claim)** | Resolution-level compatibility holds: Eq. 14 is verified to < 0.3%. The paper's detectability tables contain errors ([Erratum](docs/ERRATUM.md)). Resolution compatibility is not statistical detectability. |
| **Prospective validation** | **Pending.** The 207.2-day release is retrospective. One-shot rules stay frozen for post-freeze official releases ([prospective prediction](docs/PROSPECTIVE_PREDICTION.md)). |

The empirical verdict was kept OPEN until the actual JUNO spectrum had been evaluated. It has now
been evaluated, and the answer is the inconclusive one above.

This repository **does not prove WCT** and does not claim any detection. Statistical
significance is not a spectral amplitude: amplitudes here are intrinsic fractional modulations
A_g, and significances are likelihood-ratio statements calibrated by pseudo-experiments.

## Key findings

1. **Source audit** ([docs/ERRATUM.md](docs/ERRATUM.md), `results/paper_audit.json`):
   * **Table 3:** seven "Yes" detectability flags (1.2–4.0 MeV) contradict the paper's own Eq. 28. Eight σ_ℓ/k_max rows are inconsistent with Eq. 1.
   * **Appendix B:** it converts a 1.5σ *parameter tension* into a 1.5% *amplitude*, which is unsupported. It appears only in the Nov 25 revision, after JUNO's first result was public. Amendment v1.1 therefore tests the **original 1–2%, k ≲ 20–30 prediction separately**.
   * **Section 5:** a constant Δm² shift is degenerate with the standard fit parameter.
   * **n = 3:** it has no numerical consequence in the equations.
2. **Input verification** ([docs/INPUT_VERIFICATION.md](docs/INPUT_VERIFICATION.md)), now against the **official** arXiv v2 release:
   * **Independent reimplementation:** it reproduces the collaboration's released prediction (signal to 5×10⁻⁵, backgrounds to 10⁻⁸, bin-to-bin total 138.928 vs 138.93).
   * **Third-party J207 inputs:** they agree with the official ones (identical bins, signal within 0.5% per bin, backgrounds within 1–6%, response mean within 0.17%).
   * **v1 synthetic model:** it has the material discrepancies listed below.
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
| ![Official absorption](figures/fig11_official_absorption.png) | ![Official calibration](figures/fig12_official_calibration.png) |
| ![Official injection](figures/fig13_official_injection.png) | ![Official forecasts](figures/fig14_official_forecast.png) |
| ![Residuals (exploratory)](figures/fig15_v13_residuals.png) | ![Frequency scan (exploratory)](figures/fig16_v13_frequency_scan.png) |
| ![Amplitude-frequency (exploratory)](figures/fig17_v13_amplitude_frequency.png) | ![Sensitivity and absorption (exploratory)](figures/fig18_v13_sensitivity_absorption.png) |

## Layout

| Path | Content |
|---|---|
| `papers/` | Historical PDFs (never edited), `SHA256SUMS` |
| `juno_wct/` | oscillation, reactor, detector, forward model, Poisson fitter, protocol, official-data loader |
| `analysis.py` | Gaussian-covariance engine (official folded spectra + covariance; cross-check) |
| `protocols/` | Frozen protocol v1 + `FREEZE_RECORD.json`; amendments v1.1 and v1.2 with their freeze records |
| `data/experimental/juno_207d_arxiv_2609.37895v2/` | arXiv v2 PDF (CC BY 4.0) and its Fig. 3 vector extraction (CSV, checks, SHA256SUMS) |
| `data/official/juno207d_v2/` | Official JUNO release, fetched by `scripts/fetch_official.py` (git-ignored; SHA-256 frozen) |
| `data/third_party/newtrinos_juno_207d/` | Vendored third-party extraction of the 207.2-day figures (MIT, SHA-256) |
| `scripts/` | audit, validation suite, scorer, summary, figures, freeze |
| `results/` | `paper_audit.json`, `summary.json`, `synthetic/…`, `experimental/official_207d/score.json` (frozen score), `experimental/official_207d/exploratory_v1.3/` (exploratory fits, null toys, validation, compatibility), `experimental/official_207d/fig3_vs_official.json` |
| `docs/` | Erratum, prospective prediction, amendments v1.1 and v1.2, the v1.3 exploratory analysis, input verification |

Reproduce: see [REPRODUCE.md](REPRODUCE.md) or run `./run_all.sh`. Tests: `python -m pytest -q`.

## Reproducing the experimental results

```bash
python scripts/fetch_official.py
python scripts/score_official.py --i-understand-this-unblinds
python scripts/extract_fig3.py
python scripts/verify_fig3_vs_official.py
python scripts/explore_official.py observed
python scripts/explore_official.py validate --n 800
python scripts/explore_official.py nulls --n 100000 --n-tier 10000 --n-ul 5000
python scripts/explore_official.py compat --n 5000
python scripts/make_v13_figures.py
```

1. `fetch_official.py` downloads and verifies the official arXiv v2 release. It is not committed because no
   redistribution licence is stated.
2. `score_official.py` is the frozen v1.2 test. It was run once, on 2026-12-19, and its output is committed;
   a re-run reproduces it deterministically.
3. `extract_fig3.py` and `verify_fig3_vs_official.py` rebuild the Fig. 3 vector extraction and check it
   against the release.
4. The remaining commands are the exploratory v1.3 analysis: about 25 minutes on 4 cores for the
   100,000-toy step.

The provisional third-party scorer (`scripts/score_j207.py`) is retired and was never run.

Independent review and reproduction are invited.

## Licence

**All rights reserved.** You may run this repository for non-commercial scientific review,
verification and replication, and publish what you find, including criticism. Any other use,
including commercial use and redistribution, needs the author's written permission, and no patent
licence is granted. The [LICENSE](LICENSE) has the full terms. It is a custom licence that legal
counsel has not yet reviewed.

The JUNO paper and figure data (CC BY 4.0) and the Newtrinos.jl files (MIT) keep their own
licences. Third-party material and works published elsewhere keep their own licences.
