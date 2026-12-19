# Protocol amendment v1.1: independent audit requirements (registered before unblinding)

Machine-readable version: [`protocols/juno_ghost_mode_v1.1_amendment.json`](../protocols/juno_ghost_mode_v1.1_amendment.json).
Hashes: [`protocols/FREEZE_RECORD_v1.1.json`](../protocols/FREEZE_RECORD_v1.1.json). The v1 protocol file
is unchanged; its v1 freeze record is kept as history.

**Blinding.** Before this freeze, no observed JUNO count was compared with any model, no residual was
computed, and no fit to an observed spectrum was run.

While I was checking the file format, the first three rows of the third-party 207.2-day table were
displayed (29, 27 and 28 counts in the three lowest bins). The loader's sum check confirmed the
published total of 8,294. Nothing else from the observed counts was seen.

The model inputs taken from the same file are JUNO's predictions, not observations: bin edges,
post-fit predicted signal and background templates.

All numbers below are **SYNTHETIC** (pseudo-experiments) or **model inputs**. Result files are in
`results/synthetic/amendment_v1.1/`.

## What did not change

The test statistic, the primary k grid (5–25, step 0.1), the amplitude bound (A ≤ 3%), the phase
profiling, E0 = 1 MeV, the deposited-energy convention, the global-p definition (2000 toys), the 3σ
threshold, the interval thresholds and all oscillation, detector and fine-structure priors are
unchanged.

The historical prediction is not modified. Both publications remain byte-identical under `papers/`,
with their attribution.

## Item 1: input verification

See [docs/INPUT_VERIFICATION.md](INPUT_VERIFICATION.md). No input could be verified against an
official JUNO numerical source. Every input is labelled SYNTHETIC or SECONDARY. Comparing them
exposed three material discrepancies in the frozen v1 synthetic model:

* **Reactor spectrum.** The Huber–Mueller spectrum used in v1 differs from JUNO's post-fit prediction
  by −6% at 4.5–5.5 MeV and by +10% above 6.7 MeV. Fitted to JUNO's own noise-free prediction, the
  scan returns a spurious T = 6.08 (k = 10.6, A at the 3% bound). The null 95% quantile is 7.7.
* **Rates.** The v1 signal rate is 47/day; JUNO achieves 34.6/day. The v1 background is 2.9/day;
  JUNO's is 5.4/day, including world reactors and Bi–Po, which v1 lacks.
* **Detector.** v1 has no nominal non-linearity, and its resolution is 6–7% worse than the J207 fit.

## Items 2–3: 207.2-day dataset and independent repositories

* arXiv:2609.37895 (both v1 and the 2026-12-16 revision), its ancillary files, HEPData, INSPIRE and
  global-nu.org could not be reached: they are outside the network allowlist.
* Zenodo has no JUNO numerical dataset.
* GitHub code search found one independent numerical repository: **Newtrinos.jl** (MIT). Its
  207.2-day spectrum is extracted from the vector graphics of arXiv:2609.37895v1 Fig. 3a. It has
  integer counts that sum to 8,294, post-fit signal and background templates, the Fig. 1b
  non-linearity and the Fig. 2b resolution. I vendored it unchanged, with SHA-256 and licence, in
  `data/third_party/newtrinos_juno_207d/`. Provenance is in [PROVENANCE.md](../PROVENANCE.md).
* **New input class (A1): THIRD_PARTY_VECTOR_EXTRACTION.** It may be scored only PROVISIONALLY. It
  can never produce a final or prospective verdict.
* **J207 configuration (A2, `juno_wct/j207.py`).** It uses the dataset's 156 bins, the Fig. 1b
  non-linearity, the Fig. 2b resolution (a = 2.91%, b = 1.03%, c = 0.95%), the Fig. 3a background
  templates with pre-fit priors, and 9 cores. The reactor spectrum is Huber–Mueller times a fixed
  cubic B-spline in E_ν (1 MeV knots, 1.8–8.8 MeV), fitted to JUNO's *predicted* signal.
* **Model-mismatch floor.** On JUNO's noise-free prediction the scan now gives T = 0.44 (k = 19.5,
  Â = 1.29%), down from 6.08. That is negligible as a significance. It does mean that ~1% amplitude
  estimates can arise from residual modelling differences, so every J207 result carries this number.
  With 0.75 MeV knots it is 0.17; with 2 MeV knots, 2.52.
* **Classification.** Both versions of arXiv:2609.37895 predate the v1 freeze, so any score on them is
  **retrospective**.

## Item 4: detection eligibility separated from exclusion eligibility (A3)

* The signal search, and every detection-type verdict, runs on every eligible dataset regardless of
  expected power. Detection-type verdicts are DETECTION_CANDIDATE, SUPPORTED,
  DETECTION_OUTSIDE_PREDICTED_REGION and PASS_PROSPECTIVE.
* The pre-registered power gate applies **only** to exclusion verdicts. The gate is the toy median
  expected UL95, required to be below the band's lower edge for at least half of the k range.
* v1's `NOT_ELIGIBLE_UNDERPOWERED`, which could block a pass, is replaced.
* Implemented in `juno_wct/decision.py` and unit-tested.
* Pre-registered power at 207.2 days (J207, 200 toys):

| k | 5 | 7.5 | 10 | 15 | 20 | 25 | 30 |
|---|---|---|---|---|---|---|---|
| median expected UL95 | 8.8% | 5.7% | 5.8% | 5.4% | 5.8% | 5.7% | 6.0% |
| P(UL95 < 1.5%) | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The exclusion gate therefore **fails** for both bands on the 207.2-day data. That dataset can be
searched for a signal, but it cannot exclude either band.

## Item 5: forecasts are conditional (A6)

Projected limits depend strongly on simulated inputs (`sensitivity.json`, Fig. 10). The table gives
Asimov UL95 for k = 10–30. Asimov limits are biased low; at 207.2 days the toy medians are 1.5–1.8×
higher.

| Variant (6 yr unless stated) | Asimov UL95, k = 10–30 |
|---|---|
| v1 synthetic design (47/day, GP 1%, 0.15 MeV) | 0.96–1.01% |
| no reactor fine structure (GP 0) | 0.79–0.91% |
| GP 2% | 1.22–1.42% |
| GP correlation 0.10 / 0.30 / 0.60 MeV | 0.92–1.01% / 0.93–1.09% / 0.84–1.04% |
| **J207 JUNO-like inputs scaled to 6 yr** | **1.13–1.42%** |
| J207 scaled, GP 0.5% / 2% | 1.01–1.29% / 1.38–1.82% |
| synthetic design 10 yr | 0.80–0.87% |

The v1 forecast statements ("not reached within 6 years", "8–10 years needed") are conditional on the
v1 synthetic inputs. Those inputs overstate the signal rate and understate the backgrounds. They are
not experimental limitations. With JUNO-like inputs the forecast is *weaker*: roughly 1.7–2.6% toy
median at 6 yr, scaling the Asimov values by the 207.2-day toy/Asimov ratio. The forecast is dominated
by the assumed reactor fine-structure amplitude, which is a modelling assumption that JUNO-TAO data
could change.

## Item 6: absorption of the ghost mode by nuisances (A7)

Retention is the Fisher information on (A cos φ, A sin φ) after profiling all nuisances, divided by
the information with nuisances fixed (`absorption.json`, Fig. 8). It is phase-averaged, with the
worst phase in brackets.

| k | 3 | 5 | 7.5 | 10 | 15 | 20 | 25 | 30 |
|---|---|---|---|---|---|---|---|---|
| J207, 207.2 d | 0.14 (0.03) | 0.42 (0.26) | 0.77 (0.70) | 0.81 (0.69) | 0.94 (0.93) | 0.96 | 0.97 | 0.98 |
| synthetic, 6 yr | 0.04 | 0.16 (0.13) | 0.54 (0.50) | 0.57 | 0.66 | 0.72 | 0.77 | 0.81 |
| synthetic, 59.1 d | 0.20 | 0.60 (0.45) | 0.94 | 0.95 | 0.98 | 0.99 | 0.99 | 0.99 |

* **k ≤ 5.** Absorbed mainly by the free oscillation parameters, the normalisation and the energy
  scale. At k = 5 more than half the information is lost, and below k = 5 almost all of it. This is why
  k < 5 is not tested.
* **k ≥ 7.5.** At 207.2 days the loss is ≤ 30%, and mostly ≤ 6% for k ≥ 15. The reactor fine-structure
  modes take about 4% at every k.
* **6 years.** The reactor fine-structure modes dominate, with 20–45% lost for k = 7.5–30. The
  systematic floor matters more as statistics grow.
* **Central value.** Profiling preserves it. In non-linear Asimov fits with A = 1, 1.5 and 2% at
  k = 5–30 and three phases, Â = A to within 1×10⁻⁴, and q agrees with the linear Fisher prediction to
  ≤ 8% for k ≥ 10. At k = 5 the difference is up to 30%, because the non-linear fit absorbs more.
* **With noise** (J207 injection, 40 toys per point, random phase; `injection_j207_207.2d.json`):
  * a true 1–2% signal exceeds the null 95% threshold in only 3–15% of toys, so it is **not detectable
    at 207.2 days**;
  * the fitted Â is biased upward (median 2.2–4.5% for A = 1%; 2.5–3.6% for A = 2%), as expected for a
    phase-profiled amplitude with σ_A ≈ 2%;
  * the one-sided UL95 covers 100% and 95% intervals cover 0.88–1.00, but 68% intervals under-cover
    (0.47–0.93);
  * k̂ lands within ±1 of the true k in only 0–28% of toys.

## Item 7: the original prediction tested on its own (A4)

* The main-text prediction of the first release has its own test: A = 1–2%, k ≲ 20–30.
* Statistic: T30, the maximum over k = 5–30, with its own calibration. Null quantiles at 207.2 days:
  95% = 7.77, 99% = 9.08.
* Exclusion verdicts are given separately for the core range (k = 5–20) and the extended range
  (k = 5–30).
* Appendix B (1.50–1.69%, k = 5–25) is reported separately, as a conditional, data-informed
  calibration.
* Both tests are always reported. Neither is chosen after seeing the data.

## Item 8: independent calibration of the global significance (A5)

There are two null sets of 2000 toys each at 207.2 days, with disjoint seeds
(`calibration_j207_207.2d.json`, Fig. 9).

| | α = 0.05 | α = 0.01 |
|---|---|---|
| set A threshold → exceedance in set B (T) | 7.70 → 0.052 | 9.08 → 0.013 |
| set B threshold → exceedance in set A (T) | 7.74 → 0.0485 | 9.36 → 0.009 |
| same for T30 | 0.056 / 0.0445 | 0.0145 / 0.007 |
| binomial s.e. | 0.005 | 0.0022 |

* The two-sample KS test gives p = 0.29 for T and 0.21 for T30.
* The uniformity KS test of cross-set p-values gives p = 0.02–0.04. That test ignores the
  calibration set's own sampling noise (≈ 1/√2000 in the CDF, the same size as the KS statistic of
  0.031), so it is anti-conservative here. The two-sample test is the appropriate one.
* **Gross–Vitells is not calibrated for this bounded statistic.** The A ≤ 3% bound is active in 92% of
  null toys. At T = 10, GV gives p ≈ 0.016, while the independent set shows 0.0035–0.006. The error
  is conservative but large, so GV is used for no decision.
* Pooled over 4000 toys: T(99.9%) = 11.06; the largest value is 12.0.
* At scoring, every global p comes from set S1. It is checked against an independent set S2, and S1
  is extended to 20,000 toys if p < 0.01.
