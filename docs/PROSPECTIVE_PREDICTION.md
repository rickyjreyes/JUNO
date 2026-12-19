# Prospective prediction for future JUNO releases (frozen 2026-12-19, amended v1.1 before unblinding)

> **Amendment v1.1** ([docs/AMENDMENT_v1.1.md](AMENDMENT_v1.1.md)) changes three things in this document.
> (1) The power gate applies **only to exclusion** (FAIL / PARTIAL); a PASS needs no power gate, and the
> signal search always runs. (2) The original 1–2% / k ≲ 20–30 prediction gets its own verdict. (3) Every
> forecast below is a **conditional projection from simulated inputs**, not an experimental limitation.

> **Status 2026-12-19.** The official 207.2-day release (arXiv:2609.37895v2, 2026-12-16) predates the
> freeze, so it is **retrospective** and does not count as prospective validation. It was scored with
> the frozen amendment v1.2 test: INCONCLUSIVE / INCONCLUSIVE, global p = 0.576 and 0.642
> ([AMENDMENT_v1.3_EXPLORATORY.md](AMENDMENT_v1.3_EXPLORATORY.md) §1). Prospective validation remains
> pending for post-freeze releases.

This document registers, **before** any post-freeze JUNO release exists, exactly what will
count as success or failure of the historical WCT ghost-mode prediction. It changes nothing in
the historical prediction. It only fixes the procedure and the expectations.

## What is being predicted (historical, unchanged)

The reactor IBD signal, as a function of true deposited energy E, carries a multiplicative
modulation

    1 + A cos(k ln(E / 1 MeV) + φ),   A ∈ [1.50%, 1.69%],  k ∈ [5, 25],  φ unspecified

(Appendix B of Zenodo 17715872, a conditional calibration added after JUNO's first release). The
original main-text statement of the first release (Zenodo 17665280), A ∈ [1%, 2%] with k ≲ 20–30, is
evaluated **by its own test**, independently of Appendix B (amendment A4): k = 5–30, with exclusion
verdicts for k = 5–20 (core) and k = 5–30 (extended).

These parameters were published after JUNO's first data release. Their only genuinely
prospective use is therefore on data released **after** this freeze.

## Eligible release (amended v1.1)

* **For detection and PASS:** every official JUNO public release dated after the freeze commit that
  provides a numerical prompt-energy spectrum with response and covariance (or likelihood). No power
  requirement applies. Insufficient expected exclusion power never prevents the signal search.
* **For exclusion (FAIL / PARTIAL_FALSIFICATION):** the same, and in addition the **median expected
  UL95** (null pseudo-experiments with the official model, computed before the observed spectrum is
  fitted) must lie below the band's lower edge for at least half of the relevant k range. If the gate
  fails, the observed limits are published but no exclusion is claimed.
* v1's `NOT_ELIGIBLE_UNDERPOWERED` label, which blocked a pass, is withdrawn.

## Procedure (one shot)

1. Hash the official files into `data/official/manifest.json` (`juno_wct/io.py`).
2. `python scripts/score_experimental.py`. The scorer verifies `protocols/FREEZE_RECORD_v1.1.json`, then
   scores exactly once with the frozen grids (k = 5.0…25.0 for Appendix B; 5.0…30.0 for the original
   prediction; step 0.1), bounds (A ≤ 3%), statistic, toy count (2000) and seeds. Each global p is
   checked against an independent validation toy set.
3. Publish the resulting JSON unchanged, whatever the outcome.

## Verdicts

Each verdict is given separately for the Appendix-B test ([1.50, 1.69]%, k 5–25) and for the original
test ([1.0, 2.0]%, k 5–30).

| Verdict | Condition | Power gate |
|---|---|---|
| PASS_PROSPECTIVE | global p < 0.00135 **and** the 95% amplitude interval at the best k intersects the band, with best k in the test's range | **none** |
| FAIL_PROSPECTIVE | UL95(k) < band lower edge for **every** k in the range | required |
| PARTIAL_FALSIFICATION | UL95(k) < band lower edge for some k: that k sub-range is falsified, the rest survives | required |
| INCONCLUSIVE_PROSPECTIVE | otherwise, including observed exclusions that fail the power gate (`*_UNDERPOWERED_NOT_CLAIMED`) | — |

## Quantitative expectations (SYNTHETIC, conditional forecasts)

**These are projections from simulated inputs. They are not measurements and not experimental
limitations.** They depend on the assumed signal rate, the background model, the amplitude and
correlation length of reactor fine structure, the detector response and the covariance structure.
`results/synthetic/amendment_v1.1/sensitivity.json` and Fig. 10 show how strongly.

v1 assumptions: a design rate of 47 selected IBD/day; backgrounds of 2.9/day; 1% reactor
fine-structure uncertainty (0.15 MeV correlation length); nuisance priors as in the protocol. JUNO's
207.2-day release shows 34.6 signal/day and 5.4 background/day ([INPUT_VERIFICATION.md](INPUT_VERIFICATION.md)),
so the v1 numbers below are **optimistic**. They are forecasts, not data.

Expected one-sided 95% upper limits on the intrinsic amplitude if A = 0
(`results/synthetic/power_toys.json`, 60 pseudo-experiments per exposure, k = 5, 10, 15, 20, 25):

| Exposure | Median UL95 (toys) | P(UL95 < 1.50%) per k | Asimov UL95 (optimistic) |
|---|---|---|---|
| 59.1 d (first-release-like) | 7.9–10.9% | 0 | 4.7–6.9% |
| 1 yr | 3.5–5.6% | 0 | 2.0–3.4% |
| 3 yr | 2.1–3.6% | ≤ 0.03 | 1.2–2.4% |
| 6 yr | 1.6–3.2% | 0.23–0.38 (k ≥ 10); 0 (k = 5) | 0.96–2.0% |

The Asimov "median" limit is biased low in a phase-profiled amplitude search, because the fitted
amplitude fluctuates like a Rayleigh variable. The protocol's power gate therefore uses toys.

If the band is true (6 yr, `results/synthetic/injection_2191.5d.json`): the median global
statistic is T ≈ 9–11 for A = 1.50–1.69% at k = 10–25. The global 95% threshold is 10.7 and the
global 3σ threshold is about 18 (from 600 null toys plus an anchored Gross–Vitells extrapolation).
The chance of a global 3σ detection is therefore small.

JUNO-like inputs (J207 configuration, amendment v1.1):

* At 207.2 days the toy median UL95 is 5.4–8.8% for k = 5–30, and P(UL95 < 1.5%) = 0. A true 1–2%
  mode exceeds the null 95% threshold in only 3–15% of pseudo-experiments.
* Scaled to 6 years, the Asimov UL95 is 1.13–1.42% for k = 10–30. With the toy/Asimov ratio of 1.5–1.8
  observed at 207.2 days, that corresponds to a toy median of roughly 1.7–2.6%.
* With 0.5% or 2% reactor fine structure instead of 1%, the 6-year Asimov limits move to 1.01–1.29% or
  1.38–1.82%.

Official-release inputs (amendment v1.2; `results/synthetic/amendment_v1.2/`):

* At 207.2 days, using the collaboration's χ² and covariance with synthetic toys at the released best
  fit, the toy median UL95 is 5.4–8.6% for k = 5–30. P(UL95 < 1.0%, 1.5% or 2.0%) = 0 at every k.
  The Fisher σ_A is 1.9–2.9%.
* The 6-year **forecasts** below assume the 207.2-day detector, backgrounds and reactor duty cycle
  persist. They use the Gaussian approximation UL95 ≈ √2.71 σ_A, which is optimistic compared with
  toys (see above). For k ≥ 10 the forecast is 1.0–1.15% across four covariance-scaling assumptions,
  where C_sys and the bin-to-bin term scale as f or f² with exposure f, or C_sys = 0. At k = 5 it is
  1.6–2.2%. These are projections from simulated inputs, not experimental limitations.
* **Scope caveat.** The released flux is fitted to TAO and Daya Bay near-detector data. A modulation
  common to TAO and JUNO would be absorbed into that flux model. A proxy with 19 equal-width segment
  normalisations retains only 1–26% of the ghost-mode information (`absorption.json`). For such a
  modulation, forecasts that use the released flux are not meaningful; testing it would need TAO
  spectra or an unconstrained flux model.

Conditional expectations (each holds only under the stated simulated inputs):

* **Exclusion power.** Under the v1 synthetic inputs, and more so under JUNO-like inputs, no release
  within the 6-year design exposure is expected to reach the *exclusion* power gate for the Appendix-B
  band. Such releases will still be searched for a signal, and a detection would still count (PASS
  needs no gate). Their UL95(k) curves are published without an exclusion claim. Whether and when the
  gate is reached depends mainly on the reactor fine-structure assumption, which JUNO-TAO data could
  change. It is not a fixed property of JUNO.
* **The band predicts no detection** in any release before then. A DETECTION_CANDIDATE whose
  95% amplitude interval lies entirely above 1.69% (or a best k outside 5–25) would contradict
  the published band, even though it would indicate *some* log-periodic structure.
* **If WCT's band is true**, the expected outcome for a powered release is INCONCLUSIVE with the
  band inside the amplitude interval. PASS_PROSPECTIVE is unlikely even if the prediction is
  correct.
* **If the band is false (A = 0)**, partial falsification at k ≥ 10 becomes likely only near or
  beyond 6 years under the v1 inputs. The k = 5 end is the hardest to exclude: profiling keeps only
  42% (207.2 d) or 16% (6 yr, synthetic) of the ghost-mode information there (`absorption.json`).
* The paper's statement that 1–2% amplitudes are "in principle resolvable" by JUNO refers to
  detector resolution (Eq. 14, verified). It is not a statement of statistical detectability
  (Erratum E6).

## What will NOT be done

* No re-selection of k, φ or A after seeing the data, and no choice between the Appendix-B and original
  tests after seeing the data (both are always reported).
* No description of a simulated forecast as an experimental limitation.
* No description of any pre-freeze release (59.1-day first result, 2026-09 release) as
  prospective.
* No conversion of a significance (σ) into an amplitude (%).
