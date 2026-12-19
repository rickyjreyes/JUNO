# Prospective prediction for future JUNO releases (frozen 2026-12-19)

This document registers, **before** any post-freeze JUNO release exists, exactly what will
count as success or failure of the historical WCT ghost-mode prediction. It changes nothing in
the historical prediction. It only fixes the procedure and the expectations.

## What is being predicted (historical, unchanged)

The reactor IBD signal, as a function of true deposited energy E, carries a multiplicative
modulation

    1 + A cos(k ln(E / 1 MeV) + φ),   A ∈ [1.50%, 1.69%],  k ∈ [5, 25],  φ unspecified

(Appendix B of Zenodo 17715872). The broader main-text statement, A ∈ [1%, 2%] with k ≲ 20–30,
is evaluated as a secondary hypothesis.

These parameters were published after JUNO's first data release. Their only genuinely
prospective use is therefore on data released **after** this freeze.

## Eligible release

The first official JUNO public release dated after the freeze commit that provides a numerical
prompt-energy spectrum with response and covariance (or likelihood), and whose **median expected
UL95** is < 1.50% for at least half of the k grid. The median expected UL95 is computed from null
pseudo-experiments with the official model before the observed spectrum is fitted. Releases that fail the
power gate are scored once and reported, but they cannot by themselves pass or fail the prediction
(`NOT_ELIGIBLE_UNDERPOWERED`).

## Procedure (one shot)

1. Hash the official files into `data/official/manifest.json` (`juno_wct/io.py`).
2. `python scripts/score_experimental.py`. The scorer verifies `protocols/FREEZE_RECORD.json`, then
   scores exactly once with the frozen grid (k = 5.0…25.0, step 0.1), bounds (A ≤ 3%),
   statistic, toy count (2000) and seed (20261219).
3. Publish the resulting JSON unchanged, whatever the outcome.

## Verdicts

| Verdict | Condition |
|---|---|
| PASS_PROSPECTIVE | global p < 0.00135 **and** the 95% amplitude interval at the best k intersects [1.50, 1.69]% with best k in [5, 25] |
| FAIL_PROSPECTIVE | UL95(k) < 1.50% for **every** k ∈ [5, 25] |
| PARTIAL_FALSIFICATION | UL95(k) < 1.50% for some k: that k sub-range is falsified, the rest survives |
| INCONCLUSIVE_PROSPECTIVE | otherwise |

## Quantitative expectations (SYNTHETIC forecast, registered now)

Assumptions: JUNO-like design rate of 47 selected IBD/day; 1% reactor fine-structure uncertainty
(0.15 MeV correlation length); nuisance priors as in the protocol. The synthetic 59.1-day model is
about 1.5× *more* precise on sin²θ₁₂ and Δm²₂₁ than JUNO's published result, so these forecasts are
optimistic. They are forecasts, not data.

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

Registered consequences:

* **No JUNO release within the 6-year design exposure is expected to pass the power gate**
  under these assumptions. Every such release will be scored and published as
  `NOT_ELIGIBLE_UNDERPOWERED`, with its UL95(k) curve against the band. A decisive prospective test
  needs roughly 8–10 years of data, or a reactor-spectrum shape constraint well below 1%
  (for example from JUNO-TAO).
* **The band predicts no detection** in any release before then. A DETECTION_CANDIDATE whose
  95% amplitude interval lies entirely above 1.69% (or a best k outside 5–25) would contradict
  the published band, even though it would indicate *some* log-periodic structure.
* **If WCT's band is true**, the expected outcome for a powered release is INCONCLUSIVE with the
  band inside the amplitude interval. PASS_PROSPECTIVE is unlikely even if the prediction is
  correct.
* **If the band is false (A = 0)**, partial falsification at k ≥ 10 becomes likely only near or
  beyond 6 years. The k = 5 end is the hardest to exclude, because it is degenerate with smooth
  spectral uncertainties.
* The paper's statement that 1–2% amplitudes are "in principle resolvable" by JUNO refers to
  detector resolution (Eq. 14, verified). It is not a statement of statistical detectability
  (Erratum E6).

## What will NOT be done

* No re-selection of k, φ or A after seeing the data.
* No description of any pre-freeze release (59.1-day first result, 2026-09 release) as
  prospective.
* No conversion of a significance (σ) into an amplitude (%).
