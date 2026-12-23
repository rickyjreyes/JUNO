# v1.3: exploratory, post-unblinding analysis of the official JUNO 207.2-day spectrum

> **Status: EXPLORATORY / POST-UNBLINDING.** This page is not an amendment of the frozen test, and
> nothing on it is a prediction. The pre-registered answer is the frozen amendment v1.2 score
> (§1), which was committed unedited before any result on this page existed. Record:
> `protocols/juno_ghost_mode_v1.3_exploratory.json`. Results:
> `results/experimental/official_207d/exploratory_v1.3/`. Figures 15–18.

## 0. Data

* **Measurement.** JUNO Collaboration, arXiv:2609.37895v2 (revised 2026-12-16): 207.2 live days, 8,294 IBD
  candidates, 156 prompt-energy bins from 0.7 to 12 MeV.
* **The PDF.** Committed under CC BY 4.0, SHA-256 `92c9621f…9745`
  ([data/experimental/…/README.md](../data/experimental/juno_207d_arxiv_2609.37895v2/README.md)).
  Fig. 3 was extracted from its vector graphics (`scripts/extract_fig3.py`).
* **The official numerical release.** The ancillary `supplementary_material.tar.gz` (SHA-256
  `c66f2f47…d9a9`) holds the counts, per-core flux, a 156 × 5600 response matrix, background
  spectra, the systematic covariance C_sys, and the collaboration's χ² definition.
* **Extraction vs release.** The extraction is **identical** to the release in all 156 bin edges and
  all 156 counts (`fig3_vs_official.json`). The best-fit curve agrees within 0.018 events per bin.
  Every fit below therefore runs on the same numbers, through the JUNO response matrix: E_ν → prompt
  energy, smearing, non-linearity and bin integration, over the non-uniform bins (widths
  0.04–3.54 MeV).
* **The premise that "official covariance information is unavailable" does not hold for this
  release.** The official likelihood is used. The tiers without it (§3) quantify what an analysis
  lacking it would have obtained.

## 1. The frozen, pre-registered result (amendment v1.2; reported first)

`results/experimental/official_207d/score.json` was written by `scripts/score_official.py`, run
once at 2026-12-19T17:22:02Z with the freeze record verified. Commit 409335b holds it unedited.

| Test | Statistic | k̂ | Â (bound 3%) / unconstrained | Global p (S1, 2000 toys) | S2 / S3 | Verdict |
|---|---|---|---|---|---|---|
| Appendix B (1.50–1.69%, k 5–25) | T = 4.23 | 14.8 | 3.0% (bound) / 4.07% | **0.576** | 0.551 / 0.564 | **INCONCLUSIVE** |
| Original (1–2%, k 5–30) | T30 = 4.23 | 14.8 | 3.0% (bound) / 4.07% | **0.642** | 0.626 / 0.627 | **INCONCLUSIVE** |

* **Null fit.** χ² = 177.5 for 156 bins and 15 parameters.
* **Detection.** None: global p is far above the 0.00135 threshold.
* **Exclusion.** Blocked by the pre-registered power gate: the median expected UL95 is 5.4–8.6%.
* **Profile intervals.** 95% CI at k̂: [0.34%, 7.8%]. UL95 at k̂: 7.2%.
* **Robustness.** All six registered variants give T = 3.4–4.2, with k̂ = 14.8 throughout except 19.1 for the
  neutrino-energy convention. The variants are: inverted ordering, NuFit-LBL pulls, E = E_ν, C_sys × 2,
  bin-to-bin × 2, and A_max = 2%.
* **Calibration.** S1, S2 and S3 are mutually consistent.

The p-values are above 0.5, so the one-sided Z is negative. **No excess is present**: the observed
statistic lies below the null median.

## 2. Hypotheses

The equation is δ(E) = A cos(k ln(E/E₀) + φ). It multiplies the reactor flux in E_ν before the
response, and the primary convention is E = E_ν − 0.782 MeV. E₀ only shifts φ, and φ is always
profiled. The regions below are the published ones, each scanned completely. **No k or φ found here
is called predicted.**

| Region | A | k | Source |
|---|---|---|---|
| H0 | 0 | – | standard three-flavour oscillation |
| H_orig | 1–2% | 5–30 (core 5–20) | first release, Zenodo 17665280 (k ≲ 20–30) |
| H_B | 1.50–1.69% | 5–25 | Nov 25 revision, Appendix B Eq. 61 |
| H_B_curve | A_g(k) of Table B.1 | 5–25 | Nov 25 revision, Table B.1 (strictest reading) |
| H_free | A ≥ 0 unrestricted | 5–25, 5–30 | – |
| H_free broad | A ≥ 0 unrestricted | 5–60 | detectability envelope k ≲ 30–60 (Eqs. 19–20); evaluated separately |

## 3. Method

**Statistic.** The generalised-least-squares likelihood ratio is the **optimally weighted matched filter**:

* with W = V⁻¹, q(k) = bᵀM⁻¹b, where b = Tᵀ W r⊥ and M = TᵀWT − (JᵀWT)ᵀH⁻¹(JᵀWT);
* T is the ghost template after the full response;
* J is the Jacobian of the 15 standard parameters (oscillation, matter density, detection efficiency, nine background
  rates);
* the profile in (c, s) = (A cos φ, −A sin φ) is exact.

The region fits maximise q over k and over the allowed A annulus, with φ free.

**Nuisance handling.** "Profiled" fits all 15 parameters. "Fixed" holds them at the null best fit.

**Covariance tiers.** The tiers differ only in V:

| Tier | V = CNP statistical + … |
|---|---|
| `stat` | nothing (statistical only) |
| `stat_b2b` | background bin-to-bin prescription |
| `diag_sys` | diag(C_sys) + bin-to-bin (correlations discarded) |
| `gp_sys` | a **substitute** reactor fine-structure covariance (1%, 0.15 MeV; the v1 *assumption*) + bin-to-bin |
| `official` | C_sys + bin-to-bin = the collaboration's χ², identical to the frozen engine |

**Look-elsewhere.** It is handled by **100,000 null pseudo-experiments**:

* ensemble: the global-observable ensemble of v1.2 S1, built at the observed official null fit;
* engine: the linearised engine `juno_wct.explore.FastNull`;
* per-tier ensembles: 10,000 toys each, generated with the tier's own covariance and separately with the
  official covariance.

**Fast-engine validation.** The fast engine was checked against the full Gauss–Newton engine on 800
paired toys (`validation.json`):

* correlation 0.996–0.997 for every k ≤ 30 statistic (0.957 for the k ≤ 60 scan);
* mean offset ≤ 0.03;
* null quantiles agree within 0.1.

The full engine's own 800-toy global p values match the fast 100,000-toy values in every region
(for example 0.663 vs 0.656 for k 5–30, and 0.177 vs 0.178 for k 5–60). The fast frozen-statistic
p values (0.557, 0.628) match the frozen scorer's (0.576, 0.642). No observed statistic is in the
tail (all p > 0.1), so the hybrid full-engine tail refit (`explore_official.py refit`) was not needed.

## 4. Results (official χ², nuisances profiled, unless stated)

| Hypothesis | Δχ² vs standard | k̂ | Â | φ̂ | local p | global p (100k toys) | global Z |
|---|---|---|---|---|---|---|---|
| H_B (1.50–1.69%) | 2.99 | 14.8 | 1.69% (edge) | 1.37 | 0.110 (toys) | **0.544** | −0.11 |
| H_B_curve (Table B.1) | 2.82 | 14.8 | 1.56% | 1.37 | 0.110 (toys) | **0.557** | −0.14 |
| H_orig (1–2%) | 3.37 | 14.8 | 2.00% (edge) | 1.37 | 0.110 (toys) | **0.613** | −0.29 |
| H_orig core (k ≤ 20) | 3.37 | 14.8 | 2.00% | 1.37 | – | 0.459 | +0.10 |
| H_free, k 5–25 | 4.54 | 14.8 | 4.07% | 1.37 | 0.103 (χ²₂), 1.26σ | **0.581** | −0.20 |
| H_free, k 5–30 | 4.54 | 14.8 | 4.07% | 1.37 | 0.108 (toys), 1.26σ | **0.656** | −0.40 |
| H_free broad, k 5–60 | 9.98 | 44.3 | 8.13% | 3.53 | 0.0068 (χ²₂) / 0.0078 (toys), 2.47σ | **0.178** | **+0.92** |

Notes on the table:

* **Amplitude intervals** (profile likelihood, at k̂ = 14.8):
  * 68% interval: [2.2%, 6.0%];
  * 95% interval: [0.33%, 7.8%];
  * Fisher σ_A = 1.9%.
  * At the broad-scan k̂ = 44.3: 95% interval [3.1%, 13.2%].
  * Injection studies (v1.2) show that Â is biased high by a factor of 1.3–3.7 at this exposure and that 68%
    intervals under-cover. Â is a noise-dominated fit value, not an estimate of a true modulation.
* **UL95(k)** (Δχ² = 2.71, phase profiled), compared with the expected median from 5000 null toys:

  | k range | Observed UL95 | Expected median UL95 |
  |---|---|---|
  | 5–30 | 4.2–7.2% | 5.3–8.6% |
  | 30–60 | 5.2–13.2% | 6.0–10.1% |

  P(UL95 < 2%) = 0 at every k. The data cannot reach the predicted amplitude anywhere.
* **Compatibility with the restricted hypotheses** (toys injected at each hypothesis' best fit, 5000 per
  test; t = Δχ²(unrestricted) − Δχ²(hypothesis)):

  | Hypothesis | t | p |
  |---|---|---|
  | H_B | 1.55 | **0.67** |
  | H_B_curve | 1.72 | **0.65** |
  | H_orig | 1.17 | **0.76** |

  The data are fully compatible with the published amplitudes, as they are with A = 0.

### 4.1 Tiers and nuisance profiling (missing correlations)

The H_free k 5–30 and broad k 5–60 values are Δχ² (k̂, Â).

| Tier | χ²_null | H_B | H_free k 5–30 | H_free broad k 5–60 | Global p, k 5–30 (self-consistent / official-generated) | Global p, k 5–60 |
|---|---|---|---|---|---|---|
| stat | 180.2 | 3.06 | 4.63 (14.8, 4.06%) | 10.00 (44.3, 8.0%) | 0.644 / 0.716 | 0.174 / 0.236 |
| stat_b2b | 177.8 | 3.04 | 4.62 (14.8, 4.07%) | 10.10 (44.3, 8.1%) | 0.659 / 0.722 | 0.176 / 0.222 |
| diag_sys | 173.6 | 2.93 | 4.40 (14.8, 4.00%) | 9.96 (44.3, 8.1%) | 0.688 / 0.723 | 0.187 / 0.214 |
| gp_sys (assumed) | 177.5 | 2.96 | 4.50 (14.8, 4.09%) | 10.01 (44.3, 8.1%) | 0.670 / 0.712 | 0.182 / 0.224 |
| **official** | **177.5** | **2.99** | **4.54 (14.8, 4.07%)** | **9.98 (44.3, 8.1%)** | **0.656** | **0.178** |
| official, nuisances fixed | 177.5 | 2.84 | 4.05 (14.8, 3.74%) | 9.87 (44.2, 8.0%) | 0.697 | 0.149 |

* **The observed result does not depend on the covariance treatment.** k̂ is identical in every tier and
  Δχ² changes by ≤ 0.15.
* **What missing correlations do change is the stated precision.** Without C_sys correlations:
  * σ_A is underestimated by up to 14% (stat/official σ_A ratio 0.86–0.99 for k ≤ 30);
  * UL95 is too tight by up to 22% (ratio 0.78–1.00).
* **Calibration under the wrong covariance.** Toys generated with the official covariance but analysed with a reduced
  tier give global p values 0.03–0.08 higher than the tier's self-consistent ensemble.
* **Fixing the nuisances** changes q by ≤ 0.5 for k 5–30, because profiling absorbs little there:

  | Region | Fraction of information retained after profiling |
  |---|---|
  | k = 5 | 0.56 |
  | k = 7.5–10 | 0.87–0.89 |
  | k ≥ 12.5 (to k = 30) | ≥ 0.95 |
  | k = 50–60 | 0.87–0.90 |

* **Energy convention.** With E = E_ν instead of E_ν − 0.782 MeV: H_free k 5–30 gives Δχ² 4.43 at k 19.1,
  A 4.09%; H_B gives 2.91.

### 4.2 Response, smearing and background dilution

These factors are the rms fractional amplitude after the JUNO response, signal-weighted
(`smearing_dilution`):

* **Fraction of the intrinsic modulation that survives smearing and binning:** 0.995 at k = 5, 0.96 at
  k = 15, 0.89 at k = 25, 0.84 at k = 30, 0.69 at k = 45 and 0.53 at k = 60. This agrees with the paper's
  statement that half the amplitude survives at k_ℓ ≈ 30–60.
* **After dilution by backgrounds** (signal fraction 86.5%): 0.89, 0.86, 0.80, 0.76, 0.63 and 0.49 at the
  same k values.

### 4.3 The earlier unverified exploratory claim

The claim to check was k = 12.50, A = 5.04%, Δχ² = 6.10, local 1.67σ, global 0.69σ.
**It is not reproduced. It is rejected as a description of this dataset.**

* **Official likelihood, every tier.** At k = 12.5 the unrestricted fit gives Δχ² = 1.88 with
  A = 2.6%. The best fit in k 5–30 is k = 14.8, A = 4.07%, Δχ² = 4.54 (local 1.26σ, global p 0.66).
* **The simplest PDF-only residual fits.** Fig. 3 counts minus the plotted best fit, with no smearing
  and no nuisances, using two energy variables × two templates × two weightings (all eight variants
  reported in `observed.json`). They give Δχ² 3.9–5.2 at k 13.3–18.4 and A 3.1–3.9%.
* **None of the 18 configurations** (5 tiers × 2 nuisance treatments, plus 8 simplified variants) gives
  Δχ² ≥ 5.3 for k ≤ 30, or k̂ = 12.5.

The claim was not used for any choice made here. It was compared only after all fits had run.

## 5. Interpretation

* **Support?** No.
  * No restricted or unrestricted ghost-mode hypothesis improves the fit significantly: global p is 0.46–0.66
    for every published region.
  * The largest local excess in the published k range is 1.26σ, at an unrestricted A of 4.1%. That is
    2–4× the predicted amplitude, and it is consistent with noise.
* **Constrain or exclude?** No.
  * The 95% upper limits (4.2–7.2% for k 5–30) are 2.5–4.5× above the predicted 1.50–1.69%.
  * The predicted amplitudes are compatible with the data (p = 0.65–0.76).
  * The pre-registered power gate fails, so this dataset cannot exclude the band whatever was observed.
  * Insufficient statistical power is not evidence against WCT.
* **The broad k 5–60 scan.** Its best point (k = 44.3, A = 8.1%, local 2.47σ, global 0.92σ) lies
  outside every published amplitude range, and k = 44.3 is outside the original k ≲ 20–30. It is a
  look-elsewhere fluctuation of a scan over 55 units of k, not evidence for the prediction. An unrestricted
  residual fit is not confirmation of the original prediction.
* **Scope.**
  * The released flux is constrained by TAO and Daya Bay. A modulation common to TAO and JUNO would be largely
    absorbed by it (proxy: 0.2–14% of the information kept for k = 5–25), so this dataset does not test that
    case.
  * The result is retrospective: the release predates the freeze.
  * Prospective validation remains pending ([PROSPECTIVE_PREDICTION.md](PROSPECTIVE_PREDICTION.md)).

**Answer.** The expanded JUNO dataset is **statistically inconclusive** for the original WCT
ghost-mode prediction. It neither supports, constrains nor excludes it. The pre-registered global
significance is p = 0.58 (Appendix B test) and p = 0.64 (original test), with no excess over the
null median. Among the exploratory fits, the largest excess anywhere in k 5–60 has a global
significance of 0.92σ (p = 0.18).

## 6. Limitations

1. **Covariance and reactor model.**
   * C_sys has rank ~37.
   * The released reactor flux is a model conditional on TAO and Daya Bay, so the test is relative to it (§5).
   * The note's bin-to-bin prescription is used as released.
   * The collaboration's own fitter was not run. The independent reimplementation reproduces the released
     prediction to 5×10⁻⁵ of the largest bin. The null-fit χ² is 177.5 linearised and 178.05 with V
     re-evaluated. The release's `reference_fit.json` (an IO fit) quotes 178.04; that is a comparable
     scale, not a like-for-like check.
2. **The statistic is linearised in (c, s) around the null fit with V frozen.** The non-linear check at k̂
   (score.json) gives χ²_full 174.27 vs 178.05: a 3.8 reduction with nuisances fixed, compared with the
   linear 3.90.
3. **Fast-engine p values are linearised.** They agree with the full engine (800 toys) to within the toy
   statistical error, but they are not a replacement for a 100,000-toy full-engine run.
4. **Fig. 3 extraction precision.** Background curves deviate by up to 1.6 events in the last wide bin
   (path simplification). No fit uses the extracted curves.
5. **One dataset, retrospective.** The k grid and regions are the published ones, but the decision to run
   these exploratory fits was taken after unblinding.
6. **Exploratory timing.** The exploratory code was written while the frozen scorer's calibration toys were
   still running. The scorer had already read the counts, but no fit result had been viewed. The full
   timeline is in the record.
