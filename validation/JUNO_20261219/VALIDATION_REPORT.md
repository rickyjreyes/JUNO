# Validation report — WCT ghost-mode prediction vs JUNO (2026-12-19)

> **Update (2026-12-19, after unblinding).** The official JUNO 207.2-day spectrum has been scored
> with the frozen amendment v1.2 test: both tests are **INCONCLUSIVE** (global p = 0.576 and 0.642).
> The exploratory post-unblinding analysis is in §12. Sections 1–11 are kept as written at each stage,
> to preserve the chronology; their "not tested" and "open" statements describe the state before
> unblinding.

**Protocol:** JUNO-WCT-GHOST-MODE-v1 (frozen; `protocols/FREEZE_RECORD.json`)
**Historical prediction:** Zenodo 10.5281/zenodo.17715872 (SHA-256 `dc37dd22…e09e6c5`, verified),
first release Zenodo 10.5281/zenodo.17665280 (SHA-256 `07ae984d…f2f4`).
**Machine-readable results:** `results/summary.json`, `results/paper_audit.json`,
`results/synthetic/*.json`, `results/experimental/score_status.json`.

> **Data-kind discipline.** Everything under `results/synthetic/` is a simulation
> (`"data_kind": "synthetic"`). No experimental JUNO spectrum was available, so **no
> experimental observation appears anywhere in this report**.

---

## 1. Verdict

There are three separate questions. Each has its own answer.

| | Verdict | Basis |
|---|---|---|
| **Detector compatibility** (paper's claim) | **Partly correct, with errors.** The resolution-damping law (Eq. 14) is verified numerically to 0.33%. The detectability tables are wrong at 1.2–4.0 MeV, and the stated detectability crossover (1.1 MeV) is really 4.89 MeV. Resolution compatibility is not statistical detectability. | §3, `results/paper_audit.json`, `crosscheck.json` |
| **Empirical support** from JUNO data | **NOT TESTED.** Official JUNO spectra, response, covariance and likelihood were unobtainable here (arXiv, HEPData and Nature are outside the network allowlist; no official release is on Zenodo or GitHub). No local or global significance, amplitude, frequency or phase *measurement* exists. Nothing was substituted. | §4, `PROVENANCE.md`, `score_status.json` |
| ↳ Could the published first release (59.1 d) have tested the band? | **No.** Median expected UL95 on A_g is 7.9–10.9% (toys; 4.7–6.9% Asimov) versus the band's 1.50–1.69%. | §6 |
| **Prospective validation** | **Pending, and weak by construction.** A one-shot test is frozen for post-freeze releases. Under the design-rate assumptions JUNO is not expected to reach the protocol's power gate within 6 years, and a true band-amplitude signal would not reach global 3σ. | §7, `docs/PROSPECTIVE_PREDICTION.md` |

**No support for the published WCT parameter region has been established, and none has been
refuted.** The decisive empirical inputs are missing. Even with them, the existing JUNO
exposure is roughly 5× short of the sensitivity the band requires.

## 2. Requirements → outcome

| # | Requirement | Outcome |
|---|---|---|
| 1 | Commit the paper and verify SHA-256 | Done. The supplied SHA-256 matches the Zenodo copy (MD5 also matches the Zenodo API). The Nov 20 first release is archived as well. CI verifies both. |
| 2 | Audit repository, equations, engine, tests, protocol | Done (§3, §5). The previous engine had no amplitude CI, no oscillation profiling, an SLSQP boundary that could fail, and an undefined k for null residuals. All are fixed and tested. |
| 3 | Acquire official JUNO data with provenance | **Blocked** (§4). The exact missing inputs and the sources tried are recorded. |
| 4 | Reproduce the three-flavour baseline | Done on synthetic JUNO-like inputs (§5.1). Comparison against an official spectrum benchmark is blocked. |
| 5 | Test the published prediction (n = 3, 1–2%, k ≲ 20–30, App. B 1.50–1.69%, k = 5–25, E0 = 1 MeV) | Encoded unchanged in the frozen protocol and scorer. Scoring is blocked by #3. n = 3 has no numerical role (§3). |
| 6 | Detector convolution, correlated systematics, profiling, CIs, look-elsewhere | Done (§5). |
| 7 | Injection–recovery, nulls, independent cross-checks | Done (§5.2–5.4). |
| 8 | Freeze protocol before scoring | Done. No experimental data were scored before or after the freeze. |
| 9 | Do the observed residuals support the region? | **Cannot be answered** without official data. The power analysis shows the available release could not discriminate. |
| 10 | Prospective prediction | Registered (§7). |
| 11 | Figures, machine-readable results, reproducibility, report | Done (`figures/`, `results/`, `REPRODUCE.md`, `run_all.sh`, this report). |
| 12 | Tests, hosted CI, PR | See the PR. |

## 3. Source audit (analytic; `docs/ERRATUM.md`)

* **Checksum:** verified (`dc37dd22…`). The PDF is preserved unchanged.
* **Version history:** the DOI given as "original" (17715872) is the **Nov 25 revision**. The
  Nov 20 release (17665280) contains the main-text claims (1–2%, k ≲ 20–30) but **no Appendix B**.
  Both versions post-date JUNO's first oscillation result (arXiv:2511.14593, 2025-11-18).
* **Tables 2–3:** 7 "Yes" flags at 1.2–4.0 MeV violate the paper's own Eq. 28. The crossover for
  A_g = 1.6%, k = 20, β = 1.5% is **4.890 MeV**, not ≈ 1.1 MeV.
* **Table 3:** σ_ℓ and k_max rows at 0.5, 0.7, 0.8, 0.9, 1.2, 2.5, 11 and 12 MeV are
  inconsistent with Eq. 1. Table 1 reproduces exactly. Table B.1 reproduces except a last-digit
  difference at k = 25.
* **Appendix B:** equates a 1.5σ Δm²₂₁ solar–reactor *tension* with a 1.5% *spectral amplitude*.
  This identification is unsupported. The band is still tested as published.
* **Eq. 24–28:** a bias-envelope inequality with no exposure or statistics. It is not a
  significance criterion.
* **§5:** a constant Δm² shift is degenerate with the fitted oscillation parameter.
* **n = 3:** no equation maps it to k, A or φ.
* **Eq. 14:** **verified.** Full Gaussian-response folding reproduces the damping within 0.33%
  (k = 5–30, E = 2–8 MeV).

## 4. Experimental data acquisition — blocker

| Source | Result |
|---|---|
| arxiv.org (2511.14593, 2609.37895, 2610.23331 ancillary files) | unreachable: not in the network allowlist |
| hepdata.net | unreachable: not in the network allowlist |
| nature.com (s41586-026-10538-z source data) | unreachable: not in the network allowlist |
| zenodo.org | reachable. JUNO talks and posters only; no numerical spectrum, response or covariance |
| github.com | reachable. No official JUNO data release |

One official secondary source was consulted and hashed: the JUNO NuPhys-2026 talk (Zenodo 19764302,
SHA-256 `f1c10053…`). It gives the dataset (59.1 days, 2025-08-30 to 11-02), sin²θ₁₂ = 0.3092 ±
0.0087, Δm²₂₁ = (7.50 ± 0.12)×10⁻⁵ eV² and a resolution of 3.4% at 1.022 MeV. These values only set
the truth of the synthetic simulations. **No figure was digitised.** The scorer
(`scripts/score_experimental.py`) refuses any input without a hashed official manifest and refuses
digitised or synthetic values. It records `BLOCKED_NO_OFFICIAL_DATA`.

## 5. Statistical engine (synthetic validation)

**Forward model** (`juno_wct/forward.py`):

* Huber–Mueller reactor flux and Strumia–Vissani IBD cross section.
* Nine reactor cores, including Daya Bay at 215 km.
* Three-flavour P_ee with constant-density matter.
* Ghost term multiplying the true-energy signal.
* 10 keV true cells with 3-point Gauss–Legendre quadrature.
* Gaussian response with non-linearity, folded by exact erf bin integration into 50 keV bins
  (0.8–12 MeV).
* Four background components.

**Likelihood** (`juno_wct/fit.py`): Baker–Cousins Poisson deviance with unit-Gaussian penalties and
72 profiled nuisances:

* sin²θ₁₂ and Δm²₂₁ (free);
* Δm²₃₁ and sin²θ₁₃ (constrained);
* normalisation, energy scale, non-linearity slope and resolution;
* 4 background rates;
* **60 correlated reactor fine-structure modes** (1%, 0.15 MeV correlation length).

**Second engine:** a Gaussian-covariance engine (`analysis.py`) for official folded spectra plus
covariance.

### 5.1 Baseline (no WCT term)

* **Closure:** an Asimov fit from a displaced start recovers all oscillation parameters to < 10⁻⁸
  relative.
* **59.1-day synthetic precision:**

  | Parameter | Fisher | Toys (200) | JUNO published |
  |---|---|---|---|
  | σ(sin²θ₁₂) | 0.0060 | 0.0049 | 0.0087 |
  | σ(Δm²₂₁) | 0.81×10⁻⁶ eV² | 0.74×10⁻⁶ eV² | 1.2×10⁻⁶ eV² |

  The synthetic model is about 1.5× more optimistic than the real analysis. The sensitivity
  conclusions below are therefore conservative in the direction of "even less sensitive".
* **Two P_ee implementations:** closed-form vacuum vs numerical Hamiltonian diagonalisation agree to
  9.5×10⁻¹⁵. The matter effect reaches up to 3.9% (relative) near oscillation minima.

### 5.2 Null calibration and look-elsewhere correction

| Exposure | Toys | Failed | Converged | T(95%) | T(99%) | T(3σ-equiv.) | q at fixed k = 15 |
|---|---|---|---|---|---|---|---|
| 59.1 d | 2000 | 0 | 99.2% | 5.76 | 6.89 | 8.15 (empirical, ≈ 3 toys) | mean 1.67; 0.4% > 5.99 (A ≤ 3% bound active in 99.85% of toys) |
| 6 yr | 600 | 0 | 98.7% | 10.71 | 14.32 | ≈ 17.9 (Gross–Vitells anchored at T95; check: p(T99) = 0.008) | mean 1.97; 4.7% > 5.99 (χ²₂: 2.0, 5%) |

* **Split-half false-positive rate** (calibrate on one half, test on the other): 0.048 at α = 0.05
  and 0.015 at α = 0.01 (59.1 d); 0.050 and 0.010 (6 yr). **The global p-value is calibrated.**
* **Trials:** the look-elsewhere effect over 201 k values and a free phase is large. At 6 yr a
  local χ²₂ value of 5.99 (p = 0.05) corresponds to a global p of 0.41.

### 5.3 Injection–recovery (6 yr; A ∈ {0, 1, 1.5, 1.69, 2, 3}%, k ∈ {5, 10, 15, 20, 25}, random φ; 20 toys per point; 600 toys, 0 failures)

* **Amplitude:** unbiased within errors for A ≥ 1.5% at k ≥ 10, for example at k = 15:
  1.48 ± 0.47% for 1.50% and 1.57 ± 0.59% for 1.69%. At A = 0 the profiled amplitude is biased
  upward (0.7–1.4%, Rayleigh effect of the free phase). The low end k = 5 is weakly identified,
  being degenerate with smooth spectral nuisances.
* **Phase:** RMS error 0.3–0.8 rad for A ≥ 1.5% at k ≥ 10.
* **Frequency:** k̂ within ±1 of the truth in 45–85% of toys at A = 1.5–1.69% (k ≥ 10),
  rising to 85–95% at A = 3%.
* **Coverage** at fixed true k, averaged over A > 0:
  * 68% interval: **0.67**;
  * 95% interval: **0.98**;
  * one-sided UL95: **0.985** (all A).

  At A = 0 the two-sided interval under-covers (0.70–0.85), the expected boundary effect.
  Feldman–Cousins ordering is recommended for a future near-boundary interval.

### 5.4 Independent numerical cross-checks

| Check | Result |
|---|---|
| Poisson engine vs Gaussian-covariance engine (6 yr Asimov, A = 1.5%, k = 12, φ = 1) | Δχ²: 10.23117 vs 10.23122; A: 1.4998% vs 1.4999%; φ: 0.996 vs 1.000 |
| Linearised profile vs fully non-linear refit (10 noisy 59.1 d toys) | max \|Δq\| = 0.018 |
| Eq. 14 vs folded response | max relative deviation 0.33% |
| True-cell convergence (10 keV vs 2.5 keV) | spectrum 0.06%; ghost template at k = 25: 0.06% of peak |
| Response normalisation and moments | column sums = 1 (interior); mean and σ reproduce the model (tests) |

## 6. Sensitivity (synthetic; why the 59.1-day release cannot decide)

Median expected one-sided 95% upper limit on the intrinsic amplitude A_g under A = 0
(`power_toys.json`, 60 toys per exposure; `power.json`, Asimov):

| Exposure | Toys median, k = 5 / 10 / 15 / 20 / 25 | P(UL < 1.50%) | Asimov (optimistic) |
|---|---|---|---|
| 59.1 d | 10.9 / 8.5 / 7.9 / 8.1 / 9.1% | 0 | 4.7–6.9% |
| 1 yr | 5.6 / 3.7 / 3.5 / 3.5 / 3.9% | 0 | 2.0–3.4% |
| 3 yr | 3.6 / 2.3 / 2.2 / 2.1 / 2.3% | ≤ 0.03 | 1.2–2.4% |
| 6 yr | 3.2 / 1.6 / 1.6 / 1.6 / 1.6% | 0 / 0.23 / 0.33 / 0.38 / 0.35 | 0.96–2.0% |

The 6-year Asimov limits vary with systematics: 0.78–1.84% with no reactor fine structure, and
1.23–2.46% with 2%. Using neutrino rather than deposited energy weakens high-k sensitivity
(UL up to 3.3%).

**Significance ≠ amplitude.** A 1.5% intrinsic amplitude produces, at 6 yr, a median global
statistic T ≈ 9–11. For T = 9–11 that is 2.3–2.6σ local (χ²₂) and 1.1–1.8σ global (empirical 6-yr null distribution).
The paper's Appendix B instead treated "1.5σ" as "1.5%".

## 7. Prospective prediction (frozen)

See `docs/PROSPECTIVE_PREDICTION.md`. In brief:

* **Rules fixed in advance:** one-shot scoring of the first post-freeze official release, with a
  toy-based power gate and PASS / FAIL / PARTIAL / INCONCLUSIVE rules.
* **Registered expectations:**
  * no JUNO release within ~6 design years is expected to be powered to *exclude* the band. This is a
    conditional forecast from simulated inputs, not an experimental limitation (amendment v1.1, A6).
    Under v1.1, low exclusion power never blocks the signal search or a PASS;
  * the band predicts **no** detection in those releases;
  * a detection with an amplitude interval entirely above 1.69% would contradict the band.
* **Previously released data** (59.1-day first result, 2026-09 release) can only ever be
  **retrospective**.

## 8. Limitations

1. **No experimental data were analysed.** All empirical questions remain open.
2. **Synthetic inputs not re-verified this session:** reactor flux coefficients, core list,
   background shapes and rates, and the IBD cross section are literature/design values entered here.
   They affect only the synthetic forecasts. The official analysis would replace them.
3. **Reactor fine structure** is modelled as a stationary Gaussian process (1%, 0.15 MeV). Real
   fine structure is non-stationary. JUNO-TAO data would change the forecasts.
4. **Toy statistics:** the 3σ-equivalent global thresholds rest on ≈ 3 tail toys (59.1 d) or an
   anchored extrapolation (6 yr). Interval coverage uses 20 toys per point (±0.1 at 68%).
   **Correction (amendment v1.1, §10):** with independent toy sets at 207.2 d, the anchored
   Gross–Vitells extrapolation overstates tail p-values by 2.5–5×. The 6-year "3σ threshold ≈ 18"
   quoted above is therefore probably too high, i.e. conservative. Decisions use empirical toys only
   (adaptive 20,000).
5. **Linearisation:** the scan linearises nuisances around the null fit. Its accuracy is verified
   (|Δq| ≤ 0.018 against full refits) but it is not exact.
6. **Covariance path:** the covariance engine assumes Gaussian statistics. For sparse official
   spectra the Poisson engine with official components should be used.
7. **The historical prediction is under-specified:** no phase, a k range rather than a value, and
   an ambiguous energy variable. This limits how sharply any dataset can test it.

## 9. Reproducibility

`REPRODUCE.md`; `./run_all.sh` (≈ 45 min on 4 cores). All seeds are derived from protocol seed
20261219. CI: `.github/workflows/tests.yml` verifies the checksums, runs the audit and runs the full
pytest suite.

## 10. Addendum: independent audit and amendment v1.1 (2026-12-19, before unblinding)

Details: [docs/AMENDMENT_v1.1.md](../../docs/AMENDMENT_v1.1.md) and
[docs/INPUT_VERIFICATION.md](../../docs/INPUT_VERIFICATION.md). Results are in
`results/synthetic/amendment_v1.1/`, figures 7–10. All numbers are synthetic or model inputs. **No
experimental residual has been inspected.**

| Audit item | Outcome |
|---|---|
| 1. Input verification | No official source reachable; every input labelled SYNTHETIC/SECONDARY. v1 discrepancies: reactor bump (−6% at 4.5–5.5 MeV; spurious T = 6.1 on JUNO's noise-free prediction), signal rate +36%, background ×0.53, no nominal non-linearity. |
| 2. 207.2-day dataset | arXiv:2609.37895 unreachable (both versions). A third-party vector extraction of Fig. 3a (Newtrinos.jl, MIT) is vendored: 8,294 integer counts. J207 configuration built from its model inputs; provisional scorer frozen, **not run**. |
| 3. Supplementary data / repositories | arXiv ancillary files, HEPData, INSPIRE, global-nu.org unreachable; Zenodo has none; GitHub: one numerical repository (above) plus secondary restatements. |
| 4. Eligibility split | Detection never gated by power; exclusion gated. 207.2-day power: median UL95 5.4–8.8%, P(UL < 1.5%) = 0, so the gate fails and no exclusion is possible from that dataset. |
| 5. Forecast dependence | 6-yr Asimov UL95 (k 10–30): 0.96–1.01% (v1 design) vs 1.13–1.42% (JUNO-like); fine-structure amplitude moves it by ±25–30%. Labelled conditional. |
| 6. Absorption | Retained information at 207.2 d: 0.42 (k = 5), 0.77–0.81 (k = 7.5–10), ≥ 0.94 (k ≥ 15); ≤ 0.14 for k ≤ 3. At 6 yr the fine-structure modes absorb 20–45%. Asimov Â = A. With noise, a 1–2% injection exceeds the null T95 in 3–15% of toys; Â is biased upward; 68% intervals under-cover (0.47–0.93). |
| 7. Original 1–2% prediction | Own test: T30 over k = 5–30, null 95% = 7.77; exclusion separately for k = 5–20 and 5–30; Appendix B reported as a conditional calibration. |
| 8. Independent calibration | Two disjoint 2000-toy sets: α = 5% → 5.2% / 4.85%; α = 1% → 1.3% / 0.9%; two-sample KS p = 0.29. Gross–Vitells is not calibrated (overstates p 2.5–5×) and is used for no decision. Scoring uses S1 with S2 validation and adaptive extension to 20,000 toys. |

## 11. Addendum: official release and amendment v1.2 (2026-12-19, before unblinding)

Details: [docs/AMENDMENT_v1.2.md](../../docs/AMENDMENT_v1.2.md). Results are in
`results/synthetic/amendment_v1.2/`, figures 11–14. All numbers come from synthetic toys or Asimov
spectra built from the official prediction. **No observed count of the official release has been
read.**

| Audit item | Outcome with the official release |
|---|---|
| 1. Input verification | The independent reimplementation reproduces the released prediction (signal 5×10⁻⁵, backgrounds 10⁻⁸, bin-to-bin 138.928/138.93). J207 inputs agree with the official ones (bins identical, signal 0.5%, backgrounds 1–6%, response mean ≤ 0.17% with neutron recoil). v1 inputs do not (signal +36%, background ×0.53, two distant cores missing). |
| 2. 207.2-day dataset, v2 revision | arXiv:2609.37895v2 ancillary release obtained (SHA-256 c66f2f47…d9a9). It is the primary input; the provisional J207 scorer is retired. |
| 3. Supplementary data / repositories | Official CSV tables, covariance, response, note and `config.yaml` used. global-nu.org: preliminary global-fit summary, "no data files are distributed yet". HEPData: no JUNO record. |
| 4. Eligibility split | Power gate fails: median expected UL95 5.4–8.6%, P(UL95 < 1%) = 0. Only exclusion is blocked; the signal search runs and a detection would count. |
| 5. Forecasts | 207.2 d: toy median 5.4–8.6% vs Gaussian 3.1–4.8%. 6 yr Gaussian forecast: 1.0–1.15% (k ≥ 10), 1.6–2.2% (k = 5), across four covariance-scaling assumptions. Conditional; not limitations. |
| 6. Absorption | Official χ², all nuisances profiled: retention 0.46 (k = 5, worst phase 0.28), 0.81–0.84 (k = 7.5–10), ≥ 0.94 (k ≥ 15). The TAO + Daya Bay-constrained flux could absorb a TAO-common modulation (proxy, 19 segments: 0.2–26%), which defines the test's scope. |
| 7. Original 1–2% prediction | Own test (T30, k 5–30, band 1–2%). Injection: detection power 0.01–0.12, Â biased high ×1.3–3.7, 95% coverage 0.88–0.97. |
| 8. Independent calibration | Thresholds from S1 applied to S2 (independent seeds) and S3 (different ensemble). At 5%: 0.059 / 0.052; at 1%: 0.0125 / 0.0115; KS p 0.20–0.72. A 3σ claim needs the registered 20,000-toy extension. |

The empirical verdict remains **open** until the official 207.2-day spectrum has been scored with
`scripts/score_official.py`, under the scope statement of amendment v1.2.

This report does not prove WCT, and does not disprove it.

## 12. Addendum: official spectrum scored (frozen v1.2) and exploratory analysis (v1.3, post-unblinding)

Details: [docs/AMENDMENT_v1.3_EXPLORATORY.md](../../docs/AMENDMENT_v1.3_EXPLORATORY.md). Figures 15–18.

**Frozen, pre-registered result** (`results/experimental/official_207d/score.json`, run once, committed unedited)

| Test | T | k̂ | Global p (S1 / S2 / S3) | Verdict |
|---|---|---|---|---|
| Appendix B (1.50–1.69%, k 5–25) | 4.23 | 14.8 | 0.576 / 0.551 / 0.564 | INCONCLUSIVE |
| Original (1–2%, k 5–30) | 4.23 | 14.8 | 0.642 / 0.626 / 0.627 | INCONCLUSIVE |

* No detection.
* Exclusion is blocked by the power gate: the expected UL95 is 5.4–8.6%.
* Robustness variants give T = 3.4–4.2.

**Experimental data**

* The arXiv v2 PDF is committed (CC BY 4.0, SHA-256 `92c9621f…9745`).
* Its Fig. 3 vector extraction is identical to the official release in all 156 bin edges and counts.
* All fits use the official release through the JUNO response matrix.

**Exploratory results** (official χ², nuisances profiled; global p from 100,000 null toys, validated
against 800 full-engine toys; not predictions)

| Hypothesis | Δχ² vs standard | k̂, Â | Global p |
|---|---|---|---|
| H_B 1.50–1.69% | 2.99 | 14.8, 1.69% | 0.54 |
| Table B.1 curve | 2.82 | 14.8, 1.56% | 0.56 |
| Original 1–2% | 3.37 | 14.8, 2.00% | 0.61 |
| Unrestricted, k 5–30 | 4.54 | 14.8, 4.07% (95% CI 0.3–7.8%) | 0.66 (local 1.26σ) |
| Unrestricted, k 5–60 (broad, separate) | 9.98 | 44.3, 8.1% | 0.18 (0.92σ; local 2.47σ) |

* **Covariance tiers.** The same fits under statistical-only, bin-to-bin, diagonal-systematics and substitute-systematics
  covariances give k̂ identical and Δχ² within 0.15. Missing C_sys correlations underestimate σ_A by up to
  14% and make UL95 up to 22% too tight.
* **Nuisance profiling.** Fixing the nuisances changes Δχ² by ≤ 0.5. Profiling keeps 56% of the information at
  k = 5 and ≥ 95% for k = 12.5–30.
* **Response.** The modulation surviving the response is 0.99 (k = 5) to 0.84 (k = 30); with background
  dilution it is 0.89–0.76.
* **Sensitivity and compatibility.**
  * Observed UL95 is 4.2–7.2% (k 5–30), against an expected median of 5.3–8.6%.
  * P(UL95 < 2%) = 0.
  * The restricted hypotheses are compatible with the data (p = 0.65–0.76).
* **Earlier unverified claim** (k 12.50, A 5.04%, Δχ² 6.10, local 1.67σ, global 0.69σ). **Not reproduced**:
  Δχ² = 1.9 at k = 12.5 under the official likelihood; simplified PDF-only fits give 3.9–5.2 at
  k 13.3–18.4.

**Answer.** The expanded JUNO dataset is statistically inconclusive regarding the original WCT
ghost-mode prediction: it neither supports, constrains nor excludes it. The pre-registered
significance is global p = 0.58 and 0.64, with no excess. The largest exploratory excess has a global
significance of 0.92σ. Insufficient power is not evidence against WCT, and no residual fit is
confirmation of it. Prospective validation remains pending.

