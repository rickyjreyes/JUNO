# Input verification (audit item 1)

Status as of 2026-12-19. This page lists every reactor, background, detector and exposure input used
by this repository, where each comes from, and how far it has been verified.

**Bottom line: no input has been verified against an official JUNO numerical source.** The official
hosts (arxiv.org, hepdata.net, nature.com, inspirehep.net) and global-nu.org are outside this
environment's network allowlist; Zenodo holds only talks. Every input below is therefore either
**SYNTHETIC** (design-level or literature values entered from memory, used only for simulations) or
**SECONDARY** (a JUNO number as restated by a third party, not compared with the paper here).

Status labels:

* **SYNTHETIC**: design or literature value. It is used only for labelled simulations.
* **SECONDARY**: a JUNO value restated by a third party. It has not been checked against the paper here.
* **OFFICIAL-SUMMARY**: quoted in an official JUNO talk (Zenodo 10.5281/zenodo.19764302).
* **CONSISTENT**: two independent secondary or synthetic sources agree.
* **DISCREPANT**: the sources disagree by more than the stated tolerance.

| Input | v1 synthetic model | J207 configuration (amendment v1.1) | Source of the J207 value | Status / finding |
|---|---|---|---|---|
| Exposure | 59.1 d, 1 yr, 3 yr, 6 yr scenarios | **207.2 live days, 8,294 IBD candidates** | audit request; header of the third-party extraction of arXiv:2609.37895v1 Fig. 3a; extracted integer counts sum to 8,294 (checked by `j207.observed_counts`) | SECONDARY, CONSISTENT (count total) |
| 59.1-day dataset | live time 59.1 d | — | NuPhys 2026 talk: 2025-08-30 to 2025-11-02 | OFFICIAL-SUMMARY |
| Selected IBD signal rate | **47 /day** (design-like assumption) | 34.56 /day in-window (7161.6 events; Table II post-fit 34.62 cpd as restated) | Fig. 3a signal template integral | SECONDARY. **DISCREPANT: the v1 synthetic rate is 36 % higher than JUNO's achieved rate**, so v1 synthetic sensitivity forecasts are optimistic in statistics |
| IBD selection efficiency | implicit in the rate | 0.7401 (not used: signal normalised to the post-fit total) | third-party source (Newtrinos.jl `juno.jl`) | SECONDARY |
| Reactor cores | 6 × 2.9 GW (52.12–52.84 km), 2 × 4.6 GW (52.63/52.76 km), Daya Bay 17.4 GW at 215 km | 2 × 4.6 GW (52.77/52.64), 6 × 2.9 GW (52.11–52.82), 17.37 GW at 215 km | third-party source | SECONDARY, CONSISTENT (powers identical; baselines ≤ 0.02 km apart) |
| Reactor antineutrino spectrum | Huber–Mueller exponential polynomials (from memory) | HM × smooth E_ν correction fitted to JUNO's **post-fit predicted** signal (cubic B-spline, 1 MeV knots, 1.8–8.8 MeV) | Fig. 3a signal template | SYNTHETIC vs SECONDARY. **DISCREPANT: HM differs from JUNO's prediction by −6 % at 4.5–5.5 MeV prompt (the reactor 'bump') and +10 % above 6.7 MeV.** Uncorrected, JUNO's own noise-free prediction gives a spurious ghost statistic T = 6.1 (≈ null 95 % quantile). With the correction the in-window shape agrees to ≤ 0.5 % per MeV range up to 6.7 MeV |
| Fission fractions | 0.564/0.076/0.304/0.056 | absorbed by the correction | — | SYNTHETIC (unverified) |
| Energy per fission (MeV) | 202.36/205.99/211.12/214.26 | same | third-party priors use identical means | CONSISTENT |
| IBD cross section | Strumia–Vissani approximation | same (normalised; shape residual absorbed by the correction) | third-party uses Vogel–Beacom O(1) | SYNTHETIC |
| Energy non-linearity | none (E_vis = E_dep), s0 0.5 %, s1 0.3 %/ln E nuisances | **Fig. 1b nominal e⁺ curve** (0.894 at 1.02 MeV → 1.025 at 10 MeV) + the same nuisances | third-party vector extraction (33 vertices) | SECONDARY. **DISCREPANT with v1** (v1 has no nominal non-linearity) |
| Energy-scale uncertainty | 0.5 % | 0.5 % | third-party source ("as per 59-day JUNO paper") | SECONDARY, CONSISTENT |
| Resolution σ/E | √(3.3²/E + 1.0²) % → 3.45 % at 1 MeV, 1.93 % at 4 MeV | √(2.914²/E + 1.032² + 0.954²/E²) % → 3.24 % at 1 MeV, 1.80 % at 4 MeV | fit to Fig. 2b volume-weighted curve (max deviation 3.5×10⁻⁵ relative; shell weights assumed by the third party) | SECONDARY. v1 is 6–7 % worse than J207 |
| Resolution at 1.022 MeV | — | 3.20 % (J207 e⁺, volume-weighted) | NuPhys 2026: 3.4 % (⁶⁸Ge, 59-day detector) | OFFICIAL-SUMMARY vs SECONDARY: different calibration source and epoch, not directly comparable |
| Backgrounds (events/day) | acc 0.8, ⁹Li/⁸He 0.8, fast n 0.1, geo 1.2 (total 2.9) | ⁹Li/⁸He 1.40, geo 2.13, world reactors 0.93, ²¹⁴Bi–²¹⁴Po 0.58, other 0.40 (total 5.44) | Fig. 3a post-fit templates (shapes and rates) | SECONDARY. **DISCREPANT: v1 underestimates the total background by a factor 1.9 and omits the world-reactor and Bi–Po components** |
| Background priors | 1 %, 20 %, 50 %, 30 % | 26 %, 50 % (geo; free in the paper), 10 %, 74 %, 33 % | pre-fit table as restated by the third party | SECONDARY |
| Oscillation: Δm²₃₁ | 2.530×10⁻³ ± 3×10⁻⁵ eV² (prior) | prior unchanged; toy truth 2.509×10⁻³ | NO minimum with Daya Bay pull (+2.509), as quoted in the extraction's Fig. 4/5 notes | SECONDARY. The 0.7σ prior offset is a frozen v1 choice and was not changed |
| sin²θ₁₃ | 0.0220 ± 0.0007 | same | — | SYNTHETIC prior |
| sin²θ₁₂, Δm²₂₁ (207.2 d) | free | free; toy truth 0.30361, 7.3879×10⁻⁵ eV² | extraction of Fig. 6 best-fit star; other repositories quote 0.3036 ± 0.0064 and (7.388 ± 0.078)×10⁻⁵ | SECONDARY, CONSISTENT across two third-party sources |
| sin²θ₁₂, Δm²₂₁ (59.1 d) | truth 0.3092, 7.50×10⁻⁵ | — | NuPhys 2026 | OFFICIAL-SUMMARY |
| Binning | 50 keV, 0.8–12 MeV | the dataset's 156 bins (40 keV, 0.94–6.66 MeV; wider outside; 0.70–12.00 MeV) | Fig. 3a | SECONDARY |

## Consequences

1. **The frozen v1 synthetic model is not suitable for scoring the real 207.2-day spectrum.** The
   reactor-bump mismatch alone produces a ghost-like statistic near the 95 % threshold on a noise-free
   JUNO prediction. Amendment v1.1 (A2) therefore introduces the J207 configuration, before unblinding.
   It also keeps a measured model-mismatch floor
   (`results/synthetic/amendment_v1.1/model_mismatch.json`). With the 1 MeV correction, JUNO's own
   prediction gives T ≈ 0.4 (q ≈ 0.4 at k ≈ 19.5, Â ≈ 1.3 %). That is not significant, but it shows
   that amplitude estimates of order 1 % can come from residual modelling differences.
2. **v1's 6-year forecasts used a signal rate 36 % above, and a background 1.9× below, what JUNO
   achieves.** They are conditional on those inputs (audit item 5; see `sensitivity.json`).
3. **Everything in the J207 column is a secondary restatement.** An official numerical release, or a
   direct check against the arXiv PDF and its 2026-12-16 revision, supersedes it. The scorer for these
   inputs labels all output PROVISIONAL.

## How to complete verification

Allow `arxiv.org`, `export.arxiv.org`, `www.hepdata.net`, `inspirehep.net` and `global-nu.org`, or
supply the files. Then:

* compare Fig. 1b, Fig. 2b, Fig. 3a and Table II of arXiv:2609.37895 (v1 and the 2026-12-16 revision)
  with `data/third_party/newtrinos_juno_207d/`;
* take any ancillary or HEPData tables (spectrum, covariance, response) as OFFICIAL inputs via
  `data/official/manifest.json`.
