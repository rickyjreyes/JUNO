# Validation protocol — JUNO-WCT-GHOST-MODE-v1 (FROZEN) + amendments v1.1 and v1.2

> **Amendment v1.2** ([`protocols/juno_ghost_mode_v1.2_amendment.json`](protocols/juno_ghost_mode_v1.2_amendment.json),
> summary in [docs/AMENDMENT_v1.2.md](docs/AMENDMENT_v1.2.md), hashes in
> [`protocols/FREEZE_RECORD_v1.2.json`](protocols/FREEZE_RECORD_v1.2.json)) registers how the test is applied to the
> JUNO Collaboration's official numerical release of the 207.2-day data (arXiv:2609.37895v2 ancillary files). It was
> frozen **before any observed count of that release was read**. Hypothesis, grids, amplitude bound, global-p
> definition, thresholds and the v1.1 decision rules are unchanged. The engine becomes the collaboration's χ²
> (released covariance, CNP statistical term, bin-to-bin prescription). The calibration uses three toy sets, and a
> scope statement is added: the released flux is near-detector-constrained.

> **Amendment v1.1** ([`protocols/juno_ghost_mode_v1.1_amendment.json`](protocols/juno_ghost_mode_v1.1_amendment.json),
> summary in [docs/AMENDMENT_v1.1.md](docs/AMENDMENT_v1.1.md), hashes in
> [`protocols/FREEZE_RECORD_v1.1.json`](protocols/FREEZE_RECORD_v1.1.json)) was registered on 2026-12-19,
> **before any experimental residual was inspected**. It keeps the v1 statistic, grids, bounds,
> thresholds and priors. It changes four things. First, it separates detection eligibility from
> exclusion eligibility, so low power never blocks a signal search or a detection. Second, it adds an
> independent test of the original 1–2% / k ≲ 20–30 prediction. Third, it requires independent
> validation of every global p. Fourth, it adds the J207 model configuration and a PROVISIONAL input
> class for the 207.2-day spectrum. The v1 JSON below is unchanged.

The authoritative, machine-readable protocol is
[`protocols/juno_ghost_mode_v1.json`](protocols/juno_ghost_mode_v1.json). Its SHA-256 and the
SHA-256 of every scoring-engine file are recorded in
[`protocols/FREEZE_RECORD.json`](protocols/FREEZE_RECORD.json). The scorer
(`scripts/score_experimental.py`) refuses to run if any hash differs. This document is a
human-readable summary; where the two disagree, the JSON wins.

## Timing and status (honest chronology)

| Date | Event |
|---|---|
| 2025-08-30 – 11-02 | JUNO collects the 59.1-day first dataset |
| 2025-11-18 | JUNO first oscillation result submitted (arXiv:2511.14593) |
| 2025-11-20 | WCT paper first release (Zenodo 17665280): main-text 1–2%, k ≲ 20–30 |
| 2025-11-25 | WCT paper revision (Zenodo 17715872): adds Appendix B, A = 1.50–1.69%, k = 5–25, using JUNO's "1.5σ tension" |
| 2026-09 | JUNO oscillation-parameter / mass-ordering release (arXiv:2609.37895) |
| 2026-12-16 | Revision v2 of arXiv:2609.37895 with ancillary numerical release (obtained 2026-12-19, SHA-256 c66f2f47…d9a9) |
| 2026-12-19 | **This protocol frozen** (before any experimental spectrum was scored or inspected numerically by this pipeline) |
| 2026-12-19 | PR #8 merged; independent audit requirements received |
| 2026-12-19 | **Amendment v1.1 frozen**, before unblinding (no observed counts used by any analysis) |
| 2026-12-19 | Official release located (network allowlist extended); **amendment v1.2 frozen**, before unblinding |

The historical prediction **post-dates** JUNO's first release, and this protocol post-dates every
JUNO release up to 2026-12-19. Analyses of those releases are **retrospective** by
construction. Only an official JUNO release made public after the freeze commit can serve as a
prospective test ([docs/PROSPECTIVE_PREDICTION.md](docs/PROSPECTIVE_PREDICTION.md)).

## Hypotheses (historical prediction, unmodified)

* H0: standard three-flavour reactor oscillation (matter effects included) + backgrounds.
* H1: H0 × [1 + A cos(k ln(E/E0) + φ)] on the **true** IBD signal before detector folding,
  with E0 = 1 MeV and E = true deposited (prompt) energy.
* Primary region: k ∈ [5, 25] (Appendix B), φ free, A ∈ [0, 3%] (paper Sec. 2: "O(1–3%)").
  The Appendix-B band A = 1.50–1.69% and the main-text band 1–2% are evaluated by interval
  and exclusion statements, never by re-tuning.
* n = 3 has no numerical role in the paper's equations (Erratum E9).

## Statistic, nuisances and look-elsewhere correction

* Binned Poisson deviance (Baker–Cousins), 50 keV reconstructed prompt-energy bins over
  0.8–12 MeV, plus unit-Gaussian penalties for constrained nuisances.
* Profiled nuisances:
  * sin²θ₁₂ and Δm²₂₁ (free);
  * Δm²₃₁ (±3×10⁻⁵ eV²) and sin²θ₁₃ (±0.0007);
  * signal normalisation (2%);
  * energy scale (0.5%), non-linearity slope (0.3%/ln E), resolution (5%);
  * four background rates;
  * 60 Gaussian-process modes of reactor fine structure (1%, 0.15 MeV correlation length in E_ν).
* Detector convolution: exact erf bin integration of a Gaussian response σ/E = sqrt(a²/E + b²)
  over 10 keV true-energy cells with 3-point Gauss–Legendre quadrature (convergence < 0.06%).
* Global statistic: T = max over 201 k values of Δ(−2 ln L), profiled over (A, φ) and all
  nuisances. Global p from 2000 null pseudo-experiments refitted with the identical procedure
  (seed 20261219). A Gross–Vitells upcrossing extrapolation is used only beyond the toy reach,
  and it is labelled as such.
* Amplitude intervals: profile likelihood in A (φ, nuisances profiled), Δ = 1 / 3.84, with
  one-sided 95% upper limits at Δ = 2.71. Coverage is verified with injection toys.

## Decision rules

DETECTION_CANDIDATE (global p < 0.00135); BAND_SUPPORTED; BAND_EXCLUDED (UL95(k) < 1.50% at all
k ∈ [5, 25]); BAND_PARTIALLY_EXCLUDED; INCONCLUSIVE; plus an UNDERPOWERED flag when the median
expected UL95 exceeds 1.50% at more than half of the grid. Exact wording is in the JSON.
Negative and inconclusive outcomes are reported with equal prominence.

## When official inputs differ from the synthetic forward model

The official JUNO response, reactor prediction, backgrounds and covariances **replace** the
synthetic components. The statistic, grid, bounds, toy procedure and decision rules stay
unchanged. A folded spectrum with covariance is scored by the Gaussian-covariance engine
(`analysis.py`), which reproduces the Poisson engine to 5×10⁻⁶ in Δχ² on high-statistics
synthetic data (`results/synthetic/crosscheck.json`).
