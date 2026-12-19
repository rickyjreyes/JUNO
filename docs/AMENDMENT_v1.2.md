# Amendment v1.2: the official JUNO 207.2-day release (registered before unblinding)

Machine-readable text: `protocols/juno_ghost_mode_v1.2_amendment.json`. Freeze record:
`protocols/FREEZE_RECORD_v1.2.json`. The v1 protocol and amendment v1.1, together with their freeze
records, are unchanged.

**Empirical status: OPEN.** The official spectrum has not been scored. Every number on this page
comes from synthetic toys or Asimov spectra built from the official *prediction*. None comes from
the observed counts.

## Why an amendment

After v1.1 was frozen, the network allowlist was extended. The JUNO Collaboration's numerical
release of the 207.2-day dataset was then found as an ancillary file of the 2026-12-16 revision of
arXiv:2609.37895: `supplementary_material.tar.gz`, SHA-256 `c66f2f47…d9a9`. It contains:

* the observed prompt spectrum and the best-fit prediction;
* background spectra;
* the per-core reactor flux;
* a 156 × 5600 response matrix;
* a systematics covariance;
* `config.yaml`;
* a note that defines the collaboration's χ².

v1.1 expected an official release in a generic Poisson-spectrum format, so it did not say how to
use these ingredients. v1.2 registers that before any observed count is read.

## Blinding

* **Read:** the archive's file list, README, `config.yaml`, the note, every CSV comment header, the
  collaboration's fitter code (to check conventions; not used and not vendored), and the model
  columns of the five fit-input tables.
* **Not read:** the `Nobs`/`Nobserr` columns, `residuals.csv`, `pee_measurement.csv`, the Δm²₃₁
  profiles and the solar map. The paper's Fig. 3 (spectrum and residual panels) has not been viewed.
* **Disclosure:** the first ~1,500 characters of `reference_fit.json` were displayed. They contain
  the standalone fitter's IO best-fit parameters and a global χ² of 178.04. That is a three-flavour
  goodness-of-fit number with no bin-level information.
* **Enforcement:** `juno_wct.official.load()` skips the observed columns. `observed_counts()` raises
  unless `scripts/score_official.py` calls it, and that script refuses to run until the v1.2 freeze
  record verifies. A test checks that no other file calls it.

## What changes (B1–B5) and what does not

**Unchanged:**

* the prediction record;
* the ansatz, applied to the true-energy flux in the deposited-energy convention;
* the k grids (5–25 and 5–30, step 0.1);
* the amplitude bound 0 ≤ A ≤ 0.03 and the profiled phase;
* the global-p definition and the 3σ threshold;
* the interval thresholds;
* the v1.1 decision rules (`juno_wct/decision.py`, unchanged).

**Changed, before unblinding:**

| | v1 / v1.1 | v1.2 (this dataset) |
|---|---|---|
| Primary input | official release in generic format (none existed); provisional third-party extraction | **OFFICIAL arXiv v2 ancillary release** |
| Provisional J207 scorer | to be run, labelled PROVISIONAL | **retired**, not run (it would be a second test of the same data) |
| Prediction | own forward model (HM flux, NL, resolution, GP fine structure) | the collaboration's prediction (Eqs. 1–9 of their note), independently reimplemented |
| Statistic | Poisson deviance + nuisances | the collaboration's χ²: CNP statistical term, released covariance, background bin-to-bin prescription, 11 pulls. This is the only form in which the release encodes flux and detector systematics |
| Calibration | 2 toy sets | S1 (decides), S2 (independent seeds), S3 (different ensemble); consistency is required |
| UL k grid for the power gate | 0.1 | 0.5 |

## Scope of the test (important)

The released reactor flux is the TAO + Daya Bay near-detector best fit, with 19 segment
normalisations, and the released covariance is conditional on it. Suppose a log-periodic modulation
were present in what reactors emit. TAO would see it, and the near-detector fit would put it into
the released flux. A proxy assumes free equal-width segments in E_ν over 1.8–8 MeV, because the
true boundaries are not released. With 19 segments it keeps only **0.2–14% of the ghost-mode
information for k = 5–25, and 26% at k = 30** (Fig. 11). So:

> The v1.2 test constrains a log-periodic modulation of JUNO's spectrum **relative to the
> near-detector-constrained flux** (for example a baseline- or detector-dependent one). It does not
> test a modulation common to TAO and JUNO. Testing that needs TAO spectra or a flux model that was
> not fitted to near-detector data.

Both versions of the WCT paper model "the neutrino ... as a ghost harmonic". They define the
reference Φ₀ as "a no-ghost reactor ν̄e spectrum after standard oscillations" (§2, Eqs. 10–11), and
they do not discuss near detectors. If the modulation is a property of every detected reactor ν̄e,
whatever the baseline, TAO would see it too, and the released flux would absorb most of it. This
amendment does not reinterpret the prediction. Every v1.2 verdict carries this scope statement.

## Pre-unblinding findings (all SYNTHETIC; `results/synthetic/amendment_v1.2/`)

Answers to the audit items:

1. **Input verification (item 1).** See [INPUT_VERIFICATION.md](INPUT_VERIFICATION.md).
   * The independent model reproduces the released prediction: signal to 5×10⁻⁵, backgrounds to
     10⁻⁸, bin-to-bin total 138.928 against 138.93.
   * The J207 third-party inputs agree with the official ones: identical bins, signal within 0.5%
     per bin, backgrounds within 1–6%, response mean within 0.17%.
   * The v1 synthetic inputs do not: signal +36%, background ×0.53, and two cores missing.
2. **The 207.2-day dataset is prioritised (items 2, 3).** It is the primary input. global-nu.org
   holds only a preliminary global-fit summary ("no data files are distributed yet"), and HEPData
   has no JUNO record.
3. **Detection and exclusion are separate (item 4).** The expected-power gate **fails** for both
   bands: median expected UL95 is 5.4–8.6%, and P(UL95 < 1%, 1.5% or 2%) = 0. This only blocks
   *exclusion* claims. The signal search runs, and a global p < 0.00135 would be reported as a
   detection candidate whatever the power.
4. **Forecasts (item 5).** At 207.2 d, toys give median UL95 of 5.4–8.6%; the Gaussian value is
   3.1–4.8%. At 6 years the Gaussian forecast is 1.0–1.15% for k ≥ 10 and 1.6–2.2% at k = 5, across
   four covariance-scaling assumptions (Fig. 14). This assumes the 207.2-day detector, background
   and reactor conditions persist. It does not apply to a TAO-common modulation. These are
   conditional projections, not experimental limitations.
5. **Absorption (item 6).** Fisher information on (c, s) relative to statistics only, with
   nuisances fixed:

   | k | Phase-averaged retention | Worst phase |
   |---|---|---|
   | 5 | 0.46 | 0.28 |
   | 7.5–10 | 0.81–0.84 | 0.70 |
   | ≥ 15 | ≥ 0.94 | — |

   Doubling C_sys costs ≤ 0.03 and doubling the bin-to-bin term ≤ 0.01. The low-k loss comes from
   the oscillation and normalisation pulls (0.58 at k = 5 with statistics plus pulls) and from
   C_sys (0.46). The TAO-segment proxy is the dominant caveat (see above). Asimov injections
   recover Â = A and φ̂ = φ exactly. Toy injections are summarised below.
6. **The original 1–2% prediction is tested on its own (item 7).** T30 over k = 5–30 has its own
   band [1%, 2%] and its own exclusion ranges (k 5–20 and 5–30), independent of Appendix B.
7. **Independent calibration (item 8).** Thresholds set on S1 were tested on S2 and S3:

   | Nominal rate | S2 exceedance | S3 exceedance |
   |---|---|---|
   | 5% | 0.059 | 0.052 |
   | 1% | 0.0125 | 0.0115 |
   | 0.3% | 0.0055 | 0.004 |

   Two-sample KS p = 0.20–0.72. The tail shows S1 quantile noise at the one-to-two standard-error
   level, so a 3σ claim requires the registered 20,000-toy extension and S2/S3 consistency.
   Pooling 6,000 toys gives a 3σ threshold of T ≈ 10.6 (T30 ≈ 10.9). The A bound is active in 92%
   of toys.

**Injection, 207.2 d (items 6 and 7).** We injected 100 toys per (A, k), with A = 1–2%, k = 5–30
and random phase (Fig. 13):

* **Power:** P(T > null 95%) is 0.01–0.12, close to the 5% false-alarm rate, so this dataset has
  essentially no detection power for the predicted band.
* **Amplitude:** Â at the true k is biased high by ×1.3–3.7, because the noise floor is σ_A ≈ 2%.
* **Intervals:** the 68% profile intervals under-cover (0.54–0.82). The 95% intervals cover 0.88–0.97,
  and UL95 covers 1.00.
* **Location:** k̂ falls within ±1 of the truth in only 3–23% of toys.

An observed Â or k̂ from this dataset is therefore not an estimate of a true ghost amplitude.

The scorer was run end to end on a synthetic toy spectrum (`scorer_dry_run.json`) to check that
every post-unblinding step executes.

## Unblinding

```bash
python scripts/fetch_official.py            # downloads and verifies the arXiv v2 ancillary release
python scripts/score_official.py --i-understand-this-unblinds
```

This is not run as part of this amendment. After it runs, the empirical verdict for this dataset is
fixed under the scope stated above.
