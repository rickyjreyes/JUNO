# Validation protocol (draft; not preregistered in 2025)

## Historical baseline
Preserve the original publication and its parameter ranges. The current protocol is written after initial JUNO releases and cannot be described as a pre-release freeze for those releases.

## Data gate
Acquire official numerical prompt-energy spectra, bin edges, exposure, backgrounds, reactor model, detector response and covariance or likelihood. Record URLs, release dates, SHA-256 hashes, units and energy definitions. Never substitute synthetic observations. Do not identify deposited, prompt and neutrino energies without an explicit response mapping.

## Analysis
Compare standard three-flavor reactor oscillations plus backgrounds against the same model with a multiplicative ghost term. Forward-fold the true-energy spectrum with the detector response and integrate bins. Use Poisson likelihood for raw counts or the collaboration's published likelihood/covariance for derived spectra. Profile common nuisance parameters in both models. Include reactor shape, energy scale, resolution and correlated systematic uncertainty.

Primary proposed scan: k in [5,25], phase in [0,2pi), amplitude in [0.015,0.0169] for Appendix B compatibility; report main-text 1–2% and k up to 30 as separate sensitivity analysis. For detection use a nested null A=0 and an alternative permitting A=0 through 0.02. Calibrate the maximum likelihood improvement across the entire scan using null simulations with the identical fitting procedure; do not use naive fixed-frequency chi-square significance. Fix grid, nuisance constraints, test statistic, simulation count and seed before scoring. Report Monte Carlo uncertainty and power.

## Required checks
- Compare no-ghost null, fitted alternative and published amplitude band.
- Injection/recovery with explicitly labeled simulated data.
- Verify bin integration, response normalization and nuisance profiling.
- Test sensitivity to reactor shape, backgrounds and energy calibration.
- Distinguish exploratory current-release analysis from a genuinely unseen future holdout.
- Publish null or inconclusive results as well as positive results.

## Source audit
The paper's Tables 2–3 mark several energies detectable despite listed minimum amplitudes exceeding 1.6%. Recompute flags directly from Eq. 28; at k=20 and beta=0.015 the crossover is about 4.89 MeV, not 1.1 MeV. The systematic-envelope inequality is a heuristic, not a statistical significance criterion. Appendix B's conversion from 1.5 sigma to 1.5% is an assumption, not an observed amplitude measurement.

## Current verdict
NOT TESTED: no verified numerical spectrum or covariance has been ingested. No empirical significance or confirmation is claimed.
