# Numerical input contract

The covariance pipeline is a preliminary Gaussian-likelihood implementation, not the official JUNO likelihood.

Supply JSON with:
- data_kind: experimental or synthetic
- source_manifest: official source URLs, release dates, hashes, extraction steps and units (required for experimental inputs; manually audit)
- observed: reconstructed-bin yields
- signal_true: expected standard-oscillation signal yields per true-energy quadrature cell
- energy_true_mev: corresponding positive energies, using the explicitly documented ghost-mode energy convention
- response: reconstructed-bin by true-cell probability matrix, column sums <= 1
- background_reco: expected background yields per reconstructed bin
- covariance: positive-definite reconstructed-bin covariance, excluding uncertainties separately represented by nuisance_templates
- nuisance_templates: optional reconstructed-bin by nuisance matrix, each column a one-standard-deviation additive shift with independent Gaussian prior.

Use sufficiently fine true-energy cells to converge the response-folded integral. Do not apply the analytic damping again when using a response matrix. Verify all bin edges, units, covariance conventions and provenance externally.

Run: python analysis.py input.json --simulations 1000

The scan uses k=5..25 in steps of 0.1, all phases, amplitude 0..2%, and a global null simulation. It reports a point estimate, not an amplitude confidence interval. Null simulations assume the supplied Gaussian covariance and Gaussian nuisance model. For sparse counts or official non-Gaussian likelihoods, implement the corresponding likelihood instead. No experimental data are bundled.
