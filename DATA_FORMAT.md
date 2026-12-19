# Numerical input contract

Two engines share one contract:

* **Poisson engine** (`juno_wct.fit`, primary): binned Poisson likelihood with explicit nuisance
  parameters and a full forward model (reactor flux × IBD × P_ee × ghost term → response →
  bins). It reproduces the official analysis structure when official components are inserted
  into `juno_wct.forward.ForwardModel`.
* **Gaussian-covariance engine** (`analysis.py`): for official inputs supplied as folded
  predictions plus a covariance matrix. It agrees with the Poisson engine to 5×10⁻⁶ in Δχ² on
  high-statistics synthetic data.

Official files go in `data/official/` with `manifest.json` (schema and checks in
`juno_wct/io.py`). The `analysis_input` JSON contains:

- `data_kind`: `"experimental"` for official data. Synthetic inputs must say `"synthetic"` and
  are refused by the official loader.
- `observed`: counts per reconstructed prompt-energy bin.
- `signal_true`: expected standard-oscillation signal per true-energy cell (no ghost term).
- `energy_true_mev`: the cells' energies in the ghost-mode convention (deposited energy by default).
- `response`: reconstructed-bin × true-cell probability matrix, column sums ≤ 1.
- `background_reco`: expected background per reconstructed bin.
- `covariance`: positive-definite reconstructed-bin covariance, excluding effects represented by
  `nuisance_templates`.
- `nuisance_templates` (optional): reconstructed-bin × nuisance matrix; each column is a 1σ
  additive shift with an independent unit-Gaussian prior.

Use true-energy cells fine enough that the folded integral converges (10 keV gives < 0.06%).
Do not apply the analytic damping of Eq. 14 when a response matrix is used, because the
response already performs the smearing. No experimental data are bundled.
