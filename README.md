# JUNO — WCT Ghost-Mode Neutrino Validation

Richard J. Reyes | [ORCID](https://orcid.org/0009-0005-5975-8718)

Original publication: [JUNO Energy Resolution and Detectability of WCT Ghost-Mode Neutrinos](https://doi.org/10.5281/zenodo.17715872), originally released November 20, 2025; supplied revision November 25, 2025.

## Objective
Test whether public JUNO reactor antineutrino spectra support the published log-periodic ghost-mode ansatz, against conventional oscillation and reactor-spectrum models.

## Published model
- delta(E) = A cos(k ln(E/E0) + phi), E0 = 1 MeV.
- sigma_log(E) = sqrt(0.033^2/E + 0.01^2).
- A_eff = A exp(-k^2 sigma_log^2/2), local Gaussian approximation.
- Main-text target amplitude 1–2%, moderate k up to approximately 20–30.
- Appendix B proposes A = 1.50–1.69%, k = 5–25, conditional on an assumed 1.5% effective amplitude. A 1.5-sigma tension does not itself establish a 1.5% spectral amplitude.
- No unique phase or frequency was frozen in the supplied paper.

## Status
Detector compatibility is a theoretical sensitivity result, not a detection. No experimental fit has yet been performed in this repository.

## Reproduce
Run `python -m unittest discover -s tests` and `python model.py` (Python 3.10+). The latter prints analytical sensitivity values, not measured data.

See [protocol](PROTOCOL.md) before fitting data.

## Sources
- Original paper: https://doi.org/10.5281/zenodo.17715872
- JUNO detector calibration: https://arxiv.org/abs/2511.14590
- Candidate experimental source: https://www.nature.com/articles/s41586-026-10538-z (numerical inputs not yet verified).

Independent review and reproduction are invited.
