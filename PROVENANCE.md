# Provenance

All access timestamps are UTC, 2026-12-19. Machine-readable copy: `provenance/manifest.json`.

## Historical prediction (committed, byte-identical)

| Item | Source | SHA-256 |
|---|---|---|
| Paper, Nov 25 2025 revision (primary DOI) | https://doi.org/10.5281/zenodo.17715872, via Zenodo API | `dc37dd22d716945debf43153303d4a47ce6d1cca0b23ee91198c02068e09e6c5` |
| Paper, Nov 20 2025 first release | https://doi.org/10.5281/zenodo.17665280, via Zenodo API | `07ae984d509f691b2cbebbcde327ba0b3d903b75ab58f20eda6cc8e632f6e2f4` |
| Zenodo API records | `provenance/zenodo_17715872_record.json`, `provenance/zenodo_17665280_record.json` | see manifest |

The author-supplied checksum for the 17-page PDF matches the independently downloaded Zenodo
file. The Zenodo-reported MD5 values also match.

## Official JUNO experimental inputs — NOT ACQUIRED (blocker)

| Required input | Status |
|---|---|
| Observed IBD prompt-energy spectrum (bin edges, counts) | not obtained |
| Exposure / live time, reactor history | not obtained (live time 59.1 d is quoted in an official talk, see below) |
| Predicted signal spectrum, reactor model | not obtained |
| Detector response / non-linearity / resolution model | not obtained (only summary numbers) |
| Background spectra and uncertainties | not obtained |
| Covariance matrices or likelihood | not obtained |

Where we looked (2026-12-19):

* **arxiv.org** (arXiv:2511.14593, arXiv:2609.37895, arXiv:2610.23331 ancillary files),
  **hepdata.net** and **nature.com** (doi:10.1038/s41586-026-10538-z source data):
  unreachable from this environment. The hosts are outside the session's network allowlist,
  and the requests failed with DNS/proxy refusal.
* **zenodo.org** (reachable): searched the API for JUNO collaboration records. There are only
  conference talks and posters, no numerical data release.
* **github.com** (reachable): repository search found no official JUNO data release.

### Audit follow-up searches (2026-12-19, second pass; audit items 2-3)

| Where | Result |
|---|---|
| arXiv:2609.37895 (207.2 d, 8,294 candidates; v1 2026-09, revision 2026-12-16) and its ancillary files | not reachable: arxiv.org and export.arxiv.org are outside the network allowlist (proxy 403). Both the fetch tool and curl failed. |
| https://global-nu.org/results.html | not reachable: outside the allowlist (proxy 403 / DNS failure). Contents unknown. |
| www.hepdata.net, inspirehep.net | not reachable: outside the allowlist. |
| zenodo.org (reachable) | searched for "JUNO 207.2", "JUNO 8294", "2609.37895", JUNO datasets: only talks and posters (e.g. 17801597 *Oscillation physics with reactor neutrinos in JUNO*). No numerical spectrum. |
| GitHub code search (reachable) | 2609.37895 is cited in several repositories. Two independent digests (leblanc-lab/thexsection, 2026-09-30) and other repositories restate *207 live days, 8,294 IBD candidates*, sin²θ₁₂ = 0.3036 ± 0.0064, Δm²₂₁ = (7.388 ± 0.078)×10⁻⁵ eV², NO favoured at 2.1σ with long-baseline data. These are secondary, not data. **One repository publishes a numerical 207.2-day spectrum (below).** |

### Third-party numerical extraction of the 207.2-day spectrum (vendored, PROVISIONAL use only)

| Item | Value |
|---|---|
| Repository | https://github.com/Newtrinos-org/Newtrinos.jl (MIT licence, copyright Philipp Eller; licence copied to `data/third_party/newtrinos_juno_207d/LICENSE_Newtrinos.jl_MIT`) |
| Commit | `1ac741f45d5197053db8479660869646cef02025` (2026-12-16), path `src/experiments/juno/juno_207days/207_days/` |
| Stated origin | arXiv:2609.37895**v1**: Fig. 1b (non-linearity), Fig. 2b (resolution), Fig. 3a (spectrum and templates), Fig. 4, Fig. 6. "Extracted from the vector graphics in the PDF ... not from a raster image". The source README says "Data extraction performed by claude". |
| Stated precision | data points exact to the PDF coordinate precision; counts integers to 1e-3, summing to 8,294. Templates exact where the step survived the plotting software's path simplification, otherwise ±0.2 events/40 keV (flagged per bin). |
| Checked here | SHA-256 of every file (`SHA256SUMS`); counts integral to 1e-3 and summing to 8,294; template totals vs the header; signal template total 7161.6. **Not checked against the arXiv PDF** (unreachable), and **not compared with the 2026-12-16 revision**. |
| Use | Model inputs of the J207 configuration (`juno_wct/j207.py`): bin edges, non-linearity, resolution, background templates, post-fit predicted signal. The observed counts are read only by `scripts/score_j207.py`, after the amendment v1.1 freeze. Output is labelled PROVISIONAL. |
| Files and SHA-256 | `data_207_days.txt` 19388031…e011, `eres_207_days.txt` 0cb41e09…0c06, `lsnl_nom_coarse.txt` 3e343257…d6ec, `lsnl_207_days.txt` 05dcc3d0…b9b9, `fig_4_chi2.txt` 1b738239…06bf, `fig_6_contour.txt` 7a114260…dc5 (full values in `SHA256SUMS`) |

Policy refinement (amendment v1.1, A1): a vector-graphics extraction with exact integer counts that
reproduce the published total is a different class from a raster digitisation. It is accepted
**only for provisional scoring**, and never for a final or prospective verdict. Raster digitisation
remains refused.

### Secondary official source consulted (not used as data)

| Item | Source | SHA-256 | Use |
|---|---|---|---|
| D. Basilico on behalf of JUNO, "First results from the JUNO experiment", NuPhys 2026 slides | https://doi.org/10.5281/zenodo.19764302 (MD5 `97e083dca78686cbf9e3bfd2a15f257b`) | `f1c1005321e13e30aa40b2aa6a1833661aca6841915676166ee0cf6d8f81d778` | Quoted summary numbers only: dataset 59.1 days (2025-08-30 to 2025-11-02); sin²θ₁₂ = 0.3092 ± 0.0087; Δm²₂₁ = (7.50 ± 0.12)×10⁻⁵ eV²; resolution 3.4% at 1.022 MeV (⁶⁸Ge). These values set the truth of the *synthetic* simulations. No spectrum was digitised. The PDF is not redistributed here (12 MB; third-party slides). |

**Policy.** No synthetic, digitised or approximated spectrum is used as an experimental
observation anywhere in this repository. `scripts/score_experimental.py` refuses to score
without a hashed official manifest (`juno_wct/io.py`). It writes
`results/experimental/score_status.json` with `BLOCKED_NO_OFFICIAL_DATA` and the exact
missing inputs.

### To unblock

1. Allow the hosts `arxiv.org`, `export.arxiv.org`, `www.hepdata.net`, `inspirehep.net` and
   `global-nu.org` (and optionally `www.nature.com`) in the environment's network settings, or
   download the official files manually.
2. Place them in `data/official/` with a `manifest.json` (format in `juno_wct/io.py` and
   `DATA_FORMAT.md`).
3. Run `python scripts/score_experimental.py`. The scorer verifies the freeze record and every
   SHA-256, then classifies the release as retrospective or prospective by its public date.

## Synthetic-simulation inputs (never experimental)

Reactor isotope spectra (Huber 2011 / Mueller 2011 exponential-polynomial fits), fission
fractions, energy per fission, IBD cross section (Strumia–Vissani 2003), reactor core powers
and baselines (JUNO Yellow Book–like), background rates and shapes are literature or
design-level values. They were entered from the cited literature and **not re-verified against
the originals in this session**. They affect only the synthetic studies (power, calibration,
injection), and every such result file carries `"data_kind": "synthetic"`.
