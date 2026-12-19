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

## Experimental measurements used after unblinding (2026-12-19)

| Item | Source | Integrity | Licence | Committed |
|---|---|---|---|---|
| arXiv:2609.37895v2 PDF (JUNO Collaboration, revised 2026-12-16) | https://arxiv.org/pdf/2609.37895v2, retrieved 2026-12-19 | SHA-256 `92c9621f9c78c55df8bcb22a0633ee3f1e230b8f5357678d5f7df4e1ea859745` | CC BY 4.0 | yes, `data/experimental/juno_207d_arxiv_2609.37895v2/` |
| Fig. 3 vector extraction (counts, errors, curves, residuals, ratio) | `scripts/extract_fig3.py` (PyMuPDF vector paths) | `SHA256SUMS` in the same folder; identical to the official counts (`results/experimental/official_207d/fig3_vs_official.json`) | CC BY 4.0 (derived) | yes |
| Official numerical release (observed counts, model, response, C_sys) | arXiv ancillary `supplementary_material.tar.gz` | SHA-256 `c66f2f47…d9a9` and per-file hashes frozen in `juno_wct/official.py` | none stated | no (fetched by `scripts/fetch_official.py`) |

Results: `results/experimental/official_207d/score.json` (frozen v1.2 test, run once) and
`results/experimental/official_207d/exploratory_v1.3/` (post-unblinding, exploratory). Synthetic
pseudo-experiments in that folder are labelled SYNTHETIC; no synthetic number is presented as a
measurement.

## Official JUNO numerical release — ACQUIRED 2026-12-19 (amendment v1.2)

After the network allowlist was extended (arxiv.org, export.arxiv.org, global-nu.org, www.hepdata.net
and inspirehep.net), the following official sources were reached.

| Item | Value |
|---|---|
| Paper | arXiv:2609.37895, *Measurement of Neutrino Oscillation Parameters at JUNO and Indication of the Neutrino Mass Ordering*. v1 2026-09-29, **v2 2026-12-16** (arXiv API). The abstract gives 207.2 live days and 8,294 candidates; Δm²₃₁ = 2.509 (+0.027/−0.025)×10⁻³ eV² (NO, Daya Bay constraint), sin²θ₁₂ = 0.3036 ± 0.0064, Δm²₂₁ = (7.388 ± 0.078)×10⁻⁵ eV² |
| Ancillary file | https://arxiv.org/src/2609.37895v2/anc/supplementary_material.tar.gz; 3,766,398 bytes; SHA-256 `c66f2f47aad95ee2ff4dd70aac58becfcee4f4ad86cad60b552a3beeddeed9a9` |
| Contents | 11 CSV tables (5 fit inputs, 6 released results); `config.yaml`; a standalone fitter (`junofit/`); `reference_fit.json`; the note *Supplemental Material: released data products and instructions for their use* (JUNO Collaboration) |
| Licence | none stated. The archive is **not committed**. `scripts/fetch_official.py` downloads it, verifies the SHA-256 and extracts only the five fit-input tables, `config.yaml` and the note into `data/official/juno207d_v2/` (git-ignored) |
| Extracted files (SHA-256) | `prompt_energy_spectrum.csv` a6335505…6e37; `other_background_spectra.csv` 293ec0c3…a900; `expected_nu_spectrum_per_core.csv` be848a29…7fdd; `combined_response_matrix.csv` d5d3e6e7…2894; `systematics_covariance_matrix.csv` a9b4d837…d9bd; `config.yaml` 5fafc3c7…a900; note PDF e23d4885…27aa (full hashes in `juno_wct/official.py` and the v1.2 freeze record) |
| Not extracted | `residuals.csv`, `pee_measurement.csv`, the Δm²₃₁ profiles, the solar Δχ² map and the collaboration's fitter code. The residual and P_ee tables are derived from the observed counts and are not part of any frozen test |
| Use | model inputs of the v1.2 primary test (`juno_wct/official.py`). The observed-count column `Nobs` is read only by `scripts/score_official.py`, after `protocols/FREEZE_RECORD_v1.2.json` verifies |
| Attribution | data products © the JUNO Collaboration, distributed with arXiv:2609.37895v2. The prediction and test statistic follow their supplementary note (Eqs. 1–13). The code here is an independent reimplementation |

| Other source | Result |
|---|---|
| https://global-nu.org/results.html | Bari group, *Neutrino oscillation parameters, release 2026.a (preliminary)*, version 2026-11-15, "after the second JUNO data release". Gives Δχ² summaries for five data-set combinations, e.g. all data NO at 3.9σ, Δχ²(IO−NO) = +15.34; SolRea + JUNO IO at 0.7σ. States that "no data files are distributed yet". No JUNO spectrum: **not an input** |
| hepdata.net | 2026-12-19: search "JUNO" returns 0 records; `record/ins3209327` (the INSPIRE id of arXiv:2609.37895) returns 404. No HEPData record |
| inspirehep.net | arXiv:2609.37895 = INSPIRE 3209327 (record updated 2026-12-18); bibliographic only |

The sections below record the state **before** this acquisition (v1, v1.1).

## Official JUNO experimental inputs — status before 2026-12-19 third pass (historical)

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
