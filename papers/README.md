# Original JUNO publication (historical record — do not modify)

Richard J. Reyes. *JUNO Energy Resolution and Detectability of WCT Ghost-Mode Neutrinos*.

| File | Zenodo record | DOI | Zenodo `created` (UTC) | Pages | Bytes | MD5 (Zenodo API) | SHA-256 |
|---|---|---|---|---:|---:|---|---|
| `Reyes_2025_JUNO_WCT_ghost_mode_zenodo17715872_v2025-11-25.pdf` | 17715872 | [10.5281/zenodo.17715872](https://doi.org/10.5281/zenodo.17715872) | 2025-11-25T20:02:46 | 17 | 412158 | `26e8408f10c1d7a469c1d664d7bcd926` | `dc37dd22d716945debf43153303d4a47ce6d1cca0b23ee91198c02068e09e6c5` |
| `Reyes_2025_JUNO_WCT_ghost_mode_zenodo17665280_v2025-11-20.pdf` | 17665280 | [10.5281/zenodo.17665280](https://doi.org/10.5281/zenodo.17665280) | 2025-11-20T21:28:26 | 11 | 260637 | `7ab7869e34d2d36236aed90499258893` | `07ae984d509f691b2cbebbcde327ba0b3d903b75ab58f20eda6cc8e632f6e2f4` |

Both files were downloaded unchanged from the Zenodo REST API
(`https://zenodo.org/api/records/<id>/files/<name>/content`) on 2026-12-19T02:51Z.
The raw API records are kept in [`../provenance/`](../provenance/). Both records
belong to the same Zenodo concept record (17665279).

## Checksum verification

* The author-supplied SHA-256 `dc37dd22…e09e6c5` **matches** the independently
  downloaded Zenodo copy of record 17715872, and the Zenodo-reported MD5 matches too.
  Verify locally with `sha256sum -c papers/SHA256SUMS`. The test suite also checks it
  (`tests/test_papers.py`).
* The DOI cited as the "original publication" (17715872) is the **November 25, 2025
  revision**. Its title page reads "November 25, 2025 — Original Release: November 20, 2025".
  The November 20, 2025 release is a separate Zenodo version (17665280). It is archived
  here for completeness so that the dated content of each version can be audited.

## Version differences relevant to the test (see `docs/SOURCE_AUDIT.md`)

* **Nov 20 (17665280, 11 pages):** main-text ansatz (Eqs. 10–11), resolution model,
  damping law, detectability inequality and Tables 1–3; "A_g ~ 1–2%" and
  "k_l ≲ 20–30"; ℓ = ln E with no explicit E0.
* **Nov 25 (17715872, 17 pages):** adds the explicit E0 = 1 MeV, a solar-wind appendix (A),
  and **Appendix B**. Appendix B sets A_eff = 0.015 from "JUNO's 1.5σ solar–reactor tension"
  and derives **A_g = 1.50–1.69%, k_l = 5–25**. Appendix B was written after JUNO's
  first oscillation result was public (JUNO, arXiv:2511.14593, submitted 2025-11-18). It is
  therefore a data-informed calibration, not a pre-data prediction for that release.

Preserve both PDFs byte-for-byte. Corrections are documented separately in
[`../docs/ERRATUM.md`](../docs/ERRATUM.md) and never by editing these files.

- [ORCID](https://orcid.org/0009-0005-5975-8718)
