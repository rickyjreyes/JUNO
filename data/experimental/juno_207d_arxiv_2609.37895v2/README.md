# JUNO 207.2-day spectrum: arXiv:2609.37895v2 (PDF) and the Fig. 3 vector extraction

**Input class:** EXPERIMENTAL. These are published JUNO measurements, not synthetic data.

| File | What it is |
|---|---|
| `2609.37895v2.pdf` | *Measurement of Neutrino Oscillation Parameters at JUNO and Indication of the Neutrino Mass Ordering*, JUNO Collaboration, arXiv:2609.37895v2 (revised 2026-12-16). Retrieved from https://arxiv.org/pdf/2609.37895v2 on 2026-12-19. SHA-256 `92c9621f9c78c55df8bcb22a0633ee3f1e230b8f5357678d5f7df4e1ea859745`, 908,193 bytes. |
| `fig3_extracted.csv` | Fig. 3 (panels a–c), extracted by `scripts/extract_fig3.py` from the PDF's **vector** drawing paths (PyMuPDF `get_drawings`; no rasterisation). Gives bin edges, counts, statistical error bars, the best-fit, signal, non-oscillated and five background curves, the residuals (panel b) and the ratio (panel c). Each quantity carries a coordinate-precision extraction uncertainty in a `*_xunc` column. |
| `fig3_extraction.json` | Axis calibration and internal consistency checks. |
| `SHA256SUMS` | Checksums of the three files above. |

**Licence and attribution.** The arXiv abstract page marks the paper as CC BY 4.0. The PDF is redistributed
unmodified, and the extraction is a derived dataset under the same licence. Attribution: the JUNO
Collaboration, arXiv:2609.37895v2. The ancillary numerical release
(`supplementary_material.tar.gz`, SHA-256 `c66f2f47…d9a9`) states no licence, so it is **not**
committed. `scripts/fetch_official.py` downloads it and verifies it.

## Verification

1. **Internal checks** (`tests/test_experimental_extraction.py`):
   - 156 contiguous bins span 0.7–12 MeV, with widths of 0.04–3.54 MeV.
   - Counts from the marker height are integers to within 0.02.
   - Counts recovered independently from √N error bars agree to within 0.02.
   - The counts total 8294, the published candidate count.
   - Panel b equals (N − best fit)/√N to within 0.0025σ.
   - The best fit equals signal plus backgrounds to within 2.8 events (worst case is the 3.54 MeV last bin).
2. **Against the official numerical release** (`scripts/verify_fig3_vs_official.py`, run after unblinding; output in
   `results/experimental/official_207d/fig3_vs_official.json`):
   - All 156 bin edges and all 156 counts are **identical**.
   - The best-fit curve agrees to within 0.018 events per bin and the signal to within 0.023.
   - The backgrounds agree to an rms of 0.01–0.13 events, worst 1.6 events in the last wide bin, where the paths are simplified.
   - The non-oscillated curve agrees to within −0.08% in total.

The extraction therefore reproduces the measurement exactly. Every fit in this repository uses the
official release, and the extracted counts give identical results in the same engine (checked in
`results/experimental/official_207d/exploratory_v1.3/observed.json`, `fig3_extraction_check`).
