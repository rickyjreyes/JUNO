#!/usr/bin/env python
"""Extract Fig. 3 of arXiv:2609.37895v2 (JUNO, 207.2 live days) from the PDF's VECTOR graphics.

No rasterisation is used.  Every number comes from PDF drawing-path coordinates (PyMuPDF
``get_drawings``) mapped to physical units with the axis frames and tick marks of the same figure.

Panel a: data markers (centre), vertical error bars (statistical), horizontal bars (bin width),
         step curves: best-fit total (red), reactor signal (red fill outline), non-oscillated
         reactor spectrum (grey), five background components (coloured).
Panel b: standardised residuals (black markers).
Panel c: measured / non-oscillated ratio (blue markers and error bars), predicted ratio (black curve).

Outputs data/experimental/juno_207d_arxiv_2609.37895v2/fig3_extracted.csv and fig3_extraction.json
(calibration, checks, extraction uncertainties).

Extraction uncertainty: PDF coordinates are written with finite precision.  The quantum is measured
from the data (smallest non-zero coordinate difference) and propagated to every column
(``*_xunc`` columns, in the column's own units).  Counts are recovered two independent ways:
(i) marker height x bin width / 40 keV and (ii) (error-bar half-length x bin width / 40 keV)^2, which
equals N for sqrt(N) error bars.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DIR = os.path.join(ROOT, "data", "experimental", "juno_207d_arxiv_2609.37895v2")
PDF = os.path.join(DIR, "2609.37895v2.pdf")
PDF_SHA256 = "92c9621f9c78c55df8bcb22a0633ee3f1e230b8f5357678d5f7df4e1ea859745"
PAGE = 7  # zero-based (printed page 8)
CLIP = (310.0, 340.0, 612.0, 620.0)

COLORS = {"best_fit": ("s", (1.0, 0.0, 0.0), 309), "signal": ("s", (1.0, 0.0, 0.0), 303),
          "nonosc": ("s", (0.314, 0.333, 0.349), None), "Li9He8": ("s", (0.0, 0.447, 0.698), None),
          "Geonu": ("s", (0.647, 0.333, 0.961), None), "WorldRea": ("s", (0.008, 0.620, 0.451), None),
          "BiPo": ("s", (0.871, 0.561, 0.020), None), "OtherBkg": ("s", (0.514, 0.584, 0.655), None)}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read())
    return h.hexdigest()


def close(c1, c2, tol=0.01):
    return c1 is not None and len(c1) == 3 and all(abs(a - b) < tol for a, b in zip(c1, c2))


def polyline(path):
    pts = []
    for it in path["items"]:
        if it[0] != "l":
            raise ValueError("non-line item in a step curve")
        a, b = it[1], it[2]
        if not pts or (abs(pts[-1][0] - a.x) > 1e-6 or abs(pts[-1][1] - a.y) > 1e-6):
            pts.append((a.x, a.y))
        pts.append((b.x, b.y))
    return np.array(pts)


def eval_at(poly, X):
    """Value of a (step or smooth) polyline at abscissae X: the topmost (smallest page-y) non-vertical
    segment covering X.  Closed outlines also run back along the baseline; taking the top segment
    selects the curve itself."""
    out = np.full(len(X), np.nan)
    x0, y0, x1, y1 = poly[:-1, 0], poly[:-1, 1], poly[1:, 0], poly[1:, 1]
    for i, x in enumerate(X):
        sel = (np.minimum(x0, x1) <= x + 1e-9) & (np.maximum(x0, x1) >= x - 1e-9) & (np.abs(x1 - x0) > 1e-6)
        if sel.any():
            t = (x - x0[sel]) / (x1[sel] - x0[sel])
            out[i] = float(np.min(y0[sel] + t * (y1[sel] - y0[sel])))
    return out


def main():
    import pymupdf

    got = sha256(PDF)
    if got != PDF_SHA256:
        sys.exit(f"PDF SHA-256 {got} != registered {PDF_SHA256}")
    page = pymupdf.open(PDF)[PAGE]
    dr = [x for x in page.get_drawings() if x["rect"].x0 > CLIP[0] and x["rect"].y0 > CLIP[1] and x["rect"].y1 < CLIP[3]]

    # ---------------- frames (thin black strokes) and ticks
    frames = []
    for x in dr:
        if x["type"] == "s" and close(x.get("color"), (0, 0, 0)) and round(x["width"], 2) == 0.16:
            it = x["items"][0]
            frames.append((it[1].x, it[1].y, it[2].x, it[2].y))
    xs = sorted({round(f[0], 3) for f in frames if abs(f[0] - f[2]) < 1e-6})
    X_LEFT, X_RIGHT = xs[0], xs[-1]
    hy = sorted({round(f[1], 3) for f in frames if abs(f[1] - f[3]) < 1e-6})
    # three panels: (top, bottom) pairs
    panels = [(hy[0], hy[1]), (hy[2], hy[3]), (hy[4], hy[5])]
    ticks = [x["items"][0] for x in dr if x["type"] == "fs" and round(x["width"], 2) == 0.16 and len(x["items"]) == 1]
    vt = sorted({round(t[1].x, 3) for t in ticks if abs(t[1].x - t[2].x) < 1e-6})
    # x axis: 0.7-12 MeV frame; minor ticks every 0.5 MeV starting at 1.0 MeV
    dx = np.diff(vt)
    sx = float(np.median(dx)) / 0.5  # pt per MeV
    E_of = lambda X: 12.0 - (X_RIGHT - X) / sx  # noqa: E731
    calib = dict(x_left_pt=X_LEFT, x_right_pt=X_RIGHT, pt_per_MeV=sx, E_left=E_of(X_LEFT), tick_spacing_sd_pt=float(np.std(dx)))
    # panel a: y from 0 at bottom frame; minor ticks every 10 events / 40 keV
    hta = sorted({round(t[1].y, 3) for t in ticks if abs(t[1].y - t[2].y) < 1e-6 and panels[0][0] - 0.1 <= t[1].y <= panels[0][1] + 0.1})
    sya = float(np.median(np.diff(hta))) / 10.0
    Ya0 = panels[0][1]
    Na = lambda Y: (Ya0 - Y) / sya  # noqa: E731
    # panel b: +-3 sigma frame, centre = 0
    yb_c = 0.5 * (panels[1][0] + panels[1][1])
    syb = (panels[1][1] - panels[1][0]) / 6.0
    Rb = lambda Y: (yb_c - Y) / syb  # noqa: E731
    # panel c: minor ticks every 0.2, 0 at the bottom frame
    htc = sorted({round(t[1].y, 3) for t in ticks if abs(t[1].y - t[2].y) < 1e-6 and panels[2][0] - 0.1 <= t[1].y <= panels[2][1] + 0.1})
    syc = float(np.median(np.diff(htc))) / 0.2
    Rc = lambda Y: (panels[2][1] - Y) / syc  # noqa: E731
    calib.update(panel_a=dict(y0_pt=Ya0, pt_per_event_per_40keV=sya), panel_b=dict(y0_pt=yb_c, pt_per_sigma=syb),
                 panel_c=dict(y0_pt=panels[2][1], pt_per_unit=syc))

    # ---------------- coordinate quantum
    allc = np.array([v for x in dr for it in x["items"] for p in it[1:] if hasattr(p, "x") for v in (p.x, p.y)])
    frac = np.abs(allc * 1e4 - np.round(allc * 1e4))
    quantum = 1e-4 if np.max(frac) < 0.02 else 1e-3  # check of the writer's precision
    q_pt = 0.5 * quantum  # half a quantum: rounding error of one coordinate

    # ---------------- panel a data
    mk = [x for x in dr if x["type"] == "fs" and len(x["items"]) == 8 and close(x.get("fill"), (0, 0, 0))]
    cen = np.array([[(x["rect"].x0 + x["rect"].x1) / 2, (x["rect"].y0 + x["rect"].y1) / 2] for x in mk])
    eb = [x for x in dr if x["type"] == "s" and round(x["width"], 2) == 0.5 and close(x.get("color"), (0, 0, 0))]
    segs = np.array([[it[1].x, it[1].y, it[2].x, it[2].y] for x in eb for it in x["items"]])
    hseg = segs[np.abs(segs[:, 1] - segs[:, 3]) < 1e-6]
    vseg = segs[np.abs(segs[:, 0] - segs[:, 2]) < 1e-6]
    legend_x = None
    rows = []
    for hx in hseg:
        xl, xr, y = min(hx[0], hx[2]), max(hx[0], hx[2]), hx[1]
        if y > panels[0][1] or y < panels[0][0]:
            continue
        xc = 0.5 * (xl + xr)
        m = cen[(np.abs(cen[:, 0] - xc) < 0.05) & (np.abs(cen[:, 1] - y) < 0.05)]
        v = vseg[(np.abs(vseg[:, 0] - xc) < 0.05) & (np.minimum(vseg[:, 1], vseg[:, 3]) <= y + 0.05) & (np.maximum(vseg[:, 1], vseg[:, 3]) >= y - 0.05)]
        if len(m) != 1 or len(v) != 1:
            continue
        rows.append(dict(xl=xl, xr=xr, y=y, ytop=min(v[0][1], v[0][3]), ybot=max(v[0][1], v[0][3])))
    rows.sort(key=lambda r: r["xl"])
    # the legend entry has a marker + bars but sits away from the data sequence: drop any row whose
    # bin is not contiguous with the others
    keep = []
    for r in rows:
        if keep and abs(r["xl"] - keep[-1]["xr"]) > 0.05 and not any(abs(r["xl"] - k["xr"]) < 0.05 for k in rows):
            legend_x = r["xl"]
            continue
        keep.append(r)
    seq = [keep[0]]
    for r in keep[1:]:
        if abs(r["xl"] - seq[-1]["xr"]) < 0.05:
            seq.append(r)
    if len(seq) != 156:
        sys.exit(f"found {len(seq)} contiguous bins, expected 156")
    E_lo = np.array([E_of(r["xl"]) for r in seq])
    E_hi = np.array([E_of(r["xr"]) for r in seq])
    E_lo_r, E_hi_r = np.round(E_lo, 3), np.round(E_hi, 3)
    w = E_hi_r - E_lo_r
    Xc = np.array([0.5 * (r["xl"] + r["xr"]) for r in seq])
    per40 = np.array([Na(r["y"]) for r in seq])
    up = np.array([Na(r["ytop"]) for r in seq]) - per40
    dn = per40 - np.array([Na(r["ybot"]) for r in seq])
    scale = w / 0.04
    N_marker = per40 * scale
    N_err = (0.5 * (up + dn) * scale) ** 2
    N = np.round(N_marker)
    n_unc_marker = q_pt / sya * scale * np.sqrt(2)  # marker centre + axis origin
    # ---------------- curves (events per 40 keV -> per bin)
    curves = {}
    for name, (typ, col, nitems) in COLORS.items():
        cand = [x for x in dr if x["type"] == typ and close(x.get("color"), col, 0.01) and len(x["items"]) > 20 and x["rect"].y1 <= panels[0][1] + 0.1]
        if nitems is not None:
            cand = [x for x in cand if len(x["items"]) == nitems]
        if len(cand) != 1:
            sys.exit(f"curve {name}: {len(cand)} candidates")
        curves[name] = Na(eval_at(polyline(cand[0]), Xc)) * scale
    # ---------------- panel b residuals
    bm = cen[(cen[:, 1] > panels[1][0] - 1) & (cen[:, 1] < panels[1][1] + 1)]
    resid = np.full(156, np.nan)
    for i, x in enumerate(Xc):
        j = np.where(np.abs(bm[:, 0] - x) < 0.05)[0]
        if len(j) == 1:
            resid[i] = Rb(bm[j[0], 1])
    # ---------------- panel c ratio
    blue = (0.157, 0.220, 0.933)
    cm = [x for x in dr if x["type"] == "fs" and len(x["items"]) == 8 and close(x.get("fill"), blue, 0.01)]
    cc = np.array([[(x["rect"].x0 + x["rect"].x1) / 2, (x["rect"].y0 + x["rect"].y1) / 2] for x in cm])
    cv = [x["items"][0] for x in dr if x["type"] == "s" and close(x.get("color"), blue, 0.01) and len(x["items"]) == 1]
    cvs = np.array([[a[1].x, a[1].y, a[2].x, a[2].y] for a in cv])
    cvs = cvs[np.abs(cvs[:, 0] - cvs[:, 2]) < 1e-6]
    ratio = np.full(156, np.nan)
    ratio_err = np.full(156, np.nan)
    for i, x in enumerate(Xc):
        j = np.where(np.abs(cc[:, 0] - x) < 0.05)[0]
        if len(j) == 1:
            ratio[i] = Rc(cc[j[0], 1])
            k = np.where(np.abs(cvs[:, 0] - x) < 0.05)[0]
            if len(k) >= 1:
                ratio_err[i] = 0.5 * abs(Rc(cvs[k[0], 1]) - Rc(cvs[k[0], 3]))
    pc = [x for x in dr if x["type"] == "s" and close(x.get("color"), (0, 0, 0)) and len(x["items"]) > 100 and x["rect"].y0 > panels[2][0] - 1]
    pred_ratio = eval_at(polyline(pc[0]), Xc) if len(pc) == 1 else np.full(156, np.nan)
    pred_ratio = Rc(pred_ratio)

    # ---------------- consistency checks
    bkg = sum(curves[k] for k in ("Li9He8", "Geonu", "WorldRea", "BiPo", "OtherBkg"))
    checks = dict(
        n_bins=156, E_range=[float(E_lo_r[0]), float(E_hi_r[-1])], contiguous=bool(np.allclose(E_hi_r[:-1], E_lo_r[1:])),
        widths_MeV=sorted({float(x) for x in np.round(w, 3)}),
        counts_integral_max_dev_marker=float(np.max(np.abs(N_marker - N))),
        counts_from_errorbar_max_abs_dev=float(np.max(np.abs(N_err - N))),
        counts_from_errorbar_agree_fraction=float(np.mean(np.abs(N_err - N) < 0.5)),
        total_counts=int(N.sum()), published_total=8294,
        best_fit_minus_signal_minus_bkg_max_abs=float(np.nanmax(np.abs(curves["best_fit"] - curves["signal"] - bkg))),
        best_fit_total=float(np.nansum(curves["best_fit"])), signal_total=float(np.nansum(curves["signal"])),
        residual_panel_b_vs_a_max_abs=float(np.nanmax(np.abs(resid - (N - curves["best_fit"]) / np.sqrt(np.maximum(N, 1))))),
        residual_panel_b_vs_a_rms=float(np.sqrt(np.nanmean((resid - (N - curves["best_fit"]) / np.sqrt(np.maximum(N, 1))) ** 2))),
        ratio_panel_c_vs_a_max_abs=float(np.nanmax(np.abs(ratio - (N - bkg) / curves["nonosc"]))),
        n_resid_found=int(np.sum(np.isfinite(resid))), n_ratio_found=int(np.sum(np.isfinite(ratio))),
        legend_marker_dropped_at_pt=legend_x)
    os.makedirs(DIR, exist_ok=True)
    cols = ["E_lo", "E_hi", "E_c", "width", "N_obs", "N_obs_from_marker", "N_obs_from_errorbar", "stat_err_up", "stat_err_dn",
            "N_marker_xunc", "Npred_best_fit", "Npred_signal", "Npred_unosc", "Npred_9Li8He", "Npred_Geonu", "Npred_WorldRea",
            "Npred_Bipo", "Npred_OtherBkg", "curve_xunc", "resid_panel_b", "resid_xunc", "ratio_panel_c", "ratio_err_panel_c",
            "ratio_pred_panel_c", "ratio_xunc"]
    data = np.column_stack([E_lo_r, E_hi_r, 0.5 * (E_lo_r + E_hi_r), w, N, N_marker, N_err, up * scale, dn * scale, n_unc_marker,
                            curves["best_fit"], curves["signal"], curves["nonosc"], curves["Li9He8"], curves["Geonu"],
                            curves["WorldRea"], curves["BiPo"], curves["OtherBkg"], q_pt / sya * scale * np.sqrt(2),
                            resid, np.full(156, q_pt / syb * np.sqrt(2)), ratio, ratio_err, pred_ratio, np.full(156, q_pt / syc * np.sqrt(2))])
    hdr = ("JUNO 207.2-day prompt spectrum, extracted from the VECTOR graphics of Fig. 3, arXiv:2609.37895v2 (CC BY 4.0, "
           "JUNO Collaboration). PDF SHA-256 " + PDF_SHA256 + ". Script scripts/extract_fig3.py. Counts and curves per bin "
           "(full 207.2-day exposure); *_xunc = extraction (coordinate-precision) uncertainty in the column's units. "
           "Curves are post-fit values read at bin centres.\n" + ",".join(cols))
    np.savetxt(os.path.join(DIR, "fig3_extracted.csv"), data, delimiter=",", header=hdr, fmt="%.6g")
    json.dump(dict(pdf=os.path.relpath(PDF, ROOT), pdf_sha256=PDF_SHA256, page_index=PAGE, method="PyMuPDF get_drawings (vector paths); no rasterisation",
                   coordinate_quantum_pt=quantum, calibration=calib, checks=checks),
              open(os.path.join(DIR, "fig3_extraction.json"), "w"), indent=1)
    print(json.dumps(checks, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
