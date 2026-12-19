#!/usr/bin/env python
"""Independent recomputation of every numerical claim in the historical paper.

The published values below were transcribed from the PDF of Zenodo record 17715872
(SHA-256 dc37dd22...e09e6c5; Tables 1, 2, 3, B.1 and Eqs. 4-6, 19-20, 29, 33, 60-61).
The paper itself is never modified.  Output: results/paper_audit.json.
"""
from __future__ import annotations

import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from juno_wct import paper  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# (E, sigma_l, k_max, A_min[%], flag) as printed in Table 3 (superset of Tables 1 and 2)
TABLE3 = [
    (0.5, 0.0484, 24.3, 2.39, "No"), (0.7, 0.0417, 28.2, 2.10, "No"), (0.8, 0.0392, 30.0, 1.99, "No"),
    (0.9, 0.0371, 31.7, 1.93, "No"), (1.0, 0.0345, 34.1, 1.90, "No (marginal)"), (1.2, 0.0318, 37.0, 1.84, "Yes (barely)"),
    (1.5, 0.0287, 41.0, 1.77, "Yes"), (2.0, 0.0254, 46.4, 1.71, "Yes"), (2.5, 0.0232, 50.7, 1.68, "Yes"),
    (3.0, 0.0215, 54.7, 1.65, "Yes"), (3.5, 0.0203, 58.1, 1.64, "Yes"), (4.0, 0.0193, 61.0, 1.62, "Yes"),
    (5.0, 0.0178, 66.0, 1.60, "Yes"), (6.0, 0.0168, 70.2, 1.59, "Yes"), (7.0, 0.0160, 73.6, 1.58, "Yes"),
    (8.0, 0.0154, 76.6, 1.57, "Yes"), (9.0, 0.0149, 79.2, 1.57, "Yes"), (10.0, 0.0145, 81.5, 1.56, "Yes"),
    (11.0, 0.0142, 82.9, 1.56, "Yes"), (12.0, 0.0139, 84.6, 1.56, "Yes"),
]
TABLE1 = [(1, 0.0345, 34.1), (2, 0.0254, 46.4), (3, 0.0215, 54.7), (4, 0.0193, 61.0), (5, 0.0178, 66.0),
          (6, 0.0168, 70.2), (8, 0.0154, 76.6), (10, 0.0145, 81.5)]
TABLE_B1 = [(5, 0.01507), (10, 0.01528), (15, 0.01564), (20, 0.01616), (25, 0.01686)]


def main():
    rows = []
    for E, s_pub, k_pub, a_pub, flag in TABLE3:
        s = paper.sigma_log(E)
        k = paper.k_half(E)
        a = paper.minimum_amplitude(E, 20.0, 0.015)
        det = 0.016 >= a
        rows.append(dict(
            E_mev=E, sigma_published=s_pub, sigma_recomputed=round(s, 6), sigma_ok=abs(round(s, 4) - s_pub) < 1e-9,
            kmax_published=k_pub, kmax_recomputed=round(k, 3), kmax_ok=abs(round(k, 1) - k_pub) < 1e-9,
            Amin_published_pct=a_pub, Amin_recomputed_pct=round(100 * a, 4), Amin_ok=abs(round(100 * a, 2) - a_pub) < 1e-9,
            flag_published=flag, detectable_recomputed=bool(det),
            flag_ok=(flag.startswith("Yes") == det)))
    t1 = [dict(E_mev=E, sigma_published=s, sigma_recomputed=round(paper.sigma_log(E), 6), kmax_published=k,
               kmax_recomputed=round(paper.k_half(E), 3), ok=(abs(round(paper.sigma_log(E), 4) - s) < 1e-9 and abs(round(paper.k_half(E), 1) - k) < 1e-9))
          for E, s, k in TABLE1]
    b1 = [dict(k=k, Ag_published=a, Ag_recomputed_sigma0p0193=round(0.015 * math.exp(0.5 * k * k * 0.0193**2), 6),
               Ag_recomputed_exact_sigma=round(0.015 * math.exp(0.5 * k * k * paper.sigma_log(4.0) ** 2), 6),
               ok=abs(round(0.015 * math.exp(0.5 * k * k * 0.0193**2), 5) - a) < 1e-9) for k, a in TABLE_B1]
    crossover = paper.detectability_crossover(20.0, 0.015, 0.016)
    eqs = dict(
        eq4_sigma_1MeV=dict(published=0.0345, recomputed=paper.sigma_log(1.0)),
        eq5_sigma_4MeV=dict(published=0.0193, recomputed=paper.sigma_log(4.0)),
        eq6_sigma_5MeV=dict(published=0.0178, recomputed=paper.sigma_log(5.0)),
        eq19_kmax_1MeV=dict(published=34.1, recomputed=paper.k_half(1.0)),
        eq20_kmax_4MeV=dict(published=61.0, recomputed=paper.k_half(4.0)),
        eq29_Amin_k20_sigma0p02=dict(published=0.016, recomputed=0.015 * math.exp(0.5 * 400 * 0.02**2)),
        eq33_band_3to8MeV_pct=dict(published="1.6 +- 0.1", recomputed=[round(100 * paper.minimum_amplitude(E, 20), 3) for E in (3, 8)]),
        eq25_claim=dict(published="k<=20, sigma~0.02, beta 1.5-2% -> Ag >= 1.5-2%",
                        recomputed_pct=[round(100 * b * math.exp(0.5 * 400 * 0.02**2), 3) for b in (0.015, 0.02)]),
        eq61_range=dict(published=[0.0150, 0.0169], recomputed=[0.015 * math.exp(0.5 * 25 * 0.0193**2), 0.015 * math.exp(0.5 * 625 * 0.0193**2)]),
    )
    summary = dict(
        table3_sigma_mismatches=[r["E_mev"] for r in rows if not r["sigma_ok"]],
        table3_kmax_mismatches=[r["E_mev"] for r in rows if not r["kmax_ok"]],
        table3_Amin_mismatches=[r["E_mev"] for r in rows if not r["Amin_ok"]],
        table3_flag_errors=[r["E_mev"] for r in rows if not r["flag_ok"]],
        table1_mismatches=[r["E_mev"] for r in t1 if not r["ok"]],
        tableB1_mismatches=[r["k"] for r in b1 if not r["ok"]],
        detectability_crossover_mev_published=1.1, detectability_crossover_mev_recomputed=crossover,
    )
    out = dict(data_kind="analytic", source_sha256="dc37dd22d716945debf43153303d4a47ce6d1cca0b23ee91198c02068e09e6c5",
               summary=summary, table3=rows, table1=t1, table_b1=b1, equations=eqs)
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "paper_audit.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
