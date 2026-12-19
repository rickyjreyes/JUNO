import hashlib
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAPERS = {
    "Reyes_2025_JUNO_WCT_ghost_mode_zenodo17715872_v2025-11-25.pdf": "dc37dd22d716945debf43153303d4a47ce6d1cca0b23ee91198c02068e09e6c5",
    "Reyes_2025_JUNO_WCT_ghost_mode_zenodo17665280_v2025-11-20.pdf": "07ae984d509f691b2cbebbcde327ba0b3d903b75ab58f20eda6cc8e632f6e2f4",
}


def test_pdf_checksums_unchanged():
    for name, h in PAPERS.items():
        with open(os.path.join(ROOT, "papers", name), "rb") as fh:
            assert hashlib.sha256(fh.read()).hexdigest() == h


def test_supplied_checksum_matches_primary_doi():
    txt = open(os.path.join(ROOT, "papers", "README.md"), encoding="utf-8").read()
    assert "dc37dd22d716945debf43153303d4a47ce6d1cca0b23ee91198c02068e09e6c5" in txt
    assert "Appendix B" in txt and "17665280" in txt
