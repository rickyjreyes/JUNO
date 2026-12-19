"""Load the frozen protocol and build the matching forward models."""
from __future__ import annotations

import hashlib
import json
import os

import numpy as np

from .forward import ForwardModel

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROTOCOL_PATH = os.path.join(ROOT, "protocols", "juno_ghost_mode_v1.json")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_protocol(path=PROTOCOL_PATH):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def kgrid(spec):
    g = spec["k_grid"]
    n = int(round((g["max"] - g["min"]) / g["step"])) + 1
    return np.round(np.linspace(g["min"], g["max"], n), 10)


# Synthetic exposure scenarios (design-like 47 selected IBD/day; see forward.py)
EXPOSURES = {"first_release_like_59.1d": 59.1, "1yr": 365.25, "3yr": 3 * 365.25, "6yr": 6 * 365.25}


def model(days=59.1, convention="deposited", **kw):
    return ForwardModel(days=days, convention=convention, **kw)
