"""Reactor antineutrino flux and IBD cross section (SYNTHETIC-SIMULATION INPUTS).

The coefficients below are literature parametrisations recorded from memory of the
cited papers and NOT re-verified against the originals in this session (the hosts were
not reachable). They are used only to build labelled synthetic spectra for
injection/recovery, null calibration and power studies. They never enter the scoring
of experimental data. An experimental analysis must use the official JUNO reactor
prediction and response instead.
"""
from __future__ import annotations

import numpy as np

M_E = 0.51099895
DELTA_NP = 1.29333
PROMPT_OFFSET = DELTA_NP - M_E  # E_dep ≈ E_nu - 0.782 MeV (neutron recoil neglected)

# exp(sum a_p E^(p-1)) per fission per MeV.  235U, 239Pu, 241Pu: Huber (2011);
# 238U: Mueller et al. (2011).  [unverified-in-session literature values]
HM_COEFF = {
    "U235": [4.367, -4.577, 2.100, -5.294e-1, 6.186e-2, -2.777e-3],
    "U238": [4.833e-1, 1.927e-1, -1.283e-1, -6.762e-3, 2.233e-3, -1.536e-4],
    "Pu239": [4.757, -5.392, 2.563, -6.596e-1, 7.820e-2, -3.536e-3],
    "Pu241": [2.990, -2.882, 1.278, -3.343e-1, 3.905e-2, -1.754e-3],
}
FISSION_FRACTION = {"U235": 0.564, "U238": 0.076, "Pu239": 0.304, "Pu241": 0.056}
ENERGY_PER_FISSION = {"U235": 202.36, "U238": 205.99, "Pu239": 211.12, "Pu241": 214.26}

# Design-level reactor cores near JUNO (thermal power GW, baseline km).  JUNO Yellow
# Book (J. Phys. G 43 (2016) 030401)-like values; synthetic use only.
CORES = [
    (2.9, 52.75), (2.9, 52.84), (2.9, 52.42), (2.9, 52.51), (2.9, 52.12), (2.9, 52.21),  # Yangjiang
    (4.6, 52.76), (4.6, 52.63),  # Taishan (two operating cores)
    (17.4, 215.0),  # Daya Bay complex
]


def isotope_spectrum(E, iso):
    E = np.asarray(E, float)
    a = HM_COEFF[iso]
    return np.exp(sum(c * E**p for p, c in enumerate(a)))


def mixed_spectrum(E):
    """Antineutrinos per MeV per MeV of thermal energy (fission-fraction weighted)."""
    num = sum(FISSION_FRACTION[i] * isotope_spectrum(E, i) for i in HM_COEFF)
    den = sum(FISSION_FRACTION[i] * ENERGY_PER_FISSION[i] for i in HM_COEFF)
    return num / den


def ibd_cross_section(E_nu):
    """Strumia–Vissani (2003) approximate IBD cross section, cm²."""
    E_nu = np.asarray(E_nu, float)
    Ee = E_nu - DELTA_NP
    out = np.zeros_like(E_nu)
    ok = Ee > M_E
    pe = np.sqrt(Ee[ok] ** 2 - M_E**2)
    lE = np.log(E_nu[ok])
    out[ok] = 1e-43 * pe * Ee[ok] * E_nu[ok] ** (-0.07056 + 0.02018 * lE - 0.001953 * lE**3)
    return out
