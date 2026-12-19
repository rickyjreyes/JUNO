"""Three-flavour reactor electron-antineutrino survival probability.

Two independent implementations are provided and cross-checked in the tests:

* ``pee_vacuum``: closed-form three-flavour vacuum formula.
* ``pee_matter``: numerical diagonalisation of the full 3x3 Hamiltonian with a
  constant-density MSW potential (antineutrino sign).  With ``density=0`` it is
  an independent numerical evaluation of the vacuum formula.

Units: Δm² in eV², baseline L in metres, energy E in MeV.
"""
from __future__ import annotations

import numpy as np

K_OSC = 1.266932  # Δ = K_OSC * Δm²[eV²] * L[m] / E[MeV]
# Matter potential: A = 2*sqrt(2)*G_F*N_e*E = 1.5236e-4 eV² * (Ye*rho[g/cm3]) * E[GeV]
A_MATTER_COEFF = 1.5236e-4

# Literature reference values used for SYNTHETIC simulation truth only.
# sin2_th12 and dm2_21: JUNO first result (normal ordering), as quoted in the
# collaboration's NuPhys-2026 talk (Zenodo 19764302); dm2_31 and sin2_th13: PDG-2024-like.
REFERENCE = dict(sin2_th12=0.3092, sin2_th13=0.0220, dm2_21=7.50e-5, dm2_31=2.530e-3)


def pee_vacuum(E, L, sin2_th12, sin2_th13, dm2_21, dm2_31):
    E = np.asarray(E, float)
    dm2_32 = dm2_31 - dm2_21
    c13sq = 1.0 - sin2_th13
    s2_2th12 = 4.0 * sin2_th12 * (1.0 - sin2_th12)
    s2_2th13 = 4.0 * sin2_th13 * c13sq
    d21 = K_OSC * dm2_21 * L / E
    d31 = K_OSC * dm2_31 * L / E
    d32 = K_OSC * dm2_32 * L / E
    return (1.0 - c13sq**2 * s2_2th12 * np.sin(d21) ** 2
            - s2_2th13 * ((1.0 - sin2_th12) * np.sin(d31) ** 2 + sin2_th12 * np.sin(d32) ** 2))


def pmns_real(sin2_th12, sin2_th13, sin2_th23=0.5):
    """Real PMNS matrix (the Dirac phase does not enter P_ee)."""
    s12, s13, s23 = np.sqrt([sin2_th12, sin2_th13, sin2_th23])
    c12, c13, c23 = np.sqrt([1 - sin2_th12, 1 - sin2_th13, 1 - sin2_th23])
    R23 = np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]])
    R13 = np.array([[c13, 0, s13], [0, 1, 0], [-s13, 0, c13]])
    R12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]])
    return R23 @ R13 @ R12


def pee_matter(E, L, sin2_th12, sin2_th13, dm2_21, dm2_31, density=2.45, ye=0.5):
    """Constant-density survival probability for antineutrinos (numerical)."""
    E = np.atleast_1d(np.asarray(E, float))
    U = pmns_real(sin2_th12, sin2_th13)
    M0 = U @ np.diag([0.0, dm2_21, dm2_31]) @ U.T  # eV²
    A = -A_MATTER_COEFF * ye * density * (E * 1e-3)  # antineutrino: V -> -V
    M = np.broadcast_to(M0, (E.size, 3, 3)).copy()
    M[:, 0, 0] += A
    w, V = np.linalg.eigh(M)  # effective m² and mixing
    phase = 2.0 * K_OSC * w * L / E[:, None]
    amp = (V[:, 0, :] ** 2 * np.exp(-1j * phase)).sum(axis=1)
    return np.abs(amp) ** 2
