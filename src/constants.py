"""Paths and Orfanakis / Phase-A stack parameters (eV / nm).

Phase A replaces Phase-1 demo geometry with the Nat. Mater. 2022 cavity. - Orfanakis data - sz
DBR Sellmeier tables are still missing — SiO2/Ta2O5 constants from Fredrik
are retained and validated against FigS1 calculated DBR spectra.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------
# Project roots
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]
KONST_DATA = PROJECT_ROOT / "Konstantinos files" / "Data"
FREDRIK_DATA = PROJECT_ROOT / "Frederick files" / "Data"

# ---------------------------------------------------------------------------
# Units
# ---------------------------------------------------------------------------
HBAR_C_EV_NM = 197.3269718
HC_EV_NM = 1239.84193

# ---------------------------------------------------------------------------
# Cu2O background / Rydberg (literature)
# ---------------------------------------------------------------------------
EPS_B = 7.5  # Phase-1 placeholder; Phase B will fit against FigS7 / absorption
E_GAP_EV = 2.17208
RY_STAR_EV = 0.092
QUANTUM_DEFECT = 0.0


def rydberg_energy(
    n: int, eg: float = E_GAP_EV, ry: float = RY_STAR_EV, delta: float = QUANTUM_DEFECT
) -> float:
    return eg - ry / (n - delta) ** 2


# Phase-1 single-exciton leftovers (superseded by FigS7 tables in Phase A)
GAMMA_N2_EV = 0.0029296033247892105
E_N2_EV = rydberg_energy(2)
OMEGA_TARGET_EV = 0.005
F_N2_EV2 = EPS_B * OMEGA_TARGET_EV**2

# ---------------------------------------------------------------------------
# DBR materials (ASSUMPTION until Sellmeier tables arrive)
# ---------------------------------------------------------------------------
N_SIO2 = 1.46
N_TA2O5 = 2.10
DBR_EXTINCTION_K = 0.0
N_SIO2_C = N_SIO2 + 1j * DBR_EXTINCTION_K
N_TA2O5_C = N_TA2O5 + 1j * DBR_EXTINCTION_K
N_SUBSTRATE = N_SIO2
N_AIR = 1.0

D_L_NM = 98.9  # SiO2 quarter-wave (nm) — Fredrik / typical lab design
D_H_NM = 67.6  # Ta2O5 quarter-wave (nm)
LAMBDA_DESIGN_NM = 575.0

# ---------------------------------------------------------------------------
# Orfanakis 2022 cavity (Phase A defaults)
# ---------------------------------------------------------------------------
# FigS1: separate 10-pair and 13-pair DBR spectra. Transmission geometry usually
# couples through the lower-R (fewer-pair) mirror → N_top=10, N_bottom=13.
# Orientation was fixed in Phase A (figures/phaseA/chosen_orientation.txt); INV0 reuses it.
N_DBR_TOP = 10
N_DBR_BOTTOM = 13
N_DBR_PAIRS = N_DBR_TOP  # backward-compat alias used by older Phase-1 scripts - this needs to be checked that we are definitely using correct dbr pairs.
N_DBR_PAIRS_FREDRIK = 16

# Fig2 thickness_axis = 33010 nm (single value); Fig3 sweeps ~32921–33057 nm
L_CU2O_NM = 33010.0
L_CU2O_NM_FREDRIK = 96 * 320  # Fredrik's older value, kept for reference

# ---------------------------------------------------------------------------
# Measured couplings / linewidths from Orfanakis Fig5 + FigS6 (n = 2..6)
# ---------------------------------------------------------------------------
# G_n from Fig5-Gn(n).ipynb (meV) — primary experimental target for Phase A
G_N_MEV = np.array([1.0079311866145328, 0.5973066743777407, 0.4143047600214761,
                    0.2507618705134506, 0.1262337183742355])
G_N_ERR_MEV = np.array([0.011371641576649957, 0.006658576701038496, 0.006122117419191036,
                        0.0052997987981376, 0.005537591204285586])
N_RANGE = np.arange(2, 7)

# FigS6 notebook (spectrometer-broadening corrected), energies in meV
KAPPA_N_MEV = np.array([1.883, 1.902, 1.852, 1.834, 1.772])  # cavity κ at each n
GAMMA_N_MEV = np.array([2.750, 0.789, 0.363, 0.211, 0.142])  # exciton Γ_n
FANO_Q_N = np.array([-0.251, -0.240, -0.212, -0.198, -0.173])
G_N_FIT_MEV = np.array([0.92, 0.61, 0.43, 0.26, 0.13])  # FigS6 G1-Fit

# ---------------------------------------------------------------------------
# Data file paths
# ---------------------------------------------------------------------------
PATH_ABS_FREDRIK = FREDRIK_DATA / "AbsCoefficient_Data.txt"
PATH_ABS_HIRES = (
    KONST_DATA / "Supplementary" / "FigS1" / "Cu2O Absorption coefficient high resolution.dat"
)
PATH_ABS_WIDE = (
    KONST_DATA / "Supplementary" / "FigS1" / "Cu2O Absorption coefficient large bandwidth.dat"
)

PATH_NK = {
    "allexciton": KONST_DATA / "Supplementary" / "FigS7" / "Cu2O_allexciton_nkvsnm.dat",
    "Pexciton": KONST_DATA / "Supplementary" / "FigS7" / "Cu2O_Pexciton_nkvsnm.dat",
    "Pexciton_Gamma1S": KONST_DATA / "Supplementary" / "FigS7" / "Cu2O_PexcitonGamma1Sy_nkvsnm.dat",
    "phonon": KONST_DATA / "Supplementary" / "FigS7" / "Cu2O_allphonon_nkvsnm.dat",
}

PATH_DBR_CALC = (
    KONST_DATA / "Supplementary" / "FigS1" / "DBR 10and13 pair calculated transmission spectrum.dat"
)
PATH_DBR_EXP_10 = (
    KONST_DATA / "Supplementary" / "FigS1" / "DBR 10 pair experimental transmission spectrum.dat"
)
PATH_DBR_EXP_13 = (
    KONST_DATA / "Supplementary" / "FigS1" / "DBR 13 pair experimental transmission spectrum.dat"
)

PATH_FIG2 = KONST_DATA / "Fig2" / "k-space_data-Simulations"
PATH_FIG3 = KONST_DATA / "Fig3" / "real-space_data-Simulations"
PATH_CAV_LINES = {
    2: KONST_DATA / "Fig3" / "Cav_line_n2.txt",
    3: KONST_DATA / "Fig3" / "Cav_line_n3.txt",
    45: KONST_DATA / "Fig3" / "Cav_line_n45.txt",
    6: KONST_DATA / "Fig3" / "Cav_line_n6.txt",
}
