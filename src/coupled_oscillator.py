"""2×2 coupled-oscillator model for cross-checking TMM Rabi splitting."""

from __future__ import annotations

import numpy as np
from numpy.linalg import eigvals


def hopfield_matrix(
    E_c: float,
    E_x: float,
    g: float,
    kappa: float = 0.0,
    gamma_x: float = 0.0,
) -> np.ndarray:
    
    """Non-Hermitian Hopfield matrix in the (photon, exciton) basis.

        [[ E_c - i κ/2,  g ],
         [ g,  E_x - i γ/2 ]]

    Note on linewidth convention: κ, γ here are FWHM energy linewidths
    (same units as E). ASSUMPTION: matches common polariton literature;
    Fredrik used γ on the diagonal without the 1/2 in some places — compare
    carefully when cross-checking his 12×12 output.
    """
    
    return np.array(
        [
            [E_c - 0.5j * kappa, g],
            [g, E_x - 0.5j * gamma_x],
        ],
        dtype=complex,
    )


def polariton_energies(
    E_c: float,
    E_x: float,
    g: float,
    kappa: float = 0.0,
    gamma_x: float = 0.0,
) -> np.ndarray:
    """Return sorted real parts of polariton eigenvalues (LP, UP)."""
    ev = eigvals(hopfield_matrix(E_c, E_x, g, kappa, gamma_x))
    return np.sort(np.real(ev))


def vacuum_rabi_from_f(f_eV2: float, eps_b: float) -> float:
    """Bulk estimate ħΩ ≈ √(f / ε_b) for a filled cavity (order of magnitude)."""
    return float(np.sqrt(f_eV2 / eps_b))


def anticrossing_branches(
    E_c_array: np.ndarray,
    E_x: float,
    g: float,
    kappa: float = 0.0,
    gamma_x: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    lp = np.zeros_like(E_c_array, dtype=float)
    up = np.zeros_like(E_c_array, dtype=float)
    for i, Ec in enumerate(E_c_array):
        e = polariton_energies(Ec, E_x, g, kappa, gamma_x)
        lp[i], up[i] = e[0], e[1]
    return lp, up
