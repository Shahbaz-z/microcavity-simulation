"""LEGACY hand-rolled TMM (Born & Wolf / Yeh [E+, E-] convention).

INV0 production optics use ``src.tmm_engine`` (Python ``tmm`` / Byrnes
``coh_tmm``). This module is retained for:
  - the shared ``Layer`` dataclass and polarization type aliases
  - parity checks in ``scripts/inv0_engine_swap.py``
  - older Phase 1 / Phase A scripts until they are migrated

Do not add new design physics here.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, Sequence

import numpy as np

Polarization = Literal["TE", "TM"]


def snell_cos(n_i: complex, n_j: complex, cos_i: complex) -> complex:
    """cos θ_j from Snell's law; branch Im(n_j cos θ_j) ≥ 0 for decaying waves."""
    sin2_i = 1.0 - cos_i**2
    sin2_j = (n_i / n_j) ** 2 * sin2_i
    cos2_j = 1.0 - sin2_j
    cos_j = np.sqrt(cos2_j)
    # Choose branch so Im(n cos θ) ≥ 0 (passive / decaying into +z)
    ncos = n_j * cos_j
    if np.imag(ncos) < 0:
        cos_j = -cos_j
    return cos_j


def fresnel_rt(
    n_i: complex, n_j: complex, cos_i: complex, cos_j: complex, pol: Polarization
) -> tuple[complex, complex]:
    """Amplitude r, t for a single interface (incident from i → j)."""
    if pol == "TE":
        # s-pol: r = (n_i cos_i - n_j cos_j) / (n_i cos_i + n_j cos_j)
        num_r = n_i * cos_i - n_j * cos_j
        den = n_i * cos_i + n_j * cos_j
        r = num_r / den
        t = 2.0 * n_i * cos_i / den
    else:
        # p-pol: r = (n_j cos_i - n_i cos_j) / (n_j cos_i + n_i cos_j)
        num_r = n_j * cos_i - n_i * cos_j
        den = n_j * cos_i + n_i * cos_j
        r = num_r / den
        t = 2.0 * n_i * cos_i / den
    return r, t


def interface_matrix(
    n_i: complex, n_j: complex, cos_i: complex, cos_j: complex, pol: Polarization
) -> np.ndarray:
    r, t = fresnel_rt(n_i, n_j, cos_i, cos_j, pol)
    return (1.0 / t) * np.array([[1.0, r], [r, 1.0]], dtype=complex)


def propagation_matrix(n: complex, d_nm: float, cos_theta: complex, lambda_nm: float) -> np.ndarray:
    """Phase matrix for a layer of thickness d (nm) at vacuum wavelength λ (nm)."""
    phi = 2.0 * np.pi * n * d_nm * cos_theta / lambda_nm
    return np.array([[np.exp(-1j * phi), 0.0], [0.0, np.exp(+1j * phi)]], dtype=complex)


@dataclass
class Layer:
    """One homogeneous slab. Incident medium and exit medium have d=None (semi-infinite)."""

    n: complex
    d_nm: float | None  # None => semi-infinite cladding (no propagation matrix)


def multilayer_rt(
    layers: Sequence[Layer],
    lambda_nm: float,
    theta0_deg: float = 0.0,
    pol: Polarization = "TE",
) -> tuple[complex, complex, float, float]:
    """Compute complex r, t and power R, T for a multilayer.

    `layers[0]` and `layers[-1]` must be semi-infinite (d_nm is None).
    Intermediate layers need finite d_nm.
    """
    if len(layers) < 2:
        raise ValueError("Need at least incident + exit media")
    if layers[0].d_nm is not None or layers[-1].d_nm is not None:
        raise ValueError("First and last layers must be semi-infinite (d_nm=None)")

    theta0 = np.deg2rad(theta0_deg)
    n0 = layers[0].n
    # cos θ0 in incident medium (real angle assumed in air/vacuum)
    cos0 = np.cos(theta0) + 0j

    # Walk interfaces: accumulate M such that [E0+, E0-] = M [EN+, EN-]
    # with EN- = 0 ⇒ r = M10/M00, t = 1/M00
    M = np.eye(2, dtype=complex)
    cos_i = cos0
    n_i = n0

    for j in range(1, len(layers)):
        n_j = layers[j].n
        cos_j = snell_cos(n_i, n_j, cos_i)
        M = M @ interface_matrix(n_i, n_j, cos_i, cos_j, pol)
        if layers[j].d_nm is not None:
            M = M @ propagation_matrix(n_j, layers[j].d_nm, cos_j, lambda_nm)
            # After propagation we are still in medium j, ready for next interface
            n_i = n_j
            cos_i = cos_j
        else:
            # Exit medium: stop after interface
            n_i = n_j
            cos_i = cos_j

    r = M[1, 0] / M[0, 0]
    t = 1.0 / M[0, 0]
    R = float(np.abs(r) ** 2)

    # Power transmittance
    n_in = layers[0].n
    n_out = layers[-1].n
    cos_in = np.cos(theta0) + 0j
    cos_out = snell_cos(n_in, n_out, cos_in)
    if pol == "TE":
        flux_ratio = np.real(n_out * cos_out) / np.real(n_in * cos_in)
    else:
        flux_ratio = np.real(np.conj(n_out) * cos_out) / np.real(np.conj(n_in) * cos_in)
    T = float(np.real(flux_ratio) * np.abs(t) ** 2)
    return r, t, R, T


def spectrum(
    layers_fn,
    energies_eV: np.ndarray,
    theta0_deg: float = 0.0,
    pol: Polarization = "TE",
) -> dict[str, np.ndarray]:
    """Evaluate R,T vs energy. `layers_fn(E_eV) -> list[Layer]`."""
    from .constants import HC_EV_NM

    R = np.zeros_like(energies_eV, dtype=float)
    T = np.zeros_like(energies_eV, dtype=float)
    r_c = np.zeros_like(energies_eV, dtype=complex)
    t_c = np.zeros_like(energies_eV, dtype=complex)
    for i, E in enumerate(energies_eV):
        lam = HC_EV_NM / E
        layers = layers_fn(E)
        r, t, Rv, Tv = multilayer_rt(layers, lam, theta0_deg, pol)
        r_c[i], t_c[i], R[i], T[i] = r, t, Rv, Tv
    return {"E_eV": energies_eV, "R": R, "T": T, "r": r_c, "t": t_c, "A": 1.0 - R - T}


def spectrum_wavelength(
    layers_fn,
    lambda_nm: np.ndarray,
    theta0_deg: float = 0.0,
    pol: Polarization = "TE",
) -> dict[str, np.ndarray]:
    """Evaluate R,T vs wavelength. `layers_fn(lambda_nm) -> list[Layer]`.

    Preferred for Phase A benchmarks that share the paper's λ-axes.
    """
    from .constants import HC_EV_NM

    R = np.zeros_like(lambda_nm, dtype=float)
    T = np.zeros_like(lambda_nm, dtype=float)
    r_c = np.zeros_like(lambda_nm, dtype=complex)
    t_c = np.zeros_like(lambda_nm, dtype=complex)
    for i, lam in enumerate(lambda_nm):
        layers = layers_fn(float(lam))
        r, t, Rv, Tv = multilayer_rt(layers, float(lam), theta0_deg, pol)
        r_c[i], t_c[i], R[i], T[i] = r, t, Rv, Tv
    return {
        "lambda_nm": lambda_nm,
        "E_eV": HC_EV_NM / lambda_nm,
        "R": R,
        "T": T,
        "r": r_c,
        "t": t_c,
        "A": 1.0 - R - T,
    }
