"""Load Orfanakis / Fredrik data files into NumPy arrays."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import interp1d

from .constants import (
    HC_EV_NM,
    PATH_ABS_FREDRIK,
    PATH_ABS_HIRES,
    PATH_DBR_CALC,
    PATH_DBR_EXP_10,
    PATH_DBR_EXP_13,
    PATH_FIG2,
    PATH_FIG3,
    PATH_NK,
    PATH_CAV_LINES,
)


@dataclass
class TabulatedIndex:
    """Complex refractive index n(λ) interpolated from a FigS7-style table.

    File format (confirmed against Fredrik's loader and table values):
        column 0: wavelength (nm)
        column 1: n − 3   (so n = 3 + col1)
        column 2: k = Im(n)
    """

    lambda_nm: np.ndarray
    n_real: np.ndarray
    k: np.ndarray
    name: str = ""

    def __post_init__(self) -> None:
        self._n_re = interp1d(
            self.lambda_nm, self.n_real, kind="linear",
            bounds_error=False, fill_value=(self.n_real[0], self.n_real[-1]),
        )
        self._k = interp1d(
            self.lambda_nm, self.k, kind="linear",
            bounds_error=False, fill_value=(self.k[0], self.k[-1]),
        )

    def n(self, lambda_nm: float | np.ndarray) -> complex | np.ndarray:
        """Return complex n = n_real + 1j k at wavelength(s) in nm."""
        lam = np.asarray(lambda_nm, dtype=float)
        out = self._n_re(lam) + 1j * self._k(lam)
        # Passive(n) ≥ 0 for passive media
        out = np.where(np.imag(out) < 0, np.conj(out), out)
        if np.ndim(lambda_nm) == 0:
            return complex(out)
        return out

    def n_from_energy(self, E_eV: float | np.ndarray) -> complex | np.ndarray:
        return self.n(HC_EV_NM / np.asarray(E_eV, dtype=float))


def load_nk_table(which: str = "allexciton") -> TabulatedIndex:
    """Load a FigS7 Cu2O n,k table. `which` in PATH_NK keys."""
    path = PATH_NK[which]
    data = np.loadtxt(path)
    return TabulatedIndex(
        lambda_nm=data[:, 0],
        n_real=3.0 + data[:, 1],
        k=data[:, 2],
        name=which,
    )


def load_absorption_fredrik(path: Path | None = None) -> dict[str, np.ndarray]:
    """Fredrik AbsCoefficient_Data.txt: E (eV), alpha (cm^-1)."""
    path = path or PATH_ABS_FREDRIK
    data = np.loadtxt(path, delimiter=",")
    # File descends in energy; sort ascending for interpolators
    order = np.argsort(data[:, 0])
    return {"E_eV": data[order, 0], "alpha_cm_inv": data[order, 1]}


def load_absorption_hires(path: Path | None = None) -> dict[str, np.ndarray]:
    """Orfanakis FigS1 high-resolution absorption: λ (nm), alpha (cm^-1)."""
    path = path or PATH_ABS_HIRES
    data = np.loadtxt(path, delimiter="\t", skiprows=1)
    E = HC_EV_NM / data[:, 0]
    order = np.argsort(E)
    return {
        "lambda_nm": data[order, 0],
        "E_eV": E[order],
        "alpha_cm_inv": data[order, 1],
    }


def load_dbr_calculated(path: Path | None = None) -> dict[str, np.ndarray]:
    """FigS1 calculated DBR transmission for 13-pair and 10-pair mirrors."""
    path = path or PATH_DBR_CALC
    # Header: Wavelength ()nm / Transmission / Transmission
    #         <blank> / 13 pair TRN / 10 pair TRN
    data = np.loadtxt(path, delimiter="\t", skiprows=2)
    return {
        "lambda_nm": data[:, 0],
        "T_13": data[:, 1],
        "T_10": data[:, 2],
    }


def load_dbr_experimental(n_pairs: int = 10) -> dict[str, np.ndarray]:
    """FigS1 experimental DBR intensity spectrum (not absolute T)."""
    path = PATH_DBR_EXP_10 if n_pairs == 10 else PATH_DBR_EXP_13
    data = np.loadtxt(path, delimiter="\t", skiprows=1)
    return {"lambda_nm": data[:, 0], "intensity": data[:, 1]}


@dataclass
class Fig2Maps:
    lambda_nm: np.ndarray
    theta_deg: np.ndarray
    thickness_nm: float
    R_TE: np.ndarray  # shape (n_lambda, n_theta)
    T_TE: np.ndarray


def load_fig2_maps(path: Path | None = None) -> Fig2Maps:
    """Orfanakis Fig2 k-space simulation outputs (their TMM engine)."""
    path = path or PATH_FIG2
    lam = np.atleast_1d(np.loadtxt(path / "Wavelength_axis.dat"))
    theta = np.atleast_1d(np.loadtxt(path / "theta_axis.dat"))
    thick = float(np.loadtxt(path / "thickness_axis.dat"))
    R = np.loadtxt(path / "Refl_TEdata.dat")
    T = np.loadtxt(path / "Transm_TEdata.dat")
    if R.shape != (lam.size, theta.size):
        raise ValueError(f"Fig2 R shape {R.shape} != ({lam.size}, {theta.size})")
    return Fig2Maps(lam, theta, thick, R, T)


@dataclass
class Fig3Maps:
    lambda_nm: np.ndarray
    thickness_nm: np.ndarray
    T: np.ndarray  # shape (n_lambda, n_thickness)


def load_fig3_maps(path: Path | None = None) -> Fig3Maps:
    """Orfanakis Fig3 real-space (thickness-tuned) simulation outputs."""
    path = path or PATH_FIG3
    lam = np.atleast_1d(np.loadtxt(path / "Wavelength_axis.dat"))
    thick = np.atleast_1d(np.loadtxt(path / "thickness_axis.dat"))
    T = np.loadtxt(path / "Transmd_data.dat")
    if T.shape != (lam.size, thick.size):
        raise ValueError(f"Fig3 T shape {T.shape} != ({lam.size}, {thick.size})")
    return Fig3Maps(lam, thick, T)


def load_cavity_line(n_key: int = 2) -> dict[str, np.ndarray]:
    """Fig3 Cav_line_n*.txt: tracked polariton locus (E_eV, L_nm)."""
    path = PATH_CAV_LINES[n_key]
    data = np.loadtxt(path, delimiter=",")
    return {"E_eV": data[:, 0], "L_nm": data[:, 1]}
