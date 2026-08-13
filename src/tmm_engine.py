"""Production TMM engine: thin adapter over the Python ``tmm`` package (Byrnes).

Uses ``tmm.coh_tmm`` for coherent planar multilayers. The ~33 um Cu2O spacer
must stay coherent so longitudinal modes / FSR remain physical; ``inc_tmm``
is intentionally not used.

Units: wavelengths and thicknesses in **nm**; energies in **eV** (converted
via ``HC_EV_NM``). Polarization: our ``TE``/``TM`` map to package ``s``/``p``.

This module is the INV0 production path. The hand-rolled ``src.tmm`` remains
only for parity / legacy scripts after the INV0 gate.
"""

from __future__ import annotations

from typing import Callable, Sequence

import numpy as np

try:
    from tmm import coh_tmm
except ImportError as exc:  # pragma: no cover
    raise ImportError(
        "The Python 'tmm' package is required. Install with: pip install tmm"
    ) from exc

from .constants import HC_EV_NM
from .tmm import Layer, Polarization

_POL_MAP = {"TE": "s", "TM": "p"}


def layers_to_n_d(layers: Sequence[Layer]) -> tuple[list[complex], list[float]]:
    """Convert our ``Layer`` stack to Byrnes ``(n_list, d_list)``.

    First and last layers must be semi-infinite (``d_nm is None``) and become
    ``inf`` thicknesses in the package convention.
    """
    if len(layers) < 2:
        raise ValueError("Need at least incident + exit media")
    if layers[0].d_nm is not None or layers[-1].d_nm is not None:
        raise ValueError("First and last layers must be semi-infinite (d_nm=None)")

    n_list: list[complex] = []
    d_list: list[float] = []
    for i, layer in enumerate(layers):
        n_list.append(complex(layer.n))
        if i == 0 or i == len(layers) - 1:
            d_list.append(np.inf)
        else:
            if layer.d_nm is None:
                raise ValueError(f"Interior layer {i} must have finite d_nm")
            d_list.append(float(layer.d_nm))
    return n_list, d_list


def coh_rt(
    layers: Sequence[Layer],
    lambda_nm: float,
    theta0_deg: float = 0.0,
    pol: Polarization = "TE",
) -> tuple[complex, complex, float, float]:
    """Complex r, t and power R, T via ``tmm.coh_tmm``.

    Returns ``(r, t, R, T)`` matching the legacy ``multilayer_rt`` signature.
    """
    n_list, d_list = layers_to_n_d(layers)
    th_0 = float(np.deg2rad(theta0_deg))
    out = coh_tmm(_POL_MAP[pol], n_list, d_list, th_0, float(lambda_nm))
    return complex(out["r"]), complex(out["t"]), float(out["R"]), float(out["T"])


def multilayer_rt(
    layers: Sequence[Layer],
    lambda_nm: float,
    theta0_deg: float = 0.0,
    pol: Polarization = "TE",
) -> tuple[complex, complex, float, float]:
    """Alias of ``coh_rt`` — drop-in name for code migrating from ``src.tmm``."""
    return coh_rt(layers, lambda_nm, theta0_deg, pol)


def _run_spectrum(
    lambda_nm: np.ndarray,
    energies_eV: np.ndarray,
    get_layers: Callable[[int], list[Layer]],
    theta0_deg: float,
    pol: Polarization,
    n_jobs: int,
) -> dict[str, np.ndarray]:
    n = len(lambda_nm)
    R = np.zeros(n, dtype=float)
    T = np.zeros(n, dtype=float)
    r_c = np.zeros(n, dtype=complex)
    t_c = np.zeros(n, dtype=complex)

    def _one(i: int) -> tuple[int, complex, complex, float, float]:
        lam = float(lambda_nm[i])
        layers = get_layers(i)
        r, t, Rv, Tv = coh_rt(layers, lam, theta0_deg, pol)
        return i, r, t, Rv, Tv

    if n_jobs == 1 or n < 8:
        results = [_one(i) for i in range(n)]
    else:
        from joblib import Parallel, delayed

        results = Parallel(n_jobs=n_jobs, prefer="threads")(
            delayed(_one)(i) for i in range(n)
        )

    for i, r, t, Rv, Tv in results:
        r_c[i], t_c[i], R[i], T[i] = r, t, Rv, Tv

    return {
        "E_eV": np.asarray(energies_eV, dtype=float),
        "lambda_nm": np.asarray(lambda_nm, dtype=float),
        "R": R,
        "T": T,
        "r": r_c,
        "t": t_c,
        "A": 1.0 - R - T,
    }


def spectrum(
    layers_fn: Callable[[float], list[Layer]],
    energies_eV: np.ndarray,
    theta0_deg: float = 0.0,
    pol: Polarization = "TE",
    n_jobs: int = 1,
) -> dict[str, np.ndarray]:
    """Evaluate R,T vs energy. ``layers_fn(E_eV) -> list[Layer]``."""
    energies_eV = np.asarray(energies_eV, dtype=float)
    lambda_nm = HC_EV_NM / energies_eV

    def get_layers(i: int) -> list[Layer]:
        return layers_fn(float(energies_eV[i]))

    return _run_spectrum(lambda_nm, energies_eV, get_layers, theta0_deg, pol, n_jobs)


def spectrum_wavelength(
    layers_fn: Callable[[float], list[Layer]],
    lambda_nm: np.ndarray,
    theta0_deg: float = 0.0,
    pol: Polarization = "TE",
    n_jobs: int = 1,
) -> dict[str, np.ndarray]:
    """Evaluate R,T vs wavelength. ``layers_fn(lambda_nm) -> list[Layer]``."""
    lambda_nm = np.asarray(lambda_nm, dtype=float)
    energies_eV = HC_EV_NM / lambda_nm

    def get_layers(i: int) -> list[Layer]:
        return layers_fn(float(lambda_nm[i]))

    return _run_spectrum(lambda_nm, energies_eV, get_layers, theta0_deg, pol, n_jobs)
