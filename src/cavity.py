"""Cavity / DBR stack builders for the Orfanakis Cu2O microcavity.

Spacer index is supplied by the caller (complex n, or a FigS7 TabulatedIndex).
Parametric ε(E) belongs in a later module, not here.
"""

from __future__ import annotations

from typing import Callable

from .constants import (
    D_H_NM,
    D_L_NM,
    L_CU2O_NM,
    N_AIR,
    N_DBR_BOTTOM,
    N_DBR_PAIRS,
    N_DBR_TOP,
    N_SIO2_C,
    N_SUBSTRATE,
    N_TA2O5_C,
)
from .tmm import Layer


def dbr_indices(n_pairs: int = N_DBR_PAIRS) -> tuple[list[complex], list[float]]:
    """Return (n_list, d_list_nm) for one DBR mirror: (L H) × n_pairs."""
    n_list: list[complex] = []
    d_list: list[float] = []
    for _ in range(n_pairs):
        n_list.extend([N_SIO2_C, N_TA2O5_C])
        d_list.extend([D_L_NM, D_H_NM])
    return n_list, d_list


def build_dbr_only(
    n_pairs: int,
    n_incident: complex = N_AIR,
    n_exit: complex = N_SUBSTRATE,
    start_with_L: bool = True,
) -> list[Layer]:
    """Standalone DBR for FigS1 validation: incident | (LH)×N | exit."""
    layers: list[Layer] = [Layer(n_incident, None)]
    for _ in range(n_pairs):
        if start_with_L:
            layers.append(Layer(N_SIO2_C, D_L_NM))
            layers.append(Layer(N_TA2O5_C, D_H_NM))
        else:
            layers.append(Layer(N_TA2O5_C, D_H_NM))
            layers.append(Layer(N_SIO2_C, D_L_NM))
    layers.append(Layer(n_exit, None))
    return layers


def build_cavity_layers(
    n_cu2o: complex,
    L_cu2o_nm: float = L_CU2O_NM,
    n_pairs_top: int = N_DBR_TOP,
    n_pairs_bottom: int = N_DBR_BOTTOM,
    n_incident: complex = N_AIR,
    n_exit: complex = N_SUBSTRATE,
    n_pairs: int | None = None,
) -> list[Layer]:
    """Full microcavity: air | (LH)×N_top | Cu2O | (HL)×N_bottom | substrate.

    TMM ``N_top`` is the incident-side mirror (10-pair / CaF2 side in Orfanakis).
    ``N_bottom`` is the exit-side mirror (13-pair). Spacer is bounded by
    high-index (H) layers on both sides.
    """
    if n_pairs is not None:
        n_pairs_top = n_pairs_bottom = n_pairs

    layers: list[Layer] = [Layer(n_incident, None)]

    for _ in range(n_pairs_top):
        layers.append(Layer(N_SIO2_C, D_L_NM))
        layers.append(Layer(N_TA2O5_C, D_H_NM))

    layers.append(Layer(n_cu2o, L_cu2o_nm))

    for _ in range(n_pairs_bottom):
        layers.append(Layer(N_TA2O5_C, D_H_NM))
        layers.append(Layer(N_SIO2_C, D_L_NM))

    layers.append(Layer(n_exit, None))
    return layers


def cavity_layers_fn_tabulated(
    tabulated,
    L_cu2o_nm: float = L_CU2O_NM,
    n_pairs_top: int = N_DBR_TOP,
    n_pairs_bottom: int = N_DBR_BOTTOM,
) -> Callable[[float], list[Layer]]:
    """Return layers_fn(E_eV) using a FigS7 TabulatedIndex for the spacer."""

    def _fn(E_eV: float) -> list[Layer]:
        n = complex(tabulated.n_from_energy(E_eV))
        return build_cavity_layers(
            n,
            L_cu2o_nm=L_cu2o_nm,
            n_pairs_top=n_pairs_top,
            n_pairs_bottom=n_pairs_bottom,
        )

    return _fn


def cavity_layers_fn_tabulated_lambda(
    tabulated,
    L_cu2o_nm: float = L_CU2O_NM,
    n_pairs_top: int = N_DBR_TOP,
    n_pairs_bottom: int = N_DBR_BOTTOM,
) -> Callable[[float], list[Layer]]:
    """Return layers_fn(lambda_nm) using TabulatedIndex — matches paper axes."""

    def _fn(lambda_nm: float) -> list[Layer]:
        n = complex(tabulated.n(lambda_nm))
        return build_cavity_layers(
            n,
            L_cu2o_nm=L_cu2o_nm,
            n_pairs_top=n_pairs_top,
            n_pairs_bottom=n_pairs_bottom,
        )

    return _fn
