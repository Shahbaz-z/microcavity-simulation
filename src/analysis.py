"""Spectrum analysis helpers: dip finding, Lorentz fits, L_eff, photon mass."""

from __future__ import annotations

import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import find_peaks


def lorentzian(x, x0, amp, gamma, y0):
    """amp * (γ/2)² / ((x-x0)² + (γ/2)²) + y0  — γ is FWHM."""
    return y0 + amp * (0.5 * gamma) ** 2 / ((x - x0) ** 2 + (0.5 * gamma) ** 2)


def find_reflectance_dips(
    E: np.ndarray,
    R: np.ndarray,
    n_dips: int = 1,
    prominence: float = 0.01,
) -> np.ndarray:
    """Return energies of the `n_dips` deepest dips in R(E)."""
    depth = 1.0 - R
    peaks, props = find_peaks(depth, prominence=prominence)
    if len(peaks) == 0:
        # Fallback: deepest points if peak finder is too strict for narrow dips
        if n_dips <= 0:
            return np.array([])
        order = np.argsort(R)[:n_dips]
        return np.sort(E[order])
    order = np.argsort(depth[peaks])[::-1]
    idx = peaks[order[:n_dips]]
    idx = np.sort(idx)
    return E[idx]


def refine_cavity_modes(
    layers_fn,
    E_min: float,
    E_max: float,
    n_coarse: int = 2000,
    n_refine: int = 800,
    refine_half_width_eV: float = 2e-4,
    n_modes: int = 12,
    prominence: float = 0.002,
    theta0_deg: float = 0.0,
    pol: str = "TE",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Coarse R(E) scan + local refinement around candidate dips.

    High-finesse cavities (16 DBR pairs) have κ ≪ typical coarse grid spacing,
    so a uniform scan easily *misses* modes entirely. This helper:
      1. coarse-scans R(E)
      2. picks the deepest local minima
      3. re-scans a tight window around each with a fine grid

    Returns (E_modes, R_min_at_modes, kappa_estimates).
    """
    from .tmm import spectrum

    E_c = np.linspace(E_min, E_max, n_coarse)
    out = spectrum(layers_fn, E_c, theta0_deg=theta0_deg, pol=pol)
    R_c = out["R"]

    # Local minima: R[i] < R[i-1] and R[i] < R[i+1], then take deepest
    minima = []
    for i in range(1, len(R_c) - 1):
        if R_c[i] < R_c[i - 1] and R_c[i] < R_c[i + 1]:
            minima.append(i)
    if not minima:
        # absolute deepest samples as last resort
        minima = list(np.argsort(R_c)[:n_modes])

    minima = sorted(minima, key=lambda i: R_c[i])[:n_modes]
    E_seeds = np.sort(E_c[minima])

    E_modes = []
    R_mins = []
    kappas = []
    for E0 in E_seeds:
        E_f = np.linspace(E0 - refine_half_width_eV, E0 + refine_half_width_eV, n_refine)
        # clip to overall window
        E_f = E_f[(E_f >= E_min) & (E_f <= E_max)]
        if len(E_f) < 10:
            continue
        out_f = spectrum(layers_fn, E_f, theta0_deg=theta0_deg, pol=pol)
        fit = fit_dip_linewidth(out_f["E_eV"], out_f["R"], E0)
        E_modes.append(fit["E0"])
        R_mins.append(float(np.min(out_f["R"])))
        kappas.append(fit["kappa"])

    return np.array(E_modes), np.array(R_mins), np.array(kappas)


def fit_dip_linewidth(E: np.ndarray, R: np.ndarray, E_guess: float | None = None) -> dict:
    """Fit a single Lorentzian dip in reflectance; return centre, FWHM κ, Q."""
    depth = 1.0 - R
    if E_guess is None:
        i0 = int(np.argmax(depth))
    else:
        i0 = int(np.argmin(np.abs(E - E_guess)))
    # Window: ± a few percent around the dip
    half = max(5, len(E) // 40)
    sl = slice(max(0, i0 - half), min(len(E), i0 + half))
    x, y = E[sl], depth[sl]
    p0 = [E[i0], float(depth[i0]), 1e-4, 0.0]
    try:
        popt, _ = curve_fit(lorentzian, x, y, p0=p0, maxfev=20000)
    except RuntimeError:
        return {"E0": E[i0], "kappa": np.nan, "Q": np.nan, "amp": depth[i0]}
    E0, amp, kappa, _ = popt
    kappa = abs(kappa)
    Q = E0 / kappa if kappa > 0 else np.nan
    return {"E0": float(E0), "kappa": float(kappa), "Q": float(Q), "amp": float(amp)}


def effective_cavity_length_nm(E_mode_eV: float, n_spacer: float, L_spacer_nm: float) -> float:
    """L_eff from mode energy assuming E = hc / (2 n L_eff) for λ/2 cavity.

    ASSUMPTION: λ/2 standing-wave condition. Thick Cu2O crystals support
    high-order longitudinal modes; L_eff here is an *effective* optical length
    inferred from the observed mode energy, not necessarily ≈ L_spacer.
    """
    from .constants import HC_EV_NM

    # E = hc / λ,  λ/2 = n L_eff  ⇒ L_eff = hc / (2 n E)
    return HC_EV_NM / (2.0 * n_spacer * E_mode_eV)


def photon_mass_from_angle(
    theta_deg: np.ndarray,
    E_theta_eV: np.ndarray,
    n_cav: float,
) -> float:
    """Fit E(θ) ≈ E0 / √(1 - sin²θ / n²) and return m_ph / m_e from curvature.

    At small θ: E ≈ E0 (1 + θ²/(2 n²)),  m_ph = E0 n² / c².
    Returns m_ph / m_e (dimensionless).
    """
    # Use small-angle quadratic fit: E = E0 + a θ² (θ in rad)
    th = np.deg2rad(theta_deg)
    # Restrict to |θ| < 15°
    mask = np.abs(theta_deg) <= 15.0
    coef = np.polyfit(th[mask] ** 2, E_theta_eV[mask], 1)
    a, E0 = coef[0], coef[1]
    # E ≈ E0 + (E0 /(2 n²)) θ²  ⇒ a = E0/(2 n²)
    # m_ph c² = E0 n²  (in eV). Electron rest energy 511e3 eV.
    m_ph_c2_eV = E0 * n_cav**2
    return float(m_ph_c2_eV / 511e3)


def mode_overlap_factor(L_spacer_nm: float, L_eff_nm: float) -> float:
    """Rough field-overlap correction L_spacer / L_eff for converting bulk Ω → g."""
    if L_eff_nm <= 0:
        return 1.0
    return float(np.clip(L_spacer_nm / L_eff_nm, 0.0, 1.0))
