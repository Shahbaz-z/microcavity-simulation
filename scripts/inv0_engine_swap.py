"""
INV0 — Engine swap validation: Python ``tmm`` package vs analytics + legacy TMM. ---- swapping Fredericks TMM code for a tmm library for simplicity and accuracy / maintainability

Blocking three-way gate (plan INV0a):
  1. Analytics: Fresnel R+T=1, Airy FSR within ~2%, DBR stopband vs analytic.
  2. Parity: legacy ``src.tmm`` vs ``src.tmm_engine`` on DBR + cavity spectra. --- a accuracy check, fredericks tmm was working before we switched
  3. Orfanakis Phase A benchmarks: FigS1 DBR; SUBSAMPLED Fig2 / Fig3 maps. - calibrating tmm against Orfanakis data 

Does NOT extrapolate exciton parameters - next stage  

Usage:
  python scripts/inv0_engine_swap.py
  python scripts/inv0_engine_swap.py --quick   # skip Fig2/Fig3 maps
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.cavity import build_cavity_layers, build_dbr_only, cavity_layers_fn_tabulated_lambda
from src.constants import (
    D_H_NM,
    D_L_NM,
    HC_EV_NM,
    L_CU2O_NM,
    N_SIO2,
    N_TA2O5,
)
from src.data_io import load_dbr_calculated, load_fig2_maps, load_fig3_maps, load_nk_table
from src.tmm import Layer
from src.tmm import multilayer_rt as legacy_rt
from src.tmm_engine import multilayer_rt as engine_rt
from src.tmm_engine import spectrum_wavelength as engine_spectrum_wavelength

FIGDIR = ROOT / "figures" / "inv0"
FIGDIR.mkdir(parents=True, exist_ok=True)

# Gate thresholds
CORR_PARITY_MIN = 0.999 ###- Legacy tmm against tmm package min correlation as it is based on same physics
RMSE_PARITY_MAX = 1e-3 
FSR_REL_MAX = 0.02 # airy fringe spacing v hc/2nl max error
DBR_CORR_MIN = 0.90 # aiming for at least 0.9 correlation with paper DBR, .1 tolerance due to constant refractive indexs assumed not entirely realistic, some dispersion is realistic
MAP_CORR_MIN = 0.90 #fig 2 and fig2 maps min correlation, same reasons as above


def _corr(a: np.ndarray, b: np.ndarray) -> float: ### pearson correlation of two arrays -sz 
    a = np.asarray(a, dtype=float).ravel()
    b = np.asarray(b, dtype=float).ravel()
    if a.size < 2 or np.std(a) < 1e-15 or np.std(b) < 1e-15:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def _rmse(a: np.ndarray, b: np.ndarray) -> float: # root mean square error of two arrays -sz 
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    return float(np.sqrt(np.mean((a - b) ** 2)))


# ---------------------------------------------------------------------------
# 1. Analytics
# ---------------------------------------------------------------------------


def check_fresnel() -> list[tuple[str, bool, str]]: #textbook test of fresnel equations, reflection/transmission at single interface (using glass and air here)
    print("=" * 60)
    print("CHECK 1a: Fresnel / single interface (tmm_engine)")
    results = []
    n_i, n_j = 1.0 + 0j, 1.5 + 0j # assuming lossless (no imaginary part)
    r_exact = (1.0 - 1.5) / (1.0 + 1.5)
    layers = [Layer(n_i, None), Layer(n_j, None)]
    for theta_deg in (0.0, 20.0, 45.0):
        for pol in ("TE", "TM"):  # for each angle and polarisation, calling engine_rt and passing if |R+T-1| < 1e-9
            _, _, R, T = engine_rt(layers, 575.0, theta_deg, pol)
            ok = abs(R + T - 1.0) < 1e-9
            msg = f"theta={theta_deg:.0f} deg {pol}: R={R:.6f} T={T:.6f} R+T={R+T:.10f}"
            print(f"  {'PASS' if ok else 'FAIL'}  {msg}")
            results.append((f"fresnel_{pol}_{theta_deg:.0f}", ok, msg))
    _, _, R0, _ = engine_rt(layers, 575.0, 0.0, "TE") # calling tmm package engine_rt, which is a wrapper for coh_tmm from tmm package
    R_exact = abs(r_exact) ** 2                       # coh_rt uses one stack, wavelength, angle and polarisation, returning complex amplitudes r,t and R and T
    ok_r = abs(R0 - R_exact) < 1e-12                  # _, _, means ignore
    msg = f"normal-incidence R: engine={R0:.10f} exact={R_exact:.10f}"
    print(f"  {'PASS' if ok_r else 'FAIL'}  {msg}")
    results.append(("fresnel_normal_R", ok_r, msg))
    return results


def check_airy() -> list[tuple[str, bool, str]]: #testing if tmm package outputs fabry-perot fringes at correct enegy spacing
    print("=" * 60)
    print("CHECK 1b: Bare-slab Airy FSR (tmm_engine)")
    n = 2.5 + 0j
    L_nm = 2000.0
    fsr_analytic = HC_EV_NM / (2.0 * float(np.real(n)) * L_nm)
    E = np.linspace(2.00, 2.50, 5000)

    def layers_fn(E_eV: float) -> list[Layer]:
        return [Layer(1.0, None), Layer(n, L_nm), Layer(1.0, None)] # air film air - dummy cavity

    from src.tmm_engine import spectrum

    out = spectrum(layers_fn, E, 0.0, "TE") #engine_rt, one wavelength, spectrum calls over energy grid. layers_fn(E) -> stack at energy, E -> 5000 points, 0.0 and TE -> normal incidence, s polarisation
    peaks, _ = find_peaks(1.0 - out["R"], prominence=0.01) # finds local maxima in a 1D array
    results = []
    if len(peaks) >= 2:
        fsr_num = float(np.median(np.diff(E[peaks]))) # median value of energy differnce between maxima - finding FSR energy spacing
        rel = abs(fsr_num - fsr_analytic) / fsr_analytic # relativ error
        ok = rel < FSR_REL_MAX
        msg = (
            f"FSR analytic={fsr_analytic*1e3:.4f} meV  "
            f"numeric={fsr_num*1e3:.4f} meV  rel.err={rel:.3%}"
        )
        print(f"  {'PASS' if ok else 'FAIL'}  {msg}")
        results.append(("airy_fsr", ok, msg)) # passed on first go, had a FSR of 123.9 meV, error relative, 0.033%
    else:
        print("  FAIL  could not resolve fringes")
        results.append(("airy_fsr", False, "no fringes resolved"))

    fig, ax = plt.subplots(figsize=(7, 3.5))
    ax.plot(E, out["R"], lw=1.2)
    ax.set_xlabel("Energy (eV)")
    ax.set_ylabel("R")
    ax.set_title(f"INV0 Airy slab (n={n.real}, L={L_nm:.0f} nm) — tmm package")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIGDIR / "inv0_airy_slab.png", dpi=150)
    plt.close(fig)
    return results


def check_dbr_stopband() -> list[tuple[str, bool, str]]: # tmm package check of dbr stopbband 
    print("=" * 60) # a print to the terminal to seperate the checks in the terminal 
    print("CHECK 1c: DBR stopband centre (tmm_engine)")
    # Quarter-wave design λ ≈ 4 n d --- each layer is meant to be  lambda/4, as lambda = 4nd - high refletance band centred near quarter design wavelength
    #Partial waves leaving stack in phase.
    lam_L = 4.0 * N_SIO2 * D_L_NM  # silicon dioxide quarter wave lambda
    lam_H = 4.0 * N_TA2O5 * D_H_NM # tantalum pentoxide quarter wave lambda
    lam_design = 0.5 * (lam_L + lam_H) # design wavelength, average of above
    lam = np.linspace(450.0, 700.0, 800) # wavelength grid, 450-700 nm, 800 points
    layers = build_dbr_only(10) # 10 pairs DBR stack - no cuprous oxide yet
    T = np.array([engine_rt(layers, float(x), 0.0, "TE")[3] for x in lam]) # transmission at each wavelength 
    sb = (lam >= 520) & (lam <= 620) # boolean masking keeping only stopband window and some sidelobes.
    lam_min = float(lam[sb][np.argmin(T[sb])]) # T min index = stopband centre wavelength
    # Within ~40 nm of design is fine - arbitrary tolerance, can finetune if need be, results showed a 0.4nm difference.
    ok = abs(lam_min - lam_design) < 40.0
    msg = (
        f"Tmin at {lam_min:.1f} nm; design≈{lam_design:.1f} nm "
        f"(4n_L d_L={lam_L:.1f}, 4n_H d_H={lam_H:.1f})"
    )
    print(f"  {'PASS' if ok else 'FAIL'}  {msg}")
    return [("dbr_stopband", ok, msg)]



# 2. Parity vs legacy engine - same physics, should be high correlation between results



def check_parity() -> list[tuple[str, bool, str]]: # essentially 1:1 accuracy between fredericks and tmm package
    print("=" * 60)
    print("CHECK 2: Parity legacy src.tmm vs src.tmm_engine")
    results = []

    # --- DBR 10-pair ---
    lam_dbr = np.linspace(500.0, 650.0, 400)
    layers = build_dbr_only(10)
    T_dbr_leg = np.array([legacy_rt(layers, float(x), 0.0, "TE")[3] for x in lam_dbr])
    T_dbr_eng = np.array([engine_rt(layers, float(x), 0.0, "TE")[3] for x in lam_dbr])
    R_dbr_leg = np.array([legacy_rt(layers, float(x), 0.0, "TE")[2] for x in lam_dbr])
    R_dbr_eng = np.array([engine_rt(layers, float(x), 0.0, "TE")[2] for x in lam_dbr])
    cT, eT = _corr(T_dbr_leg, T_dbr_eng), _rmse(T_dbr_leg, T_dbr_eng)
    cR, eR = _corr(R_dbr_leg, R_dbr_eng), _rmse(R_dbr_leg, R_dbr_eng)
    ok = cT >= CORR_PARITY_MIN and eT <= RMSE_PARITY_MAX and cR >= CORR_PARITY_MIN
    msg = f"DBR10 T corr={cT:.6f} rmse={eT:.3e} | R corr={cR:.6f} rmse={eR:.3e}"
    print(f"  {'PASS' if ok else 'FAIL'}  {msg}")
    results.append(("parity_dbr10", ok, msg))

    # --- Empty cavity (constant-n spacer) at normal incidence ---
    n_cu2o = 2.74 + 0j
    cav = build_cavity_layers(n_cu2o, L_cu2o_nm=L_CU2O_NM, n_pairs_top=10, n_pairs_bottom=13)
    lam_c = np.linspace(570.0, 580.0, 600)
    R_cav_leg = np.array([legacy_rt(cav, float(x), 0.0, "TE")[2] for x in lam_c])
    R_cav_eng = np.array([engine_rt(cav, float(x), 0.0, "TE")[2] for x in lam_c])
    T_cav_leg = np.array([legacy_rt(cav, float(x), 0.0, "TE")[3] for x in lam_c])
    T_cav_eng = np.array([engine_rt(cav, float(x), 0.0, "TE")[3] for x in lam_c])
    cR, eR = _corr(R_cav_leg, R_cav_eng), _rmse(R_cav_leg, R_cav_eng)
    cT, eT = _corr(T_cav_leg, T_cav_eng), _rmse(T_cav_leg, T_cav_eng)
    ok = cR >= CORR_PARITY_MIN and eR <= RMSE_PARITY_MAX
    msg = (
        f"cavity L={L_CU2O_NM:.0f}nm R corr={cR:.6f} rmse={eR:.3e} | "
        f"T corr={cT:.6f} rmse={eT:.3e}"
    )
    print(f"  {'PASS' if ok else 'FAIL'}  {msg}")
    results.append(("parity_cavity", ok, msg))

    # --- Angle sample ---
    th = 15.0
    R_leg_a = np.array([legacy_rt(cav, float(x), th, "TE")[2] for x in lam_c[::5]])
    R_eng_a = np.array([engine_rt(cav, float(x), th, "TE")[2] for x in lam_c[::5]])
    cA, eA = _corr(R_leg_a, R_eng_a), _rmse(R_leg_a, R_eng_a)
    ok = cA >= CORR_PARITY_MIN and eA <= RMSE_PARITY_MAX
    msg = f"cavity theta={th:.0f} deg R corr={cA:.6f} rmse={eA:.3e}"
    print(f"  {'PASS' if ok else 'FAIL'}  {msg}")
    results.append(("parity_cavity_angle", ok, msg))

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    axes[0].plot(lam_dbr, T_dbr_leg, "k-", lw=1.2, label="legacy")
    axes[0].plot(lam_dbr, T_dbr_eng, "C1--", lw=1.0, label="tmm package")
    axes[0].set_xlabel("lambda (nm)")
    axes[0].set_ylabel("T")
    axes[0].set_title("DBR 10-pair parity")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3)
    axes[1].plot(lam_c, R_cav_leg, "k-", lw=1.0, label="legacy")
    axes[1].plot(lam_c, R_cav_eng, "C1--", lw=1.0, label="tmm package")
    axes[1].set_xlabel("lambda (nm)")
    axes[1].set_ylabel("R")
    axes[1].set_title("Empty cavity R parity")
    axes[1].legend(fontsize=8)
    axes[1].grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIGDIR / "inv0_parity.png", dpi=150)
    plt.close(fig)
    print(f"  saved {FIGDIR / 'inv0_parity.png'}")
    return results



# 3. Orfanakis benchmarks - calibrating tmm against Orfanakis data 


def check_figs1_dbr() -> list[tuple[str, bool, str]]: # does the 10 and 13 paird DBR T(lambda) match orfanakis FIGS1
    print("=" * 60)
    print("CHECK 3a: FigS1 DBR vs paper calculated (tmm_engine)")
    calc = load_dbr_calculated() # reading DBR 10/13 calc transmission data from orfanakis
    mask = (calc["lambda_nm"] >= 450) & (calc["lambda_nm"] <= 700) #masking for range of interest 
    lam = calc["lambda_nm"][mask]
    results = []
    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    for ax, n_pairs, key in ( # looping for both 10 and 13 pairs
        (axes[0], 10, "T_10"),
        (axes[1], 13, "T_13"),
    ):
        paper = calc[key][mask]
        layers = build_dbr_only(n_pairs)
        ours = np.array([engine_rt(layers, float(x), 0.0, "TE")[3] for x in lam])
        sb = (lam >= 520) & (lam <= 620) # note correlation here is solely for the stopband window, not the sidelobes, as we use this 520 to 620 range for the correlation test
        rmse = _rmse(ours[sb], paper[sb])
        corr = _corr(ours[sb], paper[sb])
        ok = corr >= DBR_CORR_MIN

        msg = f"{n_pairs}-pair stopband corr={corr:.4f} rmse={rmse:.4f}"
        print(f"  {'PASS' if ok else 'FAIL'}  {msg}")
        results.append((f"figs1_dbr_{n_pairs}", ok, msg))


        ax.plot(lam, paper, "k-", lw=1.2, label="Paper calculated")
        ax.plot(lam, ours, "C1--", lw=1.2, label="tmm package")
        ax.set_ylabel("T")
        ax.set_title(f"{n_pairs}-pair DBR (INV0)")
        ax.legend(fontsize=8)
        ax.set_ylim(0, 1.05)
        ax.grid(True, alpha=0.3)

    axes[1].set_xlabel("Wavelength (nm)")
    fig.tight_layout()
    fig.savefig(FIGDIR / "inv0_figs1_dbr.png", dpi=150)
    plt.close(fig)
    return results
## good thing to note here: constant n chosen in stopband window, sidelobe period and phase due to interference over wide lambda. 
#constant n in sidelobe slides side pattern, keeping window in place

#Sellmeier data would fix the above sidelobe issue. 

def _read_orientation() -> tuple[int, int]: # codebase figuring out orientation of dbr pairs - slightly overkill way to do it but it works
    path = ROOT / "figures" / "phaseA" / "chosen_orientation.txt"
    if path.exists():
        text = path.read_text(encoding="utf-8")
        # expect something like top=10 bottom=13 - TBC orientation of beam coupling into dbr stack
        top, bot = 10, 13
        for line in text.splitlines():
            if "top" in line.lower() and "=" in line:
                try:
                    top = int(line.split("=")[-1].strip().split()[0])
                except ValueError:
                    pass
            if "bottom" in line.lower() and "=" in line:
                try:
                    bot = int(line.split("=")[-1].strip().split()[0])
                except ValueError:
                    pass
        return top, bot
    return 10, 13


def check_fig2_subsampled(n_top: int, n_bot: int, quick: bool) -> list[tuple[str, bool, str]]: # subsampling fig2 data, using tmm engine to check correlation against paper
    print("=" * 60)
    print("CHECK 3b: Fig2 R/T subsampled (tmm_engine)")
    if quick:
        print("  SKIPPED (--quick)")
        return [("fig2_maps", True, "skipped (--quick)")]

    fig2 = load_fig2_maps()
    tabulated = load_nk_table("allexciton")
    #  every 8th λ, every 20th angle
    lam_idx = np.arange(0, len(fig2.lambda_nm), 8)
    th_idx = np.arange(0, len(fig2.theta_deg), 20)

    lam = fig2.lambda_nm[lam_idx]
    theta = fig2.theta_deg[th_idx]
    R_paper = fig2.R_TE[np.ix_(lam_idx, th_idx)]
    T_paper = fig2.T_TE[np.ix_(lam_idx, th_idx)]

    fn = cavity_layers_fn_tabulated_lambda(
        tabulated,
        L_cu2o_nm=fig2.thickness_nm,
        n_pairs_top=n_top,
        n_pairs_bottom=n_bot,
    )
    print(f"  Computing R/T maps: {len(lam)} lambda x {len(theta)} theta ...")
    t0 = time.time()
    R_ours = np.zeros_like(R_paper)
    T_ours = np.zeros_like(T_paper)

    for j, th in enumerate(theta):
        spec = engine_spectrum_wavelength(fn, lam, theta0_deg=float(th), pol="TE")
        R_ours[:, j] = spec["R"]
        T_ours[:, j] = spec["T"]
        if (j + 1) % max(1, len(theta) // 5) == 0:
            print(f"    angle {j+1}/{len(theta)}  elapsed {time.time()-t0:.1f}s")
    print(f"  done in {time.time()-t0:.1f}s")

    cR, cT = _corr(R_ours, R_paper), _corr(T_ours, T_paper)
    ok = cR >= MAP_CORR_MIN and cT >= MAP_CORR_MIN
    msg = f"Fig2 corr(R)={cR:.4f} corr(T)={cT:.4f}  N={n_top}/{n_bot}"
    print(f"  {'PASS' if ok else 'FAIL'}  {msg}")

    fig, axes = plt.subplots(2, 3, figsize=(11, 6))
    for row, (ours, paper, name) in enumerate(
        ((R_ours, R_paper, "R"), (T_ours, T_paper, "T"))
    ):
        # Shared colour scale for Paper vs tmm so differences are visible by eye - correlation is very high, just for ease of visual checking
        vmin = float(np.nanmin([paper.min(), ours.min()]))
        vmax_abs = float(np.nanmax([paper.max(), ours.max()]))
        im0 = axes[row, 0].imshow(
            paper, aspect="auto", origin="lower",
            vmin=vmin, vmax=vmax_abs,
            extent=[theta[0], theta[-1], lam[0], lam[-1]],
        )
        axes[row, 0].set_title(f"Paper {name}")
        im1 = axes[row, 1].imshow(
            ours, aspect="auto", origin="lower",
            vmin=vmin, vmax=vmax_abs,
            extent=[theta[0], theta[-1], lam[0], lam[-1]],
        )
        axes[row, 1].set_title(f"tmm package {name}")
        d = ours - paper
        vmax = float(np.nanmax(np.abs(d))) or 1.0
        im2 = axes[row, 2].imshow(
            d, aspect="auto", origin="lower", cmap="RdBu_r",
            vmin=-vmax, vmax=vmax,
            extent=[theta[0], theta[-1], lam[0], lam[-1]],
        )
        axes[row, 2].set_title(f"d{name}")
        for ax in axes[row]:
            ax.set_xlabel("theta (deg)")
            ax.set_ylabel("lambda (nm)")
        fig.colorbar(im0, ax=axes[row, 0], fraction=0.046)
        fig.colorbar(im1, ax=axes[row, 1], fraction=0.046)
        fig.colorbar(im2, ax=axes[row, 2], fraction=0.046)
    fig.suptitle(f"INV0 Fig2 subsampled  N={n_top}/{n_bot}")
    fig.tight_layout()
    fig.savefig(FIGDIR / "inv0_fig2_maps.png", dpi=120)
    plt.close(fig)
    return [("fig2_maps", ok, msg)]


def check_fig3_subsampled(n_top: int, n_bot: int, quick: bool) -> list[tuple[str, bool, str]]: # same idea as above, but for fig3
    print("=" * 60)
    print("CHECK 3c: Fig3 T(lambda,L) subsampled (tmm_engine)")
    if quick:
        print("  SKIPPED (--quick)")
        return [("fig3_maps", True, "skipped (--quick)")]

    fig3 = load_fig3_maps()
    tabulated = load_nk_table("allexciton")
    lam_idx = np.arange(0, len(fig3.lambda_nm), 8)
    L_idx = np.arange(0, len(fig3.thickness_nm), 8)
    lam = fig3.lambda_nm[lam_idx]
    L_nm = fig3.thickness_nm[L_idx]
    T_paper = fig3.T[np.ix_(lam_idx, L_idx)]

    print(f"  Computing T map: {len(lam)} lambda x {len(L_nm)} L ...")
    t0 = time.time()
    T_ours = np.zeros_like(T_paper)
    for j, L in enumerate(L_nm):
        fn = cavity_layers_fn_tabulated_lambda(
            tabulated,
            L_cu2o_nm=float(L),
            n_pairs_top=n_top,
            n_pairs_bottom=n_bot,
        )
        spec = engine_spectrum_wavelength(fn, lam, theta0_deg=0.0, pol="TE")
        T_ours[:, j] = spec["T"]
        if (j + 1) % max(1, len(L_nm) // 5) == 0:
            print(f"    L {j+1}/{len(L_nm)}  elapsed {time.time()-t0:.1f}s")
    print(f"  done in {time.time()-t0:.1f}s")

    cT = _corr(T_ours, T_paper)
    ok = cT >= MAP_CORR_MIN
    msg = f"Fig3 corr(T)={cT:.4f}  N={n_top}/{n_bot}"
    print(f"  {'PASS' if ok else 'FAIL'}  {msg}")

    # Shared colour scale for Paper vs tmm; dT keeps its own diverging scale
    vmin_T = float(np.nanmin([T_paper.min(), T_ours.min()]))
    vmax_T = float(np.nanmax([T_paper.max(), T_ours.max()]))
    dT = T_ours - T_paper
    vmax_d = float(np.nanmax(np.abs(dT))) or 1.0

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.5))
    for ax, data, title, kw in (
        (axes[0], T_paper, "Paper T", {"vmin": vmin_T, "vmax": vmax_T}),
        (axes[1], T_ours, "tmm package T", {"vmin": vmin_T, "vmax": vmax_T}),
        (
            axes[2],
            dT,
            "dT",
            {"cmap": "RdBu_r", "vmin": -vmax_d, "vmax": vmax_d},
        ),
    ):
        im = ax.imshow(
            data,
            aspect="auto",
            origin="lower",
            extent=[L_nm[0], L_nm[-1], lam[0], lam[-1]],
            **kw,
        )
        ax.set_title(title)
        ax.set_xlabel("L (nm)")
        ax.set_ylabel("lambda (nm)")
        fig.colorbar(im, ax=ax, fraction=0.046)
    fig.suptitle(f"INV0 Fig3 subsampled  N={n_top}/{n_bot}")
    fig.tight_layout()
    fig.savefig(FIGDIR / "inv0_fig3_maps.png", dpi=120)
    plt.close(fig)
    return [("fig3_maps", ok, msg)]


# Main

def main() -> None: #running checks in order - initial pass shows high accuracy with caveats to be had about the sidelobes and n top and n bottom, also these are subsmapled checks, but show early accuracy signs
    parser = argparse.ArgumentParser(description="INV0 tmm-package engine swap gate")
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Skip Fig2/Fig3 map benchmarks (analytics + parity + FigS1 only)",
    )
    args = parser.parse_args()

    print("INV0 — Engine swap to Python tmm package")
    print(f"  figures -> {FIGDIR}")
    print(f"  quick={args.quick}")

    all_results: list[tuple[str, bool, str]] = []
    all_results.extend(check_fresnel())
    all_results.extend(check_airy())
    all_results.extend(check_dbr_stopband())
    all_results.extend(check_parity())
    all_results.extend(check_figs1_dbr())

    n_top, n_bot = _read_orientation()
    print(f"  Using DBR orientation N_top={n_top}, N_bottom={n_bot} "
          f"(from Phase A chosen_orientation if present)")
    all_results.extend(check_fig2_subsampled(n_top, n_bot, args.quick))
    all_results.extend(check_fig3_subsampled(n_top, n_bot, args.quick))

    print("=" * 60)
    print("INV0 SUMMARY")
    n_fail = 0
    lines = []
    for name, ok, msg in all_results:
        status = "PASS" if ok else "FAIL"
        if not ok:
            n_fail += 1
        line = f"{status}  {name}: {msg}"
        print(f"  {line}")
        lines.append(line)

    summary = FIGDIR / "inv0_summary.txt"
    summary.write_text(
        "\n".join(lines)
        + f"\nn_fail={n_fail}\n"
        + f"orientation={n_top}/{n_bot}\n"
        + f"quick={args.quick}\n"
        + "engine=tmm.coh_tmm (Byrnes)\n"
        + "legacy=src.tmm retained for parity only\n",
        encoding="utf-8",
    )
    print(f"  summary -> {summary}")

    if n_fail:
        print(f"\nGATE FAILED: {n_fail} check(s) failed. Fix before Phase 1.")
        sys.exit(1)
    print("\nGATE PASSED: tmm-package engine validated. Ready for Phase 1 when you are.")
    sys.exit(0)


if __name__ == "__main__":
    main()
