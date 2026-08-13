# Cu₂O inverse-design project

MPhys computational project (Ohadi lab, St Andrews). **Question:** what cavity parameters would push *visible* Rydberg exciton–polariton splitting in Cu₂O to higher principal quantum number \(n\) than the observed cutoff (\(n \approx 6\))?

This folder is the **modular path**: one phase per session, review before the next. Sibling `../Polariton Project - Full Build/` is reference only — do not mix code or commits.

**Sources.** Orfanakis et al., *Nat. Mater.* (2022) is the cavity and visibility baseline (\(\kappa \approx 1.85\,\mathrm{meV}\), cutoff \(n \approx 6\)). Fredrik Hesselgren’s BSc notebooks supply the yellow-series absorption fit for later extrapolation.

**Units.** Energies, linewidths, and couplings in **eV**. Thicknesses and wavelengths in **nm**.

---

## Current status: INV0 complete (pending review)

The optics engine is the Python [`tmm`](https://pypi.org/project/tmm/) package (Byrnes `coh_tmm`), wrapped in [`src/tmm_engine.py`](src/tmm_engine.py). The ~33 µm Cu₂O spacer is kept **coherent** so longitudinal modes / FSR remain physical.

INV0 does **not** extrapolate excitons. That is Phase 1 / INV1, after you sign off [`INV0_WHAT_TO_REVIEW.md`](INV0_WHAT_TO_REVIEW.md).

```bash
pip install -r requirements.txt
python scripts/inv0_engine_swap.py          # full three-way gate
python scripts/inv0_engine_swap.py --quick  # skip Fig2 / Fig3 maps
```

Gate last run: **PASSED** (see [`figures/inv0/inv0_summary.txt`](figures/inv0/inv0_summary.txt)).

| Block | What it checks |
|---|---|
| Analytics | Fresnel \(R+T=1\); Airy FSR within 2%; DBR stopband near \(4nd\) |
| Parity | Legacy [`src/tmm.py`](src/tmm.py) vs package (corr = 1.000) |
| Orfanakis | FigS1 DBR; subsampled Fig2 \(R,T(\lambda,\theta)\); Fig3 \(T(\lambda,L)\) |

Known, accepted mismatches (not engine bugs): constant-\(n\) SiO₂/Ta₂O₅ DBRs shift FigS1 **sidelobes**; Fig2 package \(R\) is slightly lower than the paper map (shared colour scale makes that look greener). Stopband centre and polariton pattern still match.

Pace and next step: [`PATH.md`](PATH.md).

---

## Current figures (INV0)

All under [`figures/inv0/`](figures/inv0/).

**Airy slab** — dummy etalon \(R(E)\). Numeric FSR vs \(hc/(2nL)\).

![INV0 Airy slab](figures/inv0/inv0_airy_slab.png)

**Parity** — legacy TMM vs `tmm` package on a 10-pair DBR and the empty cavity. Curves should overlay.

![INV0 parity](figures/inv0/inv0_parity.png)

**FigS1 DBR** — our T vs Orfanakis *calculated* 10- and 13-pair spectra. Score is stopband-only (520–620 nm); sidelobe offset is the constant-\(n\) DBR.

![INV0 FigS1 DBR](figures/inv0/inv0_figs1_dbr.png)

**Fig2 maps** — paper vs our \(R,T(\lambda,\theta)\) (subsampled) and difference. Same Cu₂O \(n(\lambda)\) (FigS7), TMM 10/13 from the CaF₂ (incident) side.

![INV0 Fig2 maps](figures/inv0/inv0_fig2_maps.png)

**Fig3 maps** — paper vs our \(T(\lambda,L)\) at normal incidence (subsampled). Axes are wavelength and absolute spacer thickness, not the paper’s energy vs wedge.

![INV0 Fig3 maps](figures/inv0/inv0_fig3_maps.png)

---

## Path forward

One phase per session. Do not start the next until the current `INVn_WHAT_TO_REVIEW.md` is signed off.

| Phase | Goal | Main outputs |
|---|---|---|
| **INV0a** | Engine swap + three-way gate | `src/tmm_engine.py`, figures above — **done, awaiting review** |
| **INV0b / INV1** | Re-fit Fredrik 12-peak Fano + phonons; extrapolate \(E_n,\Gamma_n,g_n\) to \(n\sim 20\) with bands | `src/fredrik_fit.py`, `src/exciton_ladder.py`, `scripts/inv1_extrapolate.py` |
| **INV2** | Calibrate visibility; invert \(\kappa^\mathrm{max}(n)\). Must recover \(n\sim 6\) at \(\kappa=1.85\,\mathrm{meV}\) | `src/resolvability.py`, `scripts/inv2_invert.py` |
| **INV3** | TMM \((N,d)\) sweep: \(\kappa(E_n)\), phonon floor, \(g_n(d)\) trade-off | `src/phonon_background.py`, `scripts/inv3_design_sweep.py` |
| **INV4** | Phonon suppression. Tier A: scalar \(s\). Tier B (stretch): Walther/Grünwald/Pohl EIT window (PRL **125**, 173601, 2020) | `scripts/inv4_*.py` |
| **INV5** | Combined design chart + write-up skeleton | `scripts/inv5_design_chart.py` |

INV0–3 are the defensible core. Phase 4 Tier B is cuttable.

---

## Layout

```
src/tmm_engine.py     Production TMM (tmm.coh_tmm)
src/tmm.py            Legacy TMM — Layer type + INV0 parity only
src/cavity.py         DBR / cavity Layer stacks (n from caller or FigS7 table)
src/constants.py      Geometry, paths, Orfanakis G_n / κ / Γ
src/data_io.py        Load FigS1/2/3, n,k, absorption files
src/analysis.py       Dip / linewidth helpers (for later κ extraction)
src/coupled_oscillator.py   2×2 Hopfield (seed for INV2)
scripts/inv0_engine_swap.py Three-way gate
figures/inv0/         INV0 plots + inv0_summary.txt
Konstantinos files/   Orfanakis 2022 data
Frederick files/      BSc notebooks + AbsCoefficient_Data.txt
```

Cavity geometry in TMM order (incident → exit): air | **10-pair DBR** | Cu₂O (~33 µm) | **13-pair DBR** | substrate. That is the CaF₂ / weak-mirror side first, matching the paper \(k_z\) stack (CaF₂, 10-pair, epoxy, Cu₂O, 13-pair) with epoxy/CaF₂ omitted.
