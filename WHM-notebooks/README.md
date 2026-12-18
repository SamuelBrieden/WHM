# WHMcode — figures of the web-halo model paper

Jupyter notebooks that produce the figures of Brieden et al. (2025), *The web-halo model: a halo model for the cosmic web*
(arXiv:2508.10902), from scratch with the modified CAMB of this repository (`../WHM-CAMB`).

| notebook | figures |
|---|---|
| `WHMcode.ipynb` | Fig. 2 `halomassfunctions.png`, Fig. 4 `WHMcode_spectra_comp_kNL1_concnfw_narya.png` (+`_leg_wide`), Fig. 5 `w0waMnu_LPT_kNL1.0_BACCO_baselineaccuratebf_concnfwwarren_100.png`, Fig. 5b (not in the paper) `w0waMnu_LPT_deltac_variants_BACCO_100.png`, Fig. 7 `HMF_cumulative_integrand_comparison.png`, Fig. 8 `theo_vs_measured_p1h_linlag_all.png` (+`_leg_v2`), Fig. A1 `test_cutoff_and_jn.png` |
| `whmcode_windowfunctions.ipynb` | Fig. 3 `WHMcode_wk_v3.png` (analytic, self-contained) |
| `WHMcode_LPT_scatter.ipynb` | Fig. 6 `EmulatorComparison.png` (+`_leg_wide`), Fig. A2 `LPT_scatter.png` (plotting only; reads the per-cosmology spectra written by `WHMcode.ipynb`) |

Figs. 4, 5, 6, 8, A1 and A2 contain the 1-loop LPT term and therefore depend on the non-linear scale that sets its cutoff. They
exist in two versions under `figures/`: `<name>_rnlpaper.png`, computed with the definition given in the text of the paper (the
default of the notebooks), and `<name>.png`, computed the way the published figures were. The two differ by 2-3 per cent of the
non-linear power spectrum in the transition region; see [Non-linear scale of the LPT cutoff](#non-linear-scale-of-the-lpt-cutoff).

Fig. 1 and the appendix images of the window-function measurements (`LPT-Filament-Halo-density.png`, `8haloes_per_filament*.png`,
`pk_10Mpc_2_mod_correct_8haloes.png`) are N-body visualisations and are not produced here.

## Inputs (`data/`)

- `Pk_Marcos/`: Planck-2018 N-body measurements (linear/non-linear P(k), 1-halo term, halo mass function, u(k,M)) used in Figs. 2, 7, 8.
- `CosmicEmu/`: the 112 Mira-Titan cosmologies (`MiraTitanParams.dat`) and their emulator spectra at z = 0, 0.8, 1.5 (Fig. 6, third row).
- `cosmo/`: the three cosmology samples (`*_w0wamnu_BACCO.txt`, `*_w0wamnu_EE2.txt`, `*_w0wamnu_CosmicEmu.txt`; 100, 100 and 112 models).
  Only physical densities (`om_cdm`, `om_b`, `om_nu`) are stored; the fractional ones are derived in the notebook.

Everything else under `data/` (`Pklin/`, `PkHM/`, `PkHMori/`, `PkWHMhf/`, `PkLPT/`, `PkBacco/`, `PkEE2/`, `knl/`, `fiducial_bacco/`,
`Pk_Marcos/*_warren.txt`) is a cache written by `WHMcode.ipynb` when `WRITE` is enabled and reloaded on later runs. The LPT
spectra and `k_nl` tables computed with the paper-text non-linear scale carry `_rnlpaper` in their file names
(`PkLPT/PkLPT_kNL<f>_rnlpaper_<sample>_<i>.txt`, `knl/knl_rnlpaper_*.txt`, `fiducial_bacco/Pk_2h_LPT*_rnlpaper*.txt`); the files
without the tag are those of the published convention.

## Running

`WHMcode.ipynb` runs top to bottom from this directory. The configuration cell defines

- `RECOMPUTE[...]` / `WRITE[...]` per input source (`camb`, `velocileptors`, `bacco`, `ee2`, `miratitan`, `nbody`):
  with everything `False` the cached spectra under `data/` are used; with everything `True` all of them are regenerated.
- `SAMPLE`: the cosmology sample of sections 4-7, `"BACCO"` (paper default; Fig. 5 and the first row of Fig. 6), `"EE2"` or `"CosmicEmu"` (rows 2 and 3 of Fig. 6).
- `RNL_DEFINITION`: the non-linear scale of the LPT cutoff, `"paper"` (default) or `"hmcode2016"` (the published figures); see
  below. `WHMcode_LPT_scatter.ipynb` has the same switch in its path cell.

For headless runs the same settings can be given as environment variables, e.g.

```bash
WHM_SAMPLE=BACCO WHM_RECOMPUTE=all WHM_WRITE=all jupyter nbconvert --to notebook --execute WHMcode.ipynb
WHM_SAMPLE=EE2   WHM_RECOMPUTE=all WHM_WRITE=all jupyter nbconvert --to notebook --execute WHMcode.ipynb
WHM_SAMPLE=CosmicEmu WHM_RECOMPUTE=all WHM_WRITE=all jupyter nbconvert --to notebook --execute WHMcode.ipynb
jupyter nbconvert --to notebook --execute WHMcode_LPT_scatter.ipynb
jupyter nbconvert --to notebook --execute whmcode_windowfunctions.ipynb
```

(`WHM_NCOSMO` overrides the number of sample cosmologies, `WHM_RNL=paper|hmcode2016` sets `RNL_DEFINITION`.) A full regeneration
takes several hours, dominated by the per-cosmology CAMB and velocileptors runs; the cached mode takes about ten minutes. The
figure set of the other `RNL_DEFINITION` only needs the velocileptors stage again:

```bash
for S in BACCO EE2 CosmicEmu; do
  WHM_RNL=hmcode2016 WHM_SAMPLE=$S WHM_RECOMPUTE=velocileptors WHM_WRITE=velocileptors jupyter nbconvert --to notebook --execute WHMcode.ipynb
done
WHM_RNL=hmcode2016 jupyter nbconvert --to notebook --execute WHMcode_LPT_scatter.ipynb
```

## Model variants used by the figures

`WHM-CAMB` exposes the web-halo model through `halofit_version='brieden2025_*'` plus two switches passed to
`NonLinearModel.set_params`: `WHM_thinweb=1` selects the 'thin web' sheet/filament profiles (upper edges of the coloured bands
in Fig. 4), and `WHM_hmf` selects the halo mass function: 0 Sheth & Tormen (baseline, used everywhere unless stated),
1 Warren et al. 2006 (fourth row of Fig. 5 and the purple curves of Fig. 8), 2 Despali et al. 2016 (available, not used by any figure).

## Non-linear scale of the LPT cutoff

The 1-loop LPT term is evaluated with `k_cutoff = k_IR = sqrt5 / r_nl` (Eq. 22 of the paper). Eq. (23) defines the non-linear
scale by `sigma_cc(r_nl) = delta_crit`, and Sec. 3.2 specifies `delta_crit(z)` as the spherical-collapse fitting function of
Mead (2017; Appendix A of Mead et al. 2021), about 1.68.

The published figures were not computed with that scale. For the LPT cutoff, and for the dashed `r_nl^-1` lines of the figures,
`r_nl` was taken from the HMcode-2016 module of CLASS (`nonlinear_scale()` under `hmcode_version = 2016`), which solves
`sigma(r_nl) = delta_c` with the HMcode-2016 threshold `(1.59 + 0.0314 ln sigma8(z)) (1 + 0.0123 log10 Om(z)) (1 + 0.262 f_nu)`,
about 1.58. The web-halo-model terms themselves (the 1-sheet, 1-filament and 1-halo terms and the window `W_t(k r_nl)` of
Eq. 40) are computed by `WHM-CAMB` with the Mead (2017) threshold, as described in the paper. I thank Xin Wang, who noted this
difference when comparing this code with their reimplementation of the model (Wang & Huang,
[arXiv:2608.15635](https://arxiv.org/abs/2608.15635)).

`RNL_DEFINITION` selects the scale used for the cutoff and for the `r_nl^-1` lines:

| `RNL_DEFINITION` | non-linear scale | file names | figures |
|---|---|---|---|
| `"paper"` (default) | Eq. (23) as written: Mead (2017) `delta_crit(z)` and the cold-matter variance `sigma_cc(R, z)` from CLASS (`knl_paper()` in the notebook) | tagged `_rnlpaper` | the model as described in the paper |
| `"hmcode2016"` | CLASS HMcode-2016 `nonlinear_scale()` | published names, no tag | the published figures |

The paper-text `r_nl^-1` is higher than the published one by 6-23 per cent at z = 0 and by 13-44 per cent at z = 1.5 over the
three cosmology samples (the difference grows with redshift and with decreasing fluctuation amplitude). It agrees with the
non-linear scale that `WHM-CAMB` computes internally to 1e-4 for cosmologies without massive neutrinos and to better than 1
per cent with massive neutrinos (`WHM-CAMB` derives the cold-matter spectrum from the total one with the analytic
transfer-function ratio of HMcode-2020, the notebook takes the cold-matter variance from CLASS). With the higher cutoff the
1-loop LPT spectrum is lower around `r_nl^-1`, by up to 2.8 per cent of the non-linear spectrum in the mean over the BACCO
sample (the trend of the lower panel of Fig. A1), and so is the LPT + WHM prediction in the 2-halo to 1-halo transition
region:

| z = 0 / 0.8 / 1.5 | published (`hmcode2016`) | paper text (`paper`) |
|---|---|---|
| `r_nl^-1` of the Narya cosmology (Fig. 4) [h/Mpc] | 0.289 / 0.636 / 1.212 | 0.320 / 0.731 / 1.441 |
| `r_nl^-1` of the fiducial Planck cosmology (lines in Figs. 5, 6) [h/Mpc] | 0.381 / 0.924 / 1.973 | 0.431 / 1.091 / 2.434 |
| Fig. 4, lower panels: minimum of LPT + WHM (constant-density profiles) relative to baccoemu | -7.8 / -8.4 / -7.4 % | -10.7 / -11.4 / -10.2 % |
| Figs. 5 and 6, BACCO sample: mean over the cosmologies of that minimum | -7.3 / -7.0 / -4.3 % | -9.8 / -9.3 / -6.2 % |
| Fig. 6, EuclidEmulator2 sample: the same | -7.2 / -6.9 / -4.6 % | -9.8 / -9.2 / -6.2 % |
| Fig. 6, Mira-Titan sample: the same | -4.2 / -2.6 / -1.1 % | -5.8 / -4.1 / -1.8 % |
| BACCO sample: mean absolute deviation over 0.1 < k < 1 h/Mpc | 2.31 / 0.82 / 0.48 % | 3.55 / 1.43 / 0.60 % |
| EuclidEmulator2 sample: the same | 2.57 / 1.25 / 0.81 % | 3.73 / 1.80 / 0.98 % |
| Mira-Titan sample: the same | 2.10 / 1.42 / 1.15 % | 2.45 / 1.40 / 1.10 % |

The minima are taken over 0.1 < k < 3 h/Mpc (Mira-Titan: k in Mpc^-1 divided by 0.7, as in the figure). In Fig. 8 (Planck-2018
simulation, z = 0, right column) the minimum of the WHM (baseline) curve moves from -11.1 to -14.0 per cent.

Fig. 5b (`figures/w0waMnu_LPT_deltac_variants_BACCO_100.png`, not in the paper) shows the full LPT + WHM prediction for the BACCO
sample under both conventions, and the paper-text version of Fig. A2 (`LPT_scatter_rnlpaper.png`) carries the published cutoff as
an extra curve. Both sets of LPT caches and figures are part of this repository, so either convention runs in the cached mode.
The fixed `10 Mpc^-1` cutoff of Fig. A2 (`PkLPT_kNLdef_*`) does not depend on `r_nl` and is shared by the two.

## velocileptors grid

The 1-loop LPT spectra are computed with velocileptors' `LPT_RSD` (`k_IR = k_cutoff = sqrt5 k_nl(z)`, `jn=15`). The paper used
velocileptors as of July 2025 (commit 83d82ae), whose FFTLog grid defaults were `N=2000, extrap_min=-5, extrap_max=3`. Commit
f8dae25 (2026-04-23, "Replaced old module", released as velocileptors 3.1, the version pinned here) changed those defaults to
`N=256, extrap_min=-4, extrap_max=1`, which alters the spectra by 1-3 % below k = 1 h/Mpc and by up to 20 % of P_NL beyond the
cutoff. The notebook therefore passes the July-2025 values explicitly (`LPT_GRID` in the configuration cell); with them
velocileptors 3.1 reproduces the paper's spectra to better than 1e-3.

## Environment

`env/environment.yml` is the pinned conda environment (`conda env create -f env/environment.yml`), after which the local
`WHM-CAMB` is built with `pip install -e ../WHM-CAMB --no-build-isolation` and `classy` from the public CLASS 3.3.4
(https://github.com/lesgourg/class_public, tag v3.3.4: `make -j4 class; make libclass.a; CC=gcc pip install . --no-build-isolation`;
the notebook only needs standard classy and adds the HMcode displacement scale itself); `env/import_smoketest.py` checks the imports.
On macOS/arm64 a freshly built `camblib.so` may need `codesign --force --sign - camb/camblib.so` before it can be loaded.
The figures use matplotlib with `usetex`, so a LaTeX installation is required.

## AI Statement

The original code, plotting scripts, and paper were created by me without any LLM assistance. 
However, I used Claude Code to clean the notebooks, document the environment, clarify the user flags in the CAMB fortran source code, and generate this README file. 
Claude also helped me finding out that the discrepancy with respect to the published papers originated from the change in velocileptors specified and fixed above. 
I verified all new additions from Claude and take full responsibility for their validity. 
