# WHM

The web-halo model (WHM) of [Brieden, Beutler & Pellejero-Ibanez, arXiv:2508.10902](https://arxiv.org/abs/2508.10902)
implemented within CAMB and CLASS, with the notebooks of the paper figures.

The WHM predicts the non-linear matter power spectrum without fitted parameters as
P_WHM = P_lin + sum over the three orders of the cosmic web (haloes, filaments, sheets) of the compensated
1-object terms. The paper's baseline replaces P_lin by 1-loop Lagrangian perturbation theory outside the
Boltzmann codes (see `WHM-notebooks/README.md`).

- `WHM-CAMB/`: CAMB with `halofit_version = 'brieden2025_tweaked'` (the published model) and the switches
  `WHM_hmf` (halo mass function: 0 Sheth & Tormen, 1 Warren et al. 2006, 2 Despali et al. 2016) and `WHM_thinweb`
  (0 constant-density, 1 thin-web sheet and filament profiles) of `NonLinearModel.set_params`;
  `'brieden2025_feedback'` multiplies the model by the HMcode-2020 baryonic feedback response (`HMCode_logT_AGN`).
  Install with `pip install -e WHM-CAMB --no-build-isolation` (needs gfortran and `setuptools<81`).
- `WHM-CLASS/`: CLASS v3.3.4 with `non_linear = whm` and the options `whm_hmf`, `whm_profile`, `whm_sigma_pk_type`
  (cold sigma(R) convention with massive neutrinos) and `whm_feedback` (+ `log10T_heat_hmcode`), see section 1.c of
  `WHM-CLASS/explanatory.ini`; the python wrapper returns the individual terms (`get_whm_terms`). Install with
  `cd WHM-CLASS; make -j class; make libclass.a; pip install . --no-build-isolation`; `pytest python/test_whm.py`
  checks the installation, `WHM-CLASS/notebooks/whm_class_vs_camb.ipynb` compares the two implementations for a
  fiducial cosmology, for the full spectrum and term by term (with and without compensation), and
  `WHM-CLASS/notebooks/whm_class_lpt.ipynb` computes the paper's spectrum, 1-loop LPT (velocileptors) + WHM terms.
- `WHM-notebooks/`: the paper-figure notebooks with their inputs, caches and figures.

The two implementations agree in P_WHM/P_lin to 0.1 % (massless neutrinos) and 0.2 % (massive neutrinos) for
z <= 2 and k <= 10 h/Mpc, i.e. to the level at which their HMcode-2020 modules agree.
