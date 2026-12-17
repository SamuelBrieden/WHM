"""Regression test of the web-halo model (non_linear = whm) in WHM-CLASS.

Run `pytest python/test_whm.py` (or `python -m pytest python/test_whm.py`) once classy is installed. The reference
values are P_WHM/P_lin from WHM-CAMB (halofit_version 'brieden2025_tweaked', AccuracyBoost 2, high-precision transfers,
50 k per log interval) for a Planck-like cosmology with massless neutrinos; the two codes agree to 0.03 % at these
points and to 0.1 % everywhere for z <= 2 and k <= 10 h/Mpc (0.2 % with massive neutrinos), so the 0.3 % tolerance
leaves room for the precision settings of CLASS. The other tests check the structure of the output (sum rule,
large-scale limit, options, baryonic feedback) within CLASS itself.
"""
import numpy as np
import pytest
from classy import Class

COSMO = {"output": "mPk", "h": 0.6736, "omega_b": 0.02237, "omega_cdm": 0.12, "n_s": 0.9649, "A_s": 2.1e-9,
         "tau_reio": 0.0544, "N_ur": 3.044, "T_cmb": 2.7255, "z_pk": "0, 1", "P_k_max_h/Mpc": 30.}
H = COSMO["h"]
TOLERANCE = 3e-3

# P_WHM/P_lin of WHM-CAMB (Sheth & Tormen mass function, constant-density profiles) at k [h/Mpc]
REFERENCE = {
    0.: [(0.01, 1.00006), (0.03, 1.00058), (0.1, 1.01937), (0.2, 1.13763), (0.3, 1.40220), (0.5, 2.24382), (0.7, 3.45133),
         (1., 5.71907), (1.5, 9.84491), (2., 13.57168), (3., 19.29190), (5., 27.04582), (7., 32.67964), (10., 38.94586)],
    1.: [(0.01, 1.00000), (0.03, 1.00004), (0.1, 1.00169), (0.2, 1.01610), (0.3, 1.06298), (0.5, 1.27769), (0.7, 1.65249),
         (1., 2.47889), (1.5, 4.40639), (2., 6.72119), (3., 11.36486), (5., 18.16593), (7., 22.48074), (10., 26.88373)]}
# the same for the other halo mass functions and profiles at k = 0.3, 1, 3, 10 h/Mpc and z = 0
REFERENCE_VARIANTS = {
    ("warren", "constant_density"): [(0.3, 1.41167), (1., 5.98706), (3., 21.04137), (10., 41.64264)],
    ("despali", "constant_density"): [(0.3, 1.39762), (1., 5.78575), (3., 20.73214), (10., 43.60684)],
    ("sheth_tormen", "thin_web"): [(0.3, 1.40356), (1., 5.81668), (3., 19.92604), (10., 39.72592)]}

TERMS = ("halo", "filament", "sheet")


def run(extra):
    cosmo = Class()
    cosmo.set({**COSMO, **extra})
    cosmo.compute()
    return cosmo


def ratio(cosmo, k, z):
    """P_nl/P_lin at k in h/Mpc, through the splines of classy (never interpolate the stored grid)."""
    return cosmo.pk(k*H, z)/cosmo.pk_lin(k*H, z)


@pytest.fixture(scope="module")
def whm():
    return run({"non_linear": "whm"})


def test_against_whm_camb(whm):
    for z, table in REFERENCE.items():
        for k, ref in table:
            assert abs(ratio(whm, k, z)/ref - 1.) < TOLERANCE, f"P_WHM/P_lin at k = {k} h/Mpc, z = {z}"


@pytest.mark.parametrize("variant", list(REFERENCE_VARIANTS))
def test_variants_against_whm_camb(variant):
    hmf, profile = variant
    cosmo = run({"non_linear": "whm", "whm_hmf": hmf, "whm_profile": profile})
    for k, ref in REFERENCE_VARIANTS[variant]:
        assert abs(ratio(cosmo, k, 0.)/ref - 1.) < TOLERANCE, f"{hmf}, {profile} at k = {k} h/Mpc"


def test_sum_rule(whm):
    """P_nl = feedback_response * [P_lin + sum_X (U_X - C_X)], exact on the stored grid (z = 0 is a grid point),
    to ~1e-5 between the stored redshifts where the pieces are interpolated separately."""
    for z, rtol in ((0., 1e-10), (1., 1e-4)):
        t = whm.get_whm_terms(z)
        total = t["linear"] + sum(t[name] - t[name + "_compensation"] for name in TERMS)
        assert np.allclose(t["nonlinear"], total, rtol=rtol, atol=0.)
        assert np.allclose(t["feedback_response"], 1., rtol=rtol, atol=0.)
        assert np.all(t["k"] > 0.) and all(np.all(t[name] > 0.) for name in TERMS)
    # on the stored grid every term is positive (between the stored redshifts the interpolated sheet compensation,
    # which oscillates through W_t^2(k r_nl), can undershoot zero at the 1e-6 level of P_nl where it is negligible)
    grid = whm.get_whm_terms_and_k_and_z()
    total = grid["linear"] + sum(grid[name] - grid[name + "_compensation"] for name in TERMS)
    assert np.allclose(grid["nonlinear"], total, rtol=1e-10, atol=0.)
    assert grid["halo"].shape == (len(grid["k"]), len(grid["z"]))
    assert all(np.all(grid[name] > 0.) and np.all(grid[name + "_compensation"] > 0.) for name in TERMS)


def test_large_scale_limit(whm):
    """The compensation removes the shot noise of the 1-object terms: each compensated term vanishes as k -> 0."""
    t = whm.get_whm_terms(0., h_units=True)
    low = t["k"] <= 2e-3
    assert low.any()
    for name in TERMS:
        assert np.all(np.abs(t[name] - t[name + "_compensation"])[low]/t["linear"][low] < 1e-4)
    assert abs(ratio(whm, 1e-3, 0.) - 1.) < 1e-4


def test_cold_sigma_options_without_neutrinos():
    """Without massive neutrinos the two cold-sigma(R) conventions coincide and the cb spectrum equals the total one."""
    cosmo = run({"non_linear": "whm", "whm_sigma_pk_type": "cb"})
    whm_default = run({"non_linear": "whm"})
    for k in (0.1, 1., 10.):
        assert abs(ratio(cosmo, k, 0.)/ratio(whm_default, k, 0.) - 1.) < 1e-12


def test_massive_neutrinos():
    """With massive neutrinos the total-matter terms carry (1 - f_nu)^2 relative to the cold ones; the cb ratio is larger."""
    cosmo = run({"non_linear": "whm", "N_ur": 2.0308, "N_ncdm": 1, "m_ncdm": 0.1})
    total = cosmo.get_whm_terms(0.)
    cold = cosmo.get_whm_terms(0., only_clustering_species=True)
    f_nu = cosmo.Omega_nu/cosmo.Omega_m()
    assert 0.001 < f_nu < 0.01
    k_high = total["k"] > 1.
    assert np.allclose(total["sheet"][k_high]/cold["sheet"][k_high], (1. - f_nu)**2, rtol=1e-3)
    assert cosmo.pk_cb(1., 0.)/cosmo.pk_cb_lin(1., 0.) > cosmo.pk(1., 0.)/cosmo.pk_lin(1., 0.)


def test_feedback_response():
    """whm_feedback = hmcode2020 multiplies the dark-matter-only model by HMcode-2020's own feedback response."""
    T = 8.0
    whm_fb = run({"non_linear": "whm", "whm_feedback": "hmcode2020", "log10T_heat_hmcode": T})
    whm_dmo = run({"non_linear": "whm"})
    hm_fb = run({"non_linear": "hmcode", "hmcode_version": "2020_baryonic_feedback", "log10T_heat_hmcode": T})
    hm_dmo = run({"non_linear": "hmcode", "hmcode_version": "2020"})
    for z in (0., 1.):
        for k in (0.05, 0.3, 1., 3., 10.):
            response = whm_fb.pk(k*H, z)/whm_dmo.pk(k*H, z)
            assert abs(response/(hm_fb.pk(k*H, z)/hm_dmo.pk(k*H, z)) - 1.) < 1e-8, f"k = {k}, z = {z}"
        assert whm_fb.pk(10.*H, z)/whm_dmo.pk(10.*H, z) < 0.95      # feedback suppresses small scales
        assert abs(whm_fb.pk(0.01*H, z)/whm_dmo.pk(0.01*H, z) - 1.) < 1e-2
        t = whm_fb.get_whm_terms(z)
        total = t["linear"] + sum(t[name] - t[name + "_compensation"] for name in TERMS)
        assert np.allclose(t["nonlinear"], t["feedback_response"]*total, rtol=1e-10, atol=0.)
        t_dmo = whm_dmo.get_whm_terms(z)
        assert np.allclose(t["halo"], t_dmo["halo"], rtol=1e-12, atol=0.)   # the terms stay dark-matter-only


def test_wrong_options_are_rejected():
    for extra in ({"whm_hmf": "tinker"}, {"whm_profile": "gaussian"}, {"whm_sigma_pk_type": "total"}, {"whm_feedback": "agn"}):
        with pytest.raises(Exception):
            run({"non_linear": "whm", **extra})
    with pytest.raises(Exception):
        run({"non_linear": "hmcode"}).get_whm_terms(0.)
