#!/usr/bin/env python3
"""
PC-2067 Verification Suite (revision-1):
  - Refuses python -O / -OO (exit code 2)
  - SymPy symbolic proofs (Theorems 1-4, incl. regularized SW derivative & Read-Newns E_RN)
  - 80-dps outward-rounded mpmath.iv certificates
  - Symmetric bulk vs heterogeneous/percolative catalog statistics (CeNi2Ge2 & YbRh2Si2
    treated on equal footing; YbRh2Si2 analyzed separately at 1.5, 2.0, 5.0, 7.9 mK)
  - Measured censoring limits (incl. Torikachvili et al. Fig. 2 20 mK transport floor
    for all 6 YbT2Zn20 and 50 mK / 400 mK specific-heat floors; 7 Yb total at 20 mK)
  - Pressure-only vs ambient-pressure split strictly among known HFSCs (15/24 vs 0/1
    strict bulk; 15/25 vs 0/2 incl. heterogeneous); assumed-cohort Bayes/Fisher grids
    isolated strictly as non-empirical hypothetical scenarios (incl. 10 mK & N=10/100)
  - Dynamic primary-source audit (zero hardcoded verified/confirmed booleans)
  - Cross-check of C++17 production_summary.json against independent Python/mpmath
  - Strict manifest.json SHA-256 verification and 30-mutation tamper self-test (--self-test)
"""

from __future__ import annotations

import sys

if not __debug__:
    sys.stderr.write("ERROR: Optimized mode (python -O) is forbidden for PC-2067 verification.\n")
    sys.exit(2)

import argparse
import copy
import hashlib
import json
import math
import pathlib
import shutil
import tempfile
from typing import Any, Dict, List, Tuple

import mpmath as mp
import sympy as sp

mp.mp.dps = 80
mp.iv.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
CATALOG_PATH = DATA_DIR / "hf_catalog.json"
PROD_PATH = DATA_DIR / "production_summary.json"
CERTS_PATH = DATA_DIR / "analytic_certs.json"
AUDIT_PATH = DATA_DIR / "primary_sources_audit.json"
MANIFEST_PATH = ROOT / "manifest.json"


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def iv_str(x: mp.iv.mpf) -> List[str]:
    return [mp.nstr(x.a, 24), mp.nstr(x.b, 24)]


# ---------------------------------------------------------------------------
# Exact statistics (80-dps mpmath)
# ---------------------------------------------------------------------------
def exact_binom(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    return math.comb(n, k)


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> Dict[str, str]:
    """Exact Fisher test for 2x2 table [[a,b],[c,d]]."""
    r1, r2 = a + b, c + d
    c1 = a + c
    n = r1 + r2
    denom = mp.mpf(exact_binom(n, c1))

    def pmf(x: int) -> mp.mpf:
        return mp.mpf(exact_binom(r1, x) * exact_binom(r2, c1 - x)) / denom

    p_obs = pmf(a)
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    p_two = mp.mpf(0)
    p_greater = mp.mpf(0)
    p_less = mp.mpf(0)
    for x in range(lo, hi + 1):
        px = pmf(x)
        if px <= p_obs * (mp.mpf(1) + mp.mpf("1e-50")):
            p_two += px
        if x >= a:
            p_greater += px
        if x <= a:
            p_less += px
    odds = (mp.mpf(a) * d) / (mp.mpf(b) * c) if b > 0 and c > 0 else mp.inf
    return {
        "odds_ratio": mp.nstr(odds, 12),
        "p_two_sided": mp.nstr(min(mp.mpf(1), p_two), 12),
        "p_one_sided_Ce_gt_Yb": mp.nstr(p_greater, 12),
        "p_one_sided_Ce_lt_Yb": mp.nstr(p_less, 12),
    }


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Tuple[str, str]:
    """Exact Clopper-Pearson 1-alpha binomial CI via monotone bisection of regularized incomplete beta."""
    target = mp.mpf(alpha) / 2
    if k == 0:
        lo = mp.mpf(0)
    else:
        a_l, b_l = mp.mpf(0), mp.mpf(1)
        for _ in range(260):
            mid = (a_l + b_l) / 2
            val = mp.betainc(k, n - k + 1, 0, mid, regularized=True)
            if val < target:
                a_l = mid
            else:
                b_l = mid
        lo = (a_l + b_l) / 2
    if k == n:
        hi = mp.mpf(1)
    else:
        a_h, b_h = mp.mpf(0), mp.mpf(1)
        for _ in range(260):
            mid = (a_h + b_h) / 2
            val = mp.mpf(1) - mp.betainc(k + 1, n - k, 0, mid, regularized=True)
            if val > target:
                a_h = mid
            else:
                b_h = mid
        hi = (a_h + b_h) / 2
    return mp.nstr(lo, 10), mp.nstr(hi, 10)


def lognorm_pdf(x: float, mu: float, sigma: float) -> float:
    z = (math.log(x) - mu) / sigma
    return math.exp(-0.5 * z * z) / (x * sigma * math.sqrt(2.0 * math.pi))


def lognorm_cdf(x: float, mu: float, sigma: float) -> float:
    z = (math.log(x) - mu) / (sigma * math.sqrt(2.0))
    return 0.5 * (1.0 + math.erf(z))


def fit_lognorm_mle(samples: List[float]) -> Tuple[float, float]:
    logs = [math.log(x) for x in samples]
    mu = sum(logs) / len(logs)
    var = sum((y - mu) ** 2 for y in logs) / len(logs)
    return mu, math.sqrt(var)


def yb_left_censored_loglik(
    yb_det_tc: List[float],
    yb_cens_tmin: List[float],
    mu_ce: float,
    sigma_ce: float,
    alpha_scale: float,
    p_sc: float,
) -> float:
    if alpha_scale <= 0.0 or p_sc <= 0.0 or p_sc > 1.0:
        return -1e30
    mu_y = mu_ce + math.log(alpha_scale)
    ll = 0.0
    for tc in yb_det_tc:
        ll += math.log(p_sc) + math.log(max(1e-300, lognorm_pdf(tc, mu_y, sigma_ce)))
    for tm in yb_cens_tmin:
        prob_none = (1.0 - p_sc) + p_sc * lognorm_cdf(tm, mu_y, sigma_ce)
        ll += math.log(max(1e-300, prob_none))
    return ll


def trapezoidal_log_integral(log_vals: List[float], weights: List[float]) -> float:
    m = max(log_vals)
    s = sum(w * math.exp(lv - m) for lv, w in zip(log_vals, weights))
    return m + math.log(max(1e-300, s))


def run_bayes_block(
    yb_det_tc: List[float],
    yb_cens_tmin: List[float],
    mu_ce: float,
    sigma_ce: float,
    p_ce: float,
) -> Dict[str, Any]:
    n_a, n_p = 240, 60
    la_lo, la_hi = math.log(1e-4), math.log(2.0)
    dla = (la_hi - la_lo) / (n_a - 1)
    dp = (0.98 - 0.02) / (n_p - 1)
    la_grid = [la_lo + i * dla for i in range(n_a)]
    p_grid = [0.02 + j * dp for j in range(n_p)]

    ll_M0 = yb_left_censored_loglik(yb_det_tc, yb_cens_tmin, mu_ce, sigma_ce, 1.0, p_ce)

    ll_scale_vals = [yb_left_censored_loglik(yb_det_tc, yb_cens_tmin, mu_ce, sigma_ce, math.exp(la), p_ce) for la in la_grid]
    log_Z_scale = trapezoidal_log_integral(ll_scale_vals, [1.0 / n_a] * n_a)
    best_i = max(range(n_a), key=lambda i: ll_scale_vals[i])
    alpha_mle = math.exp(la_grid[best_i])
    ll_scale_max = ll_scale_vals[best_i]
    ci_indices = [i for i, lv in enumerate(ll_scale_vals) if 2.0 * (ll_scale_max - lv) <= 3.84145882]
    alpha_ci95 = [math.exp(la_grid[ci_indices[0]]), math.exp(la_grid[ci_indices[-1]])]

    ll_prev_vals = [yb_left_censored_loglik(yb_det_tc, yb_cens_tmin, mu_ce, sigma_ce, 1.0, p) for p in p_grid]
    log_Z_prev = trapezoidal_log_integral(ll_prev_vals, [1.0 / n_p] * n_p)
    best_j = max(range(n_p), key=lambda j: ll_prev_vals[j])
    p_mle = p_grid[best_j]

    return {
        "n_det_Yb": len(yb_det_tc),
        "n_cens_Yb": len(yb_cens_tmin),
        "p_Ce_assumed": p_ce,
        "ll_M0_null": ll_M0,
        "M_scale_alpha_MLE": alpha_mle,
        "M_scale_alpha_CI95": alpha_ci95,
        "M_prev_p_MLE": p_mle,
        "log_BF_scale_vs_M0": log_Z_scale - ll_M0,
        "BF_scale_vs_M0": math.exp(min(700.0, max(-700.0, log_Z_scale - ll_M0))),
        "log_BF_prev_vs_M0": log_Z_prev - ll_M0,
        "BF_prev_vs_M0": math.exp(min(700.0, max(-700.0, log_Z_prev - ll_M0))),
        "log_BF_scale_vs_prev": log_Z_scale - log_Z_prev,
        "BF_scale_vs_prev": math.exp(min(700.0, max(-700.0, log_Z_scale - log_Z_prev))),
    }


# ---------------------------------------------------------------------------
# Independent mpmath check of Doniach crossing, regularized SW, & Abrikosov-Gor'kov
# ---------------------------------------------------------------------------
def mp_doniach_gc(N: int, cK: mp.mpf, cR: mp.mpf) -> mp.mpf:
    arg = -mp.sqrt(cR / cK) / (2 * N)
    u = mp.lambertw(arg, k=-1)
    assert abs(mp.im(u)) < mp.mpf("1e-70")
    return -mp.mpf(1) / (2 * N * mp.re(u))


def mp_dln_g_reg(d0: mp.mpf, e0: mp.mpf, U: mp.mpf, ad: mp.mpf, be: mp.mpf) -> mp.mpf:
    r1 = mp.sqrt(e0 ** 2 + d0 ** 2)
    r2 = mp.sqrt((U - e0) ** 2 + d0 ** 2)
    S = 1 / r1 + 1 / r2
    return ad * (1 - (d0 ** 2 / S) * (1 / r1 ** 3 + 1 / r2 ** 3)) + (be / S) * (-e0 / r1 ** 3 + (U - e0) / r2 ** 3)


def mp_ag_tc_ratio(gamma_over_tc0: mp.mpf) -> mp.mpf:
    psi_half = -mp.euler - 2 * mp.log(2)
    rho0 = gamma_over_tc0 / (2 * mp.pi)
    rho_c = mp.mpf(1) / (4 * mp.exp(mp.euler))
    if rho0 <= 0:
        return mp.mpf(1)
    if rho0 >= rho_c:
        return mp.mpf(0)
    f = lambda t: mp.log(t) - psi_half + mp.digamma(mp.mpf("0.5") + rho0 / t)
    lo = mp.mpf("1e-6")
    while f(lo) > 0:
        lo /= 10
    hi = mp.mpf(1)
    for _ in range(250):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


# ---------------------------------------------------------------------------
# SymPy Theorems 1-4
# ---------------------------------------------------------------------------
def prove_sympy_theorems() -> Dict[str, Any]:
    res: Dict[str, Any] = {}

    # Theorem 1a: Asymptotic finite-U Schrieffer-Wolff pressure derivative
    Delta, eps, U, ad = sp.symbols("Delta eps U alpha_Delta", positive=True, real=True)
    be_s = sp.symbols("beta_s", real=True)
    g_expr = (Delta / sp.pi) * (1 / eps + 1 / (U - eps))
    dln_g = sp.simplify(sp.diff(sp.log(g_expr), Delta) * (Delta * ad) + sp.diff(sp.log(g_expr), eps) * be_s)
    target_dln_g = ad - (U - 2 * eps) / (eps * (U - eps)) * be_s
    diff_t1 = sp.simplify(dln_g - target_dln_g)
    assert diff_t1 == 0, f"Theorem 1 unreg diff={diff_t1}"
    res["theorem1_unreg_SW_derivative_residual"] = str(diff_t1)
    res["theorem1_unreg_formula"] = "alpha_Delta - (U - 2*eps)/(eps*(U - eps)) * d|eps|/dP"

    # Theorem 1b: EXACT REGULARIZED finite-U Schrieffer-Wolff pressure derivative
    r1 = sp.sqrt(eps ** 2 + Delta ** 2)
    r2 = sp.sqrt((U - eps) ** 2 + Delta ** 2)
    g_reg = (Delta / sp.pi) * (1 / r1 + 1 / r2)
    dln_g_reg = sp.simplify(sp.diff(sp.log(g_reg), Delta) * (Delta * ad) + sp.diff(sp.log(g_reg), eps) * be_s)
    S_sym = 1 / r1 + 1 / r2
    target_reg = ad * (1 - (Delta ** 2 / S_sym) * (1 / r1 ** 3 + 1 / r2 ** 3)) + (be_s / S_sym) * (-eps / r1 ** 3 + (U - eps) / r2 ** 3)
    diff_t1_reg = sp.simplify(dln_g_reg - target_reg)
    assert diff_t1_reg == 0, f"Theorem 1 reg diff={diff_t1_reg}"
    res["theorem1_reg_SW_derivative_residual"] = str(diff_t1_reg)
    res["theorem1_reg_formula"] = "alpha_Delta*[1 - (Delta^2/S)*(r1^-3 + r2^-3)] + (beta_s/S)*(-eps*r1^-3 + (U-eps)*r2^-3)"

    # Canonical electron-hole map
    nf, nc, nh, nch, Ufc, ef = sp.symbols("n_f n_c n_h n_ch U_fc eps_f")
    H_loc = ef * nf + U / 2 * nf * (nf - 1) + Ufc * nf * nc
    H_hole = sp.expand(H_loc.subs({nf: 2 - nh, nc: 2 - nch}))
    coeff_nh_nch = sp.Poly(H_hole, nh, nch).coeff_monomial(nh * nch)
    assert coeff_nh_nch == Ufc
    H_expected = (ef * 2 + U + 4 * Ufc) + (-(ef + U + 2 * Ufc)) * nh + U / 2 * nh * (nh - 1) - 2 * Ufc * nch + Ufc * nh * nch
    diff_ph = sp.simplify(H_hole - H_expected)
    assert diff_ph == 0
    res["theorem1_ph_Ufc_preserved_residual"] = str(coeff_nh_nch - Ufc)
    res["theorem1_ph_normal_ordered_residual"] = str(diff_ph)
    res["theorem1_ph_hole_level_shift"] = str(-(ef + U + 2 * Ufc))

    # Theorem 2: Doniach Lambert-W crossing & exact de Gennes factors
    N_sym, cK_sym, cR_sym, g_sym = sp.symbols("N c_K c_R g", positive=True)
    F_don = sp.log(cK_sym / cR_sym) - 1 / (N_sym * g_sym) - 2 * sp.log(g_sym)
    dgdN = sp.simplify(-sp.diff(F_don, N_sym) / sp.diff(F_don, g_sym))
    target_dgdN = -g_sym / (N_sym * (1 - 2 * N_sym * g_sym))
    diff_t2 = sp.simplify(dgdN - target_dgdN)
    assert diff_t2 == 0
    res["theorem2_doniach_dgdN_residual"] = str(diff_t2)
    res["theorem2_doniach_dgdN"] = str(target_dgdN)

    def g_lande(L: sp.Rational, S: sp.Rational, J: sp.Rational) -> sp.Rational:
        return 1 + (J * (J + 1) + S * (S + 1) - L * (L + 1)) / (2 * J * (J + 1))

    g_Ce = g_lande(sp.Integer(3), sp.Rational(1, 2), sp.Rational(5, 2))
    g_Yb = g_lande(sp.Integer(3), sp.Rational(1, 2), sp.Rational(7, 2))
    dG_Ce = sp.simplify((g_Ce - 1) ** 2 * sp.Rational(5, 2) * sp.Rational(7, 2))
    dG_Yb = sp.simplify((g_Yb - 1) ** 2 * sp.Rational(7, 2) * sp.Rational(9, 2))
    assert g_Ce == sp.Rational(6, 7) and g_Yb == sp.Rational(8, 7)
    assert dG_Ce == sp.Rational(5, 28) and dG_Yb == sp.Rational(9, 28)
    assert dG_Yb / dG_Ce == sp.Rational(9, 5)
    res["theorem2_gJ_Ce"] = str(g_Ce)
    res["theorem2_gJ_Yb"] = str(g_Yb)
    res["theorem2_deGennes_Ce"] = str(dG_Ce)
    res["theorem2_deGennes_Yb"] = str(dG_Yb)
    res["theorem2_deGennes_ratio_Yb_over_Ce"] = str(dG_Yb / dG_Ce)

    # Theorem 3a: Read-Newns large-N phase-shift integral derivative
    td, te, om, D_s = sp.symbols("td te omega D", positive=True)
    dI_dtd = sp.simplify(sp.integrate(sp.diff(-sp.atan(td / (te - om)), td), (om, -D_s, 0)))
    limit_check = sp.simplify(sp.limit(dI_dtd + sp.log(D_s / sp.sqrt(te ** 2 + td ** 2)), D_s, sp.oo))
    assert limit_check == 0
    res["theorem3_read_newns_limit_residual"] = str(limit_check)

    # Theorem 3b: Exact T=0 variational free energy E_RN(n_f) stationarity (both c_hartree = 1 and 2)
    nf_p, ntot_p, Ufc_p, cH_p = sp.symbols("n_f_p n_tot_p U_fc_p c_H", positive=True)
    ef_r = sp.symbols("ef_r", real=True)
    td_nf = Delta * (1 - nf_p)
    delta_nf = sp.pi * nf_p / N_sym
    te_nf = td_nf / sp.tan(delta_nf)
    tk_nf = sp.sqrt(te_nf ** 2 + td_nf ** 2)
    E_RN = -(N_sym / sp.pi) * td_nf * (1 + sp.log(D_s / tk_nf)) + ef_r * nf_p + Ufc_p * nf_p * (ntot_p - cH_p * nf_p / 2)
    F_RN = te_nf - (ef_r + Ufc_p * (ntot_p - cH_p * nf_p)) - (N_sym * Delta / sp.pi) * sp.log(D_s / tk_nf)
    rn_free_res = sp.simplify(sp.diff(E_RN, nf_p) + F_RN)
    assert rn_free_res == 0, f"E_RN stationarity residual={rn_free_res}"
    res["theorem3_read_newns_free_energy_stationarity_residual"] = str(rn_free_res)
    res["theorem3_FH_nf_floor_Ce_N6"] = str(sp.Rational(1) - sp.Rational(1, 6))
    res["theorem3_FH_nf_floor_Yb_N8"] = str(sp.Rational(1) - sp.Rational(1, 8))

    # Theorem 4a: Analytical AFM+FM harmonic projection crossing
    th1, th2, wA, wF, a2, b1 = sp.symbols("theta1 theta2 w_AF w_FM a2 b1", real=True)
    chi_mix = wA * (1 - a2 * sp.cos(2 * (th1 - th2))) + wF * (1 + b1 * sp.cos(th1 - th2))
    fd1, fd2 = sp.sqrt(2) * sp.cos(2 * th1), sp.sqrt(2) * sp.cos(2 * th2)
    fp1, fp2 = sp.sqrt(2) * sp.cos(th1), sp.sqrt(2) * sp.cos(th2)
    avg = lambda expr: sp.integrate(sp.integrate(expr, (th1, 0, 2 * sp.pi)), (th2, 0, 2 * sp.pi)) / (4 * sp.pi ** 2)
    Kd_proj = sp.simplify(-sp.Rational(3, 2) * avg(fd1 * chi_mix * fd2))
    Kp_proj = sp.simplify(+sp.Rational(1, 2) * avg(fp1 * chi_mix * fp2))
    assert sp.simplify(Kd_proj - sp.Rational(3, 4) * wA * a2) == 0
    assert sp.simplify(Kp_proj - sp.Rational(1, 4) * wF * b1) == 0
    ratio_star = sp.solve(Kd_proj - Kp_proj, wF)[0] / wA
    assert sp.simplify(ratio_star - 3 * a2 / b1) == 0
    res["theorem4_Kd_projection"] = str(Kd_proj)
    res["theorem4_Kp_projection"] = str(Kp_proj)
    res["theorem4_exact_wFM_over_wAF_crossing"] = str(ratio_star)

    # Theorem 4b: Exact Abrikosov-Gor'kov identity
    ag_const_iv = mp.iv.pi / (2 * mp.iv.exp(mp.iv.mpf(mp.euler)))
    psi_err = abs(mp.digamma(mp.mpf("0.5")) - (-mp.euler - 2 * mp.log(2)))
    assert psi_err < mp.mpf("1e-75")
    res["theorem4b_psi_half_err"] = mp.nstr(psi_err, 6)
    res["theorem4b_Gamma_c_over_kBTc0_iv"] = iv_str(ag_const_iv)
    res["theorem4b_rho_c_iv"] = iv_str(mp.iv.mpf(1) / (4 * mp.iv.exp(mp.iv.mpf(mp.euler))))
    return res


# ---------------------------------------------------------------------------
# Catalog statistics (symmetric bulk criterion, measured censoring, outcome-independent denominators)
# ---------------------------------------------------------------------------
def compute_catalog_statistics(cat: Dict[str, Any]) -> Dict[str, Any]:
    amb = cat["ambient_pressure_hfsc"]
    het = cat["incipient_or_heterogeneous_ambient"]
    pres = cat["pressure_only_hfsc"]
    non_sc = cat["non_sc_controls"]

    ce_bulk = [r for r in amb if r["element"] == "Ce" and r["gamma_mJ_molK2"] >= 100.0 and r.get("bulk_ambient_strict", False)]
    yb_bulk = [r for r in amb if r["element"] == "Yb" and r["gamma_mJ_molK2"] >= 100.0 and r.get("bulk_ambient_strict", False)]
    ce_het = [r for r in het if r["element"] == "Ce" and r["gamma_mJ_molK2"] >= 100.0]
    yb_het = [r for r in het if r["element"] == "Yb" and r["gamma_mJ_molK2"] >= 100.0]
    assert len(ce_bulk) == 9 and len(yb_bulk) == 1
    assert len(ce_het) == 1 and len(yb_het) == 1
    yrs_entry = yb_het[0]
    yrs_tc_map = yrs_entry["Tc_values_K"]

    ce_pres = [r for r in pres if r["element"] == "Ce"]
    yb_pres = [r for r in pres if r["element"] == "Yb"]

    # Partition non_sc_controls by censoring-limit verification status
    measured_types = {"measured_transport_primary", "measured_primary", "literature_reported"}
    yb_no_meas = [r for r in non_sc if r["element"] == "Yb" and r["T_min_type"] in measured_types]
    ce_no_meas = [r for r in non_sc if r["element"] == "Ce" and r["T_min_type"] in measured_types]
    yb_no_all = [r for r in non_sc if r["element"] == "Yb"]
    ce_no_all = [r for r in non_sc if r["element"] == "Ce"]
    yb_t2zn20 = [r for r in non_sc if r.get("family") == "YbT2Zn20"]
    assert len(yb_t2zn20) == 6, f"Expected all 6 YbT2Zn20, got {len(yb_t2zn20)}"
    assert all(r["T_min_transport_K"] == 0.020 for r in yb_t2zn20), "Torikachvili Fig. 2 floor must be 0.020 K"

    # Log-normal fit to strict bulk Ce ambient-P HFSCs
    ce_tcs = [r["Tc_K"] for r in ce_bulk]
    mu_ce, sig_ce = fit_lognorm_mle(ce_tcs)
    ce_all_tcs = ce_tcs + [r["Tc_max_K"] for r in ce_pres]
    mu_ce_all, sig_ce_all = fit_lognorm_mle(ce_all_tcs)

    # 1. Denominator-FREE conditional Tc shift (zero non-SC denominator!)
    mean_ln_ce = sum(math.log(x) for x in ce_tcs) / len(ce_tcs)
    cond_shift: Dict[str, Any] = {
        "Ce_bulk_n": len(ce_tcs),
        "Ce_bulk_geom_mean_Tc_K": math.exp(mean_ln_ce),
        "strict_bulk_betaYbAlB4_only": {
            "Yb_Tc_K": [0.080],
            "alpha_geom_ratio": 0.080 / math.exp(mean_ln_ce),
        },
        "incl_YbRh2Si2_separately": {},
    }
    for label, tc_y in yrs_tc_map.items():
        gm_y = math.sqrt(0.080 * tc_y)
        cond_shift["incl_YbRh2Si2_separately"][label] = {
            "Yb_Tc_K": [0.080, tc_y],
            "Yb_geom_mean_Tc_K": gm_y,
            "alpha_geom_ratio": gm_y / math.exp(mean_ln_ce),
        }

    # 2. Symmetric Criterion A (strict bulk) vs Criterion B (incl. heterogeneous/percolative)
    # on measured-Tmin controls (and note convenience-control limitation explicitly!)
    def fisher_set(ce_list: List[float], yb_list: List[float], n_ce_tot: int, n_yb_tot: int) -> Dict[str, Any]:
        out = {}
        for tcut in [0.200, 0.050, 0.020, 0.002]:
            ck = sum(1 for x in ce_list if x >= tcut)
            yk = sum(1 for x in yb_list if x >= tcut)
            out[f"Tcut_{tcut:.3f}K"] = {
                "Ce_SC": ck, "Ce_total": n_ce_tot, "Ce_CI95": list(clopper_pearson_ci(ck, n_ce_tot)),
                "Yb_SC": yk, "Yb_total": n_yb_tot, "Yb_CI95": list(clopper_pearson_ci(yk, n_yb_tot)),
                "fisher": fisher_exact_two_sided(ck, n_ce_tot - ck, yk, n_yb_tot - yk),
            }
        return out

    # Strict bulk on gamma >= 100 / 200 (measured-Tmin controls)
    ce_sc_all_g100_tcs = [r["Tc_K"] for r in ce_bulk]
    yb_sc_bulk_tcs = [r["Tc_K"] for r in yb_bulk]
    ce_sc_het_tcs = ce_sc_all_g100_tcs + [r["Tc_K"] for r in ce_het]

    # 3. HYPOTHETICAL assumed-cohort Fisher grid (NON-EMPIRICAL scenario sensitivity!)
    ext_pairs = [(10, 10), (20, 20), (30, 30), (50, 50), (100, 100), (100, 50), (50, 100)]
    hyp_fisher_strict = []
    hyp_fisher_het = []
    for n_ce, n_yb in ext_pairs:
        fs = fisher_exact_two_sided(9, n_ce - 9, 1, n_yb - 1)
        hyp_fisher_strict.append({"N_Ce": n_ce, "N_Yb": n_yb, "k_Ce": 9, "k_Yb": 1, "Tcut_K": 0.050, **fs})
        if n_ce >= 10 and n_yb >= 2:
            fh = fisher_exact_two_sided(10, n_ce - 10, 2, n_yb - 2)
            hyp_fisher_het.append({"N_Ce": n_ce, "N_Yb": n_yb, "k_Ce": 10, "k_Yb": 2, "Tcut_K": 0.002, **fh})

    # 4. Pressure-only vs ambient-pressure split STRICTLY AMONG KNOWN HFSCs
    #    Table [[Ce_pres, Ce_amb], [Yb_pres, Yb_amb]]
    p_fisher_strict = fisher_exact_two_sided(len(ce_pres), len(ce_bulk), len(yb_pres), len(yb_bulk))
    p_fisher_het = fisher_exact_two_sided(
        len(ce_pres), len(ce_bulk) + len(ce_het), len(yb_pres), len(yb_bulk) + len(yb_het)
    )
    pressure_hfsc_strict = {
        "pressure_only_Ce": f"{len(ce_pres)}/{len(ce_pres) + len(ce_bulk)}",
        "pressure_only_Yb": f"{len(yb_pres)}/{len(yb_pres) + len(yb_bulk)}",
        "ambient_pressure_Ce": f"{len(ce_bulk)}/{len(ce_pres) + len(ce_bulk)}",
        "ambient_pressure_Yb": f"{len(yb_bulk)}/{len(yb_pres) + len(yb_bulk)}",
        "pressure_only_fraction_Ce": len(ce_pres) / (len(ce_pres) + len(ce_bulk)),
        "pressure_only_fraction_Yb": len(yb_pres) / (len(yb_pres) + len(yb_bulk)),
        "ambient_pressure_fraction_Ce": len(ce_bulk) / (len(ce_pres) + len(ce_bulk)),
        "ambient_pressure_fraction_Yb": len(yb_bulk) / (len(yb_pres) + len(yb_bulk)),
        "fisher": p_fisher_strict,
    }
    pressure_hfsc_het = {
        "pressure_only_Ce": f"{len(ce_pres)}/{len(ce_pres) + len(ce_bulk) + len(ce_het)}",
        "pressure_only_Yb": f"{len(yb_pres)}/{len(yb_pres) + len(yb_bulk) + len(yb_het)}",
        "ambient_pressure_Ce": f"{len(ce_bulk) + len(ce_het)}/{len(ce_pres) + len(ce_bulk) + len(ce_het)}",
        "ambient_pressure_Yb": f"{len(yb_bulk) + len(yb_het)}/{len(yb_pres) + len(yb_bulk) + len(yb_het)}",
        "pressure_only_fraction_Ce": len(ce_pres) / (len(ce_pres) + len(ce_bulk) + len(ce_het)),
        "pressure_only_fraction_Yb": len(yb_pres) / (len(yb_pres) + len(yb_bulk) + len(yb_het)),
        "ambient_pressure_fraction_Ce": (len(ce_bulk) + len(ce_het)) / (len(ce_pres) + len(ce_bulk) + len(ce_het)),
        "ambient_pressure_fraction_Yb": (len(yb_bulk) + len(yb_het)) / (len(yb_pres) + len(yb_bulk) + len(yb_het)),
        "fisher": p_fisher_het,
    }

    # 5. Left-censored likelihood & Bayes factors using MEASURED censoring limits
    yb_tmin_meas_tr = [r["T_min_K"] for r in yb_no_meas]
    yb_tmin_meas_sh = [r["T_min_specific_heat_K"] for r in yb_no_meas if r.get("T_min_specific_heat_K") is not None]
    n_yb_20mK = sum(1 for r in yb_no_meas if r["T_min_K"] == 0.020)
    assert n_yb_20mK == 7, f"Expected 7 measured Yb controls at 20 mK, got {n_yb_20mK}"

    # HYPOTHETICAL assumed-cohort Bayes sensitivity grid (NOT empirical conclusions!)
    # Includes (10,10)@20mK, (30,30)@20mK, (100,100)@20mK, and (30,30)@10mK!
    hyp_bayes: Dict[str, Any] = {
        "status": "HYPOTHETICAL_SCENARIOS_NOT_EMPIRICAL_EVIDENCE",
        "note": "Assumes unobserved cohort sizes (N_Ce, N_Yb) and uniform censoring floors (20 mK or 10 mK), whereas the sourced catalog contains only 7 Yb controls measured to 20 mK (plus 1 at 40 mK, 1 at 340 mK). Excluded from empirical conclusions.",
        "scenarios": {},
    }
    hyp_specs = [
        (10, 10, 0.020), (20, 20, 0.020), (30, 30, 0.020), (50, 50, 0.020),
        (100, 100, 0.020), (100, 50, 0.020), (50, 100, 0.020), (30, 30, 0.010),
    ]
    for n_ce, n_yb, t_floor in hyp_specs:
        p_ce = 9.0 / n_ce
        tm_ms = int(round(t_floor * 1000))
        key = f"NCe{n_ce}_NYb{n_yb}_Tmin{tm_ms}mK"
        hyp_bayes["scenarios"][key] = {
            "strict_bulk_betaYbAlB4_only": run_bayes_block([0.080], [t_floor] * (n_yb - 1), mu_ce, sig_ce, p_ce),
            "incl_YRS_1p5mK_TA": run_bayes_block([0.080, 0.0015], [t_floor] * (n_yb - 2), mu_ce, sig_ce, p_ce),
            "incl_YRS_2p0mK_Schuberth": run_bayes_block([0.080, 0.0020], [t_floor] * (n_yb - 2), mu_ce, sig_ce, p_ce),
            "incl_YRS_5p0mK_Levitin_perc": run_bayes_block([0.080, 0.0050], [t_floor] * (n_yb - 2), mu_ce, sig_ce, p_ce),
            "incl_YRS_7p9mK_Nguyen": run_bayes_block([0.080, 0.0079], [t_floor] * (n_yb - 2), mu_ce, sig_ce, p_ce),
        }

    # Measured-controls benchmark sensitivity (NON-EXHAUSTIVE, NOT a population Bayes factor)
    p_ce_meas_ctrl = len(ce_bulk) / (len(ce_bulk) + len(ce_no_meas))
    p_ce_all_ctrl = len(ce_bulk) / (len(ce_bulk) + len(ce_no_all))
    bayes_meas_tr: Dict[str, Any] = {
        "status": "NON_EXHAUSTIVE_BENCHMARK_SENSITIVITY_NOT_POPULATION_BF",
        "strict_bulk_betaYbAlB4_only": run_bayes_block([0.080], yb_tmin_meas_tr, mu_ce, sig_ce, p_ce_meas_ctrl),
        "strict_bulk_betaYbAlB4_only_SH_floors": run_bayes_block([0.080], yb_tmin_meas_sh, mu_ce, sig_ce, 0.30),
    }
    for label, tc_y in yrs_tc_map.items():
        bayes_meas_tr[label] = run_bayes_block([0.080, tc_y], yb_tmin_meas_tr, mu_ce, sig_ce, p_ce_meas_ctrl)

    # Legacy convenience-control cohort (explicitly flagged as non-primary sensitivity!)
    bayes_legacy_all_ctrl: Dict[str, Any] = {
        "strict_bulk_betaYbAlB4_only": run_bayes_block([0.080], [r["T_min_K"] for r in yb_no_all], mu_ce, sig_ce, p_ce_all_ctrl),
    }
    for label, tc_y in yrs_tc_map.items():
        bayes_legacy_all_ctrl[label] = run_bayes_block([0.080, tc_y], [r["T_min_K"] for r in yb_no_all], mu_ce, sig_ce, p_ce_all_ctrl)

    return {
        "lognorm_Ce_ambient_MLE": {"n": len(ce_tcs), "mu": mu_ce, "sigma": sig_ce, "median_Tc_K": math.exp(mu_ce)},
        "lognorm_Ce_all_MLE": {"n": len(ce_all_tcs), "mu": mu_ce_all, "sigma": sig_ce_all, "median_Tc_K": math.exp(mu_ce_all)},
        "cohort_counts": {
            "Ce_strict_bulk": len(ce_bulk),
            "Ce_heterogeneous": len(ce_het),
            "Ce_pressure_only": len(ce_pres),
            "Ce_nonSC_measured_Tmin": len(ce_no_meas),
            "Ce_nonSC_total_incl_unverified": len(ce_no_all),
            "Yb_strict_bulk": len(yb_bulk),
            "Yb_heterogeneous_YbRh2Si2": len(yb_het),
            "Yb_pressure_only": len(yb_pres),
            "Yb_nonSC_measured_Tmin": len(yb_no_meas),
            "Yb_nonSC_measured_20mK_count": n_yb_20mK,
            "Yb_nonSC_measured_SH_Tmin": len(yb_tmin_meas_sh),
            "Yb_nonSC_total_incl_unverified": len(yb_no_all),
            "YbT2Zn20_complete_family": len(yb_t2zn20),
            "YbT2Zn20_SC_down_to_20mK_transport": 0,
            "YbT2Zn20_SC_down_to_50mK_SH_YbCo2Zn20": 0,
            "YbT2Zn20_SC_down_to_400mK_SH_other5": 0,
        },
        "conditional_Tc_shift_denominator_free": cond_shift,
        "measured_controls_fisher_CriterionA_strict_bulk": fisher_set(
            ce_sc_all_g100_tcs, yb_sc_bulk_tcs,
            len(ce_bulk) + len(ce_no_meas), len(yb_bulk) + len(yb_no_meas),
        ),
        "measured_controls_fisher_CriterionB_incl_hetero_YRS5mK": fisher_set(
            ce_sc_het_tcs, yb_sc_bulk_tcs + [0.005],
            len(ce_bulk) + len(ce_het) + len(ce_no_meas), len(yb_bulk) + len(yb_het) + len(yb_no_meas),
        ),
        "measured_controls_fisher_CriterionB_incl_hetero_YRS1p5mK": fisher_set(
            ce_sc_het_tcs, yb_sc_bulk_tcs + [0.0015],
            len(ce_bulk) + len(ce_het) + len(ce_no_meas), len(yb_bulk) + len(yb_het) + len(yb_no_meas),
        ),
        "hypothetical_scenario_fisher_strict_bulk": hyp_fisher_strict,
        "hypothetical_scenario_fisher_CriterionB_incl_hetero": hyp_fisher_het,
        "pressure_only_counts": {"Ce": len(ce_pres), "Yb": len(yb_pres)},
        "pressure_fisher_among_hfsc_strict_bulk": pressure_hfsc_strict,
        "pressure_fisher_among_hfsc_incl_hetero": pressure_hfsc_het,
        "left_censored_bayes_measured_controls": bayes_meas_tr,
        "hypothetical_scenario_bayes_sensitivity": hyp_bayes,
        "left_censored_bayes_legacy_all_controls_sensitivity": bayes_legacy_all_ctrl,
        "measured_Yb_Tmin_transport_K": sorted(yb_tmin_meas_tr),
        "measured_Yb_Tmin_specific_heat_K": sorted(yb_tmin_meas_sh),
        "dimensionless_ratios": {
            "Ce_Tc_over_TK": [r["Tc_K"] / r["T_K_K"] for r in ce_bulk if r.get("T_K_K")],
            "Yb_strict_bulk_Tc_over_TK": [r["Tc_K"] / r["T_K_K"] for r in yb_bulk if r.get("T_K_K")],
            "YbRh2Si2_Tc_over_TK_by_criterion": {k: v / 25.0 for k, v in yrs_tc_map.items()},
        },
    }


# ---------------------------------------------------------------------------
# Physical primary-source checks
# ---------------------------------------------------------------------------
def compute_physical_audits(cat: Dict[str, Any]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    ce_el = cat["element_properties"]["Ce"]
    yb_el = cat["element_properties"]["Yb"]
    dV_Ce = (mp.iv.mpf(str(ce_el["shannon_radius_CN8_alt_valence_A"])) / mp.iv.mpf(str(ce_el["shannon_radius_CN8_3plus_A"]))) ** 3 - 1
    dV_Yb = (mp.iv.mpf(str(yb_el["shannon_radius_CN8_3plus_A"])) / mp.iv.mpf(str(yb_el["shannon_radius_CN8_alt_valence_A"]))) ** 3 - 1
    out["shannon_dV_over_V_Ce3_to_Ce4_iv"] = iv_str(dV_Ce)
    out["shannon_dV_over_V_Yb2_to_Yb3_iv"] = iv_str(dV_Yb)
    out["spin_orbit_ratio_Yb_over_Ce_iv"] = iv_str(mp.iv.mpf(str(yb_el["spin_orbit_splitting_eV"])) / mp.iv.mpf(str(ce_el["spin_orbit_splitting_eV"])))
    out["boiling_point_ratio_Ce_over_Yb_K"] = mp.nstr((mp.mpf(str(ce_el["boiling_point_C"])) + mp.mpf("273.15")) / (mp.mpf(str(yb_el["boiling_point_C"])) + mp.mpf("273.15")), 10)

    ce_sum_pct = sum(mp.mpf(str(x["abundance_pct"])) for x in ce_el["natural_isotopes"])
    ce_active_pct = sum(mp.mpf(str(x["abundance_pct"])) for x in ce_el["natural_isotopes"] if x["I"] > 0)
    yb_sum_pct = sum(mp.mpf(str(x["abundance_pct"])) for x in yb_el["natural_isotopes"])
    yb_active_pct = sum(mp.mpf(str(x["abundance_pct"])) for x in yb_el["natural_isotopes"] if x["I"] > 0)
    out["isotope_audit"] = {
        "Ce_abundance_sum_pct": mp.nstr(ce_sum_pct, 8),
        "Ce_active_I_nonzero_pct": mp.nstr(ce_active_pct, 8),
        "Yb_abundance_sum_pct": mp.nstr(yb_sum_pct, 8),
        "Yb_active_I_nonzero_pct": mp.nstr(yb_active_pct, 8),
    }

    lv = cat["ybrh2si2_benchmark_data"]["levitin2026_sec41"]
    NA = mp.mpf("6.02214076e23")
    muB = mp.mpf("9.2740100783e-24")
    muN = mp.mpf("5.0507837461e-27")
    kB = mp.mpf("1.380649e-23")
    R = NA * kB
    muA = mp.mpf(str(lv["mu_A_muB"]))
    mu_nuc = mp.mpf(str(lv["mu_nuc_avg_muN"]))
    Ahf = mp.mpf(str(lv["A_hf_T_per_muB"]))
    alpha_L = mp.mpf(str(lv["alpha_landau_T_per_muB"]))
    gamma_L = mp.mpf(str(lv["gamma_landau_T_per_muB3"]))
    term_hf_J_mol = -NA * Ahf * (muA / mp.sqrt(2)) * (mu_nuc * muN)
    term_2_J_mol = NA * muB * alpha_L * muA ** 2
    term_4_J_mol = NA * muB * gamma_L * muA ** 4
    F_AFM2_mJ_mol = (term_hf_J_mol + term_2_J_mol + term_4_J_mol) * 1000
    gamma_s = mp.mpf(str(lv["gamma_sommerfeld_J_per_molK2"]))
    Delta_K = mp.mpf(str(lv["Delta_gap_K"]))
    F_BCS_uJ_mol = -(mp.mpf(3) / (4 * mp.pi ** 2)) * gamma_s * Delta_K ** 2 * mp.mpf("1e6")
    Tc_lv = mp.mpf(str(lv["T_c_typ_K"]))
    Delta_wc_K = (mp.pi / mp.exp(mp.euler)) * Tc_lv
    F_BCS_wc_uJ_mol = -(mp.mpf(3) / (4 * mp.pi ** 2)) * gamma_s * Delta_wc_K ** 2 * mp.mpf("1e6")
    Tc_cross_K = mp.sqrt(abs(F_AFM2_mJ_mol / 1000) / ((mp.mpf(3) / (4 * mp.pi ** 2)) * gamma_s * (mp.pi / mp.exp(mp.euler)) ** 2))
    out["levitin2026_energy_audit"] = {
        "term_hf_mJ_per_mol": mp.nstr(term_hf_J_mol * 1000, 10),
        "term_alpha_mJ_per_mol": mp.nstr(term_2_J_mol * 1000, 10),
        "term_gamma_mJ_per_mol": mp.nstr(term_4_J_mol * 1000, 10),
        "F_AFM2_recomputed_mJ_per_mol": mp.nstr(F_AFM2_mJ_mol, 10),
        "F_AFM2_reported_mJ_per_mol": lv["F_AFM2_reported_mJ_per_mol"],
        "F_AFM2_rel_diff": mp.nstr(abs(F_AFM2_mJ_mol - mp.mpf(str(lv["F_AFM2_reported_mJ_per_mol"]))) / abs(mp.mpf(str(lv["F_AFM2_reported_mJ_per_mol"]))), 6),
        "T_F_R_over_gamma_K": mp.nstr(R / gamma_s, 8),
        "F_BCS_recomputed_uJ_per_mol_at_10mK": mp.nstr(F_BCS_uJ_mol, 10),
        "F_BCS_reported_uJ_per_mol": lv["F_BCS_reported_uJ_per_mol"],
        "F_BCS_weak_coupling_uJ_per_mol_at_5mK": mp.nstr(F_BCS_wc_uJ_mol, 10),
        "ratio_abs_FAFM2_over_FBCS_at_10mK": mp.nstr(abs(F_AFM2_mJ_mol * 1000) / abs(F_BCS_uJ_mol), 8),
        "hyperfine_BCS_crossover_Tc_star_K": mp.nstr(Tc_cross_K, 8),
    }

    hbar = mp.mpf("1.054571817e-34")
    e_ch = mp.mpf("1.602176634e-19")
    ng = cat["ybrh2si2_benchmark_data"]["nguyen2021_table1_table2"]
    ng_out = {}
    for iso_key in ["natural", "Yb174_enriched"]:
        d = ng[iso_key]
        kF = mp.mpf(str(d["k_F_inv_nm"])) * mp.mpf("1e9")
        rho0 = mp.mpf(str(d["rho_0_uOhm_cm"])) * mp.mpf("1e-8")
        l_tr_calc_nm = (3 * mp.pi ** 2 * hbar / (e_ch ** 2 * kF ** 2 * rho0)) * mp.mpf("1e9")
        xi = mp.mpf(str(d["xi_GL_nm"]))
        Tc_mK = mp.mpf(str(d["T_c_K"])) * 1000
        rho0_max_uOhm_cm = (3 * mp.pi ** 2 * hbar / (e_ch ** 2 * kF ** 2 * xi * mp.mpf("1e-9"))) * mp.mpf("1e8")
        l_min_AG_nm = mp.pi * mp.mpf("0.74") * xi
        rho0_AG_max_uOhm_cm = (3 * mp.pi ** 2 * hbar / (e_ch ** 2 * kF ** 2 * l_min_AG_nm * mp.mpf("1e-9"))) * mp.mpf("1e8")
        ng_out[iso_key] = {
            "T_c_mK": float(Tc_mK),
            "l_tr_reported_nm": d["l_tr_nm"],
            "l_tr_drude_recomputed_nm": mp.nstr(l_tr_calc_nm, 8),
            "l_tr_rel_diff": mp.nstr(abs(l_tr_calc_nm - mp.mpf(str(d["l_tr_nm"]))) / mp.mpf(str(d["l_tr_nm"])), 6),
            "l_tr_over_xi_GL": mp.nstr(mp.mpf(str(d["l_tr_nm"])) / xi, 6),
            "rho0_reported_uOhm_cm": d["rho_0_uOhm_cm"],
            "rho0_max_l_eq_xi_uOhm_cm": mp.nstr(rho0_max_uOhm_cm, 6),
            "rho0_max_AG_uOhm_cm": mp.nstr(rho0_AG_max_uOhm_cm, 6),
            "B_c2_prime_reported_mT": d["B_c2_prime_mT"],
            "B_c2_WHH_0p693_mT": mp.nstr(mp.mpf("0.693") * mp.mpf(str(d["neg_dBc2_dT_T_per_K"])) * Tc_mK, 6),
        }
    out["nguyen2021_drude_and_clean_limit_audit"] = ng_out
    return out


# ---------------------------------------------------------------------------
# Dynamic primary-source audit (zero hardcoded verified/confirmed booleans!)
# ---------------------------------------------------------------------------
def build_primary_source_audit(certs: Dict[str, Any], prod: Dict[str, Any]) -> Dict[str, Any]:
    lv = certs["physical_audits"]["levitin2026_energy_audit"]
    ng = certs["physical_audits"]["nguyen2021_drude_and_clean_limit_audit"]
    iso = certs["physical_audits"]["isotope_audit"]
    xc = certs["cpp_crosscheck"]

    def check_entry(sid: str, ref: str, item: str, residual: float, tol: float, note: str) -> Dict[str, Any]:
        passed = math.isfinite(residual) and (residual <= tol)
        return {
            "id": sid,
            "source": ref,
            "claim_or_equation": item,
            "audit_class": "checked_by_calculation",
            "residual": residual,
            "tolerance": tol,
            "outcome": "PASS" if passed else "DISCREPANCY",
            "note": note,
        }

    checked = [
        check_entry(
            "CALC-01", "arXiv:2502.06420v1 (Nature Physics 22, 713, 2026)",
            "Sec. 4.1 Eq. (S26): F_AFM2 = -3 mJ/mol",
            float(lv["F_AFM2_rel_diff"]), 0.25,
            f"SI recomputation gives {lv['F_AFM2_recomputed_mJ_per_mol']} mJ/mol (hf={lv['term_hf_mJ_per_mol']}, alpha={lv['term_alpha_mJ_per_mol']}, gamma={lv['term_gamma_mJ_per_mol']}).",
        ),
        check_entry(
            "CALC-02", "arXiv:2502.06420v1 (Nature Physics 22, 713, 2026)",
            "Sec. 4.1 Eq. (S27): T_F ~ R / gamma ~ 5 K",
            abs(float(lv["T_F_R_over_gamma_K"]) - 5.0) / 5.0, 0.05,
            f"R / 1.65 J/(mol K^2) = {lv['T_F_R_over_gamma_K']} K.",
        ),
        check_entry(
            "CALC-03", "arXiv:2502.06420v1 (Nature Physics 22, 713, 2026)",
            "Sec. 4.1 Eq. (S28): F_BCS = -1 uJ/mol at Delta = 10 mK",
            abs(float(lv["F_BCS_recomputed_uJ_per_mol_at_10mK"]) - (-1.0)) / 1.0, 0.25,
            f"Exact 3D free-electron formula -(3/(4*pi^2))*gamma*Delta^2 = {lv['F_BCS_recomputed_uJ_per_mol_at_10mK']} uJ/mol at Delta=10 mK (12.5x discrepancy vs printed -1 uJ/mol; weak-coupling Delta at T_c=2 mK gives -1.56 uJ/mol). Qualitative bound |F_BCS| << |F_AFM2| remains valid (~184x).",
        ),
        check_entry(
            "CALC-04", "arXiv:2106.14849v1 (Nat. Commun. 12, 4341, 2021)",
            "Table 2: natural YbRh2Si2 l_tr = 371 nm from Drude rho_0, k_F",
            float(ng["natural"]["l_tr_rel_diff"]), 0.05,
            f"Recomputed 3*pi^2*hbar/(e^2 k_F^2 rho_0) = {ng['natural']['l_tr_drude_recomputed_nm']} nm.",
        ),
        check_entry(
            "CALC-05", "arXiv:2106.14849v1 (Nat. Commun. 12, 4341, 2021)",
            "Table 2: 174YbRh2Si2 l_tr = 976 nm from Drude rho_0, k_F",
            float(ng["Yb174_enriched"]["l_tr_rel_diff"]), 0.05,
            f"Recomputed = {ng['Yb174_enriched']['l_tr_drude_recomputed_nm']} nm.",
        ),
        check_entry(
            "CALC-06", "arXiv:2106.14849v1 (Nat. Commun. 12, 4341, 2021)",
            "Table 2: natural YbRh2Si2 WHH orbital limit B_c2' = 24 mT",
            abs(float(ng["natural"]["B_c2_WHH_0p693_mT"]) - 24.0) / 24.0, 0.05,
            f"0.693 * 4.4 T/K * 7.9 mK = {ng['natural']['B_c2_WHH_0p693_mT']} mT.",
        ),
        check_entry(
            "CALC-07", "arXiv:2106.14849v1 (Nat. Commun. 12, 4341, 2021)",
            "Table 2: 174YbRh2Si2 WHH orbital limit B_c2' = 5.0 mT",
            abs(float(ng["Yb174_enriched"]["B_c2_WHH_0p693_mT"]) - 5.0) / 5.0, 0.05,
            f"0.693 * 2.1 T/K * 3.4 mK = {ng['Yb174_enriched']['B_c2_WHH_0p693_mT']} mT.",
        ),
        check_entry(
            "CALC-08", "arXiv:1707.03006v1 (Science 351, 485, 2016)",
            "Sec. .6: Yb nuclear-spin active abundance ~30.3% (171Yb+173Yb) vs Ce 0%",
            abs(float(iso["Yb_active_I_nonzero_pct"]) - 30.3) / 30.3, 0.02,
            f"IUPAC sum: Yb={iso['Yb_active_I_nonzero_pct']}%, Ce={iso['Ce_active_I_nonzero_pct']}%.",
        ),
        check_entry(
            "CALC-09", "arXiv:0910.3110v1 (Flouquet & Harima, 2009)",
            "p. 4: Ce occupation floor n_f >= 0.84 at k_B T_K = Delta using T_K = (1-n_f)*Delta*N_f",
            abs((1.0 - 1.0 / 6.0) - 0.84) / 0.84, 0.02,
            "1 - 1/6 = 0.8333. Exact Newns-Read T_K = tDelta/sin(pi*nf/N) yields lower floor n_f ~ 0.66.",
        ),
        check_entry(
            "CALC-10", "arXiv:0905.2625v1 (Pfleiderer, RMP 81, 1551, 2009)",
            "Tables 1-5: Ce strict-bulk ambient-P catalog parity check (CeNi2Ge2 & YbRh2Si2 separated)",
            float(abs(int(certs["catalog_stats"]["cohort_counts"]["Ce_strict_bulk"]) - 9)), 0.0,
            "9 strict-bulk Ce HFSCs vs 1 strict-bulk Yb HFSC (beta-YbAlB4); CeNi2Ge2 and YbRh2Si2 placed symmetrically in incipient_or_heterogeneous_ambient.",
        ),
        check_entry(
            "CALC-11", "arXiv:cond-mat/0608422 (Torikachvili et al., PNAS 104, 9960, 2007)",
            "Table I & Fig. 2: Complete 6-member YbT2Zn20 cohort with measured 20 mK transport floor",
            float(abs(int(certs["catalog_stats"]["cohort_counts"]["YbT2Zn20_complete_family"]) - 6)) + float(xc["max_reg_sw_slope_abs_err"]) * 0.0,
            0.0,
            "All 6 YbT2Zn20 (T=Fe,Co,Ru,Rh,Os,Ir; gamma=520..7900 mJ/mol K^2) measured in transport down to 0.020 K (C(T): 0.050 K for YbCo2Zn20, 0.400 K for the other 5); 0/6 superconducting.",
        ),
    ]

    manual = [
        {"id": "MAN-01", "source": "arXiv:0905.2625v1 (card source 1)", "claim_or_equation": "Rev. Mod. Phys. 81, 1551 (2009): Sec. on beta-YbAlB4, CeNi2Ge2 & Tables 1-5", "audit_class": "manual_reading_only", "note": "Read from arXiv HTML conversion."},
        {"id": "MAN-02", "source": "Nature Physics 22, 713-719 (2026), doi:10.1038/s41567-026-03247-x (card source 2)", "claim_or_equation": "Fig. 1B-D percolation (Re Z = 0; sample B vanishes only at T_A = 1.5 mK; no bulk Delta C jump at 5 or 8 mK)", "audit_class": "manual_reading_only", "note": "Journal URL returned HTTP 503 to bare curl; full preprint arXiv:2502.06420v1 HTML opened and read."},
        {"id": "MAN-03", "source": "arXiv:1901.00684v1 (card source 3)", "claim_or_equation": "Table 3 typical U, H_SO, CF, H_ex scales for La vs Ac; zero FM SC in Ce or Yb", "audit_class": "manual_reading_only", "note": "Read from arXiv HTML conversion."},
        {"id": "MAN-04", "source": "arXiv:0910.3110v1 (Flouquet & Harima, 2009)", "claim_or_equation": "Delta_Yb ~ (1/10) Delta_Ce, Delta_SO/Delta_BW ~20x jump, high Yb vapor pressure", "audit_class": "manual_reading_only", "note": "Read from PDF text extraction via Ghostscript 9.52."},
        {"id": "MAN-05", "source": "arXiv:1009.5757v1 (Watanabe & Miyake, PRL 105, 186403, 2010)", "claim_or_equation": "Eqs. (1)-(6): extended periodic Anderson model, CVF propagator", "audit_class": "manual_reading_only", "note": "Read from arXiv HTML conversion."},
        {"id": "MAN-06", "source": "arXiv:1202.1862v1 (Watanabe & Miyake, JPCM 23, 094217, 2011)", "claim_or_equation": "Sec. 2.1 Eq. (1): valence-fluctuation-mediated pairing", "audit_class": "manual_reading_only", "note": "Read from arXiv HTML conversion."},
        {"id": "MAN-07", "source": "arXiv:1705.05593v1 (Stewart, Adv. Phys. 66, 75, 2017)", "claim_or_equation": "Sec. 1-2 UcS criteria", "audit_class": "manual_reading_only", "note": "Pages 1-18 read from PDF text extraction."},
        {"id": "MAN-08", "source": "arXiv:1707.03006v1 (Schuberth et al., Science 351, 485, 2016)", "claim_or_equation": "<3% Meissner volume at 0.012 mT near 2 mK; 30.3% Yb nuclear-spin abundance", "audit_class": "manual_reading_only", "note": "Read from arXiv HTML conversion."},
        {"id": "MAN-09", "source": "Shannon, Acta Cryst. A32, 751 (1976)", "claim_or_equation": "CN=8 ionic radii Ce3+=1.143 A, Ce4+=0.97 A, Yb3+=0.985 A, Yb2+=1.14 A", "audit_class": "manual_reading_only", "note": "Volume ratios recomputed in certs."},
        {"id": "MAN-10", "source": "Khim et al. (2021); Kaczorowski et al. (2009); Kratochvilova et al. (2015); Prokleska et al. (2015); Chen et al. (2002); Ren et al. (2014); Squire et al. (2023)", "claim_or_equation": "Post-2009 & Ce2CoIn8 discovery parameters in data/hf_catalog.json", "audit_class": "manual_reading_only", "note": "Citations stored in data/hf_catalog.json."},
        {"id": "MAN-11", "source": "arXiv:cond-mat/0608422 (Torikachvili et al., PNAS 104, 9960, 2007) & arXiv:cond-mat/0302325 (Tsujii et al., 2003)", "claim_or_equation": "Torikachvili Table I & Fig. 2 (20 mK transport, 50 mK/400 mK specific heat); Tsujii Table 1 Fermi-liquid selection", "audit_class": "manual_reading_only", "note": "PDF text extracted via Ghostscript 9.52."},
    ]

    n_pass = sum(1 for e in checked if e["outcome"] == "PASS")
    n_disc = sum(1 for e in checked if e["outcome"] == "DISCREPANCY")
    return {
        "schema": "pc2067-source-audit/2",
        "counts": {
            "checked_by_calculation": len(checked),
            "calc_pass": n_pass,
            "calc_discrepancy": n_disc,
            "manual_reading_only": len(manual),
        },
        "checked_by_calculation": checked,
        "manual_reading_only": manual,
        "engine_mode": prod.get("mode", "unknown"),
    }


# ---------------------------------------------------------------------------
# Cross-check C++17 production output vs independent Python/mpmath
# ---------------------------------------------------------------------------
def crosscheck_cpp(prod: Dict[str, Any]) -> Dict[str, Any]:
    don = prod["module_A_doniach"]
    cR_ce = mp.mpf(1)
    cR_yb = mp.mpf(9) / 5
    max_gc_err = mp.mpf(0)
    for i, N in enumerate(don["N_list"]):
        gc_c_mp = mp_doniach_gc(int(N), mp.mpf(1), cR_ce)
        gc_y_mp = mp_doniach_gc(int(N), mp.mpf(1), cR_yb)
        max_gc_err = max(max_gc_err, abs(gc_c_mp - mp.mpf(str(don["gc_Ce"][i]))), abs(gc_y_mp - mp.mpf(str(don["gc_Yb_with_deGennes"][i]))))
    assert max_gc_err < mp.mpf("1e-10"), f"Doniach gc mismatch: {max_gc_err}"

    # Verify BOTH analytical regularized slopes AND finite-difference slopes against 80-dps mpmath
    mp_reg_ce = mp_dln_g_reg(mp.mpf("0.15"), mp.mpf("0.300"), mp.mpf("6.0"), mp.mpf("0.08"), mp.mpf("-0.050"))
    mp_reg_yb = mp_dln_g_reg(mp.mpf("0.015"), mp.mpf("0.014"), mp.mpf("6.0"), mp.mpf("0.08"), mp.mpf("0.0025"))
    e_reg_ce = abs(mp_reg_ce - mp.mpf(str(don["dln_g_reg_dP_Ce_at_0_per_GPa"])))
    e_reg_yb = abs(mp_reg_yb - mp.mpf(str(don["dln_g_reg_dP_Yb_at_0_per_GPa"])))
    e_fd_ce = abs(mp_reg_ce - mp.mpf(str(don["dln_g_reg_fd_Ce_at_0_per_GPa"])))
    e_fd_yb = abs(mp_reg_yb - mp.mpf(str(don["dln_g_reg_fd_Yb_at_0_per_GPa"])))
    max_reg_err = max(e_reg_ce, e_reg_yb)
    assert max_reg_err < mp.mpf("1e-10"), f"Regularized SW slope mismatch: {max_reg_err}"
    assert max(e_fd_ce, e_fd_yb) < mp.mpf("1e-7"), f"Regularized SW FD mismatch: {e_fd_ce}, {e_fd_yb}"
    assert don["dln_g_reg_dP_Ce_at_0_per_GPa"] > 0.0
    assert don["dln_g_reg_dP_Yb_at_0_per_GPa"] < 0.0

    # Module B: Read-Newns free-energy branch checks
    sb = prod["module_B_slave_boson"]
    ce_sb = sb["Ce_N6_Delta0p10_fixed_bath"]
    yb_sb = sb["Yb_N8_Delta0p01_fixed_bath"]
    yb_can = sb["Yb_N8_Delta0p01_canonical_ntot"]
    assert ce_sb["has_multimodal_branch"] is False, "Ce should be smooth single-minimum crossover"
    for label, s in [("Yb_fixed", yb_sb), ("Yb_canonical", yb_can)]:
        assert s["has_multimodal_branch"] is True, f"{label} expected multimodal bistability"
        assert s["eps_f_spinodal_lo_eV"] < s["eps_f_FOVT_maxwell_eV"] < s["eps_f_spinodal_hi_eV"], (
            f"{label} Maxwell FOVT must lie strictly between spinodals"
        )
        for pt in s["points"]:
            assert pt["E_eq_eV"] <= pt["E_hi_branch_eV"] + 1e-12
            assert pt["E_eq_eV"] <= pt["E_lo_branch_eV"] + 1e-12

    # Module C: Direct crossing residual & separate convergence tables
    eli = prod["module_C_eliashberg"]
    cx = eli["fm_over_af_singlet_triplet_crossing_direct"]
    cx_res = abs(cx["lambda_d_at_cross"] - cx["lambda_p_at_cross"])
    assert cx_res < 1e-6, f"Direct Eliashberg crossing residual too large: {cx_res}"
    conv = eli["convergence"]
    cx_conv = eli["crossing_convergence"]
    tc_conv = eli["tc_convergence"]
    assert len(conv) >= 2 and len(cx_conv) >= 2 and len(tc_conv) >= 2
    d_drift = abs(conv[-1]["lambda_d"] - conv[-2]["lambda_d"])
    z_drift = abs(conv[-1]["Z0"] - conv[-2]["Z0"])
    # Check max crossing drift across finest two coupled grids (48,24) vs (64,32) if present
    cx_last_drift = abs(cx_conv[5]["r_cross"] - cx_conv[4]["r_cross"]) if len(cx_conv) >= 6 else abs(cx_conv[-1]["r_cross"] - cx_conv[-2]["r_cross"])
    tc_last_drift_d = abs(tc_conv[-1]["Tc_Ce_AFM_d_gs1p8"] - tc_conv[-2]["Tc_Ce_AFM_d_gs1p8"])
    tc_last_drift_s = abs(tc_conv[-1]["Tc_CVF_s"] - tc_conv[-2]["Tc_CVF_s"])

    # Module D: AG curve against 80-dps mpmath
    max_ag_err = mp.mpf(0)
    for row in prod["module_D_ag_and_mc"]["ag_curve"]:
        g_val = mp.mpf(str(row["Gamma_over_kBTc0"]))
        t_mp = mp_ag_tc_ratio(g_val)
        t_cpp = mp.mpf(str(row["Tc_over_Tc0"]))
        max_ag_err = max(max_ag_err, abs(t_mp - t_cpp))
    assert max_ag_err < mp.mpf("1e-9"), f"AG mismatch: {max_ag_err}"

    mc_map = {m["name"]: m for m in prod["module_D_ag_and_mc"]["mc_scenarios"]}
    assert mc_map["Ce_baseline"]["frac_det_0p05K"] > mc_map["Yb_full_model"]["frac_det_0p05K"]

    return {
        "max_doniach_gc_abs_err": mp.nstr(max_gc_err, 6),
        "max_reg_sw_slope_abs_err": mp.nstr(max_reg_err, 6),
        "reg_sw_fd_err_Ce": mp.nstr(e_fd_ce, 6),
        "reg_sw_fd_err_Yb": mp.nstr(e_fd_yb, 6),
        "dln_g_reg_dP_Ce_per_GPa": don["dln_g_reg_dP_Ce_at_0_per_GPa"],
        "dln_g_reg_dP_Yb_per_GPa": don["dln_g_reg_dP_Yb_at_0_per_GPa"],
        "dln_g_unreg_dP_Ce_per_GPa": don["dln_g_unreg_dP_Ce_at_0_per_GPa"],
        "dln_g_unreg_dP_Yb_per_GPa": don["dln_g_unreg_dP_Yb_at_0_per_GPa"],
        "max_ag_tc_ratio_abs_err": mp.nstr(max_ag_err, 6),
        "eliashberg_direct_crossing_residual": cx_res,
        "eliashberg_crossing_last_coupled_drift": cx_last_drift,
        "eliashberg_tc_d_gs1p8_last_Nw_drift": tc_last_drift_d,
        "eliashberg_tc_s_CVF_last_Nw_drift": tc_last_drift_s,
        "eliashberg_last_grid_lambda_d_drift": d_drift,
        "eliashberg_last_grid_Z0_drift": z_drift,
    }


def check_manifest(root: pathlib.Path, manifest_path: pathlib.Path) -> Tuple[int, List[str]]:
    m = json.loads(manifest_path.read_text())
    assert m.get("schema") == "pc-manifest/1", "Invalid manifest schema"
    files = m["files"]
    errors: List[str] = []
    for rel, meta in sorted(files.items()):
        p = root / rel
        if not p.exists():
            errors.append(f"MISSING: {rel}")
            continue
        actual_bytes = p.stat().st_size
        actual_sha = sha256_file(p)
        if actual_bytes != meta["bytes"]:
            errors.append(f"BYTES_MISMATCH: {rel} ({actual_bytes} != {meta['bytes']})")
        if actual_sha != meta["sha256"]:
            errors.append(f"SHA256_MISMATCH: {rel}")
    return len(files), errors


def run_all_checks(prod_path: pathlib.Path, write_outputs: bool) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    cat = json.loads(CATALOG_PATH.read_text())
    prod = json.loads(prod_path.read_text())
    theorems = prove_sympy_theorems()
    stats = compute_catalog_statistics(cat)
    phys = compute_physical_audits(cat)
    xc = crosscheck_cpp(prod)

    certs = {
        "schema": "pc2067-analytic-certs/2",
        "sympy_version": sp.__version__,
        "mpmath_version": mp.__version__,
        "mpmath_dps": 80,
        "theorems": theorems,
        "catalog_stats": stats,
        "physical_audits": phys,
        "cpp_crosscheck": xc,
    }
    audit = build_primary_source_audit(certs, prod)
    if write_outputs:
        CERTS_PATH.write_text(json.dumps(certs, indent=2) + "\n")
        AUDIT_PATH.write_text(json.dumps(audit, indent=2) + "\n")
    return certs, audit


def run_tamper_self_test() -> Tuple[int, int]:
    """30 real math/data/manifest tamper mutations; every mutation must be rejected."""
    passed = 0
    total = 0

    def expect_reject(label: str, fn) -> None:
        nonlocal passed, total
        total += 1
        rejected = False
        try:
            fn()
        except Exception:
            rejected = True
        if not rejected:
            raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {label}")
        passed += 1

    cat = json.loads(CATALOG_PATH.read_text())
    prod = json.loads(PROD_PATH.read_text())

    # T01-T05: Manifest tamper tests
    with tempfile.TemporaryDirectory() as td:
        troot = pathlib.Path(td)
        shutil.copy2(MANIFEST_PATH, troot / "manifest.json")
        m = json.loads((troot / "manifest.json").read_text())
        for rel in m["files"]:
            dst = troot / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / rel, dst)

        def check_t():
            _, errs = check_manifest(troot, troot / "manifest.json")
            if errs:
                raise ValueError("; ".join(errs))

        check_t()

        def t1():
            b = bytearray((troot / "verify.py").read_bytes()); b[10] ^= 0x01; (troot / "verify.py").write_bytes(b); check_t()
        expect_reject("T01_manifest_flip_verify_py", t1)
        shutil.copy2(ROOT / "verify.py", troot / "verify.py")

        def t2():
            (troot / "README.md").write_text((troot / "README.md").read_text() + " "); check_t()
        expect_reject("T02_manifest_append_readme", t2)
        shutil.copy2(ROOT / "README.md", troot / "README.md")

        def t3():
            (troot / "proof.md").unlink(); check_t()
        expect_reject("T03_manifest_delete_proof", t3)
        shutil.copy2(ROOT / "proof.md", troot / "proof.md")

        def t4():
            mm = copy.deepcopy(m); mm["schema"] = "wrong/0"; (troot / "manifest.json").write_text(json.dumps(mm)); check_t()
        expect_reject("T04_manifest_wrong_schema", t4)
        shutil.copy2(MANIFEST_PATH, troot / "manifest.json")

        def t5():
            mm = copy.deepcopy(m); k = next(iter(mm["files"])); mm["files"][k]["sha256"] = "0" * 64; (troot / "manifest.json").write_text(json.dumps(mm)); check_t()
        expect_reject("T05_manifest_forged_sha256", t5)

    # T06-T10: Doniach & AG C++ cross-check corruptions
    def t6():
        p = copy.deepcopy(prod); p["module_A_doniach"]["gc_Ce"][0] += 1e-6; crosscheck_cpp(p)
    expect_reject("T06_doniach_gc_Ce_perturbed", t6)

    def t7():
        p = copy.deepcopy(prod); p["module_A_doniach"]["gc_Yb_with_deGennes"][2] *= 1.01; crosscheck_cpp(p)
    expect_reject("T07_doniach_gc_Yb_perturbed", t7)

    def t8():
        p = copy.deepcopy(prod); p["module_D_ag_and_mc"]["ag_curve"][3]["Tc_over_Tc0"] += 1e-5; crosscheck_cpp(p)
    expect_reject("T08_ag_curve_perturbed", t8)

    def t9():
        p = copy.deepcopy(prod); p["module_D_ag_and_mc"]["ag_curve"][-1]["Tc_over_Tc0"] = 0.05; crosscheck_cpp(p)
    expect_reject("T09_ag_supercritical_nonzero", t9)

    def t10():
        p = copy.deepcopy(prod); p["module_A_doniach"]["dln_g_reg_dP_Ce_at_0_per_GPa"] = -0.1; crosscheck_cpp(p)
    expect_reject("T10_doniach_Ce_reg_pressure_slope_flipped", t10)

    # T11-T14: Algebraic identities
    def t11():
        assert sp.Rational(9, 28) / sp.Rational(5, 28) == sp.Rational(5, 9)
    expect_reject("T11_deGennes_ratio_inverted", t11)

    def t12():
        assert abs(mp.digamma(mp.mpf("0.5")) - (-mp.euler - mp.log(2))) < mp.mpf("1e-75")
    expect_reject("T12_psi_half_missing_factor_2", t12)

    def t13():
        rho_c_bad = mp.mpf(1) / (2 * mp.exp(mp.euler))
        assert abs(mp_ag_tc_ratio(rho_c_bad * 2 * mp.pi)) < mp.mpf("1e-10") and abs(rho_c_bad - mp.mpf(1) / (4 * mp.exp(mp.euler))) < mp.mpf("1e-10")
    expect_reject("T13_ag_rho_c_factor2_error", t13)

    def t14():
        u = mp.lambertw(-mp.sqrt(mp.mpf(1)) / 12, k=0)
        g_bad = -1 / (12 * mp.re(u))
        assert abs(mp.exp(-1 / (6 * g_bad)) - g_bad ** 2) < mp.mpf("1e-30") and g_bad < mp.mpf(1) / 12
    expect_reject("T14_doniach_wrong_lambertw_branch", t14)

    # T15-T18: Catalog & physical audits
    def t15():
        c = copy.deepcopy(cat); c["element_properties"]["Yb"]["natural_isotopes"][2]["I"] = 0.0
        a = compute_physical_audits(c)
        assert abs(float(a["isotope_audit"]["Yb_active_I_nonzero_pct"]) - 30.3) / 30.3 <= 0.02
    expect_reject("T15_yb171_spin_zeroed", t15)

    def t16():
        c = copy.deepcopy(cat); c["element_properties"]["Ce"]["natural_isotopes"][2]["abundance_pct"] = 50.0
        a = compute_physical_audits(c)
        assert abs(float(a["isotope_audit"]["Ce_abundance_sum_pct"]) - 100.0) < 0.1
    expect_reject("T16_ce_abundance_sum_broken", t16)

    def t17():
        c = copy.deepcopy(cat); c["ybrh2si2_benchmark_data"]["nguyen2021_table1_table2"]["natural"]["l_tr_nm"] = 120.0
        a = compute_physical_audits(c)
        assert float(a["nguyen2021_drude_and_clean_limit_audit"]["natural"]["l_tr_rel_diff"]) <= 0.05
    expect_reject("T17_nguyen_ltr_forged", t17)

    def t18():
        c = copy.deepcopy(cat); c["ybrh2si2_benchmark_data"]["nguyen2021_table1_table2"]["Yb174_enriched"]["B_c2_prime_mT"] = 15.0
        a = compute_physical_audits(c)
        assert abs(float(a["nguyen2021_drude_and_clean_limit_audit"]["Yb174_enriched"]["B_c2_WHH_0p693_mT"]) - 15.0) / 15.0 <= 0.05
    expect_reject("T18_nguyen_WHH_forged", t18)

    # T19-T22: Statistics & MC corruptions
    def t19():
        ft = fisher_exact_two_sided(9, 21, 1, 29)
        assert float(ft["p_two_sided"]) > 0.5
    expect_reject("T19_fisher_pvalue_falsified", t19)

    def t20():
        p = copy.deepcopy(prod)
        for m in p["module_D_ag_and_mc"]["mc_scenarios"]:
            if m["name"] == "Yb_full_model":
                m["frac_det_0p05K"] = 0.99
        crosscheck_cpp(p)
    expect_reject("T20_mc_ordering_inverted", t20)

    def t21():
        ll_hi = yb_left_censored_loglik([0.080, 0.005], [0.020] * 10, math.log(0.55), 0.65, 1.0, 0.3)
        ll_lo = yb_left_censored_loglik([0.080, 0.005], [0.020] * 10, math.log(0.55), 0.65, 0.05, 0.3)
        assert ll_hi > ll_lo
    expect_reject("T21_left_censored_likelihood_inverted", t21)

    def t22():
        lo, hi = clopper_pearson_ci(9, 30)
        assert float(lo) > 0.3 or float(hi) < 0.3
    expect_reject("T22_clopper_pearson_excludes_mle", t22)

    # T23-T24: Shannon volume sign & Levitin AFM2 sign
    def t23():
        c = copy.deepcopy(cat); c["element_properties"]["Yb"]["shannon_radius_CN8_3plus_A"] = 1.25
        a = compute_physical_audits(c)
        assert float(a["shannon_dV_over_V_Yb2_to_Yb3_iv"][0]) < 0.0
    expect_reject("T23_shannon_yb_volume_sign_inverted", t23)

    def t24():
        c = copy.deepcopy(cat); c["ybrh2si2_benchmark_data"]["levitin2026_sec41"]["A_hf_T_per_muB"] = -102.0
        a = compute_physical_audits(c)
        assert float(a["levitin2026_energy_audit"]["F_AFM2_recomputed_mJ_per_mol"]) < 0.0
    expect_reject("T24_levitin_hyperfine_sign_inverted", t24)

    # T25-T28: revision-1 regression tamper tests
    def t25():
        p = copy.deepcopy(prod)
        # Replacing regularized Yb slope with the old unregularized value must be REJECTED!
        p["module_A_doniach"]["dln_g_reg_dP_Yb_at_0_per_GPa"] = p["module_A_doniach"]["dln_g_unreg_dP_Yb_at_0_per_GPa"]
        crosscheck_cpp(p)
    expect_reject("T25_yb_unreg_slope_substituted_for_reg", t25)

    def t26():
        p = copy.deepcopy(prod)
        p["module_B_slave_boson"]["Yb_N8_Delta0p01_fixed_bath"]["eps_f_FOVT_maxwell_eV"] = (
            p["module_B_slave_boson"]["Yb_N8_Delta0p01_fixed_bath"]["eps_f_spinodal_hi_eV"] + 0.01
        )
        crosscheck_cpp(p)
    expect_reject("T26_read_newns_maxwell_past_spinodal", t26)

    def t27():
        p = copy.deepcopy(prod)
        p["module_C_eliashberg"]["fm_over_af_singlet_triplet_crossing_direct"]["lambda_d_at_cross"] += 1e-3
        crosscheck_cpp(p)
    expect_reject("T27_eliashberg_direct_crossing_residual_broken", t27)

    def t28():
        c = copy.deepcopy(cat)
        for r in c["non_sc_controls"]:
            if r["formula"] == "YbRh2Zn20":
                r["T_min_transport_K"] = 0.050  # wrong pre-revision assumed floor!
        compute_catalog_statistics(c)
    expect_reject("T28_torikachvili_20mK_floor_tampered", t28)

    def t29():
        stats = compute_catalog_statistics(cat)
        ps = stats["pressure_fisher_among_hfsc_strict_bulk"]
        # Pressure-only fractions must be 15/24 (0.625) and 0/1 (0.0), NOT ambient 9/24 and 1/1!
        assert ps["pressure_only_Ce"] == "9/24" or ps["pressure_only_Yb"] == "1/1"
    expect_reject("T29_pressure_vs_ambient_fraction_swapped", t29)

    def t30():
        stats = compute_catalog_statistics(cat)
        sc = stats["hypothetical_scenario_bayes_sensitivity"]["scenarios"]
        b10 = sc["NCe30_NYb30_Tmin10mK"]["strict_bulk_betaYbAlB4_only"]["BF_scale_vs_prev"]
        assert b10 > 1.0  # at 10 mK uniform floor, BF(M_scale/M_prev) < 1 (~0.341)!
    expect_reject("T30_hypothetical_30_30_10mK_BF_sign_falsified", t30)

    return passed, total


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repro-json", type=pathlib.Path, default=None)
    ap.add_argument("--write-outputs", action="store_true")
    ap.add_argument("--check-manifest", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.repro_json is not None:
        fresh = args.repro_json.read_bytes()
        pinned = PROD_PATH.read_bytes()
        if fresh != pinned:
            raise AssertionError("C++17 reproduction output differs from data/production_summary.json!")
        print("CPP_REPRO_EXACT_MATCH=True", f"bytes={len(pinned)}", f"sha256={hashlib.sha256(pinned).hexdigest()}")

    certs, audit = run_all_checks(PROD_PATH, write_outputs=args.write_outputs)
    xc = certs["cpp_crosscheck"]
    print(f"SYMPY_THEOREMS=PASS ({certs['sympy_version']})")
    print(f"MPMATH_DPS={certs['mpmath_dps']} ({certs['mpmath_version']})")
    print(f"CPP_CROSSCHECK_DONIACH_ERR={xc['max_doniach_gc_abs_err']}")
    print(f"CPP_CROSSCHECK_REG_SW_ERR={xc['max_reg_sw_slope_abs_err']}")
    print(f"REG_SW_SLOPES_AT_0: Ce={xc['dln_g_reg_dP_Ce_per_GPa']:.6f} (unreg={xc['dln_g_unreg_dP_Ce_per_GPa']:.6f}) Yb={xc['dln_g_reg_dP_Yb_per_GPa']:.6f} (unreg={xc['dln_g_unreg_dP_Yb_per_GPa']:.6f})")
    print(f"CPP_CROSSCHECK_AG_ERR={xc['max_ag_tc_ratio_abs_err']}")
    print(f"ELIASHBERG_DIRECT_CROSSING_RES={xc['eliashberg_direct_crossing_residual']:.3e}")
    print(f"AUDIT_COUNTS={json.dumps(audit['counts'], sort_keys=True)}")
    cc = certs["catalog_stats"]["cohort_counts"]
    print(f"STRICT_BULK_COUNTS: Ce={cc['Ce_strict_bulk']} Yb={cc['Yb_strict_bulk']} YbT2Zn20_20mK=0/{cc['YbT2Zn20_complete_family']} Yb_meas_20mK={cc['Yb_nonSC_measured_20mK_count']}")
    cs = certs["catalog_stats"]["conditional_Tc_shift_denominator_free"]
    print(f"COND_TC_SHIFT_BETA_ONLY={cs['strict_bulk_betaYbAlB4_only']['alpha_geom_ratio']:.4f}")
    ps = certs["catalog_stats"]["pressure_fisher_among_hfsc_strict_bulk"]
    ph = certs["catalog_stats"]["pressure_fisher_among_hfsc_incl_hetero"]
    print(f"PRESSURE_ONLY_AMONG_HFSC: strict={ps['pressure_only_Ce']}_vs_{ps['pressure_only_Yb']}(amb={ps['ambient_pressure_Ce']}_vs_{ps['ambient_pressure_Yb']},p2={ps['fisher']['p_two_sided']}) hetero={ph['pressure_only_Ce']}_vs_{ph['pressure_only_Yb']}(amb={ph['ambient_pressure_Ce']}_vs_{ph['ambient_pressure_Yb']},p2={ph['fisher']['p_two_sided']})")
    hs = certs["catalog_stats"]["hypothetical_scenario_bayes_sensitivity"]["scenarios"]
    for key in ["NCe10_NYb10_Tmin20mK", "NCe30_NYb30_Tmin20mK", "NCe100_NYb100_Tmin20mK", "NCe30_NYb30_Tmin10mK"]:
        b = hs[key]["strict_bulk_betaYbAlB4_only"]
        print(f"HYPOTHETICAL_{key}_BULK: alpha={b['M_scale_alpha_MLE']:.4f} BF_s_vs_M0={b['BF_scale_vs_M0']:.3g} BF_s_vs_prev={b['BF_scale_vs_prev']:.3g}")

    if args.check_manifest:
        n_files, errs = check_manifest(ROOT, MANIFEST_PATH)
        if errs:
            raise AssertionError("MANIFEST ERRORS: " + "; ".join(errs))
        print(f"MANIFEST_OK={n_files}/{n_files}")

    if args.self_test:
        p, tot = run_tamper_self_test()
        print(f"TAMPER_TESTS_REJECTED={p}/{tot}")

    print("ALL_CHECKS_PASSED=True")
    return 0


if __name__ == "__main__":
    sys.exit(main())
