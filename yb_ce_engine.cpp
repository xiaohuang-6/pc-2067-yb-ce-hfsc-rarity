// Zero-dependency ISO C++17 numerical engine for PC-2067:
// Rarity of ambient-pressure heavy-fermion superconductivity in Yb vs Ce intermetallics.
// Modules:
//   (A) Particle-hole extended Anderson + finite-U Schrieffer-Wolff (both asymptotic and
//       exact regularized pressure derivatives) + Doniach phase diagram
//   (B) Large-N Read-Newns slave-boson mean-field solver with U_fc, spin-orbit hierarchy,
//       and explicit T=0 variational free-energy comparison across ALL stationary branches
//       (separating thermodynamic Maxwell FOVT from spinodal branch loss)
//   (C) 2D Matsubara linearized Eliashberg solver (d_{x^2-y^2}, p_x, extended-s CVF channels)
//       with mixed AFM + FM + critical valence-fluctuation (CVF) kernels, impurity scattering,
//       direct bisection for the singlet-triplet crossing, and SEPARATE (N_fs, N_w)
//       convergence benchmarks for both the eigenvalue crossing and T_c
//   (D) Exact Abrikosov-Gor'kov digamma solver + deterministic illustrative Monte Carlo
//       simulation scenarios (parameter-dependent ablations, NOT empirical causal ranking).
// Build: g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic yb_ce_engine.cpp -o yb_ce_engine

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr double kPi = 3.1415926535897932384626433832795;
constexpr double kEulerGamma = 0.5772156649015328606065120900824;

// High-accuracy digamma psi(x) for x > 0 via asymptotic expansion after shift.
double digamma_pos(double x) {
    double res = 0.0;
    while (x < 10.0) {
        res -= 1.0 / x;
        x += 1.0;
    }
    double inv = 1.0 / x;
    double inv2 = inv * inv;
    res += std::log(x) - 0.5 * inv
           - inv2 * (1.0 / 12.0
                     - inv2 * (1.0 / 120.0
                               - inv2 * (1.0 / 252.0
                                         - inv2 * (1.0 / 240.0
                                                   - inv2 * (1.0 / 132.0)))));
    return res;
}

// Solve Doniach crossing: c_K * exp(-1 / (N * g)) = c_R * g^2 for g > 0.
double solve_doniach_gc(int N, double c_K, double c_R) {
    auto f = [&](double g) {
        return std::log(c_K / c_R) - 1.0 / (static_cast<double>(N) * g) - 2.0 * std::log(g);
    };
    double lo = 1e-4;
    while (f(lo) > 0.0 && lo > 1e-12) lo *= 0.5;
    double hi = 1.0 / (2.0 * static_cast<double>(N));
    if (f(hi) < 0.0) return std::numeric_limits<double>::quiet_NaN();
    for (int it = 0; it < 120; ++it) {
        double mid = 0.5 * (lo + hi);
        if (f(mid) > 0.0) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}

// Exact Abrikosov-Gor'kov solver: ln(t) = psi(1/2) - psi(1/2 + rho / t).
double solve_ag_tc_ratio(double gamma_over_tc0) {
    const double psi_half = -kEulerGamma - 2.0 * std::log(2.0);
    const double rho_0 = gamma_over_tc0 / (2.0 * kPi);
    const double rho_c = 1.0 / (4.0 * std::exp(kEulerGamma));
    if (rho_0 <= 0.0) return 1.0;
    if (rho_0 >= rho_c) return 0.0;
    auto h = [&](double t) {
        return std::log(t) - psi_half + digamma_pos(0.5 + rho_0 / t);
    };
    double lo = 1e-12, hi = 1.0;
    while (h(lo) > 0.0 && lo > 1e-300) lo *= 0.1;
    if (h(lo) > 0.0) return 0.0;
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        if (h(mid) > 0.0) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}

// =========================================================================
// Module A: Finite-U Schrieffer-Wolff & Doniach pressure trajectory (Ce vs Yb)
// =========================================================================
struct DoniachResult {
    std::vector<int> N_list;
    std::vector<double> gc_ce_degen;
    std::vector<double> tqcp_ce_degen;
    std::vector<double> gc_yb_degen;
    std::vector<double> tqcp_yb_degen;
    struct PPoint {
        double P_GPa;
        double g_ce, T_K_ce, T_RKKY_ce;
        double g_yb, T_K_yb, T_RKKY_yb;
    };
    std::vector<PPoint> sweep;
    double dln_g_unreg_dP_ce_at_0;
    double dln_g_unreg_dP_yb_at_0;
    double dln_g_reg_dP_ce_at_0;
    double dln_g_reg_dP_yb_at_0;
    double dln_g_reg_fd_ce_at_0;
    double dln_g_reg_fd_yb_at_0;
    double g_yb_min, g_yb_max, g_yb_rel_var_pct;
    double g_ce_min, g_ce_max, g_ce_rel_change_pct;
    double P_cross_ce_GPa;
    double P_cross_yb_GPa;
};

DoniachResult run_doniach_module() {
    DoniachResult out;
    const double cK = 1.0;
    const double cR_ce = 1.0;
    const double cR_yb = 9.0 / 5.0; // (g_J-1)^2 J(J+1): (9/28)/(5/28) = 9/5
    out.N_list = {2, 4, 6, 8, 14};
    for (int N : out.N_list) {
        double gc_c = solve_doniach_gc(N, cK, cR_ce);
        double gc_y = solve_doniach_gc(N, cK, cR_yb);
        out.gc_ce_degen.push_back(gc_c);
        out.tqcp_ce_degen.push_back(cR_ce * gc_c * gc_c);
        out.gc_yb_degen.push_back(gc_y);
        out.tqcp_yb_degen.push_back(cR_yb * gc_y * gc_y);
    }

    // Regularized finite-U Schrieffer-Wolff pressure trajectories:
    //   g_reg(P) = (Delta(P) / pi) * (1/sqrt(eps(P)^2 + Delta(P)^2) + 1/sqrt((U - eps(P))^2 + Delta(P)^2))
    // with Delta(P) = d0 * exp(alpha_d * P) and eps(P) = e0 + beta * P.
    auto g_sw = [](double delta, double eps, double U) {
        double e = std::max(0.0, eps);
        return (delta / kPi) * (1.0 / std::sqrt(e * e + delta * delta) +
                                1.0 / std::sqrt((U - e) * (U - e) + delta * delta));
    };
    const double d0_ce = 0.15,  e0_ce = 0.300, U_ce = 6.0, kD_ce = 1200.0;
    const double d0_yb = 0.015, e0_yb = 0.014, U_yb = 6.0, kD_yb = 250.0;
    const double alpha_d = 0.08;      // GPa^-1
    const double beta_ce = -0.050;    // eV/GPa (Ce: |eps_f| shrinks under P)
    const double beta_yb = +0.0025;   // eV/GPa (Yb: |eps_h| grows under P)
    const double cR_sw = 1.00;

    // Asymptotic (|eps| >> Delta) logarithmic derivative at P = 0:
    auto dln_g_unreg = [&](double e0, double U, double ad, double be) {
        double f1 = 1.0 / e0 + 1.0 / (U - e0);
        double df1_de = -1.0 / (e0 * e0) + 1.0 / ((U - e0) * (U - e0));
        return ad + (df1_de / f1) * be;
    };
    // Exact analytical logarithmic derivative of the REGULARIZED coupling g_reg(P) at P = 0:
    //   d ln g_reg / dP = alpha_d * [1 - (Delta^2 / S) * (1/r1^3 + 1/r2^3)]
    //                   + (beta / S) * (-eps / r1^3 + (U - eps) / r2^3)
    auto dln_g_reg = [&](double d0, double e0, double U, double ad, double be) {
        double r1 = std::sqrt(e0 * e0 + d0 * d0);
        double r2 = std::sqrt((U - e0) * (U - e0) + d0 * d0);
        double r1_3 = r1 * r1 * r1;
        double r2_3 = r2 * r2 * r2;
        double S = 1.0 / r1 + 1.0 / r2;
        return ad * (1.0 - (d0 * d0 / S) * (1.0 / r1_3 + 1.0 / r2_3))
               + (be / S) * (-e0 / r1_3 + (U - e0) / r2_3);
    };
    auto dln_g_reg_fd = [&](double d0, double e0, double U, double ad, double be) {
        const double h = 1e-6;
        double gp = g_sw(d0 * std::exp(ad * h), e0 + be * h, U);
        double gm = g_sw(d0 * std::exp(-ad * h), e0 - be * h, U);
        return (std::log(gp) - std::log(gm)) / (2.0 * h);
    };
    out.dln_g_unreg_dP_ce_at_0 = dln_g_unreg(e0_ce, U_ce, alpha_d, beta_ce);
    out.dln_g_unreg_dP_yb_at_0 = dln_g_unreg(e0_yb, U_yb, alpha_d, beta_yb);
    out.dln_g_reg_dP_ce_at_0 = dln_g_reg(d0_ce, e0_ce, U_ce, alpha_d, beta_ce);
    out.dln_g_reg_dP_yb_at_0 = dln_g_reg(d0_yb, e0_yb, U_yb, alpha_d, beta_yb);
    out.dln_g_reg_fd_ce_at_0 = dln_g_reg_fd(d0_ce, e0_ce, U_ce, alpha_d, beta_ce);
    out.dln_g_reg_fd_yb_at_0 = dln_g_reg_fd(d0_yb, e0_yb, U_yb, alpha_d, beta_yb);

    out.P_cross_ce_GPa = -1.0;
    out.P_cross_yb_GPa = -1.0;
    out.g_yb_min = 1e9; out.g_yb_max = -1e9;
    out.g_ce_min = 1e9; out.g_ce_max = -1e9;
    double g_ce_0 = 0.0, g_ce_12 = 0.0, g_yb_0 = 0.0;
    double prev_diff_ce = 0.0, prev_diff_yb = 0.0;
    for (int i = 0; i <= 120; ++i) {
        double P = 0.1 * i;
        double g_c = g_sw(d0_ce * std::exp(alpha_d * P), e0_ce + beta_ce * P, U_ce);
        double g_y = g_sw(d0_yb * std::exp(alpha_d * P), e0_yb + beta_yb * P, U_yb);
        if (i == 0) { g_ce_0 = g_c; g_yb_0 = g_y; }
        if (i == 120) { g_ce_12 = g_c; }
        out.g_yb_min = std::min(out.g_yb_min, g_y);
        out.g_yb_max = std::max(out.g_yb_max, g_y);
        out.g_ce_min = std::min(out.g_ce_min, g_c);
        out.g_ce_max = std::max(out.g_ce_max, g_c);
        double tk_c = kD_ce * std::sqrt(g_c) * std::exp(-1.0 / (2.0 * g_c));
        double tr_c = kD_ce * cR_sw * g_c * g_c;
        double tk_y = kD_yb * std::sqrt(g_y) * std::exp(-1.0 / (2.0 * g_y));
        double tr_y = kD_yb * cR_sw * cR_yb * g_y * g_y;
        double diff_c = tk_c - tr_c;
        double diff_y = tk_y - tr_y;
        if (i > 0 && prev_diff_ce < 0.0 && diff_c >= 0.0 && out.P_cross_ce_GPa < 0.0) {
            out.P_cross_ce_GPa = (P - 0.1) + 0.1 * (-prev_diff_ce) / (diff_c - prev_diff_ce);
        }
        if (i > 0 && prev_diff_yb > 0.0 && diff_y <= 0.0 && out.P_cross_yb_GPa < 0.0) {
            out.P_cross_yb_GPa = (P - 0.1) + 0.1 * (prev_diff_yb) / (prev_diff_yb - diff_y);
        }
        prev_diff_ce = diff_c;
        prev_diff_yb = diff_y;
        if (i % 5 == 0) {
            out.sweep.push_back({P, g_c, tk_c, tr_c, g_y, tk_y, tr_y});
        }
    }
    out.g_yb_rel_var_pct = 100.0 * (out.g_yb_max - out.g_yb_min) / g_yb_0;
    out.g_ce_rel_change_pct = 100.0 * (g_ce_12 - g_ce_0) / g_ce_0;
    return out;
}

// =========================================================================
// Module B: Large-N Read-Newns slave-boson mean-field with U_fc and exact
// T = 0 variational free-energy comparison across ALL stationary branches.
// Exact large-D variational energy per site:
//   E_RN(n_f; eps_f) = -(N/pi)*td*(1 + ln(D/T_K)) + eps_f*n_f + U_fc*n_f*(n_tot - 0.5*c_hartree*n_f)
// where td = (1 - n_f)*Delta, te = td*cot(pi*n_f/N), T_K = td/sin(pi*n_f/N),
//   c_hartree = 1.0 => fixed conduction-band chemical potential: dE/dn_f = -F(n_f) with eff_eps = eps_f + U_fc*(n_tot - n_f),
//   c_hartree = 2.0 => canonical constant n_tot = n_f + n_c:     dE/dn_f = -F(n_f) with eff_eps = eps_f + U_fc*(n_tot - 2*n_f).
// Every local minimum satisfies F(n_f) = 0 and F'(n_f) < 0 (E''(n_f) = -F'(n_f) > 0).
// =========================================================================
struct SBPoint {
    double eps_f_eV;
    int n_stable_min;
    bool is_multimodal;
    double n_f_eq;          // global minimum of E_RN
    double E_eq_eV;
    double T_K_eq_K;
    double chi_v_eq_per_eV;
    double TK_eq_over_DeltaSO;
    double n_f_hi_branch;   // highest-nf stable local minimum (may be metastable!)
    double E_hi_branch_eV;
    double n_f_lo_branch;   // lowest-nf stable local minimum
    double E_lo_branch_eV;
};

struct SBSummary {
    double c_hartree;
    bool has_multimodal_branch;
    double eps_f_FOVT_maxwell_eV;   // E(n_f_hi) == E(n_f_lo) (NaN/0 if crossover)
    double nf_hi_at_FOVT;
    double nf_lo_at_FOVT;
    double TK_hi_at_FOVT_K;
    double TK_lo_at_FOVT_K;
    double eps_f_spinodal_lo_eV;    // lower edge of bistability (loss of low-nf min)
    double eps_f_spinodal_hi_eV;    // upper edge of bistability (loss of high-nf min)
    std::vector<SBPoint> sweep;
};

SBSummary solve_slave_boson_sweep(int N, double Delta_eV, double D_eV,
                                  double U_fc_eV, double Delta_SO_eV, double c_hartree,
                                  const std::vector<double>& eps_list) {
    const double n_tot = 1.5;
    const double eV_to_K = 11604.51812;
    auto eval_F = [&](double nf, double eps_f) {
        double delta = kPi * nf / static_cast<double>(N);
        double tdelta = Delta_eV * (1.0 - nf);
        double te = tdelta / std::tan(delta);
        double eff_eps = eps_f + U_fc_eV * (n_tot - c_hartree * nf);
        double tk = tdelta / std::sin(delta);
        return (te - eff_eps) - (static_cast<double>(N) * Delta_eV / kPi) * std::log(D_eV / std::max(1e-30, tk));
    };
    auto eval_E = [&](double nf, double eps_f) {
        double delta = kPi * nf / static_cast<double>(N);
        double tdelta = Delta_eV * (1.0 - nf);
        double tk = tdelta / std::sin(delta);
        return -(static_cast<double>(N) / kPi) * tdelta * (1.0 + std::log(D_eV / std::max(1e-30, tk)))
               + eps_f * nf + U_fc_eV * nf * (n_tot - 0.5 * c_hartree * nf);
    };
    auto find_stable_mins = [&](double eps_f) {
        std::vector<std::pair<double, double>> mins; // (nf, E)
        auto try_bracket = [&](double a0, double b0, double fa0, double fb0) {
            if (fa0 * fb0 > 0.0) return;
            double a = a0, b = b0, fa = fa0;
            for (int it = 0; it < 80; ++it) {
                double m = 0.5 * (a + b);
                double fm = eval_F(m, eps_f);
                if (fa * fm <= 0.0) b = m;
                else { a = m; fa = fm; }
            }
            double r = 0.5 * (a + b);
            if (!mins.empty() && std::abs(r - mins.back().first) < 1e-9) return;
            double dh = std::min(1e-6, 0.1 * (1.0 - r));
            double rp = std::min(1.0 - 1e-13, r + dh);
            double rm = std::max(1e-6, r - dh);
            double dF = (eval_F(rp, eps_f) - eval_F(rm, eps_f)) / (rp - rm);
            if (dF < 0.0) {
                mins.push_back({r, eval_E(r, eps_f)});
            }
        };
        const int M = 4000;
        const double nf_lo = 1e-4, nf_hi = 0.9998;
        double prev_nf = nf_lo, prev_F = eval_F(prev_nf, eps_f);
        for (int i = 1; i <= M; ++i) {
            double nf = nf_lo + (nf_hi - nf_lo) * (static_cast<double>(i) / M);
            double cur_F = eval_F(nf, eps_f);
            try_bracket(prev_nf, nf, prev_F, cur_F);
            prev_nf = nf;
            prev_F = cur_F;
        }
        // Geometric tail near n_f -> 1 so ultra-localized Kondo roots (1 - n_f ~ 1e-10..2e-4) are resolved
        const int MT = 400;
        double u_lo = 2e-4, u_hi = 1e-11;
        double prev_n2 = 1.0 - u_lo, prev_F2 = eval_F(prev_n2, eps_f);
        for (int i = 1; i <= MT; ++i) {
            double u = u_lo * std::pow(u_hi / u_lo, static_cast<double>(i) / MT);
            double cur_n2 = 1.0 - u;
            double cur_F2 = eval_F(cur_n2, eps_f);
            try_bracket(prev_n2, cur_n2, prev_F2, cur_F2);
            prev_n2 = cur_n2;
            prev_F2 = cur_F2;
        }
        std::sort(mins.begin(), mins.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
        return mins;
    };
    auto eval_global = [&](double eps_f) {
        auto mins = find_stable_mins(eps_f);
        if (mins.empty()) {
            double fallback = eps_f < 0.0 ? 0.9999 : 0.0001;
            return std::make_pair(fallback, eval_E(fallback, eps_f));
        }
        auto best = *std::min_element(mins.begin(), mins.end(),
                                      [](const auto& x, const auto& y) { return x.second < y.second; });
        return best;
    };

    SBSummary sum;
    sum.c_hartree = c_hartree;
    sum.has_multimodal_branch = false;
    sum.eps_f_FOVT_maxwell_eV = 0.0;
    sum.nf_hi_at_FOVT = 0.0;
    sum.nf_lo_at_FOVT = 0.0;
    sum.TK_hi_at_FOVT_K = 0.0;
    sum.TK_lo_at_FOVT_K = 0.0;
    sum.eps_f_spinodal_lo_eV = 0.0;
    sum.eps_f_spinodal_hi_eV = 0.0;

    // Fine scan across the sweep window to locate spinodal edges and Maxwell FOVT crossing
    double ef_min = eps_list.front(), ef_max = eps_list.back();
    const int NS = 400;
    bool prev_multi = false;
    double prev_ef = ef_min, prev_dE = 0.0;
    bool have_prev_dE = false;
    for (int i = 0; i <= NS; ++i) {
        double ef = ef_min + (ef_max - ef_min) * (static_cast<double>(i) / NS);
        auto mins = find_stable_mins(ef);
        bool multi = (mins.size() >= 2);
        if (multi) {
            sum.has_multimodal_branch = true;
            if (!prev_multi) sum.eps_f_spinodal_lo_eV = ef;
            double dE = mins.back().second - mins.front().second; // E_hi - E_lo
            if (have_prev_dE && prev_dE < 0.0 && dE >= 0.0) {
                // Bisect exact Maxwell equal-energy crossing E(n_f_hi) == E(n_f_lo)
                double a = prev_ef, b = ef;
                for (int it = 0; it < 60; ++it) {
                    double m = 0.5 * (a + b);
                    auto mm = find_stable_mins(m);
                    if (mm.size() < 2) break;
                    double dm = mm.back().second - mm.front().second;
                    if (dm < 0.0) a = m;
                    else b = m;
                }
                double ef_mx = 0.5 * (a + b);
                auto mm = find_stable_mins(ef_mx);
                if (mm.size() >= 2) {
                    sum.eps_f_FOVT_maxwell_eV = ef_mx;
                    sum.nf_lo_at_FOVT = mm.front().first;
                    sum.nf_hi_at_FOVT = mm.back().first;
                    sum.TK_lo_at_FOVT_K = Delta_eV * (1.0 - mm.front().first) /
                                          std::sin(kPi * mm.front().first / static_cast<double>(N)) * eV_to_K;
                    sum.TK_hi_at_FOVT_K = Delta_eV * (1.0 - mm.back().first) /
                                          std::sin(kPi * mm.back().first / static_cast<double>(N)) * eV_to_K;
                }
            }
            prev_ef = ef; prev_dE = dE; have_prev_dE = true;
        } else {
            if (prev_multi) sum.eps_f_spinodal_hi_eV = prev_ef;
            have_prev_dE = false;
        }
        prev_multi = multi;
    }

    const double h = 1e-4;
    for (double ef : eps_list) {
        auto mins = find_stable_mins(ef);
        auto eq = eval_global(ef);
        double nf_eq = eq.first;
        double E_eq = eq.second;
        double nf_hi = mins.empty() ? nf_eq : mins.back().first;
        double E_hi = mins.empty() ? E_eq : mins.back().second;
        double nf_lo = mins.empty() ? nf_eq : mins.front().first;
        double E_lo = mins.empty() ? E_eq : mins.front().second;
        double nf_p = eval_global(ef + h).first;
        double nf_m = eval_global(ef - h).first;
        double chi_v = -(nf_p - nf_m) / (2.0 * h);
        double tk_eV = Delta_eV * (1.0 - nf_eq) / std::sin(kPi * nf_eq / static_cast<double>(N));
        sum.sweep.push_back({
            ef, static_cast<int>(mins.size()), mins.size() >= 2,
            nf_eq, E_eq, tk_eV * eV_to_K, chi_v, tk_eV / Delta_SO_eV,
            nf_hi, E_hi, nf_lo, E_lo
        });
    }
    return sum;
}

// =========================================================================
// Module C: 2D Matsubara Linearized Eliashberg Solver
// =========================================================================
struct EliashbergOut {
    double lambda_d;
    double lambda_p;
    double lambda_s;
    double Z0;
};

EliashbergOut solve_eliashberg(int N_fs, int N_w, double T,
                               double w_AF, double w_FM, double g_s,
                               double delta_AF, double delta_FM, double w_s,
                               double g_v, double eta_v, double w_v,
                               double gamma_imp, bool protect_s_wave) {
    const double kF = 2.22;
    std::vector<double> kx(N_fs), ky(N_fs);
    std::vector<double> fd(N_fs), fp(N_fs), fs(N_fs);
    for (int i = 0; i < N_fs; ++i) {
        double th = 2.0 * kPi * (static_cast<double>(i) + 0.5) / static_cast<double>(N_fs);
        kx[i] = kF * std::cos(th);
        ky[i] = kF * std::sin(th);
        fd[i] = std::cos(2.0 * th);
        fp[i] = std::cos(th);
        fs[i] = 1.0;
    }
    auto normalize_ff = [&](std::vector<double>& f) {
        double s = 0.0;
        for (double v : f) s += v * v;
        double norm = std::sqrt(s / static_cast<double>(N_fs));
        for (double& v : f) v /= norm;
    };
    normalize_ff(fd);
    normalize_ff(fp);
    normalize_ff(fs);

    const int Lmax = 2 * N_w;
    std::vector<double> Vz(Lmax, 0.0);
    std::vector<double> Kd(Lmax, 0.0), Kp(Lmax, 0.0), Ks(Lmax, 0.0);

    std::vector<double> qaf(N_fs * N_fs), qfm(N_fs * N_fs);
    for (int i = 0; i < N_fs; ++i) {
        for (int j = 0; j < N_fs; ++j) {
            double qx = kx[i] - kx[j];
            double qy = ky[i] - ky[j];
            qaf[i * N_fs + j] = 0.5 * (2.0 + std::cos(qx) + std::cos(qy));
            qfm[i * N_fs + j] = 0.5 * (2.0 - std::cos(qx) - std::cos(qy));
        }
    }
    const double inv_N2 = 1.0 / static_cast<double>(N_fs * N_fs);
    for (int l = 0; l < Lmax; ++l) {
        double wm = 2.0 * kPi * T * static_cast<double>(l);
        double ws_term = wm / w_s;
        double wv_term = wm / w_v;
        double sz = 0.0, sd = 0.0, sp = 0.0, ss = 0.0;
        for (int i = 0; i < N_fs; ++i) {
            double fi_d = fd[i], fi_p = fp[i], fi_s = fs[i];
            for (int j = 0; j < N_fs; ++j) {
                int idx = i * N_fs + j;
                double chi_af = 1.0 / (delta_AF + qaf[idx] + ws_term);
                double chi_fm = 1.0 / (delta_FM + qfm[idx] + ws_term);
                double chi_cvf = (g_v > 0.0) ? (1.0 / (eta_v + qfm[idx] + wv_term)) : 0.0;
                double chi_spin = w_AF * chi_af + w_FM * chi_fm;
                double vz_ij = 1.5 * g_s * chi_spin + g_v * chi_cvf;
                double ks_ij = -1.5 * g_s * chi_spin + g_v * chi_cvf;
                double kt_ij = +0.5 * g_s * chi_spin + g_v * chi_cvf;
                sz += vz_ij;
                sd += fi_d * ks_ij * fd[j];
                sp += fi_p * kt_ij * fp[j];
                ss += fi_s * ks_ij * fs[j];
            }
        }
        Vz[l] = sz * inv_N2;
        Kd[l] = sd * inv_N2;
        Kp[l] = sp * inv_N2;
        Ks[l] = ss * inv_N2;
    }

    std::vector<double> wZ_clean(N_w, 0.0);
    for (int n = 0; n < N_w; ++n) {
        double wn = (2.0 * n + 1.0) * kPi * T;
        double s = Vz[0];
        for (int l = 1; l <= n; ++l) s += 2.0 * Vz[l];
        wZ_clean[n] = wn + kPi * T * s;
    }
    double Z0 = wZ_clean[0] / (kPi * T);

    auto max_pos_eig = [&](const std::vector<double>& K, double g_imp_ch) {
        std::vector<double> A(N_w * N_w, 0.0);
        for (int n = 0; n < N_w; ++n) {
            double dn = std::sqrt(wZ_clean[n] + g_imp_ch);
            for (int m = 0; m < N_w; ++m) {
                double dm = std::sqrt(wZ_clean[m] + g_imp_ch);
                int l1 = std::abs(n - m);
                int l2 = n + m + 1;
                A[n * N_w + m] = kPi * T * (K[l1] + K[l2]) / (dn * dm);
            }
        }
        for (int sweep = 0; sweep < 80; ++sweep) {
            double max_off = 0.0;
            for (int p = 0; p < N_w; ++p) {
                for (int q = p + 1; q < N_w; ++q) {
                    double apq = A[p * N_w + q];
                    max_off = std::max(max_off, std::abs(apq));
                    if (std::abs(apq) < 1e-14) continue;
                    double app = A[p * N_w + p];
                    double aqq = A[q * N_w + q];
                    double tau = (aqq - app) / (2.0 * apq);
                    double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                            : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                    double c = 1.0 / std::sqrt(1.0 + t * t);
                    double s = t * c;
                    A[p * N_w + p] = app - t * apq;
                    A[q * N_w + q] = aqq + t * apq;
                    A[p * N_w + q] = A[q * N_w + p] = 0.0;
                    for (int r = 0; r < N_w; ++r) {
                        if (r != p && r != q) {
                            double arp = A[r * N_w + p];
                            double arq = A[r * N_w + q];
                            A[r * N_w + p] = A[p * N_w + r] = c * arp - s * arq;
                            A[r * N_w + q] = A[q * N_w + r] = s * arp + c * arq;
                        }
                    }
                }
            }
            if (max_off < 1e-12) break;
        }
        double best = -1e9;
        for (int i = 0; i < N_w; ++i) best = std::max(best, A[i * N_w + i]);
        return best;
    };

    double ld = max_pos_eig(Kd, gamma_imp);
    double lp = max_pos_eig(Kp, gamma_imp);
    double ls = max_pos_eig(Ks, protect_s_wave ? 0.0 : gamma_imp);
    return {ld, lp, ls, Z0};
}

// Directly solve lambda_d(r) - lambda_p(r) = 0 for r = w_FM / w_AF by bisection.
struct CrossingOut {
    double r_cross;
    double lambda_d_at_cross;
    double lambda_p_at_cross;
    double Z0_at_cross;
};

CrossingOut solve_eliashberg_fm_af_crossing(int N_fs, int N_w, double T,
                                            double w_AF, double g_s,
                                            double delta_AF, double delta_FM, double w_s) {
    auto diff_fn = [&](double r) {
        auto eo = solve_eliashberg(N_fs, N_w, T, w_AF, r, g_s, delta_AF, delta_FM, w_s,
                                   0.0, 0.2, 0.5, 0.0, false);
        return eo.lambda_d - eo.lambda_p;
    };
    double lo = 0.0, hi = 1.6;
    double f_lo = diff_fn(lo);
    if (f_lo <= 0.0) {
        auto e0 = solve_eliashberg(N_fs, N_w, T, w_AF, lo, g_s, delta_AF, delta_FM, w_s, 0.0, 0.2, 0.5, 0.0, false);
        return {lo, e0.lambda_d, e0.lambda_p, e0.Z0};
    }
    while (diff_fn(hi) > 0.0 && hi < 10.0) hi *= 1.5;
    for (int it = 0; it < 40; ++it) {
        double mid = 0.5 * (lo + hi);
        if (diff_fn(mid) > 0.0) lo = mid;
        else hi = mid;
    }
    double r_star = 0.5 * (lo + hi);
    auto es = solve_eliashberg(N_fs, N_w, T, w_AF, r_star, g_s, delta_AF, delta_FM, w_s,
                               0.0, 0.2, 0.5, 0.0, false);
    return {r_star, es.lambda_d, es.lambda_p, es.Z0};
}

double solve_eliashberg_tc(int channel, int N_fs, int N_w,
                           double w_AF, double w_FM, double g_s,
                           double delta_AF, double delta_FM, double w_s,
                           double g_v, double eta_v, double w_v,
                           double gamma_imp, bool protect_s_wave,
                           double T_lo = 1e-4, double T_hi = 0.35) {
    auto eval_lam = [&](double T) {
        auto r = solve_eliashberg(N_fs, N_w, T, w_AF, w_FM, g_s, delta_AF, delta_FM, w_s,
                                  g_v, eta_v, w_v, gamma_imp, protect_s_wave);
        if (channel == 0) return r.lambda_d;
        if (channel == 1) return r.lambda_p;
        return r.lambda_s;
    };
    if (eval_lam(T_lo) < 1.0) return 0.0;
    if (eval_lam(T_hi) >= 1.0) return T_hi;
    double lo = T_lo, hi = T_hi;
    for (int it = 0; it < 28; ++it) {
        double mid = std::sqrt(lo * hi);
        if (eval_lam(mid) >= 1.0) lo = mid;
        else hi = mid;
    }
    return std::sqrt(lo * hi);
}

// =========================================================================
// Module D: Illustrative synthetic catalog Monte Carlo scenarios + ablations
// =========================================================================
struct MCScenario {
    std::string name;
    double frac_sc_intrinsic;
    double frac_det_1p8K;
    double frac_det_0p3K;
    double frac_det_0p05K;
    double frac_det_0p02K;
    double frac_det_0p002K;
    double median_Tc_K;
    double frac_fm_triplet;
};

MCScenario run_mc_scenario(const std::string& name, uint64_t seed, int N_samp,
                           double g_mu, double g_sigma,
                           double D_scale_K, double g_c, double w_g,
                           double fm_prob, double gamma_imp_rel, double p_neg_penalty) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> N01(0.0, 1.0);
    std::uniform_real_distribution<double> U01(0.0, 1.0);

    int n_sc = 0, n_fm = 0;
    int d18 = 0, d03 = 0, d005 = 0, d002 = 0, d0002 = 0;
    std::vector<double> tcs;
    tcs.reserve(N_samp / 4);

    for (int i = 0; i < N_samp; ++i) {
        double g = std::max(0.02, g_mu + g_sigma * N01(rng));
        double dist = (g - g_c) / w_g;
        double dome = std::exp(-0.5 * dist * dist);
        if (dome < 1e-4) continue;

        bool is_fm = (U01(rng) < fm_prob);
        double tc0 = (is_fm ? 0.0005 : 0.0020) * D_scale_K * dome;
        tc0 *= std::exp(0.7 * N01(rng));
        double gamma_lab_K = (is_fm ? 1.5 : 1.0) * gamma_imp_rel * (1.0 + p_neg_penalty);
        double tc = tc0 * solve_ag_tc_ratio(gamma_lab_K / std::max(1e-12, tc0));
        if (tc > 0.0) {
            ++n_sc;
            if (is_fm) ++n_fm;
            tcs.push_back(tc);
            if (tc >= 1.8) ++d18;
            if (tc >= 0.3) ++d03;
            if (tc >= 0.05) ++d005;
            if (tc >= 0.02) ++d002;
            if (tc >= 0.002) ++d0002;
        }
    }
    double med = 0.0;
    if (!tcs.empty()) {
        std::sort(tcs.begin(), tcs.end());
        med = tcs[tcs.size() / 2];
    }
    double inv = 1.0 / static_cast<double>(N_samp);
    return {name, n_sc * inv, d18 * inv, d03 * inv, d005 * inv, d002 * inv, d0002 * inv, med,
            n_sc > 0 ? static_cast<double>(n_fm) / static_cast<double>(n_sc) : 0.0};
}

} // namespace

int main(int argc, char** argv) {
    bool smoke = false;
    std::string out_path = "";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--smoke") smoke = true;
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
    }

    const int N_fs_prod = smoke ? 24 : 40;
    const int N_w_prod = smoke ? 12 : 20;
    const int N_mc = smoke ? 20000 : 200000;

    std::ostringstream js;
    js << std::setprecision(12);
    js << "{\n";
    js << "  \"schema\": \"pc2067-production/2\",\n";
    js << "  \"mode\": \"" << (smoke ? "smoke" : "production") << "\",\n";
    js << "  \"compiler\": \"ISO C++17 zero-dep\",\n";

    // Module A
    auto don = run_doniach_module();
    js << "  \"module_A_doniach\": {\n";
    js << "    \"N_list\": [";
    for (size_t i = 0; i < don.N_list.size(); ++i) js << (i ? ", " : "") << don.N_list[i];
    js << "],\n    \"gc_Ce\": [";
    for (size_t i = 0; i < don.gc_ce_degen.size(); ++i) js << (i ? ", " : "") << don.gc_ce_degen[i];
    js << "],\n    \"TQCP_over_D_Ce\": [";
    for (size_t i = 0; i < don.tqcp_ce_degen.size(); ++i) js << (i ? ", " : "") << don.tqcp_ce_degen[i];
    js << "],\n    \"gc_Yb_with_deGennes\": [";
    for (size_t i = 0; i < don.gc_yb_degen.size(); ++i) js << (i ? ", " : "") << don.gc_yb_degen[i];
    js << "],\n    \"TQCP_over_D_Yb_with_deGennes\": [";
    for (size_t i = 0; i < don.tqcp_yb_degen.size(); ++i) js << (i ? ", " : "") << don.tqcp_yb_degen[i];
    js << "],\n    \"dln_g_unreg_dP_Ce_at_0_per_GPa\": " << don.dln_g_unreg_dP_ce_at_0 << ",\n";
    js << "    \"dln_g_unreg_dP_Yb_at_0_per_GPa\": " << don.dln_g_unreg_dP_yb_at_0 << ",\n";
    js << "    \"dln_g_reg_dP_Ce_at_0_per_GPa\": " << don.dln_g_reg_dP_ce_at_0 << ",\n";
    js << "    \"dln_g_reg_dP_Yb_at_0_per_GPa\": " << don.dln_g_reg_dP_yb_at_0 << ",\n";
    js << "    \"dln_g_reg_fd_Ce_at_0_per_GPa\": " << don.dln_g_reg_fd_ce_at_0 << ",\n";
    js << "    \"dln_g_reg_fd_Yb_at_0_per_GPa\": " << don.dln_g_reg_fd_yb_at_0 << ",\n";
    js << "    \"g_Ce_rel_change_0_to_12GPa_pct\": " << don.g_ce_rel_change_pct << ",\n";
    js << "    \"g_Yb_min\": " << don.g_yb_min << ",\n";
    js << "    \"g_Yb_max\": " << don.g_yb_max << ",\n";
    js << "    \"g_Yb_rel_variation_0_to_12GPa_pct\": " << don.g_yb_rel_var_pct << ",\n";
    js << "    \"P_cross_Ce_GPa\": " << don.P_cross_ce_GPa << ",\n";
    js << "    \"P_cross_Yb_GPa\": " << don.P_cross_yb_GPa << ",\n";
    js << "    \"pressure_sweep\": [\n";
    for (size_t i = 0; i < don.sweep.size(); ++i) {
        const auto& p = don.sweep[i];
        js << "      {\"P_GPa\": " << p.P_GPa
           << ", \"g_Ce\": " << p.g_ce << ", \"TK_Ce_K\": " << p.T_K_ce << ", \"TRKKY_Ce_K\": " << p.T_RKKY_ce
           << ", \"g_Yb\": " << p.g_yb << ", \"TK_Yb_K\": " << p.T_K_yb << ", \"TRKKY_Yb_K\": " << p.T_RKKY_yb
           << "}" << (i + 1 < don.sweep.size() ? "," : "") << "\n";
    }
    js << "    ]\n  },\n";

    // Module B: Slave-boson mean-field with explicit T=0 free-energy comparison across ALL stationary branches
    std::vector<double> eps_ce, eps_yb, eps_yb_can;
    for (int i = 0; i <= 20; ++i) {
        eps_ce.push_back(-1.25 + 0.04 * i);
        eps_yb.push_back(-0.46 + 0.011 * i);
        eps_yb_can.push_back(-0.32 + 0.015 * i);
    }
    auto sb_ce = solve_slave_boson_sweep(6, 0.10, 2.0, 0.30, 0.28, 1.0, eps_ce);
    auto sb_yb = solve_slave_boson_sweep(8, 0.01, 1.0, 0.30, 1.30, 1.0, eps_yb);
    auto sb_yb_can = solve_slave_boson_sweep(8, 0.01, 1.0, 0.30, 1.30, 2.0, eps_yb_can);
    auto dump_sb = [&](const std::string& label, const SBSummary& s) {
        js << "    \"" << label << "\": {\n";
        js << "      \"c_hartree\": " << s.c_hartree << ",\n";
        js << "      \"has_multimodal_branch\": " << (s.has_multimodal_branch ? "true" : "false") << ",\n";
        js << "      \"eps_f_FOVT_maxwell_eV\": " << s.eps_f_FOVT_maxwell_eV << ",\n";
        js << "      \"nf_hi_at_FOVT\": " << s.nf_hi_at_FOVT << ",\n";
        js << "      \"nf_lo_at_FOVT\": " << s.nf_lo_at_FOVT << ",\n";
        js << "      \"TK_hi_at_FOVT_K\": " << s.TK_hi_at_FOVT_K << ",\n";
        js << "      \"TK_lo_at_FOVT_K\": " << s.TK_lo_at_FOVT_K << ",\n";
        js << "      \"eps_f_spinodal_lo_eV\": " << s.eps_f_spinodal_lo_eV << ",\n";
        js << "      \"eps_f_spinodal_hi_eV\": " << s.eps_f_spinodal_hi_eV << ",\n";
        js << "      \"points\": [\n";
        for (size_t i = 0; i < s.sweep.size(); ++i) {
            const auto& v = s.sweep[i];
            js << "        {\"eps_f_eV\": " << v.eps_f_eV
               << ", \"n_stable_min\": " << v.n_stable_min
               << ", \"n_f_eq\": " << v.n_f_eq
               << ", \"E_eq_eV\": " << v.E_eq_eV
               << ", \"T_K_eq_K\": " << v.T_K_eq_K
               << ", \"chi_v_eq_per_eV\": " << v.chi_v_eq_per_eV
               << ", \"TK_eq_over_DeltaSO\": " << v.TK_eq_over_DeltaSO
               << ", \"n_f_hi_branch\": " << v.n_f_hi_branch
               << ", \"E_hi_branch_eV\": " << v.E_hi_branch_eV
               << ", \"n_f_lo_branch\": " << v.n_f_lo_branch
               << ", \"E_lo_branch_eV\": " << v.E_lo_branch_eV
               << "}" << (i + 1 < s.sweep.size() ? "," : "") << "\n";
        }
        js << "      ]\n    }";
    };
    js << "  \"module_B_slave_boson\": {\n";
    dump_sb("Ce_N6_Delta0p10_fixed_bath", sb_ce);
    js << ",\n";
    dump_sb("Yb_N8_Delta0p01_fixed_bath", sb_yb);
    js << ",\n";
    dump_sb("Yb_N8_Delta0p01_canonical_ntot", sb_yb_can);
    js << "\n  },\n";

    // Module C: 2D Matsubara Eliashberg solver
    js << "  \"module_C_eliashberg\": {\n";
    js << "    \"N_fs\": " << N_fs_prod << ", \"N_w\": " << N_w_prod << ",\n";
    js << "    \"afm_fm_crossover\": [\n";
    const int n_fm_pts = smoke ? 7 : 17;
    for (int i = 0; i < n_fm_pts; ++i) {
        double r = (smoke ? 0.5 : 0.2) * i;
        auto eo = solve_eliashberg(N_fs_prod, N_w_prod, 0.010, 1.0, r, 1.6, 0.15, 0.15, 0.5,
                                   0.0, 0.2, 0.5, 0.0, false);
        js << "      {\"wFM_over_wAF\": " << r
           << ", \"lambda_d\": " << eo.lambda_d
           << ", \"lambda_p\": " << eo.lambda_p
           << ", \"lambda_s\": " << eo.lambda_s
           << ", \"Z0\": " << eo.Z0
           << "}" << (i + 1 < n_fm_pts ? "," : "") << "\n";
    }
    js << "    ],\n";
    // Directly solved crossing (bisection on lambda_d(r) - lambda_p(r) = 0)
    auto cx_prod = solve_eliashberg_fm_af_crossing(N_fs_prod, N_w_prod, 0.010, 1.0, 1.6, 0.15, 0.15, 0.5);
    js << "    \"fm_over_af_singlet_triplet_crossing_direct\": {\n";
    js << "      \"r_cross\": " << cx_prod.r_cross << ",\n";
    js << "      \"lambda_d_at_cross\": " << cx_prod.lambda_d_at_cross << ",\n";
    js << "      \"lambda_p_at_cross\": " << cx_prod.lambda_p_at_cross << ",\n";
    js << "      \"Z0_at_cross\": " << cx_prod.Z0_at_cross << "\n";
    js << "    },\n";

    // Benchmark T_c / (2 w_s) at production grid
    double tc_ce_afm = solve_eliashberg_tc(0, N_fs_prod, N_w_prod, 1.0, 0.0, 1.8, 0.12, 0.12, 0.5, 0.0, 0.2, 0.5, 0.0, false);
    double tc_yb_mix_p = solve_eliashberg_tc(1, N_fs_prod, N_w_prod, 0.4, 1.2, 1.8, 0.12, 0.12, 0.5, 0.0, 0.2, 0.5, 0.0, false);
    double tc_yb_mix_d = solve_eliashberg_tc(0, N_fs_prod, N_w_prod, 0.4, 1.2, 1.8, 0.12, 0.12, 0.5, 0.0, 0.2, 0.5, 0.0, false);
    double tc_cvf_s = solve_eliashberg_tc(2, N_fs_prod, N_w_prod, 0.2, 0.0, 0.5, 0.30, 0.30, 0.5, 1.2, 0.08, 0.5, 0.0, true);
    double tc_ce_strong = solve_eliashberg_tc(0, N_fs_prod, N_w_prod, 1.0, 0.0, 3.6, 0.12, 0.12, 0.5, 0.0, 0.2, 0.5, 0.0, false);
    double tc_yb_fm_p_strong = solve_eliashberg_tc(1, N_fs_prod, N_w_prod, 0.15, 1.0, 3.6, 0.12, 0.12, 0.5, 0.0, 0.2, 0.5, 0.0, false);
    js << "    \"benchmark_Tc_over_2ws\": {\n";
    js << "      \"Ce_like_AFM_d_wave\": " << tc_ce_afm << ",\n";
    js << "      \"Yb_like_mixed_AFM_FM_d_wave\": " << tc_yb_mix_d << ",\n";
    js << "      \"Yb_like_mixed_AFM_FM_p_wave\": " << tc_yb_mix_p << ",\n";
    js << "      \"CVF_driven_s_wave\": " << tc_cvf_s << ",\n";
    js << "      \"strong_Ce_AFM_d_wave_gs3p6\": " << tc_ce_strong << ",\n";
    js << "      \"strong_Yb_FM_p_wave_gs3p6\": " << tc_yb_fm_p_strong << "\n";
    js << "    },\n";

    // Valence-fluctuation softness eta_v sweep
    js << "    \"cvf_eta_sweep\": [\n";
    std::vector<double> etas = {0.03, 0.06, 0.10, 0.18, 0.30, 0.50};
    for (size_t i = 0; i < etas.size(); ++i) {
        auto eo = solve_eliashberg(N_fs_prod, N_w_prod, 0.015, 0.6, 0.0, 1.2, 0.20, 0.20, 0.5,
                                   1.2, etas[i], 0.5, 0.0, true);
        js << "      {\"eta_v\": " << etas[i]
           << ", \"lambda_d\": " << eo.lambda_d
           << ", \"lambda_p\": " << eo.lambda_p
           << ", \"lambda_s\": " << eo.lambda_s
           << ", \"Z0\": " << eo.Z0
           << "}" << (i + 1 < etas.size() ? "," : "") << "\n";
    }
    js << "    ],\n";

    // Impurity scattering sweep
    js << "    \"impurity_sweep\": [\n";
    std::vector<double> gimps = {0.0, 0.005, 0.01, 0.02, 0.04, 0.08};
    for (size_t i = 0; i < gimps.size(); ++i) {
        auto eo = solve_eliashberg(N_fs_prod, N_w_prod, 0.015, 1.0, 0.0, 1.8, 0.12, 0.12, 0.5,
                                   0.0, 0.2, 0.5, gimps[i], false);
        auto eo_p = solve_eliashberg(N_fs_prod, N_w_prod, 0.015, 0.2, 1.4, 1.8, 0.12, 0.12, 0.5,
                                     0.0, 0.2, 0.5, gimps[i], false);
        auto eo_s = solve_eliashberg(N_fs_prod, N_w_prod, 0.015, 0.2, 0.0, 0.5, 0.30, 0.30, 0.5,
                                     1.2, 0.08, 0.5, gimps[i], true);
        js << "      {\"gamma_imp\": " << gimps[i]
           << ", \"lambda_d_AFM\": " << eo.lambda_d
           << ", \"lambda_p_FM\": " << eo_p.lambda_p
           << ", \"lambda_s_CVF\": " << eo_s.lambda_s
           << "}" << (i + 1 < gimps.size() ? "," : "") << "\n";
    }
    js << "    ],\n";

    // C5a: Pointwise (N_fs, N_w) convergence at (T=0.010, w_AF=1, w_FM=0.6, g_s=1.6)
    js << "    \"convergence\": [\n";
    std::vector<std::pair<int, int>> grids = smoke
        ? std::vector<std::pair<int, int>>{{16, 8}, {24, 12}}
        : std::vector<std::pair<int, int>>{{16, 8}, {24, 12}, {32, 16}, {40, 20}, {48, 24}};
    for (size_t i = 0; i < grids.size(); ++i) {
        auto eo = solve_eliashberg(grids[i].first, grids[i].second, 0.010, 1.0, 0.6, 1.6, 0.15, 0.15, 0.5,
                                   0.0, 0.2, 0.5, 0.0, false);
        js << "      {\"N_fs\": " << grids[i].first << ", \"N_w\": " << grids[i].second
           << ", \"lambda_d\": " << eo.lambda_d << ", \"lambda_p\": " << eo.lambda_p
           << ", \"Z0\": " << eo.Z0
           << "}" << (i + 1 < grids.size() ? "," : "") << "\n";
    }
    js << "    ],\n";

    // C5b: SEPARATE convergence of the directly solved crossing r_cross = (w_FM/w_AF)_*
    // (coupled + decoupled N_fs vs N_w checks)
    js << "    \"crossing_convergence\": [\n";
    std::vector<std::pair<int, int>> cx_grids = smoke
        ? std::vector<std::pair<int, int>>{{16, 8}, {24, 12}}
        : std::vector<std::pair<int, int>>{{16, 8}, {24, 12}, {32, 16}, {40, 20}, {48, 24}, {64, 32}, {64, 20}, {40, 40}};
    for (size_t i = 0; i < cx_grids.size(); ++i) {
        auto cx = solve_eliashberg_fm_af_crossing(cx_grids[i].first, cx_grids[i].second, 0.010, 1.0, 1.6, 0.15, 0.15, 0.5);
        js << "      {\"N_fs\": " << cx_grids[i].first << ", \"N_w\": " << cx_grids[i].second
           << ", \"r_cross\": " << cx.r_cross
           << ", \"lambda_d_at_cross\": " << cx.lambda_d_at_cross
           << ", \"lambda_p_at_cross\": " << cx.lambda_p_at_cross
           << ", \"Z0_at_cross\": " << cx.Z0_at_cross
           << "}" << (i + 1 < cx_grids.size() ? "," : "") << "\n";
    }
    js << "    ],\n";

    // C5c: SEPARATE convergence of T_c / (2 w_s) and Matsubara cutoff Omega_max = (2*N_w - 1)*pi*T_c
    js << "    \"tc_convergence\": [\n";
    std::vector<std::pair<int, int>> tc_grids = smoke
        ? std::vector<std::pair<int, int>>{{16, 8}, {24, 12}}
        : std::vector<std::pair<int, int>>{{24, 12}, {32, 16}, {40, 20}, {48, 24}, {64, 20}, {40, 40}, {40, 64}, {40, 80}, {40, 100}};
    for (size_t i = 0; i < tc_grids.size(); ++i) {
        int nfs = tc_grids[i].first, nw = tc_grids[i].second;
        double tc_d = solve_eliashberg_tc(0, nfs, nw, 1.0, 0.0, 1.8, 0.12, 0.12, 0.5, 0.0, 0.2, 0.5, 0.0, false);
        double tc_d36 = solve_eliashberg_tc(0, nfs, nw, 1.0, 0.0, 3.6, 0.12, 0.12, 0.5, 0.0, 0.2, 0.5, 0.0, false);
        double tc_s = solve_eliashberg_tc(2, nfs, nw, 0.2, 0.0, 0.5, 0.30, 0.30, 0.5, 1.2, 0.08, 0.5, 0.0, true);
        double tc_p36 = solve_eliashberg_tc(1, nfs, nw, 0.15, 1.0, 3.6, 0.12, 0.12, 0.5, 0.0, 0.2, 0.5, 0.0, false);
        double omax_d = (2.0 * nw - 1.0) * kPi * tc_d;
        double omax_d36 = (2.0 * nw - 1.0) * kPi * tc_d36;
        double omax_s = (2.0 * nw - 1.0) * kPi * tc_s;
        js << "      {\"N_fs\": " << nfs << ", \"N_w\": " << nw
           << ", \"Tc_Ce_AFM_d_gs1p8\": " << tc_d << ", \"Omega_max_d_gs1p8\": " << omax_d
           << ", \"Tc_Ce_AFM_d_gs3p6\": " << tc_d36 << ", \"Omega_max_d_gs3p6\": " << omax_d36
           << ", \"Tc_CVF_s\": " << tc_s << ", \"Omega_max_s\": " << omax_s
           << ", \"Tc_Yb_FM_p_gs3p6\": " << tc_p36
           << "}" << (i + 1 < tc_grids.size() ? "," : "") << "\n";
    }
    js << "    ]\n  },\n";

    // Module D: Abrikosov-Gor'kov curve + illustrative MC scenarios
    js << "  \"module_D_ag_and_mc\": {\n";
    js << "    \"model_scope_note\": \"Illustrative assumed-parameter simulation scenarios; NOT an empirically constrained ranking of intrinsic causes.\",\n";
    js << "    \"ag_curve\": [\n";
    std::vector<double> gr = {0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.881938, 0.9};
    for (size_t i = 0; i < gr.size(); ++i) {
        js << "      {\"Gamma_over_kBTc0\": " << gr[i] << ", \"Tc_over_Tc0\": " << solve_ag_tc_ratio(gr[i])
           << "}" << (i + 1 < gr.size() ? "," : "") << "\n";
    }
    js << "    ],\n";
    std::vector<MCScenario> mcs = {
        run_mc_scenario("Ce_baseline",                  20670101ULL, N_mc, 0.22, 0.09, 1000.0, 0.23, 0.05, 0.05, 0.05, 0.0),
        run_mc_scenario("Yb_full_model",                20670102ULL, N_mc, 0.34, 0.14,  100.0, 0.20, 0.05, 0.45, 0.05, 0.8),
        run_mc_scenario("Yb_only_scale_shift",          20670103ULL, N_mc, 0.22, 0.09,  100.0, 0.23, 0.05, 0.05, 0.05, 0.0),
        run_mc_scenario("Yb_only_coupling_shift",       20670104ULL, N_mc, 0.34, 0.14, 1000.0, 0.20, 0.05, 0.05, 0.05, 0.0),
        run_mc_scenario("Yb_only_FM_competition",       20670105ULL, N_mc, 0.22, 0.09, 1000.0, 0.23, 0.05, 0.45, 0.05, 0.0),
        run_mc_scenario("Yb_only_disorder_vapor_press", 20670106ULL, N_mc, 0.22, 0.09, 1000.0, 0.23, 0.05, 0.05, 0.05, 0.8)
    };
    js << "    \"mc_N_per_scenario\": " << N_mc << ",\n";
    js << "    \"mc_scenarios\": [\n";
    for (size_t i = 0; i < mcs.size(); ++i) {
        const auto& m = mcs[i];
        js << "      {\"name\": \"" << m.name
           << "\", \"frac_sc_intrinsic\": " << m.frac_sc_intrinsic
           << ", \"frac_det_1p8K\": " << m.frac_det_1p8K
           << ", \"frac_det_0p3K\": " << m.frac_det_0p3K
           << ", \"frac_det_0p05K\": " << m.frac_det_0p05K
           << ", \"frac_det_0p02K\": " << m.frac_det_0p02K
           << ", \"frac_det_0p002K\": " << m.frac_det_0p002K
           << ", \"median_Tc_K\": " << m.median_Tc_K
           << ", \"frac_fm_triplet\": " << m.frac_fm_triplet
           << "}" << (i + 1 < mcs.size() ? "," : "") << "\n";
    }
    js << "    ]\n  }\n}\n";

    if (!out_path.empty()) {
        std::ofstream ofs(out_path);
        if (!ofs) {
            std::cerr << "Failed to open output: " << out_path << "\n";
            return 1;
        }
        ofs << js.str();
    } else {
        std::cout << js.str();
    }
    return 0;
}
