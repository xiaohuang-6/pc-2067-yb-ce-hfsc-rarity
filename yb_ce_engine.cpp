// Zero-dependency ISO C++17 numerical engine for PC-2067:
// Rarity of ambient-pressure heavy-fermion superconductivity in Yb vs Ce intermetallics.
// Modules:
//   (A) Particle-hole extended Anderson + finite-U Schrieffer-Wolff + Doniach phase diagram
//   (B) Large-N Read-Newns slave-boson mean-field solver with U_fc and spin-orbit hierarchy
//   (C) 2D Matsubara linearized Eliashberg solver (d_{x^2-y^2}, p_x, extended-s CVF channels)
//       with mixed AFM + FM + critical valence-fluctuation (CVF) kernels, impurity scattering,
//       and explicit (N_fs, N_w) convergence benchmarks
//   (D) Exact Abrikosov-Gor'kov digamma solver + deterministic Monte Carlo synthetic catalog
//       with mechanism-by-mechanism counterfactual ablations.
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
    double lo = 1e-4, hi = 10.0;
    while (f(lo) > 0.0 && lo > 1e-12) lo *= 0.5;
    // Note f(g) peaks at g = 1/(2N). Crossing on weak-coupling side has g < 1/(2N).
    double peak = 1.0 / (2.0 * static_cast<double>(N));
    hi = peak;
    if (f(hi) < 0.0) return std::numeric_limits<double>::quiet_NaN();
    for (int it = 0; it < 120; ++it) {
        double mid = 0.5 * (lo + hi);
        if (f(mid) > 0.0) hi = mid;
        else lo = mid;
    }
    return 0.5 * (lo + hi);
}

// Exact Abrikosov-Gor'kov solver: ln(t) = psi(1/2) - psi(1/2 + rho / t), where
// t = T_c / T_{c0}, rho = Gamma / (2*pi*k_B*T_{c0}) with Gamma = hbar / (2*tau).
// Critical point: rho_c = 1 / (4 * exp(gamma)) approx 0.140365, so Gamma_c/(k_B*T_{c0}) = pi/(2*exp(gamma)) approx 0.881938.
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
    // Pressure sweep (P in [0, 12] GPa) for canonical CeRh2Si2-like vs YbRh2Si2-like
    struct PPoint {
        double P_GPa;
        double g_ce, T_K_ce, T_RKKY_ce;
        double g_yb, T_K_yb, T_RKKY_yb;
    };
    std::vector<PPoint> sweep;
    double dln_g_dP_ce_at_0;
    double dln_g_dP_yb_at_0;
    double P_cross_ce_GPa;
    double P_cross_yb_GPa;
};

DoniachResult run_doniach_module() {
    DoniachResult out;
    // c_K = 1.0, c_R = 1.0 for bare scaling; de Gennes ratio Yb/Ce = 9/5 = 1.8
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

    // Regularized finite-U Schrieffer-Wolff pressure trajectories (honoring
    // Flouquet & Harima Delta_Yb / Delta_Ce = 0.10 and opposite d|eps_f|/dP sign):
    //   g = (Delta / pi) * (1/sqrt(eps^2 + Delta^2) + 1/sqrt((U - eps)^2 + Delta^2))
    auto g_sw = [](double delta, double eps, double U) {
        double e = std::max(0.0, eps);
        return (delta / kPi) * (1.0 / std::sqrt(e * e + delta * delta) +
                                1.0 / std::sqrt((U - e) * (U - e) + delta * delta));
    };
    const double d0_ce = 0.15,  e0_ce = 0.300, U_ce = 6.0, kD_ce = 1200.0;
    const double d0_yb = 0.015, e0_yb = 0.014, U_yb = 6.0, kD_yb = 250.0;
    const double alpha_d = 0.08;      // GPa^-1 (hybridization compression)
    const double beta_ce = -0.050;    // eV/GPa (Ce: |eps_f| shrinks under P)
    const double beta_yb = +0.0025;   // eV/GPa (Yb: |eps_h| grows under P, Goltsev & Abd-Elmeguid 2005)
    const double cR_sw = 1.00;        // calibrates CeRh2Si2-like crossing near P_c ~ 1.0 GPa

    // Exact logarithmic derivatives at P = 0 (unregularized finite-U SW in |eps| >> Delta limit,
    // plus numerical derivative of regularized form for comparison):
    auto dln_g = [&](double e0, double U, double ad, double be) {
        double f1 = 1.0 / e0 + 1.0 / (U - e0);
        double df1_de = -1.0 / (e0 * e0) + 1.0 / ((U - e0) * (U - e0));
        return ad + (df1_de / f1) * be;
    };
    out.dln_g_dP_ce_at_0 = dln_g(e0_ce, U_ce, alpha_d, beta_ce);
    out.dln_g_dP_yb_at_0 = dln_g(e0_yb, U_yb, alpha_d, beta_yb);

    out.P_cross_ce_GPa = -1.0;
    out.P_cross_yb_GPa = -1.0;
    double prev_diff_ce = 0.0, prev_diff_yb = 0.0;
    for (int i = 0; i <= 120; ++i) {
        double P = 0.1 * i;
        double g_c = g_sw(d0_ce * std::exp(alpha_d * P), e0_ce + beta_ce * P, U_ce);
        double g_y = g_sw(d0_yb * std::exp(alpha_d * P), e0_yb + beta_yb * P, U_yb);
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
    return out;
}

// =========================================================================
// Module B: Large-N Read-Newns slave-boson mean-field with U_fc (extended Anderson)
// =========================================================================
// For U -> inf, N-fold degenerate impurity/lattice in flat band [-D, D] (rho = 1/(2D)):
//   lambda = eps_f + U_fc * n_c + (N*Delta/pi) * ln(T_K / D)   (Wait: exact variational eqs!)
// Variational free energy per site (T = 0, flat conduction band [-D, D], n_tot = n_f + n_c = 1.5):
//   E/N_s = eps_f*n_f + U_fc*n_f*n_c + (1 - n_f)*(lambda - eps_f - U_fc*n_c)  ...
// Clean standard Read-Newns equations (Watanabe-Miyake 2008/2010; Newns & Read 1987):
//   (1) b^2 = 1 - n_f
//   (2) T_K = (N * Delta / pi) * (1 - n_f)  (width of Abrikosov-Suhl resonance, = b^2 * N*Delta/pi)
//   (3) tilde_eps_f = T_K * cot(pi * n_f / N)  (exact Friedel sum rule for phase shift delta = pi*n_f/N!)
//   (4) Consistency: eps_f_eff = eps_f + U_fc*(n_tot - n_f)
//       lambda = tilde_eps_f - eps_f_eff = (N*Delta/pi) * ln(D / sqrt(tilde_eps_f^2 + T_K^2))
// Note: solve directly for n_f in (0, 1) where F(n_f) = tilde_eps_f(n_f) - eps_f - U_fc*(n_tot - n_f)
//       - (N*Delta/pi)*ln(D / sqrt(tilde_eps_f^2 + T_K^2)) = 0!
//       (With N=6 Ce, Delta=0.10 eV, D=2.0 eV vs N=8 Yb, Delta=0.01 eV, D=1.0 eV.)
struct SBPoint {
    double eps_f_eV;
    double n_f;
    double T_K_K;
    double chi_v_per_eV;
    double ratio_TK_over_DeltaSO;
};

std::vector<SBPoint> solve_slave_boson_sweep(int N, double Delta_eV, double D_eV,
                                             double U_fc_eV, double Delta_SO_eV,
                                             const std::vector<double>& eps_list) {
    const double n_tot = 1.5;
    const double eV_to_K = 11604.51812;
    auto eval_F = [&](double nf, double eps_f) {
        double delta = kPi * nf / static_cast<double>(N);
        double tdelta = Delta_eV * (1.0 - nf); // exact Read-Newns resonance half-width b^2 * Delta
        double te = tdelta / std::tan(delta);  // exact Friedel sum rule: n_f = (N/pi)*arccot(te/tdelta)
        double eff_eps = eps_f + U_fc_eV * (n_tot - nf);
        double denom = std::sqrt(te * te + tdelta * tdelta);
        return (te - eff_eps) - (static_cast<double>(N) * Delta_eV / kPi) * std::log(D_eV / std::max(1e-18, denom));
    };
    auto solve_one = [&](double eps_f) {
        // Scan for roots; pick lowest-energy / continuous Kondo branch (highest n_f root for deep eps_f)
        double nf_best = 0.5;
        const int M = 2000;
        double prev_nf = 1e-4, prev_F = eval_F(prev_nf, eps_f);
        bool found = false;
        double max_root = -1.0;
        for (int i = 1; i < M; ++i) {
            double nf = 1e-4 + (0.9998 - 1e-4) * (static_cast<double>(i) / M);
            double cur_F = eval_F(nf, eps_f);
            if (prev_F * cur_F <= 0.0) {
                double a = prev_nf, b = nf, fa = prev_F;
                for (int it = 0; it < 80; ++it) {
                    double m = 0.5 * (a + b);
                    double fm = eval_F(m, eps_f);
                    if (fa * fm <= 0.0) b = m;
                    else { a = m; fa = fm; }
                }
                double r = 0.5 * (a + b);
                if (r > max_root) { max_root = r; nf_best = r; found = true; }
            }
            prev_nf = nf; prev_F = cur_F;
        }
        if (!found) return eps_f < 0.0 ? 0.9999 : 0.0001;
        return nf_best;
    };

    std::vector<SBPoint> pts;
    const double h = 1e-4;
    for (double ef : eps_list) {
        double nf = solve_one(ef);
        double nf_p = solve_one(ef + h);
        double nf_m = solve_one(ef - h);
        double chi_v = -(nf_p - nf_m) / (2.0 * h);
        double tdelta = Delta_eV * (1.0 - nf);
        double te = tdelta / std::tan(kPi * nf / static_cast<double>(N));
        double tk_eV = std::sqrt(te * te + tdelta * tdelta); // exact Abrikosov-Suhl scale T_K = tdelta / sin(pi*nf/N)
        pts.push_back({ef, nf, tk_eV * eV_to_K, chi_v, tk_eV / Delta_SO_eV});
    }
    return pts;
}

// =========================================================================
// Module C: 2D Matsubara Linearized Eliashberg Solver
// Channels:
//   0 = d_{x^2-y^2} (spin-singlet, even-parity, sign-changing under Q=(pi,pi))
//   1 = p_x         (spin-triplet, odd-parity, boosted by FM q->0 fluctuations)
//   2 = ext-s (A1g) (spin-singlet, driven by attractive CVF kernel chi_v(q, iw))
// Model susceptibility (normalized dimensionless):
//   chi_AF(q, wm) = 1 / [delta_AF + 0.5*(2 + cos qx + cos qy) + |wm|/w_s]
//   chi_FM(q, wm) = 1 / [delta_FM + 0.5*(2 - cos qx - cos qy) + |wm|/w_s]
//   chi_CVF(q, wm) = 1 / [eta_v + 0.5*(2 - cos qx - cos qy) + |wm|/w_v]
// Note:
//   Singlet pairing vertex: V_s = + (3/2) g_s (w_AF chi_AF + w_FM chi_FM) - g_v chi_CVF
//     (repulsive spin-fluctuation, attractive valence-fluctuation! Monthoux-Lonzarich / Miyake-Watanabe)
//   Triplet pairing vertex: V_t = - (1/2) g_s (w_AF chi_AF + w_FM chi_FM) - g_v chi_CVF
//     (attractive for FM q->0 spin fluctuations, repulsive for AFM Q=(pi,pi)!)
//   Normal self-energy (mass renormalization Z_n):
//     Sigma(i*w_n) = -i * pi * T * sum_m [ (3/2) g_s <w_AF chi_AF + w_FM chi_FM> + g_v <chi_CVF> ] * sgn(w_m)
// Linearized Eliashberg eigenvalue problem on positive Matsubara frequencies n = 0..N_w-1
// (using even-frequency symmetry phi_{-n-1} = phi_n; pairing channel projection f_c(theta)):
//   lambda_c * phi_n = (pi * T / |w_n| Z_n) * sum_{m=0}^{N_w-1} K_c(n, m) * phi_m
// with impurity scattering Gamma_imp (nonmagnetic pair-breaking):
//   Z_n -> Z_n + Gamma_imp / |w_n|  (for d-wave and p-wave where <f_c> = 0),
//   and for extended-s (non-zero <f_c>) Anderson theorem protects the uniform part.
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
    // Discretized circular Fermi surface at k_F = 2.0 rad/a (nested-like Q=(pi,pi) span)
    const double kF = 2.22;
    std::vector<double> kx(N_fs), ky(N_fs);
    std::vector<double> fd(N_fs), fp(N_fs), fs(N_fs);
    for (int i = 0; i < N_fs; ++i) {
        double th = 2.0 * kPi * (static_cast<double>(i) + 0.5) / static_cast<double>(N_fs);
        kx[i] = kF * std::cos(th);
        ky[i] = kF * std::sin(th);
        fd[i] = std::cos(2.0 * th);
        fp[i] = std::cos(th);
        fs[i] = 1.0; // uniform s-wave (CVF-dominated channel)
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

    // Precompute angle-averaged projections for integer frequency difference l = |n - m| and sum l = n + m + 1
    // max l = 2*N_w - 1
    const int Lmax = 2 * N_w;
    std::vector<double> Vz(Lmax, 0.0);
    std::vector<double> Kd(Lmax, 0.0), Kp(Lmax, 0.0), Ks(Lmax, 0.0);

    // Precompute q-dependent static parts on (i, j)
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

                // Normal self-energy kernel (positive)
                double vz_ij = 1.5 * g_s * chi_spin + g_v * chi_cvf;
                // Pairing kernels (positive => attractive in channel c):
                // phi_n = -(pi*T) sum V_pair * phi_m / (|wm|*Zm)
                // singlet: V_s = +1.5*g_s*chi_spin - g_v*chi_cvf  => -V_s = -1.5*g_s*chi_spin + g_v*chi_cvf
                // triplet: V_t = -0.5*g_s*chi_spin - g_v*chi_cvf  => -V_t = +0.5*g_s*chi_spin + g_v*chi_cvf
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

    // Normal self-energy Z_n at positive Matsubara frequencies w_n = (2n+1) pi T:
    // Using exact antisymmetric sum: |w_n| Z_n = |w_n| + pi*T * (Vz[0] + 2 * sum_{l=1}^{n} Vz[l])
    // (exact cancellation of symmetric tails m >= 0 and m < 0!).
    std::vector<double> wZ_clean(N_w, 0.0);
    for (int n = 0; n < N_w; ++n) {
        double wn = (2.0 * n + 1.0) * kPi * T;
        double s = Vz[0];
        for (int l = 1; l <= n; ++l) s += 2.0 * Vz[l];
        wZ_clean[n] = wn + kPi * T * s;
    }
    double Z0 = wZ_clean[0] / (kPi * T);

    // Build symmetric-like kernel and extract dominant real eigenvalue by power iteration
    // (Wait: for sign-indefinite kernels like d-wave with repulsion, start from positive vector
    //  and use shifted/Rayleigh check to find the largest POSITIVE real eigenvalue.)
    auto max_pos_eig = [&](const std::vector<double>& K, double g_imp_ch) {
        std::vector<double> M(N_w * N_w, 0.0);
        for (int n = 0; n < N_w; ++n) {
            for (int m = 0; m < N_w; ++m) {
                int l1 = std::abs(n - m);
                int l2 = n + m + 1;
                double denom = wZ_clean[m] + g_imp_ch;
                M[n * N_w + m] = (kPi * T / denom) * (K[l1] + K[l2]);
            }
        }
        // Symmetrize via similarity transformation D^{-1/2} A D^{1/2} with D_m = wZ[m] + g_imp
        // so the matrix S_{nm} = (pi*T) (K[l1]+K[l2]) / sqrt(denom_n * denom_m) is REAL SYMMETRIC!
        std::vector<double> S(N_w * N_w, 0.0);
        for (int n = 0; n < N_w; ++n) {
            double dn = std::sqrt(wZ_clean[n] + g_imp_ch);
            for (int m = 0; m < N_w; ++m) {
                double dm = std::sqrt(wZ_clean[m] + g_imp_ch);
                int l1 = std::abs(n - m);
                int l2 = n + m + 1;
                S[n * N_w + m] = kPi * T * (K[l1] + K[l2]) / (dn * dm);
            }
        }
        // Exact Jacobi eigendecomposition for real symmetric matrix S (guaranteed all real eigenvalues, zero power-iter miss!)
        std::vector<double> A = S;
        for (int sweep = 0; sweep < 60; ++sweep) {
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

// Find critical temperature T_c where max_pos_eig(T_c) = 1.0 by bisection (returns 0 if < T_floor).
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
        double mid = std::sqrt(lo * hi); // geometric bisection over decades!
        if (eval_lam(mid) >= 1.0) lo = mid;
        else hi = mid;
    }
    return std::sqrt(lo * hi);
}

// =========================================================================
// Module D: Synthetic heavy-fermion catalog Monte Carlo + Ablations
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
        // Superconducting dome centered near QCP g_c; asymmetric cutoff
        double dome = std::exp(-0.5 * dist * dist);
        if (dome < 1e-4) continue;

        bool is_fm = (U01(rng) < fm_prob);
        // Intrinsic T_c scale: ~ 0.002 * D_scale * dome; FM triplet has ~0.25x lower T_c and higher disorder sensitivity
        double tc0 = (is_fm ? 0.0005 : 0.0020) * D_scale_K * dome;
        // Add material variability (log-normal factor sigma = 0.7)
        tc0 *= std::exp(0.7 * N01(rng));
        // Abrikosov-Gor'kov impurity suppression: disorder ~ gamma_imp_rel * (1 + p_neg_penalty)
        // expressed in units of k_B * T_c0(Ce median) = 0.002 * 1000 K? No, fixed lab impurity rate Gamma_lab!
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
    js << "  \"schema\": \"pc2067-production/1\",\n";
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
    js << "],\n    \"dln_g_dP_Ce_at_0_per_GPa\": " << don.dln_g_dP_ce_at_0 << ",\n";
    js << "    \"dln_g_dP_Yb_at_0_per_GPa\": " << don.dln_g_dP_yb_at_0 << ",\n";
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

    // Module B: Slave-boson mean-field Ce vs Yb (sweeping physical n_f in [0.45, 0.98])
    // Note Hartree shift U_fc*(n_tot - n_f) ~ +0.15..+0.30 eV at n_tot=1.5, U_fc=0.30 eV
    std::vector<double> eps_ce, eps_yb;
    for (int i = 0; i <= 20; ++i) {
        eps_ce.push_back(-1.25 + 0.04 * i);   // [-1.25, -0.45] eV -> n_f ~ 0.97 -> 0.44
        eps_yb.push_back(-0.46 + 0.011 * i);  // [-0.46, -0.24] eV -> n_f ~ 0.99 -> 0.50 (with U_fc=0.30)
    }
    auto sb_ce = solve_slave_boson_sweep(6, 0.10, 2.0, 0.30, 0.28, eps_ce);
    auto sb_yb = solve_slave_boson_sweep(8, 0.01, 1.0, 0.30, 1.30, eps_yb);
    auto dump_sb = [&](const std::string& label, const std::vector<SBPoint>& v) {
        js << "    \"" << label << "\": [\n";
        for (size_t i = 0; i < v.size(); ++i) {
            js << "      {\"eps_f_eV\": " << v[i].eps_f_eV
               << ", \"n_f\": " << v[i].n_f
               << ", \"T_K_K\": " << v[i].T_K_K
               << ", \"chi_v_per_eV\": " << v[i].chi_v_per_eV
               << ", \"TK_over_DeltaSO\": " << v[i].ratio_TK_over_DeltaSO
               << "}" << (i + 1 < v.size() ? "," : "") << "\n";
        }
        js << "    ]";
    };
    js << "  \"module_B_slave_boson\": {\n";
    dump_sb("Ce_N6_Delta0p10", sb_ce);
    js << ",\n";
    dump_sb("Yb_N8_Delta0p01", sb_yb);
    js << "\n  },\n";

    // Module C: 2D Matsubara Eliashberg solver
    js << "  \"module_C_eliashberg\": {\n";
    js << "    \"N_fs\": " << N_fs_prod << ", \"N_w\": " << N_w_prod << ",\n";
    // C1: AFM -> FM crossover sweep (fixed T = 0.010, g_s = 1.6, delta = 0.15, w_s = 0.5)
    js << "    \"afm_fm_crossover\": [\n";
    const int n_fm_pts = smoke ? 7 : 17;
    double fm_cross_ratio = -1.0;
    double prev_dp = 0.0, prev_r = 0.0;
    for (int i = 0; i < n_fm_pts; ++i) {
        double r = (smoke ? 0.5 : 0.2) * i; // w_FM / w_AF in [0, 3.2]
        auto eo = solve_eliashberg(N_fs_prod, N_w_prod, 0.010, 1.0, r, 1.6, 0.15, 0.15, 0.5,
                                   0.0, 0.2, 0.5, 0.0, false);
        double dp = eo.lambda_d - eo.lambda_p;
        if (i > 0 && prev_dp > 0.0 && dp <= 0.0 && fm_cross_ratio < 0.0) {
            fm_cross_ratio = prev_r + (r - prev_r) * prev_dp / (prev_dp - dp);
        }
        prev_dp = dp; prev_r = r;
        js << "      {\"wFM_over_wAF\": " << r
           << ", \"lambda_d\": " << eo.lambda_d
           << ", \"lambda_p\": " << eo.lambda_p
           << ", \"lambda_s\": " << eo.lambda_s
           << ", \"Z0\": " << eo.Z0
           << "}" << (i + 1 < n_fm_pts ? "," : "") << "\n";
    }
    js << "    ],\n";
    js << "    \"fm_over_af_singlet_triplet_crossing\": " << fm_cross_ratio << ",\n";

    // C2: Pure AFM d-wave vs FM+AFM triplet T_c/w_s (both moderate g_s=1.8 and strong g_s=3.6!)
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

    // C3: Valence-fluctuation softness eta_v sweep (s-wave vs d-wave competition)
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

    // C4: Impurity scattering sweep (d-wave vs p-wave vs CVF s-wave)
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

    // C5: Explicit (N_fs, N_w) convergence table at (T=0.010, w_AF=1, w_FM=0.6, g_s=1.6)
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
    js << "    ]\n  },\n";

    // Module D: Abrikosov-Gor'kov curve + MC synthetic catalog + counterfactual ablations
    js << "  \"module_D_ag_and_mc\": {\n";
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
