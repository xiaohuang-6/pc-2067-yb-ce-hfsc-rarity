# PC-2067 Mathematical Proofs, Numerical Results, and Primary-Source Audit (revision-2)

**Problem:** [PC-2067](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2067) (`PC-002067`) — *"Rarity of ambient-pressure heavy-fermion superconductivity in Yb intermetallics compared with Ce."*

**Classification:** **Partial result** (does not prove an ab initio theorem predicting $T_c$ across all Ce/Yb intermetallics, does not rule out undiscovered ambient-pressure Yb heavy-fermion superconductors below current cryogenic floors, does not establish an empirical population Bayes factor between `M_scale` and `M_prev` from assumed cohort sizes, does not empirically rank intrinsic causes without independent constraints on sample suppression, selection, and screening depth, and does not assign a pairing symmetry to $\mathrm{YbRh}_2\mathrm{Si}_2$ from a 2D circular-FS model).

---

## 1. Executive Synthesis & Bounded Conclusions

Our `revision-2` analysis separates **exact model theorems**, **sourced empirical counts and denominator-free shifts**, and **non-empirical hypothetical scenarios**:

1. **Empirical shift (strictly without assumed-cohort Bayes-factor claims):** Once both families are held to the **same** strict bulk thermodynamic criterion ($\Delta C$ jump and/or substantial Meissner volume fraction), **both** $\mathrm{CeNi}_2\mathrm{Ge}_2$ and $\mathrm{YbRh}_2\mathrm{Si}_2$ are separated into `incipient_or_heterogeneous_ambient`, leaving `9` strict-bulk Ce ambient-pressure HFSCs vs. `1` strict-bulk Yb ambient-pressure HFSC ($\beta\text{-YbAlB}_4$, $80\,\mathrm{mK}$). The denominator-free conditional $T_c$ ratio (vs. Ce bulk geometric mean $0.5453\,\mathrm{K}$) is **`0.1467`** ($\beta\text{-YbAlB}_4$ only) and **`0.0201–0.0461`** when percolative $\mathrm{YbRh}_2\mathrm{Si}_2$ (`1.5–7.9 mK`) is included separately. Strictly among known HFSCs (no convenience-control denominator), the **pressure-only** fractions are **`15/24` (`62.5%`, Ce) vs. `0/1` (`0.0%`, Yb)** strict bulk (Fisher two-sided $p = 0.400$; **ambient-pressure** fractions: `9/24` vs. `1/1`), and **`15/25` (`60.0%`, Ce) vs. `0/2` (`0.0%`, Yb)** incl. heterogeneous ($p = 0.188$; **ambient-pressure** fractions: `10/25` vs. `2/2`). Because our sourced catalog lists only **`7` Yb controls measured down to `20 mK`** (plus `1` at `40 mK` and `1` at `340 mK`) rather than an exhaustive outcome-independent survey, we **remove** all assumed-cohort Bayes-factor claims (such as `5.18` at `30/30 @ 20 mK`, which shifts to `1.38` at `10/10 @ 20 mK`, `28.3` at `100/100 @ 20 mK`, and `0.341` at `30/30 @ 10 mK`) from the empirical conclusions and present them solely as **hypothetical scenarios** in Section 7.3.
2. **Exact theoretical mechanisms (model-level):** We prove the canonical electron–hole map preserving $+U_{fc} n_h n_{\tilde c}$ while reversing $\partial|\epsilon|/\partial P$, the exact **regularized** finite-$U$ Schrieffer–Wolff pressure derivative, the Doniach Lambert-$W_{-1}$ crossing and exact de Gennes ratio $9/5$, the exact $T=0$ Read–Newns variational free energy $E_{\rm RN}(n_f)$ locating the thermodynamic Maxwell FOVT separately from spinodal branch loss, the 2D AFM+FM harmonic crossing $3 a_2 / b_1$, and the Abrikosov–Gor'kov limit $\Gamma_c/(k_B T_{c0}) = \pi/(2e^{\gamma_E})$.
3. **Illustrative simulations:** Our 200,000-sample Monte Carlo ablations and 2D Matsubara Eliashberg sweeps illustrate *assumed-parameter* scenarios (e.g., how scale compression, FM admixture, and AG pair-breaking interact nonlinearly within the chosen toy parameters) — they do **not** provide an empirically constrained ranking of intrinsic mechanisms in nature.

---

## 2. Theorem 1 — Particle–Hole Map and Exact Regularized Pressure-Inversion Derivative

For $H_{\rm loc} = \epsilon_f n_f + \frac{U}{2} n_f(n_f - 1) + U_{fc} n_f n_c$ (`arXiv:0910.3110v1`, `arXiv:1009.5757v1` Eq. (1), `arXiv:1202.1862v1` Eq. (1)), the canonical map $n_f = 2 - n_h$, $n_c = 2 - n_{\tilde c}$ gives (SymPy residual `0`):
$$H_{\rm loc}^{(h)} = (2\epsilon_f + U + 4 U_{fc}) - (\epsilon_f + U + 2 U_{fc}) n_h + \frac{U}{2} n_h(n_h - 1) - 2 U_{fc} n_{\tilde c} + U_{fc} n_h n_{\tilde c}.$$
Thus $+U_{fc} n_h n_{\tilde c}$ is invariant while the volume coupling flips sign (Shannon 1976 CN=8, 80-dps `mpmath.iv`): $\mathrm{Ce}^{3+}(1.143\,\text{\AA})\to\mathrm{Ce}^{4+}(0.97\,\text{\AA})$, $\Delta V/V = -0.38881$; $\mathrm{Yb}^{2+}(1.14\,\text{\AA})\to\mathrm{Yb}^{3+}(0.985\,\text{\AA})$, $\Delta V/V = -0.35495$.

**Asymptotic ($|\epsilon|\gg\Delta$) vs. exact regularized Schrieffer–Wolff derivatives (both SymPy residual `0`):**
- Asymptotic $g = \frac{\Delta}{\pi}(\epsilon^{-1} + (U-\epsilon)^{-1})$:
  $$\frac{d\ln g}{dP} = \alpha_\Delta - \frac{U - 2\epsilon}{\epsilon(U - \epsilon)}\frac{d\epsilon}{dP}.$$
- **Exact regularized** $g_{\rm reg}(P) = \frac{\Delta(P)}{\pi}\left[r_1^{-1} + r_2^{-1}\right]$ with $r_1 = \sqrt{\epsilon^2+\Delta^2}$, $r_2 = \sqrt{(U-\epsilon)^2+\Delta^2}$, $S = r_1^{-1}+r_2^{-1}$:
  $$\frac{d\ln g_{\rm reg}}{dP} = \alpha_\Delta\!\left[1 - \frac{\Delta^2}{S}\!\left(\frac{1}{r_1^3}+\frac{1}{r_2^3}\right)\right] + \frac{\beta}{S}\!\left(-\frac{\epsilon}{r_1^3}+\frac{U-\epsilon}{r_2^3}\right).$$

For the C++17 sweep ($\Delta_{\rm Ce}=0.15\,\mathrm{eV}, \epsilon_{\rm Ce}=0.300\,\mathrm{eV}, \beta_{\rm Ce}=-0.050\,\mathrm{eV/GPa}$; $\Delta_{\rm Yb}=0.015\,\mathrm{eV}, \epsilon_{\rm Yb}=0.014\,\mathrm{eV}, \beta_{\rm Yb}=+0.0025\,\mathrm{eV/GPa}$; $U=6.0\,\mathrm{eV}, \alpha_\Delta=0.08\,\mathrm{GPa^{-1}}$), the asymptotic limit is **invalid for Yb** ($\epsilon_0/\Delta_0 = 0.933$):

| Species | Regularized $d\ln g_{\rm reg}/dP\,(0)$ ($\mathrm{GPa^{-1}}$) | Central FD ($\mathrm{GPa^{-1}}$) | Asymptotic $|\epsilon|\gg\Delta$ ($\mathrm{GPa^{-1}}$) | `0–12 GPa` variation |
| --- | --- | --- | --- | --- |
| Ce | **`+0.190325`** | `+0.190325` (`4.02e-11` diff) | `+0.237895` | `+124.94%` ($P_c = 2.012\,\mathrm{GPa}$) |
| Yb | **`-0.045459`** | `-0.045459` (`4.86e-11` diff) | `-0.098154` | `12.12%` (`0.2052–0.2335`, no crossing) |

Max C++17 vs. 80-dps `mpmath` analytical error on the regularized slopes: **`2.20941e-13`**.

---

## 3. Theorem 2 — Exact Doniach Lambert-$W_{-1}$ Crossing and de Gennes Factors

For $c_K e^{-1/(Ng)} = c_R g^2$ on $0 < g < 1/(2N)$, $g_c(N) = -1/[2N\,W_{-1}(-\sqrt{c_R/c_K}/(2N))]$ with $dg_c/dN = -g_c/[N(1-2Ng_c)] < 0$ (SymPy residual `0`). Exact Landé and de Gennes factors give $g_J^{\rm Ce}=6/7$, $\mathcal{G}_{\rm Ce}=5/28$; $g_J^{\rm Yb}=8/7$, $\mathcal{G}_{\rm Yb}=9/28$, ratio `9/5 = 1.8`. Max C++17 vs. 80-dps `mpmath.lambertw(k=-1)` error: **`4.35414e-13`**.

| $N$ | $g_c^{\rm Ce}$ ($c_R=1$) | $T_{\rm QCP}^{\rm Ce}/D$ | $g_c^{\rm Yb}$ ($c_R=9/5$) | $T_{\rm QCP}^{\rm Yb}/D$ |
| --- | --- | --- | --- | --- |
| 2 | 0.116101 | 0.013480 | 0.167384 | 0.050431 |
| 4 | 0.038324 | 0.001469 | 0.044271 | 0.003528 |
| 6 | 0.021775 | 0.000474 | 0.024360 | 0.001068 |
| 8 | 0.014845 | 0.000220 | 0.016367 | 0.000482 |
| 14 | 0.007249 | 0.000053 | 0.007842 | 0.000111 |

---

## 4. Theorem 3 — Large-$N$ Read–Newns Variational Free Energy Across All Branches

In the large-$D$ flat-band limit with $\tilde\Delta = (1 - n_f)\Delta$, $\tilde\epsilon_f = \tilde\Delta\cot(\pi n_f/N)$, and $T_K = \tilde\Delta/\sin(\pi n_f/N)$, the exact $T=0$ variational energy per site is:
$$E_{\rm RN}(n_f; \epsilon_f) = -\frac{N}{\pi}\tilde\Delta\!\left(1 + \ln\frac{D}{T_K}\right) + \epsilon_f n_f + U_{fc} n_f\!\left(n_{\rm tot} - \frac{c_H}{2} n_f\right),$$
where $c_H = 1$ gives fixed-bath $\epsilon_f^{\rm eff} = \epsilon_f + U_{fc}(n_{\rm tot} - n_f)$ and $c_H = 2$ gives canonical constant-$n_{\rm tot}$ $\epsilon_f^{\rm eff} = \epsilon_f + U_{fc}(n_{\rm tot} - 2 n_f)$. SymPy verifies identically that $\frac{dE_{\rm RN}}{dn_f} + F_{\rm RN}(n_f) = 0$ (residual `0`), so every stable local minimum satisfies $F_{\rm RN}(n_f) = 0$ and $F_{\rm RN}'(n_f) < 0$.

Scanning `[1e-4, 0.9998]` plus a geometric `log(1 - n_f)` tail down to `1 - n_f = 1e-11`, Module B finds **all** stable local minima and selects the global minimum of $E_{\rm RN}$ (distinguishing the thermodynamic Maxwell first-order valence transition $E_{\rm hi} = E_{\rm lo}$ from spinodal loss of the metastable high-$n_f$ branch):

| Case ($U_{fc}=0.30\,\mathrm{eV}, n_{\rm tot}=1.5$) | Bistable? | Spinodal $\epsilon_f^{\rm lo}$ (eV) | **Maxwell FOVT $\epsilon_f^{\rm FOVT}$ (eV)** | Spinodal $\epsilon_f^{\rm hi}$ (eV) | Jump $(n_{f,\rm hi} \to n_{f,\rm lo})$ at FOVT | $T_K$ jump (K) |
| --- | --- | --- | --- | --- | --- | --- |
| Ce ($N=6, \Delta=0.10, D=2.0, c_H=1$) | **No** | — | — | — | Smooth crossover (`0.969 -> 0.420`) | `74.6 -> 3085` |
| Yb ($N=8, \Delta=0.01, D=1.0, c_H=1$) | **Yes** | `-0.37530` | **`-0.35322`** | `-0.32635` | `0.9848 -> 0.2150` | `4.68 -> 1080` |
| Yb ($N=8, \Delta=0.01, D=1.0, c_H=2$) | **Yes** | `-0.28925` | **`-0.18303`** | `-0.04700` | `0.99992 -> 0.0936` | `0.024 -> 2862` |

In both Yb models, the old `max_root` strategy remained trapped on the metastable high-$n_f$ branch for `0.027 eV` ($c_H=1$) or `0.136 eV` ($c_H=2$) beyond the true thermodynamic Maxwell transition! (Note: finite-bandwidth $O(T_K/D)$ corrections shift $E_{\rm lo}$ by $\sim 1.8\,\mathrm{meV}$ at $\epsilon_f = -0.35\,\mathrm{eV}$.) Audit of `arXiv:0910.3110v1` p. 4: Flouquet & Harima's $1 - 1/6 = 0.8333$ matches `0.84` (`CALC-09`: PASS), whereas exact Read–Newns yields `n_f ~ 0.66`.

---

## 5. Theorem 4 — 2D Eliashberg Direct Crossing, Separate $T_c$ Convergence, and AG Limits

### 5.1 Harmonic crossing & direct bisection convergence
The circular-FS harmonic projection gives $K_d = \frac{3}{4} w_{\rm AF} a_2$, $K_p = \frac{1}{4} w_{\rm FM} b_1$, crossing at $(w_{\rm FM}/w_{\rm AF})_* = 3 a_2 / b_1$ (SymPy residual `0`). In the full 2D Matsubara linearized Eliashberg solver (`T = 0.010, w_AF = 1.0, g_s = 1.6, delta = 0.15, w_s = 0.5`), **direct bisection** on $\lambda_d(r) - \lambda_p(r) = 0$ (residual `3.00e-13`) replaces the coarse `dr = 0.2` linear interpolation (`0.7741`):

| $(N_{\rm fs}, N_\omega)$ | $r_{\rm cross} = (w_{\rm FM}/w_{\rm AF})_*$ | $\lambda_d = \lambda_p$ at cross | $Z_0$ at cross | Note |
| --- | --- | --- | --- | --- |
| `(16, 8)` | 0.749094 | 0.009067 | 6.81525 | coupled |
| `(24, 12)` | 0.760081 | 0.010087 | 6.83093 | coupled |
| `(32, 16)` | 0.763852 | 0.010582 | 6.84253 | coupled |
| `(40, 20)` | **0.765979** | 0.010874 | 6.84990 | production |
| `(48, 24)` | 0.767301 | 0.011056 | 6.85453 | coupled |
| `(64, 32)` | **0.768752** | 0.011256 | 6.85962 | coupled (`+0.19%` vs `48,24`) |
| `(64, 20)` | 0.765980 | 0.010874 | 6.84989 | `N_fs` converged to `7.1e-7`! |
| `(40, 40)` | **0.769451** | 0.011351 | 6.86208 | `N_w` drift `+0.45%` vs `40,20` |

### 5.2 Separate $T_c / (2w_s)$ convergence (Matsubara cutoff $\Omega_{\max} = (2 N_\omega - 1)\pi T_c$)
Checking $T_c$ separately exposes that `N_w = 20` had an **under-resolved frequency cutoff** ($\Omega_{\max} = 0.214 < w_s = 0.5$) for `Ce_like_AFM_d_wave` (`g_s = 1.8`), underestimating $T_c$ by **`14.8%`** relative to `(40, 100)`:

| $(N_{\rm fs}, N_\omega)$ | `Ce_AFM_d (1.8)` | $\Omega_{\max}$ | `Ce_AFM_d (3.6)` | $\Omega_{\max}$ | `CVF_s` | $\Omega_{\max}$ | `Yb_FM_p (3.6)` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `(24, 12)` | 0.001319 | 0.095 | 0.002627 | 0.190 | 0.05879 | 4.25 | `< 1e-4` |
| `(40, 20)` | 0.001744 | 0.214 | 0.003015 | 0.369 | 0.05988 | 7.34 | `< 1e-4` |
| `(64, 20)` | 0.001744 | 0.214 | 0.003015 | 0.369 | 0.05988 | 7.34 | `< 1e-4` |
| `(40, 40)` | 0.001977 | 0.491 | 0.003207 | 0.796 | 0.06042 | 14.99 | `< 1e-4` |
| `(40, 64)` | 0.002029 | 0.809 | 0.003243 | 1.294 | 0.06054 | 24.15 | `< 1e-4` |
| `(40, 80)` | 0.002040 | 1.019 | 0.003251 | 1.624 | 0.06057 | 30.25 | `< 1e-4` |
| `(40, 100)` | **0.002046** | **1.279** | **0.003255** | **2.035** | **0.06058** | **37.88** | `< 1e-4` |

Last-step drift `(40, 80) -> (40, 100)`: `0.32%` (`Ce_AFM_d 1.8`), `0.12%` (`Ce_AFM_d 3.6`), `0.031%` (`CVF_s`). **Scope caution:** Because this solver uses a 2D isotropic Fermi circle with phenomenological AFM/FM/CVF kernels (omitting 3D DFT+DMFT Fermi surfaces, spin-orbit coupling, and AFM1/AFM2 electro-nuclear order), it illustrates the generic 3:1 singlet–triplet vertex-to-mass asymmetry and does **not** identify or attribute a pairing state to $\mathrm{YbRh}_2\mathrm{Si}_2$.

### 5.3 Exact Abrikosov–Gor'kov identity & Nguyen et al. (2021) audit
$\Gamma_c/(k_B T_{c0}) = \pi/(2e^{\gamma_E}) = 0.881938494431\ldots$, $\rho_c = 1/(4e^{\gamma_E}) = 0.140364870892\ldots$ (max C++17 error `3.97113e-13`; $\psi(1/2)$ check `4.94e-82`). Drude/WHH checks on `arXiv:2106.14849v1` Table 2 pass within `1.9%` (`CALC-04..07`): natural $\mathrm{YbRh}_2\mathrm{Si}_2$ ($T_c = 7.9\,\mathrm{mK}$, $\rho_0 = 1.19$ vs. $\rho_0^{\rm AG,max} = 1.995\,\mu\Omega\,\mathrm{cm}$) and $^{174}\mathrm{YbRh}_2\mathrm{Si}_2$ ($I=0$, $T_c = 3.4\,\mathrm{mK}$, $\rho_0 = 0.55$ vs. $\rho_0^{\rm AG,max} = 1.056\,\mu\Omega\,\mathrm{cm}$).

---

## 6. Nuclear Hyperfine Energy Audit (`arXiv:2502.06420v1` Sec. 4.1)

Natural Ce: `0%` $I\neq 0$. Natural Yb: `30.189%` IUPAC ($^{171}\mathrm{Yb}$ `14.086%`, $^{173}\mathrm{Yb}$ `16.103%`, vs. `30.3%` in `arXiv:1707.03006v1`; `CALC-08` PASS).
- Eq. (S26): $F_{\rm AFM2} = -3.5539 + 1.1762 + 0.0733 = \mathbf{-2.3045\,\mathrm{mJ/mol}}$ (vs. `-3 mJ/mol`, `23.2%`; `CALC-01` PASS within `0.25`).
- Eq. (S27): $T_F = R/1.65 = \mathbf{5.039\,\mathrm{K}}$ (vs. `5 K`, `0.78%`; `CALC-02` PASS).
- Eq. (S28): $F_{\rm BCS} = -\frac{3}{4\pi^2}\gamma\Delta^2 = \mathbf{-12.5385\,\mu\mathrm{J/mol}}$ at $\Delta = 10\,\mathrm{mK}$ (vs. printed `-1 uJ/mol`, **`12.5x` discrepancy**; `CALC-03` **DISCREPANCY**; weak-coupling at $T_c=5\,\mathrm{mK}$ gives `-9.753 uJ/mol`, and $|F_{\rm BCS}| \ll |F_{\rm AFM2}|$ remains valid at `183.8x`). Hyperfine–BCS crossover: $T_c^* = 76.9\,\mathrm{mK}$.

---

## 7. Symmetric Bulk Criteria, Percolation, Measured Censoring, and Outcome-Independent Statistics

### 7.1 Symmetric bulk vs. heterogeneous/percolative classification
- **Criterion A (strict bulk thermodynamic, applied equally to Ce and Yb):** $\Delta C$ jump and/or substantial Meissner volume. **Ce = `9`** (`CeCu2Si2`, `CeCoIn5`, `CeIrIn5` at bulk `0.40 K` [not resistive `1.20 K`], `Ce2CoIn8`, `CePt3Si`, `Ce2PdIn8`, `Ce3PdIn11`, `Ce3PtIn11`, `CeRh2As2`); **Yb = `1`** ($\beta\text{-YbAlB}_4$, $80\,\mathrm{mK}$, full in-plane Meissner/shielding in Kuga et al. *PRL* **101**, 137004, 2008). Both $\mathrm{CeNi}_2\mathrm{Ge}_2$ and $\mathrm{YbRh}_2\mathrm{Si}_2$ are excluded from Criterion A.
- **Why $\mathrm{YbRh}_2\mathrm{Si}_2$ (`5 mK`) is analyzed separately (Levitin et al. `arXiv:2502.06420v1` Fig. 1):** Verbatim in Fig. 1B–D, $\operatorname{Re} Z$ drops below $R_0$ when superconducting regions appear and $\operatorname{Re} Z = 0$ signifies **percolation** of heterogeneous regions. In samples C and D, the $\operatorname{Im} Z(T)$ step at $T_A = 1.5\,\mathrm{mK}$ sits on zero resistance, whereas in **sample B resistance vanishes only at $T_A = 1.5\,\mathrm{mK}$**. No bulk $\Delta C$ jump at $5$ or $8\,\mathrm{mK}$ is reported, and Schuberth et al. (`1707.03006v1`) observed `< 3%` Meissner volume at $2\,\mathrm{mK}$ (`0.012 mT`). Under **Criterion B** (including heterogeneous/percolative transitions symmetrically for both families), we add `CeNi2Ge2` (`0.30 K`) and evaluate `YbRh2Si2` separately at all four reported temperatures: `1.5 mK` ($T_A$ percolation, Fig. 1B), `2.0 mK` (Schuberth shielding), `5.0 mK` (representative Fig. 1C–D $\operatorname{Re} Z = 0$), and `7.9 mK` (Nguyen et al. Table 2 transport).

### 7.2 Measured censoring limits (replacing assumed `50 mK` floors)
- **`YbT2Zn20` complete 6-member family** (Torikachvili et al., *PNAS* **104**, 9960, 2007, `cond-mat/0608422` Table I & Fig. 2): `Fe` ($\gamma=520$), `Co` (`7900`), `Ru` (`580`), `Rh` (`740`), `Os` (`580`), `Ir` (`540`) — **0/6** superconducting in transport down to **`20 mK`** (`0.020 K`). Specific heat reaches **`50 mK`** for `YbCo2Zn20` and **`400 mK`** for the other 5 (`0/1` and `0/5`).
- Other measured/reported controls: `YbIr2Si2` (`0.020 K` transport / `0.050 K` $C(T)$, Hossain 2005), `Yb2Pd2In` (`0.040 K`), `YbNi2B2C` (`0.340 K`, Yatskar et al. *PRB* **54**, R3772, 1996), `CeCu6` (`0.040 K`), `CeAl3` (`0.020 K`), `CeRu2Si2` (`0.020 K`). The remaining `6` Yb and `6` Ce controls whose primary PDFs were not opened for exact $T_{\min}$ are tagged `unverified_assumed_floor` and excluded from primary statistics (shown only in `left_censored_bayes_legacy_all_controls_sensitivity`).
- *Note on `Tsujii et al. (2003) cond-mat/0302325` Table 1:* selected for Fermi-liquid Kadowaki–Woods universality (excluding `CeCu2Si2`), so it is **not** an unbiased SC prevalence denominator.

### 7.3 Pressure-only split, denominator-free shift, and hypothetical assumed-cohort scenarios
- **Removed outcome-dependent denominator:** The earlier ratio `15 / (9 + 15 + 9)` vs. `0 / (2 + 0 + 13)` ($p = 0.00165$) mixed exhaustively collected SCs with a convenience non-SC control list and is discarded. Conditioned strictly on **known HFSCs**, the **pressure-only** fractions are **`15/24` (`62.5%`, Ce) vs. `0/1` (`0.0%`, Yb)** strict bulk (Fisher two-sided **$p = 0.400$**; **ambient-pressure** fractions are `9/24` vs. `1/1`), and **`15/25` (`60.0%`, Ce) vs. `0/2` (`0.0%`, Yb)** incl. heterogeneous (**$p = 0.188$**; **ambient-pressure** fractions are `10/25` vs. `2/2`). Raw counts (`15` vs. `0`) are striking, but the ratio is not statistically resolved at $n_{\rm Yb} = 1\text{–}2$.
- **Denominator-free conditional $T_c$ shift** (vs. Ce bulk geometric mean $0.5453\,\mathrm{K}$): `0.1467` ($\beta\text{-YbAlB}_4$ only); `0.0201` (`+1.5 mK`), `0.0232` (`+2.0 mK`), `0.0367` (`+5.0 mK`), `0.0461` (`+7.9 mK`).
- **Hypothetical scenario sensitivity — NOT empirical evidence:** Because the sourced catalog contains only **`7` Yb controls with a measured `20 mK` floor** (`6` $\mathrm{Yb}T_2\mathrm{Zn}_{20}$ + `YbIr2Si2`; plus `1` at `40 mK` and `1` at `340 mK`) and only `3` measured Ce controls, the assumed-cohort tables below treat unobserved compounds as non-detections at an assumed uniform floor (`20 mK` or `10 mK`). They are **strictly hypothetical sensitivity scenarios** (excluded from all empirical conclusions):

| Hypothetical $(N_{\rm Ce}, N_{\rm Yb})$ | Strict bulk `9` vs `1` @ `0.050 K` ($p_2$, OR) | Criterion B `10` vs `2` @ `0.002 K` ($p_2$, OR) |
| --- | --- | --- |
| `(10, 10)` | `0.00108` ($\infty$) | — |
| `(20, 20)` | `0.00836` (`15.5`) | `0.01381` (`9.0`) |
| `(30, 30)` | `0.01218` (`12.4`) | `0.02115` (`7.0`) |
| `(50, 50)` | `0.01566` (`10.8`) | `0.02775` (`6.0`) |
| `(100, 100)` | `0.01849` (`9.8`) | `0.03304` (`5.4`) |
| `(100, 50)` | `0.1657` (`4.8`) | `0.3385` (`2.7`) |
| `(50, 100)` | `0.000223` (`21.7`) | `0.000317` (`12.3`) |

| Hypothetical scenario (uniform assumed floor) | $\hat\alpha_{\rm MLE}$ (95% CI) | $\mathrm{BF}(M_{\rm scale}/M_0)$ | $\mathrm{BF}(M_{\rm prev}/M_0)$ | $\mathrm{BF}(M_{\rm scale}/M_{\rm prev})$ |
| --- | --- | --- | --- | --- |
| `(10,10) @ 20 mK` strict bulk ($\beta\text{-YbAlB}_4$ only) | `0.0228` | `1.42e+7` | `1.03e+7` | **`1.38`** |
| `(20,20) @ 20 mK` strict bulk | `0.0237` | `1433` | `454` | **`3.16`** |
| `(30,30) @ 20 mK` strict bulk | `0.0237` (`[0.0128, 0.0522]`) | `563` | `109` | **`5.18`** |
| `(50,50) @ 20 mK` strict bulk | `0.0247` (`[0.0128, 0.0567]`) | `327` | `32.9` | **`9.92`** |
| `(100,100) @ 20 mK` strict bulk | `0.0247` (`[0.0128, 0.0642]`) | `236` | `8.34` | **`28.3`** |
| `(30,30) @ 10 mK` strict bulk | **`0.1470`** | `37.0` | `109` | **`0.341`** *(favors $M_{\rm prev}$)* |
| `(100,50) @ 20 mK` strict bulk | `0.1245` (`[0.0185, 0.4690]`) | `35.7` | `0.40` | `89.1` |
| `(50,100) @ 20 mK` strict bulk | `0.0178` (`[0.0104, 0.0280]`) | `1.00e+6` | `1.25e+5` | `8.00` |
| `(30,30) @ 20 mK` `+ YbRh2Si2 @ 1.5 mK (T_A)` | `0.0144` (`[0.0074, 0.0258]`) | `5.32e+20` | `18.3` | `2.91e+19` |
| `(30,30) @ 20 mK` `+ YbRh2Si2 @ 2.0 mK (Schuberth)` | `0.0157` (`[0.0084, 0.0280]`) | `2.02e+19` | `18.3` | `1.11e+18` |
| `(30,30) @ 20 mK` `+ YbRh2Si2 @ 5.0 mK (Levitin perc.)` | `0.0193` (`[0.0108, 0.0345]`) | `9.09e+14` | `18.3` | `4.97e+13` |
| `(30,30) @ 20 mK` `+ YbRh2Si2 @ 7.9 mK (Nguyen)` | `0.0219` (`[0.0122, 0.0390]`) | `7.66e+12` | `18.3` | `4.19e+11` |
| Non-exhaustive meas. controls (`9` Yb, `3` Ce; `p_Ce=0.75`) strict bulk | `0.0280` (`[0.0144, 0.0591]`) | `6751` | `2047` | `3.30` |
| Non-exhaustive meas. **specific-heat** floors (`8` Yb: `0.05–0.40 K`; `p_Ce=0.30`) | `0.1245` (`[0.0390, 0.3974]`) | `112` | `0.52` | `214` |

*(Takeaway: across reasonable hypothetical cohort sizes and uniform floors, strict-bulk `BF(M_scale / M_prev)` swings from **`0.341`** [`30/30` at `10 mK`] to **`1.38`** [`10/10` at `20 mK`] to **`28.3`** [`100/100` at `20 mK`] — confirming that no empirical population Bayes factor between `M_scale` and `M_prev` can be claimed without an exhaustive outcome-independent survey with measured limits for every member.)*

### 7.4 Assumed illustrative Monte Carlo simulation scenarios (`N = 200,000`/scenario)
These runs depend on **assumed** illustrative parameters (not empirically constrained distributions of sample suppression, selection, or screening depth) and illustrate nonlinear synergy *within that assumed model only*:

| Assumed scenario | Intrinsic SC | Det. @ 0.3 K | Det. @ 0.05 K | Det. @ 0.02 K | Det. @ 0.002 K | Median $T_c$ (K) | FM Triplet Frac |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `Ce_baseline` | 0.8449 | 0.6589 | 0.8103 | 0.8350 | 0.8448 | 0.896 | 0.040 |
| `Yb_full_model` | 0.1015 | 0.0142 | 0.0798 | 0.0959 | 0.1015 | 0.113 | 0.028 |
| `Yb_only_scale_shift` | 0.5521 | 0.0731 | 0.4224 | 0.5134 | 0.5515 | 0.108 | 0.007 |
| `Yb_only_coupling_shift` | 0.4468 | 0.3072 | 0.4139 | 0.4363 | 0.4466 | 0.665 | 0.035 |
| `Yb_only_FM_competition` | 0.7743 | 0.5090 | 0.7307 | 0.7622 | 0.7741 | 0.532 | 0.394 |
| `Yb_only_disorder_vapor_press` | 0.8005 | 0.6412 | 0.7779 | 0.7950 | 0.8004 | 0.931 | 0.034 |

---

## 8. Primary-Source Audit & Honest Limitations

- **`data/primary_sources_audit.json` (`pc2067-source-audit/2`):** `11` `checked_by_calculation` (`10` `PASS`, `1` `DISCREPANCY` = Levitin Eq. (S28)) and `11` `manual_reading_only`. Zero hardcoded verdict booleans.
- **Limitations:** (1) We lack independent empirical constraints on sample suppression (matched RRR/cleanliness distributions), selection bias (exhaustive count of all synthesized Ce vs. Yb intermetallics), and screening depth (only `7` Yb controls in the catalog have a measured `20 mK` floor, and most non-SC controls lack published calorimetry below `0.4 K`). Consequently, we neither rank intrinsic causes empirically nor claim an empirical population Bayes factor between `M_scale` and `M_prev`. (2) Under the strict bulk criterion, only `1` Yb HFSC ($\beta\text{-YbAlB}_4$) is confirmed; hypothetical assumed-cohort `BF(M_scale / M_prev)` spans `0.341` (`30/30 @ 10 mK`) to `1.38` (`10/10 @ 20 mK`) to `28.3` (`100/100 @ 20 mK`). (3) The Eliashberg model is an idealized 2D circular-FS phenomenological calculation and does not determine $\mathrm{YbRh}_2\mathrm{Si}_2$'s pairing symmetry. (4) Read–Newns uses the large-$D$ flat-band limit ($O(T_K/D)$ shift $\sim 1.8\,\mathrm{meV}$ at $\epsilon_f = -0.35\,\mathrm{eV}$). (5) `Nature Physics 22, 713` returned HTTP `503` to bare `curl`; primary text/equations were read from `arXiv:2502.06420v1`.
