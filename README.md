# PC-2067: Rarity of Ambient-Pressure Heavy-Fermion Superconductivity in Yb vs. Ce Intermetallics

**Scope:** Strictly a **partial result** toward Physics Commons problem **PC-2067** (`PC-002067`): *"Rarity of ambient-pressure heavy-fermion superconductivity in Yb intermetallics compared with Ce."*

We do **not** prove an ab initio theorem predicting $T_c$ for every stoichiometric rare-earth intermetallic, do **not** rank intrinsic mechanisms empirically against extrinsic factors without independent constraints on sample suppression, selection bias, and screening depth, and do **not** attribute a pairing state to $\mathrm{YbRh}_2\mathrm{Si}_2$ from our idealized 2D Eliashberg toy model.

Instead, we provide five reproducible, machine-verified components (`SymPy 1.14.0`, 80-dps outward-rounded `mpmath.iv 1.4.1`, zero-dependency ISO C++17 engine `yb_ce_engine.cpp`, symmetric bulk/percolative catalog statistics with measured censoring limits and outcome-independent denominators, and a dynamic primary-source audit with zero hardcoded verdict booleans).

## Key Quantitative Findings (revision-1)

1. **Symmetric bulk criterion, $\mathrm{YbRh}_2\mathrm{Si}_2$ percolation audit, measured censoring limits, and outcome-independent denominators:** Applying the **same** strict bulk thermodynamic criterion ($\Delta C$ jump and/or substantial Meissner fraction) to **both** families excludes both $\mathrm{CeNi}_2\mathrm{Ge}_2$ and $\mathrm{YbRh}_2\mathrm{Si}_2$ (in Levitin et al. `arXiv:2502.06420v1` Fig. 1B–D, $\operatorname{Re} Z = 0$ signifies percolation of heterogeneous regions; sample B reaches zero resistance only at $T_A = 1.5\,\mathrm{mK}$ and no bulk $\Delta C$ jump is reported at $5$ or $8\,\mathrm{mK}$; Schuberth et al. report `< 3%` Meissner volume at $2\,\mathrm{mK}$), leaving `9` strict-bulk Ce HFSCs vs. `1` strict-bulk Yb HFSC ($\beta\text{-YbAlB}_4$, $T_c = 80\,\mathrm{mK}$, full in-plane Meissner/shielding in Kuga et al. *PRL* **101**, 137004, 2008). Using measured censoring limits from Torikachvili et al. (*PNAS* **104**, 9960, 2007, `cond-mat/0608422` Table I & Fig. 2), **all 6/6** $\mathrm{Yb}T_2\mathrm{Zn}_{20}$ compounds ($T = \mathrm{Fe, Co, Ru, Rh, Os, Ir}$, $\gamma = 520\text{–}7900\,\mathrm{mJ\,mol^{-1}\,K^{-2}}$) show no SC in transport down to **$20\,\mathrm{mK}$** (specific heat: $50\,\mathrm{mK}$ for $\mathrm{YbCo}_2\mathrm{Zn}_{20}$, $400\,\mathrm{mK}$ for the other 5), and $\mathrm{YbNi}_2\mathrm{B}_2\mathrm{C}$ reaches $0.34\,\mathrm{K}$ (Yatskar et al. 1996). Removing the outcome-dependent pressure denominator gives Fisher $p = 0.400$ (strict bulk `9/24` vs. `1/1`) and $p = 0.188$ (incl. heterogeneous `10/25` vs. `2/2`) among known HFSCs. Over outcome-independent external denominators `(N_Ce, N_Yb) = (30, 30)` at $T_{\min} = 20\,\mathrm{mK}$:
   - **Strict bulk ($\beta\text{-YbAlB}_4$ only):** $\hat\alpha = 0.0237$ (95% CI $[0.0128, 0.0522]$), $\mathrm{BF}(M_{\rm scale}/M_0) = 563$, and $\mathrm{BF}(M_{\rm scale}/M_{\rm prev}) = \mathbf{5.18}$ (moderate evidence, **not** $10^{14}$).
   - **Incl. percolative $\mathrm{YbRh}_2\mathrm{Si}_2$ separately:** $\hat\alpha = 0.0144$ (`1.5 mK` $T_A$, $\mathrm{BF}_{\rm scale/prev} = 2.91\times 10^{19}$), $0.0157$ (`2.0 mK`, $1.11\times 10^{18}$), $0.0193$ (`5.0 mK`, $4.97\times 10^{13}$), and $0.0219$ (`7.9 mK`, $4.19\times 10^{11}$).
   - **Denominator-free conditional $T_c$ shift:** $T_c^{\rm Yb}/T_c^{\rm Ce,gm} = 0.1467$ ($\beta\text{-YbAlB}_4$ only) and $0.0201\text{–}0.0461$ (incl. $\mathrm{YbRh}_2\mathrm{Si}_2$ across $1.5\text{–}7.9\,\mathrm{mK}$).
   - **Bounded interpretation:** Conclusions from catalog data are limited strictly to the observed $T_c$ shift conditional on the chosen criterion, denominator, and censoring floor; we do not rank intrinsic causes empirically without independent constraints on sample suppression, selection, and screening depth.
2. **Exact particle–hole map & corrected regularized Schrieffer–Wolff pressure slopes:** Under $n_f = 2 - n_h$, $n_c = 2 - n_{\tilde c}$, $+U_{fc} n_h n_{\tilde c}$ is invariant while $\partial|\epsilon|/\partial P$ reverses sign (Shannon 1976 CN=8: $\Delta V/V = -0.38881$ Ce vs. $-0.35495$ Yb). For our regularized sweep $g_{\rm reg}(P) = \frac{\Delta}{\pi}[(\epsilon^2+\Delta^2)^{-1/2}+((U-\epsilon)^2+\Delta^2)^{-1/2}]$, the **exact regularized** $P=0$ logarithmic slopes (SymPy residual `0`, cross-checked against 80-dps `mpmath` to `2.21e-13` and central FD to `< 5e-11`) are **`+0.190325 / GPa`** (Ce; asymptotic $|\epsilon|\gg\Delta$ limit `+0.237895 / GPa`) and **`-0.045459 / GPa`** (Yb; asymptotic `-0.098154 / GPa`, invalid for $\epsilon_0 = 0.014 < \Delta_0 = 0.015$). Over `0–12 GPa`, $g_{\rm Ce}$ rises `+124.9%` ($P_c = 2.012\,\mathrm{GPa}$) while $g_{\rm Yb}$ stays within `12.1%` (`0.2052–0.2335`).
3. **Read–Newns free-energy comparison across all stationary branches:** Computing the exact $T=0$ variational energy $E_{\rm RN}(n_f)$ (SymPy stationarity residual `0`) across all local minima shows Ce ($N=6, \Delta=0.10\,\mathrm{eV}$) is strictly unimodal (smooth crossover), whereas Yb ($N=8, \Delta=0.01\,\mathrm{eV}, U_{fc}=0.30\,\mathrm{eV}$) exhibits genuine bistability and a thermodynamic **Maxwell first-order valence transition** that strictly precedes spinodal loss of the high-$n_f$ branch:
   - Fixed bath ($c_H = 1$): $\epsilon_f^{\rm FOVT} = -0.3532\,\mathrm{eV}$ ($n_f: 0.9848 \to 0.2150$) vs. spinodal loss at $-0.3264\,\mathrm{eV}$.
   - Canonical $n_{\rm tot}=1.5$ ($c_H = 2$): $\epsilon_f^{\rm FOVT} = -0.1830\,\mathrm{eV}$ ($n_f: 0.99992 \to 0.0936$) vs. spinodal loss at $-0.0470\,\mathrm{eV}$.
4. **2D Matsubara Eliashberg direct crossing & separate $T_c$ convergence:** Direct bisection (residual `3.00e-13`) gives $(w_{\rm FM}/w_{\rm AF})_* = 0.7660$ at $(40,20)$ (vs. `0.7741` from old coarse linear interpolation), converging to `0.7688` at $(64,32)$ and `0.7695` at $(40,40)$ (`N_fs` converged to `< 1e-6` between `40` and `64`). Separate $T_c/(2w_s)$ convergence reveals that `N_w = 20` under-resolved the bosonic cutoff ($\Omega_{\max} = 0.214 < w_s = 0.5$) for `Ce_like_AFM_d_wave`, shifting $T_c/(2w_s)$ from `0.001744` at $(40,20)$ to **`0.002046`** at $(40,100)$ ($\Omega_{\max} = 1.279$, drift `0.32%` from `N_w = 80`). We treat this idealized 2D circular-FS model strictly as an illustrative mechanism (3:1 singlet–triplet vertex-to-mass ratio), not as a pairing-state assignment for $\mathrm{YbRh}_2\mathrm{Si}_2$.
5. **Abrikosov–Gor'kov identity, hyperfine audit & illustrative MC scenarios:** Exact $\Gamma_c/(k_B T_{c0}) = \pi/(2e^{\gamma_E}) = 0.881938$ (max C++17 error `3.97e-13`), Nguyen et al. (2021) Drude audit, and Levitin et al. (`arXiv:2502.06420v1` Sec. 4.1) SI recomputation flagging the `12.5x` Eq. (S28) discrepancy (`-12.538 uJ/mol` vs. `-1 uJ/mol`; `CALC-03`). The `200,000`-sample MC ablations are explicitly framed as **assumed illustrative simulation scenarios** (`84.5%` $\to$ `10.2%` intrinsic within the assumed parameterization), not an empirical causal ranking.

## Repository Layout

- `yb_ce_engine.cpp` — Zero-dependency ISO C++17 engine (`pc2067-production/2`).
- `verify.py` — SymPy `1.14.0` proofs, 80-dps `mpmath.iv` certificates, symmetric catalog statistics, dynamic primary-source audit (`11` `checked_by_calculation`, `11` `manual_reading_only`), `manifest.json` checker, and `28` tamper-rejection tests (`python3 -O` and `PYTHONOPTIMIZE=1` refused with exit code `2`).
- `verify.sh` — Single-command reproducible driver.
- `proof.md` — Full mathematical derivations, revision-1 tables, audits, and limitations.
- `log.md` — Research, revision-1 audit, and Slurm verification log.
- `data/hf_catalog.json` — Catalog v2 (`pc2067-hf-catalog/2`) with symmetric bulk labels & measured censoring limits.
- `data/production_summary.json` — Deterministic C++17 production output (`39928` bytes, SHA-256 `4faea9814414c489af164d38295acd20d094fb0e268b9d179a039ec0a500ade5`).
- `data/analytic_certs.json` — Generated 80-dps certificates, statistics, and cross-checks (`pc2067-analytic-certs/2`).
- `data/primary_sources_audit.json` — Dynamic audit (`pc2067-source-audit/2`).
- `check_output.txt`, `manifest.json`, `trace/events.jsonl`.

## Reproduce

```bash
bash verify.sh
python3 -B verify.py --self-test
```

Requirements: `g++ >= 11` (C++17), `Python >= 3.11`, `sympy`, `mpmath`. Zero third-party PDFs or `.tex` sources are included.
