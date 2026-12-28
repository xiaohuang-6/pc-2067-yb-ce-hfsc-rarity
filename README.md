# PC-2067: Rarity of Ambient-Pressure Heavy-Fermion Superconductivity in Yb vs. Ce Intermetallics

**Scope:** Strictly a **partial result** toward Physics Commons problem **PC-2067** (`PC-002067`): *"Rarity of ambient-pressure heavy-fermion superconductivity in Yb intermetallics compared with Ce."*

We do **not** prove an ab initio theorem predicting $T_c$ for every stoichiometric rare-earth intermetallic or exclude yet-undiscovered ambient-pressure Yb heavy-fermion superconductors. Instead, we resolve the interplay between **intrinsic energy scales** and **detection difficulty** through five independent, machine-verified pillars spanning exact symbolic proofs, 80-dps outward-rounded `mpmath.iv` certificates, a zero-dependency ISO C++17 numerical engine, left-censored Bayesian/Fisher catalog statistics, and a dynamic primary-source audit (zero hardcoded verdict booleans).

## Key Quantitative Findings

1. **Both energy-scale compression and detection censoring act together — and scale compression dominates by $\mathrm{BF} \approx 2.1 \times 10^{15}$:** On the curated benchmark cohort ($\gamma \ge 100\,\mathrm{mJ\,mol^{-1}\,K^{-2}}$; `9` bulk ambient-pressure Ce HFSCs + `9` non-SC Ce controls vs. `2` ambient-pressure Yb HFSCs [$\beta\text{-YbAlB}_4$, $\text{YbRh}_2\text{Si}_2$] + `13` non-SC Yb controls), exact Fisher tests give $p = 0.00139$ at $T_{\rm cut} = 0.200\,\mathrm{K}$ (`9/18` vs `0/15`), $p = 0.00936$ at $0.050$ and $0.020\,\mathrm{K}$ (`9/18` vs `1/15`), and $p = 0.03418$ at $0.002\,\mathrm{K}$ (`9/18` vs `2/15`). Exact left-censored log-normal likelihood analysis gives $\hat\alpha = T_c^{\rm Yb}/T_c^{\rm Ce} = 0.0292$ (95% CI $[0.0139, 0.0544]$; $T_c^{\rm YRS} = 5.0\,\mathrm{mK}$), with $\mathrm{BF}(M_{\rm scale}/M_0) = 2.12 \times 10^{15}$ and $\mathrm{BF}(M_{\rm scale}/M_{\rm prev}) = 1.06 \times 10^{14}$. Once the intrinsic energy scale drops by $\sim 34\times$, standard dilution-fridge floors ($20\text{–}90\,\mathrm{mK}$) hide most remaining Yb candidates.
2. **Exact particle–hole pressure inversion & emergent first-order valence jump:** Under the finite-$U$ Schrieffer–Wolff map, $\frac{d\ln g}{dP} = \alpha_\Delta - \frac{U - 2\epsilon}{\epsilon(U-\epsilon)}\frac{d|\epsilon|}{dP}$ gives opposite signs for Ce (`+0.2379 / GPa`, crossing $P_c = 2.01\,\mathrm{GPa}$) and Yb (`-0.0982 / GPa`, keeping $g_{\rm Yb}$ nearly flat within `12%` across `0–12 GPa`). Consistent with this, Ce hosts `15` pressure-only bulk HFSCs vs. `0` in Yb (cohort Fisher $p = 0.00165$). In the large-$N$ Read–Newns extended Anderson model at fixed $U_{fc} = 0.30\,\mathrm{eV}$, shrinking $\Delta$ by $10\times$ ($\Delta_{\rm Yb}/\Delta_{\rm Ce} = 0.10$) drives Yb into a **sharp first-order valence transition** ($\chi_v = 8.27\,\mathrm{eV}^{-1}$, $T_K/\Delta_{\rm SO} = 1.5\times 10^{-3}$) versus Ce's broad crossover ($\chi_v = 1.03\,\mathrm{eV}^{-1}$, $T_K/\Delta_{\rm SO} = 0.36$).
3. **Exact 3:1 Eliashberg coupling–mass-renormalization asymmetry & odd-parity crossover:** In our 2D Matsubara linearized Eliashberg solver (converged to `< 0.4%` in $\lambda_d$ and `< 10^{-5}` in $Z_0$ from $(N_{\rm fs}, N_\omega)=(40,20)$ to $(48,24)$), adding FM fluctuations (characteristic of Yb valence-QCP proximity) inflates $Z_0$ (`4.16` $\to$ `15.39`), crushes $d_{x^2-y^2}$, and crosses into odd-parity $p$-wave triplet pairing at $w_{\rm FM}/w_{\rm AF} = 0.774$. Because triplet spin-fluctuation pairing carries coupling $1/2$ vs. singlet $3/2$ while sharing full $3/2$ mass renormalization, $\lambda_p$ saturates near `0.193` vs. $\lambda_d = 0.598$ (3:1 ratio), explaining both the suppressed $T_c/T_K$ (`2.0e-4`) and odd-parity state reported in $\text{YbRh}_2\text{Si}_2$ (*Nature Physics* **22**, 713–719, 2026).
4. **Abrikosov–Gor'kov cleanliness & nuclear hyperfine crossover:** Exact $\Gamma_c / (k_B T_{c0}) = \pi/(2 e^\gamma) \approx 0.881938$ plus Nguyen et al. (2021) Drude audits give $\rho_0^{\rm AG,max} = 1.99\,\mu\Omega\,\mathrm{cm}$ (natural $\text{YbRh}_2\text{Si}_2$, observed $\rho_0 = 1.19$) and $1.06\,\mu\Omega\,\mathrm{cm}$ ($^{174}\text{YbRh}_2\text{Si}_2$, observed $0.55$). In natural Yb (`30.189%` $I\neq 0$ vs. `0%` in natural Ce), the hyperfine–BCS crossover falls at $T_c^* = 76.9\,\mathrm{mK}$ — right at $\beta\text{-YbAlB}_4$ (`80 mK`) and far above $\text{YbRh}_2\text{Si}_2$ (`2–7.9 mK`). Our 200,000-sample synthetic ensemble exhibits a $2.5\times$ nonlinear synergy among coupling shift, scale compression, FM competition, and disorder/vapor-pressure penalties (`84.5%` Ce $\to$ `10.2%` Yb intrinsic; `65.9%` $\to$ `1.4%` detected at `0.3 K`).
5. **Primary-source calculation catches:** Independent SI recomputation of `arXiv:2502.06420v1` Sec. 4.1 gives $F_{\rm AFM2} = -2.304\,\mathrm{mJ/mol}$ (`23.2%` below printed `-3 mJ/mol`) and $F_{\rm BCS}(\Delta = 10\,\mathrm{mK}) = -12.538\,\mu\mathrm{J/mol}$ (`12.5x` discrepancy vs. printed `-1 uJ/mol`; flagged transparently as `DISCREPANCY` in `data/primary_sources_audit.json`, with $|F_{\rm BCS}| \ll |F_{\rm AFM2}|$ remaining valid at `~184x`). We also note the exact Read–Newns vs. Flouquet–Harima (`arXiv:0910.3110v1`) occupation floor (`5/6 = 0.8333` vs. `~0.66`).

## Repository Layout

- `yb_ce_engine.cpp` — Zero-dependency ISO C++17 engine (Doniach, Read–Newns slave boson, 2D Matsubara linearized Eliashberg with Jacobi eigensolver, Abrikosov–Gor'kov digamma solver, and seeded Monte Carlo ablations).
- `verify.py` — SymPy `1.14.0` proofs, 80-dps `mpmath.iv` certificates, exact Fisher/Clopper–Pearson/left-censored Bayes-factor statistics, dynamic source audit, `manifest.json` checker, and 24 tamper-rejection tests (`python3 -O` refused with exit code `2`).
- `verify.sh` — Single-command reproducible driver (compiles into a temp directory, checks byte-identical C++ output, runs `verify.py --check-manifest`).
- `proof.md` — Full mathematical derivations, tables, audits, and honest limitations.
- `log.md` — Research, debugging, and verification log.
- `data/hf_catalog.json` — Curated, primary-source-cited Ce/Yb/U/Pr/Np/Pu heavy-fermion catalog & element properties.
- `data/production_summary.json` — Deterministic C++17 production output.
- `data/analytic_certs.json` — Generated 80-dps certificates, statistics, and cross-checks.
- `data/primary_sources_audit.json` — Dynamic audit (`10` `checked_by_calculation`, `10` `manual_reading_only`).
- `check_output.txt` — Clean-run gate output.
- `manifest.json` — SHA-256 manifest (`pc-manifest/1`).
- `trace/events.jsonl` — Redacted `pc-trace/1` tool-call trace.

## Reproduce

```bash
bash verify.sh
python3 -B verify.py --self-test
```

Requirements: `g++ >= 11` (C++17), `Python >= 3.11`, `sympy`, `mpmath`. Zero third-party PDFs or `.tex` sources are included.
