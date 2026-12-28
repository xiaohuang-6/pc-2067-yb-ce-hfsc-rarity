# PC-2067 Research and Verification Log

## Novelty & Primary-Source Check
- Searched `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-2067`, `PC-002067`, `ytterbium`, `YbAlB4`, `YbRh2Si2`, `heavy-fermion`, `Doniach`: zero prior submissions for PC-2067.
- Opened and extracted text from card sources:
  - `arXiv:0905.2625v1` (Pfleiderer, *Rev. Mod. Phys.* **81**, 1551, 2009) — Tables 1–5 parsed from arXiv HTML.
  - `10.1038/s41567-026-03247-x` (*Nature Physics* **22**, 713–719, 2026) — publisher URL returned HTTP 503 to bare `curl`; opened authors' preprint `arXiv:2502.06420v1` HTML (Levitin et al., 2025/2026), extracting Sec. 2.5 and Sec. 4.1 Eqs. (S26)–(S28).
  - `arXiv:1901.00684v1` (Aoki, Ishida, Flouquet, *J. Phys. Soc. Jpn.* **88**, 022001, 2019) — Table 3 energy scales extracted.
- Opened secondary primary sources: `arXiv:0910.3110v1` (Flouquet & Harima, 2009), `arXiv:1009.5757v1` & `arXiv:1202.1862v1` (Watanabe & Miyake, 2010/2011), `arXiv:1705.05593v1` (Stewart, *Adv. Phys.* **66**, 75, 2017, pp. 1–18), `arXiv:1707.03006v1` (Schuberth et al., *Science* **351**, 485, 2016), `arXiv:2106.14849v1` (Nguyen et al., *Nat. Commun.* **12**, 4341, 2021, Tables 1–2).

## Corrections & Scientific Catches During Research
1. **Excluded conventional Yb/Ce superconductors:** Separated `YbPd2Sn` ($T_c \approx 2.46\,\mathrm{K}$, $\gamma \approx 6\,\mathrm{mJ\,mol^{-1}\,K^{-2}}$, local-moment Heusler BCS) and `Yb3Rh4Sn13` ($T_c \approx 8\,\mathrm{K}$, divalent $\mathrm{Yb}^{2+}$ Remeika BCS), plus `CeRu2`, `CeIr3`, and `PrRu4Sb12`, into `excluded_conventional_controls`.
2. **Post-2009 Ce catalog completeness:** Verified that `Ce3PdIn11` ($T_c = 0.42\,\mathrm{K}$, Kratochvilova et al. 2015) and `Ce2CoIn8` ($T_c = 0.40\,\mathrm{K}$, Chen et al. 2002) are ambient-pressure HFSCs (not pressure-only), while `CeAu2Si2` (2014), `CePt2In7` (2010), and `CeSb2` (2023) are pressure-only.
3. **Isotope-control insight (`arXiv:2106.14849v1` Table 2):** Natural $\text{YbRh}_2\text{Si}_2$ ($\mathrm{RRR}=67$, $l_{\rm tr}=371\,\mathrm{nm}$) has $T_c=7.9\,\mathrm{mK}$, whereas cleaner nuclear-spin-free $^{174}\text{YbRh}_2\text{Si}_2$ ($\mathrm{RRR}=123$, $l_{\rm tr}=976\,\mathrm{nm}$) drops to $T_c=3.4\,\mathrm{mK}$.
4. **Source-code physics bugs caught & fixed:**
   - Read–Newns resonance half-width: corrected `tilde_Delta = (1 - n_f) * Delta` (instead of `N * Delta / pi`), recovering exact `T_K = tilde_Delta / sin(pi * n_f / N)`.
   - Module A regularized finite-$U$ SW sweep: shifted Ce/Yb $P=0$ parameters so Ce crosses $P_c = 2.012\,\mathrm{GPa}$ cleanly from AFM to PM while Yb exhibits negative `dln g / dP = -0.0982 / GPa`.
   - Module B Yb `eps_f` window: accounted for the $+U_{fc}(n_{\rm tot}-n_f)$ Hartree shift so Yb sweeps cleanly across $n_f \in [0.105, 0.9999]$, revealing the emergent FOVT at fixed $U_{fc} = 0.30\,\mathrm{eV}$.
   - `verify.py` Theorem 1 normal-ordered expansion: corrected `coeff_nh` check to exact basis `(nh, nh*(nh-1)/2, nch, nh*nch)`.
   - `verify.py` Theorem 4 angular integral assertions: corrected `Kd_proj = 3*a2*w_AF/4`, `Kp_proj = b1*w_FM/4` (crossing ratio `3*a2/b1` unchanged).
   - `verify.py` `clopper_pearson_ci`: replaced `mp.findroot(anderson)` with 260-step monotone bisection of regularized incomplete beta.
5. **Primary-source discrepancy caught (`CALC-03`):** Independent SI recomputation of `arXiv:2502.06420v1` Eq. (S28) gives $F_{\rm BCS}(\Delta = 10\,\mathrm{mK}) = -12.5385\,\mu\mathrm{J/mol}$ vs. printed `-1 uJ/mol` (`12.5x` discrepancy; tolerance kept strictly at `0.25`, reported honestly as `DISCREPANCY`). Eq. (S26) recomputes to `-2.3045 mJ/mol` vs. `-3 mJ/mol` (`23.2%` rounding).

## Compute Runs (HPC batch scheduler, zero heavy compute on login node)
- Production v1 (`64043338`, shared QoS, 15s): compiled zero warnings (`g++ 14.3.0 -std=c++17 -O3 -Wall -Wextra -Wpedantic`), smoke `0.310s`, prod double-run `2.926s`/`2.976s` byte-identical; caught Theorem 1 normal-order assertion in `verify.py`.
- Production v2 (`64043619` cancelled after shared queue backlog; switched to debug QoS `64043838`, 14s): smoke `0.274s`, prod double-run `2.580s`/`2.580s` byte-identical (`bytes=18778`, `sha256=da46519a27d202454817cdcf3664ace9ba1c2c4c000640ba9507895129b97bd5`); caught Theorem 4 factor-of-2 projection assertion.
- Cert run 1 (`64043883`, debug QoS, 5s): all SymPy Theorems 1–4b passed; caught `mp.findroot(anderson)` in `clopper_pearson_ci`.
- Cert run 2 (`64044072`, debug QoS, 20s): `COMPLETED 0:0`; `CPP_REPRO_EXACT_MATCH=True`, `SYMPY_THEOREMS=PASS`, `MPMATH_DPS=80`, `CPP_CROSSCHECK_DONIACH_ERR=4.35414e-13`, `CPP_CROSSCHECK_AG_ERR=3.97113e-13`, `AUDIT_COUNTS={"calc_discrepancy": 1, "calc_pass": 9, "checked_by_calculation": 10, "manual_reading_only": 10}`, `ALL_CHECKS_PASSED=True`.
