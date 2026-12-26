# Renormalization Group Flow and Infrared Chiral-Frame Stiffness from Discrete Cellular Spacetime: Verification Suite

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.24825563-blue)](https://doi.org/10.5281/zenodo.24825563)
[![Zenodo Software](https://img.shields.io/badge/Zenodo%20Software-10.5281%2Fzenodo.25381379-007ec6)](https://doi.org/10.5281/zenodo.25381379)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1557--244X-a6ce39)](https://orcid.org/0009-0003-1557-244X)
[![Python](https://img.shields.io/badge/Python-3.8%2B-3776ab)](https://www.python.org/)

Symbolic `SymPy` proofs, implicit and adaptive ODE renormalization group solvers, lattice-to-continuum triviality matching, five-signal truncation diagnostics, and publication figure pipelines accompanying:

> Dev S. Patel, *Renormalization Group Flow and Infrared Chiral-Frame Stiffness from Discrete Cellular Spacetime*, Zenodo Preprint (2026). DOI: `10.5281/zenodo.24825563`.

---

## 1. Theoretical & Phenomenological Overview

This repository verifies the Functional Renormalization Group (FRG), one-loop Wilsonian, and lattice-matched renormalization analysis connecting the discrete cellular cutoff $`E_{\mathrm{cell}} = 5.9867 \times 10^{18}\,\mathrm{GeV}`$ ($`l_{\mathrm{cell}} = \sqrt{6\ln 2}\,l_P \approx 3.2961 \times 10^{-35}\,\mathrm{m}`$) to the electroweak chiral-frame stiffness window $`F(\infty) \in [120.44, 612.84]\,\mathrm{GeV}`$ ($`e_S = 5.45`$, $`\Lambda_{\mathrm{core}} \in [0.656, 3.34]\,\mathrm{TeV}`$) and inflationary/late-time cosmological dispersion bounds:

* **Two-Derivative Litim FRG & Lattice Triviality Weld:** Derives $`\beta_{\mathrm{FRG}}(g_\pi^2) = -2g_\pi^2 + \frac{g_\pi^4/(8\pi^2)}{1 - g_\pi^2/(48\pi^2)}`$ ($`g_{\pi,*}^2 = 12\pi^2`$, $`\theta_{\mathrm{UV}} = 8/3`$) and welds the $`\Delta l_{\mathrm{UV}} \in [36.01, 37.64]`$ $e$-fold UV tuning ($`1 - g_\pi^2(0)/(12\pi^2) \in [1.67 \times 10^{-42}, 1.28 \times 10^{-40}]`$) directly to non-perturbative 4D $O(4)$ Wolff cluster Monte Carlo triviality scaling ($`F_{\mathrm{lat}}^2 = C(\beta_{\mathrm{lat}} - \beta_c)\vert{}\ln(\beta_{\mathrm{lat}} - \beta_c)\vert{}^{+1/2}`$, $`\beta_{\mathrm{lat}} - \beta_c \in [4.16 \times 10^{-35}, 1.10 \times 10^{-33}]`$).
* **Exact Levi-Civita Heat-Kernel & Coupled $`\mathcal{O}(\partial^4)`$ Backreaction:** Verifies $`\mathrm{Tr}_{\mathrm{adj}}(a_2) = \frac{1}{48}I_{\mathrm{sym}} + \frac{1}{24}I_{\mathrm{cross}}`$ ($`\gamma_1 = 1/3`$, $`\gamma_2 = 2/3`$, $`\beta(e_S^2) = -e_S^4/(24\pi^2)`$) and evaluates the exact negative Litim quartic backreaction $`\Delta\tilde{\eta}_{\mathcal{L}_4} = -\frac{g_\pi^4}{3\pi^2}(44c_+ + 12c_-)(1 + \tilde{\eta}_k/8)`$, demonstrating that stabilizing Skyrme loops destabilize the two-derivative UV fixed point ($`\tilde{\eta}_k^{\max} \approx 0.110 < 2`$).
* **PeV Asymptotically Free Confining Completion:** Evaluates the one-loop Landau pole of $`e_S = 5.45`$ at $`\Lambda_{\mathrm{pole}} \in [1.91, 9.71]\,\mathrm{PeV}`$ ($27.96$ $e$-folds below $`E_{\mathrm{cell}}`$) and shows that an asymptotically free confining $`SU(N_c)`$ ($`N_f = 2`$) completion above $`\Lambda_{\mathrm{pole}}`$ generates the hierarchy with natural $`\mathcal{O}(1)`$ bare couplings $`g_{\mathrm{UV}}(E_{\mathrm{cell}}) \in [0.460, 0.686]`$.
* **Protected Dimension-Six Dispersion & Scale Separation:** Symbolically proves exact one-loop non-renormalization ($`dc_{\mathrm{LV}}/dl = 0`$) and absence of anisotropic dimension-four kinetic Lorentz violation for $`\mathcal{L}_{\mathrm{LV}}^{\mathrm{disp}} = -\frac{c_{\mathrm{LV}}}{4}\frac{F^2}{E_{\mathrm{cell}}^2} H^{\mu\nu\alpha\beta}\mathrm{Tr}((\partial_\mu L_\nu)(\partial_\alpha L_\beta))`$, cleanly separating inflationary horizon exit ($`H_{\mathrm{inf}} \lesssim 4.6 \times 10^{13}\,\mathrm{GeV}`$) from late-time infrared propagation.

---

## 2. Repository Directory Structure

```text
SCALE-Solvers-and-Figures/
├── 01_FRG_and_Symbolic_Verification/
│   ├── non_perturbative_frg_bridge.py
│   ├── SCALE_FRG_Bridge.pdf
│   ├── SCALE_RG_Trajectory.pdf
│   └── SCALE_Phase_Diagram.pdf
├── .gitattributes
└── README.md
```

---

## 3. Key Quantitative Verification Benchmarks

* **Symbolic Identities (`SymPy`):**
  * Litim FRG fixed point & exponent: $`g_{\pi,*}^2 = 12\pi^2`$, $`\theta_{\mathrm{UV}} = 8/3`$ (**PASS**)
  * Levi-Civita Seeley–DeWitt trace: $`\mathrm{Tr}_{\mathrm{adj}}(a_2) = \frac{1}{48}I_{\mathrm{sym}} + \frac{1}{24}I_{\mathrm{cross}}`$ (**PASS**)
  * Dimension-six $`\mathcal{L}_{\mathrm{LV}}^{\mathrm{disp}}`$ tadpole ratio: $`-2I_0/(3F^2)`$ (cancels $`Z_\pi \implies dc_{\mathrm{LV}}/dl = 0`$) (**PASS**)
  * Dimension-four kinetic LIV protection: $`q(\partial_\mu^2 q)(\partial_\mu p)^2`$ contracts to strictly isotropic $`-\frac{8}{3}J_2/F^4`$ (**PASS**)
  * Quartic $`\mathcal{L}_4^{(4)}`$ contractions: $`44c_+ + 12c_-`$ ($`T_1 = 28`$, $`T_2 = 16`$) (**PASS**)
* **UV Bridge & Lattice Triviality Weld ($`E_{\mathrm{cell}} = 5.9867 \times 10^{18}\,\mathrm{GeV}`$):**
  * Matching scale & span: $`\Lambda_{\mathrm{match}} \in [269.31, 1370.35]\,\mathrm{GeV}`$ (mid $`607.49\,\mathrm{GeV}`$), $`\Delta l_{\mathrm{UV}} \in [36.01, 37.64]`$ $e$-folds (max ODE discrepancy $`7.55 \times 10^{-12}`$)
  * Bosonic Litim tuning: $`1 - g_\pi^2(0)/(12\pi^2) \in [1.668 \times 10^{-42}, 1.277 \times 10^{-40}]`$ (mid $`1.460 \times 10^{-41}`$)
  * 4D $O(4)$ Wolff MC fit ($`+1/2`$ Lüscher–Weisz exponent): $`C = 1.0942`$, $`\beta_{\mathrm{lat}} - \beta_c \in [4.157 \times 10^{-35}, 1.099 \times 10^{-33}]`$
* **Five-Signal Gate & PeV $`SU(N_c)`$ Bypass ($`e_S = 5.45`$):**
  * Signal 1 ($`R_{\mathrm{back}}`$): $`0.961`$ ($`6\pi^2`$) / $`1.869`$ ($`12\pi^2`$) — **RED**; coupled $`\tilde{\eta}_k^{\max} = 0.110 < 2`$
  * Signal 2 ($`\tilde{\zeta}_{\mathrm{UV}}`$): $`0.0625`$ — **GREEN**
  * Signal 3 ($`|c_+/c_-|`$ at $`l = 10`$): $`1.669`$ — **RED**
  * Signal 4 (scheme shift): $`0.33`$ — **GREEN**
  * Signal 5 (Landau pole): $`l_{\mathrm{pole}} = 7.975 \implies \Lambda_{\mathrm{pole}} \in [1.91, 9.71]\,\mathrm{PeV}`$ (mid $`4.30\,\mathrm{PeV}`$) — **RED**
  * Confining $`SU(N_c)`$ ($`N_f = 2`$) bare couplings at $`E_{\mathrm{cell}}`$ ($`\Delta l_{\mathrm{PeV}} = 27.96`$): $`g_{\mathrm{UV}} = 0.686`$ ($`SU(2)`$), $`0.540`$ ($`SU(3)`$), $`0.460`$ ($`SU(4)`$)
* **Inflationary vs. Late-Time Dispersion Bounds:**
  * Inflationary horizon exit ($`H_{\mathrm{inf}} \le 4.6 \times 10^{13}\,\mathrm{GeV}`$): $`\delta_{\mathrm{LV}} \le 4.920 \times 10^{-12}`$, $`k_c^{\mathrm{bare}} \ge 2.04 \times 10^4\,\mathrm{Mpc}^{-1}`$
  * LHAASO $`1.4\,\mathrm{PeV}`$ scalar bound: $`\delta_{\mathrm{LV}} = 4.557 \times 10^{-27}`$
  * Present-day CMB photons ($`T_{\mathrm{CMB}}`$): $`\delta_{\mathrm{LV}} = 1.283 \times 10^{-64}`$
  * Log-space IR decoupling ($`l_{\mathrm{IR}} = 97.35`$): $`g_\pi^2 = 1.433 \times 10^{-84}`$, $`e_S^2 = 0.7087`$

---

## 4. Quick Reproduction Command

Requires Python 3.8+ with `numpy`, `scipy`, `sympy`, and `matplotlib`.

```bash
cd 01_FRG_and_Symbolic_Verification
python3 non_perturbative_frg_bridge.py
```

---

## 5. Citation

```bibtex
@misc{patel2026scale,
  author    = {Patel, Dev S.},
  title     = {{Renormalization Group Flow and Infrared Chiral-Frame Stiffness from Discrete Cellular Spacetime}},
  year      = {2026},
  month     = {dec},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24825563},
  url       = {[https://doi.org/10.5281/zenodo.24825563](https://doi.org/10.5281/zenodo.24825563)}
}
```