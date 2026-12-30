# Renormalization Group Flow, Infrared Chiral-Frame Stiffness, and Composite-Higgs UV Completion from Discrete Cellular Spacetime: Verification Suite

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.24825563-blue)](https://doi.org/10.5281/zenodo.24825563)
[![Zenodo Software](https://img.shields.io/badge/Zenodo%20Software-10.5281%2Fzenodo.25381379-007ec6)](https://doi.org/10.5281/zenodo.25381379)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1557--244X-a6ce39)](https://orcid.org/0009-0003-1557-244X)
[![Python](https://img.shields.io/badge/Python-3.8%2B-3776ab)](https://www.python.org/)

Symbolic `SymPy` proofs, implicit and adaptive ODE renormalization group solvers, lattice-to-continuum triviality matching, five-signal truncation diagnostics, six-model two-loop UV selection and $`SU(4)/Sp(4)`$ composite-Higgs audits, and publication figure pipelines accompanying:

> Dev S. Patel, *Renormalization Group Flow, Infrared Chiral-Frame Stiffness, and Composite-Higgs UV Completion from Discrete Cellular Spacetime*, Zenodo Preprint (2026). DOI: `10.5281/zenodo.24825563`.

---

## 1. Theoretical & Phenomenological Overview

This repository verifies the Functional Renormalization Group (FRG), one-loop Wilsonian, lattice-matched, and ultraviolet-completion analysis connecting the discrete cellular cutoff $`E_{\mathrm{cell}} = 5.9867 \times 10^{18}\,\mathrm{GeV}`$ ($`l_{\mathrm{cell}} = \sqrt{6\ln 2}\,l_P \approx 3.2961 \times 10^{-35}\,\mathrm{m}`$) to the unified TeV-scale composite-Higgs chiral-frame stiffness window $`F(\infty) \simeq f_H \in [1.00, 1.25]\,\mathrm{TeV}`$ (lower LHC-edge benchmark $`850\,\mathrm{GeV}`$, $`e_S = 5.45`$, $`\Lambda_{\mathrm{core}} \in [5.45, 6.81]\,\mathrm{TeV}`$) and inflationary/late-time cosmological dispersion bounds:

* **Two-Derivative Litim FRG & Lattice Triviality Weld:** Derives $`\beta_{\mathrm{FRG}}(g_\pi^2) = -2g_\pi^2 + \frac{g_\pi^4/(8\pi^2)}{1 - g_\pi^2/(48\pi^2)}`$ ($`g_{\pi,*}^2 = 12\pi^2`$, $`\theta_{\mathrm{UV}} = 8/3`$) and welds the $`\Delta l_{\mathrm{UV}} \in [35.30, 35.52]`$ $e$-fold UV tuning ($`1 - g_\pi^2(0)/(12\pi^2) \in [4.71 \times 10^{-40}, 8.55 \times 10^{-40}]`$) directly to non-perturbative 4D $O(4)$ Wolff cluster Monte Carlo triviality scaling ($`F_{\mathrm{lat}}^2 = C(\beta_{\mathrm{lat}} - \beta_c)\vert{}\ln(\beta_{\mathrm{lat}} - \beta_c)\vert{}^{+1/2}`$, $`\beta_{\mathrm{lat}} - \beta_c \in [2.95 \times 10^{-33}, 4.62 \times 10^{-33}]`$).
* **Exact Levi-Civita Heat-Kernel & Coupled $`\mathcal{O}(\partial^4)`$ Backreaction:** Verifies $`\mathrm{Tr}_{\mathrm{adj}}(a_2) = \frac{1}{48}I_{\mathrm{sym}} + \frac{1}{24}I_{\mathrm{cross}}`$ ($`\gamma_1 = 1/3`$, $`\gamma_2 = 2/3`$, $`\beta(e_S^2) = -e_S^4/(24\pi^2)`$) and evaluates the exact negative Litim quartic backreaction $`\Delta\tilde{\eta}_{\mathcal{L}_4} = -\frac{g_\pi^4}{3\pi^2}(44c_+ + 12c_-)(1 + \tilde{\eta}_k/8)`$, demonstrating that stabilizing Skyrme loops destabilize the two-derivative UV fixed point ($`\tilde{\eta}_k^{\max} \approx 0.110 < 2`$), while the hypothetical pure-NLSM Landau pole ($`\Lambda_{\mathrm{pole}}^{\mathrm{NLSM}} \in [15.84, 19.80]\,\mathrm{PeV}`$) is preempted by TeV-scale confinement.
* **Six-Model UV Selection & Locked $`Sp(4)`$ Model M8+ Composite-Higgs Completion:** Filters six candidate confining gauge-fermion theories through two-loop asymptotic freedom, Schwinger–Dyson conformal-window avoidance, top/lepton partial compositeness, and minimal pNGB multiplicity to lock $`Sp(4)`$ Model M8+ ($`4\psi_{\mathbf{4}} + 6\chi_{q,\mathbf{5}} + 1\chi_{l,\mathbf{5}}`$, $`b_0 = 5`$, $`b_1 = -21`$, $`\alpha_* = 2.99`$, $`g_{\mathrm{UV}}(E_{\mathrm{cell}}) = 0.670`$ at $`\Lambda_{\mathrm{conf}} = 10\,\mathrm{TeV}`$), eliminating the $`10^{-40}`$ big hierarchy while quantifying the $`SU(4)/Sp(4)`$ Coleman–Weinberg Higgs potential ($`m_h = 125.1\,\mathrm{GeV}`$, $`\Delta_A \in [31.0, 49.5]`$), $`33`$ total pNGBs with QCD-loop colored/leptoquark masses, and exact homotopy constraints ($`\pi_3(S^5) = 0`$, $`k_{\mathrm{WZW}} = 4`$, $`\pi_3(SU(7)/SO(7)) = \mathbb{Z}_2`$).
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
├── 02_Composite_Higgs_Sector/
│   ├── run_composite_higgs_gates.py
│   └── SCALE_M8_Composite_Higgs.pdf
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
* **UV Bridge & Lattice Triviality Weld ($`E_{\mathrm{cell}} = 5.9867 \times 10^{18}\,\mathrm{GeV}`$, $`f_H \in [1.00, 1.25]\,\mathrm{TeV}`$):**
  * Matching scale & span: $`\Lambda_{\mathrm{match}} \in [2.24, 2.80]\,\mathrm{TeV}`$ (nominal $`2236.07\,\mathrm{GeV}`$; $`1900.66\,\mathrm{GeV}`$ at $`850\,\mathrm{GeV}`$), $`\Delta l_{\mathrm{UV}} \in [35.30, 35.52]`$ $e$-folds (max ODE discrepancy $`< 2 \times 10^{-11}`$)
  * Bosonic Litim tuning: $`1 - g_\pi^2(0)/(12\pi^2) \in [4.714 \times 10^{-40}, 8.547 \times 10^{-40}]`$ (nominal $`4.714 \times 10^{-40}`$)
  * 4D $O(4)$ Wolff MC fit ($`+1/2`$ Lüscher–Weisz exponent): $`C = 1.0942`$, $`\beta_{\mathrm{lat}} - \beta_c \in [2.946 \times 10^{-33}, 4.618 \times 10^{-33}]`$ (nominal $`2.946 \times 10^{-33}`$)
* **Five-Signal Gate ($`e_S = 5.45`$):**
  * Signal 1 ($`R_{\mathrm{back}}`$): $`0.961`$ ($`6\pi^2`$) / $`1.869`$ ($`12\pi^2`$) — **RED**; coupled $`\tilde{\eta}_k^{\max} \approx 0.110 < 2`$
  * Signal 2 ($`\tilde{\zeta}_{\mathrm{UV}}`$): $`0.0625`$ — **GREEN**
  * Signal 3 ($`|c_+/c_-|`$ at $`l = 10`$): $`1.669`$ — **RED**
  * Signal 4 (scheme shift): $`0.33`$ — **GREEN**
  * Signal 5 (hypothetical pure-NLSM Landau pole): $`l_{\mathrm{pole}} = 7.975 \implies \Lambda_{\mathrm{pole}}^{\mathrm{NLSM}} \in [15.84, 19.80]\,\mathrm{PeV}`$ (nominal $`15.84\,\mathrm{PeV}`$; preempted by TeV confinement) — **RED**
* **Locked $`Sp(4)`$ Model M8+ Composite-Higgs Sector ($`4\psi_{\mathbf{4}} + 6\chi_{q,\mathbf{5}} + 1\chi_{l,\mathbf{5}}`$):**
  * Two-loop RG & confinement: $`b_0 = 5`$, $`b_1 = -21`$, $`\alpha_* = 2.99 > \alpha_c^{\mathrm{SD}}(\mathbf{5}) = 0.524`$, $`\alpha_c^{\mathrm{SD}}(\mathbf{4}) = 0.838`$; $`g_{\mathrm{UV}}(E_{\mathrm{cell}}) = 0.670`$ at $`\Lambda_{\mathrm{conf}} = 10\,\mathrm{TeV}`$ ($`\Delta l_{\mathrm{conf}} = 34.03`$, $`\pm 1\%`$ shifts in $`g_{\mathrm{UV}}`$ move $`\Lambda_{\mathrm{conf}}`$ to $`4.85\text{--}20.19\,\mathrm{TeV}`$)
  * $`SU(4)/Sp(4)`$ Coleman–Weinberg Higgs ($`m_h = 125.1\,\mathrm{GeV}`$): $`\xi \in [0.0388, 0.0606]`$, $`\kappa_V \in [0.969, 0.980]`$, $`\Delta_A \in [31.0, 49.5]`$ ($`2.0\text{--}3.2\%`$ little hierarchy; $`m_\eta \in [508, 635]\,\mathrm{GeV}`$, $`\Lambda_t/f_H \approx 3.79`$)
  * Colored pNGBs, leptoquark & homotopy ($`33`$ pNGBs): $`m_{\pi_8} \in [1.16, 1.45]\,\mathrm{TeV}`$, $`m_{\pi_6} \in [1.23, 1.53]\,\mathrm{TeV}`$, $`m_{\phi_{\mathrm{LQ}}}^{\mathrm{QCD}} \in [0.775, 0.968]\,\mathrm{TeV}`$ ($`m_\rho \in [4.0, 5.0]\,\mathrm{TeV}`$); $`\pi_3(S^5) = 0`$, $`k_{\mathrm{WZW}} = 4`$, $`\pi_3(SU(7)/SO(7)) = \mathbb{Z}_2`$
* **Inflationary vs. Late-Time Dispersion Bounds:**
  * Inflationary horizon exit ($`H_{\mathrm{inf}} \lesssim 4.6 \times 10^{13}\,\mathrm{GeV}`$): $`\delta_{\mathrm{LV}} \lesssim 4.92 \times 10^{-12}`$, $`k_c^{\mathrm{bare}} \gtrsim 2.04 \times 10^4\,\mathrm{Mpc}^{-1}`$
  * LHAASO $`1.4\,\mathrm{PeV}`$ scalar bound: $`\delta_{\mathrm{LV}} = 4.56 \times 10^{-27}`$
  * Present-day CMB photons ($`T_{\mathrm{CMB}}`$): $`\delta_{\mathrm{LV}} = 1.28 \times 10^{-64}`$
  * Ungauged custodial IR decoupling ($`l_{\mathrm{IR}} = 98.65`$ at $`f_H = 1.00\,\mathrm{TeV}`$): $`g_\pi^2 = 1.06 \times 10^{-85}`$, $`e_S^2 = 0.7060`$

---

## 4. Quick Reproduction Command

Requires Python 3.8+ with `numpy`, `scipy`, `sympy`, and `matplotlib`.

```bash
cd 01_FRG_and_Symbolic_Verification
python3 non_perturbative_frg_bridge.py

cd ../02_Composite_Higgs_Sector
python3 run_composite_higgs_gates.py
```

---

## 5. Citation

```bibtex
@misc{patel2026scale,
  author    = {Patel, Dev S.},
  title     = {{Renormalization Group Flow, Infrared Chiral-Frame Stiffness, and Composite-Higgs UV Completion from Discrete Cellular Spacetime}},
  year      = {2026},
  month     = {dec},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24825563},
  url       = {[https://doi.org/10.5281/zenodo.24825563](https://doi.org/10.5281/zenodo.24825563)}
}
```