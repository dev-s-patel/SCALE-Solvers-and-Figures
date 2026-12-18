# Functional and Wilsonian Renormalization Group Flow Across Emergent Chiral-Frame EFT: Verification Suite (v2.0)

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.24825563-blue)](https://doi.org/10.5281/zenodo.24825563)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1557--244X-a6ce39)](https://orcid.org/0009-0003-1557-244X)
[![Python](https://img.shields.io/badge/Python-3.8%2B-3776ab)](https://www.python.org/)

Symbolic SymPy verification proofs, covariant Litim-regulated Wetterich Functional Renormalization Group (FRG) bridge solvers, five-signal truncation diagnostics, fourth-order Runge–Kutta (RK4) trajectory integrators, and publication figure pipelines accompanying:

> Dev S. Patel, *Functional and Wilsonian Renormalization Group Flow, Heat-Kernel Running, and the Ultraviolet-to-Cosmological Bridge Across Emergent Chiral-Frame Effective Field Theory*, Zenodo Preprint (2026), [doi:10.5281/zenodo.24825563](https://doi.org/10.5281/zenodo.24825563).

## 1. Theoretical & Computational Overview

This repository implements the canonical Euclidean $SU(2)$ chiral perturbation theory (ChPT) and Skyrme renormalization group architecture bridging the discrete cellular cutoff ($E_{\mathrm{cell}} = 7.332 \times 10^{18}\ \mathrm{GeV}$) to the electroweak-scale soliton stiffness plateau ($F(\infty) \in [120.44, 612.84]\ \mathrm{GeV}$, $\Lambda_{\mathrm{core}} \in [0.656, 3.34]\ \mathrm{TeV}$ at $e_S = 5.45$) and the CMB pivot scale ($k_* = 0.05\ \mathrm{Mpc}^{-1}$):

- **Covariant Litim FRG UV Bridge:** Non-Gaussian UV fixed point $g_{\pi,*}^2 = 12\pi^2 \approx 118.44$ ($\theta_{\mathrm{UV}} = 8/3$; sharp-shell comparison $g_{\pi,*}^2 = 8\pi^2$, $\theta_{\mathrm{UV}} = 2$), bridging $\Delta l_{\mathrm{UV}} \in [36.22, 37.84]$ $e$-folds from $E_{\mathrm{cell}}$ to $\Lambda_{\mathrm{match}} \in [269.31, 1370.35]\ \mathrm{GeV}$ ($g_{\mathrm{match}}^2 = 5.0$, $\alpha_\pi = 0.0317$).
- **Levi-Civita Seeley–DeWitt $a_2$ Running:** Exact torsion-free $S^3$ heat-kernel trace $\mathrm{Tr}_{\mathrm{adj}}(a_2) = \frac{1}{48}I_{\mathrm{sym}} + \frac{1}{24}I_{\mathrm{cross}}$ ($\gamma_1 = 1/3$, $\gamma_2 = 2/3$), proving $\beta(e_S^2) = -e_S^4 / (24\pi^2)$ alongside radiative symmetric-channel mixing.
- **Hypercubic Lorentz-Violation Freeze-Out:** Covariant one-loop running $d\ln\lambda_{\mathrm{LV}}/dl = -(26/3)\,g_\pi^2/(8\pi^2)$ freezes out at $\lambda_{\mathrm{LV}}(l_{\mathrm{CMB}})/\lambda_{\mathrm{LV}}(0) = 0.7566$ beyond $l \approx 10$, suppressing physical dimension-six dispersion across $l_{\mathrm{CMB}} \in [96.54, 98.16]$ $e$-folds ($\Delta l_{\mathrm{total}} = 134.38$ invariant) to $\delta_{\mathrm{LV}}(l_{\mathrm{CMB}}) \in [2.06 \times 10^{-85},\ 5.34 \times 10^{-84}]$.
- **Five-Signal Truncation Diagnostic Gate:** Automated audit tracking $\mathcal{L}_4^{(4)}$ Litim $k^4$ backreaction ($R_{\mathrm{back}} = 1.442$), off-shell $(\partial_\mu L_\mu^a)^2$ generation ($\tilde{\zeta}_{\mathrm{UV}} = 0.062$), symmetric breathing drift ($\vert{}c_+/c_-\vert{} = 1.669$ at $l=10$), scheme shift ($0.33$), and the one-loop $e_S = 5.45$ Landau pole at $1.91\text{--}9.71\ \mathrm{PeV}$ ($7.975$ $e$-folds above $\Lambda_{\mathrm{core}}$).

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

## 3. Quick Reproduction

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `matplotlib`:

```bash
cd 01_FRG_and_Symbolic_Verification && python3 non_perturbative_frg_bridge.py
```

## 4. Citation

```bibtex
@misc{patel2026scale,
  author       = {Patel, Dev S.},
  title        = {{Functional and Wilsonian Renormalization Group Flow, Heat-Kernel Running, and the Ultraviolet-to-Cosmological Bridge Across Emergent Chiral-Frame Effective Field Theory}},
  year         = {2026},
  month        = {dec},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24825563},
  url          = {https://doi.org/10.5281/zenodo.24825563}
}
```