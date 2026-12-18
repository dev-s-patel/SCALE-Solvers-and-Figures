# Functional and Wilsonian Renormalization Group Flow Across Emergent Chiral-Frame EFT: Verification Suite (v2.0)

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.24825563-blue)](https://doi.org/10.5281/zenodo.24825563)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1557--244X-A6CE39)](https://orcid.org/0009-0003-1557-244X)
[![Python](https://img.shields.io/badge/Python-3.8%2B-3776AB)](https://www.python.org/)

Symbolic `SymPy` proof suite, covariant Litim-regulated Wetterich FRG implicit/ODE bridge solvers, fourth-order Runge-Kutta post-matching RG integrators, five-signal truncation diagnostic gate, and publication figure pipelines accompanying:

> Dev S. Patel, *Functional and Wilsonian Renormalization Group Flow, Heat-Kernel Running, and the Ultraviolet-to-Cosmological Bridge Across Emergent Chiral-Frame Effective Field Theory*, Zenodo Preprint (2026), [doi:10.5281/zenodo.24825563](https://doi.org/10.5281/zenodo.24825563).

## 1. Theoretical & Diagnostic Overview

Working in the canonical Euclidean `SU(2)` ChPT/Skyrme normalization matched directly to the gauged chiral-frame soliton sector (`F(inf) in [120.44, 612.84] GeV`, `Lambda_core in [0.656, 3.34] TeV` at `e_S = 5.45`), this verification suite validates:

- **Covariant Litim FRG Fixed Point & UV Bridge:** `g_pi,*^2 = 12*pi^2 (~118.44)` with `theta_UV = 8/3`, bridging `Delta l_UV in [36.22, 37.84]` e-folds from `E_cell = 7.332e18 GeV` to `Lambda_match in [269.31, 1370.35] GeV` (`g_match^2 = 5.0`).
- **Exact Levi-Civita Seeley-DeWitt `a_2` Running:** Reproduces the Gasser-Leutwyler `SU(2)` coefficients (`gamma_1 = 1/3`, `gamma_2 = 2/3`) and `beta(e_S^2) = -e_S^4 / (24*pi^2)`.
- **Hypercubic `W_4` Lorentz-Violation Freeze-Out:** Covariant Levi-Civita running `d ln(lambda_LV)/dl = -(26/3) * g_pi^2 / (8*pi^2)` freezes at `0.7566` beyond `l ~ 10`, suppressing physical CMB dispersion across `l_CMB in [96.54, 98.16]` e-folds (`Delta l_total = 134.38` invariant) to `delta_LV(CMB) in [2.06e-85, 5.34e-84]`.
- **Five-Signal Truncation Diagnostic Gate:** Quantifies off-shell `I_3` ghost-pole stability (`0.062`, GREEN), Litim vs. sharp-shell scheme shift (`0.33`, GREEN), quartic `L_4^(4)` threshold backreaction (`1.442`, RED), symmetric breathing drift (`1.669`, RED), and the one-loop `e_S = 5.45` Landau pole at `1.91-9.71 PeV` (`7.975` e-folds above `Lambda_core`, RED).

## 2. Repository Directory Structure

__FENCE__text
SCALE-Solvers-and-Figures/
|-- 01_FRG_and_Symbolic_Verification/
|   |-- non_perturbative_frg_bridge.py
|   |-- SCALE_FRG_Bridge.pdf
|   |-- SCALE_RG_Trajectory.pdf
|   `-- SCALE_Phase_Diagram.pdf
|-- .gitattributes
`-- README.md
__FENCE__

## 3. Quick Reproduction

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `matplotlib`:

__FENCE__bash
cd 01_FRG_and_Symbolic_Verification && python3 non_perturbative_frg_bridge.py
__FENCE__

## 4. Citation

__FENCE__bibtex
@misc{patel2026scale,
  author       = {Patel, Dev S.},
  title        = {{Functional and Wilsonian Renormalization Group Flow, Heat-Kernel Running, and the Ultraviolet-to-Cosmological Bridge Across Emergent Chiral-Frame Effective Field Theory}},
  year         = {2026},
  month        = {dec},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24825563},
  url          = {https://doi.org/10.5281/zenodo.24825563}
}
__FENCE__