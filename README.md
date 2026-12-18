<<<<<<< HEAD
# Functional and Wilsonian Renormalization Group Flow Across Emergent Chiral-Frame EFT: Verification Suite (v1)
=======
# Functional and Wilsonian Renormalization Group Flow Across Emergent Chiral-Frame EFT: Verification Suite
>>>>>>> 7a02b394b19fb2c066460064bd21f83af8d302b8

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.24825563-blue)](https://doi.org/10.5281/zenodo.24825563)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1557--244X-a6ce39)](https://orcid.org/0009-0003-1557-244X)
[![Python](https://img.shields.io/badge/Python-3.8%2B-3776ab)](https://www.python.org/)

Symbolic SymPy verification proofs, covariant Litim-regulated Wetterich Functional Renormalization Group (FRG) bridge solvers, five-signal truncation diagnostics, fourth-order Runge–Kutta (RK4) trajectory integrators, and publication figure pipelines accompanying:

> Dev S. Patel, *Functional and Wilsonian Renormalization Group Flow, Heat-Kernel Running, and the Ultraviolet-to-Cosmological Bridge Across Emergent Chiral-Frame Effective Field Theory*, Zenodo Preprint (2026), [doi:10.5281/zenodo.24825563](https://doi.org/10.5281/zenodo.24825563).

## 1. Theoretical & Computational Overview

This repository implements the canonical Euclidean SU(2) chiral perturbation theory (ChPT) and Skyrme renormalization group architecture bridging the discrete cellular cutoff (E<sub>cell</sub> = 7.332 × 10<sup>18</sup> GeV) to the electroweak-scale soliton stiffness plateau (F(∞) ∈ [120.44, 612.84] GeV, Λ<sub>core</sub> ∈ [0.656, 3.34] TeV at e<sub>S</sub> = 5.45) and the CMB pivot scale (k<sub>∗</sub> = 0.05 Mpc<sup>−1</sup>):

- **Covariant Litim FRG UV Bridge:** Non-Gaussian UV fixed point g<sub>π,∗</sub><sup>2</sup> = 12π<sup>2</sup> ≈ 118.44 (θ<sub>UV</sub> = 8/3; sharp-shell comparison g<sub>π,∗</sub><sup>2</sup> = 8π<sup>2</sup>, θ<sub>UV</sub> = 2), bridging Δl<sub>UV</sub> ∈ [36.22, 37.84] e-folds from E<sub>cell</sub> to Λ<sub>match</sub> ∈ [269.31, 1370.35] GeV (g<sub>match</sub><sup>2</sup> = 5.0, α<sub>π</sub> = 0.0317).
- **Levi-Civita Seeley–DeWitt a<sub>2</sub> Running:** Exact torsion-free S<sup>3</sup> heat-kernel trace Tr<sub>adj</sub>(a<sub>2</sub>) = (1/48) I<sub>sym</sub> + (1/24) I<sub>cross</sub> (γ<sub>1</sub> = 1/3, γ<sub>2</sub> = 2/3), proving β(e<sub>S</sub><sup>2</sup>) = −e<sub>S</sub><sup>4</sup> / (24π<sup>2</sup>) alongside radiative symmetric-channel mixing.
- **Hypercubic Lorentz-Violation Freeze-Out:** Covariant one-loop running d ln λ<sub>LV</sub> / dl = −(26/3) g<sub>π</sub><sup>2</sup> / (8π<sup>2</sup>) freezes out at λ<sub>LV</sub>(l<sub>CMB</sub>) / λ<sub>LV</sub>(0) = 0.7566 beyond l ≈ 10, suppressing physical dimension-six dispersion across l<sub>CMB</sub> ∈ [96.54, 98.16] e-folds (Δl<sub>total</sub> = 134.38 invariant) to δ<sub>LV</sub>(l<sub>CMB</sub>) ∈ [2.06 × 10<sup>−85</sup>, 5.34 × 10<sup>−84</sup>].
- **Five-Signal Truncation Diagnostic Gate:** Automated audit tracking L<sub>4</sub><sup>(4)</sup> Litim k<sup>4</sup> backreaction (R<sub>back</sub> = 1.442), off-shell (∂<sub>μ</sub>L<sub>μ</sub><sup>a</sup>)<sup>2</sup> generation (ζ̃<sub>UV</sub> = 0.062), symmetric breathing drift (|c<sub>+</sub>/c<sub>−</sub>| = 1.669 at l = 10), scheme shift (0.33), and the one-loop e<sub>S</sub> = 5.45 Landau pole at 1.91–9.71 PeV (7.975 e-folds above Λ<sub>core</sub>).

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
  url          = {[https://doi.org/10.5281/zenodo.24825563](https://doi.org/10.5281/zenodo.24825563)}
}
```
