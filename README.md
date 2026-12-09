# Scale-Coupled Asymptotic Lattice Evolution (SCALE) — Symbolic & Numerical RG Suite

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24825564.svg)](https://doi.org/10.5281/zenodo.24825564)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)

Official symbolic verification suite, non-perturbative Litim-regulated Wetterich FRG UV-bridge solver, and fourth-order Runge–Kutta (RK4) renormalization group codebase for the preprint:

> **Scale-Coupled Asymptotic Lattice Evolution (SCALE): Functional and Wilsonian Renormalization Group Flow, Heat-Kernel Running, and the Ultraviolet-to-Cosmological Bridge Across Emergent Chiral-Frame EFT**  
> **Author:** Dev S. Patel (December 2026)  
> **DOI:** [10.5281/zenodo.24825564](https://doi.org/10.5281/zenodo.24825564)

---

## 🔭 Overview & Key Physical Results

This repository contains the symbolic proof verification script and multi-panel diagnostic figures establishing the ultraviolet-to-infrared (UV–IR) renormalization group bridge of **Scale-Coupled Asymptotic Lattice Evolution (SCALE)**—connecting discrete Planck-scale causal networks (**CAST**), sub-MeV topological chiral-frame solitons (**STEMS** and **TWIST**), and regularized primordial cosmological perturbations (**CREST**):

* **Non-Perturbative Litim FRG Fixed Point:** Evaluates the exact Wetterich Functional Renormalization Group equation regulated by Litim's optimized cutoff $R_k(q^2) = Z_k(k^2 - q^2)\Theta(k^2 - q^2)$ in the leading two-derivative $SU(2)$ chiral truncation. For the dimensionless chiral loop coupling $g_\pi^2(k) \equiv k^2/f_{\mathrm{frame}}^2(k)$, the flow equation $\beta_{\mathrm{FRG}}(g_\pi^2) = -2g_\pi^2 + \frac{g_\pi^4/(96\pi^2)}{1 - g_\pi^2/(576\pi^2)}$ admits an interacting non-Gaussian UV fixed point at $g_{\pi,*}^2 = 144\pi^2 \approx 1421.22$ with critical exponent $\theta_{\mathrm{UV}} = 8/3$ (shifting to $g_{\pi,*}^2 = 192\pi^2 \approx 1894.96$ and $\theta_{\mathrm{UV}} = 2$ in the one-loop sharp momentum-shell limit) and flows into an infrared Gaussian sink at $g_{\pi,*}^2 = 0$.
* **$52.42$ e-Fold UV Bridge & Dimensional Transmutation:** Integrates $\beta_{\mathrm{FRG}}(g_\pi^2)$ across the exact $\Delta l_{\mathrm{UV}} = \ln(M_{\mathrm{cell}}/\Lambda_{\mathrm{match}}) = 52.42$ e-fold span connecting the discrete cellular cutoff $M_{\mathrm{cell}} \equiv \hbar/(c l_{\mathrm{cell}}) \approx 4.53 \times 10^{18}\,\mathrm{GeV}$ ($l_{\mathrm{cell}} \equiv 2\sqrt{\ln 2}\,l_P \approx 2.6914 \times 10^{-35}\,\mathrm{m}$) to the perturbative matching threshold $\Lambda_{\mathrm{match}} \approx 77.46\,\mathrm{keV}$ ($g_{\mathrm{match}}^2 = 60$), dynamically generating the infrared frame stiffness plateau $f_{\mathrm{frame}}(\infty) \sim 5\text{--}10\,\mathrm{keV}$ required for sub-MeV spin-$1/2$ lepton solitons without fine-tuning.
* **Seeley–DeWitt $a_2$ Heat-Kernel Running of the Skyrme Stabilizer:** Evaluates the covariant background-field fluctuation operator $\Delta = -D^2 + E$ around an arbitrary classical $SU(2)$ background $\bar{U}(x)$ via the Schwinger–DeWitt proper-time expansion ($\mathrm{Tr}_{\mathrm{adj}}(F_{\mu\nu}^2) = -2(I_{\mathrm{sym}} - I_{\mathrm{cross}})$, $\mathrm{Tr}_{\mathrm{adj}}(E^2) = I_{\mathrm{sym}} + I_{\mathrm{cross}}$) and projects onto the antisymmetric Skyrme commutator channel in the Gasser–Leutwyler four-derivative basis, proving $\beta(e_S^2) = -\frac{1}{6\pi^2} e_S^4$ and preserving Derrick's virial stability criterion along the entire trajectory.
* **Two-Stage Cosmological Trajectory & Lorentz-Violation Freeze-Out:** Derives the covariant one-loop anomalous scaling $\beta(\lambda_{\mathrm{LV}}) = -c_{\mathrm{LV}}\frac{g_\pi^2}{16\pi^2}\lambda_{\mathrm{LV}}$ ($c_{\mathrm{LV}} = 5/6$) for hypercubic $W_4$-invariant lattice anisotropy operators. Integrating smoothly from $\Lambda_{\mathrm{match}}$ ($l = 0$) through the soliton core scale $l_{\mathrm{sol}} \approx 2.05$ ($k \sim f_{\mathrm{frame}} \sim 10\,\mathrm{keV}$) out to the CMB pivot scale $k_* = 0.05\,\mathrm{Mpc}^{-1}$ ($l_{\mathrm{CMB}} \approx 81.48$ e-folds; $133.90$ e-folds total from $M_{\mathrm{cell}}$), wavefunction renormalization freezes out completely beyond $l \approx 13.5$ at $\lambda_{\mathrm{LV}}(l_{\mathrm{CMB}})/\lambda_{\mathrm{LV}}(0) \approx 0.8514$, suppressing the physical dimension-six dispersion amplitude to $\delta_{\mathrm{LV}}(l_{\mathrm{CMB}}) \approx 8.91 \times 10^{-70}$ and matching the infrared Brillouin dispersion kernel of **CREST**.

---

## ⚙️ Solver Architecture & Numerical Diagnostics

* **Symbolic Verification (`non_perturbative_frg_bridge.py` via `SymPy`):** Proves the fourth-order Maurer–Cartan expansion and one-loop momentum-shell tadpole coefficient ($-\frac{1}{24}I_0/f^2$), verifies the Litim FRG fixed point ($g_{\pi,*}^2 = 144\pi^2$) and critical exponent ($\theta_{\mathrm{UV}} = 8/3$), evaluates the $3 \times 3$ adjoint Seeley–DeWitt $a_2$ traces, and verifies the covariant background-field fluctuation contractions yielding $c_{\mathrm{LV}} = 5/6$.
* **Numerical Solvers (`SciPy` & `RK4`):** Solves the implicit closed-form FRG trajectory via Brent root-finding to machine precision ($< 10^{-14}$ relative discrepancy against `scipy.integrate.solve_ivp` across $\Delta l_{\mathrm{UV}} = 52.42$ e-folds) and integrates the coupled post-matching ODE system across $l \in [0, 81.48]$ via fourth-order Runge–Kutta ($81{,}480$ steps).
* **Publication Vector Figures (300 DPI PDF):**
  * `SCALE_FRG_Bridge.pdf`: Two-panel plot of the $52.42$ e-fold Litim FRG trajectory $g_\pi^2(l_{\mathrm{UV}})$ and dimensional transmutation of $f_{\mathrm{frame}}(l_{\mathrm{UV}})$ onto the $10.0\,\mathrm{keV}$ infrared plateau.
  * `SCALE_RG_Trajectory.pdf`: Two-panel plot of two-stage decoupling, freeze-out of $\lambda_{\mathrm{LV}}(l)/\lambda_{\mathrm{LV}}(0)$ at $l = 13.5$, and logarithmic infrared running of $e_S^2(l)$ from $1.0000$ to $0.4209$.
  * `SCALE_Phase_Diagram.pdf`: Global renormalization group phase portrait in the $(g_\pi^2, e_S^2)$ plane connecting the Litim FRG UV fixed point $(144\pi^2, 0)$ across the perturbative matching point $(60, 1.0)$ into the infrared Gaussian sink $(0, 0)$.

---

## 📦 Requirements

* Python $\ge 3.8$
* `numpy >= 1.24.0`
* `scipy >= 1.10.0`
* `sympy >= 1.12`
* `matplotlib >= 3.7.0`

Install all dependencies via `pip` and run the verification and figure-generation suite:

```bash
pip install numpy scipy sympy matplotlib
python non_perturbative_frg_bridge.py
```

---

## 📖 Citation

If you use or verify this symbolic and numerical RG suite in your research, please cite the **SCALE** manuscript:

```bibtex
@article{patel2026scale,
  title   = {Scale-Coupled Asymptotic Lattice Evolution (SCALE): Functional and Wilsonian Renormalization Group Flow, Heat-Kernel Running, and the Ultraviolet-to-Cosmological Bridge Across Emergent Chiral-Frame EFT},
  author  = {Patel, Dev S.},
  year    = {2026},
  month   = {dec},
  doi     = {10.5281/zenodo.24825564},
  url     = {[https://doi.org/10.5281/zenodo.24825564](https://doi.org/10.5281/zenodo.24825564)}
}
```

---

## 📄 License

This project is open-source and distributed under the [MIT License](LICENSE).

