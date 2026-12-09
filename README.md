\# Scale-Coupled Asymptotic Lattice Evolution (SCALE)



Official SymPy symbolic verification suite, non-perturbative Litim-regulated Wetterich FRG UV-bridge solver, and fourth-order Runge–Kutta (RK4) renormalization group codebase for the preprint:



> \*\*Scale-Coupled Asymptotic Lattice Evolution (SCALE): Functional and Wilsonian Renormalization Group Flow, Heat-Kernel Running, and the Ultraviolet-to-Cosmological Bridge Across Emergent Chiral-Frame EFT\*\*  

> \*\*Author:\*\* Dev S. Patel (Independent Researcher)  

> \*\*DOI:\*\* \[10.5281/zenodo.24825564](https://doi.org/10.5281/zenodo.24825564)



\---



\## 🔭 Overview \& Key Physical Results



This repository contains the symbolic proof verification code, numerical renormalization group (RG) solvers, and high-resolution diagnostic figures for \*\*Scale-Coupled Asymptotic Lattice Evolution (SCALE)\*\*—resolving the ultraviolet-to-infrared (UV–IR) scale-hierarchy problem connecting discrete Planck-scale causal networks (\*\*CAST\*\*), sub-MeV topological chiral-frame solitons (\*\*STEMS\*\* and \*\*TWIST\*\*), and regularized primordial cosmological perturbations (\*\*CREST\*\*):



\* \*\*Non-Perturbative Litim FRG Fixed Point:\*\* Evaluates the exact Wetterich Functional Renormalization Group equation regulated by Litim's optimized cutoff $R\_k(q^2) = Z\_k(k^2 - q^2)\\Theta(k^2 - q^2)$ in the leading two-derivative $SU(2)$ chiral truncation. For the dimensionless chiral loop coupling $g\_\\pi^2(k) \\equiv k^2/f\_{\\text{frame}}^2(k)$, the flow equation $\\beta\_{\\text{FRG}}(g\_\\pi^2) = -2g\_\\pi^2 + \\frac{g\_\\pi^4/(96\\pi^2)}{1 - g\_\\pi^2/(576\\pi^2)}$ admits an interacting non-Gaussian UV fixed point at $g\_{\\pi,\*}^2 = 144\\pi^2 \\approx 1421.22$ with critical exponent $\\theta\_{\\text{UV}} = 8/3$ (reducing to $g\_{\\pi,\*}^2 = 192\\pi^2 \\approx 1894.96$ and $\\theta\_{\\text{UV}} = 2$ in the one-loop sharp momentum-shell limit) and flows into an infrared Gaussian sink at $g\_{\\pi,\*}^2 = 0$.

\* \*\*$52.42$ e-Fold UV Bridge \& Dimensional Transmutation:\*\* Integrates $\\beta\_{\\text{FRG}}(g\_\\pi^2)$ across the exact $\\Delta l\_{\\text{UV}} = \\ln(M\_{\\text{cell}}/\\Lambda\_{\\text{match}}) = 52.42$ e-fold span connecting the discrete cellular cutoff $M\_{\\text{cell}} \\equiv \\hbar/(c l\_{\\text{cell}}) \\approx 4.53 \\times 10^{18}\\,\\text{GeV}$ ($l\_{\\text{cell}} \\equiv 2\\sqrt{\\ln 2}\\,l\_P \\approx 2.6914 \\times 10^{-35}\\,\\text{m}$) to the perturbative matching threshold $\\Lambda\_{\\text{match}} \\approx 77.46\\,\\text{keV}$ ($g\_{\\text{match}}^2 = 60$), dynamically generating the infrared frame stiffness plateau $f\_{\\text{frame}}(\\infty) \\sim 5\\text{--}10\\,\\text{keV}$ required for sub-MeV spin-$1/2$ lepton solitons without fine-tuning.

\* \*\*Seeley–DeWitt $a\_2$ Heat-Kernel Running of the Skyrme Stabilizer:\*\* Evaluates the covariant background-field fluctuation operator $\\Delta = -D^2 + E$ around an arbitrary classical $SU(2)$ background $\\bar{U}(x)$ via the Schwinger–DeWitt proper-time expansion ($\\mathrm{Tr}\_{\\text{adj}}(F\_{\\mu\\nu}^2) = -2(I\_{\\text{sym}} - I\_{\\text{cross}})$, $\\mathrm{Tr}\_{\\text{adj}}(E^2) = I\_{\\text{sym}} + I\_{\\text{cross}}$) and projects onto the antisymmetric Skyrme commutator channel in the Gasser–Leutwyler four-derivative basis, proving $\\beta(e\_S^2) = -\\frac{1}{6\\pi^2} e\_S^4$ and preserving Derrick's virial stability criterion along the entire trajectory.

\* \*\*Two-Stage Cosmological Trajectory \& Lorentz-Violation Freeze-Out:\*\* Derives the covariant one-loop anomalous scaling $\\beta(\\lambda\_{\\text{LV}}) = -c\_{\\text{LV}}\\frac{g\_\\pi^2}{16\\pi^2}\\lambda\_{\\text{LV}}$ ($c\_{\\text{LV}} = 5/6$) for hypercubic $W\_4$-invariant lattice anisotropy operators. Integrating smoothly from $\\Lambda\_{\\text{match}}$ ($l = 0$) through the soliton core scale $l\_{\\text{sol}} \\approx 2.05$ ($k \\sim f\_{\\text{frame}} \\sim 10\\,\\text{keV}$) out to the CMB pivot scale $k\_\* = 0.05\\,\\text{Mpc}^{-1}$ ($l\_{\\text{CMB}} \\approx 81.48$ e-folds; $133.90$ e-folds total from $M\_{\\text{cell}}$), wavefunction renormalization freezes out completely beyond $l \\approx 13.5$ at $\\lambda\_{\\text{LV}}(l\_{\\text{CMB}})/\\lambda\_{\\text{LV}}(0) \\approx 0.8514$, suppressing the physical dimension-six dispersion amplitude to $\\delta\_{\\text{LV}}(l\_{\\text{CMB}}) \\approx 8.91 \\times 10^{-70}$ and matching the infrared Brillouin dispersion kernel of \*\*CREST\*\*.



\---



\## ⚙️ Codebase \& Diagnostic Outputs



\* \*\*`non\_perturbative\_frg\_bridge.py`\*\*: Complete standalone symbolic and numerical verification suite.

&#x20; \* \*Symbolic Verification (`SymPy`):\* Proves the fourth-order Maurer–Cartan expansion and one-loop momentum-shell tadpole coefficient ($-\\frac{1}{24}I\_0/f^2$), verifies the Litim FRG fixed point ($g\_{\\pi,\*}^2 = 144\\pi^2$) and critical exponent ($\\theta\_{\\text{UV}} = 8/3$), evaluates the $3 \\times 3$ adjoint Seeley–DeWitt $a\_2$ traces, and verifies the background-field fluctuation contractions yielding $c\_{\\text{LV}} = 5/6$.

&#x20; \* \*Numerical Solvers (`SciPy` \& `RK4`):\* Solves the implicit closed-form FRG trajectory to machine precision ($< 10^{-14}$ relative discrepancy against `solve\_ivp` across $\\Delta l\_{\\text{UV}} = 52.42$ e-folds) and integrates the coupled post-matching ODE system across $l \\in \[0, 81.48]$ via fourth-order Runge–Kutta ($81{,}480$ steps).

\* \*\*Generated Vector Figures (300 DPI PDF):\*\*

&#x20; \* `SCALE\_FRG\_Bridge.pdf`: Two-panel figure showing (a) the $52.42$ e-fold Litim FRG trajectory $g\_\\pi^2(l\_{\\text{UV}})$ and IR crossover inset, and (b) dimensional transmutation of $f\_{\\text{frame}}(l\_{\\text{UV}})$ across $22$ orders of magnitude onto the $10.0\\,\\text{keV}$ infrared plateau.

&#x20; \* `SCALE\_RG\_Trajectory.pdf`: Two-panel figure showing (a) two-stage decoupling of $g\_\\pi^2(l)$ and freeze-out of $\\lambda\_{\\text{LV}}(l)/\\lambda\_{\\text{LV}}(0)$ at $l = 13.5$ with Stage I zoom inset, and (b) logarithmic infrared running of $e\_S^2(l)$ from $1.0000$ to $0.4209$.

&#x20; \* `SCALE\_Phase\_Diagram.pdf`: Global renormalization group phase portrait in the $(g\_\\pi^2, e\_S^2)$ plane connecting the Litim FRG UV fixed point $(144\\pi^2, 0)$ across the perturbative matching point $(60, 1.0)$ into the infrared Gaussian sink $(0, 0)$.



\---



\## 📦 Requirements \& Usage



\* Python $\\ge 3.8$

\* `numpy >= 1.24.0`

\* `scipy >= 1.10.0`

\* `sympy >= 1.12`

\* `matplotlib >= 3.7.0`



Install all dependencies via `pip` and execute the verification and figure-generation suite:



\~\~\~bash

pip install numpy scipy sympy matplotlib

python non\_perturbative\_frg\_bridge.py

\~\~\~



\---



\## 📖 Citation



If you use or verify this symbolic and numerical RG suite in your research, please cite the \*\*SCALE\*\* manuscript:



\~\~\~bibtex

@article{patel2026scale,

&#x20; title   = {Scale-Coupled Asymptotic Lattice Evolution (SCALE): Functional and Wilsonian Renormalization Group Flow, Heat-Kernel Running, and the Ultraviolet-to-Cosmological Bridge Across Emergent Chiral-Frame EFT},

&#x20; author  = {Patel, Dev S.},

&#x20; year    = {2026},

&#x20; month   = {dec},

&#x20; doi     = {10.5281/zenodo.24825564},

&#x20; url     = {https://doi.org/10.5281/zenodo.24825564}

}

\~\~\~



\---



\## 📄 License



This project is open-source and distributed under the \[MIT License](LICENSE).

