# Fermion Creation from Localized Mass Transitions in an Expanding Universe

This repository contains the numerical simulations, analytical derivations, and LaTeX source files for the research paper **"Fermion creation from localized mass transitions in an expanding universe"** by Alonso Rodríguez-Calleja.

The project bridges quantum field theory in curved spacetime with dynamical mass generation mechanisms, specifically focusing on non-gravitational cosmological fermion production and infrared-safe adiabatic regularization in the chiral limit.

## 📖 Project Overview

The manuscript and associated code cover the following key areas:

- **Non-Gravitational Conformal Breaking:** Investigation of fermion pair creation in a spatially flat FLRW universe driven by a rapid, dynamical physical mass transition ($\rho^{-1} \ll H^{-1}$) rather than gravitational expansion.
- **Exact Pöschl-Teller Solvability:** Analytical mapping of the mode equations for a hyperbolic step mass profile onto a complex Pöschl-Teller potential, yielding an exact, UV-finite particle production spectrum.
- **Resummed Adiabatic Regularization:** Proof that placing the full effective mass $M_{\text{eff}}(\eta)$ at zeroth adiabatic order performs an exact resummation of the derivative-free sector of the standard expansion, providing a parameter-free, infrared-safe subtraction scheme in the massless limit ($m \to 0$) with identical counterterms through third adiabatic order.
- **Real-Time Chiral Condensate & Backreaction:** Numerical integration of the renormalized chiral condensate $\langle \overline{\Psi}\Psi \rangle_{\text{ren}}$, demonstrating a strictly positive late-time plateau that partially screens the dynamical condensate, alongside an analysis of vanishing net chirality.

## 📂 Repository Structure

- `paper/` — .pdf file of the paper.
- `code/` — Python scripts for integrating the coupled bilinear differential system and evaluating the real-time renormalized condensate.
- `plots/` — High-resolution plots of the exact Bogoliubov production spectrum ($|\beta_k|^2$) and the real-time evolution of $a^3\langle\overline{\Psi}\Psi\rangle_{\text{ren}}$.

## 🚀 Key Results

1. **Exact Production Spectrum:** The Bogoliubov coefficient approaches the universal infrared limit $|\beta_{k \to 0}|^2 = 1/2$ and decays exponentially as $e^{-2\pi k / \rho}$ in the ultraviolet.
2. **Analytic Continuation of Adiabatic Subtraction:** The resummed scheme reproduces the standard Yukawa-Dirac counterterms term by term up to $\mathcal{O}(\lambda^3)$ while remaining regular when $M_{\text{eff}} \to 0$.
3. **Condensate Screening:** The asymptotic value $a^3\langle\overline{\Psi}\Psi\rangle_{\text{ren}} > 0$ indicates that dynamically produced fermions feed back to screen the mass-generating condensate.
