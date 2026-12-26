# Crank-Nicolson Field Emission — Time-Dependent Quantum Tunneling Simulation

This component implements a **1D time-dependent Schrödinger equation (TDSE) solver** using the unconditionally stable, unitary **Crank-Nicolson finite-difference scheme** to simulate electron wave-packet tunneling from a tungsten cathode ($\phi_W = 4.50\ \text{eV}$, $`\mathcal{E}_F = 5.78\ \text{eV}`$) under an extreme apex electric field ($E_{\text{peak}} = 5.0 \times 10^{11}\ \text{V/m}$) into ultra-high vacuum (UHV).

## 📊 Visual Output

The script renders a picometer-scale spatial snapshot of the real part of the electron wavefunction $\mathrm{Re}(\psi(x, t))$ after $t_{\text{sim}} = 32\ \text{as}$ across $x \in [-100, 120]\ \text{pm}$:

* **Incident & Reflected Wave ($x \leq 0$):** Displays the Gaussian wave packet initialized inside the tungsten metal ($x_0 = -45\ \text{pm}$, $\sigma = 14\ \text{pm}$) at Fermi kinetic energy $\mathcal{E}_F = 5.78\ \text{eV}$ and its partial reflection at the cathode surface ($x = 0$).
* **Tunneling Wave Inside Barrier ($0 \leq x \leq 9.0\ \text{pm}$):** Highlights the evanescent wavefunction decaying across the shaded triangular barrier up to the classical turning point $x_t = 9.0\ \text{pm}$.
* **Emitted Wave into UHV Vacuum ($x \geq 9.0\ \text{pm}$):** Maps the transmitted oscillatory wave packet propagating into free space, yielding a integrated transmission probability of $P_{\text{transmitted}} = 49.1\%$.

## 🛠️ Technical Details & Specifications

* **Mathematical Foundations:** Discretizes the 1D TDSE over $N_x = 2,400$ spatial grid nodes ($x \in [-120, 160]\ \text{pm}$) with a triangular vacuum potential $`V(x) = \max(0, \mathcal{E}_F + \phi_W - e E_{\text{peak}} x)`$, advancing 32 steps at $\Delta t = 1.0\ \text{as}$ ($10^{-18}\ \text{s}$):

$$i\hbar \frac{\partial \psi}{\partial t} = \left[-\frac{\hbar^2}{2m_e}\frac{\partial^2}{\partial x^2} + V(x)\right]\psi$$

* **Core Dependencies:** `numpy`, `scipy` (`scipy.sparse.diags`, `scipy.sparse.linalg.splu`), `matplotlib`.
* **Execution Paradigm:** Builds sparse tridiagonal Crank-Nicolson propagators, pre-factorizes the implicit matrix via sparse LU decomposition (`splu`) for fast time-stepping, integrates transmitted probability density beyond $x_t$, and renders a 300 DPI annotated figure.

## 🚀 Quick Start

1. Ensure you have the dependencies installed:
   ```bash
   pip install numpy scipy matplotlib
   ```
2. Run the computational script:
   ```bash
   python quantum_tunneling_crank_nicolson.py
   ```

## ⚖️ Legal Notice & Institutional Disclaimer

### Copyright & Intellectual Property
**Second Edition: Expanded and Revised**
© 2026, Javier Hidalgo Fernández. All rights reserved.
**ISBN:** 979-81-5319-284-0 
**D.L.:** CO 2406-2026

Without the written authorization of the copyright holder, the reproduction of this work, in whole or in part, is strictly prohibited. This explicitly includes the extraction, isolation, translation, or reuse for commercial purposes of the all-original Python source code scripts, and technical illustrations.

### Institutional Disclaimer & Academic Independence Statement
This academic work is an independent development that builds upon the public solution to the “Week 15: Maximal gravity” problem authored by David Morin (Department of Physics, Harvard University) on December 23, 2002. The simulations and adaptations to the electric field presented herein were designed, coded, and executed independently using Python, without the intervention of the original author.  This publication is an independent academic endeavor and is not affiliated with, sponsored by, or endorsed by David Morin or Harvard University.

### Digital Registry & Indexing
This volume and its associated technical supplements are officially registered in the **Safe Creative** international copyright registry under the verification tracking code: `2612208007842`. 

In strict compliance with global Open Science paradigms, the preliminary research manuscripts, source datasets, and executable computational models linked to this monograph are permanently archived and indexed for scholarly review across international scientific repositories, including **Zenodo (CERN)** and the **ResearchGate Scientific Network**.

* **Zenodo (CERN):** *https://zenodo.org/search?q=metadata.creators.person_or_org.name%3A%22Hidalgo%20Fern%C3%A1ndez%2C%20Javier%22&l=list&p=1&s=10&sort=bestmatch*

* **ResearchGate:**
*https://www.researchgate.net/profile/Javier-Hidalgo-Fernandez-2*

## 📄 Open-Source Code License

The computational Python source code contained in this repository is distributed openly under the **Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License (CC BY-NC-ND 4.0)**.

Under the explicit legal provisions of this Creative Commons framework:
* **Attribution (BY):** You must give appropriate credit, provide a link to the license, and indicate if changes were made.
* **Non-Commercial (NC):** You may not use this material or the underlying source code for commercial purposes, commercial distributions, or direct financial gain.
* **No-Derivatives (ND):** If you remix, transform, or build upon the material, you may not distribute the modified material or derivative source code.
