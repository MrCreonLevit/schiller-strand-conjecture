# Analytical Audit and Three-Dimensional Hard-Tube Monte Carlo Evaluation of the Strand Conjecture Derivations of the Fine-Structure Constant ($\alpha$)

*Prepared for Christoph Schiller (on behalf of Creon Levit) — December 2026*

---

## Abstract

We present a self-contained analytical audit and three-dimensional hard-tube computational test of Christoph Schiller's strand-tangle derivations of the fine-structure constant $\alpha$ across the 2021–2022 single-crossing twist-transfer integral (*Eur. Phys. J. Plus* 136, 79, 2021; *J. Geom. Phys.* 178, 104551, 2022) and the 2026 six-cone Gaussian fluctuation / de Vries $q$-series model (Kauffman & Schiller, Zenodo `21467195`, July 2026; Schiller, Zenodo `24293177`, Dec 2026). Rather than introducing adjustable parameters to fit $\alpha^{-1} \approx 137.036$, we test five specific, falsifiable geometric and statistical claims directly on topology-preserving, impenetrable 3D hard-tube tangles (diameter $d = 2\ell_{\text{Pl}}$) verified by exact swept-triangle continuous collision detection and periodic Alexander polynomial ($\Delta_K(t)$) invariants:

1. **Ensemble measure independence** across bending stiffness $\kappa \in \{0, 0.5, 2, 5\}$, boundary radius $R/d \in \{5, 10, 20, 40\}$, contour slack $\lambda \in \{1.10, 1.25, 1.50\}$, and pinned vs. cone-sliding boundary conditions;
2. **Steric twist-increase vs. twist-decrease clasp ratio $p_i/p_d$** for a 3D hard-tube Cantarella "simple clasp" (as explicitly suggested in Schiller 2022, §18);
3. **Relativistic Lorentz-contraction running** of $\alpha(\gamma_L)$ across $\gamma_L \in [1, 10^5]$ against exact one-loop QED vacuum polarization;
4. **Tight-tangle vs. thermal-average equivalence** via constrained hard-tube ropelength minimization; and
5. **Electric-charge universality** across five distinct charged Standard Model tangle topologies ($e^-, \mu^-, d, u, W^-$) alongside mirror positron ($e^+$) and electrically neutral ($\nu_e$, amphicheiral $4_1$) controls.

Across all five tests, the geometric assumptions required to obtain $\alpha^{-1} \approx 137$ fail systematically and quantitatively under explicit 3D hard-tube geometry. We detail the exact mathematical mechanisms behind each discrepancy, report complete convergence diagnostics and 95% confidence intervals, and summarize the structural requirements any future strand-based derivation of $\alpha$ would need to satisfy.

---

## Executive Summary of Findings

| Tested Claim / Assumption | Model Prediction / Assumption | Empirical Analytical & 3D Hard-Tube Result | Outcome |
| :--- | :--- | :--- | :--- |
| **1. Crossing-angle PDF $P(\delta)$** (2021–2022) | Isotropic $P(\delta) = \sin\delta$ ($\langle\delta\rangle = 57.30^\circ$) | Chiral $e^-$ tangle strongly favors near-orthogonal crossings: $\langle\delta\rangle = 64.1^\circ\text{--}66.4^\circ$, $\text{KS} = 0.137\text{--}0.190$ ($p < 10^{-30}$); shifts $\alpha_{2022}^{-1}$ *down* from $124.42$ to $120.38\text{--}121.57$ (away from $137.036$). By contrast, unknotted neutral $\nu_e$ yields $\langle\delta\rangle = 56.80^\circ$ ($\text{KS} = 0.016$). | **Not supported** |
| **2. Constant steric clasp ratio $p_i/p_d$** (2022) | Constant $p_i/p_d = 0.5 \pm 0.1$ independent of $\delta$ | Exact $90^\circ$ crossing symmetry forces $p_i(90^\circ)/p_d(90^\circ) = 1$. Static 3D clasp MC rises monotonically from $0.0905 \pm 0.0007$ ($15^\circ$) through $0.3815 \pm 0.0020$ ($45^\circ$) to $0.9988 \pm 0.0045$ ($90^\circ$), tracking $\tan(\delta/2)$ and reproduced by curved 3-strand core cutouts. Coupled integration gives $\alpha^{-1} = 162.0$ (with $\sin\delta$) or $224.8$ (with empirical $P(\delta)$); dynamic $\Delta L_{12}$ gives $253.1$; dynamic approach-sector gives $4{,}315$. | **Falsified** |
| **3. Tether-cone variance $\sigma^2 = \pi^2/16$ & continuum limit** (2026) | Measure-independent $\sigma^2 = \pi^2/16 = 0.6169\text{ rad}^2$ ($\sigma = 45.0^\circ$) | At $r = 0.5R$, $\sigma^2_{\text{eff}} \propto (R/d)^{-1}$ across $R/d \in [5,40]$: $0.155 \to 0.062 \to 0.029 \to 0.014$ at $\kappa=2$, collapsing $\alpha_0^{-1} \to 1$ as $R/d \to \infty$. Strongly non-invariant on every axis: $71\times$ radial-shell swing ($r/R \in [0.125, 0.80]$), $6.0\times$ drift at fixed $r = 2.5d$ across $R/d$, $10.3\times$ across slack $\lambda \in [1.10, 1.50]$, $3.05\times$ under cone-sliding BCs, $1.7\times$ across $\kappa \in [0, 5]$. | **Falsified** |
| **4. Positivity of 2026 projection integral** | Unbounded signed $\langle\cos 2\vartheta\cos 2\phi\rangle^{-2} = e^{\pi^2/2} = 139.05$ | Relies on unphysical negative probability weights outside $[-\pi/4, \pi/4]$ that cancel $60.7\%$ of the positive integral. Restricting to physical non-negative projections collapses $e^{\pi^2/2} = 139.05$ to $21.31\text{--}21.50$ analytically ($6.5\times$), and collapses the fine-tuned empirical inner shell ($R=20,\kappa=2,r=2.5d$) from $137.4$ to $29.1\text{--}29.6$ ($4.7\times$). | **Falsified** |
| **5. Charge discrimination via $\sigma^2$** (2026) | Charged chiral $e^-$ vs. electrically neutral $\nu_e$ and amphicheiral $4_1$ | Neutral amphicheiral $4_1$ ($\langle L_{\text{sum}}\rangle = 0.000 \pm 0.006$) has $\sigma^2_{\text{eff}}(0.5R) = 0.0628\text{--}0.0640$, indistinguishable from $e^-$ ($0.0615\text{--}0.0624$). Unknotted neutral $\nu_e$ has $3.45\times$ larger variance ($0.2151$). | **Falsified** |
| **6. QED running from Lorentz contraction** (2026) | Screening: $\Delta\alpha^{-1}(\gamma_L) \approx -\frac{2}{3\pi}\ln\gamma_L < 0$ ($\Delta\alpha^{-1}(10^3) = -1.289$) | Opposite sign (anti-screening, $\Delta\alpha^{-1} > 0$) and flat asymptotic saturation: isotropic boost saturates at $+0.351$ (saturation $R^2=0.954$ vs. log $R^2=0.875$); $\hat{z}$-boost saturates at $+27.55$; sterically re-equilibrated oblate MCMC ($\gamma_L \in [1,10]$) also shifts positively ($\Delta\alpha_{0,\text{signed}}^{-1} = +1.36$, $\Delta\alpha_{2022}^{-1} = +5.27$). | **Falsified** |
| **7. Tight-tangle $\approx$ thermal average** (2026) | Minimum-ropelength core matches thermal ensemble average | Tight $e^-$ ($R/d=10$) locks at $\delta^{\text{tight}} = 87.72^\circ$, $s = 1.000\,d$, $\alpha_{2022}^{-1} = 202.88$, $\sigma^2_{\text{tight}}(5d) = 0.00531$, whereas thermal $e^-$ sits at $\langle\delta\rangle = 65.0^\circ\text{--}65.9^\circ$, $\langle s/d\rangle = 1.76\text{--}2.03$, $\alpha_{2022}^{-1} = 120.6\text{--}121.7$, $\sigma^2(5d) = 0.0506\text{--}0.0834$. Across species, tightening shifts $e^-, \mu^-, d, u$ *up* $+15^\circ\text{--}23^\circ$ but collapses $W^-$ *down* $-34.3^\circ$ to $17.11^\circ$ ($\alpha_{2022}^{-1} = 351.6$). | **Falsified** |
| **8. Electric-charge universality** ($e^-, \mu^-, d, u, W^-$) | Identical intrinsic $\alpha$ per unit charge across all elementary charged tangles | In 2026 six-cone model at $R/d=10, \kappa=2$: $\mu^-$ (identical $Q=-1$ and 6 cubic tethers to $e^-$) has $4.74\times$ larger $\sigma^2(5d)$ ($0.2916$ vs. $0.0615$), giving $\alpha_{0,\mu^-}/\alpha_{0,e^-} = 0.188$ ($-81.2\%$ at $r=5d$) and $0.058$ ($17.2\times$ drop at $r=2.5d$). Across all 5 charged species, $\alpha_{0,X}/\alpha_{0,e}$ spans $6.8\text{--}7.4\times$ ($r=5d$) and $77\text{--}110\times$ ($r=2.5d$). In 2022 model coupled to 3D clasp $R(\delta)$, $\alpha_X/\alpha_e$ spans $2.12\times$ ($W^-: 0.590$ to $u: 1.252$). | **Falsified** |

---

## 1. Analytical Audit of the 2019–2026 Strand Derivations of $\alpha$

### 1.1 Evolution of the Four Mathematical Formulations

Across 2019–2026, the strand conjecture's quantitative derivations of $\alpha$ progressed through four distinct mathematical prescriptions:

| Stage | Primary Source | Method | Exact Central Value | Author's Stated Status / Precision Comparison |
| :--- | :--- | :--- | :--- | :--- |
| **0 (Pre-2019)** | *Motion Mountain Vol. VI*, Ch. 12, Eq. (210) | 4th-power trigonometric precession integral | $\sqrt{\alpha} \approx 0.15$ ($\alpha \approx 1/44$) | Withdrawn as an educated guess |
| **1 (2019 / 2021)** | *Phys. Part. Nucl.* 50 (2019) §18; *Eur. Phys. J. Plus* 136, 79 (2021), §24, Eqs. (37)–(39) | Single-crossing twist-transfer triple integral ($p_d$ only) | $\sqrt{\alpha} = \frac{71}{280\sqrt{2}} = 0.179302$, $\alpha^{-1} = \frac{156800}{5041} = 31.1049$ | Overestimate (*"There is no agreement"*) |
| **2 (2022–2025)** | *J. Geom. Phys.* 178, 104551 (2022), §18, Eqs. (5)–(9) | Same triple integral with net $p = p_d - p_i \approx (0.5 \pm 0.1)p_d$ | $\sqrt{\alpha} = \frac{71}{560\sqrt{2}} = 0.089651$, $\alpha^{-1} = 124.4198$ | Rounded to $1/126$ with bracket $1/278 < \alpha < 1/69$ (*"most probably, just a lucky hit"*) |
| **3 (July–Dec 2026)** | Kauffman & Schiller, Zenodo `21467195` (July 2026) §29; Schiller, Zenodo `24293177` (Dec 2026) §6 | Complete pivot: unbounded 2D Gaussian six-cone model + virtual-photon alignment series reproducing de Vries's (2004) $q$-series | $\alpha_0^{-1} = e^{\pi^2/2} = 139.0456$; resummed $\alpha^{-1} = 137.035\,999\,095\,83$ | $+3.87\sigma$ vs. CODATA 2022, $+4.68\sigma$ vs. electron $g-2$ (2023), $+10.02\sigma$ vs. Rb (2020), $-1.85\sigma$ vs. Cs (2018) |

### 1.2 Exact Reconstruction and Sensitivity of the 2021–2022 Single-Crossing Integral

In Schiller (2021, §24, Eqs. 37–39) and Schiller (2022, §18, Eqs. 5–9), a local skew crossing of two strands separated along $\hat{\mathbf{z}}$ is parameterized in the equatorial $xy$-plane by unit tangent vectors at acute opening angle $\delta \in [0, \pi/2]$:
$$\hat{\mathbf{u}}_1 = \left(\cos\frac{\delta}{2},\; \sin\frac{\delta}{2},\; 0\right), \qquad \hat{\mathbf{u}}_2 = \left(\cos\frac{\delta}{2},\; -\sin\frac{\delta}{2},\; 0\right).$$
An incident photon arrives along $\hat{\mathbf{k}}(\beta, \gamma) = (\cos\beta\cos\gamma, \sin\beta\cos\gamma, \sin\gamma)$. Equating the twist-decreasing crossing-switch probability to $p_d = (\hat{\mathbf{u}}_1 \cdot \hat{\mathbf{k}})(\hat{\mathbf{u}}_2 \cdot \hat{\mathbf{k}}) = \cos^2\gamma\cos(\beta - \delta/2)\cos(\beta + \delta/2)$ and the induced phase-vector change to $\nu = 2\sin\delta\cos\beta\cos\gamma$, averaging over photon direction $\frac{1}{4\pi}\cos\gamma\,d\gamma\,d\beta$, polarization ($\frac{1}{2}$), crossing-angle density $P(\delta) = \sin\delta$, and multiplying by $3$ for the three chiral crossings of the electron yields:
$$\sqrt{\alpha}_{\text{2021}} = \frac{3}{8\pi} \int_{0}^{\pi/2} d\delta \int_{-\pi/2+\delta/2}^{\pi/2-\delta/2} d\beta \int_{-\pi/2}^{\pi/2} d\gamma \; p_d(\delta,\beta,\gamma)\,\nu(\delta,\beta,\gamma)\,\sin\delta\cos\gamma.$$

This triple integral factorizes analytically into a single-crossing $\delta$-kernel:
$$\int_{-\pi/2}^{\pi/2} \cos^4\gamma\,d\gamma = \frac{3\pi}{8}, \qquad \int_{-(\frac{\pi}{2}-\frac{\delta}{2})}^{\frac{\pi}{2}-\frac{\delta}{2}} \cos\beta\left(\cos^2\frac{\delta}{2}\cos^2\beta - \sin^2\frac{\delta}{2}\sin^2\beta\right)d\beta = \frac{4}{3}\cos^3\frac{\delta}{2},$$
giving the exact reduced kernel
$$\sqrt{\alpha}_{\text{2021}} = \int_{0}^{\pi/2} \underbrace{\frac{3}{8}\sin\delta\cos^3\!\left(\frac{\delta}{2}\right)}_{K_{2021}(\delta)}\, P(\delta)\, d\delta.$$
For $P(\delta) = \sin\delta$, exact integration yields $\sqrt{\alpha}_{\text{2021}} = \frac{71}{280\sqrt{2}} \approx 0.17930208$ ($\alpha_{\text{2021}}^{-1} = \frac{156800}{5041} \approx 31.1049395$). Introducing the constant twist-increase subtraction $p_i = (0.5 \pm 0.1)p_d$ in 2022 multiplies $\sqrt{\alpha}$ by $1 - p_i/p_d = 0.5$, yielding exact $\alpha_{\text{2022}}^{-1} = 124.4197580$.

Direct quadrature audit exposes substantial sensitivity to internal ambiguities in the integral specification:

| Specification / Variant of the 2021–2022 Integral | $\sqrt{\alpha}$ | $\alpha^{-1}$ | Structural Origin |
| :--- | :---: | :---: | :--- |
| 2021 baseline (Eq. 39, exact) | $0.179302$ | $31.10$ | Exact $\frac{71}{280\sqrt{2}}$ |
| 2021 with prose $\beta$-limits $[-\delta/2, +\delta/2]$ | $0.130230$ | $58.96$ | Prose in 2021 (p. 61) & 2022 (p. 36) states $[-\delta/2, \delta/2]$; integral uses $[-\frac{\pi}{2}+\frac{\delta}{2}, \frac{\pi}{2}-\frac{\delta}{2}]$ |
| 2021 with radian phase $\nu = \pi\sin\delta\cos\beta\cos\gamma$ | $0.281647$ | $12.61$ | 2019 §18 states $\pi$-radian shift vs. vector chord $2\sin\delta$ ($\pi^2/4 = 2.47\times$ on $\alpha$) |
| 2021 with uniform $P(\delta) = 2/\pi$ | $0.157224$ | $40.45$ | Sensitivity to crossing-angle ensemble |
| 2021 integrating both symmetric incidence wedges ($\beta$ and $\beta+\pi$) | $0.358604$ | $7.78$ | Sphere normalization $4\pi$ vs. single-wedge integration |
| **2022 baseline ($p_i/p_d = 0.5$)** | **$0.089651$** | **$124.42$** | Exact $\frac{71}{560\sqrt{2}}$ (rounded by author to $1/126$) |
| 2022 with radian phase $\nu = \pi\sin\delta\cos\beta\cos\gamma$ | $0.140824$ | $50.43$ | Falls outside stated bracket $[69, 278]$ |
| 2022 with angle-dependent $p_i/p_d = \tan^2(\delta/2)$ | $0.111117$ | $80.99$ | Satisfies exact $p_i(\pi/2) = p_d(\pi/2)$ symmetry |
| 2022 with complementary $p_i = [p_d(\pi-\delta,\beta,\gamma)]_+$ | $0.130033$ | $59.14$ | Symmetric complementary-wedge geometry |

**Exact $\delta = \pi/2$ symmetry constraint:** At $\delta = \pi/2$, the two local crossing strands are orthogonal. The opening wedge for untwisting ($\delta = \pi/2$) and the complementary wedge for over-twisting ($\pi - \delta = \pi/2$) are geometrically isometric under a $90^\circ$ rotation about $\hat{\mathbf{z}}$. Consequently, any local steric clasp mechanism must satisfy $p_i(\pi/2)/p_d(\pi/2) = 1$ (zero net transfer at $\delta = \pi/2$), contradicting a uniform $p_i/p_d = 0.5$ across $\delta$.

### 1.3 Audit of the 2026 Six-Cone Gaussian Model and de Vries $q$-Series

In Kauffman & Schiller (July 2026, §29) and Schiller (Dec 2026, §6), the single-crossing integral is replaced by a six-cone tether-fluctuation model. The electron's six tethers fluctuate inside maximal non-overlapping kissing cones of half-angle $\pi/4$ around $\pm\hat{\mathbf{x}}, \pm\hat{\mathbf{y}}, \pm\hat{\mathbf{z}}$. Postulating an absorption amplitude $p(\vartheta, \phi) = \cos 2\vartheta \cos 2\phi$ and averaging over an unbounded 2D Gaussian on $\mathbb{R}^2$ with variance $\sigma^2$ per angle yields:
$$p = \int_{-\infty}^{\infty}\int_{-\infty}^{\infty} \frac{e^{-(\vartheta^2+\phi^2)/(2\sigma^2)}}{2\pi\sigma^2} \cos 2\vartheta \cos 2\phi \, d\vartheta\, d\phi = e^{-4\sigma^2}, \qquad \alpha_0 = p^2 = e^{-8\sigma^2}.$$
Setting $\sigma = \pi/4$ ($\sigma^2 = \pi^2/16 \approx 0.61685\text{ rad}^2$) yields $\alpha_0 = e^{-\pi^2/2} \approx 1/139.045637$. Applying a recursive virtual-photon alignment series reproduces Hans de Vries's (2004) $q$-series fixed point:
$$\alpha = e^{-\pi^2/2}\left(\sum_{n=0}^{\infty} \frac{\alpha^n}{(2\pi)^{n(n-1)/2}}\right)^2 \implies \alpha_{\text{dV}}^{-1} = 137.035\,999\,095\,829\,700\dots$$

Three critical mathematical features emerge on inspection:

1. **Dependence on negative probability weights:** For $\sigma = \pi/4$, $31.7\%$ of each 1D Gaussian lies outside the physical kissing cone $[-\pi/4, \pi/4]$, where $\cos 2\vartheta < 0$. These negative weights cancel $60.7\%$ of the positive integral inside $[-\pi/4, \pi/4]$. Enforcing non-negative physical weights immediately collapses $\alpha_0^{-1}$ by a factor of $6.5\times$:

| 2026 Gaussian Cone Prescription ($\sigma = \pi/4$ unless noted) | $p_{\text{1D}}$ | $p_{\text{2D}}$ | $\alpha_0^{-1}$ | Deviation from $139.05$ |
| :--- | :---: | :---: | :---: | :---: |
| **Unbounded signed $\cos 2x$ (Kauffman–Schiller Eq. 31)** | $0.291213$ | $0.084805$ | **$139.05$** | baseline |
| **Truncated to physical cone $[-\pi/4, \pi/4]$** | $0.464416$ | $0.215683$ | **$21.50$** | $-84.5\%$ ($6.47\times$ smaller) |
| **Clamped non-negative $\max(0, \cos 2x)$ on $\mathbb{R}$** | $0.465442$ | $0.216637$ | **$21.31$** | $-84.7\%$ ($6.53\times$ smaller) |
| **Absolute value $|\cos 2x|$ on $\mathbb{R}$** | $0.639672$ | $0.409180$ | **$5.97$** | $-95.7\%$ ($23.3\times$ smaller) |
| **Signed $\cos 2x$ with uniform-cone $\sigma = \pi/(4\sqrt{3})$** | $0.662832$ | $0.439346$ | **$5.18$** | $-96.3\%$ ($26.8\times$ smaller) |

2. **Measure, combinatorics, and screening sign:** Setting $\sigma = \pi/4$ equates a Gaussian standard deviation to a hard geometric cone boundary without derivation from strand mechanics, drops the factor of $3$ for the three crossings present in 2021–2022, introduces an un-derived $4\pi$ normalization domain $[-2\pi, 2\pi]$ to obtain $1/(2\pi)$ at second order, and has virtual $e^+e^-$ / photon loops *increase* $\alpha$ from $1/139.05$ to $1/137.036$ (opposite in sign to QED vacuum-polarization screening).
3. **Current experimental tension with precision determinations of $\alpha$:**

| Determination | $\alpha^{-1}$ | Difference from $\alpha_{\text{dV}}^{-1}$ | Tension |
| :--- | :--- | :---: | :---: |
| Parker et al. (2018), Cs recoil (*Science* 360, 191) | $137.035\,999\,046(27)$ | $-4.98 \times 10^{-8}$ | $-1.85\sigma$ |
| Morel et al. (2020), Rb recoil (*Nature* 588, 61) | $137.035\,999\,206(11)$ | $+1.10 \times 10^{-7}$ | $+10.02\sigma$ |
| Fan et al. (2023), electron $g-2$ (*Phys. Rev. Lett.* 130, 071801) | $137.035\,999\,166(15)$ | $+7.02 \times 10^{-8}$ | $+4.68\sigma$ |
| **CODATA 2022 recommended value** | **$137.035\,999\,177(21)$** | **$+8.12 \times 10^{-8}$** | **$+3.87\sigma$** |

---

## 2. Computational Methodology, Topological Invariants, and Verification

Because no canonical Lebesgue measure exists on the infinite-dimensional space of 3D embedded curves of hard-tube diameter $d = 2\ell_{\text{Pl}}$, Schiller's claim that average geometric observables are universal and independent of microscopic fluctuation statistics (2026 Dec, p. 17) can be tested directly by sampling a well-defined family of topology-preserving hard-tube ensembles and varying every microscopic parameter.

### 2.1 Hard-Tube Discretization, Hamiltonian, and Boundary Conditions

- **Units and bead-chain representation:** Hard-tube diameter $d \equiv 1$ (radius $r = 0.5$). Each open strand $s$ is discretized as a piecewise-linear chain of $N$ vertices $\mathbf{x}_{s,0}, \dots, \mathbf{x}_{s,N-1} \in \mathbb{R}^3$ with bond lengths $b_i = \|\mathbf{x}_{s,i+1} - \mathbf{x}_{s,i}\| \in [0.45d, 0.55d]$ (target $b_0 = 0.50d$, keeping radial scalloping $\le 3.9\%$ and preventing picket-fence leakage). Contour length is parameterized by slack factor $\lambda_{\text{slack}}$ (baseline $\lambda_{\text{slack}} = 1.25$, giving $N = \lceil 2R\lambda_{\text{slack}}/b_0 \rceil + 1 = \{26, 51, 101, 201\}$ for $R/d \in \{5, 10, 20, 40\}$; $N = 71$ for the 9-crossing muon at $R/d = 10$).
- **Excluded volume and curvature:** Every non-adjacent segment pair $(e_a, e_b)$ satisfies exact 3D segment–segment minimum distance $D(e_a, e_b) \ge d$ (Ericson clamped solver verified to $<10^{-12}$ against analytical solutions), and adjacent triplets satisfy discrete circumradius $R_{\text{curv}} \ge d/2$ (Gonzalez–Maddocks thickness).
- **Worm-like chain (WLC) ensemble Hamiltonian:**
  $$\beta H(\mathbf{X}) = U_{\text{hard-tube}}(\mathbf{X}) + \kappa \sum_{s} \sum_{i=0}^{N-3} \left(1 - \hat{\mathbf{t}}_{s,i} \cdot \hat{\mathbf{t}}_{s,i+1}\right), \qquad \hat{\mathbf{t}}_{s,i} = \frac{\mathbf{e}_{s,i}}{\|\mathbf{e}_{s,i}\|},$$
  spanning purely entropic flexible hard tubes ($\kappa = 0$) to strongly semiflexible chains ($\kappa = 5$, persistence length $\ell_p \approx 2.5d$).
- **Boundary conditions on $S^2(R)$:** Baseline runs pin the asymptotic tether endpoints on $S^2(R)$ to preserve cyclic tangle identity; a dedicated sensitivity control allows endpoints to slide freely inside six disjoint spherical caps of half-angle $\alpha_{\text{cap}} = \pi/4 - 0.05\text{ rad}$ (`cone_slide`).

### 2.2 Topology-Preserving MCMC, Exact CCD, and Alexander Polynomial Verification

All compute-intensive kernels are implemented in C++17 with OpenMP parallelization across $M = 8$ independent chains per parameter cell (independent SplitMix64 streams). Each sweep combines symmetric single-bead displacements (weight 60%, tuned during the first half of burn-in to 35–42% acceptance and frozen thereafter) and multi-scale crankshaft rotations (weight 30–40%, spanning 2 to $\min(64, N-2)$ beads, 78–89% acceptance). Every trial move passes **exact swept-triangle continuous collision detection (CCD)** (Möller–Trumbore ray–triangle intersection over linearly interpolated segment trajectories), mathematically forbidding strand tunneling. Independently of CCD, every chain undergoes periodic exact **Alexander polynomial** $\Delta_K(t)$ computation (via Wirtinger presentation and unit-circle DFT on the canonical exterior boundary closure) every $10^4$ sweeps, plus exact 3D Gauss writhe $\text{Wr}$ and open-strand linking integrals $L_{ab}$ (Banchoff / Klenin–Langowski formula). Across all production sweeps (over 700 periodic checks) and a dedicated $>10^6$-accepted-move stress test, **zero topological violations occurred**.

### 2.3 Multi-Species Tangle Initializers and Canonical Closures

To test charge universality and neutral controls, eight tangle species were constructed matching Schiller's tangle diagrams (2021 Figs. 19–20; 2022 Figs. 7–8; Kauffman & Schiller 2026 Figs. 16 & 43):

| Species | $Q$ | Strands / Tethers | Tether Geometry on $S^2(R)$ | Core Topology & Canonical Closure Invariant | Init. $L_{\text{sum}}$ |
| :--- | :---: | :---: | :--- | :--- | :---: |
| **$e^-$** | $-1$ | 3 / 6 | Cubic octahedral $(\pm x, \pm y, \pm z)$, $\theta_{\text{cone}} = 45.00^\circ$ | Chiral alternating 3-crossing triangle $\Delta_3 = \sigma_2\sigma_1\sigma_2$; trefoil $3_1$ closure $\Delta(t) = t - 1 + t^{-1}$, $|\Delta(-1)| = 3$ | $-1.429$ |
| **$e^+$** | $+1$ | 3 / 6 | Cubic octahedral, $\theta_{\text{cone}} = 45.00^\circ$ | Mirror core $\Delta_3^{-1}$; mirror trefoil $\overline{3_1}$, $|\Delta(-1)| = 3$ | $+1.429$ |
| **$\mu^-$** | $-1$ | 3 / 6 | Cubic octahedral, $\theta_{\text{cone}} = 45.00^\circ$ | $\Delta_3$ + 6-crossing Borromean Higgs braid $(\sigma_2\sigma_1^{-1})^3$ (9 crossings, net chirality $-3$); closure $\Delta(t) = 2t - 3 + 2t^{-1}$, $|\Delta(-1)| = 7$ | $-1.500$ |
| **$d$** | $-1/3$ | 2 / 4 | Regular tetrahedron, $\theta_{\text{cone}} = 54.74^\circ$ | 2-strand 1-crossing rational tangle $[-1]$; canonical $+2$-twist closure gives $3_1$ ($|\Delta(-1)| = 3$; unknotted chords give $1$) | $-0.811$ |
| **$u$** | $+2/3$ | 2 / 4 | Regular tetrahedron, $\theta_{\text{cone}} = 54.74^\circ$ | 2-strand 2-crossing full positive twist $[+2]$; canonical $-1$-twist closure gives $3_1$ ($|\Delta(-1)| = 3$; unknotted chords give $1$) | $+1.163$ |
| **$W^-$** | $-1$ | 3 / 6 | Asymptotically collinear bundle along $\pm\hat{\mathbf{z}}$ ($\sim 15^\circ$ pair angle) | Identical 3-crossing chiral core $\Delta_3$ to $e^-$; planar exterior closure gives $3_1$ ($|\Delta(-1)| = 3$) | $-1.481$ |
| **$\nu_e$** | $0$ | 3 / 6 | Mirror-symmetric octahedral ($-x\to+y, -y\to+x, -z\to+z$) | Unknotted twisted triple (0 minimal crossings); trivial closure $\Delta(t) = 1$, $|\Delta(-1)| = 1$ | $0.000$ |
| **$4_1$** | $0$ | 3 / 6 | Cubic octahedral, $\theta_{\text{cone}} = 45.00^\circ$ | Amphicheiral 4-crossing braid $\sigma_1\sigma_2^{-1}\sigma_1\sigma_2^{-1}$; figure-eight closure $\Delta(t) = -t + 3 - t^{-1}$, $|\Delta(-1)| = 5$ | $0.000$ |

### 2.4 Constrained Tight-Tangle Ropelength Minimization

To compute minimum-ropelength ("tight") shapes under identical hard-tube and topological constraints, we minimize total contour length $\mathcal{L}(\mathbf{X}) = \sum_s \sum_{i=0}^{N-2} \|\mathbf{x}_{s,i+1} - \mathbf{x}_{s,i}\|$ with endpoints pinned on $S^2(R)$ via projected-gradient descent with active hard-tube contact-normal projection, tangential bond equalization, log-linear step annealing ($0.14d \to 2\times 10^{-4}d$), and exact per-move enforcement of $D(e_a, e_b) \ge d$, $R_{\text{curv}} \ge d/2$, and swept-triangle CCD. Every species at $R/d = 10$ was minimized independently from **4 distinct starts** (the analytical initializer plus 3 equilibrated thermal $\kappa = 2$ MCMC snapshots), verifying multi-start convergence and exact $\Delta_K(t)$ preservation on all 37 tight-tangle runs.

### 2.5 Automated Verification Suite and Convergence Criteria

All production runs are gated behind **19 automated verification tests** (all 19/19 passing), covering:
- **Exact analytical benchmarks:** Quadrature verification of 2021, 2022, all 7 integral sensitivity variants, 2026 Gaussian cone variants, de Vries fixed point to $<10^{-12}$, and exact vs. asymptotic 1-loop QED Uehling limits.
- **Exact geometry & CCD parity:** 12 analytical 3D segment–segment edge cases, 500 random C++/NumPy parity pairs ($<10^{-12}$), 7 adversarial swept-triangle tunneling tests, exact circular circumradius ($R_{\text{curv}} = 0.5$ to $10^{-12}$), and infinite-line Gauss linking ($\pm 0.5$).
- **Statistical mechanics & symmetries:** Free-end single WLC chain reproducing the exact analytical Langevin tangent correlation $\langle \hat{\mathbf{t}}_i \cdot \hat{\mathbf{t}}_{i+1} \rangle = \coth\kappa - 1/\kappa$ across $\kappa \in \{0, 0.5, 2, 10\}$; exact $e^+ \leftrightarrow e^-$ parity mirror symmetry; zero chiral asymmetry for $\nu_e$; exact $\delta = \pi/2$ clasp ratio $p_i/p_d = 1$ in both static and dynamic MC.
- **Topological invariance & breaker tests:** $>10^6$-accepted-move invariance on $e^-$, plus explicit topology-breaker unit tests verifying that illicit strand passage or chord straightening immediately raises a topological assertion failure for every species ($e^-, \mu^-, d, u, W^-$).

Every primary MCMC cell is automatically extended until multi-chain split Gelman–Rubin $\max\hat{R} < 1.02$ and Madras–Sokal effective sample size $\min\text{ESS} \ge 1{,}000$ across crossing angle $\bar{\delta}$, tether variance $\sigma^2_{\text{eff}}$, and bending energy $E_{\text{bend}}$. All nonlinear observables report 95% circular moving-block bootstrap confidence intervals (block length $\ge 4\tau_{\text{int}}$).

---

## 3. Fluctuating Electron Tangle Ensembles and Measure Independence

### 3.1 Primary $4 \times 4$ Measure Sweep ($R/d \in \{5, 10, 20, 40\} \times \kappa \in \{0, 0.5, 2, 5\}$)

All 16 cells of the primary electron sweep converged cleanly ($\max\hat{R} \le 1.0088$, $\min\text{ESS} \ge 1{,}098$) with zero topological violations:

| $(R/d, \kappa)$ | $N$ | Sweeps / Chain | $\max\hat{R}$ | $\min\text{ESS}$ | $\langle\delta\rangle$ ($^\circ$) | KS vs $\sin\delta$ | Med. $s/d$ | $\alpha_{2022}^{-1}$ [95% CI] | $\sigma^2_{\text{eff}}(0.5R)$ [95% CI] | $\alpha_{0,\text{signed}}^{-1}$ ($0.5R$) | $\langle\sum\epsilon_k\rangle$ | $\langle L_{\text{sum}}\rangle$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `(5, 0)` | 26 | 16,000 | 1.0016 | 2,129 | 65.65 | 0.1731 | 1.33 | 121.30 [120.59, 122.03] | 0.1233 [0.1207, 0.1259] | 2.67 | $-2.93$ | $-1.34$ |
| `(5, 0.5)` | 26 | 16,000 | 1.0025 | 2,178 | 65.73 | 0.1770 | 1.34 | 121.13 [120.43, 121.96] | 0.1285 [0.1253, 0.1314] | 2.77 | $-2.93$ | $-1.34$ |
| `(5, 2)` | 26 | 16,000 | 1.0045 | 1,884 | 66.11 | 0.1846 | 1.40 | 121.10 [120.45, 121.84] | 0.1547 [0.1503, 0.1593] | 3.31 | $-2.94$ | $-1.33$ |
| `(5, 5)` | 26 | 16,000 | 1.0046 | 1,573 | 66.42 | 0.1899 | 1.48 | 121.57 [120.91, 122.20] | 0.2087 [0.2024, 0.2154] | 4.65 | $-2.95$ | $-1.31$ |
| `(10, 0)` | 51 | 20,000 | 1.0029 | 1,547 | 64.97 | 0.1596 | 1.61 | 120.63 [120.09, 121.20] | 0.0504 [0.0493, 0.0514] | 1.50 | $-2.91$ | $-1.41$ |
| `(10, 0.5)` | 51 | 20,000 | 1.0074 | 1,443 | 65.01 | 0.1584 | 1.62 | 120.38 [119.73, 121.07] | 0.0530 [0.0513, 0.0546] | 1.53 | $-2.92$ | $-1.41$ |
| `(10, 2)` | 51 | 20,000 | 1.0061 | 1,201 | 65.18 | 0.1602 | 1.70 | 120.85 [120.17, 121.50] | 0.0624 [0.0606, 0.0641] | 1.65 | $-2.93$ | $-1.40$ |
| `(10, 5)` | 51 | 20,000 | 1.0055 | 1,098 | 65.89 | 0.1781 | 1.84 | 121.19 [120.52, 121.81] | 0.0834 [0.0814, 0.0854] | 1.95 | $-2.95$ | $-1.39$ |
| `(20, 0)` | 101 | 32,000 | 1.0073 | 1,383 | 64.45 | 0.1459 | 2.00 | 121.13 [120.32, 121.93] | 0.0236 [0.0229, 0.0245] | 1.21 | $-2.90$ | $-1.44$ |
| `(20, 0.5)` | 101 | 32,000 | 1.0041 | 1,403 | 64.70 | 0.1509 | 2.01 | 120.56 [119.74, 121.38] | 0.0245 [0.0239, 0.0251] | 1.22 | $-2.91$ | $-1.44$ |
| `(20, 2)` | 101 | 32,000 | 1.0051 | 1,162 | 64.66 | 0.1502 | 2.11 | 120.80 [119.99, 121.67] | 0.0285 [0.0278, 0.0293] | 1.26 | $-2.91$ | $-1.44$ |
| `(20, 5)` | 101 | 62,120 | 1.0022 | 1,494 | 64.87 | 0.1573 | 2.35 | 121.49 [120.95, 122.05] | 0.0395 [0.0385, 0.0404] | 1.37 | $-2.92$ | $-1.43$ |
| `(40, 0)` | 201 | 98,580 | 1.0088 | 1,661 | 64.26 | 0.1425 | 2.51 | 121.33 [120.67, 122.05] | 0.0112 [0.0108, 0.0117] | 1.09 | $-2.89$ | $-1.47$ |
| `(40, 0.5)` | 201 | 105,480 | 1.0079 | 1,713 | 64.13 | 0.1371 | 2.60 | 121.36 [120.87, 121.90] | 0.0118 [0.0114, 0.0122] | 1.10 | $-2.89$ | $-1.47$ |
| `(40, 2)` | 201 | 103,860 | 1.0049 | 1,298 | 64.36 | 0.1438 | 2.77 | 121.34 [120.74, 121.96] | 0.0142 [0.0138, 0.0146] | 1.12 | $-2.90$ | $-1.46$ |
| `(40, 5)` | 201 | 112,560 | 1.0050 | 1,145 | 64.51 | 0.1488 | 3.09 | 121.46 [120.96, 121.91] | 0.0196 [0.0191, 0.0202] | 1.17 | $-2.91$ | $-1.46$ |

![Figure 1: Crossing-angle and inter-strand separation distributions for the 3-strand chiral electron tangle across bending stiffness and boundary scale, compared to P(delta) = sin(delta) and the achiral neutrino control.](figures/fig1_crossing_angles_and_separations.png)
*Figure 1. Empirical core crossing-angle distributions $P(\delta)$ and shortest separations $P(s/d)$ for the 3-strand chiral electron tangle across $\kappa \in \{0, 0.5, 2, 5\}$ and $R/d \in \{5, 10, 20, 40\}$, compared against Schiller's assumed $P(\delta) = \sin\delta$ and the achiral electron-neutrino ($\nu_e$) control.*

**Key observations on crossing geometry:**
- Hard-tube excluded volume and chiral braiding strongly suppress acute crossing angles, shifting $P(\delta)$ toward orthogonal crossings ($\langle\delta\rangle = 64.1^\circ\text{--}66.4^\circ$ vs. $57.30^\circ$ for $\sin\delta$, $\text{KS} \in [0.137, 0.190]$). Plugging empirical $P(\delta)$ into Schiller's 2022 integral (with $p_i/p_d = 0.5$ held fixed) moves $\alpha_{2022}^{-1}$ slightly *away* from $137.036$ ($124.42 \to 120.38\text{--}121.57$).
- Median core separation $s/d$ does not lock at Planck contact $s = d$, instead expanding steadily with both $R/d$ and $\kappa$ from $1.33d$ at $(5, 0)$ to $3.09d$ at $(40, 5)$.

### 3.2 Tether-Cone Variance, Continuum Collapse, and Radial-Shell Non-Invariance

At the midpoint shell $r = 0.5R$, the isotropic polar tether variance $\sigma^2_{\text{eff}} = \frac{1}{2}\mathbb{E}[\theta_{\text{polar}}^2]$ obeys a clean $1/(R/d)$ scaling law across an 8-fold increase in boundary radius ($0.1547 \to 0.0624 \to 0.0285 \to 0.0142$ at $\kappa = 2$). In the physical continuum limit $R/d \to \infty$ (where particle Compton or measurement scales vastly exceed the Planck strand diameter), $\sigma^2_{\text{eff}}(0.5R) \to 0$ and $\alpha_0^{-1} \to 1$, never approaching $\sigma^2 = \pi^2/16 = 0.6169$ or $\alpha_0^{-1} = 139.05$.

Measuring across concentric radial shells at the reference cell $(R/d = 20, \kappa = 2)$ reveals an additional $71\times$ radial non-invariance and confirms the sign-cancellation artifact empirically:

| Shell Radius $r$ ($r/R$) | $\sigma^2_{\text{eff}}$ [95% CI] | $\sigma_{\text{eff}}$ ($^\circ$) | Fraction outside $[-\frac{\pi}{4}, \frac{\pi}{4}]^2$ | $\alpha_{0,\text{signed}}^{-1}$ [95% CI] | $\alpha_{0,\text{trunc}}^{-1}$ [95% CI] | $\alpha_{0,\text{clamp}}^{-1}$ [95% CI] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $r = 2.5d$ ($0.125R$) | $0.6397$ [$0.6188, 0.6612$] | $45.83^\circ$ | $55.7\%$ | $137.38$ [$103.0, 193.4$] | **$29.63$** [$27.3, 32.7$] | **$29.09$** [$26.9, 31.7$] |
| $r = 4.0d$ ($0.200R$) | $0.2197$ [$0.2095, 0.2326$] | $26.86^\circ$ | $15.8\%$ | $5.25$ [$4.93, 5.59$] | **$4.63$** [$4.41, 4.89$] | **$4.63$** [$4.40, 4.86$] |
| $r = 10.0d$ ($0.500R$) | $0.0285$ [$0.0278, 0.0293$] | $9.67^\circ$ | $0.003\%$ | $1.26$ [$1.25, 1.26$] | **$1.26$** [$1.25, 1.26$] | **$1.26$** [$1.25, 1.26$] |
| $r = 16.0d$ ($0.800R$) | $0.0090$ [$0.0087, 0.0093$] | $5.44^\circ$ | $0.0\%$ | $1.075$ [$1.073, 1.077$] | **$1.075$** [$1.073, 1.077$] | **$1.075$** [$1.073, 1.077$] |

Even at the single fine-tuned inner shell $r = 2.5d$ of $(R/d=20, \kappa=2)$ where $\sigma^2_{\text{eff}} = 0.6397$ happens to cross $\pi^2/16$, two independent obstacles arise: (i) at fixed physical radius $r = 2.5d$, $\sigma^2_{\text{eff}}$ drifts by **$6.0\times$** across $R/d \in \{5, 10, 20, 40\}$ ($0.1547 \to 0.3663 \to 0.6397 \to 0.9257$ at $\kappa=2$); and (ii) the apparent value $\alpha_{0,\text{signed}}^{-1} = 137.4$ collapses by **$4.7\times$** to **$29.1\text{--}29.6$** once negative projection weights outside $[-\pi/4, \pi/4]$ are excluded.

![Figure 2: Six-tether angular distributions, empirical sigma^2(kappa, R/d) vs pi^2/16, radial-shell dependence, and 2026 bare alpha_0^-1 across projection prescriptions.](figures/fig2_tether_cones_measure_sweep.png)
*Figure 2. Empirical 2D tether-cone distribution $P(\vartheta, \phi)$, variance $\sigma^2_{\text{eff}}(\kappa, R/d)$ at $r = 0.5R$ vs. $\pi^2/16$, radial-shell non-invariance across $r/R$, and comparison of signed, truncated, and clamped 2026 projection prescriptions.*

### 3.3 Boundary-Condition, Slack, Mirror-Symmetry, and Neutral Controls ($R/d = 10, \kappa = 2$)

| Control Ensemble | Sweeps / Chain | $\max\hat{R}$ | $\min\text{ESS}$ | $\langle\delta\rangle$ ($^\circ$) | KS vs $\sin\delta$ | $\alpha_{2022}^{-1}$ [95% CI] | $\sigma^2_{\text{eff}}(0.5R)$ [95% CI] | $\alpha_{0,\text{signed}}^{-1}$ | $\langle\sum\epsilon_k\rangle$ | $\langle\text{Wr}\rangle$ | $\langle L_{\text{sum}}\rangle$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $e^-$ baseline ($\lambda=1.25$, pinned) | 20,000 | 1.0061 | 1,201 | 65.18 | 0.1602 | 120.85 [120.17, 121.50] | **0.0624** [0.0606, 0.0641] | 1.65 | $-2.930 \pm 0.004$ | $-3.79 \pm 0.03$ | $-1.400 \pm 0.004$ |
| $e^+$ (mirror positron) | 20,000 | 1.0032 | 1,136 | 65.02 | 0.1572 | 121.05 [120.17, 121.90] | **0.0633** [0.0616, 0.0647] | 1.66 | $+2.920 \pm 0.004$ | $+3.84 \pm 0.03$ | $+1.397 \pm 0.004$ |
| Cone-sliding BCs* | 110,000 | 1.2148* | 97* | 59.55 | 0.0462 | 123.43 [122.99, 123.85] | **0.1904** [0.1636, 0.2169] | 4.81 | $-2.615 \pm 0.013$ | $-3.75 \pm 0.06$ | $-0.870 \pm 0.022$ |
| Tight slack ($\lambda=1.10$) | 20,000 | 1.0003 | 3,219 | 70.82 | 0.2925 | 123.69 [123.03, 124.35] | **0.0194** [0.0191, 0.0197] | 1.17 | $-2.997 \pm 0.001$ | $-3.82 \pm 0.02$ | $-1.434 \pm 0.002$ |
| Loose slack ($\lambda=1.50$) | 46,575 | 1.0039 | 1,199 | 60.00 | 0.0543 | 123.36 [122.76, 123.96] | **0.2005** [0.1916, 0.2082] | 4.10 | $-2.638 \pm 0.004$ | $-3.81 \pm 0.08$ | $-1.346 \pm 0.006$ |
| $\nu_e$ (unknotted neutral) | 37,375 | 1.0071 | 1,604 | 56.80 | 0.0163 | 123.53 [122.82, 124.26] | **0.2151** [0.2087, 0.2214] | 5.99 | $-0.018 \pm 0.022$ | $-0.32 \pm 0.05$ | $+0.004 \pm 0.004$ |
| $4_1$ (amphicheiral neutral) | 20,000 | 1.0033 | 2,342 | 58.11 | 0.0183 | 122.80 [121.90, 123.63] | **0.0628** [0.0618, 0.0637] | 1.66 | $-0.008 \pm 0.017$ | $-0.07 \pm 0.05$ | $-0.002 \pm 0.007$ |

*\*Under cone-sliding BCs, slow angular diffusion of the six boundary endpoints inside their $\pi/4$ spherical caps yields $\hat{R} = 1.2148$ ($\text{ESS} = 97$) after 110,000 sweeps; the resulting wider 95% CI $[0.1636, 0.2169]$ still lies $>9\sigma$ ($3.05\times$) above the pinned baseline $[0.0606, 0.0641]$.*

- **Exact parity symmetry:** $e^+$ reproduces every parity-even observable of $e^-$ within statistical noise while exactly negating $\langle\sum\epsilon_k\rangle$, $\langle\text{Wr}\rangle$, and $\langle L_{\text{sum}}\rangle$.
- **Strong slack and BC sensitivity:** Varying contour slack $\lambda \in [1.10, 1.50]$ changes $\sigma^2_{\text{eff}}$ by **$10.3\times$** ($0.0194 \to 0.2005$) and shifts $\langle\delta\rangle$ by $10.8^\circ$; releasing pinned endpoints into $\pi/4$ caps increases $\sigma^2_{\text{eff}}$ by **$3.05\times$**.
- **Neutral controls refute charge specificity of $\sigma^2$:** Both neutral controls ($\nu_e$ and $4_1$) exhibit exact zero chiral asymmetry, yet amphicheiral $4_1$ gives $\sigma^2_{\text{eff}} = 0.0628$ (indistinguishable from $e^-$'s $0.0624$) and unknotted $\nu_e$ gives $3.45\times$ larger variance ($0.2151$) alongside $P(\delta) \approx \sin\delta$ ($\langle\delta\rangle = 56.80^\circ$, $\text{KS} = 0.0163$).

---

## 4. Three-Dimensional Steric Clasp Ratio $p_i(\delta)/p_d(\delta)$

Following Schiller's explicit suggestion (2022, §18) to evaluate $p_i/p_d$ via computer simulation of 3D hard-tube Cantarella simple clasps, we implemented two independent methods:
1. **Method A (Static configuration-space clasp volume, $10^6$ stratified trials per $\delta$):** A hard-tube helical photon loop ($R_\gamma = 2.5d$) clasping two skew hard tubes ($s = 1.25d$) across $\delta \in \{15^\circ, 30^\circ, 45^\circ, 60^\circ, 75^\circ, 90^\circ\}$, partitioning admissible non-overlapping clasps into twist-decreasing ($\Omega_d$) and twist-increasing ($\Omega_i$) sectors (plus a saddle-volume partition).
2. **Method B (Dynamic twist-transfer trajectories, $2 \times 10^4$ trajectories per $\delta$):** Overdamped hard-tube CCD trajectories of an incident rotating helical photon loop colliding with a flexible skew crossing, tracking both approach-sector clasps and topological linking-number flips $\Delta L_{12}$.
3. **Curved 3-strand core validation:** 12 local core cutouts extracted directly from equilibrated $(R/d = 20, \kappa = 2)$ electron snapshots.

| $\delta$ | Static Sector $p_i/p_d$ | Static Saddle $p_i/p_d$ | Dynamic Sector $p_i/p_d$ | Dynamic $\Delta L_{12}$ $p_i/p_d$ | Dynamic $(p_d, p_i, p_{\text{el}})$ | $\tan(\delta/2)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $15^\circ$ | **$0.0905 \pm 0.0007$** | $0.9570 \pm 0.0050$ | $0.2776 \pm 0.0086$ | $0.5683 \pm 0.0182$ | $(0.190, 0.108, 0.703)$ | $0.1317$ |
| $30^\circ$ | **$0.2170 \pm 0.0013$** | $0.8491 \pm 0.0045$ | $0.3986 \pm 0.0092$ | $0.5477 \pm 0.0175$ | $(0.197, 0.108, 0.695)$ | $0.2679$ |
| $45^\circ$ | **$0.3815 \pm 0.0020$** | $0.7723 \pm 0.0039$ | $0.8646 \pm 0.0170$ | $0.5980 \pm 0.0163$ | $(0.246, 0.147, 0.606)$ | $0.4142$ |
| $60^\circ$ | **$0.5714 \pm 0.0028$** | $0.7431 \pm 0.0035$ | $1.2417 \pm 0.0256$ | $0.6512 \pm 0.0168$ | $(0.261, 0.170, 0.569)$ | $0.5774$ |
| $75^\circ$ | **$0.7667 \pm 0.0036$** | $0.6722 \pm 0.0034$ | $0.9009 \pm 0.0185$ | $0.6819 \pm 0.0176$ | $(0.260, 0.178, 0.562)$ | $0.7673$ |
| $90^\circ$ | **$0.9988 \pm 0.0045$** | $0.7014 \pm 0.0034$ | $1.0270 \pm 0.0217$ | $0.7246 \pm 0.0187$ | $(0.254, 0.184, 0.563)$ | $1.0000$ |

![Figure 3: Empirical steric clasp ratio pi(delta)/pd(delta), angular accessibility map, s/d and R_gamma/d robustness, and coupled integrated alpha^-1.](figures/fig3_clasp_ratio_pi_pd.png)
*Figure 3. Three-dimensional hard-tube steric clasp ratio $p_i(\delta)/p_d(\delta)$ across $\delta \in [15^\circ, 90^\circ]$ for static volumes, dynamic trajectories, and curved 3-strand electron core cutouts, together with robustness sweeps ($s/d, R_\gamma/d$) and resulting integrated $\alpha^{-1}$.*

- **Monotonic $\tan(\delta/2)$ rise and exact $90^\circ$ symmetry:** Static $p_i/p_d$ rises cleanly from $0.0905$ ($15^\circ$) to $0.9988 \pm 0.0045$ ($90^\circ$), matching the exact $\delta = 90^\circ$ symmetry constraint (RMSE vs. constant $0.5$ is $0.313$). This behavior is robust across $s/d \in [1.05, 2.00]$ ($R(90^\circ) \in [0.993, 1.009]$), $R_\gamma/d \in [1.5, 8.0]$ ($R(90^\circ) \in [0.988, 1.020]$), and all 12 curved 3-strand electron core cutouts ($\delta = 50.4^\circ \to R = 0.397 \pm 0.005$ up to $\delta = 86.6^\circ \to R = 1.092 \pm 0.011$).
- **Coupled integration overshoots $137$:** Because empirical electron crossings concentrate at $\delta \approx 65^\circ\text{--}75^\circ$ where $1 - p_i/p_d$ is strongly suppressed, substituting empirical $R(\delta)$ into Schiller's 2022 integral drives $\alpha^{-1}$ far above $137$:

| Clasp Ratio Prescription $R(\delta)$ | Integrated with $P(\delta) = \sin\delta$ | Integrated with Empirical $e^-$ $P(\delta)$ ($R/d=20, \kappa=2$) |
| :--- | :---: | :---: |
| Schiller 2021 ($R \equiv 0$) | $\alpha^{-1} = 31.10$ | $\alpha^{-1} = 30.20$ |
| Schiller 2022 ($R \equiv 0.5$) | $\alpha^{-1} = 124.42$ | $\alpha^{-1} = 120.80$ |
| **Static 3D clasp volume (sector)** | **$\alpha^{-1} = 161.96$** ($\sqrt{\alpha} = 0.0786$) | **$\alpha^{-1} = 224.83$** ($\sqrt{\alpha} = 0.0667$) |
| **Dynamic $\Delta L_{12}$ (untwist vs. over-twist)** | **$\alpha^{-1} = 238.94$** ($\sqrt{\alpha} = 0.0647$) | **$\alpha^{-1} = 253.14$** ($\sqrt{\alpha} = 0.0629$) |
| **Static saddle-volume partition** | **$\alpha^{-1} = 495.18$** ($\sqrt{\alpha} = 0.0449$) | **$\alpha^{-1} = 413.25$** ($\sqrt{\alpha} = 0.0492$) |
| **Dynamic trajectory approach sector** | **$\alpha^{-1} = 1{,}658.3$** ($\sqrt{\alpha} = 0.0246$) | **$\alpha^{-1} = 4{,}315.1$** ($\sqrt{\alpha} = 0.0152$) |

---

## 5. Relativistic Lorentz Contraction vs. One-Loop QED Running

To test Kauffman & Schiller's mechanism for the running of $\alpha(Q^2)$ via Lorentz flattening of the electron tethers (2026 July §29.4; Dec 2026 §6), we applied relativistic contraction $x_\parallel \to x_\parallel / \gamma_L$ to equilibrated $(R/d = 20, \kappa = 2)$ electron ensembles across $\gamma_L \in [1, 10^5]$ under three boost-axis orientations (50-direction isotropic average, $\hat{\mathbf{z}}$-axis, and $C_3$ core axis), and separately performed full hard-tube MCMC re-equilibration inside Lorentz-contracted oblate spheroids $(x_\perp/R)^2 + (\gamma_L x_\parallel/R)^2 = 1$ at $\gamma_L \in \{1, 2, 5, 10\}$. Results are compared directly against exact one-loop QED vacuum polarization (Uehling integral, asymptotic $\Delta\alpha^{-1}_{\text{QED}}(Q) \approx -\frac{2}{3\pi}[\ln(Q/m_e) - \frac{5}{6}] < 0$):

| $\gamma_L$ | Exact 1-Loop QED $\Delta\alpha^{-1}$ | Kinematic Iso. $\Delta\alpha_{2026,\text{gauss}}^{-1}$ | Kinematic Iso. $\Delta\alpha_{2022}^{-1}$ | Kinematic $\hat{\mathbf{z}}$ $\Delta\alpha_{2026,\text{gauss}}^{-1}$ | Kinematic $\hat{\mathbf{z}}$ $\Delta\alpha_{2022}^{-1}$ | Oblate MCMC $\sigma^2_{\text{eff}}$ [95% CI] | Oblate MCMC $\Delta\alpha_{0,\text{signed}}^{-1}$ | Oblate MCMC $\Delta\alpha_{2022}^{-1}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1$ | $-0.0192$ | $+0.000$ | $+0.00$ | $+0.000$ | $+0.00$ | $0.0290$ [$0.0281, 0.0302$] | $+0.000$ | $+0.00$ |
| $2$ | $-0.0615$ | $+0.030$ | $+3.03$ | $+0.167$ | $+1.16$ | $0.0667$ [$0.0617, 0.0721$] | $+0.280$ | $+2.90$ |
| $5$ | $-0.1865$ | $+0.126$ | $+6.67$ | $+1.311$ | $+11.51$ | $0.1446$ [$0.1301, 0.1594$] | $+0.742$ | $+3.37$ |
| $10$ | $-0.3178$ | $+0.214$ | $+9.90$ | $+3.798$ | $+18.22$ | $0.2496$ [$0.2376, 0.2607$] | $+1.364$ | $+5.27$ |
| $50$ | $-0.6536$ | $+0.333$ | $+4.83$ | $+15.836$ | $+19.73$ | — | — | — |
| $100$ | $-0.8005$ | $+0.345$ | $+3.04$ | $+20.473$ | $+18.80$ | — | — | — |
| $1{,}000$ | $-1.2890$ | $+0.350$ | $+2.13$ | $+26.665$ | $+19.80$ | — | — | — |
| $10^5$ | $-2.2663$ | **$+0.351$** | **$+2.06$** | **$+27.547$** | **$+20.94$** | — | — | — |

![Figure 4: Lorentz-boosted running shift Delta alpha^-1(gamma_L) vs exact 1-loop QED, saturation vs logarithmic fits, kinematic variance components, and oblate-spheroid MCMC.](figures/fig4_lorentz_boost_running.png)
*Figure 4. Running shift $\Delta\alpha^{-1}(\gamma_L)$ under kinematic Lorentz contraction and sterically re-equilibrated oblate-spheroid MCMC compared against exact one-loop QED vacuum polarization.*

Three independent discrepancies appear:
1. **Opposite sign to QED screening:** Contracting $x_\parallel \to x_\parallel/\gamma_L$ compresses strand tangents into the transverse pancake plane, *widening* angular deviations relative to the boosted tether axes ($\sigma^2_{\text{eff}}$ increases from $0.0292 \to 0.0598$ isotropically, $0.0286 \to 0.4201$ along $\hat{\mathbf{z}}$, and $0.0290 \to 0.2496$ in oblate MCMC). Hence $\Delta\alpha^{-1} > 0$ ($\alpha$ decreases with energy, anti-screening), opposite to QED ($\Delta\alpha^{-1}_{\text{QED}} < 0$). Even the single special $C_3$ axis gives only $-0.018$ and saturates completely by $\gamma_L = 20$.
2. **Asymptotic saturation instead of $\ln(Q/m_e)$ running:** Once $\gamma_L \gtrsim 20$, the tangle is flattened into a 2D disk and angles cease changing. Power-law saturation $\Delta\alpha^{-1} = A(1 - \gamma_L^{-p})$ strongly outperforms logarithmic scaling over $\gamma_L \in [1, 10^5]$: isotropic 2026 Gaussian plug-in gives saturation $R^2 = 0.9542$ ($A = +0.477, p = 0.242$) vs. logarithmic $R^2 = 0.8745$; direct signed gives $R^2 = 0.9635$ vs. $0.6673$; $\hat{\mathbf{z}}$-axis 2022 gives $R^2 = 0.9148$ vs. $0.6623$.
3. **Strong boost-axis anisotropy:** The asymptotic shift varies by nearly two orders of magnitude across boost orientations ($+27.55$ along $\hat{\mathbf{z}}$, $+0.351$ isotropically, $-0.018$ along $C_3$).

---

## 6. Constrained Tight-Tangle Ropelength Minimization vs. Thermal Ensembles

### 6.1 Multi-Species Tight-Core Geometry and Exact Ropelength Scaling

Multi-start constrained ropelength minimization (4 independent starts per species at $R/d = 10$ — the analytical initializer plus 3 equilibrated $\kappa = 2$ MCMC snapshots — plus an electron scale sweep at $R/d \in \{5, 10, 20\}$) preserved $s_{\min} \ge 1.000\,d$, $R_{\text{curv}} \ge 0.500\,d$, and 100% exact Alexander polynomials across all 37 runs:

| Species ($R/d=10$) | $N$ | Best Start | $L_{\text{init}}/d$ | $L_{\text{tight}}/d$ | $L_{\text{chord}}/d$ | Excess $\Delta L/d$ | 4-Start Spread ($d$) | $s_{\min}/d$ | $R_{\text{curv}}^{\min}/d$ | $|\Delta(-1)|$ | $\delta^{\text{tight}}_{\text{prim}}$ ($^\circ$) | $\delta^{\text{tight}}_{\text{all}}$ ($^\circ$) | Tight $\alpha_{2022}^{-1}$ | Tight $\sigma^2_{\text{eff}}(5d)$ |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$e^-$** | 51 | `mcmc_start_1` | 75.93 | **60.217** | 60.00 | **+0.217** | 0.090 | 1.0000 | 3.938 | 3 | **87.72** | 87.72 | **202.88** | 0.00531 |
| **$e^+$** | 51 | `mcmc_start_0` | 76.04 | **60.294** | 60.00 | **+0.294** | 0.139 | 1.0000 | 2.591 | 3 | **85.35** | 85.35 | **181.59** | 0.00435 |
| **$\mu^-$** | 71 | `mcmc_start_0` | 106.13 | **72.906** | 60.00 | **+12.906** | 2.004 | 1.0000 | 0.602 | 7 | **84.64** | 81.39 | **175.76** | 0.09032 |
| **$d$** | 51 | `analytical_init` | 49.91 | **41.470** | 32.66 | **+8.811** | 0.703 | 1.0000 | 0.866 | 3 | **87.05** | 87.05 | **196.27** | 0.00691 |
| **$u$** | 51 | `analytical_init` | 49.82 | **44.494** | 32.66 | **+11.834** | 0.157 | 1.0000 | 0.715 | 3 | **88.55** | 86.05 | **211.27** | 0.01163 |
| **$W^-$** | 51 | `analytical_init` | 74.59 | **60.304** | 60.00 | **+0.304** | 0.150 | 1.0009 | 9.396 | 3 | **17.11** | 17.08 | **351.60** | 0.00541 |
| **$4_1$** | 51 | `analytical_init` | 74.46 | **61.500** | 59.85 | **+1.655** | 0.197 | 1.0002 | 2.334 | 5 | **30.78** | 27.56 | **135.84** | 0.01345 |

Three geometric features stand out directly from the minimized configurations:
1. **Tetrahedral origin-hook bound ($4R$) and $\pi d$ twist increment for quarks:** Opposite edges of a regular tetrahedron on $S^2(R=10)$ have skew chords of length $2\sqrt{2/3}\,R = 16.330d$ each ($L_{\text{chord}} = 32.660d$). Hooking them into a rational tangle forces both strands inward to the origin, imposing an analytical lower bound $L > 4R = 40.000d$ plus hard-tube clasp excess: $L_{\text{tight}}(d) = 41.470d$ ($+1.470d$ above $4R$) and $L_{\text{tight}}(u) = 44.494d$ ($+4.494d$ above $4R$). The exact difference $L_{\text{tight}}(u) - L_{\text{tight}}(d) = 3.024\,d \approx \pi d$ matches one extra half-turn wrapped tightly around a hard tube of diameter $d$.
2. **Irreducible Borromean Higgs-braid ropelength of the muon:** While $e^-$ pulls nearly straight ($\Delta L = +0.217d$), $\mu^-$ retains $\Delta L = +12.906d$ of irreducible knotted ropelength ($|\Delta(-1)| = 7$, $R_{\text{curv}}^{\min} = 0.602d$). Even in the zero-temperature tight minimum, this knotted core statically deflects the six tethers by $\sigma^2_{\text{tight}}(5d) = 0.09032\text{ rad}^2$ — **$17.0\times$ larger** than the tight electron ($0.00531\text{ rad}^2$).
3. **Electron $R/d$ scaling ($R/d \in \{5, 10, 20\}$):** Tightening $e^-$ gives $L_{\text{tight}} = 30.351d$ ($\Delta L = +0.351d, \delta = 79.56^\circ, \alpha_{2022}^{-1} = 142.78$) at $R=5d$; $60.217d$ ($+0.217d, 87.72^\circ, 202.88$) at $R=10d$; and $120.357d$ ($+0.357d, 87.97^\circ, 205.24$, 16,000 sweeps, spread $0.012d$) at $R=20d$. As $R/d$ grows, tight $e^-$ crossings lock rigidly near $88^\circ\text{--}90^\circ$ ($\alpha_{2022}^{-1} \to 205$).

### 6.2 Direct Test of Tight-Shape vs. Thermal-Average Equivalence

| Species ($R/d=10$) | Thermal $\langle\delta\rangle$ ($\kappa=0$) | Thermal $\langle\delta\rangle$ ($\kappa=2$) | Tight $\delta^{\text{tight}}$ | Shift ($\text{Tight} - \text{Thermal}_{\kappa=2}$) | Thermal $\langle s/d\rangle$ ($\kappa=2$) | Tight $s^{\text{tight}}/d$ | Thermal $\alpha_{2022}^{-1}$ ($\kappa=2$) | Tight $\alpha_{2022}^{-1}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$e^-$** | $64.96^\circ$ | $65.07^\circ$ | **$87.72^\circ$** | **$+22.65^\circ$** | $1.87$ | $1.000$ | $121.72$ | **$202.88$** ($+66.7\%$) |
| **$\mu^-$** | $66.26^\circ$ | $67.38^\circ$ | **$84.64^\circ$** | **$+17.26^\circ$** | $1.09$ | $1.000$ | $122.14$ | **$175.76$** ($+43.9\%$) |
| **$d$** | $69.72^\circ$ | $70.05^\circ$ | **$87.05^\circ$** | **$+17.00^\circ$** | $1.13$ | $1.000$ | $123.12$ | **$196.27$** ($+59.4\%$) |
| **$u$** | $72.55^\circ$ | $73.30^\circ$ | **$88.55^\circ$** | **$+15.25^\circ$** | $1.02$ | $1.000$ | $128.45$ | **$211.27$** ($+64.5\%$) |
| **$W^-$** | $51.41^\circ$ | $51.39^\circ$ | **$17.11^\circ$** | **$-34.28^\circ$** | $1.44$ | $1.001$ | $126.37$ | **$351.60$** ($+178.2\%$) |

Constrained tight shapes do not reproduce thermal ensemble averages: not only do crossing angles, separations, tether variances ($10\text{--}16\times$ narrower when tight), and implied $\alpha_{2022}^{-1}$ diverge sharply, but the tight-to-thermal shift reverses sign between cubic/tetrahedral tangles ($+15^\circ\text{ to }+23^\circ$) and the collinear-bundled $W^-$ boson ($-34.3^\circ$).

![Figure 5: Tight-tangle ropelength convergence, electron tight vs thermal equivalence across kappa, multi-species tight vs thermal crossing angles, and minimized hard-tube core projections.](figures/fig6_phase2_tight_vs_thermal.png)
*Figure 5. Constrained tight-tangle ropelength minimization vs. thermal ensembles at $R/d = 10$: (A) monotonic excess ropelength convergence across all five charged species; (B) electron tight minimum vs. thermal ensembles across $\kappa \in \{0, 0.5, 2, 5\}$; (C) tight vs. thermal crossing angles across species; (D) orthographic projections of the minimized hard-tube cores.*

---

## 7. Multi-Species Electric-Charge Universality ($e^-, \mu^-, d, u, W^-$)

### 7.1 Convergence, Chiral Linking Hierarchy, and Crossing Distributions ($R/d = 10$)

All 12 multi-species production MCMC cells ($e^-, \mu^-, d, u, W^-$ at $\kappa \in \{0, 2\}$ plus $e^+, 4_1$ at $\kappa = 2$) satisfied $\max\hat{R} \le 1.0190$, $\min\text{ESS} \ge 1{,}114$, and 100% exact Alexander polynomial preservation (240/240 periodic checks passed):

| Cell | $N$ | Sweeps / Chain | Topo Checks | $\max\hat{R}$ | $\min\text{ESS}$ | $\langle\delta\rangle_{\text{prim}}$ ($^\circ$) | $\langle\delta\rangle_{\text{all}}$ ($^\circ$) | KS vs $\sin\delta$ | Med. $s/d$ | $\langle L_{\text{sum}}\rangle \pm \text{SE}$ | $\langle\text{Wr}\rangle \pm \text{SE}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $e^-$ ($\kappa=0$) | 51 | 20,000 | 16/16 | 1.0037 | 1,495 | 64.96 | 62.91 | 0.1570 | 1.60 | $-1.402 \pm 0.003$ | $-3.73 \pm 0.04$ |
| $e^-$ ($\kappa=2$) | 51 | 20,000 | 16/16 | 1.0030 | 1,254 | 65.07 | 62.70 | 0.1584 | 1.69 | $-1.401 \pm 0.003$ | $-3.72 \pm 0.04$ |
| $\mu^-$ ($\kappa=0$) | 71 | 42,000 | 40/40 | 1.0124 | 1,333 | 66.26 | 61.45 | 0.1858 | 1.05 | $-1.516 \pm 0.004$ | $-4.49 \pm 0.07$ |
| $\mu^-$ ($\kappa=2$) | 71 | 44,825 | 48/48 | 1.0190 | 1,114 | 67.38 | 62.38 | 0.2135 | 1.06 | $-1.525 \pm 0.003$ | $-4.38 \pm 0.06$ |
| $d$ ($\kappa=0$) | 51 | 20,000 | 16/16 | 1.0042 | 2,134 | 69.72 | 67.91 | 0.2613 | 1.07 | $-0.814 \pm 0.001$ | $-3.12 \pm 0.03$ |
| $d$ ($\kappa=2$) | 51 | 20,000 | 16/16 | 1.0042 | 1,781 | 70.05 | 68.30 | 0.2665 | 1.09 | $-0.813 \pm 0.001$ | $-3.14 \pm 0.03$ |
| $u$ ($\kappa=0$) | 51 | 20,000 | 16/16 | 1.0011 | 2,148 | 72.55 | 70.96 | 0.3378 | 1.01 | $+1.164 \pm 0.000$ | $+2.95 \pm 0.02$ |
| $u$ ($\kappa=2$) | 51 | 20,000 | 16/16 | 1.0042 | 1,909 | 73.30 | 71.83 | 0.3494 | 1.02 | $+1.164 \pm 0.000$ | $+2.95 \pm 0.02$ |
| $W^-$ ($\kappa=0$) | 51 | 20,000 | 16/16 | 1.0030 | 2,931 | 51.41 | 46.18 | 0.1290 | 1.21 | $-1.312 \pm 0.007$ | $-4.11 \pm 0.04$ |
| $W^-$ ($\kappa=2$) | 51 | 20,000 | 16/16 | 1.0025 | 2,474 | 51.39 | 45.94 | 0.1251 | 1.24 | $-1.300 \pm 0.010$ | $-4.13 \pm 0.05$ |
| $e^+$ ($\kappa=2$) | 51 | 20,000 | 16/16 | 1.0098 | 1,341 | 65.33 | 62.98 | 0.1670 | 1.67 | $+1.402 \pm 0.004$ | $+3.75 \pm 0.04$ |
| $4_1$ ($\kappa=2$) | 51 | 20,000 | 16/16 | 1.0040 | 2,516 | 58.14 | 49.69 | 0.0173 | 1.11 | $+0.000 \pm 0.006$ | $+0.03 \pm 0.04$ |

The Gauss open-strand linking sum $\langle L_{\text{sum}}\rangle$ accurately reflects topological chirality across all species ($u: +1.164$, $4_1: 0.000$, $d: -0.813$, $W^-: -1.300$, $e^-: -1.401$, $\mu^-: -1.525$, $e^+: +1.402$). However, the geometric observables entering both the 2021–2022 and 2026 $\alpha$ formulas break universality strongly.

### 7.2 Crossing-Based Universality (2022 Fixed $p_i/p_d$ vs. Coupled 3D Clasp Ratio $R(\delta)$)

| Species ($Q$) | $\kappa$ | $\alpha_{2022}^{-1}$ [95% CI] | $\alpha_{2022}^{\text{all}\,-1}$ | Coupled Static $\alpha_{\text{M2s}}^{-1}$ [95% CI] | Coupled Dyn. $\alpha_{\text{M2d}}^{-1}$ | $\alpha_{2022,X}/\alpha_{2022,e}$ | $\alpha_{\text{M2s},X}/\alpha_{\text{M2s},e}$ | $\alpha_{\text{M2d},X}/\alpha_{\text{M2d},e}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$e^-$** ($-1$) | $0$ | $120.60\;[119.93, 121.24]$ | $121.33$ | $74.5\;[73.4, 75.4]$ | $32.3$ | $1.000$ | $1.000$ | $1.000$ |
| **$\mu^-$** ($-1$) | $0$ | $121.56\;[121.00, 122.18]$ | $123.14$ | $71.7\;[71.1, 72.3]$ | $32.2$ | $0.992$ | $1.039$ | $1.002$ |
| **$d$** ($-1/3$) | $0$ | $122.86\;[121.92, 123.87]$ | $121.31$ | $64.7\;[63.7, 65.7]$ | $31.0$ | $0.982$ | $1.151$ | $1.041$ |
| **$u$** ($+2/3$) | $0$ | $126.99\;[125.73, 128.44]$ | $125.33$ | $60.3\;[59.7, 60.9]$ | $31.8$ | $0.950$ | $1.235$ | $1.015$ |
| **$W^-$** ($-1$) | $0$ | $125.42\;[124.56, 126.36]$ | $132.28$ | $125.9\;[123.7, 128.3]$ | $42.5$ | $0.962$ | **$0.591$** | **$0.759$** |
| **$e^-$** ($-1$) | $2$ | $121.72\;[121.06, 122.38]$ | $121.66$ | $74.5\;[73.6, 75.5]$ | $32.7$ | $1.000$ | $1.000$ | $1.000$ |
| **$\mu^-$** ($-1$) | $2$ | $122.14\;[121.69, 122.56]$ | $123.24$ | $69.2\;[68.8, 69.7]$ | $31.8$ | $0.997$ | $1.076$ | $1.028$ |
| **$d$** ($-1/3$) | $2$ | $123.12\;[122.04, 124.19]$ | $122.56$ | $64.1\;[63.4, 64.9]$ | $31.2$ | $0.989$ | $1.162$ | $1.050$ |
| **$u$** ($+2/3$) | $2$ | $128.45\;[127.08, 129.63]$ | $126.41$ | $59.5\;[58.9, 60.1]$ | $32.1$ | $0.948$ | **$1.252$** | $1.019$ |
| **$W^-$** ($-1$) | $2$ | $126.37\;[125.26, 127.38]$ | $134.19$ | $126.2\;[123.6, 128.7]$ | $42.9$ | $0.963$ | **$0.590$** | **$0.762$** |
| **$e^+$** ($+1$) | $2$ | $121.24\;[120.39, 121.96]$ | $121.98$ | $73.7\;[72.9, 74.7]$ | $32.5$ | $1.004$ | $1.011$ | $1.008$ |
| **$4_1$** ($0$) | $2$ | $122.77\;[122.03, 123.48]$ | $129.98$ | $95.1\;[93.6, 96.9]$ | $36.7$ | $0.992$ | $0.783$ | $0.891$ |

Although $P_X(\delta)$ spans $21.9^\circ$ across species ($W^-: 51.39^\circ$ to $u: 73.30^\circ$), Schiller's constant-$0.5$ kernel $\sin\delta\cos^3(\delta/2)$ has a broad stationary maximum near $\delta = 60^\circ$, accidentally masking this variation to $5.2\%$ ($9.3\%$ on all-crossings). Coupling $P_X(\delta)$ to the actual 3D steric clasp ratio $R(\delta)$ immediately exposes a **$2.12\times$ violation of universality** at $\kappa = 2$: $\alpha_{\text{M2s},X}/\alpha_{\text{M2s},e}$ drops to **$0.590$** ($-41.0\%$) for $W^-$ and rises to **$1.252$** ($+25.2\%$) for $u$.

### 7.3 2026 Six-Cone Universality (Literal $45^\circ$ vs. Rescaled Tetrahedral Cone)

| Species ($Q$) | $\kappa$ | $\sigma^2_{\text{eff}}(5d)$ [95% CI] | $\sigma^2_X/\sigma^2_e$ ($5d$) | $\alpha_{0,\text{signed}}^{-1}(5d)$ [95% CI] | $\alpha_{0,\text{rescaled}}^{-1}(5d)$ | $\alpha_{0,X}/\alpha_{0,e}$ (lit., $5d$) | $\alpha_{0,X}/\alpha_{0,e}$ (res., $5d$) | $\sigma^2_{\text{eff}}(2.5d)$ | $\alpha_{0,\text{signed}}^{-1}(2.5d)$ | $\alpha_{0,X}/\alpha_{0,e}$ (lit., $2.5d$) | $\alpha_{0,X}/\alpha_{0,e}$ (res., $2.5d$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$e^-$** ($-1$) | $0$ | $0.0506\;[0.0494, 0.0517]$ | $1.000$ | $1.503\;[1.488, 1.516]$ | $1.503$ | $1.000$ | $1.000$ | $0.2968$ | $9.17$ | $1.000$ | $1.000$ |
| **$\mu^-$** ($-1$) | $0$ | $0.2649\;[0.2596, 0.2702]$ | **$5.234$** | $7.194\;[6.805, 7.591]$ | $7.194$ | **$0.209$** | **$0.209$** | $0.6587$ | $162.24$ | **$0.057$** | **$0.057$** |
| **$d$** ($-1/3$) | $0$ | $0.0320\;[0.0311, 0.0329]$ | $0.632$ | $1.293\;[1.283, 1.302]$ | $1.190$ | $1.162$ | $1.263$ | $0.1175$ | $2.65$ | $3.460$ | $4.776$ |
| **$u$** ($+2/3$) | $0$ | $0.0264\;[0.0257, 0.0269]$ | $0.521$ | $1.236\;[1.231, 1.242]$ | $1.154$ | $1.215$ | $1.302$ | $0.1641$ | $4.15$ | $2.210$ | $3.568$ |
| **$W^-$** ($-1$) | $0$ | $0.0690\;[0.0665, 0.0714]$ | $1.362$ | $1.733\;[1.704, 1.761]$ | $1.733$ | $0.867$ | $0.867$ | $0.4117$ | $18.26$ | $0.502$ | $0.502$ |
| **$e^-$** ($-1$) | $2$ | $0.0615\;[0.0600, 0.0629]$ | $1.000$ | $1.640\;[1.620, 1.659]$ | $1.640$ | $1.000$ | $1.000$ | $0.3684$ | $13.63$ | $1.000$ | $1.000$ |
| **$\mu^-$** ($-1$) | $2$ | $0.2916\;[0.2837, 0.2989]$ | **$4.744$** | $8.709\;[8.152, 9.375]$ | $8.709$ | **$0.188$** | **$0.188$** | $0.6906$ | $233.76$ | **$0.058$** | **$0.058$** |
| **$d$** ($-1/3$) | $2$ | $0.0376\;[0.0367, 0.0387]$ | $0.612$ | $1.353\;[1.343, 1.365]$ | $1.227$ | $1.212$ | $1.337$ | $0.1345$ | $3.04$ | **$4.488$** | **$6.444$** |
| **$u$** ($+2/3$) | $2$ | $0.0304\;[0.0298, 0.0309]$ | **$0.494$** | $1.277\;[1.272, 1.283]$ | $1.180$ | $1.284$ | $1.390$ | $0.1860$ | $5.12$ | **$2.660$** | **$4.613$** |
| **$W^-$** ($-1$) | $2$ | $0.0828\;[0.0811, 0.0845]$ | $1.347$ | $1.927\;[1.902, 1.951]$ | $1.927$ | $0.851$ | $0.851$ | $0.4775$ | $27.52$ | **$0.495$** | **$0.495$** |
| **$e^+$** ($+1$) | $2$ | $0.0600\;[0.0575, 0.0624]$ | $0.976$ | $1.620\;[1.586, 1.651]$ | $1.620$ | $1.012$ | $1.012$ | $0.3465$ | $11.93$ | $1.143$ | $1.143$ |
| **$4_1$** ($0$) | $2$ | $0.0640\;[0.0627, 0.0655]$ | $1.041$ | $1.678\;[1.661, 1.697]$ | $1.678$ | $0.977$ | $0.977$ | $0.3547$ | $14.96$ | $0.911$ | $0.911$ |

![Figure 6: Multi-species charge universality test across e-, mu-, d, u, and W- at R/d = 10.](figures/fig5_phase2_universality.png)
*Figure 6. Multi-species charge universality test at $R/d = 10$: (A) empirical crossing-angle distributions $P_X(\delta)$ at $\kappa = 2$; (B) tether-cone variance $\sigma^2_{\text{eff}}$ at $r = R/2 = 5d$; (C) crossing-based universality ratios $\alpha_X/\alpha_e$ under 2022 fixed $p_i/p_d$ and coupled 3D steric clasp $R(\delta)$; (D) 2026 tether-cone universality ratios under literal $45^\circ$ and geometry-rescaled kissing cones.*

- **Severe $e$–$\mu$ universality breakdown:** Comparing $e^-$ and $\mu^-$ (identical $Q = -1$, identical 3 strands, identical 6 cubic octahedral tethers), adding the 6-crossing Borromean Higgs braid inflates $\sigma^2_{\text{eff}}(5d)$ by **$4.74\times$** ($\kappa=2$) to **$5.23\times$** ($\kappa=0$). Because $\alpha_0 \approx e^{-8\sigma^2}$ depends exponentially on $\sigma^2$, the muon's bare coupling plunges to **$18.8\%$** of the electron's at $r=5d$ and **$5.8\%$** ($17.2\times$ suppression) at $r=2.5d$.
- **Quarks and $W^-$ break universality in opposite directions:** With only 2 strands (4 tetrahedral tethers, half-cone $54.74^\circ$), quarks exhibit roughly half the variance of $e^-$, elevating $\alpha_{0,q}/\alpha_{0,e}$ to $1.21\text{--}1.28$ (literal $45^\circ$) or $1.34\text{--}1.39$ (rescaled $k_{\text{tet}} = \pi/(2\theta_{\text{tet}}) = 1.644$) at $r = 5d$, and $2.66\text{--}6.44$ at $r = 2.5d$. Across all five charged species, $\alpha_{0,X}/\alpha_{0,e}$ spans **$6.8\text{--}7.4\times$** at $r = 5d$ and **$77\text{--}110\times$** at $r = 2.5d$. Nor do raw cone couplings scale with $Q_X^2$: quarks ($Q_d^2 = 1/9, Q_u^2 = 4/9$) yield *larger* $\alpha_0$ than $e^-$ ($Q_e^2 = 1$), violating $Q_X^2$ scaling by $10.9\times$ ($5d$) to $58\times$ ($2.5d$).
- **Truncated non-negative projection preserves the breakdown:** Restricting to $|\vartheta|,|\phi| \le \pi/4$ still produces $71\text{--}72\%$ max deviation at $r=5d$ and $224\%$ at $r=2.5d$, while for $\mu^-$ ($\kappa=2$) at $r=2.5d$ (where $\sigma^2 = 0.6906 \approx \pi^2/16$) $\alpha_{0,\text{signed}}^{-1} = 233.76$ collapses **$9.0\times$** to $\alpha_{0,\text{trunc}}^{-1} = 25.99$.

---

## 8. Discussion and Structural Conclusions

Taken together, the analytical audit and three-dimensional hard-tube simulations show that neither the 2021–2022 single-crossing integral nor the 2026 six-cone Gaussian model emerges from topology-preserving 3D hard-tube geometry. Rather than failing on a single fine detail, each formulation encounters multiple independent geometric obstructions:

1. **Absence of a well-defined, scale-invariant microscopic measure:** In 3D polymer/hard-tube statistical mechanics, tether-cone variance $\sigma^2_{\text{eff}}$ is governed by tether length $R/d$, measurement radius $r/R$, contour slack $\lambda$, boundary conditions, and bending rigidity $\kappa$ (varying by $1.7\times\text{--}71\times$) and vanishes as $d/R \to 0$ in the continuum limit.
2. **Inequivalence of tight and fluctuating shapes:** Minimizing ropelength pushes cubic/tetrahedral tangles toward orthogonal contact ($\delta \approx 85^\circ\text{--}89^\circ, s = d$) and collapses the collinear-bundled $W^-$ to $17.1^\circ$, diverging strongly from thermal averages.
3. **Failure of exact local clasp symmetry and charge universality:** Local crossing symmetry enforces $p_i(90^\circ)/p_d(90^\circ) = 1$, shifting coupled 2022 estimates to $\alpha^{-1} \ge 225$ and breaking multi-species universality by $2.12\times$; in the 2026 model, core-size differences (notably the muon's Higgs braid) and tether-count differences break charge universality by $6.8\text{--}110\times$, while neutral tangles ($4_1, \nu_e$) remain indistinguishable from or wider than the charged electron.
4. **Incompatibility of kinematic flattening with logarithmic QED running:** Relativistic length contraction produces anti-screening ($\Delta\alpha^{-1} > 0$), saturates to a flat 2D-disk plateau rather than running logarithmically with $\ln(Q/m_e)$, and depends strongly on boost direction.

**Path forward for any strand-based calculation of $\alpha$:** To yield a genuine ab-initio prediction of $\alpha$, a strand formulation would need to specify (i) a mathematically well-defined microscopic fluctuation measure whose angular observables admit a nontrivial $R/\ell_{\text{Pl}} \to \infty$ continuum limit, (ii) a strictly non-negative coupling kernel free of negative-weight cancellation, (iii) a mechanism ensuring exact invariance of the per-unit-charge coupling across distinct core complexities ($e^-, \mu^-, \tau^-$) and tether geometries (quarks, $W^\pm$) while vanishing identically for achiral neutral tangles, and (iv) an explicit vacuum-polarization mechanism generating logarithmic screening rather than kinematic flattening.

---

## References

1. C. Schiller, *A conjecture on deducing general relativity and the standard model with its fundamental constants from rational tangles of strands*, Phys. Part. Nucl. **50**, 259–299 (2019), DOI: `10.1134/S1063779619030055`.
2. C. Schiller, *Testing a conjecture on the origin of the standard model*, Eur. Phys. J. Plus **136**, 79 (2021), DOI: `10.1140/epjp/s13360-020-01046-8`.
3. C. Schiller, *Testing a conjecture on quantum electrodynamics*, J. Geom. Phys. **178**, 104551 (2022), DOI: `10.1016/j.geomphys.2022.104551`.
4. C. Schiller, *On the relation between the three Reidemeister moves and the three gauge groups*, Int. J. Geom. Meth. Mod. Phys. **21**, 2450057 (2024), `arXiv:2312.14173`.
5. L. H. Kauffman and C. Schiller, *How come the quantum? From the topological origin of Planck's quantum of action to the fine-structure constant*, Zenodo preprint (July 2026), DOI: `10.5281/zenodo.21467195`.
6. C. Schiller, *Testing a single law that yields general relativity, particle physics, and thermodynamics*, Zenodo preprint (Dec 2026), DOI: `10.5281/zenodo.24293177`.
7. J. Cantarella, J. H. G. Fu, R. Kusner, J. M. Sullivan, and N. C. Wrinkle, *Criticality for the Gehring link problem*, Geom. Topol. **10**, 2055–2115 (2006).
8. R. H. Parker, C. Yu, W. Zhong, B. Estey, and H. Müller, *Measurement of the fine-structure constant as a test of the Standard Model*, Science **360**, 191–195 (2018).
9. L. Morel, Z. Yao, P. Cladé, and S. Guellati-Khélifa, *Determination of the fine-structure constant with an accuracy of 81 parts per trillion*, Nature **588**, 61–65 (2020).
10. X. Fan, T. G. Myers, B. A. D. Sukra, and G. Gabrielse, *Measurement of the electron magnetic moment*, Phys. Rev. Lett. **130**, 071801 (2023).
11. E. Tiesinga, P. J. Mohr, D. B. Newell, and B. N. Taylor, *CODATA Recommended Values of the Fundamental Physical Constants: 2022*, Rev. Mod. Phys. **97**, 025002 (2025).
