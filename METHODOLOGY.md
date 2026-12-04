# Experimental Design, Mathematical Specifications, and Verification Methodology

This document details the exact analytical formulations, three-dimensional hard-tube discretization, topological invariant guarantees, Monte Carlo sampling protocols, constrained ropelength optimization, statistical convergence criteria, and the **6-tier, 19-test verification hierarchy** implemented in `strand_sim`.

---

## 1. Scientific Scope & Falsifiable Hypotheses

Across 2019–2026, Christoph Schiller's strand conjecture proposed four sequential estimates of the fine-structure constant $\alpha$:
- **Stage 0 (pre-2019):** *Motion Mountain Vol. VI*, Ch. 12, Eq. (210) — withdrawn trigonometric precession integral ($\alpha \approx 1/44$).
- **Stage 1 (2019 / 2021):** *Phys. Part. Nucl.* **50**, 259 (2019) §18; *Eur. Phys. J. Plus* **136**, 79 (2021) §24, Eqs. (37)–(39) — single-crossing twist-transfer triple integral with twist-decreasing probability $p_d$ only, giving exact $\sqrt{\alpha} = \frac{71}{280\sqrt{2}}$ ($\alpha^{-1} = \frac{156800}{5041} \approx 31.1049$).
- **Stage 2 (2022–2025):** *J. Geom. Phys.* **178**, 104551 (2022) §18, Eqs. (5)–(9) — same triple integral with an assumed constant twist-increase subtraction $p_i = (0.5 \pm 0.1)p_d$, giving exact $\sqrt{\alpha} = \frac{71}{560\sqrt{2}}$ ($\alpha^{-1} \approx 124.4198$, rounded to $1/126$ with bracket $1/278 < \alpha < 1/69$).
- **Stage 3 (July–Dec. 2026):** Kauffman & Schiller, Zenodo `21467195` (July 2026) §29; Schiller, Zenodo `24293177` (Dec. 2026) §6 — complete pivot to an unbounded 2D Gaussian six-cone tether-fluctuation model with $\sigma = \pi/4$ ($\alpha_0 = e^{-\pi^2/2} \approx 1/139.0456$) coupled to a recursive virtual-photon alignment series reproducing Hans de Vries's (2004) $q$-series fixed point $\alpha_{\text{dV}}^{-1} = 137.035\,999\,095\,829\,700\dots$

Because no canonical Lebesgue measure exists on the infinite-dimensional space of 3D embedded hard tubes of diameter $d = 2\ell_{\text{Pl}}$, the simulation suite replaces untestable narrative assumptions with five concrete, falsifiable tests:

1. **Ensemble Measure Independence:** Do fluctuating 3D hard-tube electron tangles produce $P(\delta) \approx \sin\delta$ (2021–2022) or Gaussian tether cones with $\sigma^2 = \pi^2/16$ (2026) independently of bending rigidity $\kappa$, boundary radius $R/d$, radial measurement shell $r/R$, contour slack $\lambda$, and boundary conditions?
2. **Steric Clasp Ratio $p_i(\delta)/p_d(\delta)$:** Does a 3D hard-tube Cantarella "simple clasp" twist-transfer model (Schiller 2022, §18) yield a constant ratio $0.5 \pm 0.1$, or does local crossing symmetry force $p_i(\delta)/p_d(\delta) \to 1$ as $\delta \to \pi/2$?
3. **Relativistic Lorentz Running:** Does relativistic length contraction $x_\parallel \to x_\parallel/\gamma_L$ reproduce the sign (screening) and logarithmic scaling ($\Delta\alpha^{-1} \approx -\frac{2}{3\pi}\ln\gamma_L$) of one-loop QED vacuum polarization?
4. **Tight-Tangle vs. Thermal Equivalence:** Does the minimum-ropelength ("tight") hard-tube core match thermal ensemble averages?
5. **Multi-Species Electric-Charge Universality:** Do distinct Standard Model charged tangle topologies ($e^-, \mu^-, d, u, W^-$) produce an invariant intrinsic coupling per unit charge, while electrically neutral tangles ($\nu_e$, amphicheiral $4_1$) cleanly separate from charged tangles?

---

## 2. Hard-Tube Discretization, Hamiltonian, and Topology Preservation

### 2.1 Units, Polygonal Chains, and Thickness Constraints

- **Hard-tube diameter:** Set $d = 2r = 2\ell_{\text{Pl}} \equiv 1$ ($r = 0.5$).
- **Discretization:** Each strand $s$ is a piecewise-linear chain of $N$ vertices $\mathbf{x}_{s,0}, \dots, \mathbf{x}_{s,N-1} \in \mathbb{R}^3$ with bond vectors $\mathbf{e}_{s,i} = \mathbf{x}_{s,i+1} - \mathbf{x}_{s,i}$ constrained strictly to $b_i = \|\mathbf{e}_{s,i}\| \in [0.45d, 0.55d]$ (target $b_0 = 0.50d$). Bounding $b_{\max} \le 0.55d$ limits radial scalloping to $\le 1 - \sqrt{1 - (0.55/2)^2} \approx 3.9\%$ and prevents picket-fence leakage.
- **Contour slack & bead count:** Baseline $\lambda_{\text{slack}} = 1.25$ gives $N = \lceil 2R\lambda_{\text{slack}}/b_0 \rceil + 1 \in \{26, 51, 101, 201\}$ for $R/d \in \{5, 10, 20, 40\}$ (and $N = 71$ for the 9-crossing muon at $R/d = 10$). A dedicated slack sensitivity sweep tests $\lambda_{\text{slack}} \in \{1.10, 1.25, 1.50\}$ at $R/d = 10$.
- **Exact hard-tube excluded volume:** Every non-adjacent segment pair $(e_a, e_b)$ (same strand with $|i-j| \ge 3$, or any pair on distinct strands) must satisfy exact 3D segment–segment minimum distance $D(e_a, e_b) \ge d$, computed via the clamped parametric solver of Ericson / Lumelsky handling skew, parallel, collinear, and degenerate cases to $< 10^{-12}$ precision.
- **Discrete curvature (thickness) bound:** Every consecutive vertex triplet $(\mathbf{x}_{i-1}, \mathbf{x}_i, \mathbf{x}_{i+1})$ satisfies discrete osculating-circle radius $R_{\text{curv}} \ge d/2$ (Gonzalez–Maddocks hard-tube thickness), preventing unphysical kinks or local self-intersection.

### 2.2 Worm-Like Chain (WLC) Hamiltonian

Configurations are sampled from $P(\mathbf{X}) \propto \exp(-\beta H(\mathbf{X}))$ ($\beta \equiv 1$) with:
$$H(\mathbf{X}) = U_{\text{hard-tube}}(\mathbf{X}) + \kappa \sum_{s} \sum_{i=0}^{N-3} \bigl(1 - \hat{\mathbf{t}}_{s,i}\cdot\hat{\mathbf{t}}_{s,i+1}\bigr), \qquad \hat{\mathbf{t}}_{s,i} = \frac{\mathbf{e}_{s,i}}{\|\mathbf{e}_{s,i}\|},$$
where $U_{\text{hard-tube}} = 0$ if all hard-tube and curvature constraints hold and $+\infty$ otherwise. Sweeping $\kappa \in \{0, 0.5, 2, 5\}$ spans purely entropic flexible hard tubes ($\kappa = 0$) to semiflexible chains ($\ell_p \approx 2.5d$ at $\kappa = 5$).

### 2.3 Exact Parametric Tangle Initializers & Boundary Conditions

Eight species topologies are implemented in `strand_sim/tangles.py`, all anchored on the bounding sphere $S^2(R)$:

| Species | Charge $Q$ | Strands / Tethers | Tether Geometry on $S^2(R)$ | Core Topology & Canonical Closure Invariant |
| :--- | :---: | :---: | :--- | :--- |
| **$e^-$** | $-1$ | 3 / 6 | Cubic octahedral ($\pm\hat{\mathbf{x}}, \pm\hat{\mathbf{y}}, \pm\hat{\mathbf{z}}$), $\theta_{\text{cone}} = 45.00^\circ$ | Chiral alternating 3-crossing triangle $\Delta_3 = \sigma_2\sigma_1\sigma_2$ (bump $w(t)=\cos^2(\pi t/2R)$, $a=0.85d$); trefoil $3_1$ closure $\Delta(t) = t - 1 + t^{-1}$, $\|\Delta(-1)\| = 3$ |
| **$e^+$** | $+1$ | 3 / 6 | Cubic octahedral, $\theta_{\text{cone}} = 45.00^\circ$ | Mirror core ($a \to -a$), $\Delta_3^{-1}$; mirror trefoil $\overline{3_1}$, $\|\Delta(-1)\| = 3$ |
| **$\mu^-$** | $-1$ | 3 / 6 | Cubic octahedral, $\theta_{\text{cone}} = 45.00^\circ$ | $\Delta_3$ + 6-crossing Borromean Higgs braid $(\sigma_2\sigma_1^{-1})^3$ (9 crossings, net $-3$); closure $\Delta(t) = 2t - 3 + 2t^{-1}$, $\|\Delta(-1)\| = 7$ |
| **$d$** | $-1/3$ | 2 / 4 | Regular tetrahedron $\frac{R}{\sqrt{3}}(\pm 1,\pm 1,\pm 1)$ (even parity), $\theta_{\text{cone}} = 54.74^\circ$ | 2-strand 1-crossing rational tangle $[-1]$; $+2$-twist exterior closure gives $3_1$ ($\|\Delta(-1)\| = 3$; straight chords give $1$) |
| **$u$** | $+2/3$ | 2 / 4 | Regular tetrahedron, $\theta_{\text{cone}} = 54.74^\circ$ | 2-strand 2-crossing full positive twist $[+2]$; $-1$-twist exterior closure gives $3_1$ ($\|\Delta(-1)\| = 3$; straight chords give $1$) |
| **$W^-$** | $-1$ | 3 / 6 | Collinear bundle along $\pm\hat{\mathbf{z}}$ ($\sim 15^\circ$ pair angle) | Identical 3-crossing chiral core $\Delta_3$ to $e^-$; planar exterior closure gives $3_1$ ($\|\Delta(-1)\| = 3$) |
| **$\nu_e$** | $0$ | 3 / 6 | Mirror-symmetric octahedral | Unknotted twisted triple (0 minimal crossings along $(1,1,1)$); trivial unknot closure $\Delta(t) = 1$, $\|\Delta(-1)\| = 1$ |
| **$4_1$** | $0$ | 3 / 6 | Cubic octahedral, $\theta_{\text{cone}} = 45.00^\circ$ | Amphicheiral 4-crossing braid $\sigma_1\sigma_2^{-1}\sigma_1\sigma_2^{-1}$; figure-eight $4_1$ closure $\Delta(t) = -t + 3 - t^{-1}$, $\|\Delta(-1)\| = 5$ |

Two boundary conditions on $S^2(R)$ are compared:
1. **Pinned boundary conditions (baseline):** All asymptotic tether endpoints fixed on $S^2(R)$; all interior vertices fluctuate inside $B(0, R)$.
2. **Cone-sliding boundary conditions (control):** Endpoints slide freely on $S^2(R)$ via symmetric geodesic steps inside disjoint spherical caps of half-angle $\alpha_{\text{cap}} = \pi/4 - 0.05\text{ rad}$ (strictly preventing endpoint permutation while removing rigid pinning at $r = R$).

### 2.4 Topology-Preserving MCMC Moves & Two-Layer No-Strand-Passing Guard

Each sweep attempts $3N$ detailed-balance-preserving moves in C++17/OpenMP (`cpp/mcmc_kernel.cpp`):
- **Single-bead displacement (60%):** Uniform ball step $\Delta\mathbf{x}$ ($\|\Delta\mathbf{x}\| \le 0.25d$, tuned during burn-in for 35–42% acceptance).
- **Crankshaft sub-chain rotation (30%):** Rigid rotation of an interior sub-chain $\{i+1,\dots,j-1\}$ ($2 \le j-i \le \min(12, N-1)$) around chord $\mathbf{x}_{s,j} - \mathbf{x}_{s,i}$ (78–89% acceptance, drastically lowering autocorrelation times).
- **Boundary cone slide (10%, when enabled):** Symmetric tangent-plane step projected back onto $S^2(R)$ inside the endpoint cap.

Every candidate move passes a **two-layer topological guard**:
1. **Static excluded volume & curvature:** $D(e_a, e_b) \ge d$ and $R_{\text{curv}} \ge d/2$.
2. **Exact swept-triangle continuous collision detection (CCD):** Every moved segment sweeps triangles $\triangle(\mathbf{x}_i, \mathbf{x}'_i, \mathbf{x}_{i\pm 1})$ (crankshaft moves sub-stepped to arc $< 0.25d$), tested against all non-adjacent segments via the exact Möller–Trumbore ray–triangle intersection test (`cpp/geometry.hpp`), mathematically eliminating strand tunneling.

Independently of CCD, every chain undergoes **periodic exact topological verification** every $10^4$ sweeps (`strand_sim/topology.py`): constructing the species' canonical exterior closure on $S^2(R)$ and computing the exact **Alexander polynomial $\Delta_K(t)$** via Wirtinger presentation and unit-circle DFT (plus exact Banchoff/Klenin–Langowski 3D Gauss writhe $\text{Wr}$ and pairwise open-strand linking integrals $L_{ab}$). Any mismatch triggers an immediate hard assertion failure; zero topology violations occurred across all $>700$ production checks and $>10^6$-move stress tests.

---

## 3. Observable Extraction & Simulation Protocols

### 3.1 Crossing Angles, Tether-Cone Angles, and $\alpha$ Estimators (`strand_sim/observables.py`)

- **Core crossings $\{(\delta_k, s_k, \epsilon_k)\}$:** For each distinct strand pair $(a, b)$, compute the full segment distance matrix $D_{ij}$ and extract the global minimum (primary core crossing) plus all local strict minima with $s < 3d$. Record separation $s \ge d$, acute opening angle $\delta = \arccos(|\hat{\mathbf{t}}_a \cdot \hat{\mathbf{t}}_b|) \in [0, \pi/2]$, and 3D handedness $\epsilon = \operatorname{sign}((\hat{\mathbf{t}}_a \times \hat{\mathbf{t}}_b)\cdot(\mathbf{p}_a - \mathbf{p}_b))$.
- **2021–2022 single-crossing estimator:** Evaluates the exact reduced kernel
  $$\sqrt{\alpha}_{\text{2021}}^{\text{emp}} = \mathbb{E}_{\text{MCMC}}\!\left[\frac{3}{8}\sin\delta\cos^3\!\left(\frac{\delta}{2}\right)\right]$$
  for bare 2021 ($p_i = 0$), fixed-ratio 2022 ($p_i = 0.5\,p_d$), and coupled 3D steric clasp integration ($1 - R(\delta)$).
- **2026 six-cone estimator:** On concentric measurement shells $r_{\text{shell}} \in \{2.5d, 4d, R/2, 0.8R\}$ centered on the instantaneous core centroid, measure local Euler longitude/latitude $(\vartheta_m, \phi_m)$ and polar angle $\theta_{\text{polar}}$ of each tether relative to its equilibrium axis $\hat{\mathbf{e}}_m$. Report effective isotropic variance $\sigma^2_{\text{eff}} = \frac{1}{2}\mathbb{E}[\theta_{\text{polar}}^2]$ and evaluate $\alpha_0 = p^2$ under three projection prescriptions:
  1. **Signed (unbounded):** $p_{\text{signed}} = \mathbb{E}[\cos(2\vartheta)\cos(2\phi)]$ (plus Gaussian plug-in $e^{-8\sigma^2_{\text{eff}}}$),
  2. **Truncated to physical kissing cone:** $p_{\text{trunc}} = \mathbb{E}[\cos(2\vartheta)\cos(2\phi)\,\mathbf{1}_{|\vartheta|\le\theta_c,\,|\phi|\le\theta_c}]$,
  3. **Clamped non-negative:** $p_{\text{clamp}} = \mathbb{E}[\max(0, \cos 2\vartheta)\max(0, \cos 2\phi)]$,
  plus geometry-rescaled cone projection $k_{\text{cone}} = \pi/(2\theta_{\text{cone}})$ ($k_{\text{tet}} = 1.6439$ for tetrahedral quarks vs. $k_{\text{oct}} = 2$ for cubic leptons).

### 3.2 Three-Dimensional Steric Clasp Monte Carlo (`cpp/clasp_kernel.cpp`, `strand_sim/clasp.py`)

Testing Schiller (2022, §18) directly, we measure $R(\delta) = p_i(\delta)/p_d(\delta)$ across $\delta \in \{15^\circ, 30^\circ, 45^\circ, 60^\circ, 75^\circ, 90^\circ\}$ via three complementary probes:
1. **Method A — Static configuration-space steric clasp volume:** Stratified MC ($10^6$ trials per $\delta$ over $(\beta, \gamma)$ directions, baseline separation $s = 1.25d$, helical photon loop radius $R_\gamma = 2.5d$) measuring admissible hard-tube Cantarella simple-clasp volumes $V_d$ (untwisting acute wedge) vs. $V_i$ (over-twisting complementary wedge), with robustness sweeps over $s/d \in [1.05, 2.00]$ and $R_\gamma/d \in [1.5, 8.0]$.
2. **Method B — Dynamic twist-transfer trajectories:** $2 \times 10^4$ topology-preserving advected/rotating hard-tube trajectories per $\delta$ interacting with a flexible pinned skew crossing, recording both approach-sector clasps and topological Gauss linking transitions ($\Delta L_{12}$ crossing switch vs. double twist).
3. **Curved 3-strand core cutouts:** Static steric clasp sampling performed directly on 12 equilibrated $(R/d=20, \kappa=2)$ electron core snapshots.

### 3.3 Relativistic Lorentz Contraction vs. One-Loop QED (`strand_sim/lorentz.py`)

Equilibrated $(R/d = 20, \kappa = 2)$ electron ensembles are Lorentz-contracted via $\mathbf{x}' = \mathbf{x}_{\text{core}} + (\mathbf{x}-\mathbf{x}_{\text{core}})_\perp + \gamma_L^{-1}((\mathbf{x}-\mathbf{x}_{\text{core}})\cdot\hat{\mathbf{v}})\hat{\mathbf{v}}$ across $\gamma_L \in [1, 10^5]$ along 50 Fibonacci-lattice isotropic directions, $\hat{\mathbf{z}}$, and the $C_3$ core axis $\frac{1}{\sqrt{3}}(1,1,1)$. To separate pure kinematic compression from hard-tube steric crowding, full hard-tube MCMC re-equilibration is also performed inside Lorentz-contracted oblate spheroids $(x_\perp/R)^2 + (\gamma_L x_\parallel/R)^2 = 1$ at $\gamma_L \in \{1, 2, 5, 10\}$. Results are compared against the exact one-loop QED vacuum-polarization (Uehling) integral (`strand_sim/analytical.py`):
$$\Delta\alpha^{-1}_{\text{QED}}(Q) = -\frac{2}{\pi} \int_0^1 x(1-x)\ln\!\left(1 + \frac{Q^2}{m_e^2}x(1-x)\right)dx \;\xrightarrow{Q\gg m_e}\; -\frac{2}{3\pi}\!\left[\ln\!\left(\frac{Q}{m_e}\right) - \frac{5}{6}\right].$$

### 3.4 Constrained Hard-Tube Ropelength Minimization (`cpp/tighten_kernel.cpp`, `strand_sim/tighten.py`)

To compute minimum-ropelength ("tight") shapes under identical hard-tube and topological constraints, total polygonal contour length $\mathcal{L}(\mathbf{X}) = \sum_s \sum_{i=0}^{N-2} \|\mathbf{x}_{s,i+1} - \mathbf{x}_{s,i}\|$ is minimized with endpoints pinned on $S^2(R)$ via projected-gradient descent combining:
- Negative contour-length gradient descent with tangential bond equalization,
- Active hard-tube contact-normal projection whenever $D(e_a, e_b)$ approaches $d$,
- Log-linear step-size annealing ($0.14d \to 2 \times 10^{-4}d$), and
- Exact per-move enforcement of $D(e_a, e_b) \ge d$, $R_{\text{curv}} \ge d/2$, and swept-triangle CCD.

Every species at $R/d = 10$ is minimized independently from **4 distinct starting configurations** (the analytical initializer plus 3 decorrelated $\kappa = 2$ MCMC snapshots), with exact $\Delta_K(t)$ verification after every run (37/37 runs verified).

---

## 4. Convergence Criteria & Uncertainty Quantification

- **Multi-chain parallelism:** $M = 8$ independent chains per MCMC parameter cell with deterministic SplitMix64 / PCG64 seeds.
- **Stationarity & effective sample size:** Production runs automatically extend until split Gelman–Rubin $\max\hat{R} < 1.02$ and Madras–Sokal automatic-windowing $\min\text{ESS} \ge 1{,}000$ across primary observables ($E_{\text{bend}}$, $\bar{\delta}$, $\sigma^2_{\text{eff}}$).
- **Error bars:** Linear means report inter-chain mean $\pm$ standard error; all nonlinear observables ($\alpha_{2022}^{-1}$, $\sigma^2_{\text{eff}}$, $\alpha_0^{-1}$, $p_i/p_d$, universality ratios) carry **95% circular moving-block bootstrap confidence intervals** with block length $\ge 4\tau_{\text{int}}$.

---

## 5. Six-Tier, 19-Test Automated Verification Hierarchy (`tests/`)

Every code path is gated behind 19 automated `pytest` tests organized in six independent verification tiers (19/19 passing):

| Tier | Test Module | Tests | Exact Benchmarks & Invariants Verified |
| :---: | :--- | :---: | :--- |
| **1** | `tests/test_analytical.py` | 4 | (1) 2021 triple integral & reduced $\delta$-kernel $\frac{3}{8}\sin\delta\cos^3(\delta/2)$ match exact $\frac{71}{280\sqrt{2}}$ ($\alpha^{-1} = 156800/5041 = 31.1049395\dots$) to $< 10^{-12}$. (2) 2022 integral ($124.419758\dots$) and all 7 sensitivity variants (prose $\beta \to 58.96$, radian $\nu \to 12.61/50.43$, uniform $\delta \to 40.45$, double wedge $\to 7.78$, $\tan^2(\delta/2) \to 80.99$, complementary $\to 59.14$). (3) 2026 signed ($e^{\pi^2/2} = 139.0456$), truncated ($21.50$), clamped ($21.31$), abs ($5.97$), uniform-cone ($5.18$), and de Vries fixed point ($137.0359990958297\dots$) to $< 10^{-12}$. (4) Exact 1-loop QED Uehling $Q \to 0$ limit and high-$Q$ match to $-\frac{2}{3\pi}[\ln(Q/m_e) - 5/6]$ ($< 10^{-4}$ at $\gamma_L = 10^3$). |
| **2** | `tests/test_geometry.py` | 4 | (1) Exact 3D segment–segment distance on **12 analytic edge cases** (perpendicular skew, $45^\circ$ skew, parallel separated/overlapping/disjoint, collinear disjoint/overlapping, T-junction, V-junction, near-parallel $\theta = 10^{-8}$, 1-degenerate, 2-degenerate) with $< 10^{-12}$ C++/NumPy parity. (2) **500 random 3D segment pairs** verifying C++/NumPy parity ($< 10^{-12}$). (3) **7 adversarial swept-triangle CCD tests** (direct piercing, $10^{-4}$ micro-tunneling, edge grazing, vertex grazing, coplanar crossing, disjoint offset, parallel plane). (4) Exact discrete circumradius on a $60^\circ$-chord circle ($R_{\text{curv}} = 0.5$ to $< 10^{-12}$) and orthogonal infinite-line Gauss linking limit ($L_{ab} \to \pm 0.5$, C++/NumPy parity $< 10^{-12}$). |
| **3** | `tests/test_topology.py` | 3 | (1) Exact initial Alexander polynomials, determinants, crossing signs, and $B_3$ braid word for $e^-$ ($\Delta = t-1+t^{-1}, \|\Delta(-1)\|=3, \epsilon = -1$), $e^+$ (mirror writhe, $\epsilon = +1$), $\nu_e$ ($\Delta = 1$, 0 crossings), and amphicheiral $4_1$ ($\Delta = -t+3-t^{-1}, \|\Delta(-1)\|=5$). (2) **$100\%$ topological invariance across $> 10^6$ accepted MCMC moves** (hard-tube + CCD + $\Delta_K(t)$ checked at every chunk). (3) Explicit **topology-breaker detection** verifying an illicit strand passage immediately raises `TOPOLOGY VIOLATION`. |
| **4** | `tests/test_mcmc_invariance.py` | 2 | (1) **Exact WLC Langevin detailed balance:** on an unconstrained free-end single chain across $\kappa \in \{0, 0.5, 2, 10\}$, empirical $\langle\hat{\mathbf{t}}_i \cdot \hat{\mathbf{t}}_{i+1}\rangle$ matches exact $\coth(\kappa) - 1/\kappa$ within $3\sigma$. (2) Full MCMC $e^- \leftrightarrow e^+$ mirror invariance ($\langle\text{Wr}_{e^+}\rangle = -\langle\text{Wr}_{e^-}\rangle$, $\alpha_{e^+} = \alpha_{e^-}$) and $\nu_e$ zero chiral asymmetry ($\langle\sum\epsilon_k\rangle = 0$, $\langle L_{\text{sum}}\rangle = 0$). |
| **5** | `tests/test_clasp_symmetry.py` | 1 | **Exact $\delta = \pi/2$ clasp symmetry:** verifies both static configuration-space steric volume MC (including forward/opposite wedge equality) and dynamic twist-transfer trajectory MC satisfy $p_i(\pi/2)/p_d(\pi/2) = 1.00$ within $3\sigma_{\text{MC}}$. |
| **6** | `tests/test_phase2.py` | 5 | (1) Multi-species topological/geometric invariants for $e^-, \mu^-, d, u, W^-$ ($\|\Delta(-1)\| = 3, 7, 3, 3, 3$), exact Gauss-linking charge ordering, and exact tetrahedral dot products $\hat{\mathbf{e}}_i\cdot\hat{\mathbf{e}}_j = -1/3$ ($109.471^\circ$). (2) Explicit topology-breaker detection for every species ($\mu^-, d, u, W^-$). (3) Tight-tangle ropelength invariants ($s_{\min} \ge d$, $R_{\text{curv}} \ge d/2$, fixed endpoints) and geometric theorems ($L_{\text{tight}}(d) > 4R$, $L_{\text{tight}}(u) > L_{\text{tight}}(d) + 1.5d$, $L_{\text{tight}}(\mu^-) > L_{\text{tight}}(e^-) + 8d$, $\delta^{\text{tight}}(W^-) < 35^\circ < 75^\circ < \delta^{\text{tight}}(e^-)$). (4) Multi-start ropelength reproducibility (spread $< 0.25d$). (5) End-to-end 2-strand and 3-strand universality pipeline and tetrahedral cone rescaling $k_{\text{tet}} = \pi/(2\theta_{\text{tet}})$. |
