# Strand Conjecture Fine-Structure Constant ($\alpha$): Analytical Audit & 3D Hard-Tube Simulation Suite

A self-contained analytical audit, C++17/OpenMP + Python 3D hard-tube Monte Carlo simulation suite, and standalone technical report testing Christoph Schiller's strand-tangle derivations of the fine-structure constant $\alpha$ across the 2021–2022 single-crossing twist-transfer integral (*Eur. Phys. J. Plus* **136**, 79, 2021; *J. Geom. Phys.* **178**, 104551, 2022) and the 2026 six-cone Gaussian fluctuation / de Vries $q$-series model (Kauffman & Schiller, Zenodo `21467195`, July 2026; Schiller, Zenodo `24293177`, Dec. 2026).

Rather than introducing adjustable parameters to fit $\alpha^{-1} \approx 137.036$, this codebase tests five specific, falsifiable geometric and statistical claims directly on impenetrable, topology-preserving 3D hard-tube tangles ($d = 2\ell_{\text{Pl}}$) verified by exact swept-triangle continuous collision detection (CCD) and periodic Alexander polynomial ($\Delta_K(t)$) checks:

1. **Ensemble measure independence & continuum scaling** across bending stiffness $\kappa \in \{0, 0.5, 2, 5\}$, boundary radius $R/d \in \{5, 10, 20, 40\}$, contour slack $\lambda \in \{1.10, 1.25, 1.50\}$, radial measurement shell $r/R$, and pinned vs. cone-sliding boundary conditions.
2. **Three-dimensional steric clasp ratio $p_i(\delta)/p_d(\delta)$** for a hard-tube Cantarella "simple clasp" (static configuration-space volume MC, dynamic CCD twist-transfer trajectories, and curved 3-strand electron core cutouts), testing Schiller's constant $p_i/p_d = 0.5 \pm 0.1$ ansatz and exact $\delta = \pi/2$ symmetry.
3. **Relativistic Lorentz-contraction running $\alpha(\gamma_L)$** across $\gamma_L \in [1, 10^5]$ (kinematic contraction along 50 isotropic directions, $\hat{\mathbf{z}}$, and the $C_3$ core axis, plus sterically re-equilibrated oblate-spheroid MCMC at $\gamma_L \in \{1, 2, 5, 10\}$) compared against exact one-loop QED vacuum polarization.
4. **Tight-tangle vs. thermal-average equivalence** via multi-start constrained hard-tube ropelength minimization preserving $s_{\min} \ge d$, $R_{\text{curv}} \ge d/2$, and exact $\Delta_K(t)$ invariance.
5. **Electric-charge universality** across five distinct charged Standard Model tangle topologies ($e^-, \mu^-, d, u, W^-$) alongside mirror positron ($e^+$) and electrically neutral ($\nu_e$, amphicheiral $4_1$) controls.

---

## Standalone Report & Documentation

- **Compiled Publication PDF (14 pages, rendered LaTeX + all 6 figures):** [`report/schiller-strand-alpha-report.pdf`](report/schiller-strand-alpha-report.pdf)
- **Full Markdown Report (with LaTeX math & embedded figures):** [`report/schiller-strand-alpha-report.md`](report/schiller-strand-alpha-report.md)
- **Experimental Design, Mathematical Specifications & 19-Test Verification Hierarchy:** [`METHODOLOGY.md`](METHODOLOGY.md)

---

## 3D Animations: Electron Dirac Belt Trick

**[Interactive 3D Showcase (GitHub Pages)](https://mrcreonlevit.github.io/schiller-strand-conjecture/)** · **[Open Stationary 4π 3D Viewer](https://mrcreonlevit.github.io/schiller-strand-conjecture/stationary-3d.html)** · **[Open Propagating 2× (16π) 3D Viewer](https://mrcreonlevit.github.io/schiller-strand-conjecture/propagating-3d.html)**

Interactive Three.js PBR WebGL visualizations of Schiller's tightened, $C_3$-symmetrized 3-strand, 6-tether chiral electron ($|\Delta(-1)| = 3$, crossing signs $[-1,-1,-1]$) undergoing continuous $\mathrm{SU}(2)$ spin-$1/2$ belt-trick homotopy with strictly zero self-intersection (click either preview to launch the live 3D viewer):

| Stationary Spin-$1/2$ Electron ($720^\circ / 4\pi$ Seamless Loop) | Propagating Electron $2\times$ Distance ($\Delta x = 30.0$, $4 \times 720^\circ = 16\pi$) |
| :---: | :---: |
| [![Interactive 3D Stationary 4π Electron Viewer](docs/media/belt-trick/stationary-3d-viewer-preview.gif)](https://mrcreonlevit.github.io/schiller-strand-conjecture/stationary-3d.html) | [![Interactive 3D Propagating 2× 16π Electron Viewer](docs/media/belt-trick/propagating-2x-3d-viewer-preview.gif)](https://mrcreonlevit.github.io/schiller-strand-conjecture/propagating-3d.html) |
| [**Launch Interactive 3D Viewer (Stationary 4π)**](https://mrcreonlevit.github.io/schiller-strand-conjecture/stationary-3d.html) | [**Launch Interactive 3D Viewer (Propagating 2×, 16π)**](https://mrcreonlevit.github.io/schiller-strand-conjecture/propagating-3d.html) |

- **Collision-Free Homotopy & Numerical Verification:** Using `strand_sim`'s exact C++ segment–segment centerline check (`pairwise_distance_matrix_cpp`) on `CubicSpline`-interpolated centerlines:
  - **Stationary 4π WebGL & Cycles ($d = 0.88$, $R = 14.0$, 300 frames):** $\min s_{\text{inter}} / d = \mathbf{1.7039}$ (worst at frame 171), $\min s_{\text{intra, non-adj}} / d = \mathbf{2.2858}$, $\min R_{\text{curv}} / d = \mathbf{0.9005} > 0.5$.
  - **Propagating 2× WebGL ($d = 0.85$, $R_{\text{lab}} = 46.0$, $\Delta x = 30.0$, $4 \times 720^\circ = 16\pi$, 480×240 dense):** $\min s_{\text{inter}} / d = \mathbf{1.7480}$, $\min s_{\text{intra, non-adj}} / d = \mathbf{2.1616}$, $\min R_{\text{curv}} / d = \mathbf{1.0791} > 0.5$ (`1.7152` on exported 192×144 Int16 keyframes).

<details>
<summary>Pre-rendered Blender 4.0 Cycles PBR Videos (720p MP4) &amp; 2×3 Contact Sheets</summary>

*Note: The pre-rendered propagating Cycles MP4 below shows the earlier $2 \times 720^\circ$ ($8\pi$, $\Delta x = 15.0$, $R_{\text{lab}} = 26.0$, $\min s_{\text{inter}}/d = 1.4403$) render; launch the interactive 3D WebGL viewer above for the updated $2\times$-distance $16\pi$ ($\Delta x = 30.0$) trajectory.*

| Stationary Cycles Render ($4\pi$) | Earlier Propagating Cycles Render ($8\pi$, $\Delta x = 15.0$) |
| :---: | :---: |
| ![Stationary Electron Belt Trick](docs/media/belt-trick/electron-belt-trick-stationary-preview.gif) | ![Propagating Electron Belt Trick](docs/media/belt-trick/electron-belt-trick-propagating-preview.gif) |
| [Full 720p MP4](docs/media/belt-trick/electron-belt-trick-stationary.mp4) · [2×3 Contact Sheet (0°–600°)](docs/media/belt-trick/preview-stationary.png) | [Full 720p MP4](docs/media/belt-trick/electron-belt-trick-propagating.mp4) · [2×3 Contact Sheet](docs/media/belt-trick/preview-propagating.png) |

</details>
- **Reproduce:** With `blender` ($\ge 4.0$), `ffmpeg`, and `cpp/libstrand_sim.so` built, run:

```bash
python3 scripts/render_belt_trick.py --mode all --quality production
# Or run geometry + exact C++ clearance checks without Blender:
python3 scripts/render_belt_trick.py --mode all --verify-only
```

---

## Executive Summary of Findings

| Tested Claim / Assumption | Model Prediction | Empirical Analytical & 3D Hard-Tube Result | Outcome |
| :--- | :--- | :--- | :---: |
| **1. Crossing-angle PDF $P(\delta)$** (2021–2022) | Isotropic $P(\delta) = \sin\delta$ ($\langle\delta\rangle = 57.30^\circ$) | Chiral $e^-$ favors near-orthogonal crossings: $\langle\delta\rangle = 64.1^\circ\text{--}66.4^\circ$, $\text{KS} = 0.137\text{--}0.190$ ($p < 10^{-30}$); shifts $\alpha_{2022}^{-1}$ *down* from $124.42$ to $120.38\text{--}121.57$. Neutral $\nu_e$ yields $56.80^\circ$ ($\text{KS} = 0.016$). | **Not supported** |
| **2. Constant clasp ratio $p_i/p_d$** (2022) | Constant $p_i/p_d = 0.5 \pm 0.1$ | Exact $90^\circ$ symmetry forces $p_i(90^\circ)/p_d(90^\circ) = 1$. Static 3D clasp rises monotonically from $0.0905 \pm 0.0007$ ($15^\circ$) to $0.9988 \pm 0.0045$ ($90^\circ$), tracking $\tan(\delta/2)$ and matching curved core cutouts. Coupled integration gives $\alpha^{-1} = 162.0$ ($\sin\delta$), $224.8$ (empirical $P(\delta)$), $253.1$ (dynamic $\Delta L_{12}$), or $4{,}315$ (dynamic sector). | **Falsified** |
| **3. Cone variance $\sigma^2 = \pi^2/16$ & continuum limit** (2026) | Measure-independent $\sigma^2 = \pi^2/16 = 0.6169\text{ rad}^2$ ($\sigma = 45.0^\circ$) | At $r = 0.5R$, $\sigma^2_{\text{eff}} \propto (R/d)^{-1}$ across $R/d \in [5,40]$ ($0.155 \to 0.062 \to 0.029 \to 0.014$ at $\kappa=2$), sending $\alpha_0^{-1} \to 1$ as $R/d \to \infty$. Varies $71\times$ with radial shell $r/R$, $6.0\times$ at fixed $r=2.5d$ across $R/d$, $10.3\times$ with slack $\lambda$, $3.05\times$ under cone-sliding BCs, and $1.7\times$ with $\kappa$. | **Falsified** |
| **4. Positivity of 2026 projection integral** | Unbounded signed $\langle\cos 2\vartheta\cos 2\phi\rangle^{-2} = e^{\pi^2/2} = 139.05$ | Negative weights outside $[-\pi/4, \pi/4]$ cancel $60.7\%$ of the positive integral. Non-negative projections collapse $139.05 \to 21.31\text{--}21.50$ analytically ($6.5\times$) and collapse the inner shell ($R=20, \kappa=2, r=2.5d$) from $137.4 \to 29.1\text{--}29.6$ ($4.7\times$). | **Falsified** |
| **5. Charge specificity of $\sigma^2$** (2026) | Charged chiral $e^-$ vs. neutral $\nu_e$ and amphicheiral $4_1$ | Neutral amphicheiral $4_1$ ($\langle L_{\text{sum}}\rangle = 0.000 \pm 0.006$) has $\sigma^2_{\text{eff}}(0.5R) = 0.0628\text{--}0.0640$, indistinguishable from $e^-$ ($0.0615\text{--}0.0624$). Unknotted neutral $\nu_e$ has $3.45\times$ larger variance ($0.2151$). | **Falsified** |
| **6. QED running from Lorentz contraction** (2026) | Screening: $\Delta\alpha^{-1}(\gamma_L) \approx -\frac{2}{3\pi}\ln\gamma_L < 0$ ($\Delta\alpha^{-1}(10^3) = -1.289$) | Opposite sign (anti-screening, $\Delta\alpha^{-1} > 0$) and asymptotic plateau: isotropic boost saturates at $+0.351$ (saturation $R^2=0.954$ vs. log $R^2=0.875$); $\hat{\mathbf{z}}$-boost saturates at $+27.55$; oblate-spheroid re-equilibrated MCMC ($\gamma_L \in [1,10]$) shifts $+1.36$ ($\alpha_0^{-1}$) and $+5.27$ ($\alpha_{2022}^{-1}$). | **Falsified** |
| **7. Tight-tangle $\approx$ thermal average** (2026) | Minimum-ropelength core matches thermal ensemble average | Tight $e^-$ ($R/d=10$) locks at $\delta^{\text{tight}} = 87.72^\circ$, $s = 1.000\,d$, $\alpha_{2022}^{-1} = 202.88$, $\sigma^2_{\text{tight}}(5d) = 0.00531$ vs. thermal $65.0^\circ\text{--}65.9^\circ$, $\langle s/d\rangle = 1.76\text{--}2.03$, $\alpha_{2022}^{-1} = 120.6\text{--}121.7$, $\sigma^2 = 0.0506\text{--}0.0834$. Tightening raises $e^-, \mu^-, d, u$ $+15^\circ\text{--}23^\circ$ but collapses $W^-$ $-34.3^\circ$ to $17.11^\circ$ ($\alpha_{2022}^{-1} = 351.6$). | **Falsified** |
| **8. Electric-charge universality** ($e^-, \mu^-, d, u, W^-$) | Identical intrinsic $\alpha$ per unit charge across all charged tangles | In 2026 model ($R/d=10, \kappa=2$): $\mu^-$ (identical $Q=-1$ and 6 cubic tethers to $e^-$) has $4.74\times$ larger $\sigma^2(5d)$ ($0.2916$ vs. $0.0615$), yielding $\alpha_{0,\mu^-}/\alpha_{0,e^-} = 0.188$ ($-81.2\%$ at $r=5d$) and $0.058$ ($17.2\times$ drop at $r=2.5d$). Across all 5 charged species, $\alpha_{0,X}/\alpha_{0,e}$ spans $6.8\text{--}7.4\times$ ($5d$) and $77\text{--}110\times$ ($2.5d$). Coupled 2022 clasp spans $2.12\times$ ($W^-: 0.590$ to $u: 1.252$). | **Falsified** |

---

## Quick Start: Build, Test, and Reproduce

### Prerequisites

- **C++17 compiler with OpenMP support** (`g++` $\ge 9$ on Linux; `clang++` with `libomp` on macOS)
- **Python $\ge 3.11$** with `numpy`, `scipy`, `matplotlib`, and `pytest`

### 1. Create a Python Environment & Install Dependencies

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -e . pytest
```

### 2. Compile the C++17 / OpenMP Shared Library

```bash
bash cpp/build.sh
```

This compiles `cpp/mcmc_kernel.cpp`, `cpp/clasp_kernel.cpp`, and `cpp/tighten_kernel.cpp` (with header `cpp/geometry.hpp`) into `cpp/libstrand_sim.so` using `g++ -O3 -march=native -fopenmp -shared -fPIC -std=c++17`.

### 3. Run the 19-Test Verification & Invariance Suite

```bash
pytest -v
```

All **19/19 tests** verify exact analytical integrals, 3D segment-segment distances (12 analytic edge cases + 500 random C++/NumPy parity checks), adversarial swept-triangle CCD tunneling rejection, Alexander polynomial invariants (including $> 10^6$ accepted MCMC moves and intentional topology-breaker detection), exact free-end WLC Langevin detailed balance ($\coth\kappa - 1/\kappa$), $e^- \leftrightarrow e^+$ mirror symmetry, $\nu_e$ achiral null, exact $\delta = \pi/2$ clasp symmetry, multi-species ropelength theorems, and the universality pipeline.

### 4. Reproduce the Full Production Simulations & Figures

All random seeds are deterministic (SplitMix64 / PCG64). Pre-computed lightweight JSON summary outputs are included under `results/` for immediate inspection; running the CLI scripts below regenerates the full ensembles, raw `.npz` arrays, JSON summaries, and all 6 publication PNGs into `report/figures/`:

```bash
# Primary electron 4x4 sweep, controls, 3D steric clasp MC, Lorentz running + Figs 1-4
python3 scripts/run_phase1.py --resume

# Multi-species charge universality (e-, mu-, d, u, W-, e+, 4_1) & tight-tangle ropelength + Figs 5-6
python3 scripts/run_phase2.py --resume
```

Both scripts support `--plots-only` (when full `.npz` arrays are present in `results/`) and `--media-dir <path>` to direct figure output elsewhere.

---

## Repository Layout

```text
.
├── README.md                              # Overview, build/test/reproduction guide, summary scorecard
├── METHODOLOGY.md                         # Full mathematical specification & 19-test verification hierarchy
├── pyproject.toml                         # Python package metadata & pytest configuration
├── .gitignore                             # Excludes .venv, compiled *.so, raw *.npz, logs, caches
├── cpp/
│   ├── build.sh                           # Compiles C++17/OpenMP kernels into cpp/libstrand_sim.so
│   ├── geometry.hpp                       # Exact segment-segment distance, swept-triangle CCD, Gauss linking
│   ├── mcmc_kernel.cpp                    # OpenMP multi-chain hard-tube MCMC (local, crankshaft, cone-slide)
│   ├── clasp_kernel.cpp                   # 3D hard-tube Cantarella clasp static volume & dynamic trajectory MC
│   └── tighten_kernel.cpp                 # Projected-gradient constrained hard-tube ropelength minimizer
├── strand_sim/
│   ├── __init__.py
│   ├── analytical.py                      # Exact 2021/2022/2026 integrals, de Vries q-series, 1-loop QED Uehling
│   ├── geometry.py                        # Pure-NumPy reference geometry + ctypes wrappers for libstrand_sim.so
│   ├── topology.py                        # Canonical closures, Wirtinger Alexander polynomial, writhe & linking
│   ├── tangles.py                         # Exact initializers: e-, e+, mu-, d, u, W-, nu_e, 4_1, free WLC
│   ├── mcmc.py                            # Multi-chain driver, split-Rhat, Madras-Sokal ESS, block bootstrap
│   ├── observables.py                     # Core crossings, P(delta), P(s), tether-cone angles & alpha estimators
│   ├── clasp.py                           # Static clasp volume, dynamic twist-transfer & core cutout drivers
│   ├── lorentz.py                         # Kinematic boost contraction, oblate-spheroid MCMC & QED benchmark
│   ├── tighten.py                         # Multi-start tight-tangle ropelength minimization & invariants
│   ├── phase2.py                          # Multi-species universality driver & comparative tables
│   ├── plotting.py                        # Publication figure generator (Figures 1-4)
│   └── phase2_plotting.py                 # Publication figure generator (Figures 5-6)
├── scripts/
│   ├── run_phase1.py                      # End-to-end deterministic CLI for primary sweeps, clasp, & Lorentz
│   ├── run_phase2.py                      # End-to-end deterministic CLI for tight-tangle & universality
│   ├── render_belt_trick.py               # Reproducible Blender Cycles belt-trick renderer & C++ verifier
│   └── export_web_data.py                 # Exports C++-verified trajectories to compact Three.js ES modules
├── docs/                                  # GitHub Pages (/docs) HTML5 showcase, WebGL viewers & media
│   ├── .nojekyll
│   ├── index.html                         # Dark-studio HTML5 video page & clearance verification summary
│   ├── stationary-3d.html                 # Interactive 3D Three.js WebGL viewer (stationary 4π belt trick)
│   ├── propagating-3d.html                # Interactive 3D Three.js WebGL viewer (2× propagating 16π, Δx=30)
│   ├── js/belt-trick-viewer.js            # Reusable studio-lit Three.js PBR tube-homotopy viewer engine
│   ├── data/
│   │   ├── stationary-4pi.js              # Quantized Int16 C++-verified 4π trajectory ES module
│   │   └── propagating-2x-16pi.js         # Quantized Int16 C++-verified 2× propagating 16π trajectory
│   ├── vendor/three/                      # Pinned self-contained Three.js ES modules (no CDN dependencies)
│   └── media/belt-trick/
│       ├── stationary-3d-viewer-preview.gif
│       ├── propagating-2x-3d-viewer-preview.gif
│       ├── electron-belt-trick-stationary.mp4
│       ├── electron-belt-trick-propagating.mp4
│       ├── electron-belt-trick-stationary-preview.gif
│       ├── electron-belt-trick-propagating-preview.gif
│       ├── preview-stationary.png
│       └── preview-propagating.png
├── tests/
│   ├── test_analytical.py                 # Tier 1: Exact 2021, 2022, 2026, de Vries, and 1-loop QED tests
│   ├── test_geometry.py                   # Tier 2: Segment distance, CCD tunneling, curvature, linking parity
│   ├── test_topology.py                   # Tier 3: Alexander polynomials, >10^6-move invariance, breaker checks
│   ├── test_mcmc_invariance.py            # Tier 4: WLC Langevin detailed balance, e+/e- mirror, nu_e null
│   ├── test_clasp_symmetry.py             # Tier 5: Exact delta = pi/2 clasp symmetry (static & dynamic)
│   └── test_phase2.py                     # Tier 6: Multi-species topologies, ropelength bounds & universality
├── results/                               # Lightweight JSON summary outputs (~2.3 MB total)
│   ├── module1_primary.json               # 4x4 electron sweep (R/d x kappa) summary & 95% CIs
│   ├── module1_controls.json              # e+, cone-sliding, slack lambda, nu_e, and 4_1 controls
│   ├── module2_clasp.json                 # Static/dynamic clasp ratios, s/d & R_gamma sweeps, core cutouts
│   ├── module3_lorentz.json               # Kinematic boosts (3 axes) & oblate-spheroid MCMC vs. 1-loop QED
│   ├── phase1_summary.json                # Aggregated primary suite summary
│   └── phase2_summary.json                # Multi-species MCMC, universality ratios & 37 tight-tangle runs
└── report/
    ├── schiller-strand-alpha-report.pdf   # Standalone compiled publication PDF (14 pages)
    ├── schiller-strand-alpha-report.md    # Standalone Markdown report with LaTeX math
    └── figures/                           # All 6 high-resolution publication figures (220 DPI PNG)
        ├── fig1_crossing_angles_and_separations.png
        ├── fig2_tether_cones_measure_sweep.png
        ├── fig3_clasp_ratio_pi_pd.png
        ├── fig4_lorentz_boost_running.png
        ├── fig5_phase2_universality.png
        └── fig6_phase2_tight_vs_thermal.png
```
