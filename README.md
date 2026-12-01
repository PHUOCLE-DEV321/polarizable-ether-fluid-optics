# Polarizable-Ether Fluid Optics, Extended Longitudinal Electrodynamics, and Rank-2 Elastic Shear Modes

**Author:** Le Huynh Phuoc (*Independent Researcher*) · **Version:** `v1.2.0` · **License:** MIT

A self-consistent analytical framework, algebraic audit, numerical benchmark suite, and interactive 3D WebGL laboratory modeling electromagnetism, gravitation, relativistic kinematics, and vacuum wave phenomena in **flat 3D Euclidean space and absolute time**.

> **Unified Simulation Hub & Formulas:** Launch **[`index.html`](index.html)** directly in any modern browser to run **all 15 interactive 3D WebGL labs + Python benchmark summaries in a single self-contained offline file** (GitHub Pages ready). All consolidated derivations are documented in English in **[`FORMULAS.md`](FORMULAS.md)** (and in Vietnamese in [`paper/cong_thuc_da_sua.md`](paper/cong_thuc_da_sua.md)).

---

## Core Theoretical Highlights

1. **Lorentz–FitzGerald Standing-Wave Invariance (`Eqs. 1–7`)** — Self-consistent soliton contraction and internal clock slowing ($\gamma^{-1}$) emerge dynamically from the nonlinear Sine-Gordon PDE, yielding an exact null result for Michelson–Morley ($\partial t/\partial\theta_0 \equiv 0$) and satisfying Kennedy–Thorndike + Ives–Stilwell bounds.
2. **MacCullagh–Maxwell Elastic-Rotational Ether (`Eqs. 8–12`)** — Maps $\mathbf{H} = \alpha\mathbf{u}$ and $\mathbf{E} = -\kappa\mathbf{\Omega}$ under energy-density consistency $\kappa\alpha = G_a$, recovering Maxwell's curl laws and $c = \sqrt{G_a/(2\rho_a)}$.
3. **Extended Longitudinal S-Wave Electrodynamics (`Eqs. 13–18a`)** — Breaks gauge redundancy to promote a physical longitudinal compression field $S = \nabla\cdot\mathbf{A} + c^{-2}\partial_t\Phi$ obeying extended Poynting energy conservation (verified numerically to relative error `6.713e-08`).
4. **Unified Polarizable-Vacuum Lagrangian (`Eqs. 23–38`)** — Combines non-circular Lagally hydrodynamic sink attraction ($\mathbf{F}_g = -GMm/r^2\,\hat{\mathbf{r}}$) with refractive index $n(r) = e^{2GM/(rc^2)}$ to match all 4 classical Solar System tests simultaneously:
   - Mercury perihelion precession: **`42.9807 ''/cy`**
   - Solar light deflection: **`1.751192 ''`**
   - Cassini two-way Shapiro delay: **`262.4365 µs`**
   - Solar gravitational redshift: **`-2.1225 × 10⁻⁶`**
5. **Rank-2 Elastic Shear ($h_{ij}^{\text{TT}}$) & EHT Shadow Tests (`Eqs. 39–43`)** — Resolves LIGO quadrupole shear sensitivity ($n_{ij} = \delta_{ij} + \frac{1}{2}h_{ij}^{\text{TT}}$) and brings black-hole shadow impact parameter predictions inside Event Horizon Telescope bounds (`+4.63%` for exponential scalar, `0.00%` for self-coupled Spin-2).

---

## Repository Structure

```text
.
├── index.html                              # Single-file all-in-one interactive hub (15 WebGL labs + 10 solver benchmarks)
├── FORMULAS.md                             # Complete English formula reference across all 25 simulations
├── README.md                               # Project overview, benchmark results & simulation catalog
├── LICENSE                                 # MIT License
├── requirements.txt                        # Python dependencies (numpy, scipy, matplotlib)
├── paper/
│   ├── ether_monograph_4337101a.pdf        # Full English monograph (v1.2.0, Chapters I–VII & all benchmarks)
│   ├── tong_hop_gia_thuyet_ether_vi.pdf    # Vietnamese comprehensive monograph & 3D lab summary (v1.2 VI)
│   └── cong_thuc_da_sua.md                 # Original Vietnamese derivation audit (Chapters I–VI)
├── figures/                                # Generated high-resolution benchmark plots
└── simulations/                            # 10 Python solvers + 15 zero-dependency 3D WebGL/HTML labs
```

---

## Simulation Suite (25 Total)

### A. Python Numerical Benchmarks & 3D Solvers (10 Scripts)

| Script | Domain & Physics | Governing Model |
| :--- | :--- | :--- |
| [`mmx_refutation_sim.py`](simulations/mmx_refutation_sim.py) | Interferometry | Rigid Galilean vs. Lorentz–FitzGerald contracting arms (`Eqs. 4–7`) |
| [`soliton_lorentz_sim.py`](simulations/soliton_lorentz_sim.py) | Nonlinear PDE | Sine-Gordon soliton contraction & breather clock slowing |
| [`kinematic_experiments_sim.py`](simulations/kinematic_experiments_sim.py) | Kinematics | Kennedy–Thorndike (CMB drift) & Ives–Stilwell ($\gamma - 1$) |
| [`longitudinal_S_wave_sim.py`](simulations/longitudinal_S_wave_sim.py) | Extended Maxwell | RK4 longitudinal scalar $S$-wave propagation & Poynting balance (`Eqs. 13–18a`) |
| [`ether_ray_lagally_sim.py`](simulations/ether_ray_lagally_sim.py) | Gravity & Optics | Lagally volumetric sink integral (`Eq. 25`) & Eikonal ray bending (`Eq. 33`) |
| [`solar_strongfield_tests.py`](simulations/solar_strongfield_tests.py) | Solar System | Unified Lagrangian $n(r)=e^{2u}$ (`Eq. 38`): Mercury, lensing, Shapiro, redshift |
| [`tensor_gw_eht_sim.py`](simulations/tensor_gw_eht_sim.py) | GW & Strong-Field | Rank-2 elastic shear $h_{ij}^{\text{TT}}$ (`Eqs. 39–42`) & EHT shadow bounds |
| [`solar_system_ether_3d.py`](simulations/solar_system_ether_3d.py) | 3D N-Body Gravity | 8-planet Velocity-Verlet orbits in a Lagally ether sink field |
| [`ether_blackhole_3d.py`](simulations/ether_blackhole_3d.py) | 3D Optical Horizon | Draining vortex horizon ($\omega = c|\mathbf{k}| + \mathbf{v}\cdot\mathbf{k} = \text{const}$) |
| [`tesla_ether_3d_sim.py`](simulations/tesla_ether_3d_sim.py) | 3D Tesla Waves | Pure Euclidean 3D S-wave, sink rays & vortex ring |

### B. Interactive 3D WebGL & HTML5 Labs (15 Zero-Dependency Labs)

#### Electromagnetism, Optics & Wavefields
- [`ether_laser_webgl.html`](simulations/ether_laser_webgl.html) — Elastic ether sea & interactive draggable laser optics
- [`ether_light_wave_3d.html`](simulations/ether_light_wave_3d.html) — Transverse $\mathbf{E}\times\mathbf{B}$ shear propagation, refraction, double slit & ether wind
- [`ether_vortex_atom_lab.html`](simulations/ether_vortex_atom_lab.html) — Multi-layer Kelvin/Trefoil/Helmholtz vortex-atom circulation & RK4 ray tracing
- [`cosmic_pendulum_webgl.html`](simulations/cosmic_pendulum_webgl.html) — Central mirror fulcrum & symmetric Red/Blue standing-wave interchange
- [`cube_sphere_wavefield_webgl.html`](simulations/cube_sphere_wavefield_webgl.html) — Static mirror cubes & dynamic spherical vortex wave interference

#### Tesla Longitudinal Ether & Energy Engineering
- [`tesla_ether_3d_live.html`](simulations/tesla_ether_3d_live.html) — Real-time 60 FPS Euclidean 3D Tesla ether viewer
- [`tesla_longitudinal_race_webgl.html`](simulations/tesla_longitudinal_race_webgl.html) — Transverse light ($c$) vs. faster longitudinal S-wave ($c_S > c$) & Cherenkov-like Mach cone
- [`tesla_wardenclyffe_webgl.html`](simulations/tesla_wardenclyffe_webgl.html) — Wardenclyffe Tower spherical Earth–Ionosphere cavity waves & antipodal convergence
- [`tesla_valve_ether_webgl.html`](simulations/tesla_valve_ether_webgl.html) — Valvular Conduit fluid-ether diode & asymmetric AC rectification

#### Gravitation, Black Holes, Galaxies & Vacuum Quantum Effects
- [`solar_system_ether_3d_live.html`](simulations/solar_system_ether_3d_live.html) — 60 FPS 3D Solar System & Lagally ether flow field
- [`ether_blackhole_3d_live.html`](simulations/ether_blackhole_3d_live.html) — 60 FPS fluid-ether acoustic/optical black-hole horizon
- [`blackhole_ether_core_webgl.html`](simulations/blackhole_ether_core_webgl.html) — Non-singular superfluid ether core ($r_{\text{core}} > 0$) vs. classical singularity + polar jets
- [`galaxy_ether_vortex_webgl.html`](simulations/galaxy_ether_vortex_webgl.html) — Flat galaxy rotation curve ($v \to (GMa_0)^{1/4}$) via superfluid ether without dark matter
- [`casimir_ether_webgl.html`](simulations/casimir_ether_webgl.html) — Casimir effect ($P_C \propto -d^{-4}$) from zero-point ether cavity mode cutoff
- [`sonoluminescence_star_webgl.html`](simulations/sonoluminescence_star_webgl.html) — Rayleigh–Plesset acoustic collapse converting longitudinal waves into transverse $\mathbf{E}\times\mathbf{B}$ star flashes

---

## Quick Start

### 1. Run Python Benchmarks
```bash
pip install -r requirements.txt

python simulations/mmx_refutation_sim.py
python simulations/soliton_lorentz_sim.py
python simulations/longitudinal_S_wave_sim.py
python simulations/ether_ray_lagally_sim.py
python simulations/solar_strongfield_tests.py
python simulations/kinematic_experiments_sim.py
python simulations/tensor_gw_eht_sim.py
python simulations/tesla_ether_3d_sim.py --show
python simulations/solar_system_ether_3d.py --show
python simulations/ether_blackhole_3d.py --show
```

### 2. Launch All Simulations in One File (or Individual Offline Labs)
Open **[`index.html`](index.html)** directly in Chrome, Edge, or Firefox to switch cleanly across all **15 interactive 3D WebGL labs** and **10 Python benchmark tables** (zero build steps or external CDNs required):
```bash
# Windows example — Launch unified single-file hub
start index.html
```
