# Complete Mathematical & Simulation Formula Reference

**Framework:** Polarizable-Ether Fluid Optics, Extended Longitudinal Electrodynamics, and Rank-2 Elastic Shear Modes in **Flat 3D Euclidean Space & Absolute Time**.

This document consolidates all corrected analytical equations (Chapters I–VI from the monograph & derivation audit) alongside the dynamical models implemented across all **25 Python numerical benchmarks and interactive 3D WebGL labs** in [`simulations/`](simulations/).

---

## Table of Contents

1. [I. Standing-Wave Lorentz–FitzGerald Invariance & Kinematical Tests](#i-standing-wave-lorentzfitzgerald-invariance--kinematical-tests)
2. [II. MacCullagh–Maxwell Elastic-Rotational Ether & Transverse Light](#ii-maccullaghmaxwell-elastic-rotational-ether--transverse-light)
3. [III. Extended Electrodynamics, Longitudinal S-Waves & Tesla Systems](#iii-extended-electrodynamics-longitudinal-s-waves--tesla-systems)
4. [IV. Closed-Loop Sagnac Stokes Theorem & Vortex-Atom Hydro-Optics](#iv-closed-loop-sagnac-stokes-theorem--vortex-atom-hydro-optics)
5. [V. Fluid-Ether Gravity, Polarizable Index $n(r)=e^{2u}$, Black Holes & Galaxies](#v-fluid-ether-gravity-polarizable-index-nre2u-black-holes--galaxies)
6. [VI. Rank-2 Elastic Shear Waves ($h_{ij}^{\text{TT}}$) & EHT Black-Hole Shadow Tests](#vi-rank-2-elastic-shear-waves-h_ijtext--eht-black-hole-shadow-tests)
7. [VII. Vacuum Mode Cutoff (Casimir) & Longitudinal-to-Transverse Conversion (Sonoluminescence)](#vii-vacuum-mode-cutoff-casimir--longitudinal-to-transverse-conversion-sonoluminescence)

---

## I. Standing-Wave Lorentz–FitzGerald Invariance & Kinematical Tests

> **Simulations:** [`mmx_refutation_sim.py`](simulations/mmx_refutation_sim.py) · [`soliton_lorentz_sim.py`](simulations/soliton_lorentz_sim.py) · [`kinematic_experiments_sim.py`](simulations/kinematic_experiments_sim.py)

### 1.1 D'Alembert Wave Equation & Lorentz Transformation
In the stationary ether rest frame $\Sigma(x,y,z,t)$, a standing-wave perturbation $\psi$ obeys:

$$\nabla^2\psi - \frac{1}{c^2}\frac{\partial^2\psi}{\partial t^2} = 0 \qquad (1)$$

Under a rigid Galilean shift $(\xi = x - vt,\ \eta = y,\ \zeta = z,\ \tau = t)$, cross terms break spatial isotropy:

$$\left(1 - \frac{v^2}{c^2}\right)\frac{\partial^2\psi}{\partial\xi^2} + \frac{\partial^2\psi}{\partial\eta^2} + \frac{\partial^2\psi}{\partial\zeta^2} + \frac{2v}{c^2}\frac{\partial^2\psi}{\partial\xi\partial\tau} - \frac{1}{c^2}\frac{\partial^2\psi}{\partial\tau^2} = 0 \qquad (2)$$

Restoring an isotropic standing-wave form with uncontracted transverse dimensions $(B = 1)$ uniquely yields the Lorentz–FitzGerald factors ($\beta \equiv v/c$):

$$x' = \gamma(x - vt), \quad y' = y, \quad z' = z, \quad t' = \gamma\left(t - \frac{vx}{c^2}\right), \qquad \gamma = \frac{1}{\sqrt{1 - \beta^2}} \qquad (3)$$

### 1.2 Exact Michelson–Morley Null Result at Arbitrary Angle $\theta_0$
An arm of rest length $L_0$ at comoving angle $\theta_0$ undergoes longitudinal contraction $L_x = L_0\cos\theta_0\sqrt{1-\beta^2}$ and transverse invariance $L_y = L_0\sin\theta_0$:

$$L = L_0\sqrt{1 - \beta^2\cos^2\theta_0}, \qquad \tan\theta = \gamma\tan\theta_0 \qquad (4\text{–}5)$$

Combining the outgoing/incoming relative wave speeds $c_{\text{rel}}(\theta) = \sqrt{c^2 - v^2\sin^2\theta} \mp v\cos\theta$, the round-trip duration is independent of orientation:

$$t(\theta_0) = \frac{L}{c_{\text{rel}}(\theta)} + \frac{L}{c_{\text{rel}}(\theta + \pi)} = \frac{2\gamma L_0}{c} \implies \frac{\partial t(\theta_0)}{\partial\theta_0} \equiv 0 \qquad (6\text{–}7)$$

### 1.3 Soliton Contraction & Kinematical Benchmarks
- **Nonlinear Sine-Gordon Breather PDE** (`soliton_lorentz_sim.py`):

$$\frac{\partial^2\phi}{\partial t^2} - c^2\frac{\partial^2\phi}{\partial x^2} + \sin\phi = 0$$

spontaneously exhibits moving soliton contraction ($\gamma^{-1}$) and internal breather clock slowing ($\gamma^{-1}$).
- **Kennedy–Thorndike ($L_1 \neq L_2$) & Ives–Stilwell** (`kinematic_experiments_sim.py`): Length contraction alone leaves a CMB-frame drift of $\Delta\nu/\nu \approx 1.4256 \times 10^{-7}$, which cancels to `0` once internal clock dilation ($\gamma^{-1}$) is included. Second-order Doppler shift matches ESR (2014) at $\beta = 0.338$:

$$\frac{\lambda_+ + \lambda_-}{2\lambda_0} - 1 = \gamma - 1 = 0.062534$$

---

## II. MacCullagh–Maxwell Elastic-Rotational Ether & Transverse Light

> **Simulations:** [`ether_laser_webgl.html`](simulations/ether_laser_webgl.html) · [`ether_light_wave_3d.html`](simulations/ether_light_wave_3d.html)

Modeling the electromagnetic vacuum as an isotropic **rotational-elastic medium** (inertia density $\rho_a\ [\text{kg/m}^3]$, rotational shear modulus $G_a\ [\text{J/m}^3]$, transverse velocity $\mathbf{u}$ with $\nabla\cdot\mathbf{u}=0$, angular deformation $\mathbf{\Omega}$, and coupling constants $\alpha, \kappa > 0$):

$$\mathbf{H} = \alpha\mathbf{u}, \qquad \mathbf{E} = -\kappa\mathbf{\Omega} \qquad (8\text{a})$$

Rotational momentum balance and kinematic compatibility give Maxwell's curl equations directly:

$$\rho_a\frac{\partial\mathbf{u}}{\partial t} = G_a\nabla\times\mathbf{\Omega} \implies \nabla\times\mathbf{E} = -\mu_0\frac{\partial\mathbf{H}}{\partial t} = -\frac{\partial\mathbf{B}}{\partial t} \qquad (8\text{–}9)$$

$$\frac{\partial\mathbf{\Omega}}{\partial t} = -\frac{1}{2}\nabla\times\mathbf{u} + \mathbf{J}_{\text{mech}} \implies \nabla\times\mathbf{H} = \mathbf{J} + \varepsilon_0\frac{\partial\mathbf{E}}{\partial t} \qquad (10)$$

where $\mu_0 \equiv \frac{\rho_a\kappa}{\alpha G_a}$ and $\varepsilon_0 \equiv \frac{2\alpha}{\kappa}$. Energy-density consistency ($\frac{1}{2}\mu_0 H^2 = \frac{1}{2}\rho_a u^2$ and $\frac{1}{2}\varepsilon_0 E^2 = G_a\Omega^2$) imposes $\kappa\alpha = G_a$, yielding wave speed, impedance, and Poynting energy conservation:

$$c = \frac{1}{\sqrt{\varepsilon_0\mu_0}} = \sqrt{\frac{G_a}{2\rho_a}}, \qquad Z_0 = \sqrt{\frac{\mu_0}{\varepsilon_0}} = \frac{\rho_a c}{\alpha^2} \qquad (11\text{–}11\text{a})$$

$$\nabla\cdot(\mathbf{E}\times\mathbf{H}) + \frac{\partial}{\partial t}\left(\frac{1}{2}\varepsilon_0 E^2 + \frac{1}{2}\mu_0 H^2\right) = -\mathbf{J}\cdot\mathbf{E} \qquad (12)$$

---

## III. Extended Electrodynamics, Longitudinal S-Waves & Tesla Systems

> **Simulations:** [`longitudinal_S_wave_sim.py`](simulations/longitudinal_S_wave_sim.py) · [`tesla_ether_3d_sim.py`](simulations/tesla_ether_3d_sim.py) · [`tesla_ether_3d_live.html`](simulations/tesla_ether_3d_live.html) · [`tesla_longitudinal_race_webgl.html`](simulations/tesla_longitudinal_race_webgl.html) · [`tesla_wardenclyffe_webgl.html`](simulations/tesla_wardenclyffe_webgl.html) · [`tesla_valve_ether_webgl.html`](simulations/tesla_valve_ether_webgl.html)

### 3.1 Extended Maxwell–van Vlaenderen–Tesla Scalar Compression $S$
Breaking gauge redundancy via $\mathcal{L} = \frac{\varepsilon_0}{2}E^2 - \frac{1}{2\mu_0}B^2 - \frac{1}{2\mu_0}S^2 - \rho\Phi + \mathbf{J}\cdot\mathbf{A}$ promotes the longitudinal compression scalar $S$:

$$S \equiv \nabla\cdot\mathbf{A} + \frac{1}{c^2}\frac{\partial\Phi}{\partial t} \qquad (13)$$

$$\nabla\cdot\mathbf{E} + \frac{\partial S}{\partial t} = \frac{\rho}{\varepsilon_0}, \qquad \nabla\times\mathbf{B} - \frac{1}{c^2}\frac{\partial\mathbf{E}}{\partial t} - \nabla S = \mu_0\mathbf{J} \qquad (13\text{a})$$

When charge-current divergence vanishes ($\partial_t\rho + \nabla\cdot\mathbf{J} = 0$), standard Maxwell is recovered ($\max|S| = 7.282 \times 10^{-7}$ in `longitudinal_S_wave_sim.py`); otherwise $S$ propagates as a longitudinal scalar wave obeying the extended Poynting balance (verified to relative error `6.713e-08`):

$$\nabla^2 S - \frac{1}{c^2}\frac{\partial^2 S}{\partial t^2} = -\mu_0\left(\frac{\partial\rho}{\partial t} + \nabla\cdot\mathbf{J}\right) \qquad (16\text{–}17)$$

$$\nabla\cdot\mathbf{S}_{\text{total}} + \frac{\partial u_{\text{total}}}{\partial t} = -\mathbf{J}\cdot\mathbf{E} + c^2\rho S, \qquad \mathbf{S}_{\text{total}} = \frac{1}{\mu_0}(\mathbf{E}\times\mathbf{B} + S\mathbf{E}) \qquad (18\text{–}18\text{a})$$

### 3.2 Elastic Bulk-Compression Mode Speed ($c_S > c$) & Tesla Labs
- **Two-Speed Elastic Ether Race** (`tesla_longitudinal_race_webgl.html`): In an elastic medium with shear modulus $G_a$ and bulk modulus $K$, transverse shear vs. longitudinal compression propagate at:

$$c = \sqrt{\frac{G_a}{\rho_a}}, \qquad c_S = \sqrt{\frac{K + \frac{4}{3}G_a}{\rho_a}} = c\sqrt{\frac{K}{G_a} + \frac{4}{3}} > c$$

- **Wardenclyffe Earth–Ionosphere Spherical Resonator** (`tesla_wardenclyffe_webgl.html`): Spherical standing harmonics converge at the terrestrial antipode with Schumann eigenfrequencies scaling as:

$$f_\ell \approx 7.83\sqrt{\frac{\ell(\ell + 1)}{2}}\ \text{Hz}$$

- **Tesla Valvular Conduit Fluid Diode** (`tesla_valve_ether_webgl.html`): Asymmetric teardrop loop intersections divert reverse AC flow into head-on momentum-canceling vortices while passing ~94% of forward flow cleanly through the spine, creating multi-stage diodicity $Di = Q_{\text{fwd}}/Q_{\text{rev}} > 1$.

---

## IV. Closed-Loop Sagnac Stokes Theorem & Vortex-Atom Hydro-Optics

> **Simulations:** [`ether_vortex_atom_lab.html`](simulations/ether_vortex_atom_lab.html) · [`cosmic_pendulum_webgl.html`](simulations/cosmic_pendulum_webgl.html) · [`cube_sphere_wavefield_webgl.html`](simulations/cube_sphere_wavefield_webgl.html)

### 4.1 Closed-Loop Sagnac Phase Shift (First-Order $O(v/c)$)
For counter-propagating beams around a closed loop $\mathcal{C}$ bounding surface $\Sigma$ moving with $\mathbf{v}(\mathbf{r}) = \mathbf{v}_0 + \boldsymbol{\omega}\times\mathbf{r}$:

$$\Delta t = t_+ - t_- \approx \frac{2}{c^2}\oint_{\mathcal{C}}\mathbf{v}(\mathbf{r})\cdot d\mathbf{l} = \frac{2}{c^2}\iint_{\Sigma}(\nabla\times\mathbf{v})\cdot d\mathbf{\Sigma} = \frac{4\boldsymbol{\omega}\cdot\mathbf{A}}{c^2} \qquad (19\text{–}22)$$

Uniform translation $\mathbf{v}_0$ cancels identically around closed loops ($\nabla\times\mathbf{v}_0 = \mathbf{0}$), while rotation produces the Sagnac shift.

### 4.2 Vortex-Atom Circulation & Mirror-Balanced Wavefields
- **Kelvin/Helmholtz Vortex Rings** (`ether_vortex_atom_lab.html`): Superimposes Biot–Savart vortex-ring circulation ($\Gamma$) with Lagally radial sink inflow to trace localized fluid-atom stability and hydro-optical ray bending.
- **Harmonic Mirror & Sphere-Cube Standing Fields** (`cosmic_pendulum_webgl.html`, `cube_sphere_wavefield_webgl.html`): Explore zero-node equilibrium mirrors and bipolar spherical wave interference in flat Euclidean space.

---

## V. Fluid-Ether Gravity, Polarizable Index $n(r)=e^{2u}$, Black Holes & Galaxies

> **Simulations:** [`ether_ray_lagally_sim.py`](simulations/ether_ray_lagally_sim.py) · [`solar_strongfield_tests.py`](simulations/solar_strongfield_tests.py) · [`solar_system_ether_3d.py`](simulations/solar_system_ether_3d.py) · [`solar_system_ether_3d_live.html`](simulations/solar_system_ether_3d_live.html) · [`ether_blackhole_3d.py`](simulations/ether_blackhole_3d.py) · [`ether_blackhole_3d_live.html`](simulations/ether_blackhole_3d_live.html) · [`blackhole_ether_core_webgl.html`](simulations/blackhole_ether_core_webgl.html) · [`galaxy_ether_vortex_webgl.html`](simulations/galaxy_ether_vortex_webgl.html)

### 5.1 Newtonian Gravitation via Lagally Sink Thrust (Non-Circular Derivation)
Modeling each mass $M$ as a steady volumetric ether sink of flux $Q_M = \gamma_g M$ with $\gamma_g \equiv \sqrt{4\pi G/\rho_{a0}}$ gives potential inflow $\mathbf{v}_M(\mathbf{r})$ and Bernoulli pressure drop $P(r)$:

$$\mathbf{v}_M(\mathbf{r}) = -\frac{Q_M}{4\pi r^2}\hat{\mathbf{r}}, \qquad P(r) = P_0 - \frac{\rho_{a0}Q_M^2}{32\pi^2 r^4} \qquad (23\text{–}24)$$

Integrating pressure + momentum flux over a small control sphere $\partial V_\epsilon$ enclosing test sink $Q_m = \gamma_g m$ (**Lagally's Theorem**) recovers Newton's law without presupposing $\mathbf{g}(r)$:

$$\mathbf{F}_g = -\oint_{\partial V_\epsilon} P\,\hat{\mathbf{n}}\,dS - \oint_{\partial V_\epsilon} \rho_{a0}\mathbf{v}(\mathbf{v}\cdot\hat{\mathbf{n}})\,dS = \rho_{a0}Q_m\mathbf{v}_M(\mathbf{r}) = -\frac{GMm}{r^2}\hat{\mathbf{r}} \qquad (25\text{–}26)$$

### 5.2 Optical Refractive Index & Eikonal Light Bending
For local wave speed $c(r) = \sqrt{G_a(r)/(2\rho_a(r))}$ and dimensionless potential $u(r) \equiv \frac{GM}{rc^2} \ll 1$:

$$n(r) \equiv \frac{c}{c(r)} \approx 1 + \frac{2GM}{rc^2} \qquad (27\text{–}30)$$

The short-wavelength Eikonal equation yields the ray ODE and exact first-order deflection:

$$\frac{d}{dl}\left(n(\mathbf{r})\frac{d\mathbf{r}}{dl}\right) = \nabla n(\mathbf{r}) \implies |\Delta\varphi| = \frac{4GM}{bc^2} \qquad (31\text{–}37)$$

### 5.3 Unified Polarizable-Vacuum Lagrangian ($n(r) = e^{2u}$) & Solar System Benchmarks
With symmetric dielectric/magnetic polarization $\varepsilon_r(r) = \mu_r(r) = K(r) = e^{2u}$, a single flat-space Lagrangian governs both matter and light:

$$L = -m_\infty c^2 \sqrt{e^{-2u} - e^{2u}\frac{v^2}{c^2}}, \qquad n(r) = e^{2u}, \qquad c(r) = c\,e^{-2u} \qquad (38)$$

Numerical verification in [`solar_strongfield_tests.py`](simulations/solar_strongfield_tests.py) matches all 4 classical tests ($\beta_{\text{PPN}} = \gamma_{\text{PPN}} = 1$ at 1PN):

| Solar System Benchmark | Flat-Space Polarizable Ether ($n=e^{2u}$) | Status |
| :--- | :---: | :---: |
| Mercury perihelion precession | **`42.9807 ''/century`** | Verified |
| Solar limb light deflection | **`1.751192 ''`** | Verified |
| Cassini two-way Shapiro delay ($b = 1.6\,R_\odot$) | **`262.4365 µs`** | Verified |
| Solar surface gravitational redshift | **`-2.1225 × 10⁻⁶`** | Verified |

### 5.4 Fluid-Ether Black Hole Horizon, Superfluid Core & Galaxy Rotation
- **Wave Hamiltonian in Draining Ether** (`ether_blackhole_3d.py`): Light rays obey $\omega(\mathbf{r},\mathbf{k}) = c|\mathbf{k}| + \mathbf{v}_{\text{ether}}(\mathbf{r})\cdot\mathbf{k} = \text{const}$, forming an acoustic/optical horizon at $|v_r| = c$.
- **Repulsive Superfluid Core** (`blackhole_ether_core_webgl.html`): High-density superfluid stiffness creates an inward pressure barrier $P_{\text{rep}} \propto e^{-(r/r_{\text{core}})^2}$ that halts collapse cleanly at finite $r_{\text{core}} > 0$, bouncing probe waves back and launching helical polar jets without a classical $r=0$ singularity.
- **Galactic Flat Rotation Without Dark Matter** (`galaxy_ether_vortex_webgl.html`): Superfluid ether phonon/vortex tension interpolates visible baryonic acceleration $a_N(r) = GM_{\text{bar}}(r)/r^2$ above a critical ether acceleration $a_0$:

$$a_{\text{eff}}(r) = \frac{1}{2}a_N + \sqrt{\frac{1}{4}a_N^2 + a_N a_0}, \qquad v_{\text{circ}}(r) = \sqrt{r\,a_{\text{eff}}(r)} \xrightarrow{r \gg R_{\text{bulge}}} (GM a_0)^{1/4} = \text{const}$$

---

## VI. Rank-2 Elastic Shear Waves ($h_{ij}^{\text{TT}}$) & EHT Black-Hole Shadow Tests

> **Simulation:** [`tensor_gw_eht_sim.py`](simulations/tensor_gw_eht_sim.py)

Pure scalar fields ($h_{xx} = h_{yy}$) yield zero differential arm response in L-shaped interferometers like LIGO and fail binary-pulsar quadrupole power. Upgrading gravitational strain to a **transverse-traceless elastic shear tensor** ($\partial_i h_{ij}^{\text{TT}} = 0,\ \delta^{ij}h_{ij}^{\text{TT}} = 0$) yields:

$$\left(\nabla^2 - \frac{1}{c^2}\frac{\partial^2}{\partial t^2}\right) h_{ij}^{\text{TT}} = -\frac{16\pi G}{c^4} T_{ij}^{\text{TT}}, \qquad n_{ij} = \delta_{ij} + \frac{1}{2}h_{ij}^{\text{TT}} \qquad (39\text{–}41)$$

producing two independent shear polarizations $(h_+, h_\times)$, LIGO differential optical signal $\frac{\Delta L_x - \Delta L_y}{L_0} = h_+(t)$, and exact quadrupole luminosity:

$$L_{\text{GW}} = \frac{G}{5c^5}\left\langle \dddot{Q}_{ij}\dddot{Q}_{ij}\right\rangle \qquad (42)$$

Comparing strong-field critical photon impact parameters $b_{\text{crit}}$ against Event Horizon Telescope bounds ($|\delta| \lesssim 10\%$ relative to $3\sqrt{3}\,r_g \approx 5.1962\,r_g$):

| Model / Refractive Law | $b_{\text{crit}} / r_g$ | Deviation $\delta$ vs. GR | EHT Verdict |
| :--- | :---: | :---: | :--- |
| Legacy scalar $n(r) = (1 - r_g/r)^{-2}$ (Eq. 30) | `6.7500` | `+29.90%` | Falsified by EHT |
| Exponential polarizable scalar $n(r) = e^{2r_g/r}$ (Eq. 38) | `5.4366` ($2e$) | `+4.63%` | Within $\pm 10\%$ EHT bound |
| Self-coupled Spin-2 elastic tensor (Eq. 43) | `5.1962` ($3\sqrt{3}$) | `0.00%` | Exact Schwarzschild match |

---

## VII. Vacuum Mode Cutoff (Casimir) & Longitudinal-to-Transverse Conversion (Sonoluminescence)

> **Simulations:** [`casimir_ether_webgl.html`](simulations/casimir_ether_webgl.html) · [`sonoluminescence_star_webgl.html`](simulations/sonoluminescence_star_webgl.html)

### 7.1 Casimir Vacuum Ether Radiation Pressure
Two parallel conducting mirrors separated by $d$ permit only discrete half-wavelength cavity modes $\lambda_n = 2d/n$, suppressing internal zero-point ether pressure relative to the external continuum:

$$P_C(d) = -\frac{\pi^2 \hbar c}{240\,d^4} \approx -\frac{1.3001 \times 10^{-27}}{d^4}\ \text{Pa}$$

### 7.2 Sonoluminescence via Rayleigh–Plesset Collapse & Dynamic-Casimir Ether Conversion
Driven by a standing ultrasonic longitudinal wave $P_{\text{drive}}(\tau) = P_\infty - P_a\sin\tau$, normalized bubble radius $x = R/R_0$ obeys the dimensionless Rayleigh–Plesset ODE with van der Waals hard-core fraction $x_{\text{hc}} = 0.12$:

$$x\ddot{x} + \frac{3}{2}\dot{x}^2 = k_{P_0}\left[P_{\text{gas}}(x) - P_{\text{drive}}(\tau)\right] - \frac{k_{P_0}\sigma_0}{x} - \frac{\mu_0\dot{x}}{x}$$

When $P_a \ge 1.15\ \text{atm}$, slow expansion reverses into supersonic collapse to $x_{\min} \approx 0.16$ ($T_{\text{core}} \sim 15{,}000\text{–}24{,}000\ \text{K}$). Picosecond braking of the steep dielectric boundary (water $n = 1.33$ vs. gas core) abruptly shifts local ether polarization $n_{\text{ether}}$, converting convergent **longitudinal acoustic compression** into **orthogonal transverse $\mathbf{E}\times\mathbf{B}$ blue-violet radiation flashes** and outward shockwaves.
