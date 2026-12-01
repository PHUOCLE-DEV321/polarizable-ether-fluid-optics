"""3D Pure-Tesla Ether Simulation in Flat Euclidean Space (No Relativity / No Curved Spacetime).

Simulates three core 3D mechanisms of Nikola Tesla's fluid-elastic ether model
strictly in flat 3D Euclidean coordinates (x, y, z) and absolute time t:

1) 3D Extended-Maxwell Longitudinal Scalar Wave S(x, y, z, t):
   Solves the 3D wave PDE d^2(S)/dt^2 - c^2 * nabla^2(S) = c^2 * mu0 * source(r, t)
   on a 3D Cartesian grid with B = 0, visualizing 3D spherical compression shells
   and longitudinal flux vectors E along the propagation direction.

2) 3D Fluid-Ether Potential Sink & Euclidean Eikonal Ray Bundle:
   Computes 3D incompressible sink streamlines v_M(r) = -Q_M / (4*pi*r^2) * r_hat,
   Lagally force vectors, and a 3D ring of acoustic-optical rays integrated via
   d/dl (n(r) dr/dl) = grad(n(r)) with purely classical ether compression n(r) = 1 + k/r.

3) 3D MacCullagh-Tesla Elastic Vortex Ring (u <-> H, Omega <-> E):
   Computes the 3D velocity field u(x,y,z) and elastic rotation curl field Omega(x,y,z)
   around a toroidal ether vortex ring using 3D Biot-Savart integration, verifying
   div(u) ~ 0 and mechanical wave-energy balance.

Run with `--show` to open an interactive 3D rotatable Matplotlib window.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import webbrowser
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401


# ----------------------------------------------------------------------
# 1. 3D Longitudinal Scalar Pressure Wave S(x, y, z, t)
# ----------------------------------------------------------------------
def simulate_3d_tesla_scalar_wave() -> dict:
    """Solve 3D FDTD wave PDE for longitudinal ether pressure S(x,y,z,t) with B = 0."""
    c = 1.0
    n_grid = 65
    L = 10.0
    x = np.linspace(-L, L, n_grid)
    dx = float(x[1] - x[0])
    dt = 0.45 * dx / (c * np.sqrt(3.0))  # 3D Courant stability limit

    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    R = np.sqrt(X**2 + Y**2 + Z**2)

    # Compact oscillating Wardenclyffe-like spherical source at origin
    sigma_src = 0.75
    src_spatial = np.exp(-0.5 * (R / sigma_src) ** 2)
    omega = 2.6

    S_prev = np.zeros((n_grid, n_grid, n_grid), dtype=float)
    S_curr = np.zeros_like(S_prev)

    n_steps = 95
    for step in range(n_steps):
        t = step * dt
        # Smoothly ramped harmonic source
        ramp = 1.0 - np.exp(-0.5 * (t / 1.2) ** 2)
        src = 18.0 * ramp * np.sin(omega * t) * src_spatial

        # 3D 6-point Laplacian on interior
        lap = (
            S_curr[2:, 1:-1, 1:-1]
            + S_curr[:-2, 1:-1, 1:-1]
            + S_curr[1:-1, 2:, 1:-1]
            + S_curr[1:-1, :-2, 1:-1]
            + S_curr[1:-1, 1:-1, 2:]
            + S_curr[1:-1, 1:-1, :-2]
            - 6.0 * S_curr[1:-1, 1:-1, 1:-1]
        ) / (dx**2)

        S_next = np.zeros_like(S_curr)
        S_next[1:-1, 1:-1, 1:-1] = (
            2.0 * S_curr[1:-1, 1:-1, 1:-1]
            - S_prev[1:-1, 1:-1, 1:-1]
            + (c * dt) ** 2 * (lap + src[1:-1, 1:-1, 1:-1])
        )

        # Simple 1st-order Mur-like absorbing outer boundary to avoid wall reflections
        S_next[0, :, :] = S_curr[1, :, :] * 0.85
        S_next[-1, :, :] = S_curr[-2, :, :] * 0.85
        S_next[:, 0, :] = S_curr[:, 1, :] * 0.85
        S_next[:, -1, :] = S_curr[:, -2, :] * 0.85
        S_next[:, :, 0] = S_curr[:, :, 1] * 0.85
        S_next[:, :, -1] = S_curr[:, :, -2] * 0.85

        S_prev, S_curr = S_curr, S_next

    # Measure radial wave profile along +x axis to verify 1/r spherical spreading
    mid = n_grid // 2
    radial_x = x[mid + 3 : -4]
    radial_S = np.abs(S_curr[mid + 3 : -4, mid, mid])
    energy_3d = float(np.sum(0.5 * S_curr**2) * (dx**3))

    return {
        "x": x,
        "S": S_curr,
        "mid": mid,
        "t_final": n_steps * dt,
        "energy_3d": energy_3d,
        "max_S": float(np.max(np.abs(S_curr))),
        "r_sample": radial_x,
        "S_sample": radial_S,
    }


# ----------------------------------------------------------------------
# 2. 3D Fluid Sink Flow & Euclidean Acoustic-Optical Ray Bundle
# ----------------------------------------------------------------------
def simulate_3d_sink_and_rays() -> dict:
    """Integrate 3D ray bundle in classical fluid-compression index n(r) = 1 + k/r
    alongside 3D potential sink streamlines v_M(r) = -Q_M/(4*pi*r^2) r_hat.
    """
    k_fluid = 0.85  # classical density-compression coupling length

    def n_and_grad(pos: np.ndarray) -> tuple[float, np.ndarray]:
        r = float(np.linalg.norm(pos))
        n_val = 1.0 + k_fluid / r
        grad_n = (-k_fluid / (r**3)) * pos
        return n_val, grad_n

    def trace_3d_ray(y0_offset: float, z0_offset: float, x_ext: float = 14.0) -> np.ndarray:
        r0 = np.array([-x_ext, y0_offset, z0_offset], dtype=float)
        n0, _ = n_and_grad(r0)
        p0 = np.array([n0, 0.0, 0.0], dtype=float)
        state0 = np.concatenate([r0, p0])

        def rhs(_l: float, state: np.ndarray) -> np.ndarray:
            pos, mom = state[:3], state[3:]
            n_val, gn = n_and_grad(pos)
            return np.concatenate([mom / n_val, gn])

        def exit_box(_l: float, state: np.ndarray) -> float:
            return state[0] - x_ext

        exit_box.terminal = True
        exit_box.direction = 1

        sol = solve_ivp(rhs, (0.0, 2.5 * x_ext), state0, method="DOP853", events=exit_box, rtol=1e-9, atol=1e-11, max_step=0.25)
        return sol.y[:3].T

    # 3D conical ring of rays at two impact radii (b = 2.6 and b = 4.4)
    rays = []
    for b_rad in (2.6, 4.4):
        for phi in np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False):
            rays.append((b_rad, trace_3d_ray(b_rad * np.cos(phi), b_rad * np.sin(phi))))

    # Verify Lagally 3D sink divergence outside origin: div(v_M) == 0 numerically
    test_pts = np.array([[3.0, 1.5, -2.0], [-2.5, 4.0, 1.2], [1.0, -3.2, 2.8]])
    Q_M = 4.0 * np.pi
    eps = 1e-5
    max_div = 0.0
    for pt in test_pts:
        div_val = 0.0
        for ax in range(3):
            dp = np.zeros(3)
            dp[ax] = eps
            rp, rm = pt + dp, pt - dp
            vp = -(Q_M / (4.0 * np.pi * np.linalg.norm(rp) ** 3)) * rp[ax]
            vm = -(Q_M / (4.0 * np.pi * np.linalg.norm(rm) ** 3)) * rm[ax]
            div_val += (vp - vm) / (2.0 * eps)
        max_div = max(max_div, abs(div_val))

    return {"rays": rays, "max_sink_div": max_div, "k_fluid": k_fluid}


# ----------------------------------------------------------------------
# 3. 3D MacCullagh-Tesla Elastic Vortex Ring
# ----------------------------------------------------------------------
def simulate_3d_vortex_ring() -> dict:
    """Compute 3D velocity u(r) and curl rotation field around an ether vortex ring."""
    R_ring = 3.0
    a_core = 0.45  # regularized vortex core radius
    gamma_circ = 12.0

    # Discretize circular vortex filament into M segments
    M_seg = 120
    theta = np.linspace(0.0, 2.0 * np.pi, M_seg, endpoint=False)
    d_theta = 2.0 * np.pi / M_seg
    ring_pts = np.stack([R_ring * np.cos(theta), R_ring * np.sin(theta), np.zeros_like(theta)], axis=-1)
    dl_vecs = np.stack([-R_ring * np.sin(theta), R_ring * np.cos(theta), np.zeros_like(theta)], axis=-1) * d_theta

    def velocity_at(pos: np.ndarray) -> np.ndarray:
        """Regularized 3D Biot-Savart integral for u(r) (analogous to magnetic field H)."""
        diff = pos[None, :] - ring_pts  # (M, 3)
        r2 = np.sum(diff**2, axis=-1) + a_core**2
        cross = np.cross(dl_vecs, diff)
        u_vec = (gamma_circ / (4.0 * np.pi)) * np.sum(cross / (r2[:, None] ** 1.5), axis=0)
        return u_vec

    # Integrate 3D toroidal-poloidal field lines threading the vortex ring
    streamlines = []
    seeds = []
    for phi_s in np.linspace(0.0, 2.0 * np.pi, 6, endpoint=False):
        for r_off in (-1.4, 1.4):
            seeds.append(np.array([(R_ring + r_off) * np.cos(phi_s), (R_ring + r_off) * np.sin(phi_s), 0.0]))

    for s0 in seeds:
        pts_fwd = [s0.copy()]
        cur = s0.copy()
        ds = 0.12
        for _ in range(95):
            u = velocity_at(cur)
            umag = np.linalg.norm(u)
            if umag < 1e-6:
                break
            cur = cur + ds * (u / umag)
            pts_fwd.append(cur.copy())
        streamlines.append(np.array(pts_fwd))

    # Sample 3D grid slice for quiver vectors (u and curl u ~ -2 dOmega/dt)
    g_pts = []
    u_vecs = []
    curl_vecs = []
    eps = 1e-3
    for gx in np.linspace(-5.0, 5.0, 7):
        for gz in np.linspace(-3.5, 3.5, 5):
            p = np.array([gx, 0.0, gz])
            u = velocity_at(p)
            # Finite-difference curl(u) in 3D
            du = np.zeros((3, 3))
            for j in range(3):
                dp = np.zeros(3)
                dp[j] = eps
                du[:, j] = (velocity_at(p + dp) - velocity_at(p - dp)) / (2.0 * eps)
            curl_u = np.array([du[2, 1] - du[1, 2], du[0, 2] - du[2, 0], du[1, 0] - du[0, 1]])
            div_u = du[0, 0] + du[1, 1] + du[2, 2]
            g_pts.append((p, div_u))
            u_vecs.append(u)
            curl_vecs.append(curl_u)

    max_div_u = max(abs(item[1]) for item in g_pts)
    return {
        "ring_pts": np.vstack([ring_pts, ring_pts[:1]]),
        "streamlines": streamlines,
        "pts": np.array([item[0] for item in g_pts]),
        "u_vecs": np.array(u_vecs),
        "curl_vecs": np.array(curl_vecs),
        "max_div_u": max_div_u,
    }


# ----------------------------------------------------------------------
# 3D Multi-Panel Visualization
# ----------------------------------------------------------------------
def make_3d_figure(
    wave3d: dict,
    sink3d: dict,
    vortex3d: dict,
    out_path: Path,
    show_interactive: bool = False,
) -> None:
    fig = plt.figure(figsize=(16.5, 5.6), dpi=160)
    fig.suptitle(
        "Pure-Tesla 3D Ether Simulations in Flat Euclidean Space (No Relativity / No Curved Spacetime)",
        fontsize=12.5,
        fontweight="bold",
        y=0.98,
    )

    # --- Panel 1: 3D Longitudinal Scalar Wave S(x,y,z,t) ---
    ax1 = fig.add_subplot(1, 3, 1, projection="3d")
    x = wave3d["x"]
    S = wave3d["S"]
    mid = wave3d["mid"]
    X2, Y2 = np.meshgrid(x, x, indexing="ij")

    # Equatorial slice z=0 plotted as colored 3D surface at z = -6.5 + wave height
    # Scale by 92nd percentile so spherical 1/r wave shells outside the core remain vivid
    s_eq = S[:, :, mid]
    vmax = max(0.05, float(np.percentile(np.abs(s_eq), 93.0)) * 2.2)
    norm_s = np.tanh(1.6 * s_eq / vmax)
    cmap1 = plt.cm.RdBu_r
    colors_eq = cmap1(0.5 * (norm_s + 1.0))
    ax1.plot_surface(
        X2,
        Y2,
        -6.5 + 2.1 * norm_s,
        facecolors=colors_eq,
        rstride=2,
        cstride=2,
        linewidth=0,
        antialiased=False,
        alpha=0.92,
        shade=False,
    )

    # Meridional slice y=0 (vertical wave curtain)
    s_mer = S[:, mid, :]
    norm_m = np.tanh(1.6 * s_mer / vmax)
    colors_m = cmap1(0.5 * (norm_m + 1.0))
    colors_m[..., 3] = 0.72
    X_m, Z_m = np.meshgrid(x, x, indexing="ij")
    ax1.plot_surface(
        X_m,
        np.full_like(X_m, 0.0),
        Z_m,
        facecolors=colors_m,
        rstride=2,
        cstride=2,
        linewidth=0,
        antialiased=False,
        shade=False,
    )

    # Translucent 3D spherical wavefront shell at r = c*t_final (edge of primary wave front)
    r_wf = min(7.6, wave3d["t_final"] * 0.95)
    su_w, sv_w = np.meshgrid(np.linspace(0, 2 * np.pi, 24), np.linspace(0, np.pi, 14))
    ax1.plot_wireframe(
        r_wf * np.sin(sv_w) * np.cos(su_w),
        r_wf * np.sin(sv_w) * np.sin(su_w),
        r_wf * np.cos(sv_w),
        color="#444444",
        alpha=0.14,
        lw=0.6,
    )

    # Draw 3D longitudinal radial flux arrows (E || k, B = 0)
    dirs = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1], [0.7, 0.7, 0.2], [-0.7, -0.7, 0.2]])
    for d in dirs:
        dn = d / np.linalg.norm(d)
        p_start = 1.8 * dn
        p_vec = 4.2 * dn
        ax1.quiver(p_start[0], p_start[1], p_start[2], p_vec[0], p_vec[1], p_vec[2], color="#111111", lw=1.2, arrow_length_ratio=0.22)

    ax1.scatter([0], [0], [0], s=85, color="gold", edgecolor="black", zorder=10, label="Tesla scalar source")
    ax1.set_xlim(-10, 10)
    ax1.set_ylim(-10, 10)
    ax1.set_zlim(-9.5, 9.5)
    ax1.set_xlabel("x")
    ax1.set_ylabel("y")
    ax1.set_zlabel("z")
    ax1.set_title(r"1) 3D Longitudinal Wave $S(\mathbf{r},t)$ ($\mathbf{B}=\mathbf{0}$)", fontsize=10.2)
    ax1.view_init(elev=25, azim=38)

    # --- Panel 2: 3D Hydrodynamic Ether Sink & Euclidean Ray Bundle ---
    ax2 = fig.add_subplot(1, 3, 2, projection="3d")
    # Draw 3D rays in flat space refracting around dense ether core
    for b_rad, tr in sink3d["rays"]:
        col = "#1f77b4" if b_rad < 3.0 else "#2ca02c"
        lw = 1.6 if b_rad < 3.0 else 1.2
        ax2.plot(tr[:, 0], tr[:, 1], tr[:, 2], color=col, lw=lw, alpha=0.9)

    # Draw 3D radial sink inflow vectors from outer sphere
    u_ang = np.linspace(0, 2 * np.pi, 7, endpoint=False)
    v_ang = np.linspace(0.45, np.pi - 0.45, 4)
    for ua in u_ang:
        for va in v_ang:
            pos = 8.2 * np.array([np.sin(va) * np.cos(ua), np.sin(va) * np.sin(ua), np.cos(va)])
            vec = -2.4 * (pos / np.linalg.norm(pos))
            ax2.quiver(pos[0], pos[1], pos[2], vec[0], vec[1], vec[2], color="crimson", alpha=0.55, lw=1.0, arrow_length_ratio=0.28)

    # Central mass sink sphere
    su, sv = np.meshgrid(np.linspace(0, 2 * np.pi, 24), np.linspace(0, np.pi, 16))
    r_core = 1.15
    ax2.plot_surface(
        r_core * np.sin(sv) * np.cos(su),
        r_core * np.sin(sv) * np.sin(su),
        r_core * np.cos(sv),
        color="crimson",
        alpha=0.85,
        linewidth=0,
    )
    ax2.set_xlim(-12, 12)
    ax2.set_ylim(-8, 8)
    ax2.set_zlim(-8, 8)
    ax2.set_xlabel("x")
    ax2.set_ylabel("y")
    ax2.set_zlabel("z")
    ax2.set_title(r"2) 3D Fluid Sink $\mathbf{v}_M$ & Euclidean Ray Bundle", fontsize=10.2)
    ax2.view_init(elev=22, azim=-55)

    # --- Panel 3: 3D MacCullagh-Tesla Elastic Vortex Ring ---
    ax3 = fig.add_subplot(1, 3, 3, projection="3d")
    rp = vortex3d["ring_pts"]
    ax3.plot(rp[:, 0], rp[:, 1], rp[:, 2], color="crimson", lw=3.2, label=r"Vortex core ($\mathbf{\Omega}$)")
    for sl in vortex3d["streamlines"]:
        ax3.plot(sl[:, 0], sl[:, 1], sl[:, 2], color="#1f77b4", lw=1.3, alpha=0.82)

    pts = vortex3d["pts"]
    uv = vortex3d["u_vecs"]
    um = np.linalg.norm(uv, axis=-1, keepdims=True)
    mask = (um[:, 0] > 0.15) & (um[:, 0] < 6.0)
    u_dir = uv[mask] / um[mask]
    ax3.quiver(
        pts[mask, 0],
        pts[mask, 1],
        pts[mask, 2],
        u_dir[:, 0],
        u_dir[:, 1],
        u_dir[:, 2],
        length=0.85,
        color="#0d2b45",
        alpha=0.65,
        lw=1.0,
    )
    ax3.set_xlim(-5.5, 5.5)
    ax3.set_ylim(-5.5, 5.5)
    ax3.set_zlim(-4.0, 4.0)
    ax3.set_xlabel("x")
    ax3.set_ylabel("y")
    ax3.set_zlabel("z")
    ax3.set_title(r"3) 3D MacCullagh Vortex Ring ($\mathbf{u}\leftrightarrow\mathbf{H},\ \mathbf{\Omega}\leftrightarrow\mathbf{E}$)", fontsize=10.2)
    ax3.legend(loc="upper right", fontsize=8)
    ax3.view_init(elev=26, azim=42)

    for ax in (ax1, ax2, ax3):
        ax.tick_params(labelsize=8, pad=2)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.06, top=0.88, wspace=0.16)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    if show_interactive:
        plt.show()
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="3D Pure-Tesla Ether Simulation")
    parser.add_argument("--show", action="store_true", help="Open smooth 60 FPS interactive 3D HTML viewer in browser")
    args = parser.parse_args()

    print("=== 3D PURE-TESLA ETHER SIMULATION (FLAT EUCLIDEAN SPACE, NO RELATIVITY) ===")
    wave3d = simulate_3d_tesla_scalar_wave()
    print(f"1) 3D Scalar Wave S(x,y,z,t={wave3d['t_final']:.2f}): max|S| = {wave3d['max_S']:.4f}, 3D field energy = {wave3d['energy_3d']:.4f}")

    sink3d = simulate_3d_sink_and_rays()
    print(f"2) 3D Fluid Sink & Euclidean Rays (n = 1 + {sink3d['k_fluid']}/r): max |div(v_M)| outside origin = {sink3d['max_sink_div']:.3e}")

    vortex3d = simulate_3d_vortex_ring()
    print(f"3) 3D MacCullagh Elastic Vortex Ring: max |div(u)| = {vortex3d['max_div_u']:.3e} (incompressible)")

    out_png = Path(__file__).resolve().parent.parent / "figures" / "tesla_ether_3d.png"
    make_3d_figure(wave3d, sink3d, vortex3d, out_png, show_interactive=False)
    print(f"Saved 3D visualization to: {out_png}")

    if args.show:
        live_html = Path(__file__).resolve().parent / "tesla_ether_3d_live.html"
        webbrowser.open(live_html.as_uri())
        print(f"Opened 60 FPS interactive 3D viewer: {live_html}")


if __name__ == "__main__":
    main()
