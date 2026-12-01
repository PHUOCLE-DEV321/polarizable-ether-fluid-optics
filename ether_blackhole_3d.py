"""3D Fluid-Ether Black Hole Simulation (Acoustic/Optical Sink-Vortex Horizon).

Models a black hole strictly in flat 3D Euclidean space (x, y, z) and absolute
time t as a supercritical draining-vortex sink in the fluid ether (Unruh-style
acoustic/waterfall ether model — NO curved spacetime, NO Einstein equations):

    v_ether(r) = -c * sqrt(r_h / r) * r_hat + (J_vortex / rho_cyl^2) * (-y, x, 0)

Wavepackets propagating at local speed c relative to the moving ether obey the
exact classical fluid-wave Hamiltonian:
    omega(r, k) = c * |k| + v_ether(r) . k = const
    dr/dt =  c * k/|k| + v_ether(r)
    dk/dt = -grad(v_ether(r) . k)

When |v_r(r)| >= c (for r <= r_h), even outward-aimed waves are swept inward,
forming a classical ether horizon at r = r_h without curved spacetime.

Outputs `figures/ether_blackhole_3d.png` and launches `ether_blackhole_3d_live.html`
(60 FPS interactive 3D) with `--show`.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import webbrowser
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401


C_SPEED = 1.0
R_HORIZON = 1.0  # r_h where radial ether inflow equals c


def ether_velocity(pos: np.ndarray, spin_j: float = 0.45) -> np.ndarray:
    """Draining vortex sink flow v(r) in flat 3D space (regularized smoothly inside r < 0.25)."""
    r = float(np.linalg.norm(pos))
    r_reg = max(r, 0.25)
    # Radial waterfall sink: v_r = -c * sqrt(r_h / r)
    v_rad = -C_SPEED * np.sqrt(R_HORIZON / r_reg) * (pos / r_reg)

    # Azimuthal vortex swirl around z-axis (draining bathtub vortex)
    rho2 = pos[0] ** 2 + pos[1] ** 2 + 0.35**2
    v_swirl = spin_j * np.array([-pos[1] / rho2, pos[0] / rho2, 0.0], dtype=float)
    return v_rad + v_swirl


def grad_v_dot_k(pos: np.ndarray, k_vec: np.ndarray, spin_j: float = 0.45) -> np.ndarray:
    """Numerical gradient grad(v_ether(r) . k) via 4th-order-like central differences."""
    eps = 1e-5
    grad = np.zeros(3, dtype=float)
    for ax in range(3):
        dp = np.zeros(3, dtype=float)
        dp[ax] = eps
        vp = float(np.dot(ether_velocity(pos + dp, spin_j), k_vec))
        vm = float(np.dot(ether_velocity(pos - dp, spin_j), k_vec))
        grad[ax] = (vp - vm) / (2.0 * eps)
    return grad


def trace_ether_bh_ray(
    y0: float,
    z0: float,
    spin_j: float = 0.45,
    x_ext: float = 12.0,
) -> dict:
    """Integrate classical acoustic-ether wave equations dr/dt and dk/dt."""
    r0 = np.array([-x_ext, y0, z0], dtype=float)
    # Initial wavevector k along +x with omega = 1.0: c|k| + vx*kx = 1
    v0 = ether_velocity(r0, spin_j)
    kx0 = 1.0 / (C_SPEED + v0[0])
    k0 = np.array([kx0, 0.0, 0.0], dtype=float)
    omega0 = C_SPEED * float(np.linalg.norm(k0)) + float(np.dot(v0, k0))

    def rhs(_t: float, state: np.ndarray) -> np.ndarray:
        pos, kv = state[:3], state[3:]
        v = ether_velocity(pos, spin_j)
        kmag = float(np.linalg.norm(kv))
        dr_dt = C_SPEED * (kv / kmag) + v
        dk_dt = -grad_v_dot_k(pos, kv, spin_j)
        return np.concatenate([dr_dt, dk_dt])

    def capture_event(_t: float, state: np.ndarray) -> float:
        return float(np.linalg.norm(state[:3])) - 0.55 * R_HORIZON

    capture_event.terminal = True
    capture_event.direction = -1

    def escape_event(_t: float, state: np.ndarray) -> float:
        return float(np.linalg.norm(state[:3])) - (x_ext + 1.5)

    escape_event.terminal = True
    escape_event.direction = 1

    sol = solve_ivp(
        rhs,
        (0.0, 45.0),
        np.concatenate([r0, k0]),
        method="DOP853",
        events=[capture_event, escape_event],
        rtol=1e-9,
        atol=1e-11,
        max_step=0.18,
    )
    traj = sol.y[:3].T
    k_hist = sol.y[3:].T
    captured = len(sol.t_events[0]) > 0

    # Check exact frequency invariance omega = c|k| + v.k == const
    max_omega_err = 0.0
    for p, kv in zip(traj[::3], k_hist[::3]):
        om = C_SPEED * float(np.linalg.norm(kv)) + float(np.dot(ether_velocity(p, spin_j), kv))
        max_omega_err = max(max_omega_err, abs(om - omega0) / omega0)

    return {
        "y0": y0,
        "z0": z0,
        "traj": traj,
        "captured": captured,
        "max_omega_err": max_omega_err,
    }


def make_bh_figure(
    rays_3d: list[dict],
    rays_eq: list[dict],
    spin_j: float,
    out_path: Path,
) -> None:
    fig = plt.figure(figsize=(14.4, 6.0), dpi=160)
    fig.suptitle(
        "Fluid-Ether Black Hole Simulation (Acoustic Sink + Vortex Horizon in Flat 3D Euclidean Space)",
        fontsize=12.0,
        fontweight="bold",
        y=0.98,
    )

    # --- Left Panel: 3D Ether Black Hole, Vortex Swirl & 3D Lensed/Captured Rays ---
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")

    # Black horizon sphere r = r_h (where radial inflow v_r = c)
    u, v = np.meshgrid(np.linspace(0, 2 * np.pi, 32), np.linspace(0, np.pi, 20))
    ax1.plot_surface(
        R_HORIZON * np.sin(v) * np.cos(u),
        R_HORIZON * np.sin(v) * np.sin(u),
        R_HORIZON * np.cos(v),
        color="#09090b",
        alpha=0.96,
        linewidth=0,
        zorder=8,
    )

    # Subtle outer wireframe showing |v_r| = 0.5 c boundary (r = 4 r_h)
    ax1.plot_wireframe(
        2.0 * R_HORIZON * np.sin(v[::2, ::2]) * np.cos(u[::2, ::2]),
        2.0 * R_HORIZON * np.sin(v[::2, ::2]) * np.sin(u[::2, ::2]),
        2.0 * R_HORIZON * np.cos(v[::2, ::2]),
        color="crimson",
        alpha=0.14,
        lw=0.6,
    )

    # Swirling ether accretion/vortex spirals on z = 0
    for phi0 in np.linspace(0, 2 * np.pi, 6, endpoint=False):
        r_sp = np.linspace(5.5, 1.02, 80)
        th_sp = phi0 + 2.2 * np.log(5.5 / r_sp)
        ax1.plot(r_sp * np.cos(th_sp), r_sp * np.sin(th_sp), np.zeros_like(r_sp), color="#fb923c", alpha=0.38, lw=1.0)

    for res in rays_3d:
        tr = res["traj"]
        col = "crimson" if res["captured"] else "#38bdf8"
        ls = "--" if res["captured"] else "-"
        ax1.plot(tr[:, 0], tr[:, 1], tr[:, 2], color=col, ls=ls, lw=1.5, alpha=0.92)

    ax1.set_xlim(-9, 9)
    ax1.set_ylim(-9, 9)
    ax1.set_zlim(-6, 6)
    ax1.set_xlabel("x / r_h")
    ax1.set_ylabel("y / r_h")
    ax1.set_zlabel("z / r_h")
    ax1.set_title("3D Wave Capture & Lensing around Sonic Horizon ($r_h$)", fontsize=10.3)
    ax1.view_init(elev=25, azim=-52)

    # --- Right Panel: Equatorial Plane (z = 0) Frame-Dragging Asymmetry & Inflow Profile ---
    ax2 = fig.add_subplot(1, 2, 2)
    for res in rays_eq:
        tr = res["traj"]
        col = "crimson" if res["captured"] else "#1f77b4"
        ls = "--" if res["captured"] else "-"
        lbl = None
        if not res["captured"] and abs(res["y0"] + 4.0) < 0.05:
            lbl = "Escaping lensed rays (prograde/retrograde asymmetry)"
        elif res["captured"] and abs(res["y0"] - 1.5) < 0.05:
            lbl = "Captured rays ($r$ swept inside $r_h$)"
        ax2.plot(tr[:, 0], tr[:, 1], color=col, ls=ls, lw=1.6, label=lbl)

    # Draw horizon circle and inflow speed contour
    horizon_circ = plt.Circle((0, 0), R_HORIZON, color="black", zorder=7, label=r"Ether Horizon $r_h$ ($|v_r|=c$)")
    ergo_circ = plt.Circle((0, 0), 1.45 * R_HORIZON, color="darkorange", fill=False, ls=":", lw=1.4, zorder=6, label=r"Vortex Ergosphere ($|\mathbf{v}_{\rm ether}| \approx c$)")
    ax2.add_patch(ergo_circ)
    ax2.add_patch(horizon_circ)

    # Quiver of draining vortex ether flow
    gx = np.linspace(-7.5, 7.5, 13)
    GX, GY = np.meshgrid(gx, gx)
    U = np.zeros_like(GX)
    V = np.zeros_like(GY)
    for i in range(GX.shape[0]):
        for j in range(GX.shape[1]):
            p = np.array([GX[i, j], GY[i, j], 0.0])
            if np.linalg.norm(p) > 1.3:
                vv = ether_velocity(p, spin_j)
                U[i, j], V[i, j] = vv[0], vv[1]
    ax2.quiver(GX, GY, U, V, color="#94a3b8", alpha=0.55, scale=14, width=0.0028)

    ax2.set_xlim(-8.5, 8.5)
    ax2.set_ylim(-6.5, 6.5)
    ax2.set_aspect("equal")
    ax2.set_xlabel(r"$x / r_h$")
    ax2.set_ylabel(r"$y / r_h$")
    ax2.set_title(r"Equatorial Vortex Asymmetry ($v_r = -c\sqrt{r_h/r}$, $J = 0.45$)", fontsize=10.3)
    ax2.legend(loc="upper right", fontsize=7.8, framealpha=0.93)
    ax2.grid(alpha=0.25, ls="--")

    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.08, top=0.88, wspace=0.14)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="3D Fluid-Ether Black Hole Simulation")
    parser.add_argument("--show", action="store_true", help="Open 60 FPS interactive 3D Ether Black Hole viewer")
    args = parser.parse_args()

    spin_j = 0.45
    # 3D tilted bundle across impact parameters
    rays_3d = []
    for y0 in [-4.2, -3.0, -2.0, -1.0, 0.2, 1.5, 2.8, 3.8, 5.0]:
        for z0 in [-1.6, 0.0, 1.6]:
            rays_3d.append(trace_ether_bh_ray(y0=y0, z0=z0, spin_j=spin_j))

    # Fine equatorial scan for shadow asymmetry & frequency conservation verification
    y_eq_vals = [-5.0, -4.0, -3.2, -2.4, -1.6, -0.8, 0.2, 1.0, 1.5, 2.3, 3.1, 4.0, 5.0]
    rays_eq = [trace_ether_bh_ray(y0=y0, z0=0.0, spin_j=spin_j) for y0 in y_eq_vals]

    max_err = max(r["max_omega_err"] for r in rays_eq)
    n_cap = sum(1 for r in rays_eq if r["captured"])
    print("=== 3D FLUID-ETHER BLACK HOLE (SONIC HORIZON, NO CURVED SPACETIME) ===")
    print(f"Horizon radius r_h = {R_HORIZON:.2f} (|v_r(r_h)| = c), Vortex spin J = {spin_j:.2f}")
    print(f"Equatorial rays tested: {len(rays_eq)} ({n_cap} captured inside r_h, {len(rays_eq)-n_cap} escaped)")
    print(f"Wave Hamiltonian invariant max |d_omega / omega0| = {max_err:.3e}")

    out_png = Path(__file__).resolve().parent.parent / "figures" / "ether_blackhole_3d.png"
    make_bh_figure(rays_3d, rays_eq, spin_j=spin_j, out_path=out_png)
    print(f"Saved 3D Ether Black Hole figure to: {out_png}")

    if args.show:
        live_html = Path(__file__).resolve().parent / "ether_blackhole_3d_live.html"
        webbrowser.open(live_html.as_uri())
        print(f"Opened 60 FPS interactive 3D Ether Black Hole viewer: {live_html}")


if __name__ == "__main__":
    main()
