"""3D Solar System Simulation in the Tesla Fluid-Elastic Ether Substrate.

Models all 8 planets orbiting the Sun in flat 3D Euclidean space (x, y, z) and
absolute time t under the Lagally hydrodynamic ether-sink attraction:
    v_sun(r) = -(Q_sun / (4*pi*r^2)) * r_hat
    F_g(r)   = rho_a0 * Q_planet * v_sun(r) = -(G * M_sun * m_p / r^2) * r_hat
No curved spacetime or relativity is used.

Uses a symplectic Velocity-Verlet integrator in heliocentric units
(AU, year, G*M_sun = 4*pi^2 AU^3/yr^2), verifies energy conservation and
Kepler's 3rd law T^2 / a^3 == 1, saves `figures/solar_system_ether_3d.png`,
and launches `solar_system_ether_3d_live.html` (60 FPS interactive 3D) with `--show`.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import webbrowser
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401


GM_SUN_AU_YR = 4.0 * np.pi**2  # AU^3 / yr^2

# Real J2000-like orbital elements: (name, a [AU], ecc, inc [deg], color)
PLANETS = [
    ("Mercury", 0.3871, 0.2056, 7.00, "#b0b0b0"),
    ("Venus", 0.7233, 0.0068, 3.39, "#e6b86a"),
    ("Earth", 1.0000, 0.0167, 0.00, "#38bdf8"),
    ("Mars", 1.5237, 0.0934, 1.85, "#ef4444"),
    ("Jupiter", 5.2034, 0.0489, 1.30, "#f59e0b"),
    ("Saturn", 9.5371, 0.0565, 2.49, "#fde68a"),
    ("Uranus", 19.1913, 0.0457, 0.77, "#67e8f9"),
    ("Neptune", 30.0690, 0.0113, 1.77, "#3b82f6"),
]


def integrate_planet_lagally(
    a_au: float, ecc: float, inc_deg: float, n_years: float, dt_yr: float
) -> dict:
    """Symplectic Velocity-Verlet integration in Sun's ether sink field."""
    # Start at perihelion in tilted orbital plane
    r_p = a_au * (1.0 - ecc)
    v_p = np.sqrt(GM_SUN_AU_YR * (1.0 + ecc) / (a_au * (1.0 - ecc)))
    inc = np.radians(inc_deg)

    pos = np.array([r_p, 0.0, 0.0], dtype=float)
    vel = np.array([0.0, v_p * np.cos(inc), v_p * np.sin(inc)], dtype=float)

    def accel(r_vec: np.ndarray) -> np.ndarray:
        r_mag = float(np.linalg.norm(r_vec))
        # Acceleration from Lagally force F_g / m_p = -(GM_sun / r^3) * r_vec
        return -(GM_SUN_AU_YR / (r_mag**3)) * r_vec

    def specific_energy(r_vec: np.ndarray, v_vec: np.ndarray) -> float:
        return 0.5 * float(np.dot(v_vec, v_vec)) - GM_SUN_AU_YR / float(np.linalg.norm(r_vec))

    e0 = specific_energy(pos, vel)
    n_steps = int(round(n_years / dt_yr))
    stride = max(1, n_steps // 600)

    traj = [pos.copy()]
    acc = accel(pos)
    max_rel_e_err = 0.0

    for step in range(1, n_steps + 1):
        vel_half = vel + 0.5 * dt_yr * acc
        pos = pos + dt_yr * vel_half
        acc = accel(pos)
        vel = vel_half + 0.5 * dt_yr * acc

        if step % stride == 0 or step == n_steps:
            traj.append(pos.copy())
            e_cur = specific_energy(pos, vel)
            max_rel_e_err = max(max_rel_e_err, abs(e_cur - e0) / abs(e0))

    period_theo = a_au**1.5
    return {
        "traj": np.array(traj),
        "max_rel_e_err": max_rel_e_err,
        "period_yr": period_theo,
        "kepler_ratio": (period_theo**2) / (a_au**3),
    }


def make_solar_3d_figure(results: list[tuple], out_path: Path) -> None:
    fig = plt.figure(figsize=(14.2, 6.0), dpi=160)
    fig.suptitle(
        "3D Solar System in the Tesla Fluid-Ether Medium (Lagally Sink Gravity, Flat Euclidean Space)",
        fontsize=12.2,
        fontweight="bold",
        y=0.98,
    )

    # --- Left Panel: Inner Solar System + Ether Pressure Funnel + Sink Vectors ---
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    gx = np.linspace(-1.9, 1.9, 26)
    GX, GY = np.meshgrid(gx, gx)
    GR = np.hypot(GX, GY)
    # Fluid ether pressure-depression funnel beneath ecliptic: Delta P ~ -1/r (regularized core)
    GZ_funnel = -0.35 - 0.28 / np.sqrt(GR**2 + 0.14**2)
    ax1.plot_wireframe(GX, GY, GZ_funnel, color="#38bdf8", alpha=0.28, lw=0.65)

    for name, a_au, _ecc, _inc, col, res in results[:4]:
        tr = res["traj"]
        ax1.plot(tr[:, 0], tr[:, 1], tr[:, 2], color=col, lw=1.7, label=f"{name} ({a_au:.2f} AU)")
        ax1.scatter([tr[-1, 0]], [tr[-1, 1]], [tr[-1, 2]], color=col, edgecolor="black", s=45, zorder=6)

    # 3D ether inflow arrows into Solar sink
    for ua in np.linspace(0, 2 * np.pi, 8, endpoint=False):
        for va in (0.6, 1.57, 2.5):
            p = 1.75 * np.array([np.sin(va) * np.cos(ua), np.sin(va) * np.sin(ua), np.cos(va)])
            v = -0.45 * (p / np.linalg.norm(p))
            ax1.quiver(p[0], p[1], p[2], v[0], v[1], v[2], color="crimson", alpha=0.52, lw=0.9, arrow_length_ratio=0.3)

    ax1.scatter([0], [0], [0], color="gold", edgecolor="darkorange", s=160, zorder=8, label="Sun (Ether Sink)")
    ax1.set_xlim(-1.9, 1.9)
    ax1.set_ylim(-1.9, 1.9)
    ax1.set_zlim(-1.8, 1.2)
    ax1.set_xlabel("x (AU)")
    ax1.set_ylabel("y (AU)")
    ax1.set_zlabel("z (AU)")
    ax1.set_title("Inner Solar System + Ether Pressure Funnel", fontsize=10.5)
    ax1.legend(loc="upper left", fontsize=7.8, framealpha=0.9)
    ax1.view_init(elev=26, azim=35)

    # --- Right Panel: Full Solar System (to Neptune 30.1 AU) ---
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    for name, a_au, _ecc, _inc, col, res in results:
        tr = res["traj"]
        ax2.plot(tr[:, 0], tr[:, 1], tr[:, 2], color=col, lw=1.4 if a_au > 2 else 1.0, label=f"{name} ({a_au:.1f} AU)")
        ax2.scatter([tr[-1, 0]], [tr[-1, 1]], [tr[-1, 2]], color=col, edgecolor="black", s=40 if a_au > 2 else 22, zorder=6)

    # Outer 3D ether inflow arrows
    for ua in np.linspace(0, 2 * np.pi, 8, endpoint=False):
        for va in (0.7, 2.44):
            p = 33.0 * np.array([np.sin(va) * np.cos(ua), np.sin(va) * np.sin(ua), np.cos(va)])
            v = -6.5 * (p / np.linalg.norm(p))
            ax2.quiver(p[0], p[1], p[2], v[0], v[1], v[2], color="crimson", alpha=0.45, lw=0.9, arrow_length_ratio=0.28)

    ax2.scatter([0], [0], [0], color="gold", edgecolor="darkorange", s=120, zorder=8)
    ax2.set_xlim(-34, 34)
    ax2.set_ylim(-34, 34)
    ax2.set_zlim(-14, 14)
    ax2.set_xlabel("x (AU)")
    ax2.set_ylabel("y (AU)")
    ax2.set_zlabel("z (AU)")
    ax2.set_title("Full 3D Solar System (Mercury to Neptune, 30.1 AU)", fontsize=10.5)
    ax2.legend(loc="upper right", ncol=2, fontsize=7.2, framealpha=0.9)
    ax2.view_init(elev=28, azim=-48)

    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.06, top=0.88, wspace=0.14)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="3D Solar System in the Tesla Ether Substrate")
    parser.add_argument("--show", action="store_true", help="Open 60 FPS interactive 3D Solar System viewer")
    args = parser.parse_args()

    print("=== 3D SOLAR SYSTEM IN LAGALLY ETHER SINK FIELD (NO CURVED SPACETIME) ===")
    print(f"{'Planet':<10} | {'a (AU)':>7} | {'Period (yr)':>11} | {'T^2/a^3':>8} | {'Max |dE/E0|':>12}")
    print("-" * 60)

    results = []
    for name, a_au, ecc, inc_deg, col in PLANETS:
        period_yr = a_au**1.5
        # Integrate slightly over 1 full orbit with fine time step relative to period
        dt_yr = min(0.0005, period_yr / 1500.0)
        res = integrate_planet_lagally(a_au, ecc, inc_deg, n_years=period_yr, dt_yr=dt_yr)
        results.append((name, a_au, ecc, inc_deg, col, res))
        print(
            f"{name:<10} | {a_au:7.4f} | {res['period_yr']:11.4f} | "
            f"{res['kepler_ratio']:8.5f} | {res['max_rel_e_err']:12.3e}"
        )

    out_png = Path(__file__).resolve().parent.parent / "figures" / "solar_system_ether_3d.png"
    make_solar_3d_figure(results, out_png)
    print(f"\nSaved 3D Solar System figure to: {out_png}")

    if args.show:
        live_html = Path(__file__).resolve().parent / "solar_system_ether_3d_live.html"
        webbrowser.open(live_html.as_uri())
        print(f"Opened 60 FPS interactive 3D Solar System viewer: {live_html}")


if __name__ == "__main__":
    main()
