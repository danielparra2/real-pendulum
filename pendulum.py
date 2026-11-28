"""Simple pendulum: Hamiltonian dynamics, RK4 integration and phase portrait.

Units: m = L = g = 1, so  H(theta, p) = p^2 / 2 - cos(theta)  and the
separatrix sits at E = 1.

Run:
    python pendulum.py      # prints the checks and writes figures/*.png, *.gif
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from scipy.special import ellipk

FIG_DIR = Path(__file__).parent / "figures"

# Two showcase orbits: (theta0, p0)
LIBRATION = (2.2, 0.0)     # released from rest at 126 degrees: E < 1
ROTATION = (0.0, 2.3)      # kicked hard from the bottom:       E > 1


# --------------------------------------------------------------------------
# Physics
# --------------------------------------------------------------------------
def rhs(y: np.ndarray) -> np.ndarray:
    """Hamilton's equations: theta' = dH/dp = p,  p' = -dH/dtheta = -sin(theta)."""
    theta, p = y
    return np.array([p, -np.sin(theta)])


def rk4(y0, dt: float, n_steps: int) -> np.ndarray:
    """Classic fourth-order Runge-Kutta with a fixed step."""
    out = np.empty((n_steps + 1, 2))
    out[0] = y = np.asarray(y0, dtype=float)
    for i in range(n_steps):
        k1 = rhs(y)
        k2 = rhs(y + 0.5 * dt * k1)
        k3 = rhs(y + 0.5 * dt * k2)
        k4 = rhs(y + dt * k3)
        y = y + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        out[i + 1] = y
    return out


def energy(theta, p):
    return 0.5 * p**2 - np.cos(theta)


def period(E: float) -> float:
    """Exact period from the complete elliptic integral K(m).

    Libration (E < 1): T = 4 K(m),            m = (E + 1) / 2
    Rotation  (E > 1): T = 2 k K(k^2),        k^2 = 2 / (E + 1)   (time for one full turn)
    """
    if E < 1:
        return 4.0 * ellipk((E + 1.0) / 2.0)
    k2 = 2.0 / (E + 1.0)
    return 2.0 * np.sqrt(k2) * ellipk(k2)


def period_from_amplitude(theta0):
    """Exact libration period for amplitude theta0 (radians): T = 4 K(sin^2(theta0/2))."""
    return 4.0 * ellipk(np.sin(theta0 / 2.0) ** 2)


def simulate(theta0: float, p0: float, frames: int, substeps: int = 20):
    """Integrate exactly one period; return `frames` samples plus diagnostics."""
    E = energy(theta0, p0)
    T = period(E)
    n = frames * substeps
    full = rk4((theta0, p0), T / n, n)
    drift = np.max(np.abs(energy(full[:, 0], full[:, 1]) - E))
    target = np.array([theta0 + (2 * np.pi if E > 1 else 0.0), p0])
    closure = np.linalg.norm(full[-1] - target)     # RK4 after time T vs exact period
    return full[:-1:substeps], dict(E=E, T=T, drift=drift, closure=closure)


def run_checks() -> None:
    print("RK4 vs exact results (m = L = g = 1)")
    for name, (th0, p0) in (("libration", LIBRATION), ("rotation", ROTATION)):
        _, d = simulate(th0, p0, frames=120)
        print(f"  {name:9s}  E = {d['E']:+.4f}   T = {d['T']:.6f}   "
              f"max |dE| = {d['drift']:.1e}   orbit closure error = {d['closure']:.1e}")
    # Small-angle limit: T -> 2 pi
    print(f"  small-angle limit: T(theta0 = 0.01) = {period(energy(0.01, 0.0)):.6f}"
          f"  vs  2 pi = {2 * np.pi:.6f}")

    print()
    print("Period vs amplitude (m = L = g = 1, T_SHO = 2 pi)")
    print(f"  {'theta0':>7}  {'T_SHO':>7}  {'T_exact':>8}  {'error':>7}")
    for deg in (10, 45, 90, 150, 170):
        T = period_from_amplitude(np.radians(deg))
        err = 100.0 * (T / (2 * np.pi) - 1.0)
        print(f"  {deg:5d} deg  {2 * np.pi:7.4f}  {T:8.4f}  {err:+6.1f}%")


# --------------------------------------------------------------------------
# Style
# --------------------------------------------------------------------------
# Editorial Cream theme: warm paper, serif type, muted ink.
BG = "#FAF7F0"
TEXT = "#1F1D1A"
DIM = "#D8D0C0"        # grid / faint reference elements
MUTED = "#6B6459"      # ticks, secondary labels
CYAN = "#C0492F"       # terracotta  -> libration
MAGENTA = "#1F6F6B"    # teal        -> rotation
YELLOW = "#B98900"     # mustard     -> separatrix
PURPLE = "#3A4F7A"     # slate blue

plt.rcParams.update({
    "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG,
    "text.color": TEXT, "axes.labelcolor": TEXT, "axes.edgecolor": DIM,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 12,
    "font.family": "DejaVu Serif", "mathtext.fontset": "dejavuserif",
    "axes.titleweight": "bold",
})


def glow(ax, x, y, color, lw=2.0, **kw):
    """Clean line (the editorial theme has no neon halo)."""
    return ax.plot(x, y, color=color, lw=lw, solid_capstyle="round", **kw)[0]


def wrap(theta):
    return (np.asarray(theta) + np.pi) % (2 * np.pi) - np.pi


def phase_background(ax, p_max: float = 2.8):
    """Level curves of H, with the separatrix highlighted."""
    th = np.linspace(-np.pi, np.pi, 600)
    pp = np.linspace(-p_max, p_max, 600)
    TH, PP = np.meshgrid(th, pp)
    H = energy(TH, PP)
    ax.contour(TH, PP, H, levels=np.linspace(-0.85, 0.75, 6), colors=CYAN,
               linewidths=0.9, alpha=0.55, linestyles="solid")
    ax.contour(TH, PP, H, levels=np.linspace(1.35, 4.2, 6), colors=MAGENTA,
               linewidths=0.9, alpha=0.55, linestyles="solid")
    for sign in (1, -1):
        glow(ax, th, sign * 2 * np.cos(th / 2), YELLOW, lw=1.8)
    ax.plot([0], [0], "o", color=CYAN, ms=4)                    # stable equilibrium
    ax.plot([-np.pi, np.pi], [0, 0], "x", color=YELLOW, ms=7)   # unstable equilibrium
    ax.set_xlim(-np.pi, np.pi)
    ax.set_ylim(-p_max, p_max)
    ax.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi],
                  [r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])
    ax.set_xlabel(r"angle  $\theta$")
    ax.set_ylabel(r"momentum  $p$")
    ax.grid(color=DIM, lw=0.4, alpha=0.5)


def orbit_curve(E: float):
    """Analytic curve p(theta) of the orbit with energy E (upper branch for rotation)."""
    if E > 1:
        th = np.linspace(-np.pi, np.pi, 500)
        return th, np.sqrt(2 * (E + np.cos(th)))
    amp = np.arccos(-E)
    th = amp * np.cos(np.linspace(0, np.pi, 400))
    p = np.sqrt(np.clip(2 * (E + np.cos(th)), 0, None))
    return np.concatenate([th, th[::-1]]), np.concatenate([p, -p[::-1]])


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------
def phase_portrait_png(path: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 6.2), dpi=160)
    phase_background(ax, p_max=2.8)
    glow(ax, *orbit_curve(energy(*LIBRATION)), CYAN, lw=2.6)
    glow(ax, *orbit_curve(energy(*ROTATION)), MAGENTA, lw=2.6)
    box = dict(boxstyle="round,pad=0.25", fc=BG, ec="none", alpha=0.85)
    ax.text(0, 0.45, "libration\n$E < 1$", color=CYAN, ha="center", va="center", bbox=box)
    ax.text(0, 2.62, "rotation   $E > 1$", color=MAGENTA, ha="center", va="center", bbox=box)
    ax.text(-2.25, -1.22, "separatrix   $E = 1$", color=YELLOW, ha="center", va="center",
            rotation=-25, bbox=box)
    ax.set_title("Where the small-angle picture breaks", pad=12, fontsize=15)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def period_vs_amplitude(path: Path) -> None:
    th0 = np.linspace(1e-3, np.radians(179.8), 900)
    ratio = period_from_amplitude(th0) / (2 * np.pi)

    fig, ax = plt.subplots(figsize=(10, 6.2), dpi=160)
    glow(ax, np.degrees(th0), ratio, CYAN, lw=2.6)
    ax.axvline(180, color=YELLOW, ls="--", lw=1.4, alpha=0.85)
    ax.axhline(1, color=DIM, ls=":", lw=1.0)

    marks = np.radians([10, 45, 90, 150, 170])
    ax.plot(np.degrees(marks), period_from_amplitude(marks) / (2 * np.pi),
            "o", color=MAGENTA, ms=6, mec=BG, mew=1.0, zorder=5)

    box = dict(boxstyle="round,pad=0.3", fc=BG, ec="none", alpha=0.85)
    ax.text(0.97, 0.72, r"$\theta_0 \to 180^\circ$" + "\n" + r"$T \to \infty$",
            transform=ax.transAxes, color=YELLOW, ha="right", va="center", bbox=box)
    ax.text(0.03, 0.93, r"$T_0 = 2\pi$", transform=ax.transAxes, color=TEXT,
            ha="left", va="center", alpha=0.8)

    ax.set_xlim(0, 185)
    ax.set_xlabel(r"amplitude  $\theta_0$  [deg]")
    ax.set_ylabel(r"$T(\theta_0) \,/\, T_0$")
    ax.grid(color=DIM, lw=0.4, alpha=0.5)
    ax.set_title("Same pendulum, longer period", pad=12, fontsize=15)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def fading_segments(x, y, color, max_jump=None):
    """Segments + RGBA colours for a trail that fades towards its tail (index 0 = head)."""
    pts = np.column_stack([x, y])
    segs = np.stack([pts[:-1], pts[1:]], axis=1)
    rgba = np.zeros((len(segs), 4))
    rgba[:, :3] = to_rgb(color)
    rgba[:, 3] = np.linspace(0.95, 0.0, len(segs)) ** 1.5
    if max_jump is not None:                       # hide the jump across theta = +-pi
        rgba[np.abs(np.diff(x)) > max_jump, 3] = 0.0
    return segs, rgba


def animate(path: Path, theta0: float, p0: float, label: str, color: str,
            frames: int = 120, fps: int = 30, trail: int = 36) -> None:
    traj, info = simulate(theta0, p0, frames)
    theta, p = traj[:, 0], traj[:, 1]
    bx, by = np.sin(theta), -np.cos(theta)
    thw = wrap(theta)

    fig, (ax_p, ax_f) = plt.subplots(1, 2, figsize=(10.5, 5.0), dpi=80,
                                     gridspec_kw=dict(width_ratios=[1, 1.25]))
    fig.subplots_adjust(left=0.03, right=0.97, top=0.86, bottom=0.14, wspace=0.16)
    sign = "<" if info["E"] < 1 else ">"
    fig.suptitle(f"{label}   ·   $E = {info['E']:.2f} {sign} 1$", color=color, fontsize=16)

    # Left: the pendulum
    ax_p.set_xlim(-1.35, 1.35)
    ax_p.set_ylim(-1.35, 1.35)
    ax_p.set_aspect("equal")
    ax_p.axis("off")
    ring = np.linspace(0, 2 * np.pi, 200)
    ax_p.plot(np.sin(ring), np.cos(ring), color=DIM, lw=0.8, ls=(0, (2, 4)))
    trail_p = LineCollection([], linewidths=5, capstyle="round")
    ax_p.add_collection(trail_p)
    rod, = ax_p.plot([], [], color=TEXT, lw=2.2, solid_capstyle="round")
    ax_p.plot([0], [0], "o", color=TEXT, ms=6)
    halos = [ax_p.plot([], [], "o", color=color, ms=ms, alpha=a)[0]
             for ms, a in ((46, 0.04), (34, 0.07), (25, 0.12))]
    bob, = ax_p.plot([], [], "o", color=color, ms=17, mec=BG, mew=1.2)

    # Right: the phase portrait
    phase_background(ax_f)
    ax_f.plot(*orbit_curve(info["E"]), color=color, lw=1.4, alpha=0.55)
    trail_f = LineCollection([], linewidths=4, capstyle="round")
    ax_f.add_collection(trail_f)
    dot_halo, = ax_f.plot([], [], "o", color=color, ms=22, alpha=0.18)
    dot, = ax_f.plot([], [], "o", color=color, ms=10, mec=BG, mew=1.0)

    def update(i):
        idx = (i - np.arange(trail)) % frames          # periodic: the GIF loops seamlessly
        segs, rgba = fading_segments(bx[idx], by[idx], color)
        trail_p.set_segments(segs)
        trail_p.set_color(rgba)
        segs, rgba = fading_segments(thw[idx], p[idx], color, max_jump=np.pi)
        trail_f.set_segments(segs)
        trail_f.set_color(rgba)
        rod.set_data([0, bx[i]], [0, by[i]])
        for h in (*halos, bob):
            h.set_data([bx[i]], [by[i]])
        for d in (dot_halo, dot):
            d.set_data([thw[i]], [p[i]])
        return ()

    FuncAnimation(fig, update, frames=frames, interval=1000 / fps).save(
        path, writer=PillowWriter(fps=fps))
    plt.close(fig)


def main() -> None:
    run_checks()
    FIG_DIR.mkdir(exist_ok=True)
    phase_portrait_png(FIG_DIR / "phase_portrait.png")
    print("wrote figures/phase_portrait.png")
    period_vs_amplitude(FIG_DIR / "period_vs_amplitude.png")
    print("wrote figures/period_vs_amplitude.png")
    animate(FIG_DIR / "libration.gif", *LIBRATION, "Libration (swinging)", CYAN)
    print("wrote figures/libration.gif")
    animate(FIG_DIR / "rotation.gif", *ROTATION, "Rotation (over the top)", MAGENTA)
    print("wrote figures/rotation.gif")


if __name__ == "__main__":
    main()
