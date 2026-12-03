"""
4.12 — Hard disks

Long functions for this exercise (samplers, simulations, analysis, plotting helpers).
They are imported and run in code.ipynb, which keeps the data and figures.
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from numba import njit

# --- Plot style (matches the KU Leuven report template) ------------------------
KUL_BLUES = ["#1FABD5", "#1D8DB0", "#116E8A"]
FIG_DIR = Path(__file__).resolve().parent / "figures"


def set_plot_style():
    # sans-serif everywhere (also in the math), and TrueType fonts in the pdf
    # so the report does not end up with Type 3 fonts
    plt.rcParams.update({
        "font.family": "sans-serif",
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "font.size": 9,
        "axes.titlesize": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 7.5,
        "figure.titlesize": 9,
        "axes.prop_cycle": plt.cycler(color=KUL_BLUES),
        "figure.dpi": 110,
    })


def save_figure(fig, name):
    """Save a figure to figures/<name>.png and figures/<name>.pdf."""
    FIG_DIR.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"{name}.{ext}", bbox_inches="tight", dpi=200)


# --- Exercise code -------------------------------------------------------------


def n_particles(eta, L, R):
    """Number of disks for packing fraction eta = N pi R^2 / L^2."""
    return int(round(eta * L**2 / (np.pi * R**2)))


def square_lattice(n, L):
    """n points on a square grid with spacing L / ceil(sqrt(n)) (no overlaps as long as the spacing is > 2R)."""
    k = int(np.ceil(np.sqrt(n)))
    a = L / k
    grid = (np.arange(k) + 0.5) * a
    x, y = np.meshgrid(grid, grid)
    return np.column_stack([x.ravel(), y.ravel()])[:n].copy()


@njit
def overlaps_naive(pos, i, x, y, L, d2):
    """True if a disk at (x, y) overlaps any disk j != i (minimum image distance < 2R, d2 = (2R)^2)."""
    for j in range(pos.shape[0]):
        if j != i:
            dx = pos[j, 0] - x
            dy = pos[j, 1] - y
            dx -= L * np.floor(dx / L + 0.5)       # minimum image: closest periodic copy
            dy -= L * np.floor(dy / L + 0.5)
            if dx * dx + dy * dy < d2:
                return True
    return False


@njit
def sweeps_naive(pos, L, R, q, n_sweeps, rng):
    """Metropolis for hard disks: n_sweeps sweeps of N attempted moves. A move is accepted if it creates
    no overlap (Delta E = 0), and rejected otherwise (Delta E = infinity). Returns the number of accepted moves."""
    n = pos.shape[0]
    d2 = (2 * R)**2
    accepted = 0
    for _ in range(n_sweeps * n):
        i = int(rng.random() * n)
        x = pos[i, 0] + (2 * rng.random() - 1) * q
        y = pos[i, 1] + (2 * rng.random() - 1) * q
        x -= L * np.floor(x / L)
        y -= L * np.floor(y / L)
        if not overlaps_naive(pos, i, x, y, L, d2):
            pos[i, 0] = x
            pos[i, 1] = y
            accepted += 1
    return accepted


def build_cells(pos, L, R):
    """Cell list: n_c x n_c cells of side L / n_c >= 2R. members[c] holds the disks in cell c, slot[i] the
    position of disk i in that list, so a disk can be moved between cells in O(1)."""
    n_c = int(L // (2 * R))
    cap = 16
    cell = (np.floor(pos[:, 0] / L * n_c).astype(np.int64) % n_c) * n_c + np.floor(pos[:, 1] / L * n_c).astype(np.int64) % n_c
    members = np.full((n_c * n_c, cap), -1, dtype=np.int64)
    count = np.zeros(n_c * n_c, dtype=np.int64)
    slot = np.empty(len(pos), dtype=np.int64)
    for i, c in enumerate(cell):
        members[c, count[c]] = i
        slot[i] = count[c]
        count[c] += 1
    return n_c, cell, members, count, slot


@njit
def sweeps_cells(pos, L, R, q, n_sweeps, rng, n_c, cell, members, count, slot):
    """Same moves as sweeps_naive, but the overlap check only looks at the 3 x 3 cells around the new position.
    With the same rng it gives exactly the same trajectory."""
    n = pos.shape[0]
    d2 = (2 * R)**2
    accepted = 0
    for _ in range(n_sweeps * n):
        i = int(rng.random() * n)
        x = pos[i, 0] + (2 * rng.random() - 1) * q
        y = pos[i, 1] + (2 * rng.random() - 1) * q
        x -= L * np.floor(x / L)
        y -= L * np.floor(y / L)
        cx = int(x / L * n_c) % n_c
        cy = int(y / L * n_c) % n_c
        overlap = False
        for ax in range(cx - 1, cx + 2):
            for ay in range(cy - 1, cy + 2):
                c = (ax % n_c) * n_c + ay % n_c
                for k in range(count[c]):
                    j = members[c, k]
                    if j != i:
                        dx = pos[j, 0] - x
                        dy = pos[j, 1] - y
                        dx -= L * np.floor(dx / L + 0.5)
                        dy -= L * np.floor(dy / L + 0.5)
                        if dx * dx + dy * dy < d2:
                            overlap = True
        if not overlap:
            pos[i, 0] = x
            pos[i, 1] = y
            accepted += 1
            new = cx * n_c + cy
            old = cell[i]
            if new != old:
                # remove i from the old cell: the last member of that cell takes its slot
                last = members[old, count[old] - 1]
                members[old, slot[i]] = last
                slot[last] = slot[i]
                count[old] -= 1
                members[new, count[new]] = i
                slot[i] = count[new]
                count[new] += 1
                cell[i] = new
    return accepted


@njit
def pair_histogram(pos, L, r_max, n_bins):
    """Histogram of the minimum-image distances of all pairs i < j, for r < r_max."""
    hist = np.zeros(n_bins)
    n = pos.shape[0]
    dr = r_max / n_bins
    for i in range(n):
        for j in range(i + 1, n):
            dx = pos[j, 0] - pos[i, 0]
            dy = pos[j, 1] - pos[i, 1]
            dx -= L * np.floor(dx / L + 0.5)
            dy -= L * np.floor(dy / L + 0.5)
            r = np.sqrt(dx * dx + dy * dy)
            if r < r_max:
                hist[int(r / dr)] += 1
    return hist


def g_of_r(hist, n_configs, n, L, r_max):
    """g(r) = <N(r, dr)> / (rho * area of the shell), with N(r, dr) the number of neighbours per particle.
    Every pair i < j counts for both particles, hence the factor 2."""
    edges = np.linspace(0, r_max, len(hist) + 1)
    shell = np.pi * (edges[1:]**2 - edges[:-1]**2)
    rho = n / L**2
    r = 0.5 * (edges[1:] + edges[:-1])
    return r, 2 * hist / n_configs / n / (rho * shell)


def henderson(eta):
    """Henderson's equation of state for hard disks, beta P / rho = (1 + eta^2/8) / (1 - eta)^2."""
    return (1 + eta**2 / 8) / (1 - eta)**2


def santos(eta):
    """Equation of state of Santos, Lopez de Haro and Yuste (1995), built to diverge at close packing eta_0."""
    eta0 = np.pi / (2 * np.sqrt(3))
    return 1 / (1 - 2 * eta + (2 * eta0 - 1) * eta**2 / eta0**2)


def contact_value(r, g, d, width):
    """g at contact r = d+, from a quadratic fit of g(r) over d < r < d + width, extrapolated to r = d.
    Needs fine bins with an edge exactly at r = d: a bin that straddles d is partly empty."""
    sel = (r > d) & (r < d + width)
    return np.polyval(np.polyfit(r[sel], g[sel], 2), d)


def plot_acceptance(ax, etas, acc, q_list, acc_notes):
    """Acceptance ratio against packing fraction, one line per q, plus q = L / sqrt(N)."""
    for k, (q, col) in enumerate(zip(q_list, ["0.75", KUL_BLUES[0], KUL_BLUES[1], KUL_BLUES[2], "k"])):
        ax.plot(etas, acc[:, k], "o-", ms=3, lw=0.8, color=col, label=f"$q = {q:g}$")
    ax.plot(etas, acc_notes, "s--", ms=3, lw=0.8, color="k", mfc="none", label=r"$q = L/\sqrt{N}$")
    ax.set_yscale("log")
    ax.set_xlabel(r"packing fraction $\eta$")
    ax.set_ylabel("acceptance ratio")
    ax.legend(frameon=False, fontsize=6.5, ncol=2)


def plot_g(ax, curves, d):
    """g(r) against r / d for several eta. curves is a dict {eta: (r, g)}."""
    cols = ["0.6", KUL_BLUES[0], KUL_BLUES[1], KUL_BLUES[2], "k"]
    for (eta, (r, g)), col in zip(curves.items(), cols):
        ax.plot(r / d, g, lw=0.9, color=col, label=rf"$\eta = {eta:g}$")
    ax.axhline(1, color="0.5", lw=0.5)
    ax.set_xlim(0, 5)
    ax.set_xlabel("$r / 2R$")
    ax.set_ylabel("$g(r)$")
    ax.legend(frameon=False, fontsize=7)


def plot_eos(ax, etas, Z, Z_err):
    """beta P / rho = 1 + 2 eta g(2R+) from the simulation, against two equations of state from the literature."""
    x = np.linspace(0, 0.75, 200)
    ax.plot(x, henderson(x), "k-", lw=1, label="Henderson EOS")
    ax.plot(x, santos(x), "k:", lw=1, label="Santos et al. EOS")
    ax.errorbar(etas, Z, Z_err, fmt="o", ms=4, capsize=2, color=KUL_BLUES[1], label=r"MC: $1 + 2\eta\, g(2R^+)$")
    ax.set_yscale("log")
    ax.set_xlabel(r"packing fraction $\eta$")
    ax.set_ylabel(r"$\beta P / \rho$")
    ax.legend(frameon=False, fontsize=7)


def plot_snapshot(ax, pos, L, R):
    """Configuration of disks in the periodic box."""
    from matplotlib.collections import EllipseCollection
    ax.add_collection(EllipseCollection(2 * R * np.ones(len(pos)), 2 * R * np.ones(len(pos)), 0, units="xy",
                                        offsets=pos, offset_transform=ax.transData,
                                        facecolors=KUL_BLUES[0], edgecolors=KUL_BLUES[2], linewidths=0.3))
    ax.set_xlim(0, L)
    ax.set_ylim(0, L)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
