"""
4.16 — Brusselator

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


@njit
def gillespie(x1, x2, k1, k2, k3, k4, t_end, dt, rng):
    """Gillespie for 0 -> Y1 (k1), Y1 -> Y2 (k2), 2Y1 + Y2 -> 3Y1 (k3), Y1 -> 0 (k4).
    The state is recorded every dt (it is constant between events). Returns t, X1, X2 and the number of events."""
    n_rec = int(t_end / dt) + 1
    X1 = np.empty(n_rec, dtype=np.int64)
    X2 = np.empty(n_rec, dtype=np.int64)
    t = 0.0
    k = 0
    events = 0
    while k < n_rec:
        a1 = k1
        a2 = k2 * x1
        a3 = k3 / 2 * x1 * (x1 - 1) * x2      # number of distinct pairs of Y1 times the number of Y2
        a4 = k4 * x1
        a0 = a1 + a2 + a3 + a4
        t_next = t - np.log(1 - rng.random()) / a0
        while k < n_rec and k * dt < t_next:
            X1[k] = x1
            X2[k] = x2
            k += 1
        t = t_next
        r = rng.random() * a0
        if r < a1:
            x1 += 1
        elif r < a1 + a2:
            x1 -= 1
            x2 += 1
        elif r < a1 + a2 + a3:
            x1 += 1
            x2 -= 1
        else:
            x1 -= 1
        events += 1
    return np.arange(n_rec) * dt, X1, X2, events


def rate_equations(t, x, k1, k2, k3, k4):
    """Deterministic Brusselator; the k3 term is (k3/2) X1^2 X2, the large-X1 limit of the propensity a3."""
    return [k1 - k2 * x[0] + k3 / 2 * x[0]**2 * x[1] - k4 * x[0], k2 * x[0] - k3 / 2 * x[0]**2 * x[1]]


def upward_crossings(t, x, level, reset):
    """Times at which x crosses level from below. A crossing only counts after x has been below reset,
    so noise around the level does not give two crossings in one cycle."""
    times = []
    armed = x[0] < reset
    for i in range(len(x) - 1):
        if x[i] < reset:
            armed = True
        if armed and x[i] < level <= x[i + 1]:
            times.append(t[i] + (level - x[i]) / (x[i + 1] - x[i]) * (t[i + 1] - t[i]))
            armed = False
    return np.array(times)


def plot_phase_plane(ax, runs, cycle, fixed):
    """Gillespie trajectories from several starts (dict {start: (X1, X2)}) with the deterministic limit cycle."""
    cols = ["k", KUL_BLUES[0], KUL_BLUES[1], KUL_BLUES[2]]
    for (start, (x1, x2)), col in zip(runs.items(), cols):
        ax.plot(x1, x2, color=col, lw=0.4, alpha=0.8)
        ax.plot(*start, "o", ms=4, color=col, label=f"{start}")
    ax.plot(cycle[0], cycle[1], "--", color="0.5", lw=1.2, label="rate eqs.")
    ax.plot(*fixed, "k+", ms=8)
    ax.set_xlabel("$X_1$")
    ax.set_ylabel("$X_2$")
    ax.set_ylim(top=1.4 * ax.get_ylim()[1])   # empty band above the cycle for the legend
    ax.legend(frameon=False, fontsize=7, loc="upper right", ncol=2, columnspacing=0.8, handletextpad=0.3)


def plot_time_series(ax, t, x1, x2, fixed):
    """X1(t) and X2(t) of one run, with the fixed-point values."""
    ax.plot(t, x1, color=KUL_BLUES[0], lw=0.7, label="$X_1$")
    ax.plot(t, x2, color=KUL_BLUES[2], lw=0.7, label="$X_2$")
    ax.axhline(fixed[0], color=KUL_BLUES[0], ls=":", lw=0.8)
    ax.axhline(fixed[1], color=KUL_BLUES[2], ls=":", lw=0.8, label="fixed point")
    ax.set_ylim(0, 9000)
    ax.set_xlabel("time $t$")
    ax.set_ylabel("number of molecules")
    ax.legend(frameon=False, fontsize=7, loc="upper center", ncol=3)
