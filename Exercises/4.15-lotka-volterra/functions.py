"""
4.15 — Lotka–Volterra model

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
def gillespie_step(x1, x2, k1, k2, k3, rng):
    """One Gillespie event for prey birth (k1 X1), predation (k2 X1 X2) and predator death (k3 X2).
    Returns the waiting time and the new state."""
    a1 = k1 * x1
    a2 = k2 * x1 * x2
    a3 = k3 * x2
    a0 = a1 + a2 + a3
    tau = -np.log(1 - rng.random()) / a0
    r = rng.random() * a0
    if r < a1:
        x1 += 1
    elif r < a1 + a2:
        x1 -= 1
        x2 += 1
    else:
        x2 -= 1
    return tau, x1, x2


@njit
def trajectory(x1, x2, k1, k2, k3, rng):
    """Full Gillespie trajectory until X1 = 0 or X2 = 0. Returns t, X1, X2 after every event."""
    t_list, x1_list, x2_list = [0.0], [x1], [x2]
    t = 0.0
    while x1 > 0 and x2 > 0:
        tau, x1, x2 = gillespie_step(x1, x2, k1, k2, k3, rng)
        t += tau
        t_list.append(t)
        x1_list.append(x1)
        x2_list.append(x2)
    return np.array(t_list), np.array(x1_list), np.array(x2_list)


@njit
def run_until_extinction(x1, x2, k1, k2, k3, rng):
    """One run until X1 = 0 or X2 = 0. Returns which species died (1 = prey, 2 = predators), the extinction
    time and the number of turns around the fixed point (winding angle / 2 pi)."""
    c1 = k3 / k2
    c2 = k1 / k2
    t = 0.0
    angle = 0.0
    prev = np.arctan2(x2 - c2, x1 - c1)
    while x1 > 0 and x2 > 0:
        tau, x1, x2 = gillespie_step(x1, x2, k1, k2, k3, rng)
        t += tau
        now = np.arctan2(x2 - c2, x1 - c1)
        d = now - prev
        # one event changes the angle by much less than pi, so a jump of ~2 pi is the branch cut of arctan2
        if d > np.pi:
            d -= 2 * np.pi
        elif d < -np.pi:
            d += 2 * np.pi
        angle += d
        prev = now
    return (1 if x1 == 0 else 2), t, abs(angle) / (2 * np.pi)


@njit
def many_runs(x1, x2, k1, k2, k3, n_runs, rng):
    """run_until_extinction for n_runs independent runs."""
    who = np.empty(n_runs, dtype=np.int64)
    t_ext = np.empty(n_runs)
    turns = np.empty(n_runs)
    for r in range(n_runs):
        who[r], t_ext[r], turns[r] = run_until_extinction(x1, x2, k1, k2, k3, rng)
    return who, t_ext, turns


def rate_equations(t, x, k1, k2, k3):
    """Deterministic Lotka-Volterra equations (Eqs. 80-81 of the notes)."""
    return [k1 * x[0] - k2 * x[0] * x[1], k2 * x[0] * x[1] - k3 * x[1]]


def conserved(x1, x2, k1, k2, k3):
    """V = k2 X1 - k3 ln X1 + k2 X2 - k1 ln X2, constant along every deterministic orbit."""
    return k2 * x1 - k3 * np.log(x1) + k2 * x2 - k1 * np.log(x2)


def plot_phase_plane(ax, x1, x2, ode, fixed):
    """Stochastic trajectory in the (X1, X2) plane with the deterministic orbit and the fixed point."""
    ax.plot(x1, x2, color=KUL_BLUES[0], lw=0.4, label="Gillespie")
    ax.plot(ode[0], ode[1], "k--", lw=0.9, label="rate equations")
    ax.plot(*fixed, "k+", ms=8, label="fixed point")
    ax.plot(x1[0], x2[0], "o", ms=4, color=KUL_BLUES[2], label="start (100, 20)")
    ax.set_xlabel("prey $X_1$")
    ax.set_ylabel("predators $X_2$")
    ax.legend(frameon=False, fontsize=7)


def plot_time_series(ax, t, x1, x2, ode_t, ode):
    """X1(t) and X2(t) of the stochastic run, with the deterministic solution."""
    ax.plot(t, x1, color=KUL_BLUES[0], lw=0.6, label="prey $X_1$")
    ax.plot(t, x2, color=KUL_BLUES[2], lw=0.6, label="predators $X_2$")
    ax.plot(ode_t, ode[0], "k--", lw=0.6, label="rate equations")
    ax.plot(ode_t, ode[1], "k--", lw=0.6)
    ax.set_xlim(0, t[-1])
    ax.set_xlabel("time $t$")
    ax.set_ylabel("population")
    ax.legend(frameon=False, fontsize=7)


def plot_turns(ax, turns, who):
    """Histogram of the number of completed oscillations, split by the species that died."""
    bins = np.arange(0, int(turns.max()) + 2)
    ax.hist([np.floor(turns[who == 1]), np.floor(turns[who == 2])], bins=bins - 0.5, stacked=True,
            color=[KUL_BLUES[2], KUL_BLUES[0]], label=["prey die first: $X_1 = X_2 = 0$", r"predators die: $X_1\to\infty$"])
    ax.set_xlim(-0.8, np.percentile(turns, 99) + 1)
    ax.set_xlabel("number of completed oscillations")
    ax.set_ylabel("number of runs")
    ax.legend(frameon=False, fontsize=7)


def plot_extinction(ax, t_ext, who):
    """Histogram of the extinction times (first time X1 = 0 or X2 = 0), split by outcome."""
    bins = np.linspace(0, np.percentile(t_ext, 99.5), 60)
    ax.hist([t_ext[who == 1], t_ext[who == 2]], bins=bins, stacked=True, color=[KUL_BLUES[2], KUL_BLUES[0]],
            label=["prey die first", "predators die first"])
    ax.set_xlabel("extinction time")
    ax.set_ylabel("number of runs")
    ax.legend(frameon=False, fontsize=7)
