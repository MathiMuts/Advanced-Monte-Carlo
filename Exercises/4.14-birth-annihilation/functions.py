"""
4.14 — Birth–annihilation process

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
def gillespie_trajectory(n0, lam, mu, rng):
    """Gillespie for A -> 0 (rate lam) and A -> AA (rate mu), until extinction.
    Returns the event times and the particle numbers after each event."""
    t_list = [0.0]
    n_list = [n0]
    n = n0
    t = 0.0
    while n > 0:
        a0 = (lam + mu) * n                       # total rate a1 + a2 = lam n + mu n
        t += -np.log(1 - rng.random()) / a0       # waiting time ~ a0 exp(-a0 tau)
        if rng.random() * (lam + mu) < lam:       # reaction 1 with probability a1 / a0 = lam / (lam + mu)
            n -= 1
        else:
            n += 1
        t_list.append(t)
        n_list.append(n)
    return np.array(t_list), np.array(n_list)


@njit
def on_grid(n0, lam, mu, t_grid, rng):
    """One Gillespie run, with N recorded at the times of t_grid (N is constant between events)."""
    out = np.zeros(len(t_grid))
    n = n0
    t = 0.0
    k = 0
    while k < len(t_grid):
        if n == 0:
            break
        t_next = t - np.log(1 - rng.random()) / ((lam + mu) * n)
        while k < len(t_grid) and t_grid[k] < t_next:
            out[k] = n
            k += 1
        t = t_next
        n += -1 if rng.random() * (lam + mu) < lam else 1
    return out


@njit
def extinction_times(n0, lam, mu, n_runs, rng):
    """Time until the last particle has disappeared, for n_runs independent runs."""
    out = np.empty(n_runs)
    for r in range(n_runs):
        n = n0
        t = 0.0
        while n > 0:
            t -= np.log(1 - rng.random()) / ((lam + mu) * n)
            n += -1 if rng.random() * (lam + mu) < lam else 1
        out[r] = t
    return out


def exact_mean(t, n0, lam, mu):
    """<N(t)> = N0 exp(-(lam - mu) t), solution of d<N>/dt = (mu - lam) <N>."""
    return n0 * np.exp(-(lam - mu) * t)


def exact_std(t, n0, lam, mu):
    """Standard deviation of N(t) for the linear birth-death process started from N0."""
    g = lam - mu
    return np.sqrt(n0 * (lam + mu) / g * np.exp(-g * t) * (1 - np.exp(-g * t)))


def extinction_cdf(t, n0, lam, mu):
    """P(T_ext <= t) = P(N(t) = 0) = p0(t)^N0, with p0 the extinction probability of one particle."""
    e = np.exp(-(lam - mu) * t)
    return (lam * (1 - e) / (lam - mu * e))**n0


def plot_trajectories(ax, runs, means, stds, t_grid, n0_list, lam, mu):
    """Gillespie trajectories (thin), ensemble mean +- std (markers) and the deterministic solution (black)."""
    for n0, col in zip(n0_list, [KUL_BLUES[2], KUL_BLUES[0]]):
        for t, n in runs[n0]:
            ax.step(t, np.maximum(n, 0.5), where="post", color=col, lw=0.5, alpha=0.7)
        sel = slice(None, None, 4)
        ax.errorbar(t_grid[sel], means[n0][sel], stds[n0][sel], fmt="o", ms=2.5, color=col, lw=0.8,
                    label=rf"$N_0 = {n0}$: mean $\pm$ std of runs")
        ax.plot(t_grid, exact_mean(t_grid, n0, lam, mu), "k-", lw=0.8)
    ax.plot([], [], "k-", lw=0.8, label=r"$N_0 e^{-(\lambda-\mu)t}$")
    ax.set_yscale("log")
    ax.set_ylim(0.8, 2e4)
    ax.set_xlabel("time $t$")
    ax.set_ylabel("number of particles $N(t)$")
    ax.legend(frameon=False, fontsize=7)


def plot_extinction(ax, T, n0, lam, mu):
    """Histogram of the extinction times with the exact density d/dt P(T <= t)."""
    counts, edges = np.histogram(T, bins=60, range=(0, T.max()))
    centers = 0.5 * (edges[1:] + edges[:-1])
    width = np.diff(edges)
    ax.errorbar(centers, counts / (len(T) * width), np.sqrt(counts) / (len(T) * width), fmt="o", ms=2.5, lw=0.8,
                color=KUL_BLUES[1], label=f"Gillespie, {len(T):,} runs")
    t = np.linspace(1e-3, T.max(), 500)
    dens = np.gradient(extinction_cdf(t, n0, lam, mu), t)
    ax.plot(t, dens, "k-", lw=1, label="exact density")
    ax.axvline(np.log(n0) / (lam - mu), color="k", ls="--", lw=0.8, label=r"$\ln N_0/(\lambda-\mu)$")
    ax.set_xlabel("extinction time $T$")
    ax.set_ylabel("probability density")
    ax.legend(frameon=False, fontsize=7)
