"""
4.13 — Monte Carlo in continuous time for a persistent random walk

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
def first_passage_brute(eps, target, t_max, rng):
    """Brute force: every time step stay (1 - 2 eps) or jump to x - 1 / x + 1 (eps each).
    Returns the first time at which x = target, or -1 if it is not reached before t_max."""
    x = 0
    for t in range(1, t_max + 1):
        u = rng.random()
        if u < eps:
            x -= 1
        elif u < 2 * eps:
            x += 1
        if x == target:
            return t
    return -1


@njit
def geometric(eps, rng):
    """Stay k = 1, 2, ... with P(k) = (1 - 2 eps)^(k-1) 2 eps, by inversion of the CDF (as in 4.1):
    ln(1 - u) / ln(1 - 2 eps) is exponential, and its integer part + 1 is geometric."""
    return int(np.log(1 - rng.random()) / np.log(1 - 2 * eps)) + 1


@njit
def first_passage_continuous(eps, target, t_max, rng, exact):
    """Continuous-time version: only the jumps are simulated, left or right with probability 1/2.
    exact=True: the time on a site is drawn from the geometric distribution P(k) = (1 - 2 eps)^(k-1) 2 eps,
    the exact waiting time of the brute-force walk. exact=False: every jump adds the mean <dt> = 1 / (2 eps)."""
    x = 0
    t = 0
    mean_wait = 1 / (2 * eps)
    while t <= t_max:
        t += geometric(eps, rng) if exact else mean_wait
        x += 1 if rng.random() < 0.5 else -1
        if x == target:
            return t if t <= t_max else -1
    return -1


@njit
def run_many(method, n_runs, eps, target, t_max, rng):
    """First-passage times of n_runs walkers. method 0 = brute force, 1 = continuous exact, 2 = continuous mean."""
    out = np.empty(n_runs)
    for k in range(n_runs):
        if method == 0:
            out[k] = first_passage_brute(eps, target, t_max, rng)
        else:
            out[k] = first_passage_continuous(eps, target, t_max, rng, method == 1)
    return out


@njit
def walk_brute(eps, t_end, rng):
    """Brute-force walk up to time t_end; returns the final position (used for the timing of (b))."""
    x = 0
    for t in range(t_end):
        u = rng.random()
        if u < eps:
            x -= 1
        elif u < 2 * eps:
            x += 1
    return x


@njit
def walk_continuous(eps, t_end, rng):
    """Continuous-time walk (geometric waiting times) up to time t_end; returns the final position."""
    x = 0
    t = geometric(eps, rng)
    while t <= t_end:
        x += 1 if rng.random() < 0.5 else -1
        t += geometric(eps, rng)
    return x


@njit
def waiting_times(eps, n_steps, rng):
    """Lengths of the stays on one site in a brute-force walk of n_steps steps."""
    out = []
    k = 0
    for _ in range(n_steps):
        k += 1
        if rng.random() < 2 * eps:
            out.append(k)
            k = 0
    return np.array(out)


def levy_density(t, a, D):
    """First-passage density to distance a for diffusion with coefficient D (Levy-Smirnov)."""
    return a / np.sqrt(4 * np.pi * D * t**3) * np.exp(-a**2 / (4 * D * t))


def plot_waiting_times(ax, waits, eps):
    """Histogram of the stays on a site against the geometric distribution."""
    k = np.arange(1, 400)
    counts = np.bincount(waits, minlength=400)[1:400] / len(waits)
    ax.semilogy(k[::4], counts[::4], "o", ms=2.5, color=KUL_BLUES[1], label="brute force (every 4th $k$)")
    ax.semilogy(k, (1 - 2 * eps)**(k - 1) * 2 * eps, "k-", lw=1, label=r"$(1-2\varepsilon)^{k-1}\,2\varepsilon$")
    ax.set_xlabel(r"time spent on one site $\Delta t = k$")
    ax.set_ylabel("probability")
    ax.legend(frameon=False, fontsize=7)


def plot_first_passage(ax, times, a, D, bins):
    """Log-binned densities of the first-passage times (dict {label: times}) against the Levy density."""
    centers = np.sqrt(bins[1:] * bins[:-1])
    styles = [dict(fmt="o", color=KUL_BLUES[0]), dict(fmt="s", color=KUL_BLUES[2], mfc="none"), dict(fmt="^", color="0.4", mfc="none")]
    for (label, t), st in zip(times.items(), styles):
        counts, _ = np.histogram(t[t > 0], bins)
        dens = counts / (len(t) * np.diff(bins))
        ax.errorbar(centers, dens, np.sqrt(counts) / (len(t) * np.diff(bins)), ms=3.5, lw=0.8, label=label, **st)
    tt = np.geomspace(bins[0], bins[-1], 300)
    ax.plot(tt, levy_density(tt, a, D), "k-", lw=1, label="diffusion, $D = \\varepsilon$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(3e-10, 1e-4)
    ax.set_xlabel(r"first-passage time $T$ to $x = 20$")
    ax.set_ylabel("probability density")
    ax.legend(frameon=False, fontsize=7)
