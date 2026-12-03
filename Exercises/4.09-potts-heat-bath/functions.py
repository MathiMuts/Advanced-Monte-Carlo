"""
4.9 — Heat bath algorithm for the Potts model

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


def random_spins(N, q, rng):
    """Random N x N Potts configuration, every site uniform in 0 ... q-1."""
    return rng.integers(0, q, size=(N, N))


def potts_energy(spins):
    """E = -sum over nearest-neighbour bonds of delta(s_i, s_j), periodic boundaries (every bond once)."""
    return -int(np.sum(spins == np.roll(spins, -1, axis=0)) + np.sum(spins == np.roll(spins, -1, axis=1)))


@njit
def heat_bath(spins, q, beta, n_sweeps, rng):
    """Heat-bath sweeps: pick a site, give it value m with probability exp(-beta E_m) / sum_m' exp(-beta E_m').
    Returns the energy E after every sweep."""
    N = spins.shape[0]
    # E_m = -(number of neighbours equal to m) + const, and that number is 0 ... 4: only 5 weights exist
    boltz = np.exp(beta * np.arange(5))
    n_equal = np.zeros(q, dtype=np.int64)
    weights = np.empty(q)
    E = 0
    for i in range(N):
        for j in range(N):
            E -= (spins[i, j] == spins[(i + 1) % N, j]) + (spins[i, j] == spins[i, (j + 1) % N])
    E_t = np.empty(n_sweeps, dtype=np.int64)
    for sweep in range(n_sweeps):
        for _ in range(N * N):
            i = int(rng.random() * N)
            j = int(rng.random() * N)
            nb = (spins[(i + 1) % N, j], spins[i - 1, j], spins[i, (j + 1) % N], spins[i, j - 1])
            for v in nb:
                n_equal[v] += 1
            total = 0.0
            for m in range(q):
                weights[m] = boltz[n_equal[m]]
                total += weights[m]
            # choose the new value m from the cumulative weights
            r = rng.random() * total
            new = 0
            cum = weights[0]
            while cum < r and new < q - 1:
                new += 1
                cum += weights[new]
            E -= n_equal[new] - n_equal[spins[i, j]]
            spins[i, j] = new
            for v in nb:
                n_equal[v] = 0
        E_t[sweep] = E
    return E_t


@njit
def metropolis(spins, q, beta, n_sweeps, rng):
    """Metropolis sweeps: propose one of the q-1 other values uniformly, accept with min(1, exp(-beta dE)).
    Returns the energy E after every sweep."""
    N = spins.shape[0]
    boltz = np.exp(-beta * np.arange(5))      # dE = n_old - n_new is an integer between -4 and 4
    E = 0
    for i in range(N):
        for j in range(N):
            E -= (spins[i, j] == spins[(i + 1) % N, j]) + (spins[i, j] == spins[i, (j + 1) % N])
    E_t = np.empty(n_sweeps, dtype=np.int64)
    for sweep in range(n_sweeps):
        for _ in range(N * N):
            i = int(rng.random() * N)
            j = int(rng.random() * N)
            old = spins[i, j]
            new = (old + 1 + int(rng.random() * (q - 1))) % q
            n_old = 0
            n_new = 0
            for v in (spins[(i + 1) % N, j], spins[i - 1, j], spins[i, (j + 1) % N], spins[i, j - 1]):
                n_old += v == old
                n_new += v == new
            dE = n_old - n_new
            if dE <= 0 or rng.random() < boltz[dE]:
                spins[i, j] = new
                E += dE
        E_t[sweep] = E
    return E_t


def ising_energy_per_spin(T):
    """Exact (Onsager) internal energy per spin of the infinite Ising model, J = 1."""
    from scipy.special import ellipk
    K = 1 / T
    k = 2 * np.sinh(2 * K) / np.cosh(2 * K)**2
    return -1 / np.tanh(2 * K) * (1 + 2 / np.pi * (2 * np.tanh(2 * K)**2 - 1) * ellipk(k**2))


def plot_energy_vs_time(ax, curves, e_eq, tau_eq):
    """Energy per spin against sweeps (log axis). curves is a dict {label: (mean, single run)}."""
    t = np.arange(1, len(next(iter(curves.values()))[0]) + 1)
    for (label, (mean, single)), col in zip(curves.items(), [KUL_BLUES[0], KUL_BLUES[2]]):
        ax.plot(t, single, color=col, lw=0.4, alpha=0.6)
        ax.plot(t, mean, color=col, lw=1.6, label=label)
        ax.axvline(tau_eq[label], color=col, ls="--", lw=1)
    ax.axhline(e_eq, color="k", lw=0.8, label=rf"equilibrium $\langle e\rangle = {e_eq:.3f}$")
    ax.set_xscale("log")
    ax.set_xlabel("MC time (sweeps)")
    ax.set_ylabel("energy per spin $e = E/N^2$")
    ax.legend(frameon=False, fontsize=7)


def plot_snapshot(ax, spins, q, title):
    """Image of a Potts configuration, one colour per value."""
    ax.imshow(spins, cmap="tab10", vmin=-0.5, vmax=q - 0.5, interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(title, fontsize=8)


def plot_energy_vs_T(ax, T, e_ordered, e_random, err_ordered, err_random, Tc):
    """Heat-bath <e>(T) from an ordered and from a random start, with the exact Tc."""
    ax.errorbar(T, e_ordered, err_ordered, fmt="o-", ms=3, lw=0.8, color=KUL_BLUES[2], label="ordered start")
    ax.errorbar(T, e_random, err_random, fmt="s-", ms=3, lw=0.8, color=KUL_BLUES[0], label="random start")
    ax.axvline(Tc, color="k", ls="--", lw=1, label=rf"$T_c = 1/\ln(1+\sqrt{{q}}) = {Tc:.4f}$")
    ax.set_xlabel("temperature $T$")
    ax.set_ylabel(r"$\langle e\rangle$ per spin")
    ax.legend(frameon=False, fontsize=7, loc="lower right")
