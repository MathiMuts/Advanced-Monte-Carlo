"""
4.6 — Detailed balance

Long functions for this exercise (samplers, simulations, analysis, plotting helpers).
They are imported and run in code.ipynb, which keeps the data and figures.
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
# from numba import njit   # uncomment for hot loops (lattice / particle updates)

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


def cycle_matrix(a, b, c):
    """Stochastic matrix of the cycle 1 -> 2 -> 3 -> 1 with jump probabilities a, b, c (columns = from-state)."""
    return np.array([[1 - a, 0, c],
                     [a, 1 - b, 0],
                     [0, b, 1 - c]])


def boltzmann_rates(E, beta, c0):
    """Rates a, b, c = c0 exp(beta (E_i - E_3)): then a p_1 = b p_2 = c p_3 for the Boltzmann p_i."""
    return c0 * np.exp(beta * (np.asarray(E) - E[2]))


def simulate_chain(P, n_steps, rng, start=0):
    """Run the Markov chain with transition matrix P; returns the visited states."""
    cum = np.cumsum(P, axis=0)          # column j: cumulative probabilities to go from j to 0, 1, 2
    u = rng.random(n_steps)
    states = np.empty(n_steps, dtype=int)
    s = start
    for t in range(n_steps):
        s = np.searchsorted(cum[:, s], u[t], side="right")
        states[t] = s
    return states
