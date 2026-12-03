"""
4.5 — Stochastic matrices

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


def random_stochastic_matrix(n, rng):
    """Random n x n stochastic matrix: uniform entries, every column divided by its sum."""
    P = rng.random((n, n))
    return P / P.sum(axis=0)


def stationary_vector(P):
    """Eigenvector of P for the eigenvalue closest to 1, normalised to sum 1."""
    lam, vec = np.linalg.eig(P)
    k = np.argmin(np.abs(lam - 1))
    v = np.real(vec[:, k])
    return v / v.sum()


def plot_spectrum_and_convergence(eigs, eigs_cycle, n, dist, lam2, title=None):
    """Left: eigenvalues of many random stochastic matrices and of a cyclic permutation, with the unit circle.
    Right: distance ||P^n w - pi||_1 to the stationary vector against n, with |lambda_2|^n."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.7, 2.9), constrained_layout=True)   # text width
    phi = np.linspace(0, 2 * np.pi, 300)
    ax1.plot(np.cos(phi), np.sin(phi), "k-", lw=0.8, label="unit circle")
    ax1.plot(eigs.real, eigs.imag, ".", ms=2.5, color=KUL_BLUES[0], label="random stochastic matrices")
    ax1.plot(eigs_cycle.real, eigs_cycle.imag, "s", ms=5, mfc="none", color=KUL_BLUES[2], label="cyclic permutation")
    ax1.set_aspect("equal")
    ax1.set_xlabel(r"Re $\lambda$")
    ax1.set_ylabel(r"Im $\lambda$")
    ax1.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax2.semilogy(n, dist, "o", ms=4, color=KUL_BLUES[1], label=r"$\|P^n w - \pi\|_1$")
    ax2.semilogy(n, dist[0] * lam2**n, "k--", lw=1, label=rf"$\propto |\lambda_2|^n$, $|\lambda_2| = {lam2:.3f}$")
    ax2.set_xlabel("number of steps $n$")
    ax2.set_ylabel("distance to stationary vector")
    ax2.legend(frameon=False, fontsize=8)
    if title is not None:
        fig.suptitle(title, fontsize=9)
    return fig
