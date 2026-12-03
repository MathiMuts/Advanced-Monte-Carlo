"""
4.7 — Ising model: uniform sampling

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


def ising_energy(spins):
    """E = -sum over nearest-neighbour bonds of s_i s_j, periodic boundaries.
    spins has shape (..., N, N); every bond is counted once (right and down neighbour)."""
    right = np.roll(spins, -1, axis=-1)
    down = np.roll(spins, -1, axis=-2)
    return -np.sum(spins * (right + down), axis=(-2, -1), dtype=np.int64)


def uniform_energies(N, n_samples, rng, chunk=20_000):
    """Energies of n_samples configurations drawn uniformly (every spin +1 or -1 with probability 1/2)."""
    E = []
    for start in range(0, n_samples, chunk):
        n = min(chunk, n_samples - start)
        spins = 2 * rng.integers(0, 2, size=(n, N, N), dtype=np.int8) - 1
        E.append(ising_energy(spins))
    return np.concatenate(E)


def hit_and_miss(E, T, E0, rng):
    """Keep each energy with probability exp(-(E - E0)/T). Returns the kept energies."""
    keep = rng.random(len(E)) <= np.exp(-(E - E0) / T)
    return E[keep]


def reweight(E_values, counts, T):
    """P_T(E) proportional to exp(-E/T) P(E), normalised. Done in log space to avoid overflow."""
    logw = np.log(counts) - E_values / T
    w = np.exp(logw - logw.max())
    return w / w.sum()


def all_energies(N):
    """Energies of all 2^(N^2) configurations (only for small N, e.g. N = 4)."""
    n = N * N
    codes = np.arange(2**n)
    spins = (2 * ((codes[:, None] >> np.arange(n)) & 1) - 1).reshape(-1, N, N)
    return ising_energy(spins)


def ising_log_z(N, beta):
    """ln Z of the N x N periodic Ising model (J = 1), exact formula of Kaufman (1949).

    Z = 1/2 (2 sinh 2K)^(N^2/2) (Z1 + Z2 + Z3 + Z4), with products over cosh/sinh(N gamma_l / 2) and
    cosh gamma_l = cosh 2K coth 2K - cos(pi l / N). gamma_0 = 2K + ln tanh K can be negative (T > Tc).
    """
    K = beta
    l = np.arange(2 * N)
    c = np.cosh(2 * K) / np.tanh(2 * K) - np.cos(np.pi * l / N)
    gamma = np.arccosh(c)
    gamma[0] = 2 * K + np.log(np.tanh(K))
    odd, even = gamma[1::2], gamma[0::2]
    # ln of each of the four products; Z4 can be negative through sinh(N gamma_0 / 2)
    terms = [np.sum(np.log(2 * np.cosh(N * odd / 2))),
             np.sum(np.log(2 * np.sinh(N * odd / 2))),
             np.sum(np.log(2 * np.cosh(N * even / 2))),
             np.sum(np.log(2 * np.abs(np.sinh(N * even / 2))))]
    signs = np.array([1, 1, 1, np.prod(np.sign(even))])
    top = max(terms)
    total = np.sum(signs * np.exp(np.array(terms) - top))
    return np.log(0.5) + N * N / 2 * np.log(2 * np.sinh(2 * K)) + top + np.log(total)


def exact_energy_per_bond(N, T):
    """<e> = <E> / 2N^2 from -d ln Z / d beta (central difference, relative step)."""
    beta = 1 / T
    h = 1e-4 * beta
    dlnz = (ising_log_z(N, beta + h) - ising_log_z(N, beta - h)) / (2 * h)
    return -dlnz / (2 * N * N)


def plot_uniform_histogram(ax, e_values, prob, N, n_samples):
    """Histogram of e = E/2N^2 from uniform sampling with the Gaussian of variance 1/(2N^2)."""
    de = e_values[1] - e_values[0]
    ax.bar(e_values, prob / de, width=de, color=KUL_BLUES[0], label=f"uniform sampling, {n_samples:,} samples")
    sigma = 1 / (np.sqrt(2) * N)
    x = np.linspace(-4 * sigma, 4 * sigma, 300)
    ax.plot(x, np.exp(-x**2 / (2 * sigma**2)) / np.sqrt(2 * np.pi * sigma**2), "k--", lw=1,
            label=rf"Gaussian, $\sigma = 1/(\sqrt{{2}}N) = {sigma:.4f}$")
    ax.set_xlabel("energy per bond $e = E/2N^2$")
    ax.set_ylabel("probability density")
    ax.set_ylim(0, 1.4 * ax.get_ylim()[1])   # room for the legend above the peak
    ax.legend(frameon=False, fontsize=7, loc="upper left")


def plot_reweighted(ax, e_values, histograms, e_exact):
    """Reweighted distributions P_T(e) (one per T), with the exact <e>_T as vertical lines."""
    colors = [KUL_BLUES[0], KUL_BLUES[1], KUL_BLUES[2], "k"]
    for (T, p), col in zip(histograms.items(), colors):
        ax.plot(e_values, p, "o-", ms=2.5, lw=0.8, color=col, label=f"$T = {T:g}$")
        ax.axvline(e_exact[T], color=col, ls=":", lw=1)
    ax.set_xlabel("energy per bond $e = E/2N^2$")
    ax.set_ylabel(r"reweighted $P_T(e)$")
    ax.legend(frameon=False, fontsize=7, loc="upper center",   # empty region between the T = 2 lines
              title=r"dotted: exact $\langle e\rangle_T$", title_fontsize=7)
