"""
4.8 — Metropolis algorithm for the Ising model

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


def random_spins(N, rng):
    """Random N x N configuration of +1 / -1 spins (infinite-temperature start)."""
    return (2 * rng.integers(0, 2, size=(N, N)) - 1).astype(np.int64)


def ising_energy(spins):
    """E = -sum over nearest-neighbour bonds of s_i s_j, periodic boundaries (every bond once)."""
    return -int(np.sum(spins * (np.roll(spins, -1, axis=0) + np.roll(spins, -1, axis=1))))


@njit
def metropolis(spins, beta, n_sweeps, rng):
    """Single-spin-flip Metropolis, n_sweeps sweeps of N^2 attempts each. Changes spins in place.
    Returns the total magnetization M and energy E after every sweep."""
    N = spins.shape[0]
    # dE = 2 s_i h with h the sum of the four neighbours, so dE is -8, -4, 0, 4 or 8.
    # Only dE = 4 and 8 need an exponential: store them once (index dE // 4).
    boltz = np.array([1.0, np.exp(-4 * beta), np.exp(-8 * beta)])
    M = spins.sum()
    E = 0
    for i in range(N):
        for j in range(N):
            E -= spins[i, j] * (spins[(i + 1) % N, j] + spins[i, (j + 1) % N])
    M_t = np.empty(n_sweeps, dtype=np.int64)
    E_t = np.empty(n_sweeps, dtype=np.int64)
    for sweep in range(n_sweeps):
        for _ in range(N * N):
            # int(u * N) is a uniform integer in 0 ... N-1 (much faster than rng.integers in numba)
            i = int(rng.random() * N)
            j = int(rng.random() * N)
            # index -1 wraps around to N - 1, so only i + 1 and j + 1 need the modulo
            h = spins[(i + 1) % N, j] + spins[i - 1, j] + spins[i, (j + 1) % N] + spins[i, j - 1]
            dE = 2 * spins[i, j] * h
            if dE <= 0 or rng.random() < boltz[dE // 4]:
                spins[i, j] = -spins[i, j]
                M += 2 * spins[i, j]
                E += dE
        M_t[sweep] = M
        E_t[sweep] = E
    return M_t, E_t


def exact_magnetization(T):
    """Onsager / Yang spontaneous magnetization of the infinite lattice (J = 1), zero above Tc."""
    x = 1 - np.sinh(2 / T)**-4
    return x**0.125 if x > 0 else 0.0


def ising_log_z(N, beta):
    """ln Z of the N x N periodic Ising model (J = 1), exact formula of Kaufman (1949); see 4.7."""
    K = beta
    l = np.arange(2 * N)
    c = np.cosh(2 * K) / np.tanh(2 * K) - np.cos(np.pi * l / N)
    gamma = np.arccosh(c)
    gamma[0] = 2 * K + np.log(np.tanh(K))
    odd, even = gamma[1::2], gamma[0::2]
    terms = [np.sum(np.log(2 * np.cosh(N * odd / 2))),
             np.sum(np.log(2 * np.sinh(N * odd / 2))),
             np.sum(np.log(2 * np.cosh(N * even / 2))),
             np.sum(np.log(2 * np.abs(np.sinh(N * even / 2))))]
    signs = np.array([1, 1, 1, np.prod(np.sign(even))])
    top = max(terms)
    total = np.sum(signs * np.exp(np.array(terms) - top))
    return np.log(0.5) + N * N / 2 * np.log(2 * np.sinh(2 * K)) + top + np.log(total)


def exact_energy_per_bond(N, T):
    """<e> = <E>/2N^2 = -(d ln Z / d beta) / 2N^2 for the finite N x N lattice."""
    beta = 1 / T
    h = 1e-4 * beta
    return -(ising_log_z(N, beta + h) - ising_log_z(N, beta - h)) / (2 * h) / (2 * N * N)


def blocking_error(f, B):
    """Standard error of the mean of the correlated series f, from blocks of B consecutive values."""
    n_blocks = len(f) // B
    block_means = f[:n_blocks * B].reshape(n_blocks, B).mean(axis=1)
    return block_means.std(ddof=1) / np.sqrt(n_blocks)


def autocorrelation(m, t_max):
    """chi(t) / chi(0) of the series m for t = 0 ... t_max (Eq. 100 of the notes), via FFT."""
    x = m - m.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:t_max + 1] / (n - np.arange(t_max + 1))
    return acf / acf[0]


def fit_tau(chi, lo=0.5, hi=0.05):
    """Correlation time from a straight-line fit of ln chi(t) over the range where lo > chi > hi.
    Skips the first steps (faster modes) and the noisy tail. Returns tau and the fit range."""
    t = np.arange(len(chi))
    t1 = np.argmax(chi < lo)
    t2 = max(np.argmax(chi < hi), t1 + 3)     # at least three points when chi decays within a few sweeps
    slope, _ = np.polyfit(t[t1:t2], np.log(chi[t1:t2]), 1)
    return -1 / slope, (t1, t2)


def energy_histogram(E, N):
    """Probability density of e = E/2N^2. E changes in steps of 4, so e has spacing 2/N^2."""
    vals, counts = np.unique(E, return_counts=True)
    return vals / (2 * N * N), counts / counts.sum() / (2 / N**2)


def plot_equilibration(ax, m_runs, highlight, m_exact, tau_eq):
    """|m| against sweeps for many runs from random starts (thin grey), a few highlighted."""
    t = np.arange(1, m_runs.shape[1] + 1)
    for m in m_runs:
        ax.plot(t, m, color="0.8", lw=0.3)
    for k, col in zip(highlight, KUL_BLUES):
        ax.plot(t, m_runs[k], color=col, lw=0.8)
    ax.axhline(m_exact, color="k", lw=1, label=f"exact $m(T) = {m_exact:.4f}$")
    ax.axvline(tau_eq, color="k", ls="--", lw=1, label=rf"median $\tau_{{eq}} = {tau_eq:.0f}$ sweeps")
    ax.set_xscale("log")
    ax.set_xlabel("MC time (sweeps)")
    ax.set_ylabel("$|m|$")
    ax.legend(frameon=False, fontsize=7, loc="center left")


def plot_energy_histograms(ax, hists, e_exact):
    """Energy-per-bond densities: hists is a dict {label: (e, density)}; e_exact holds the exact <e> values."""
    styles = [dict(color=KUL_BLUES[0]), dict(color=KUL_BLUES[2]), dict(color="k", ls=":")]
    for (label, (e, p)), st in zip(hists.items(), styles):
        ax.plot(e, p, lw=1, label=label, **st)
    for val in e_exact:
        ax.axvline(val, color="0.5", ls="--", lw=0.8)
    ax.set_xlabel("energy per bond $e = E/2N^2$")
    ax.set_ylabel("probability density")
    ax.legend(frameon=False, fontsize=7, loc="upper right")


def plot_autocorrelation(ax, chis, fits):
    """chi(t)/chi(0) on a log scale with the exponential fits. chis, fits are dicts {label: ...}."""
    for (label, chi), col in zip(chis.items(), [KUL_BLUES[2], "0.55", KUL_BLUES[0]]):
        tau, (t1, t2) = fits[label]
        t = np.arange(len(chi))
        ax.semilogy(t, chi, color=col, lw=1.2, label=label)
        ax.semilogy(t[t1:t2], np.exp(-(t[t1:t2] - t1) / tau) * chi[t1], "k--", lw=0.8)
    ax.set_ylim(1e-2, 1.1)
    ax.set_xlim(0, 1500)
    ax.set_xlabel("time difference $t$ (sweeps)")
    ax.set_ylabel(r"$\chi(t)/\chi(0)$ of $|m|$")
    ax.legend(frameon=False, fontsize=7)


def plot_tau_vs_N(ax, sizes, tau_c, err_c, tau_2, err_2, z, A):
    """Correlation time against lattice size at Tc and at T = 2, with the fit tau = A N^z."""
    ax.errorbar(sizes, tau_c, err_c, fmt="o", ms=4, capsize=2, color=KUL_BLUES[1], label=r"$T = T_c$")
    ax.errorbar(sizes, tau_2, err_2, fmt="s", ms=4, capsize=2, color=KUL_BLUES[0], label="$T = 2$")
    n = np.geomspace(sizes[0], sizes[-1], 50)
    ax.plot(n, A * n**z, "k--", lw=1, label=rf"fit $\tau = A N^z$, $z = {z:.2f}$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("lattice size $N$")
    ax.set_ylabel(r"correlation time $\tau$ (sweeps)")
    ax.legend(frameon=False, fontsize=7)
