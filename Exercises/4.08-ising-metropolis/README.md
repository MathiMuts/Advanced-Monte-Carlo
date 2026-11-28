# 4.8 — Metropolis algorithm for the Ising model

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| ✅ yes | simulation | [p. 39–41](../../Coursenotes/monte_carlo_2025.pdf#page=39) | ✅ done (in report) |

## Question

Single-spin-flip Metropolis on an $N\times N$ Ising lattice with periodic boundaries,
starting from a random configuration:

1. Pick a spin $s_i$ at random.
2. Compute $\Delta E = E_\text{fin} - E_\text{in}$ for flipping $s_i\to -s_i$.
3. Flip if $\Delta E \le 0$, or if $r \le \exp(-\Delta E/k_BT)$ with $r\sim U[0,1]$.
4. Repeat ($\sim 10^6$–$10^8$ steps). One **sweep** = $N^2$ attempted steps.

Observables: magnetization per spin $m = \frac{1}{N^2}\sum_i s_i$, energy, and the
time autocorrelation

$$\chi(t) = \frac{1}{t_f}\sum_{s=\tau_{eq}}^{\tau_{eq}+t_f}\big[m(s)-\langle m\rangle\big]\big[m(s+t)-\langle m\rangle\big] \sim e^{-t/\tau}.$$

Exact spontaneous magnetization: $m(T) = \left[1-\sinh^{-4}(2J/T)\right]^{1/8}$ for $T<T_c = 2/\ln(1+\sqrt2)\approx 2.269$.

**Sub-questions**

- [x] (a) $T = 2$, $N = 50$: plot $m$ vs. MC time (cf. Fig. 3 of the notes) and compare $\langle m\rangle$ with the exact value.
- [x] (b) Estimate the equilibration time $\tau_{eq}$ from the plot.
- [x] (c) Energy histogram at $T = 2$ (sampling after $\tau_{eq}$); compare with the reweighting result of [4.7](../4.07-ising-uniform-sampling/).
- [x] (d) $N = 50$, $T = 2.2$: compute $\chi(t)$ (per sweep), normalized by $\chi(0)$.
- [x] (e) Determine the correlation time $\tau$ from $\chi(t)\sim e^{-t/\tau}$.
- [x] (f) *Optional:* at $T = T_c$, compute $\tau$ for $N = 5, 10, 25$; show critical slowing down (growth with $N$, much larger than at $T=2$) and fit $\tau\sim N^z$ to estimate $z$.

## Relevant topics

- Metropolis algorithm — [§2.4, p. 10](../../Coursenotes/monte_carlo_2025.pdf#page=10)
- Equilibration — [§2.5, p. 11](../../Coursenotes/monte_carlo_2025.pdf#page=11) (Fig. 3)
- Correlation time, error estimation for correlated data — [§2.6, p. 12](../../Coursenotes/monte_carlo_2025.pdf#page=12)
- Critical slowing down, dynamical exponent $z$ — [§2.7, p. 16](../../Coursenotes/monte_carlo_2025.pdf#page=16)
- (Contrast: Wolff cluster algorithm — [§2.8, p. 17](../../Coursenotes/monte_carlo_2025.pdf#page=17))
- Ising model, exact results — [App. A, p. 49](../../Coursenotes/monte_carlo_2025.pdf#page=49)

## Course material

- Problem statement: [notes p. 39](../../Coursenotes/monte_carlo_2025.pdf#page=39)
- "Some interesting tricks" (precomputed exponentials, local $\Delta E$, temperature annealing): [p. 41](../../Coursenotes/monte_carlo_2025.pdf#page=41)

## Files

| File | Content |
|---|---|
| [`functions.py`](functions.py) | Long functions: samplers, simulations, analysis and plotting helpers (`save_figure`, `KUL_BLUES`). |
| [`code.ipynb`](code.ipynb) | Runs the functions: parameters, data, figures and numbers for the report, one section per sub-question. |
| [`figures/`](figures/) | Saved plots (`.png` + `.pdf`) used in the report. |

The module is called `functions.py` and not `code.py`, because a `code.py` would hide
Python's built-in `code` module, which IPython/Jupyter need. Thanks to
`%autoreload 2`, edits to `functions.py` are picked up by the notebook without a kernel restart.

## Deliverables for the report

- $m(t)$ for a few independent runs at $T=2$, with the exact value as a horizontal line; $\tau_{eq}$ marked.
- Energy histogram at $T=2$ vs. reweighted histogram from 4.7.
- $\chi(t)/\chi(0)$ on a log scale with exponential fit and $\tau$ (with uncertainty).
- (Optional) $\tau$ vs. $N$ log–log at $T_c$ with fitted $z$ (literature $z\approx 2.17$ for Metropolis).

## Implementation notes

- Only $\Delta E \in \{-8,-4,0,4,8\}$ ($J=1$): precompute $e^{-\beta\Delta E}$ for $\Delta E>0$ (how many values? — asked in the notes).
- Use `numba` for the inner loop; measure once per sweep.
- At $T<T_c$ on a finite lattice $m$ can flip sign: use $|m|$ when comparing with the exact value.

## Possible exam questions

- *Prove that the Metropolis acceptance satisfies detailed balance.* With symmetric selection $g(\mu\to\nu) = g(\nu\to\mu) = 1/N^2$ and
  $A = \min(1, e^{-\beta\Delta E})$: if $E_\nu > E_\mu$, $A(\mu\to\nu)/A(\nu\to\mu) = e^{-\beta(E_\nu-E_\mu)}/1 = p_\nu/p_\mu$; the other case is the same with roles swapped.
- *Why does $\tau$ diverge at $T_c$, and how does Wolff solve it?* $\xi$ diverges, and single-spin flips have to move domain walls of
  clusters of size $\xi$ by diffusion: $\tau \sim \xi^z$, on a finite lattice $\tau \sim N^z$ with $z \approx 2.17$. Wolff flips whole clusters
  (built with $p = 1 - e^{-2\beta J}$), so large correlated regions change in one step: $z \approx 0.25$.
- *How does $\tau$ enter the error of $\langle m\rangle$?* $\sigma_{\langle m\rangle} = \sqrt{2\tau_\text{int}/n}\,\sigma_m$ for $n$ measurements
  (Eq. 41 of the notes: $\sqrt{(1+2\tau/\Delta T)/(n-1)}$); only $n/2\tau_\text{int}$ measurements are independent.
- *How many exponentials are needed?* $\Delta E \in \{-8,-4,0,4,8\}$, only $\Delta E = 4$ and 8 need $e^{-\beta\Delta E}$: two values.
- *Why $|m|$?* On a finite lattice the system tunnels between $+m$ and $-m$, so $\langle m\rangle = 0$; $|m|$ estimates the spontaneous magnetization.

## Results & notes

Numba Metropolis (`metropolis`), 11–16 ns per attempted flip. `SEED = 1`, $10^4$ sweeps discarded before every measurement.

- (a) $T = 2$, $N = 50$, $2\times10^5$ sweeps: $\langle|m|\rangle = 0.91160 \pm 0.00022$ (blocking, $B = 10^4$) vs. exact 0.91132 (+1.3σ).
  Blocked error / naive error = 5.6, so $2\tau_\text{int} \approx 31$ sweeps. $\sigma_{|m|} = 0.017$.
- (b) 40 runs from random configurations: $\tau_\text{eq}$ (first sweep with $|m| > \langle|m|\rangle - \sigma = 0.894$): median 672,
  10 % / 90 % quantiles 245 / 2260, max 4577 sweeps (that run sits near $|m| \approx 0.2$ for thousands of sweeps: stripe state).
- (c) $\langle e\rangle$ per bond: $N = 50$: $-0.87301 \pm 0.00015$ vs. Kaufman $-0.87278$ (−1.5σ); $N = 16$: $-0.87283 \pm 0.00033$ vs. $-0.87277$ (−0.2σ).
  $\sigma_e = 0.017$ ($N = 50$), $0.053$ ($N = 16$). Reweighting from 4.7 gives $-0.19$: completely wrong ([`magnetization_energy`](figures/magnetization_energy.png)).
- (d, e) $T = 2.2$, $N = 50$, $10^6$ sweeps: $\langle|m|\rangle = 0.7867 \pm 0.0010$ (infinite lattice 0.7848). Exponential fit of $\chi(t)$
  where $0.5 > \chi > 0.05$: $\tau = 154 \pm 25$ sweeps (error: fit in 10 separate parts), $\tau_\text{int} = 105$.
- (f) $\tau$ of $|m|$ (sweeps), $10^6$ sweeps at $T_c$, $2\times10^5$ at $T = 2$ (ordered start, to avoid stripe states):

  | $N$ | 5 | 10 | 25 | 50 | 100 |
  |---|---|---|---|---|---|
  | $T_c$ | $4.2 \pm 0.1$ | $16.4 \pm 0.8$ | $119 \pm 13$ | $490 \pm 80$ | $2900 \pm 900$ |
  | $T = 2$ | $3.6 \pm 0.2$ | $8.9 \pm 1.4$ | $14 \pm 2$ | $11.7 \pm 1.3$ | $15 \pm 6$ |

  $z = 2.06 \pm 0.04$ (all sizes), $2.20 \pm 0.20$ ($N \ge 25$); literature 2.17. Ratio $\tau(T_c)/\tau(2)$ = 190 at $N = 100$ ([`autocorrelation`](figures/autocorrelation.png)).
- Notes: a first version of (f) computed $\chi(t)$ only to $t = 3000$, too short for $N = 100$ ($\tau \approx 2000$), and started the
  $T = 2$ runs from random states, so the $N = 100$ run was stuck in a stripe state. Fixed: $t_\text{max} = 15000$, ordered start at $T = 2$.
