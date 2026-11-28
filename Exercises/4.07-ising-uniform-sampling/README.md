# 4.7 — Ising model: uniform sampling

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| ✅ yes | simulation | [p. 36–39](../../Coursenotes/monte_carlo_2025.pdf#page=36) | ✅ done (in report) |

## Question

2D Ising model on an $N\times N$ square lattice with periodic boundary conditions,
$s_i = \pm 1$, energy $E = -J\sum_{\langle ij\rangle} s_i s_j$ with $J = 1$ (nearest neighbours).
Energy per bond $e = E/2N^2 \in [-1, 1]$. The aim is to show that sampling all
configurations uniformly is very inefficient.

- **Uniform sampling:** repeatedly generate a random configuration, compute $E$, store/histogram it.
- **Boltzmann sampling with hit-and-miss:** generate a random configuration, compute $E$,
  draw $r\sim U[0,1]$, keep $E$ if $r \le \exp(-\beta(E-E_0))$ with $E_0 = -2N^2$ the ground-state energy.
  At $\beta = 0$ this reduces to uniform sampling.
- **Reweighting:** from the uniform histogram $P(E)$, obtain $P_T(E) \propto e^{-E/T}P(E)$.

**Sub-questions**

- [x] (0) Which configuration has $e = +1$? (asked in the text)
- [x] (a) For $N = 16$, histogram $e$ with uniform sampling ($10^4$–$10^5$ samples).
- [x] (b) Hit-and-miss at $T = 10^5,\ 10^3,\ 10^2,\ 10$ ($k_B = 1$): fraction of hits over the total number of generated configurations for each $T$. Conclude that hit-and-miss performs very poorly.
- [x] (c) Reweighting: plot $P_T(E)$ for $T = 10^5,\ 10^3,\ 10,\ 2$. Is this a reasonable method? (Compare later with Metropolis in [4.8](../4.08-ising-metropolis/).)

## Relevant topics

- Why simple sampling fails: the Boltzmann weight concentrates on an exponentially small part of configuration space — [Ch. 2 intro, p. 6](../../Coursenotes/monte_carlo_2025.pdf#page=6)
- Ising model, ground states, $T_c$ — [App. A, p. 49](../../Coursenotes/monte_carlo_2025.pdf#page=49)
- Hit-and-miss ([4.1](../4.01-non-uniform-random-numbers/)), histogram reweighting
- Periodic boundary conditions (careful with `mod` of negative numbers)

## Course material

- Problem statement: [notes p. 36](../../Coursenotes/monte_carlo_2025.pdf#page=36)
- Fig. 13 (periodic boundary conditions): [p. 38](../../Coursenotes/monte_carlo_2025.pdf#page=38)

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

- Histogram of $e$ from uniform sampling (state $N$, number of samples, bins); compare with a Gaussian of width $\sim 1/N$.
- Table of hit fractions vs. $T$.
- Reweighted histograms for the four temperatures, and a discussion of where they become unreliable (no samples at low $E$).

## Implementation notes

- Vectorize: energy via `np.roll` on the whole lattice; generate many configurations at once.
- For reweighting, work in log space ($\log P + (-E/T)$, subtract the max) to avoid overflow.

## Possible exam questions

- *Why is uniform sampling hopeless at low $T$? Probability of hitting the ground state?* There are $2^{N^2}$ configurations and only 2 ground
  states: $P = 2^{1-N^2} \approx 10^{-77}$ for $N = 16$. The Boltzmann weight concentrates on energies $\sim 20\sigma$ away from where uniform
  samples fall ($\sigma_e = 1/\sqrt2N$), so the hit fraction is $e^{\beta E_0}Z/2^{N^2}$, $7.7\times10^{-22}$ already at $T = 10$.
- *When does reweighting work, and why does it fail at $T = 2$?* It works while the reweighted distribution overlaps the sampled one
  (effective sample size $n_\text{eff} = (\sum w)^2/\sum w^2$ large). At $T = 2$ the true $\langle e\rangle = -0.873$ lies far outside the
  sampled range ($e \ge -0.195$): $n_\text{eff} = 11$ and the result piles up in the lowest sampled bin. It works for $N = 4$, where all energies are sampled.
- *Configuration with $e = +1$?* The checkerboard (antiferromagnet), all bonds unsatisfied; exists for even $N$ with periodic boundaries.

## Results & notes

$N = 16$, $10^6$ uniform configurations, `SEED = 1`. Exact values: Kaufman's $\ln Z$ for the finite periodic lattice (`ising_log_z`),
checked against enumeration of all $2^{16}$ states of $4\times4$ (equal to 12 digits).

- (0) $e = +1$: checkerboard (check: `ising_energy(checker)/2N^2 = 1.0`).
- (a) $\langle e\rangle = -0.00002 \pm 0.00004$, $\sigma_e = 0.04422$ (expected $1/\sqrt2N = 0.04419$). 52 distinct values, lowest sampled $e = -0.195$.
- (b) Hit fractions (binomial error) vs. exact:

  | $T$ | hits | fraction | exact |
  |---|---|---|---|
  | $10^5$ | 994 863 | $0.99486 \pm 0.00007$ | 0.99489 |
  | $10^3$ | 599 134 | $0.59913 \pm 0.00049$ | 0.59945 |
  | $10^2$ | 6 105 | $0.00611 \pm 0.00008$ | 0.00613 |
  | 10 | 0 | 0 | $7.7\times10^{-22}$ |

- (c) Reweighted $\langle e\rangle$ (error from 20 sub-samples) vs. exact: $T = 10^5$: $-0.00003 \pm 0.00003$ / $-0.00001$; $T = 10^3$: $-0.00103 \pm 0.00003$ / $-0.00100$;
  $T = 10$: $-0.1003 \pm 0.0006$ / $-0.1017$ (2.3σ, other seeds give −0.0997 to −0.1027); $T = 2$: $-0.193 \pm 0.002$ / $-0.873$ ($n_\text{eff} = 11$). Fails at $T = 2$.
  For $N = 4$ at $T = 2$: $-0.879$ vs. exact $-0.878$ (all energies sampled).
- Figure [`uniform_and_reweighted`](figures/uniform_and_reweighted.png). The $T = 2$ reweighted histogram is saved in `reweighted_N16.npz` for 4.8 (c).
