# 4.9 — Heat bath algorithm for the Potts model

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| 🔶 at least one of 4.9 / 4.10 / 4.11 | analytical + simulation | [p. 41–42](../../Coursenotes/monte_carlo_2025.pdf#page=41) | ✅ done (in report) |

## Question

$q$-state Potts model: $s_i \in \{0, 1, \dots, q-1\}$, $E = -J\sum_{\langle ij\rangle}\delta_{s_is_j}$
(nearest neighbours, $J>0$). $q = 2$ is equivalent to Ising. For $q>2$ there is a transition
from an ordered ("ferromagnetic") phase to a disordered high-$T$ phase.

**Heat bath:** single-spin update. For spin $s_k$, let $E_m$ be the energy when $s_k = m$.
The selection probability to go from $\mu$ to $\nu$ (where $s_k = n$ in $\nu$) is

$$g(\mu\to\nu) = \frac{1}{M}\,\frac{e^{-\beta E_n}}{\sum_{m=0}^{q-1} e^{-\beta E_m}},$$

with $M$ the number of spins, and acceptance $A(\mu\to\nu) = 1$ always.
Compare with standard Metropolis for the Potts model (generalization of the Ising one).

**Sub-questions**

- [x] (a) Show that the heat bath transition probabilities satisfy detailed balance and ergodicity.
- [x] (b) $q = 10$, $T = 0.5$, $20\times 20$ lattice, periodic BCs, random initial configuration: determine the equilibration time for heat bath and Metropolis by plotting the internal energy vs. iterations. (Optional: other sizes, $T$, $q$.)
- [x] (c) Which algorithm converges fastest, and by how much?

## Relevant topics

- Heat bath algorithm — [§2.9, p. 19](../../Coursenotes/monte_carlo_2025.pdf#page=19)
- Detailed balance, ergodicity — [§2.2–2.3, p. 9](../../Coursenotes/monte_carlo_2025.pdf#page=9)
- Equilibration — [§2.5, p. 11](../../Coursenotes/monte_carlo_2025.pdf#page=11)
- Potts model and Ising mapping — [App. A, p. 49–50](../../Coursenotes/monte_carlo_2025.pdf#page=49)

## Course material

- Problem statement: [notes p. 41](../../Coursenotes/monte_carlo_2025.pdf#page=41)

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

- Proof for (a).
- $E(t)$ per spin vs. sweeps for both algorithms (several runs / averaged), with $\tau_{eq}$ indicated; quantitative speed-up (in sweeps *and* CPU time).

## Implementation notes

- Local energies only depend on the number of neighbours with each value ($0$–$4$): precompute Boltzmann factors.
- Metropolis for Potts: propose a new value uniformly among the other $q-1$ values.
- For $q=10$, the transition at $T_c = 1/\ln(1+\sqrt{q})\approx 0.70$ is first order; $T=0.5$ is in the ordered phase.

## Possible exam questions

- *Why is heat bath more efficient than Metropolis for large $q$?* Metropolis proposes one of $q-1$ values blindly; at low $T$ almost all of
  them lose neighbour bonds and are rejected. Heat bath samples the new value directly from its conditional Boltzmann distribution, so it
  picks the majority value of the neighbours at once. The gain grows with $q$ (here $5.3\times$ in sweeps for $q = 10$).
- *Is heat bath for $q = 2$ the same as Metropolis?* No. For Ising heat bath is Glauber dynamics, $A = e^{-\beta\Delta E}/(1+e^{-\beta\Delta E})$:
  a flip with $\Delta E = 0$ is accepted with probability 1/2 instead of 1, so it is slower than Metropolis.
- *Detailed balance of heat bath?* $P(\mu\to\nu)/P(\nu\to\mu) = e^{-\beta E_n}/e^{-\beta E_{n'}}$: the normalisation depends only on the neighbours, identical in both directions.

## Results & notes

Numba `heat_bath` and `metropolis` for the Potts model, $E = -\sum\delta_{s_is_j}$, $e = E/N^2$. `SEED = 1`.

- (a) Detailed balance and ergodicity: proof in the report. (The $1/qM$ of the notes cancels like $1/M$.)
- Code check $q = 2$ ↔ Ising: $e_\text{Potts}(T) = -1 + u_\text{Ising}(2T)/2$. $40\times40$, $2\times10^4$ sweeps after $2\times10^4$:
  $T = 0.9$: exact $-1.9297$, heat bath $-1.9297 \pm 0.0003$, Metropolis $-1.9294 \pm 0.0003$; $T = 1.0$: $-1.8728$ / $-1.8717 \pm 0.0007$ / $-1.8734 \pm 0.0004$;
  $T = 1.3$: $-1.5141$ / $-1.5138 \pm 0.0007$ / $-1.5146 \pm 0.0009$. All within 1.6σ.
- (b) $q = 10$, $T = 0.5$, $20\times20$, 200 runs per algorithm from random states, $10^4$ sweeps. Equilibrium (ordered start, $2\times10^4$ sweeps):
  $\langle e\rangle = -1.9864 \pm 0.0001$ (both), $\sigma_e = 0.012$. $\tau_\text{eq}$ = first sweep with $e \le -1.962$:
  heat bath median 202 (IQR 149–277), Metropolis 1060 (776–1646); 5/200 Metropolis runs still multi-domain after $10^4$ sweeps.
- (c) Speed-up of heat bath: $5.3 \pm 0.3$ in sweeps (bootstrap), about 3.6 in CPU time (heat bath 8.4 µs, Metropolis 5.7 µs per sweep; ±10 % between runs).
- $T_c$ check, $q = 10$, $40\times40$, 2000 + $10^4$ sweeps per $T$: ordered and random starts agree up to $T = 0.695$ and from 0.71 on,
  and differ at 0.700 ($-1.684$ / $-1.169$) and 0.705 (hysteresis of the first-order transition): $T_c \in [0.695, 0.71]$, exact 0.7012
  ([`potts`](figures/potts.png)).
