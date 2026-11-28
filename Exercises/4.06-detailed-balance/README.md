# 4.6 — Detailed balance

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| ✅ yes | analytical | [p. 36](../../Coursenotes/monte_carlo_2025.pdf#page=36) | ✅ done (in report) |

## Question

A system has three states with energies $E_1 < E_2 < E_3$. The only allowed transitions
are $1\to 2$, $2\to 3$ and $3\to 1$ (a cycle), or staying in the same state.

**Sub-questions**

- [x] (1) Assigning arbitrary rates to these transitions, write the $3\times 3$ stochastic matrix describing the process.
- [x] (2) Does this dynamics satisfy detailed balance? Is it ergodic?
- [x] (3) Show that the rates can be chosen such that the equilibrium distribution is Boltzmann, $p_i = e^{-\beta E_i}/Z$ with $Z = \sum_{i=1}^3 e^{-\beta E_i}$.

> Note from the notes: this is an example showing that detailed balance is **not a
> necessary** condition to obtain the Boltzmann distribution as equilibrium.

## Relevant topics

- Stochastic matrices and stationary vectors ([4.5](../4.05-stochastic-matrices/)) — [§2.1, p. 7](../../Coursenotes/monte_carlo_2025.pdf#page=7)
- Ergodicity — [§2.2, p. 9](../../Coursenotes/monte_carlo_2025.pdf#page=9)
- Detailed balance vs. global balance (stationarity) — [§2.3, p. 9](../../Coursenotes/monte_carlo_2025.pdf#page=9)

## Course material

- Problem statement: [notes p. 36](../../Coursenotes/monte_carlo_2025.pdf#page=36)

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

- The matrix, the argument for (2), and explicit rates for (3).
- Optional: numerical check — iterate $P^n w$ (or simulate the chain) and compare the stationary vector with $p_i$.

## Possible exam questions

- *Global balance vs. detailed balance?* Global balance (stationarity): $\sum_\nu P(\nu\to\mu)p_\nu = p_\mu$, total flow into each state
  equals the flow out. Detailed balance: $P(\mu\to\nu)p_\mu = P(\nu\to\mu)p_\nu$ for every pair; it implies global balance (sum over $\nu$) but not vice versa.
- *Why impose detailed balance anyway?* It is a local condition on each pair of moves, easy to satisfy by construction (Metropolis, heat bath),
  and it guarantees the right stationary distribution; global balance alone is hard to check for a general move set.
- *Non-zero current in steady state?* A non-equilibrium steady state: probability circulates ($1\to2\to3\to1$ here, $J = a p_1$), the time-reversed
  dynamics looks different. In true equilibrium (detailed balance) every pair has zero net current.

## Results & notes

$E = (0, 1, 2)$, $\beta = 1$, $c_0 = 0.5$, `SEED = 1`.

- (1) With $a = p(1\to2)$, $b = p(2\to3)$, $c = p(3\to1)$: $P = \begin{pmatrix}1-a&0&c\\a&1-b&0\\0&b&1-c\end{pmatrix}$.
- (2) Detailed balance between 1 and 2 needs $a p_1 = 0$: never satisfied. Ergodic for $a, b, c > 0$ (irreducible, aperiodic because of the diagonal).
  Stationarity only needs $a\pi_1 = b\pi_2 = c\pi_3 = J$. Equal rates give the uniform vector $(1/3, 1/3, 1/3)$.
- (3) $a = c_0e^{\beta(E_1-E_3)}$, $b = c_0e^{\beta(E_2-E_3)}$, $c = c_0$ (all $\le c_0 \le 1$) gives $a p_1 = b p_2 = c p_3$: Boltzmann is stationary.
  Here $a = 0.0677$, $b = 0.1839$, $c = 0.5$; $\|Pp - p\| = 0$; $P^{200}(0,0,1) = (0.66524, 0.24473, 0.09003)$.
- Chain of $10^6$ steps: visited fractions $0.6665 \pm 0.0012$, $0.2434 \pm 0.0011$, $0.0900 \pm 0.0004$ (blocking, blocks of $10^4$)
  against $(0.6652, 0.2447, 0.0900)$. 0.13485 forward jumps per step ($3J = 0.13505$), zero backward jumps.
- No figure: the numbers are in the report text.
