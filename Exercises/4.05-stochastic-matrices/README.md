# 4.5 — Stochastic matrices

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| ✅ yes | analytical (proofs) | [p. 35–36](../../Coursenotes/monte_carlo_2025.pdf#page=35) | ✅ done (in report) |

## Question

An $N\times N$ matrix $P$ is **stochastic** if (a) $P_{ij}\ge 0$ for all $i,j$ and
(b) every column sums to one: $\sum_{i=1}^N P_{ij} = 1\ \ \forall j$.
$P_{ij} = p(j\to i)$ is the transition probability from state $j$ to state $i$ in a time
step $\Delta t$, and a probability vector evolves as $w(t+\Delta t) = P\,w(t)$.
A *non-negative vector* has all entries $\ge 0$.

**Sub-questions**

- [x] (a) Show that, starting from a non-negative vector $w$, $P$ generates non-negative vectors at all later times.
- [x] (b) Show that the product of two stochastic matrices is stochastic.
- [x] (c) With $\|w\|_1 = \sum_j |w_j|$ and an arbitrary (possibly negative) vector $y$, show that $\|Py\|_1 \le \|y\|_1$, and deduce that every eigenvalue satisfies $|\lambda|\le 1$.
- [x] (d) Show that a stochastic matrix has at least one eigenvalue $\lambda = 1$. (Hint: a suitable *left* eigenvector.)

## Relevant topics

- Markov chains and the transition matrix — [§2.1, p. 7](../../Coursenotes/monte_carlo_2025.pdf#page=7)
- Ergodicity, stationary distribution, Perron–Frobenius — [§2.2, p. 9](../../Coursenotes/monte_carlo_2025.pdf#page=9)
- Master equation (continuous-time limit) — [App. B, p. 50](../../Coursenotes/monte_carlo_2025.pdf#page=50)

## Course material

- Problem statement: [notes p. 35](../../Coursenotes/monte_carlo_2025.pdf#page=35)
- Note: §2.1 states a proposition "proven during the exercise session" — this exercise.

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

- Clean written proofs of (a)–(d). Optionally a numerical illustration (random stochastic matrix, its spectrum in the complex plane inside the unit circle, convergence of $P^n w$).

## Possible exam questions

- *Why does $\lambda=1$ correspond to the stationary distribution? Why is it unique for an ergodic chain?*
  $P\pi = \pi$ is exactly the eigenvalue equation with $\lambda = 1$. For an ergodic (irreducible and aperiodic) chain
  Perron–Frobenius says that $\lambda = 1$ is a simple eigenvalue and all others have $|\lambda| < 1$, so there is one
  stationary vector and $P^n w \to \pi$ from any start.
- *What determines the speed of convergence to equilibrium?* The second-largest $|\lambda_2|$:
  $\|P^nw - \pi\| \sim |\lambda_2|^n$, i.e. a relaxation time $\tau = -1/\ln|\lambda_2|$ steps (Eq. 36 of the notes).
- *Why do the other eigenvectors sum to zero?* $u^T P = u^T$ with $u = (1,\dots,1)$, so $u^T v^{(k)} = \lambda_k u^T v^{(k)}$; for $\lambda_k \ne 1$ this forces $\sum_i v^{(k)}_i = 0$.

## Results & notes

All proofs are in the report section and in the notebook markdown. Numerical check, `SEED = 1`:

- (a) A random $6\times6$ stochastic matrix keeps $P^n w \ge 0$ (smallest entry 0.054 for $n \le 40$), and $\sum_i (P^nw)_i = 1$ to $7\times10^{-16}$.
- (b) $PQ$ of two random stochastic matrices: column sums 1 to $2\times10^{-16}$.
- (c) $\max \|Py\|_1/\|y\|_1 = 1.000000$ over $10^4$ random $y$ (equality for $y$ of one sign); the largest $|\lambda|$ of 500 random
  matrices is $1.000000000000$. A cyclic permutation has all $|\lambda| = 1$ (roots of unity): periodic chain, no convergence.
- (d) $u^TP = u^T$ exactly. For the lazy chain $P = 0.7I + 0.3R$: $|\lambda_2| = 0.748$, measured decay of $\|P^nw - \pi\|_1$ between
  $n = 20$ and 30: 0.758 per step ([`spectrum`](figures/spectrum.png)). (Uniform random matrices mix so fast, $|\lambda_2| \approx 0.2$,
  that the distance hits machine precision before the decay can be measured; hence the lazy chain.)
