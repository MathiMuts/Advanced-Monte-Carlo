# 4.14 — Birth–annihilation process

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| ✅ yes | analytical + simulation | [p. 47](../../Coursenotes/monte_carlo_2025.pdf#page=47) | ✅ done (in report) |

## Question

A single particle species evolves through

$$A \xrightarrow{\lambda} \emptyset, \qquad A \xrightarrow{\mu} AA,$$

with rates $\lambda$ (annihilation) and $\mu$ (birth).

**Sub-questions**

- [x] (a) Write down and solve the deterministic differential equation for the average number of particles.
- [x] (b) Simulate with the Gillespie algorithm starting from $N = 10\,000$ and $N = 100$ particles, with $\lambda = 1$, $\mu = 0.2$. Compare with the deterministic solution.
- [x] (c) Starting from $N = 100$, $\lambda = 1$, $\mu = 0.2$: histogram of extinction times (time until all particles are gone), from many repeated simulations.

## Relevant topics

- Coupled chemical reactions — [§3.1, p. 27](../../Coursenotes/monte_carlo_2025.pdf#page=27)
- Rate equations — [§3.1.1, p. 29](../../Coursenotes/monte_carlo_2025.pdf#page=29)
- Gillespie algorithm — [§3.1.2, p. 29](../../Coursenotes/monte_carlo_2025.pdf#page=29)
- Master equation — [App. B, p. 50](../../Coursenotes/monte_carlo_2025.pdf#page=50)
- Fluctuations $\sim\sqrt N$, absorbing states

## Course material

- Problem statement: [notes p. 47](../../Coursenotes/monte_carlo_2025.pdf#page=47)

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

- Solution $\langle N(t)\rangle = N_0 e^{-(\lambda-\mu)t}$ with derivation.
- Several stochastic trajectories vs. the deterministic curve, for $N_0 = 10^4$ and $N_0 = 100$ (log scale helps); relative fluctuations.
- Histogram of extinction times (number of runs, bins), mean and spread.

## Implementation notes

- Propensities: $a_1 = \lambda N$, $a_2 = \mu N$; total $a_0 = (\lambda+\mu)N$. Waiting time $\tau = -\ln(u_1)/a_0$; choose reaction with $u_2$.
- Optional cross-check: the extinction time distribution can be obtained analytically (generating functions) or compared to the deterministic estimate $\ln N_0/(\lambda-\mu)$.

## Possible exam questions

- *Derive the Gillespie algorithm: why is the waiting time exponential?* The probability of no reaction in $[t, t+\tau+d\tau]$ obeys
  $P_0(\tau + d\tau) = P_0(\tau)(1 - a_0d\tau)$, so $P_0(\tau) = e^{-a_0\tau}$; the next reaction is $j$ with probability $a_j/a_0$
  (memoryless Poisson process). Draw $\tau = -\ln(1-u_1)/a_0$ and $j$ with $u_2$.
- *Why does the deterministic equation never predict extinction?* It describes the mean $\langle N\rangle = N_0e^{-(\lambda-\mu)t} > 0$ for all $t$,
  an average over runs that are each 0 or a positive integer; $N = 0$ is absorbing in every single run, but the mean only decays exponentially.

## Results & notes

$\lambda = 1$, $\mu = 0.2$, Gillespie (numba), `SEED = 1`.

- (a) $d\langle N\rangle/dt = -(\lambda-\mu)\langle N\rangle$ (exact: rates linear in $N$), $\langle N\rangle = N_0e^{-0.8t}$;
  $\sigma^2 = N_0\frac{\lambda+\mu}{\lambda-\mu}e^{-(\lambda-\mu)t}(1 - e^{-(\lambda-\mu)t})$.
- (b) 2000 runs: $t = 3$: $N_0 = 10^4$: $907.1 \pm 0.8$ (exact 907.2), std 34.2 (exact 35.2); $N_0 = 100$: $9.00 \pm 0.08$ (9.07), std 3.47 (3.52).
  Relative fluctuation at $t = 3$: 4 % ($N_0 = 10^4$) vs. 39 % ($N_0 = 100$). ~$1.5\times10^4$ events per run from $10^4$.
- (c) $10^5$ runs from $N_0 = 100$: $\langle T\rangle = 6.2091 \pm 0.0051$ (exact 6.2084 from $P(T \le t) = p_0(t)^{N_0}$), $\sigma_T = 1.598$ (exact 1.596),
  median 5.94; deterministic estimate $\ln N_0/(\lambda-\mu) = 5.76$. Histogram on the exact density ([`birth_annihilation`](figures/birth_annihilation.png)).
