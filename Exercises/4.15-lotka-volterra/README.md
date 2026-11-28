# 4.15 — Lotka–Volterra model

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| ✅ yes | simulation | [p. 48](../../Coursenotes/monte_carlo_2025.pdf#page=48) | ✅ done (in report) |

## Question

Predator–prey dynamics with prey $Y_1$ and predator $Y_2$ (populations $X_1$, $X_2$):

$$Y_1 \xrightarrow{k_1} 2Y_1, \qquad Y_1 + Y_2 \xrightarrow{k_2} 2Y_2, \qquad Y_2 \xrightarrow{k_3} \emptyset,$$

with $k_1 = 1$, $k_2 = 0.005$, $k_3 = 0.6$, initial state 100 prey and 20 predators.

**Sub-questions**

- [x] (a) With Gillespie, plot the trajectory in the $(X_1, X_2)$ plane and $X_1(t)$, $X_2(t)$ vs. time.
- [x] (b) Estimate the average number of oscillations before reaching one of the two absorbing states ($X_1 = X_2 = 0$, or $X_1\to\infty$, $X_2 = 0$).
- [x] (c) How often does the system end in $X_1 = X_2 = 0$ compared to $X_1\to\infty$, $X_2 = 0$?
- [x] (d) Distribution of extinction times (time to reach $X_1 = 0$ or $X_2 = 0$).

## Relevant topics

- Coupled chemical reactions, rate equations — [§3.1, p. 27](../../Coursenotes/monte_carlo_2025.pdf#page=27)
- Gillespie algorithm — [§3.1.2, p. 29](../../Coursenotes/monte_carlo_2025.pdf#page=29)
- Deterministic Lotka–Volterra: fixed point $(k_3/k_2,\ k_1/k_2) = (120, 200)$, neutral cycles; stochastic noise drives the system to absorbing states

## Course material

- Problem statement: [notes p. 48](../../Coursenotes/monte_carlo_2025.pdf#page=48)
- Gillespie, J. Phys. Chem. 81, 2340 (1977): <http://www.caam.rice.edu/~cox/gillespie.pdf>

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

- Phase-plane trajectory (with deterministic orbit/fixed point for comparison) and time series.
- Histogram of the number of oscillations, with a clearly stated definition of "one oscillation".
- Fraction of runs ending in each absorbing state (with binomial error).
- Histogram of extinction times; number of runs.

## Implementation notes

- Propensities: $a_1 = k_1X_1$, $a_2 = k_2X_1X_2$, $a_3 = k_3X_2$.
- Once $X_2 = 0$ the prey grow exponentially: stop the run there (it is absorbing for the predators) and classify the outcome.
- Count oscillations e.g. by counting crossings of $X_1$ through the fixed-point value, or by the winding angle around the fixed point.

## Possible exam questions

- *Why does the stochastic model always go extinct while the deterministic one oscillates forever?* The deterministic orbits are neutrally
  stable (conserved $V$); noise moves the system from orbit to orbit, a random walk in $V$ with no restoring force, until an orbit touches an
  axis, which is absorbing. Here the orbit passes $X_1 \approx 4$, so extinction comes after $\sim 3$ oscillations.
- *What is conserved in the deterministic model?* $V = k_2X_1 - k_3\ln X_1 + k_2X_2 - k_1\ln X_2$ (from $dX_1/dX_2$, separable).

## Results & notes

$k_1 = 1$, $k_2 = 0.005$, $k_3 = 0.6$, start $(100, 20)$, Gillespie (numba), $10^4$ runs, `SEED = 1`.

- Rate equations: fixed point $(120, 200)$; $V$ conserved to $3\times10^{-10}$ along the `solve_ivp` solution; orbit through $(100, 20)$:
  period 10.80 (small oscillations $2\pi/\sqrt{k_1k_3} = 8.11$), $X_1 \in [4.35, 594]$, $X_2 \in [19.8, 746]$.
- (a) One run: 10 912 events, prey extinct at $t = 24.8$; drifts off the deterministic orbit and out of phase.
- (b) Oscillations = full turns of the winding angle around $(120, 200)$: $\langle n\rangle = 3.08 \pm 0.06$, $P(n = 0) = 0.34$, max 59.
- (c) Prey die first ($X_1 = X_2 = 0$): $0.966 \pm 0.002$; predators die first ($X_1\to\infty$): $0.034 \pm 0.002$.
- (d) Extinction time: mean $36.3 \pm 0.5$, median 17.3, tail $\sim e^{-t/66}$; peaks spaced by one period (extinction near the low-prey corner).
  Predators-first runs last longer ($48 \pm 4$ vs. $35.9 \pm 0.5$). Figure [`lotka_volterra`](figures/lotka_volterra.png).
- A first version found a period of 4.85: the crossing level $X_2 = 20$ sits right at the orbit minimum (19.8) and was crossed twice per cycle. Now: upward crossings of $X_1 = 120$.
