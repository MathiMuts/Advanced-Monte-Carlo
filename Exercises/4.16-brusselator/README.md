# 4.16 — Brusselator

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| ✅ yes | simulation | [p. 48](../../Coursenotes/monte_carlo_2025.pdf#page=48) | ✅ done (in report) |

## Question

Autocatalytic reaction model (Brusselator):

$$\emptyset \xrightarrow{k_1} Y_1, \qquad Y_1 \xrightarrow{k_2} Y_2, \qquad 2Y_1 + Y_2 \xrightarrow{k_3} 3Y_1, \qquad Y_1 \xrightarrow{k_4} \emptyset,$$

with rates as in Gillespie's original paper: $k_1 = 5\times 10^3$, $k_2 = 50$,
$k_3 = 5\times10^{-5}$, $k_4 = 5$.

**Sub-questions**

- [x] (a) With Gillespie, plot the trajectory in the $X_1$–$X_2$ plane and $X_1(t)$, $X_2(t)$ for $X_1(0) = 1000$, $X_2(0) = 2000$.
- [x] (b) Repeat for (a) $X_1(0) = 1000, X_2(0) = 4000$; (b) $X_1(0) = 5000, X_2(0) = 5000$; (c) $X_1(0) = 500, X_2(0) = 500$. Show that the system approaches a limit-cycle oscillation. Compare with Fig. 15 of Gillespie's paper.

## Relevant topics

- Coupled chemical reactions, rate equations — [§3.1, p. 27](../../Coursenotes/monte_carlo_2025.pdf#page=27)
- Gillespie algorithm — [§3.1.2, p. 29](../../Coursenotes/monte_carlo_2025.pdf#page=29)
- Limit cycles, Hopf bifurcation (contrast with the neutral cycles of [4.15](../4.15-lotka-volterra/))

## Course material

- Problem statement: [notes p. 48](../../Coursenotes/monte_carlo_2025.pdf#page=48)
- Gillespie, J. Phys. Chem. 81, 2340 (1977), Eqs. 44(a–d) and Fig. 15: <https://www.cmor-faculty.rice.edu/~cox/gillespie.pdf> (note: slightly different notation)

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

- Phase-plane plots for the four initial conditions (ideally in one figure, all converging to the same cycle), plus time series.
- Comparison with the deterministic rate equations (ODE solution) and with Gillespie's Fig. 15.

## Implementation notes

- Propensities: $a_1 = k_1$, $a_2 = k_2X_1$, $a_3 = \tfrac{k_3}{2}X_1(X_1-1)X_2$ (check the combinatorial convention used in the notes/paper!), $a_4 = k_4X_1$.
- Many events per unit time ($\sim 10^5$–$10^6$): use `numba` or store only every $n$-th state.

## Possible exam questions

- *Why is a limit cycle robust to noise, unlike Lotka–Volterra orbits?* A limit cycle is attracting: perturbations off the cycle decay
  (within about one period here), so noise only causes small amplitude/phase fluctuations. LV orbits are neutrally stable, so perturbations accumulate.
- *How do the propensities follow from the stoichiometry?* $a_i = k_i\times$ number of distinct reactant combinations: $a_3 = k_3\binom{X_1}{2}X_2 = \frac{k_3}{2}X_1(X_1-1)X_2$.
  The rate equations then have $\frac{k_3}{2}X_1^2X_2$.
- *Hopf condition?* Scaled Brusselator $a^2 = k_3k_1^2/2k_4^3 = 5$, $b = k_2/k_4 = 10$; unstable for $b > 1 + a^2 = 6$ (trace of the Jacobian $k_4(b - 1 - a^2) > 0$).

## Results & notes

$k_1 = 5000$, $k_2 = 50$, $k_3 = 5\times10^{-5}$, $k_4 = 5$, Gillespie (numba), runs to $t = 20$ (~$2\times10^6$ events, 0.6 s), state stored every $10^{-3}$, `SEED = 1`.

- Fixed point $(1000, 2000)$; $a^2 = 5$, $b = 10 > 1 + a^2 = 6$: Jacobian eigenvalues $10 \pm 5i$ (unstable focus). Rate-equation limit cycle:
  period 1.538, $X_1 \in [109, 6719]$, $X_2 \in [300, 6821]$.
- (a) Start at the fixed point: the ODE stays there; the stochastic run leaves it ($|X_1 - 1000| > 500$ at $t = 0.33$, growth $e^{10t}$) and spirals onto the cycle.
- (b) Periods after $t = 3$ (upward crossings of $X_1 = 3000$, re-armed below 1000): $(1000, 2000)$: $1.519 \pm 0.022$; $(1000, 4000)$: $1.525 \pm 0.019$;
  $(5000, 5000)$: $1.563 \pm 0.021$; $(500, 500)$: $1.528 \pm 0.019$ (ODE 1.538). Max $X_1$ per cycle 6620–6770, spread ~300.
  Figure [`brusselator`](figures/brusselator.png). (A first version without re-arming counted noise crossings twice: period 1.24 ± 0.35 for one start.)
- Compared with Fig. 15 of Gillespie's paper (<https://www.cmor-faculty.rice.edu/~cox/gillespie.pdf>, p. 2353): same clockwise triangular limit cycle reaching ~7000 in X1 and X2; far starts approach along straight lines of slope -1 ("diagonal grooves": the fast reaction 2Y1+Y2 -> 3Y1 keeps X1+X2 constant); the diagonal leg is not retraced exactly (our X1 peak spread ~4 %, Gillespie ~12 % by eye).
