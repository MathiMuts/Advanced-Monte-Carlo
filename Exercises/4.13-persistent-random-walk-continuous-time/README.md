# 4.13 — Monte Carlo in continuous time for a persistent random walk

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| ✅ yes | analytical + simulation | [p. 47](../../Coursenotes/monte_carlo_2025.pdf#page=47) | ✅ done (in report) |

## Question

A 1D random walker on the integers starts at $x = 0$. At each time step ($\Delta t = 1$) it
stays with probability $P(x\to x) = 1-2\varepsilon$ or jumps to $x\pm 1$ with probability
$\varepsilon$ each. Take $\varepsilon = 0.01$: the walker mostly stays put.

**Continuous-time algorithm:** first compute analytically $\langle\Delta t\rangle$, the
average time spent on a site; then at every step jump left or right with equal probability
and update $t \to t + \Delta t$ (no wasted "stay" steps).

**Sub-questions**

- [x] (0) Compute $\langle \Delta t\rangle$ (and the waiting-time distribution) analytically.
- [x] (a) Starting at $x = 0$, compute the time to reach $x = 20$ for the first time, averaged over many simulations. Compare brute-force simulation with the continuous-time algorithm.
- [x] (b) What is the difference in run time of the two codes to reach $t = 10^6\,\Delta t$?

## Relevant topics

- Monte Carlo in continuous time (BKL / n-fold way) — [§2.11.3, p. 24](../../Coursenotes/monte_carlo_2025.pdf#page=24)
- Geometric vs. exponential waiting times
- First-passage times of random walks (heavy-tailed distribution — careful with averages!)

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

- Derivation of $\langle\Delta t\rangle = 1/(2\varepsilon)$ and the waiting-time distribution.
- Distribution (histogram, log scale) and mean of first-passage times from both methods; state number of runs.
- CPU-time comparison for reaching $t = 10^6$.

## Implementation notes

- Exact equivalence: draw the waiting time from the geometric distribution with $p = 2\varepsilon$ (or exponential approximation); discuss which one you use.
- The 1D first-passage time has infinite mean for an unbounded walk — expect a very broad distribution; consider a cap / report median too, and discuss.

## Possible exam questions

- *When is continuous-time MC advantageous? Does it change the statistics?* When the system stays put most of the time (rare moves):
  instead of simulating rejected/stay steps one draws the waiting time directly. With the exact (geometric/exponential) waiting time the
  statistics are identical; the gain is $\sim 1/(2\varepsilon)$ steps per event (here 16× in CPU time).
- *Generalisation to the Ising model at low $T$?* $n$-fold way (Bortz–Kalos–Lebowitz): group spins by their $\Delta E$ class, choose a class
  with probability ∝ (number × rate), flip a spin of that class, and advance time by an exponential with the total rate.
- *Why is the mean first-passage time infinite?* $f(T) \sim T^{-3/2}$ for 1D diffusion: $\int T f(T)\,dT$ diverges; the walker reaches 20 with probability one but may first wander far to the left.

## Results & notes

$\varepsilon = 0.01$, target $x = 20$, `SEED = 1`. Numba.

- (0) Stay $k$ is geometric, $P(k) = (1-2\varepsilon)^{k-1}2\varepsilon$, $\langle\Delta t\rangle = 1/2\varepsilon = 50$, $\sigma = 49.5$.
  Brute force ($10^7$ steps, 200 787 stays): $49.80 \pm 0.11$, $\sigma = 49.2$. The continuous-time code draws $k$ by inverse CDF,
  $k = \lfloor\ln(1-u)/\ln(1-2\varepsilon)\rfloor + 1$.
- (a) $10^4$ walkers per method, stopped at $T_\text{max} = 10^7$ (the mean is infinite):

  | method | median | not arrived | CPU |
  |---|---|---|---|
  | brute force | $43100 \pm 1200$ | $0.0396 \pm 0.0020$ | 23.1 s |
  | continuous, geometric | $45400 \pm 1200$ | $0.0375 \pm 0.0019$ | 1.5 s |
  | continuous, fixed $\langle\Delta t\rangle$ | $45300 \pm 1100$ | $0.0337 \pm 0.0018$ | 0.3 s |
  | diffusion ($D = \varepsilon$) | 43 960 | 0.0357 | – |

  Capped mean $\langle\min(T, T_\text{max})\rangle$ = $5.4\times10^4$, $2.1\times10^5$, $7.1\times10^5$ for $T_\text{max} = 10^5, 10^6, 10^7$ (→ $2a\sqrt{T_\text{max}/\pi D}$): divergent mean.
- (b) One walker to $t = 10^6$: brute force 2.79 ms, continuous time 0.174 ms: 16× faster (ideal 50×; a continuous step costs ~3 brute steps: log + 2 random numbers).
  With numba's `rng.geometric` it was only 7×; the inverse-CDF draw is much faster.
- Figure [`first_passage`](figures/first_passage.png).
