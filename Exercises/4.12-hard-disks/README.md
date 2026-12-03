# 4.12 — Hard disks

| Required | Type | Problem in notes | Status |
|---|---|---|---|
| ✅ yes | analytical + simulation | [p. 44–46](../../Coursenotes/monte_carlo_2025.pdf#page=44) | ✅ done (in report) |

## Question

Hard disks of radius $\sigma$ in 2D: $V_{HS}(r) = +\infty$ if $r < 2\sigma$, $0$ otherwise.
Metropolis: pick a particle $i$, move $\mathbf r_i' = \mathbf r_i + \boldsymbol\delta$,
accept if $|\mathbf r_j - \mathbf r_i'| \ge 2\sigma$ for all $j\neq i$, otherwise reject.
Shift $\delta_\alpha = (2u-1)\,q$ ($u\sim U[0,1]$, $q$ a characteristic length, typically
$q\approx L/\sqrt N$). $L\times L$ box with periodic boundaries:
$\mathbf r_i' = \mathbf r_i + \boldsymbol\delta - L\,\mathrm{floor}\!\left(\frac{\mathbf r_i+\boldsymbol\delta}{L}\right)$
(same for distances — minimum image). Optional speed-up: **cell lists** with cells of
size $r_c \gtrsim 2\sigma$.

Radial distribution function:

$$g(r) = \frac{L^2}{2\pi r N^2}\Big\langle\sum_i\sum_{j\neq i}\delta(r - r_{ij})\Big\rangle \approx \frac{\Delta N(r,\Delta r)}{2\pi r\,\Delta r\,\rho},$$

with $\Delta N$ the average number of neighbours at distance $[r, r+\Delta r]$ and $\rho = N/L^2$.
For hard disks $g(r) = 0$ for $r < 2\sigma$; $g\approx 1$ beyond for a dilute gas.

**Sub-questions**

- [x] (a) Packing fraction $\eta = N\pi R^2/L^2$: what is its maximal possible value? (analytical)
- [x] (b) $L = 100$, $R = 2$: compute the average acceptance ratio for several $\eta$ and some given $q$.
- [x] (c) Compute $g(r)$ for several $\eta$; show that $g(r)$ becomes oscillatory at high $\eta$.
- [x] (d) *Optional:* implement cell lists and compare with the standard algorithm.

## Relevant topics

- Continuous systems, Lennard-Jones fluids, $g(r)$ — [§2.12, p. 25](../../Coursenotes/monte_carlo_2025.pdf#page=25)
- Metropolis with infinite-energy rejection — [§2.4, p. 10](../../Coursenotes/monte_carlo_2025.pdf#page=10)
- Periodic boundaries / minimum image convention, cell lists (Fig. 15)
- Close packing (hexagonal lattice), liquid structure

## Course material

- Problem statement: [notes p. 44](../../Coursenotes/monte_carlo_2025.pdf#page=44), Fig. 15 on [p. 46](../../Coursenotes/monte_carlo_2025.pdf#page=46)
- Footnote 25 (p. 46): average $g(r)$ over many equilibrated configurations; **validate the $g(r)$ code on an ideal gas** (random points must give $g=1$).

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

- Derivation of $\eta_\text{max}$ (hexagonal packing).
- Acceptance ratio vs. $\eta$ (and vs. $q$).
- $g(r)$ curves for several $\eta$ (incl. ideal-gas test), with $N$, number of sweeps and number of configurations averaged.
- Snapshot of a configuration at high $\eta$.
- (Optional) CPU time per sweep vs. $N$, naive $O(N)$ vs. cell list $O(1)$ per move.

## Implementation notes

- Initialize on a (hexagonal or square) lattice for high $\eta$; random insertion fails at high density.
- Only compute $g(r)$ up to $r_\text{max} \le L/2$.
- Use `numba` for the overlap check.

## Possible exam questions

- *Why is there no temperature?* All allowed configurations have $E = 0$, so the Boltzmann weight is the same for all; $T$ only scales the
  pressure ($\beta P$). Ordering at high $\eta$ is entropy-driven: an ordered arrangement leaves each disk more free volume to move in.
- *What do the peaks of $g(r)$ mean?* Shells of neighbours: the first peak at contact ($r = 2R$) is the first neighbour shell, the next
  ones at $\approx 2, 3, \dots$ diameters. At $\eta = 0.72$ the second peak splits, as in a triangular lattice (local hexagonal order).
- *How does the cell list change the complexity?* Overlap check $O(N)$ → $O(1)$ per move, sweep $O(N^2)$ → $O(N)$ (measured $N^{1.99}$ vs. $N^{0.99}$).
- *Pressure from $g(r)$?* Virial theorem for hard disks: $\beta P/\rho = 1 + 2\eta\,g(2R^+)$.

## Results & notes

$L = 100$, $R = 2$, start on a square lattice, 5000 equilibration sweeps, `SEED = 1`. Numba `sweeps_naive` and `sweeps_cells`.

- (a) $\eta_\text{max} = \pi/(2\sqrt3) = 0.9069$ (triangular packing, rhombic cell of area $2\sqrt3R^2$ with one disk); square lattice $\pi/4$. At most 721 disks ($0.9069\cdot L^2/\pi R^2 = 721.7$, rounded down).
- Check: with the same seed, cell list and naive check give *identical* trajectories (max position difference 0.0); smallest distance 4.0004 ≥ 2R.
- (b) Acceptance (200 sweeps after 1000): e.g. $\eta = 0.5$: 0.83 ($q = 0.25$), 0.49 ($q = 1$), 0.10 ($q = 4$), 0.067 ($q = L/\sqrt N = 5.0$);
  $\eta = 0.7$: 0.54, 0.13, 0.007, 0.006. Production runs use the $q$ with acceptance closest to 0.4.
- (c) Ideal-gas test: $g = 0.9988$, spread 0.0054 over the bins (Poisson 0.0045). $g(r)$ from 1000 configurations (every 20 sweeps).
  Maxima at $\eta = 0.65$: $r/2R = 1.04, 2.09, 3.12, 4.13$; at $\eta = 0.72$: 1.04, 1.91, 2.09, 2.93, 3.96 (split second peak; triangular shells 1.94, 2.97, 3.89).
- EOS $\beta P/\rho = 1 + 2\eta g(2R^+)$, contact value from a quadratic fit over $2R < r < 2R + 0.3$ in bins of 0.01:

  | $\eta$ | 0.1 | 0.3 | 0.5 | 0.6 | 0.65 | 0.70 | 0.72 |
  |---|---|---|---|---|---|---|---|
  | MC | 1.236(8) | 2.054(14) | 4.137(22) | 6.431(24) | 8.378(35) | 10.54(5) | 10.85(18) |
  | Henderson | 1.236 | 2.064 | 4.125 | 6.531 | 8.594 | 11.79 | 13.58 |
  | Santos et al. | 1.235 | 2.045 | 4.043 | 6.402 | 8.471 | 11.79 | 13.71 |

  Within 2.5 % of both EOS up to $\eta = 0.65$; below them from $\eta \approx 0.70$ (liquid–hexatic transition, $\beta P(2R)^2 = 9.4$ at 0.70, close to the ≈9.2 of Bernard & Krauth).
  A first version (straight line over $2R < r < 2.4R$, coarse bins) underestimated $g(2R^+)$ by up to 10 % at high $\eta$: fixed.
- (d) Time per sweep at $\eta = 0.5$: naive $\propto N^{1.99}$, cell list $\propto N^{0.99}$; speed-up 5.8 at $N = 400$, 45 at $N = 3200$.
- Figure [`hard_disks`](figures/hard_disks.png): acceptance, $g(r)$, EOS, snapshot at $\eta = 0.72$.
