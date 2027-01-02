# model_v2

Scripts for [`PLAN.md`](PLAN.md): a lapse that fluctuates over a plane, with the directors of the N = 3 chair as matter. Labels as in `research/README.md`.

| file | stage | run | time (2 cores) |
|---|---|---|---|
| `m2_towers.py`, `c/towers.c` | T0, T2, T3 | `python3 research/model_v2/m2_towers.py --tests`; `--run one`, `ties`, `ordered` | 1 min; 9, 27, 8 min |
| `m2_counting.py`, `c/heights.c` | T1 | `python3 research/model_v2/m2_counting.py --tests`; `--run` | 5 s; 7 min |
| `m2_closed.py`, `c/closed.c` | T3b | `python3 research/model_v2/m2_closed.py --tests`; `--run scan`, `free`, `crit`, `crit_tall` | 1 min; 4, 2, 29, 27 min |
| `m2_critical.py` | T3b | `python3 research/model_v2/m2_critical.py`, `--tall`; reads `cache/`, so run `crit` and `crit_tall` first | 1 min |
| `m2_source.py` | T4 | `--run uniform`, `disc`, `uniform2`, `disc2`; without arguments: the comparison | 61 min |
| `m2_first_order.py`, `m2_source_corrected.py` | T4 | the first has to run before the second | 6 min |
| `m2_counting.py` | T1b | `--closed` | 1 min |

All need gcc; `m2_critical.py` needs scipy. Results: `results_*.json`. `cache/` (compiled code and the long series) is not committed.

**In short.** With free sides (T3) the directors do not order at the natural weight. With every side closed (T3b) there is no weight left to choose, the lapse keeps its stiffness, and the directors order at J near 2.8. Whether that change is continuous is open.
A disc of more costly towers has fewer layers, in and around it, by 0.8 to 1.1 times what the energy predicts (T4).

**Paper:** [`paper/fluctuating_lapse.tex`](paper/fluctuating_lapse.tex) (figures: `paper/make_figures.py`; four are copies from model_v1).

**The same question in model_v1.** S11 (`m1_towers.py`, written on the same day, n0 = L) has T1 to T4 with free sides and agrees: no order at f = 1, order at f = 1.7(1) (J = 10) and 2.7(1) (J = 3), the same term in kappa(q), energy sets the lapse.
T3b (closed sides) is only here. Its order is another one: with free sides time is the missing director, with closed sides it is one of the two.

**f** is the weight of a match between two neighbouring towers; f = 1 puts nothing in by hand. **n0** is the mean number of layers, **L** the towers along a side. Errors are jackknife standard errors over 20 blocks; where the
autocorrelation time is long they are too small, and this is said.

## T0. The engine

- *Tests.* 2 x 2 towers, open and periodic, all 15 shapes up to 12 cubes with all directors and matchings: shares, matches and D agree with the exact sum (largest deviation 2.9 standard errors in six runs). With perfect frozen matchings, D and
  the order agree with v1's sampler at J = 1, 1.444 and 2.5.

## T1. Counting: 3/8, and a term that was not expected

- **Exact.** Matchings of rings of n and m layers: C(n, m) = 1 + sum_k (n m / 2k) [u^(n-k) v^(m-k)] G^k, G = (1 + uv) / ((1 - u^2)(1 - v^2)). Checked against lists.
- **Numeric.** Without directors kappa depends on the wave: kappa(q) = k0 + c / (n0 q^2) + (small terms in 1/n0 and q^2).

| dimension of space | k0 | c | (d - 1) / 2 |
|---|---|---|---|
| 1 | 0.3745(21) | 0.07(2) | 0 |
| 2 | 0.3772(12) | 0.56(2) | 1/2 |
| 3 | 0.3762(17) | 1.07(5) | 1 |

- **Argument, made before the fit in d = 1 and 3.** For each tower: every one of its d links gives C(n, n) ~ 3^n n^(1/2); the symmetry of the ring gives 1/n; the Gaussian sum over heights gives n^(1/2). Together n^(-(1-d)/2), whose
  second derivative is the term. The measured c is larger by 0.06 to 0.07 in every dimension (3 errors in d = 1 and 2). That excess is not explained.
- **What it means.** The lapse answers a source only within a distance of about (kappa n0 / c)^(1/2), 6 to 7 towers at n0 = 64. Towers must be taller than L^2, and not than L, before the lapse is long-ranged over the plane. The term does not
  grow with the time n0, so it is not an energy; for infinite time the lapse is massless. On a strip it is absent, which is why v1 did not see it.

## T2. The lapse with directors, f = 1

- **Numeric** (L = 8 and 16, J = 3 to 20): k0 = 0.324(8), c = 0.62(10). The directors soften the lapse from 0.377, as on the strip (0.28 to 0.32), and leave c as it is. L = 32 is not used: its longest wave had not settled in the run.

## T3. No critical point at f = 1

chi = V <|phi|^2>, xi/L from the smallest wave. At a critical point xi/L stays and chi grows nearly as L^2.

| f = 1, J = 20 | L = 8 | L = 16 | L = 32 |
|---|---|---|---|
| chi, random start | 18.2(9) | 16.0(12) | 18.6(28) |
| chi, ordered start | 16.6(7) | 20.2(23) | 16.1(28) |
| xi/L, random start | 0.193(9) | 0.080(17) | 0.05(6) |

- **Kill condition met.** D is zero there to four digits, so a larger J changes nothing. Each cube has 1.6 partners beside it (4 x 0.403); v1's count of 1.56 on the strip was no guide.
- **How far away is order?** (random starts, chi at L = 8, 16, 32)

| J | no order | order |
|---|---|---|
| 10 | f = 1.25: 26, 38, 42 | f = 1.8: 96, 748, 6415 |
| 3 | f = 2.2: 45, 57, 79 | f = 2.6: 68, 446, 3990 |

  At J = 10, L = 32: f = 1.6 orders from both starts; at 1.5 the ordered start falls apart; at 1.7 the random start had not ordered by the end of its run; at 1.4 the order still wandered. So the threshold is between 1.4 and 1.6. For J = 3 it is between 2.2 and 2.6.
  On the strip it was 12 and 35. Near it kappa is about 0.5.
- **Limits.** Autocorrelation times near the threshold reach 100 measurements (400 sweeps) and more: 1200 measurements are then a handful of independent ones, and errors there are too small. Whether the change is continuous was not tested.
  4 of the 33 `ties` runs, all at L = 8, miss the 2% line for the volume and are marked `good: false`; nothing rests on them.

## T3b. Every side closed: order without a tuned number

A side is either across (matched) or closed with the next layer of its own tower (PLAN.md, Section 7). Every cube then has six partners, and every space has 3 V glued sides.

- **Exact.** Closings of rings of n and m layers: 2 + sum over even k of (k/2) r(n, k) r(m, k), r(n, k) = (n/k) binom((n - k)/2 + k - 1, k - 1). kappa -> sqrt(5)/8 = 0.2795, share across -> 1/sqrt(5). Checked against lists to 6 layers.
  With nested pairs allowed, kappa -> 0 and the share across -> 0 (0.0010 and 0.055 at 256 layers): that closing has no lapse law.
- **Numeric, no directors** (T1b): k0 = 0.2797(12), c = 0.60(3) in d = 2; 0.2807(22), 1.11(8) in d = 3. The same screening term as in T1.
- **Numeric, the scan** (random starts): chi = V <|phi|^2> at L = 8 and 16 is 7.5 and 7.5 at J = 1.5; 32 and 50 at 2.5; 67 and 266 at 3; 140 and 1095 at 6.
- **What orders.** One colour points along time; the other is mixed between x and y. That is a choice between two, and x and y stay alike. m = M_time / V.

xi/L for m, by size (jackknife errors; * ordered start):

| n0 = 2L | L = 8 | 12 | 16 | 24 | 32 |
|---|---|---|---|---|---|
| J = 2.75 | 0.403(6) | 0.364(12) | 0.331(14) | 0.242(21) | 0.225(33) |
| J = 2.85 | 0.449(8) | 0.399(8) | 0.407(14) | 0.438(36) | 0.460(58), 0.455(56)* |
| J = 2.95 | 0.489(7) | 0.491(11) | 0.497(15) | 0.682(41) | 1.151(64) |

| n0 = 4L | L = 8 | 12 | 16 | 24 |
|---|---|---|---|---|
| J = 2.65 | 0.440(8) | 0.379(11) | 0.291(16) | 0.249(18) |
| J = 2.75 | 0.496(17) | 0.451(13) | 0.393(21) | 0.326(25) |
| J = 2.85 | 0.553(7) | 0.562(14) | 0.612(29) | 0.817(52) |
| J = 2.95 | 0.640(13) | 0.714(23) | 0.878(40) | 1.576(48) |

- **Where.** Fits with L >= 12: n0 = 2L gives 2.843(11) from xi/L and 2.835(13) from U; n0 = 4L gives 2.802(7) and 2.754(17). These differ by more than their errors, so corrections for small n0 are still there: **Jc between 2.75 and 2.85**. Flat lattice: 1.444.
- **How: open.** 1/nu (L >= 12) is 2.1(2) and 1.7(3) at n0 = 2L, 2.0(1) and 1.5(2) at n0 = 4L, from xi/L and U. Ising in three dimensions has 1.59, a jump would tend to 3. The histogram of D per cube has one peak at every size (kurtosis 2.9 to 3.1).
- **The lapse at the transition** (J = 2.75 and 2.85, both shapes): k0 = 0.250(2), c = 0.64(4). Critical matter softens it by a tenth and gives it no mass beyond the counting term.
- **The cluster move** turns over clusters in the states {time, q}; the part of the energy that tells time from q is a field that is linear in the ends of each bond, and is taken into the choice. At L = 16 some 50 sweeps are forgotten where about 600 were before.
- **Limits.** A *choice* was made (next layers only). L = 32 has some 30 independent measurements a run near J = 2.85. Equilibrium sums with positive weights, two dimensions of space.

## T4. Energy sets the lapse on the plane

Closed sides, L = 16, a disc of 21 towers with J + dJ. Prediction: kappa (lattice Laplacian) N = -(energy for each layer), with the screening term, kappa and the energy from uniform runs only (PLAN.md, Section 8). A = measured / predicted.
First error: between runs. In square brackets: from the error of the prediction.

| J, dJ, layers | +dJ: disc, outside | -dJ: disc, outside | odd part: disc | odd part: outside | runs for each sign |
|---|---|---|---|---|---|
| 1.5, 0.12, 64 | 0.86(4), 0.85(7) | 0.90(4), 0.76(3) | 0.879(24)[18] | 0.801(37)[32] | 7 |
| 1.5, 0.12, 128 | 0.81(3), 0.74(9) | 1.05(6), 1.03(8) | 0.937(38)[8] | 0.896(67)[14] | 3 |
| 2.8, 0.3, 64 | 1.00(10), 1.12(14) | 1.17(7), 1.13(12) | 1.097(46)[16] | 1.124(97)[29] | 4 |

- **Numeric.** Sign and shape are right in every case: N - 1 falls in the disc, by 0.12, 0.14 and 0.08 on average, crosses zero near r = 5 and rises at the edge of the box, as the mean is fixed. The law holds at the transition of the directors too.
- **Numeric, what the source is.** To first order the source of a wave is <D_q n_q*> / <|n_q|^2>. In uniform runs it is the energy for each layer times 0.985(2) (J = 1.5) and 1.002(8) (J = 2.8) at the longest wave, and 0.86 and 0.84 at q^2 = 1.82.
  So far away a source counts with its whole energy; its short waves count for less.
- **Negative.** At J = 1.5 and 64 layers the answer is 10 to 20% too small. With the factor above A is 0.905(25) and 0.805(38): not explained. One number, 0.801 against a line of 0.8, passed by chance as much as by merit.
- **Limits.** L = 16: with screening (5 to 7 towers) there is no range of distances in which a logarithm could be told from another law. The prediction was tested *with* its screening term, and the logarithm itself was not.

## Gravity's rainbow

PLAN.md, Section 4. Nothing was measured yet; T3b now gives a place to measure it, if the change proves continuous. Fixed in advance: the exponent p of the first correction to the speed is expected to be d - 1, so a plane may show p = 1 without any conflict with GRB 090510, whose bound is about d = 3.
T1 adds a condition: the lapse must be unscreened over the length at which p is read, so n0 well above L^2.
