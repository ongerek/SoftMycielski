# verif_v12 — Exchangeability, small-maximum laws and marked Poisson counts

Run with `octave --no-gui --quiet runme.m`, or `run_all_verifications(12)` from the repository root.

All modules use the circulant order-1 testbed with `A = 4` and `delta = 0.35`
(`H = 1.0320`), except V12.5(b), which uses fair bits.

| module | does |
|---|---|
| `v12_exchange.m` V12.1 | conditional exchangeability of the suffix increments given the match horizon `L_t` |
| `v12_smallmax_walk.m` V12.2 | the small-maximum laws of the profile walk in the walk model: independent increments, horizon drawn from the crossing law, `T = log t` from 10 to 640 |
| `v12_smallmax_seq.m` V12.3 | the same statistics on real sequences (`n = 4000` and `64000`) against the walk model at the same `T` |
| `v12_markedpoisson.m` V12.4 | the marked Poisson description of the top orders: counts at match lengths `L_t - j` and the symbol that follows a top position |
| `v12_matchlength.m` V12.5 | the string `1100111101000011`, the moving-origin match length on fair bits, and the frequency of empty exact-length bins |

**What to look for.**

V12.1 (steps `t` in `[1e4, 2e4]`, stride 20, eight seeds, 4008 steps). The
non-successor indicators inside the horizon are spread evenly over relative
positions: the ten deciles carry 0.965 to 1.033 times their expected counts,
with chi-square 2.41 on nine degrees of freedom. The first and last increments
inside the horizon have frequencies 0.349 and 0.350, whereas the first
increment beyond the horizon has frequency 0.731. The conditioning on the
horizon acts only on the increment that ends the match.

V12.2 (`2e5` draws per `T`). At `T = 10, 40, 160, 640`, the self-critical
probability `T*Pr[Mself - E <= 1]` equals 7.57, 11.31, 12.68, 13.08 and the
fixed-temperature probability `sqrt(T)*Pr[M(H) <= 1]` equals 1.510, 1.610,
1.644, 1.659. Both rescaled columns approach finite limits, which are the
two orders `1/log t` and `1/sqrt(log t)` of the small-maximum lemma.

V12.3 (4000 steps per length). The statistics on real sequences agree with the
walk model at the same `T` within the Monte Carlo error. These are the rows
labelled "seq." in the small-maximum table of the paper.

V12.4 (`n = 64000`, eight seeds, 3946 steps). The counts at match lengths
`L-1`, `L-2`, `L-3`, standardized by their Poisson means, have means 0.009,
0.002, -0.019 and variances 0.973, 0.970, 0.981 (Poisson: 0 and 1). The top
count divided by the mean of a Poisson variable conditioned to be at least one
averages 0.993. The symbol after a top position is the successor of `x_t` with
frequency 0.649, 0.647, 0.650, 0.649 for `j = 0..3`, compared with 0.65.

V12.5. (a) The string `1100111101000011` has cumulative counts
`(N_0..N_5) = (16,8,4,1,1,0)` and exact-length bins `(8,4,3,0,1)`, so the bin
`k = 3` is empty below `L = 4`. (b) On `1e6` fair bits, the mean of
`L_n/log2(n)` over `[1e3,1e4)`, `[1e4,1e5)`, `[1e5,1e6)` is 1.028, 1.021,
1.018, and its maximum over the same ranges is 1.833, 1.888, 1.952. The maxima
approach 2, the almost-sure upper limit `2/log 2` expressed in base-2 units.
(c) Over 1600 steps (`n = 4000`, `t = 2000:10:3990`, eight seeds), 37.5% of the
steps have an empty exact-length bin below `L_t`. The empty bins lie at
distance 1 to 6 below `L_t` in 494, 272, 154, 65, 42 and 16 cases.

**Runtime** about two minutes.
