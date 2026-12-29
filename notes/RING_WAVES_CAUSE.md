# What feeds the growth of waves on solution 1 at D = 3.5, where no light circles? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/ring_waves_cause.py` (its docstring has the commands
and the controls) and `plot_ring_waves_cause.py`; tables `ring_waves_cause_*.csv` beside them; logs, forecasts and
per-run outputs in the raw folder `I1335-growwhy-dh370/` of choptuik-large-d-raw2. It builds on the solver of
[RING_WAVES.md](RING_WAVES.md) (imported, not copied) and the rings of [LIGHT_RAYS.md](LIGHT_RAYS.md). Every forecast
was written in `forecast.md` of the raw folder before its run, and section 8 scores each one.

**Verdict** (*numerical evidence*, a test field on the fixed background, l = 2 to 24).

- No single cause can be read from the split of the energy balance into feed and flux, because the split depends on the
  energy weight and only 2 Re λ is fixed (section 1). For the weight c xᵖ with p = 0 the volume terms are about 1.1 per
  unit τ at D = 3.4 to 3.8 for l = 4 and hardly change with D, while the flux through x = 1 is 0.24, 0.83, 1.53 and 2.79
  at D = 3.4, 3.5, 3.6 and 3.8 and equals the feed near D = 3.54; for other weights the feed carries a different share
  of the fall (section 2; the weights 1 and x⁻ⁿ are not run in this section). The leak of light follows the p = 0 flux
  (the ratio of flux to leak rate is 0.66 to 0.95 from D = 3.45 to 3.55) but is not exact: its prediction crosses 0 at D
  = 3.63 against 3.551 measured.
- The echo does not feed the wave, it weakens it: on a static background made from the echo series the growth is larger
  than on the real one, and rises with l, as on a ring. This holds for both averages tried that are consistent
  metrics, with a margin that depends strongly on the average (+0.05 to +0.14 for one, +0.2 to +0.7 for the other, at
  l = 2 and 4 and D = 3.4 to 3.6). Whether the averaged background has a light ring also depends on the average: at
  D = 3.5 two of six averages have an extremum of V and four have none, and at D = 3.55 only the two log means do, so
  "a ring on average at D = 3.5" is not a result. The real ring pair is gone between D = 3.45 and 3.475, so
  D = 3.475 to 3.55 is growth with no real ring, for which the flux against the leak is the only account tested here.
- Moment by moment, the sign of the rate also depends on the weight (section 10): at D = 3.5, l = 4 the three weights
  agree on gain at 50 of 96 moments of the half echo and disagree at 46, and the lag of the loss behind the closed spell
  is 0.19 to 0.78 of the half echo against a light travel time of 0.47.

![Feed, flux, leak and rings against D](../solver/newmath/ring_waves_cause.svg)

## 1. What is true by construction

- The wave energy is E = ∫ x^p ε dx with ε = xⁿ c G, G = ½(|Π|² + |Wₓ|² + q|W|²) and q = a²Λ/x² (Λ = l(l + n − 1), n = D
  − 2). Along the equation of RING_WAVES.md section 1 it obeys dE/dτ = vol + dc + da + transport + flux, the volume term
  of the (n − 1) c part, the terms from the τ and x changes of c and a, the weight's transport, and the flux through x =
  1. For the leading wave E grows as e^(2 Re λ τ). So the terms, each divided by E and averaged over a half echo, add up
  to 2 Re λ for every weight p. That sum is true by construction, and the code checks the algebra, not the physics: the
  planted tests (`flat`, `identity`) and the file bar below.
- vol = n − 1 exactly (0.4 at D = 3.4, 0.5 at 3.5, 0.6 at 3.6, 0.8 at 3.8).
- The split into feed (vol + dc + da) and work (flux + transport) depends on the weight. Only the sum does not. For the
  energy E_w = ∫ w ε dx, integrating the flux density F by parts gives −w(1) F(1) + ∫ w′ F dx for the work: a weight
  with w(1) = 0 has no flux through x = 1 at all, and what the flux carried for w = 1 sits in the volume terms and in
  the interior transport. So the share of the fall of 2 Re λ that the feed carries is a choice of w, and no single cause
  may be read from it. Section 2 shows the same change of 2 Re λ shared differently for p = 0, 1 and 2.
- The bar 1e-3 on the sum rule for every energy row was set after the runs. The first mutation run, `noda` (drop the
  da terms, which are about 0.006 at D = 3.5), passed at the earlier bar 1e-2 and fails at 1e-3 (gap −6.1e-3), so the
  tighter bar was chosen after seeing it. All 40 rows close to 1.1e-4 or better (largest |gap| 1.02e-4).
- K₂₃ as the measure of the leak was chosen after seeing the table of K between half echoes 1 and 5 (section 6).

## 2. Explanation (c), energy balance (l = 4)

Tables from `ring_waves_cause.py energy` with weight x⁰ (rows D 3.4 to 3.8) and the two other weights, in
`ring_waves_cause_energy.csv`:

| D | 2 Re lambda | feed | vol | dc | da | transport | flux | work | sum | gap |
|---|---|---|---|---|---|---|---|---|---|---|
| 3.4 | +0.9463 | +1.1905 | +0.4000 | +0.6810 | +0.1095 | +0.0000 | -0.2442 | -0.2442 | +0.9463 | -4.0e-06 |
| 3.425 | +0.7932 | +1.1595 | +0.4250 | +0.6661 | +0.0685 | +0.0000 | -0.3664 | -0.3664 | +0.7931 | +6.3e-05 |
| 3.45 | +0.6270 | +1.1358 | +0.4500 | +0.6489 | +0.0369 | +0.0000 | -0.5089 | -0.5089 | +0.6269 | +3.0e-05 |
| 3.475 | +0.4538 | +1.1196 | +0.4750 | +0.6321 | +0.0125 | +0.0000 | -0.6659 | -0.6659 | +0.4537 | +6.0e-05 |
| 3.5 | +0.2780 | +1.1102 | +0.5000 | +0.6163 | -0.0060 | +0.0000 | -0.8322 | -0.8322 | +0.2780 | -4.9e-05 |
| 3.55 | -0.0715 | +1.1076 | +0.5500 | +0.5883 | -0.0307 | +0.0000 | -1.1790 | -1.1790 | -0.0714 | -9.4e-05 |
| 3.6 | -0.4088 | +1.1205 | +0.6000 | +0.5652 | -0.0447 | +0.0000 | -1.5293 | -1.5293 | -0.4088 | +1.4e-05 |
| 3.8 | -1.5365 | +1.2505 | +0.8000 | +0.5112 | -0.0607 | +0.0000 | -2.7869 | -2.7869 | -1.5365 | +0.0e+00 |

| weight | change of 2 Re lambda | change of feed | share | change of work | share |
|---|---|---|---|---|---|
| x^0 | -2.4828 | +0.0600 | -0.024 | -2.5428 | 1.024 |
| x^1 | -2.4828 | +0.2423 | -0.098 | -2.7250 | 1.098 |
| x^2 | -2.4828 | +0.3667 | -0.148 | -2.8494 | 1.148 |

The feed changes by 2.4%, 9.8% and 14.8% of the change of 2 Re λ from D = 3.4 to 3.8 for p = 0, 1 and 2, and the work
carries 102%, 110% and 115% of it. These shares hold for the weights c xᵖ only. Another program with other weights
(a⁻², 1 and x⁻ⁿ) finds the feed carrying 19 to 29%, 32 to 42% and 84 to 96% of the fall from D = 3.4 to 3.6, so the
shares are not a cause. At p = 2 the flux alone (−3.39 → −6.07) is larger than the change and the transport
(+3.52 → +3.35) offsets it, so the split of one weight is not a measurement of another.

The volume term sits near the center and not at x > 0.7: the share of the vol integral at x > 0.7 is 4.6%, 14.8%,
25.7% and 42.8% at D = 3.4, 3.5, 3.6 and 3.8 (`vol_x_above_0.7`).

## 3. Explanation (b), echo pumping: freeze the background

`ring_waves_cause.py frozen` keeps the harmonics up to kmax of c and a. The first table of this section used
kmax 0 with the coefficient 1 + (n − 1) a², and that is not a wave on any static metric: the coefficient equals
n + x c_x / c only when x c_x = (n − 1) c (a² − 1), which the means of a and c do not satisfy. So the kmax 0 rows
(`ring_waves_cause_frozen.csv`, kept) are listed for comparison only, and the echo average is rerun with two consistent
pairs (`--kmax=i,ii`):

- (i) c = exp(mean ln c), a² = mean a². The identity holds by construction, since it is linear in ln c and a².
- (ii) means of a and c, with the coefficient n + x c_x / c from the derivative of the mean c in place of
  1 + (n − 1) a².

The series itself satisfies the identity (residual of x c_x − (n − 1) c (a² − 1) over 0.05 < x < 0.95, `consist`;
bars: real 1e-3, set after the first run, which gave 3.1e-4 at D = 3.2; (i) 1e-5; (ii) must be above 1e-3):

| D | real (worst of 6 times) | (i) | (ii) | scale |
|---|---|---|---|---|
| 3.2 (400) | 1.1e-04 | 1.6e-07 | 1.8e-02 | 0.35 |
| 3.3 (400) | 7.1e-07 | 4.7e-09 | 2.0e-02 | 0.36 |
| 3.4 (400) | 1.6e-08 | 4.7e-10 | 2.1e-02 | 0.37 |
| 3.425 (240) | 3.5e-06 | 7.4e-09 | 2.1e-02 | 0.37 |
| 3.425 (400) | 7.3e-09 | 2.1e-10 | 2.1e-02 | 0.37 |
| 3.45 (240) | 1.8e-06 | 5.2e-09 | 2.2e-02 | 0.37 |
| 3.45 (400) | 2.3e-09 | 9.2e-11 | 2.2e-02 | 0.37 |
| 3.475 (240) | 7.2e-07 | 3.7e-09 | 2.2e-02 | 0.37 |
| 3.475 (400) | 2.5e-10 | 3.9e-11 | 2.2e-02 | 0.37 |
| 3.5 (240) | 7.9e-08 | 2.6e-09 | 2.2e-02 | 0.37 |
| 3.55 (240) | 5.1e-08 | 9.6e-10 | 2.3e-02 | 0.38 |
| 3.6 (240) | 1.4e-08 | 3.1e-10 | 2.3e-02 | 0.38 |
| 3.65 (240) | 2.9e-09 | 9.7e-11 | 2.4e-02 | 0.39 |
| 3.7 (240) | 6.9e-11 | 2.2e-11 | 2.4e-02 | 0.39 |
| 3.8 (240) | 4.0e-12 | 3.4e-12 | 2.5e-02 | 0.40 |

Both pairs rerun at D = 3.4, 3.5, 3.55, 3.6 for l = 2 and 4, leading Re λ against the real rate:

| D | l | (i) | (ii) | real | (i) - real | (ii) - real | kmax 0 (inconsistent) |
|---|---|---|---|---|---|---|---|
| 3.4 | 2 | +0.617 | +0.385 | +0.326 | +0.291 | +0.059 | +0.414 |
| 3.4 | 4 | +0.694 | +0.563 | +0.473 | +0.221 | +0.090 | +0.595 |
| 3.5 | 2 | +0.519 | +0.164 | +0.104 | +0.414 | +0.060 | +0.194 |
| 3.5 | 4 | +0.660 | +0.274 | +0.139 | +0.521 | +0.135 | +0.311 |
| 3.55 | 2 | +0.457 | +0.059 | +0.002 | +0.455 | +0.057 | +0.089 |
| 3.55 | 4 | +0.595 | +0.107 | -0.036 | +0.631 | +0.142 | +0.146 |
| 3.6 | 2 | +0.394 | -0.040 | -0.093 | +0.487 | +0.053 | -0.010 |
| 3.6 | 4 | +0.510 | -0.060 | -0.204 | +0.715 | +0.144 | -0.020 |

Both consistent averages stay above the real rate at every D and l, so the statement that the averaged background
grows faster than the real one is kept. The margin is +0.05 to +0.14 for (ii) and +0.22 to +0.72 for (i), so how much
faster depends on the average. D where the leading Re λ crosses 0, linear between the two D around it (blank: none
in the range; (i) is still positive at D = 3.6, (ii) was run only at l = 2 and 4):

| l | frozen kmax 0 | frozen kmax 10 | frozen (i) | frozen (ii) | real |
|---|---|---|---|---|---|
| 2 | 3.595 | 3.551 |  | 3.580 | 3.551 |
| 4 | 3.594 | 3.539 |  | 3.582 | 3.540 |
| 6 | 3.587 | 3.528 |  |  | 3.529 |
| 8 | 3.581 | 3.520 |  |  | 3.521 |
| 12 | 3.572 | 3.510 |  |  | 3.510 |

Light rings of the averaged backgrounds. The rings of a static metric are the extrema of V = α² / x² − a²
(`avgV`; with g = x α α_x − α² − x³ a a_x = x³ V_x / 2, the sign changes of g). The planted case c = 1.3, a = 1 + 6 x²
has its extrema at x = 0.477917228 and 0.785235712 (roots of 2 β s² − β c² s + c² = 0, s = x²) and every average
reproduces them to 1e-9. Each column is one way to average the series (min x / max x):

- A means of a and c; B means of a and α; C means of a² and α²; D means of ln a and ln α;
- E the stationary points of the mean ray energy p + (c / x) √(p² + a²) at fixed p and x;
- F means of ln c and a² (the pair (i)).

| D | A | B | C | D | E | F |
|---|---|---|---|---|---|---|
| 3.2 | 0.0220 / 0.0571 | 0.0238 / 0.0653 | 0.0275 / 0.0631 | 0.0225 / 0.0670 | 0.0235 / 0.0639 | 0.0223 / 0.0642 |
| 3.3 | 0.0348 / 0.0734 | 0.0384 / 0.0822 | 0.0490 / 0.0754 | 0.0345 / 0.0863 | 0.0376 / 0.0802 | 0.0346 / 0.0839 |
| 3.4 | 0.0508 / 0.0859 | 0.0572 / 0.0936 | none | 0.0487 / 0.1025 | 0.0554 / 0.0916 | 0.0487 / 0.1009 |
| 3.425 | 0.0555 / 0.0882 | 0.0630 / 0.0951 | none | 0.0527 / 0.1060 | 0.0609 / 0.0933 | 0.0526 / 0.1046 |
| 3.45 | 0.0608 / 0.0899 | 0.0698 / 0.0956 | none | 0.0568 / 0.1092 | 0.0670 / 0.0943 | 0.0567 / 0.1080 |
| 3.475 | 0.0667 / 0.0909 | 0.0786 / 0.0939 | none | 0.0611 / 0.1122 | 0.0744 / 0.0938 | 0.0610 / 0.1112 |
| 3.5 | 0.0740 / 0.0904 | none | none | 0.0657 / 0.1148 | none | 0.0654 / 0.1141 |
| 3.55 | none | none | none | 0.0759 / 0.1188 | none | 0.0752 / 0.1189 |
| 3.6 | none | none | none | 0.0882 / 0.1205 | none | 0.0867 / 0.1216 |
| 3.65 | none | none | none | 0.1101 / 0.1122 | none | 0.1026 / 0.1196 |
| 3.7 | none | none | none | none | none | none |
| 3.8 | none | none | none | none | none | none |

The answer depends on the average. At D = 3.5 A has an extremum (x = 0.074), while B, C and E have none; at D = 3.55
only the log means D and F still have one, and they keep it to D = 3.65. An extremum is necessary and not sufficient
for growth: (ii) has Re λ ≤ 0 at D = 3.6 while D and F still have a ring there, and no loss of the ring is
extrapolated here. The harmonic counts of the real background agree (kmax 10 against all: |Δ| ≤ 6e-3 at D = 3.55 to 3.7,
l = 2 to 12, and the crossing agrees to 0.001).

## 4. Where the real ring is born

Real backgrounds at D = 3.425, 3.45 and 3.475 (`lowDmac15_*_M160`), sampled with 240 and 400 nodes, rings after one
half echo from `light_rays.py rings`:

| D | nq | x stable | x unstable | distance | distance^2 | trace (stable) | slope_miss |
|---|---|---|---|---|---|---|---|
| 3.2 | 400 | 0.02971 | 0.06579 | 0.03608 | 1.302e-03 | -0.2278 | 4.9e-03 |
| 3.3 | 400 | 0.04396 | 0.08363 | 0.03967 | 1.574e-03 | -1.6689 | 7.1e-04 |
| 3.4 | 400 | 0.06401 | 0.09498 | 0.03098 | 9.596e-04 | -1.9519 | 2.2e-05 |
| 3.425 | 240 | 0.07074 | 0.09593 | 0.02519 | 6.344e-04 | -1.4339 | 1.1e-03 |
| 3.425 | 400 | 0.07074 | 0.09593 | 0.02519 | 6.344e-04 | -1.4336 | 1.2e-05 |
| 3.45 | 240 | 0.07950 | 0.09477 | 0.01527 | 2.332e-04 | -0.2512 | 5.8e-04 |
| 3.45 | 400 | 0.07950 | 0.09477 | 0.01527 | 2.332e-04 | -0.2517 | 5.7e-06 |
| 3.475 | 240 | none | none | | | | 3.0e-04 |
| 3.475 | 400 | none | none | | | | 2.3e-06 |

| fit of distance^2 linear in D through two consecutive D, zero at | D |
|---|---|
| consecutive D 3.2, 3.3 | 2.7206 |
| consecutive D 3.3, 3.4 | 3.5562 |
| consecutive D 3.4, 3.425 | 3.4738 |
| consecutive D 3.425, 3.45 | 3.4645 |

The stable ring's x agrees between 240 and 400 nodes to 5e-6, and at D = 3.475 both find no ring (best residual
6.9e-2 for the other starts). The ring pair does not merge in x with a square-root law: the distance between the rings
is 0.0361, 0.0397, 0.0310, 0.0252, 0.0153 at D = 3.2, 3.3, 3.4, 3.425, 3.45 and the fits through consecutive D give
zeros at 2.72 to 3.56. The stable ring's half-echo trace goes −0.23, −1.67, −1.95, −1.43, −0.25: it does not reach −2
and flip, and it does not go to +2 either. D_birth lies between 3.45 and 3.475 (*numerical evidence*, one D grid of
0.025).

Rates at D = 3.425, 3.45 and 3.475, l = 2 to 24 (`ring_waves_rates.csv` and the `merge` of `scan/birth_*.csv` into
`ring_waves_cause_rates.csv`):

| l | D 3.425 | D 3.45 | D 3.475 | D 3.55 | D 3.6 | D 3.65 | D 3.7 |
|---|---|---|---|---|---|---|---|
| 2 | +0.269 | +0.213 | +0.158 | +0.002 | -0.093 | -0.181 | -0.263 |
| 3 | +0.344 | +0.273 | +0.201 | -0.010 | -0.143 | -0.268 | -0.383 |
| 4 | +0.397 | +0.313 | +0.227 | -0.036 | -0.204 | -0.363 | -0.516 |
| 6 | +0.470 | +0.369 | +0.257 | -0.102 | -0.341 | -0.568 | -0.791 \* |
| 8 | +0.521 | +0.407 | +0.273 | -0.178 | -0.480 | -0.781 | -1.011 |
| 12 | +0.590 | +0.459 | +0.287 | -0.340 | -0.810 \* | -1.106 \* | -1.240 \* |
| 16 | +0.633 | +0.496 | +0.291 | -0.509 | not settled | -1.126 \* | -1.136 \* |
| 24 | +0.680 | +0.547 | +0.285 | -0.761 \* | -0.967 \* | -1.161 \* | -1.298 \* |

\* moved by more than 0.01 in one of the three checks of ring_waves.py.

D = 3.6, l = 16 is not settled. The leading Re λ at the step dξ = 0.02, 0.0125, 0.01, 0.0075, 0.006 and 0.005 is −0.926,
−1.021, −1.064, −1.072, −1.036 and −1.042 (`scan/l16_dxi*.csv` of the raw folder, one run each, the same state and
x_min), so the four finest steps spread over 0.036 and no digit past the first is read. The row of dξ = 0.02 is dropped
from `ring_waves_cause_rates.csv`. A second program's −1.080 lies 0.01 to 0.04 below the finer values (*numerical
evidence*, the value is about −1.04 to −1.08).

| D | best l | largest Re lambda |
|---|---|---|
| 3.425 | 24 | +0.6796 |
| 3.45 | 24 | +0.5475 |
| 3.475 | 16 | +0.2908 |
| 3.55 | 2 | +0.0022 |
| 3.6 | 2 | -0.0930 |
| 3.65 | 2 | -0.1813 |
| 3.7 | 2 | -0.2628 |

All rates for l = 2 to 24 are positive at D = 3.425 to 3.475. The largest one is at l = 24 down to D = 3.45 and falls
from +0.68 to +0.29 at D = 3.475, with the l dependence flat from l = 6 to 24 there (+0.257 to +0.291).

## 5. Explanation (a), slow leak of light

The count of rays still inside after k half echoes (20000 rays, `leak`) gives K₂₃ = ln(N₂/N₃)/T_half, and the
prediction λ = n/2 − K₂₃/2. K₃₅ is only a bound where N₅ < 20.

| D | after 1 | after 2 | after 3 | after 5 | K_1_2 | K_2_3 | K_3_5 | n/2 - K_2_3/2 |
|---|---|---|---|---|---|---|---|---|
| 3.2 | 9098 | 2970 | 1574 | 1018 | 0.7235 | 0.4103 | 0.1408 | +0.3948 |
| 3.3 | 7908 | 2023 | 938 | 505 | 0.8345 | 0.4705 | 0.1895 | +0.4148 |
| 3.4 | 6755 | 1439 | 487 | 201 | 0.9187 | 0.6437 | 0.2629 | +0.3781 |
| 3.425 | 6489 | 1297 | 389 | 123 | 0.9517 | 0.7118 | 0.3403 | +0.3566 |
| 3.45 | 6190 | 1149 | 311 | 55 | 0.9910 | 0.7690 | 0.5098 | +0.3405 |
| 3.475 | 5937 | 1071 | 249 | 10 | 1.0040 | 0.8553 | 0.7392 (bound) | +0.3099 |
| 3.5 | 5698 | 983 | 189 | 3 | 1.0268 | 0.9635 | 0.6562 (bound) | +0.2682 |
| 3.55 | 5217 | 849 | 100 | 0 | 1.0555 | 1.2434 | 0.4678 (bound) | +0.1533 |
| 3.6 | 4754 | 726 | 53 | 0 | 1.0885 | 1.5161 | 0.2823 (bound) | +0.0420 |
| 3.65 | 4368 | 618 | 32 | 0 | 1.1302 | 1.7111 | 0.1358 (bound) | -0.0306 |
| 3.7 | 4064 | 547 | 26 | 0 | 1.1575 | 1.7583 | 0.0757 (bound) | -0.0292 |
| 3.8 | 3535 | 429 | 8 | 0 | 1.2170 | 2.2978 | -0.2644 (bound) | -0.2489 |
| 4 | 2824 | 297 | 1 | 0 | 1.3073 | 3.3051 | -0.8695 (bound) | -0.6525 |

| D | n / 2 - K_2_3 / 2 | largest measured Re lambda | at l | prediction - measured |
|---|---|---|---|---|
| 3.2 | +0.3948 | +0.5974 | 64 | -0.2025 |
| 3.3 | +0.4148 | +0.6482 | 64 | -0.2335 |
| 3.4 | +0.3781 | +0.6972 | 64 | -0.3191 |
| 3.425 | +0.3566 | +0.6796 | 24 | -0.3230 |
| 3.45 | +0.3405 | +0.5475 | 24 | -0.2070 |
| 3.475 | +0.3099 | +0.2908 | 16 | +0.0191 |
| 3.5 | +0.2682 | +0.1390 | 4 | +0.1293 |
| 3.55 | +0.1533 | +0.0022 | 2 | +0.1511 |
| 3.6 | +0.0420 | -0.0930 | 2 | +0.1350 |
| 3.65 | -0.0306 | -0.1813 | 2 | +0.1508 |
| 3.7 | -0.0292 | -0.2628 | 2 | +0.2337 |
| 3.8 | -0.2489 | -0.4068 | 2 | +0.1579 |
| 4 | -0.6525 | -0.6457 | 2 | -0.0069 |

The prediction crosses 0 at D 3.629.

The leak rises with D and the prediction falls with it, so the sign pattern is right. Quantitatively it fails: the
prediction is off by +0.13 at D = 3.5, +0.16 at 3.8, and crosses 0 at 3.629, 0.078 above the measured 3.551. At D = 3.2
to 3.45 the prediction is below the largest rate by 0.2 to 0.3, the rate being that of l = 24 to 64 on the ring. So (a)
is not a law. It is a monotone companion of the flux, which is shown in section 6.

## 6. The window from D_birth to 3.55

| D | 2 Re lambda | feed | -flux | K_2_3 | -flux / K_2_3 |
|---|---|---|---|---|---|
| 3.4 | +0.9463 | +1.1905 | 0.2442 | 0.6437 | 0.379 |
| 3.425 | +0.7932 | +1.1595 | 0.3664 | 0.7118 | 0.515 |
| 3.45 | +0.6270 | +1.1358 | 0.5089 | 0.7690 | 0.662 |
| 3.475 | +0.4538 | +1.1196 | 0.6659 | 0.8553 | 0.779 |
| 3.5 | +0.2780 | +1.1102 | 0.8322 | 0.9635 | 0.864 |
| 3.55 | -0.0715 | +1.1076 | 1.1790 | 1.2434 | 0.948 |
| 3.6 | -0.4088 | +1.1205 | 1.5293 | 1.5161 | 1.009 |
| 3.8 | -1.5365 | +1.2505 | 2.7869 | 2.2978 | 1.213 |
[     0 s] tables: PASS

The flux per unit energy through x = 1 against the leak rate of light, l = 4. The ratio rises smoothly from 0.38 at D =
3.4 to 1.21 at D = 3.8 and passes 1 near D = 3.6. There is no jump at the death of the ring pair (D = 3.45 to 3.475).
For the weight x⁰ the feed (vol + dc + da) is 1.11 to 1.19 from D = 3.4 to 3.55, so growth continues exactly as long as
the flux stays below it: the flux equals the feed at D = 3.54, K₂₃ at 3.53, and 2 Re λ = 0 at D = 3.54 (l = 4). Whether
the flux follows how long light stays is read as K₂₃ against −flux: within 6% at D = 3.55 and 3.6, 14% below at D = 3.5,
and 34% below at D = 3.45, where a ring holds light that the count of two to three half echoes does not see yet. K₂₃ was
chosen after seeing the table, over K₁₂ (1.0 to 1.1, nearly flat) and K₃₅ (a bound).

## 7. What this does not say

- The energy split is one of many: the shares of section 2 (work 1.02 to 1.15 of the fall) hold for the weights c xᵖ
  with p = 0, 1, 2 only, and are not a statement about the cause. With a weight that vanishes at x = 1 there is no
  flux through x = 1 to be the cause.
- The leak is a count of null rays on the fixed background, and the wave's flux is a field quantity. Their agreement
  within 5% to 35% over the window is a correlation along D, with each measured at the same D, not a derivation.
- The averaged and frozen backgrounds are not solutions of Einstein's equations, and which of them has a ring, and how
  much faster it grows than the real background, depends on how the series is averaged. Six averages are tried; the
  list is not exhaustive.
- D = 3.1 was not run.
- The error bars in the tables are not error bars: the rows carry the convergence checks of `ring_waves.py` (grid,
  time step, x_min; \* marks a move above 0.01) and the second method's distance. The ± of a crossing is the spacing of
  the D grid (0.05 to 0.1), linear between the two D.

## 8. Forecasts scored

| forecast | result | score |
|---|---|---|
| F1: the largest rate over l = 2 to 24 crosses 0 at D = 3.55 (3.53 to 3.58) | 3.551 | met |
| F1: rates at D = 3.55, 3.6, 3.65, 3.7 inside the stated ranges | +0.002, −0.093, −0.181, −0.263 | met |
| F1: best l is 3 to 6 at D = 3.55 and 2 to 4 at 3.6 | l = 2 at both | missed at 3.55, met at 3.6 |
| F1: two harmonic counts of the background agree to 0.01 | 6e-3 at most (D = 3.6, l = 12) | met |
| F2(a): K large (1.5 to 3) at D = 3.5 | K₂₃ = 0.96 | missed |
| F2(a): refuted if the prediction is off by more than 0.15 at D = 3.8 or the zero is more than 0.05 away | +0.158 at 3.8; zero 3.629 against 3.551 | (a) is not exact: its refutation bars are met |
| F2(b): growth dies on the echo average at D = 3.5 (55%) | kmax 0 (inconsistent) +0.31 against +0.14 at l = 4; consistent pairs (i) +0.66, (ii) +0.27 | refuted |
| F2(b): D = 3.2 to 3.4 keep growth on the echo average | yes (+0.41 to +0.73) | met |
| F2(c)1: the terms sum to 2 Re λ | all 40 rows to 1.1e-4 | met, true by construction |
| F2(c)2: the flux changes little, the volume terms carry the sign change | the work carries 102%, the feed 2.4% (weight c x^p only) | refuted for c x^p |
| F2(c)3: the volume growth sits at x > 0.7 (at least 60%) | 4.6% to 43% of the vol integral | refuted |
| F2(c)4: the planted flat-space test sums to the exact rate | `flat` PASS, relative 3.4e-6 at most | met |
| F5 row 1: the sum rule for p = 1, 2; the work carries over 70% | gap ≤ 1.1e-4; 110% and 115% (weight c x^p only) | met (after the transport weight was fixed, F8) |
| F5 row 2: the averaged state has a ring at D = 3.5 and none at 3.8, lost between 3.6 and 3.7 | withdrawn: the ring equation was not that of a metric; see F12 | withdrawn |
| F5 row 2: the frozen zero is at 3.62 (3.58 to 3.70) and within 0.05 of the ring loss | (ii) 3.580 and 3.582, (i) none by D = 3.6; the ring loss is withdrawn | withdrawn |
| F5 row 3: the first D without a closed ray is 3.475 | 3.475 | met |
| F5 row 3: S2 (the stable ring's trace passes −2) at 60% | the trace turns back from −1.95 to −0.25 | refuted |
| F5 row 3: rates positive for l = 2 to 16 at D = 3.425 to 3.475 | +0.158 to +0.633 | met |
| F5 row 4: −flux / K₂₃ in 0.7 to 1.3 at D = 3.5, 3.6, 3.8 and below 0.7 at D = 3.4 | 0.864, 1.009, 1.213 and 0.379 | met (K₂₃ chosen after seeing the table) |
| F7: the stable ring's trace reaches −2 near D = 3.42 | no (−1.43 at 3.425) | refuted |
| F7: the last D with a closed ray is 3.45 or 3.475; the square-root law is not usable | 3.45; the fits give 2.72 to 3.56 | met |
| F7: refutation "a stable ring at D = 3.45" | stable ring at 3.45 (trace −0.25) | the statement "unstable ones with negative trace" refuted |
| F9: rates at D = 3.425, 3.45, 3.475 (l 24, 12, 4) in the stated ranges | all inside | met |
| F9: the l of the largest rate is 4 to 12 at D = 3.475 | l = 16 (+0.2908 against +0.287 at l = 12) | missed by one grid step |
| F10: −flux / K₂₃ below 0.7 at D = 3.425, 3.45 and in 0.7 to 1.3 at D = 3.475, 3.55 | 0.515, 0.662, 0.779, 0.948 | met |
| F10: 2 Re λ at l = 4, D = 3.55 in 0 to −0.07 | −0.0715 | 0.0015 outside |
| F11: every plain control run exits 0 and every mutated one exits 1 | all as forecast for the controls of section 9 that it named; its `avgring` runs are replaced by the F12 runs | met |
| F12: the V table repeats the five earlier readings; D has extrema at D = 3.5 | A, B, C, E, D as read; D and F to 3.65, not 3.6 | met, one step more for D and F |
| F12: neither consistent pair is above the real rate at D = 3.55 and 3.6 (the statement is withdrawn there) | both above at every D and l, by +0.05 to +0.72 | refuted |
| F8: the weighted sum rule closes after the transport weight is corrected | gap ≤ 1.1e-4 | met (the first run double-weighted the transport, gap 0.4 to 1.8, and was rerun) |

F2(a) was "supported only if both agree within 0.1 at every D from 3.2 to 4": it does not (differences −0.32 to
+0.23). The wall times forecast in F3, F4, F6 and F9 were met or beaten; F10's runs took 3 minutes in all where 40 were
forecast.

## 9. Checks

Each command runs from `solver/newmath` with `~/Source/venv-1326k/bin/python`; the logs are in `mut/` of the raw folder
(`final_*.log`, `final2_*.log`, `flat_*.log`, `energy_notrans.log`, `frozen_noharm.log`) and `logs/mut_energy_*.log`.

| command | exit | decisive line |
|---|---|---|
| `ring_waves_cause.py flat` | 0 | PASS (exact flat-space rates and the static D = 3.4 operator agree to 5e-6) |
| `flat --mutate=novol`, `noflux`, `signflux` | 1, 1, 1 | 48 FAILED each |
| `identity` | 0 | PASS |
| `identity --mutate=novol` / `notrans` | 1 / 1 | 6 FAILED / 4 FAILED |
| `energy ... --mutate=nodc`, `novol`, `noflux`, `signflux`, `notrans` | 1 each | 1 FAILED (the terms miss 2 Re lambda by more than the bar) |
| `energy ... --mutate=noda` | 0 at bar 1e-2, 1 at bar 1e-3 | gap −6.1e-3 (the bar was tightened after this run) |
| `frozen ... --kmax=0` / `--mutate=noharm` | 0 / 1 | PASS / 2 rows kept more harmonics than --kmax |
| `avgV` (15 states) / `--mutate=novterm` | 0 / 1 | planted extrema to 1e-9 / planted check FAILED |
| `consist` / `--mutate=nolog` | 0 / 1 | PASS / 15 FAIL rows, the (i) rows |
| `frozen ... --kmax=i,ii` / `--mutate=nocx` | 0 / 1 | PASS / the (ii) coefficient check FAILED |
| `leak` / `--mutate=nonorm` | 0 / 1 | K₃₅ relative miss 1.0e+00 against the bar 0.001 |
| `tables` / `--mutate=gap` | 0 / 1 | PASS / 42 file bars failed |
| `plot_ring_waves_cause.py --check` / `--mutate=shift` | 0 / 1 | is current / DIFFERS |

Regenerate: `python3 solver/newmath/ring_waves_cause.py tables` (exit 0; the file bars are the sum rule 1e-3, the second
method 1e-2, the harmonic counts 1e-2, the half-echo trace 1e-5, and nq 240 against 400 within 1e-4);
`python3 solver/newmath/plot_ring_waves_cause.py --check` for the picture.

## 10. When in the half echo the wave gains and loses (#1335)

Code `solver/newmath/ring_waves_pulse.py` and `plot_ring_waves_pulse.py`; tables `ring_waves_pulse.csv`,
`ring_waves_pulse_spells.csv` and `ring_waves_pulse_series.csv` (the 97 moments of every run); raw output in
`I1335-pulse-dh370/`, round `r4/` (the rounds before it are void, see its README). `ring_waves_cause.py energy
--series=` writes, at every whole time step of the half echo, each term of the energy identity over the energy E for
the weights x⁰ (c xᵖ with p = 0), 1 (E = ∫ xⁿ G dx) and x⁻ⁿ (E = ∫ G dx). The identity has one more term than section 1
lists: the energy does not vanish at the inner edge, so every weight has −u F at x_min (`inner`). Without it the weight
x⁰ missed the pointwise rate by 1.3×10⁻² at D = 3.45, l = 2 in an earlier round.

![When in the half echo a wave gains and loses, D 3.5, l = 4](../solver/newmath/ring_waves_pulse.svg)

**Verdict** (*numerical evidence*, D = 3.4 to 3.8, l = 2, 4, 8, the same states and grids as section 2).

- Only the mean over the half echo is fixed. For each weight the mean of d ln E/dτ is 2 Re λ to 5×10⁻⁴ (the check
  below), but the rate at a moment is not: at D = 3.5, l = 4 the three weights agree on the sign at 50 of 96 moments
  (all gain), and disagree at 46. So "the wave gains here and loses there" is a statement about a weight, as the split
  of feed and flux is (section 1). Where the three agree, the table below gives real gain and real loss; the rest is
  disputed.
- The real gain falls and the real loss rises with D, as the mean does: l = 4 has real gain at 0.66 of the moments at
  D = 3.4 and none at 3.8, where all the moments are real loss. At D = 3.5 there is real gain and no real loss for
  l = 4 and 8; l = 2 has 0.17 real loss.
- The flux does not lag the closed spell by the travel time of light. The travel time from x = 0.1 to 1 is 0.465 to
  0.472 T at every D. The measured lag of the loss behind the closed spell is 0.50 to 0.78 T for p = 0, 0.25 to 0.62 T
  for the weight 1 and 0.19 to 0.40 T for x⁻ⁿ, so it moves with the weight and with D; within 0.10 T of the travel time
  at 2, 8 and 2 of 18 runs. The correlation behind each lag is 0.64 to 0.92.
- The share of the loss that falls into the closed spell moved by the travel time depends on the weight. For p = 0 it is
  about the share of time (0.23 to 0.55 against 0.27 to 0.47); for the weight 1 it is above the share of time at every
  D and l, and for x⁻ⁿ it is 0.5 to 1.05. Including the whole stretch from the start of the spell to its end plus the
  travel time, p = 0 puts 0.59 to 0.94 of the loss into 0.74 to 0.94 of the time. No weight-free statement about where
  the loss falls is made here.

*Names.* The closed spell is the moment range where the V of section 3, frozen at that moment, has no minimum in
0.01 < x < 1, so light cannot circle ("nowell"); the open spell ("well") is its complement. At D = 3.5 the closed spell
runs from 0.377 to 0.697 of the half echo (τ = 0 at the start of the saved state); another program has "about 0.39 to
0.69". Both spells are in `ring_waves_pulse_spells.csv`; the tables below use the closed one. A share is the integral of
the loss over the window divided by the integral over the half echo; the loss is −(flux + transport + inner) and the
gain is the feed (`vol` + `dc_t` + `dc_x` + `da_t` + `da_x` + `dw_t`), so rate = gain − loss. A share above 1 means the
loss outside the window is negative there.

*Travel time.* A ray launched at a moment of the closed spell from x = 0.1 follows dx/dτ = x + c on the background of
that moment and the later ones; the table gives the mean of the time to x = 1 over the launches in the spell, in
fractions of T (0.52 to 0.54 for the open spell). The lag is the lag of the peak of the cyclic cross correlation of the
spell's 0/1 indicator with the loss, with a parabola through the peak, in fractions of T. The shifted spell is the
closed spell moved by the travel time; the extended spell runs from its start to its end plus the travel time.

Lag against travel time:

| D | l | light travel x 0.1 to 1 | delay p = 0 | delay weight 1 | delay weight x^-n |
|---|---|---|---|---|---|
| 3.4 | 2 | 0.472 | 0.679 | 0.261 | 0.190 |
| 3.4 | 4 | 0.472 | 0.781 | 0.259 | 0.203 |
| 3.4 | 8 | 0.472 | 0.499 | 0.252 | 0.210 |
| 3.45 | 2 | 0.468 | 0.655 | 0.297 | 0.213 |
| 3.45 | 4 | 0.468 | 0.725 | 0.289 | 0.226 |
| 3.45 | 8 | 0.468 | 0.497 | 0.292 | 0.238 |
| 3.5 | 2 | 0.466 | 0.641 | 0.367 | 0.231 |
| 3.5 | 4 | 0.466 | 0.696 | 0.339 | 0.247 |
| 3.5 | 8 | 0.466 | 0.752 | 0.339 | 0.264 |
| 3.55 | 2 | 0.465 | 0.626 | 0.441 | 0.248 |
| 3.55 | 4 | 0.465 | 0.673 | 0.478 | 0.265 |
| 3.55 | 8 | 0.465 | 0.722 | 0.539 | 0.287 |
| 3.6 | 2 | 0.465 | 0.624 | 0.482 | 0.275 |
| 3.6 | 4 | 0.465 | 0.665 | 0.542 | 0.294 |
| 3.6 | 8 | 0.465 | 0.708 | 0.624 | 0.324 |
| 3.8 | 2 | 0.470 | 0.602 | 0.527 | 0.344 |
| 3.8 | 4 | 0.470 | 0.627 | 0.580 | 0.372 |
| 3.8 | 8 | 0.470 | 0.573 | 0.543 | 0.400 |

Share of the total loss in the shifted spell and in the extended spell, against their shares of the time:

| D | l | closed spell, share of time | loss in the shifted spell, p = 0 / 1 / x^-n | extended spell, share of time | loss in the extended spell, p = 0 / 1 / x^-n |
|---|---|---|---|---|---|
| 3.4 | 2 | 0.273 | 0.28 / 0.40 / 0.61 | 0.744 | 0.59 / 0.88 / 1.09 |
| 3.4 | 4 | 0.273 | 0.23 / 0.45 / 0.74 | 0.744 | 0.66 / 0.97 / 1.24 |
| 3.4 | 8 | 0.273 | 0.44 / 0.56 / 1.05 | 0.744 | 0.82 / 1.13 / 1.56 |
| 3.45 | 2 | 0.296 | 0.33 / 0.41 / 0.56 | 0.764 | 0.65 / 0.83 / 0.97 |
| 3.45 | 4 | 0.296 | 0.27 / 0.42 / 0.60 | 0.764 | 0.65 / 0.86 / 1.02 |
| 3.45 | 8 | 0.296 | 0.32 / 0.46 / 0.67 | 0.764 | 0.75 / 0.91 / 1.07 |
| 3.5 | 2 | 0.320 | 0.37 / 0.43 / 0.55 | 0.786 | 0.70 / 0.81 / 0.92 |
| 3.5 | 4 | 0.320 | 0.32 / 0.42 / 0.55 | 0.786 | 0.68 / 0.81 / 0.93 |
| 3.5 | 8 | 0.320 | 0.30 / 0.41 / 0.55 | 0.786 | 0.72 / 0.82 / 0.93 |
| 3.55 | 2 | 0.345 | 0.41 / 0.45 / 0.55 | 0.810 | 0.74 / 0.82 / 0.90 |
| 3.55 | 4 | 0.345 | 0.36 / 0.43 / 0.53 | 0.810 | 0.73 / 0.81 / 0.90 |
| 3.55 | 8 | 0.345 | 0.33 / 0.40 / 0.51 | 0.810 | 0.74 / 0.79 / 0.88 |
| 3.6 | 2 | 0.370 | 0.44 / 0.47 / 0.56 | 0.835 | 0.78 / 0.83 / 0.90 |
| 3.6 | 4 | 0.370 | 0.40 / 0.45 / 0.53 | 0.835 | 0.77 / 0.82 / 0.89 |
| 3.6 | 8 | 0.370 | 0.37 / 0.41 / 0.50 | 0.835 | 0.78 / 0.80 / 0.87 |
| 3.8 | 2 | 0.474 | 0.54 / 0.56 / 0.63 | 0.943 | 0.93 / 0.94 / 0.95 |
| 3.8 | 4 | 0.474 | 0.53 / 0.54 / 0.59 | 0.943 | 0.93 / 0.94 / 0.95 |
| 3.8 | 8 | 0.474 | 0.55 / 0.55 / 0.56 | 0.943 | 0.94 / 0.94 / 0.95 |

Mean rate and the moments where all three weights agree in sign (the fractions are of the 96 moments):

| D | l | 2 Re lambda | mean rate p = 0 / 1 / x^-n | real gain | real loss | disputed |
|---|---|---|---|---|---|---|
| 3.4 | 2 | +0.6527 | +0.6527 / +0.6527 / +0.6527 | 0.562 | 0.000 | 0.438 |
| 3.4 | 4 | +0.9463 | +0.9463 / +0.9463 / +0.9463 | 0.656 | 0.000 | 0.344 |
| 3.4 | 8 | +1.2109 | +1.2109 / +1.2109 / +1.2109 | 0.719 | 0.000 | 0.281 |
| 3.45 | 2 | +0.4262 | +0.4262 / +0.4261 / +0.4262 | 0.521 | 0.000 | 0.479 |
| 3.45 | 4 | +0.6270 | +0.6269 / +0.6269 / +0.6269 | 0.594 | 0.000 | 0.406 |
| 3.45 | 8 | +0.8132 | +0.8132 / +0.8131 / +0.8132 | 0.656 | 0.000 | 0.344 |
| 3.5 | 2 | +0.2089 | +0.2089 / +0.2089 / +0.2091 | 0.406 | 0.167 | 0.427 |
| 3.5 | 4 | +0.2780 | +0.2780 / +0.2780 / +0.2781 | 0.521 | 0.000 | 0.479 |
| 3.5 | 8 | +0.2548 | +0.2548 / +0.2548 / +0.2549 | 0.521 | 0.000 | 0.479 |
| 3.55 | 2 | +0.0043 | +0.0044 / +0.0043 / +0.0048 | 0.292 | 0.385 | 0.323 |
| 3.55 | 4 | -0.0715 | -0.0714 / -0.0715 / -0.0712 | 0.094 | 0.385 | 0.521 |
| 3.55 | 8 | -0.3564 | -0.3563 / -0.3564 / -0.3561 | 0.000 | 0.510 | 0.490 |
| 3.6 | 2 | -0.1861 | -0.1861 / -0.1861 / -0.1860 | 0.073 | 0.469 | 0.458 |
| 3.6 | 4 | -0.4088 | -0.4088 / -0.4088 / -0.4088 | 0.042 | 0.531 | 0.427 |
| 3.6 | 8 | -0.9608 | -0.9608 / -0.9608 / -0.9608 | 0.000 | 0.823 | 0.177 |
| 3.8 | 2 | -0.8136 | -0.8136 / -0.8136 / -0.8136 | 0.000 | 0.750 | 0.250 |
| 3.8 | 4 | -1.5365 | -1.5365 / -1.5365 / -1.5365 | 0.000 | 1.000 | 0.000 |
| 3.8 | 8 | -2.4504 | -2.4504 / -2.4504 / -2.4504 | 0.000 | 1.000 | 0.000 |

**Forecasts scored** (written in `forecast.md` of the raw folder before the runs).

| forecast | result | score |
|---|---|---|
| the lag is within 0.10 T of the travel time at 14 of 18 runs | 2 (p = 0), 8 (weight 1), 2 (x⁻ⁿ) of 18 | refuted |
| the loss share of the window exceeds its time share at 14 of 18 | shifted spell 12, 18, 18; extended spell 1, 10, 18 (p = 0, 1, x⁻ⁿ) | met for the weights 1 and x⁻ⁿ in the shifted spell; refuted for p = 0 there (12) and for p = 0 and 1 in the extended spell |
| the three weights agree in sign at more than 70 % of the moments | 5 of 18 runs (agreement 0.48 to 1.00 of the moments) | refuted |

**Checks.** Each command runs from `solver/newmath` with `~/Source/venv-1326k/bin/python`; logs in `r4/logs/` of the raw
folder. The bars were set before the runs: the sum over the half echo 1e-3, the table 1e-3, the pointwise rate 1e-2.

| command | exit | decisive line |
|---|---|---|
| `ring_waves_pulse.py planted` | 0 | spell finder 0 of 200 differ, ray 1.9e-6, lag 16.397 for 16.4, window share exact, FFT rate 4.6e-14 |
| `planted --mutate=wrongdv` / `wrongray` / `lag` / `nofft` | 1 each | 1 FAILED |
| `run` (18 runs) | 0 | PASS; sum gap at most 4.6e-4, table gap 5e-7, pointwise miss at most 1.9e-4 |
| `run --mutate=signflux` / `notrans` | 1 / 1 | 18 FAILED each |
| `ring_waves_cause.py identity` / `--mutate=noinner` | 0 / 1 | PASS / FAILED |
| `plot_ring_waves_pulse.py --check` / `--mutate=shift` | 0 / 1 | is current / DIFFERS |

Regenerate: `ring_waves_cause.py energy ... --series=` per (D, l) (the commands are in `r4/jobs/energy.txt`), then
`ring_waves_pulse.py merge ring_waves_pulse_series.csv series_*.csv` and `ring_waves_pulse.py run
ring_waves_pulse_series.csv ring_waves_cause_energy.csv <bg dir> --csv=ring_waves_pulse.csv
--spells=ring_waves_pulse_spells.csv` (it appends, so start from empty files).
