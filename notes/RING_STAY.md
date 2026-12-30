# How long light stays just above the end of the light rings (#1335)

Follows section 2 of [RING_END.md](RING_END.md), whose map forecast of the number of half echoes missed its bar by 31 to
32 % at D 3.475 and 3.5. Status words as in [AGENTS.md](../AGENTS.md). n = D − 2. A half echo is one application of the
return map P(z; D) of [ring_end.py](../solver/newmath/ring_end.py), z = (x, y) at phase 0 in the RT gauge, det P = 1.
Code [ring_stay.py](../solver/newmath/ring_stay.py) (float64, no `np.longdouble`), tables
`solver/newmath/ring_stay_*.csv` (written by [ring_stay_tables.sh](../solver/newmath/ring_stay_tables.sh)), figure
[ring_stay.svg](../solver/newmath/ring_stay.svg) (`plot_ring_stay.py --check`). Raw logs, forecasts and rays are in the
raw-data folder `I1335-ringstay-dh170` of `choptuik-large-d-raw2`.

**Verdict (*numerical evidence*).** The 31 % comes from the start of the map of section 2 of RING_END.md, not from a
cubic term. That map starts at rest (V = 0) and adds the whole push f(x₀) before the first move. The ray's first step in
x is 0.346 to 0.361 of f(x₀), and 0.3366 f from the rings alone (section 1). The map the rings fix to the order in D
that matters, P extended in D from the states at or below the end, with the ray started at the last stable ring,
forecast the five blind counts within 0.01 % of the rays (section 3): the bar of 5 % and 10 % is **met** at all five.
The count follows (D − D_end)^(−1/4) (section 4): the corrected map reproduces the five-point slope of the rays, −0.239
to −0.266 at the rule's D_end, where the old map gave −0.271 to −0.285. The wave ends with the D_end of the rule miss by
+11.6 %, +6.4 %, +3.8 %, +2.3 % and +1.6 % for l = 8 to 128 (section 5). The extended map is not a model with a cubic
term fitted to the rings: it is the exact map at the states below the end carried to the D above. That it reproduces the
rays to four digits says that P is smooth in D across the end; it says nothing about the normal form, and the cubic and
D-dependent terms of a and b are inside it, not separated (section 2, part H, is the only measure of them).

![Left: half echoes until a ray is 0.1 away, against the distance from the end of the rings, with the old and the new forecast. Right: the ray's first step as a share of the full push](../solver/newmath/ring_stay.svg)

## 1. The first step

Near the merger P is I + N plus a push, with N nilpotent (a Jordan block). Its Jacobian J at the ring of D 3.46221
(trace 1.529, not yet 2) is [[3.069370, 0.329183], [−17.400029, −1.540312]], det 1. The null direction of N is e = (1,
(J₂₂ − 1)/J₁₂) = (1, −7.717029), and the coordinate N moves along e is

  V = J₁₂ (y − y_c) − (J₂₂ − 1) (x − x_c) = 2.540312 (x − x_c) + 0.329183 (y − y_c),

with x_c, y_c the ring. In (X, V) the map is the leapfrog V′ = V + f(X), X′ = X + V′ of section 2 of RING_END.md. The
first order of P in D at the ring is dP/dD = (0.911548, 1.191885) (one RK4 per state below the end, extended to D₀ =
3.46221). The change of V per half echo is V·dP/dD = 2.707965 per unit D, and the x part of the same kick is 0.911548.
Both land in one half echo, so a ray at rest sees in x only the share (dP/dD)_x / (V·dP/dD) = **0.33662** of the push in
V. In the planted model of section 6 (seen x = X + x_c + μV, μ = −2/3) the first step of a ray at rest is (1 + μ) f =
f/3 for the same reason.

| D | D − D_end | f(x₀) | first step of the ray | ÷ f | first order from the rings ÷ f | first order against ray |
|---|---|---|---|---|---|---|
| 3.46276 | 0.00008 | 0.001444 | 0.000521 | 0.3608 | 0.3471 | −3.8 % |
| 3.46301 | 0.00033 | 0.002134 | 0.000758 | 0.3553 | 0.3418 | −3.8 % |
| 3.46401 | 0.00133 | 0.004889 | 0.001706 | 0.3488 | 0.3356 | −3.8 % |
| 3.46455 | 0.00187 | 0.006387 | 0.002221 | 0.3477 | 0.3345 | −3.8 % |
| 3.46689 | 0.00422 | 0.012833 | 0.004442 | 0.3461 | 0.3330 | −3.8 % |
| 3.47500 | 0.01232 | 0.035034 | 0.012120 | 0.3460 | 0.3329 | −3.8 % |
| 3.5 | 0.03732 | 0.102581 | 0.035749 | 0.3485 | 0.3358 | −3.6 % |
| 3.55 | 0.08732 | 0.233484 | 0.082377 | 0.3528 | 0.3428 | −2.9 % |
| 3.6 | 0.13732 | 0.358796 | 0.127502 | 0.3554 | 0.3501 | −1.5 % |

(`ring_stay_frame.csv`. f(x₀) is the cubic f of the rings at the start, the push the old code adds. V·dP/dD (D − D₀),
the same push from the return map, is within 4 % of it at every D, within 3.1 % below D 3.55.) The first order in D from
the rings below the end sits 1.5 to 3.8 % under the ray's first step. The rest is the second order in D − D₀ and the
move of the ring itself, and was not split further. The old code's ratio is 1 and the half start's 1/2. The half start
gets within 6 % of the rays' counts of section 3 with a first step that is half again too large, so it is a near
cancellation with the later terms, not a derived start.

## 2. The split of the 31 %

Parts as a share of the ray's count, with the parts added in the order S1 (the half start), S2 (the exact first step in
place of the half), H (the cubic term and the D-dependence of a and b, from the rings). "Rest" is what a leapfrog in x
alone cannot hold: the exact two-dimensional map closes it, so it is the part of the 31 % that is not about the start.

| D | ray | old map | ray ÷ old − 1 | S1 | S2 | H | rest |
|---|---|---|---|---|---|---|---|
| 3.46276 | 8.000 | 7.767 | +3.0 % | +6.3 | +2.1 | +0.5 | −6.0 |
| 3.46301 | 6.351 | 6.099 | +4.1 % | +8.8 | +4.8 | −0.6 | −9.1 |
| 3.46401 | 4.403 | 4.089 | +7.7 % | +10.8 | +6.7 | −1.8 | −8.5 |
| 3.46455 | 4.050 | 3.594 | +12.7 % | +12.7 | +3.2 | −1.2 | −3.4 |
| 3.46690 | 3.063 | 2.618 | +17.0 % | +15.9 | +4.4 | −1.5 | −4.2 |
| 3.475 | 2.061 | 1.574 | +30.9 % | +24.2 | +6.1 | −1.7 | −5.1 |
| 3.5 | 1.229 | 0.928 | +32.3 % | +20.9 | +16.8 | −2.3 | −10.9 |
| 3.55 | 1.000 | 0.396 | +152.4 % | +39.6 | +24.6 | −0.6 | −3.2 |
| 3.6 | 0.784 | 0.250 | +213.3 % | +31.9 | +37.7 | +0.0 | −1.5 |

(`ring_stay_split.csv`.) The first column of percentages is in the order S1, S2, H. The old map reproduces the 1.57 and
0.93 of RING_END.md. S1 is the largest part at every D below 3.5 and does not depend on the order to more than 1 point
below 3.5. The order matters beyond it. S2 and H at the other two orders:

| D | S2 in S1,S2,H \| S1,H,S2 \| H,S1,S2 | H in the same orders |
|---|---|---|
| 3.46276 | +2.1 \| +2.2 \| +2.2 | +0.5 \| +0.5 \| +1.3 |
| 3.46455 | +3.2 \| +2.6 \| +2.6 | −1.2 \| −0.7 \| −1.2 |
| 3.475 | +6.1 \| +5.1 \| +5.1 | −1.7 \| −0.7 \| −0.5 |
| 3.5 | +16.8 \| +14.7 \| +14.7 | −2.3 \| −0.2 \| +3.8 |
| 3.55 | +24.6 \| +17.5 \| +17.5 | −0.6 \| +6.4 \| +3.2 |
| 3.6 | +37.7 \| +30.4 \| +30.4 | +0.0 \| +7.2 \| +3.6 |

At D ≥ 3.5 the sizes of S2 and H are order-dependent: they are not separate effects there, and only their sum (and S1)
is told. Below 3.5 the cubic term is −2 to +1 % in every order, so it is small and its sign is not fixed.

## 3. The blind forecast

Written to `forecast.md` and pushed to the raw repository (commit 2af64312) before any ray at these D was run. The map
P̂(z; D) − z is the polynomial of degree 3 in D through P(z; D_i) − z at the last five states of solution 1 (D 3.45752
to 3.46221) or the last four of solution 2 (D 3.73125 to 3.73925), each by one RK4 of the state's own background;
nothing from above the end enters. The ray starts at the last stable ring and is followed K = 6 half echoes. The window
and the degree were chosen on a backtest at the D of the table of RING_END.md, not at these. **The one scored forecast
is this map.** The old start, the half start and the first order are printed beside it and are not scored. D_end by the
rule (section 5) is 3.462678 (solution 1, nine pairs) and 3.741223 (solution 2, four pairs). δ = 0.1 for solution 1; for
solution 2 δ = 0.1 L₂/L₁ = 0.0391, L = |f″/f‴| at the double zero of the cubic of the rings at D_end (L₁ = 0.0796, L₂ =
0.0311). Bar: 5 % within 0.01 of D_end, 10 % beyond. Rays: RK4 with 1600 steps per half echo, 160 nodes.

| sol | D | D − D_end | ray | forecast | miss | bar | old | half start | first order |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 3.4685 | 0.00582 | 2.7940 | 2.7940 | −0.00 % | 5 % | −21.2 % | −0.2 % | +8.0 % |
| 1 | 3.483 | 0.02032 | 1.7191 | 1.7189 | −0.01 % | 10 % | −32.1 % | −4.5 % | +14.0 % |
| 1 | 3.49 | 0.02732 | 1.4287 | 1.4286 | −0.01 % | 10 % | −26.1 % | −4.2 % | +13.2 % |
| 2 | 3.74525 | 0.00403 | 2.0093 | 2.0093 | −0.00 % | 5 % | −36.6 % | −0.4 % | +4.2 % |
| 2 | 3.75 | 0.00878 | 1.3472 | 1.3471 | −0.01 % | 5 % | −25.9 % | −5.6 % | +14.8 % |

(`ring_stay_score.csv`; a miss is forecast ÷ ray − 1; the rays' counts are stored to 4 decimals, so the miss is known to
about 0.01 %.) Every bar is met and `ring_stay.py score` exits 0. The second walk landed at D 3.483, not at the 3.4825
that was named; the table is at 3.483. At D 3.74525 the count sits next to the integer 2 where the interpolation changes
slope; the verdict does not depend on it (at the scored δ the low and the high end of the ray's count coincide at all
five D, and the left-domain flag is false). The size of the match is not evidence of more than smoothness: P is analytic
in D, and each target is at most 0.03 above the last state. The three tests of the number: RK4 with 3200 steps give the
same counts to the stored 4 decimals and the same verdict (exit 0 for both solutions); the states sampled again at 240
nodes in place of 160 give the same forecast and the same rays and the same verdict (exit 0; the start ring still comes
from the 160-node rings, which are good to about 1e-10). `ring_stay.py score --mutate=scale` (the forecast times 1.12)
exits 1.

## 4. The exponent

The model x″ = aε + bx² gives the count ∝ ε^(−1/4) as ε → 0 from any start: the velocity ∝ ε is smaller than the scales
of the motion (x ∼ ε^(1/2), velocity ∼ ε^(3/4)), so a start correction changes the amplitude, not the exponent, and
moves the finite-range slope. RING_END.md measured −0.270 from the five ray D (D_end 3.462657, 12 windows, median, range
−0.322 to −0.227). On the same five D with D_end 3.462678 by the rule, the slope of ln T against ln(D − D_end) over the
12 windows of three or more points is:

| map | all five | windows: median | range |
|---|---|---|---|
| rays (low end) | −0.239 | −0.250 | −0.320 to −0.212 |
| rays (high end) | −0.266 | −0.263 | −0.320 to −0.253 |
| extended map | −0.239 | −0.250 | −0.320 to −0.212 |
| old map (V = 0 start) | −0.271 | −0.285 | −0.387 to −0.227 |
| half start | −0.246 | −0.261 | −0.335 to −0.211 |
| first-order start with the cubic | −0.246 | −0.264 | −0.346 to −0.204 |

At all twelve D (the five rays and seven in between): extended map −0.262, old map −0.300 (medians;
`ring_stay_exponent.csv`, N = 800 steps per half echo, K = 12). So the answer to "does the corrected map give −0.270 on
the same points" is: it gives the rays' slope, and that slope is −0.25 to −0.26 with the low and the high end, −0.27
only with D_end 3.462657 and the midpoint of the two ends. The slope moves by about 0.02 for 2e-5 in D_end. The
five-point slope is a statement about the fit range as much as about the exponent, and the spread is over windows, ends
and D_end, not an error bar. With D_end 3.462657: rays low −0.261, high −0.278, old −0.298; with 3.462695: −0.239,
−0.252, −0.273 (`ring_stay.py exponent --reslope=… --Dend=…`).

## 5. The ends of the waves

The rule for D_end, fixed by `ring_stay.py frame` from the rings before the forecast and before any miss of the waves:
fit sep², ((tr_u − tr_s)/2)² and (tr_s + tr_u)/2 − 2 each as c₁u + c₂u² with u = D_end − D over all pairs below the end,
minimize the sum of the relative residuals (a scan of 4001 points and then a golden section). Solution 1: **3.462678**
(9 pairs; 3.462656 to 3.46266 when only the last 4 to 7 pairs are used). Solution 2: 3.741223 (4 pairs). The misses of
`ring_end_waves.py predict` (degree 2, `--mdeg=2`, from D ≥ 3.39) with it:

| l | D_end of the merger | zero of the table | zero by the formula | miss of the distance |
|---|---|---|---|---|
| 8 | 3.462678 | 3.52113 | 3.52791 | +11.6 % |
| 16 | 3.462678 | 3.50436 | 3.50701 | +6.4 % |
| 32 | 3.462678 | 3.49146 | 3.49255 | +3.8 % |
| 64 | 3.462678 | 3.48221 | 3.48266 | +2.3 % |
| 128 | 3.462678 | 3.47575 | 3.47596 | +1.6 % |

The bar (a) (10 %, 15 % at l = 8) is met. With 3.462656 the misses are +9.4, +5.0, +2.9, +1.6, +1.0 % and with 3.46266
+9.8, +5.3, +3.0, +1.7, +1.1 %. Those two are the sensitivity, not a choice. RING_END.md's −5 % and −4 % belong to a
degree-1 merger fit (3.46246), which the rule does not give. The bar (b) (|Re λ difference| < 0.03 at D − D_end ≤ 0.05)
is as before: missed at l = 8, 16, 32 (0.1016, 0.0610, 0.0340), met at l = 64, 128 (0.0184, 0.0104). Section 5 uses no
ray: the start of a ray does not enter it.

## 6. Checks

A planted area-preserving map (`ring_stay.py planted`: V′ = V + f(X), X′ = X + V′, f = aε + bX² + c₃X³ + dεX, seen x = X
+ x_c + μV, a = 2.8, b = 46, c₃ = 190, d = 1.5, μ = −2/3, D_end = 3.4625) goes through the same code from a ring at
rest, and, in a second start, from V = 0.004 (not at rest). The checks: D_end of the rule 3.4625040 against 3.4625000;
c₃ to 1 %; the first step to 5 % at four D; the count of the extended map to 1e-6 at four D from rest and at two D from
V = 0.004; f of the chain to 2 %. The leapfrog in x alone differs from the planted count by 4 to 17 %; that is the
property of seen x = X + μV and is printed, not checked.

| command | exit | fails on |
|---|---|---|
| `ring_stay.py planted` | 0 | all pass |
| `ring_stay.py planted --mutate=start` (V = 0 as the old code) | 1 | the first step and the first-step share |
| `ring_stay.py planted --mutate=cubic` (wrong sign of c₃) | 1 | the cubic coefficient and f |
| `ring_stay.py planted --mutate=deg` (the map of the last state, degree 0 in D) | 1 | the six extrapolated counts |
| `ring_stay.py score --mutate=scale` | 1 | the bars of the forecast |
| `plot_ring_stay.py --check` after editing the svg | 1 | the file differs |

Test of the numbers by step count (RK4 1600 and 3200) and by nodes (160 and 240): section 3, no change of any verdict.

## 7. Not done

- The first-order first step is 1.5 to 3.8 % under the ray's, and the cause (the second order in D − D₀ and the ring's
  move) was not separated.
- Part H is one fit of the cubic and the D-dependence of a, b and the order of S2 and H at D ≥ 3.5 is not fixed; the
  planted map has a known cubic term and recovers it, the rings' own is not independent of the extended map.
- The extended map is validated at five D of solution 1 and 2 only, D − D_end ≤ 0.027, and not at the larger D of the
  table (D 3.55 and 3.6 have rays, no forecast).
- No second implementation of P: the checks of the sampling and the step count share the return map code.
- The exponent over D − D_end 1e-4 to 5e-3 is not −1/4 at the finite range (−0.25 to −0.26); the asymptote is derived
  for the model, not measured.
