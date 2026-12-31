# Waves where the light rings end (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/at_ring_end.py` (its docstring has every command),
graphs `plot_at_ring_end.py`, tables `at_ring_end_*.csv` beside them. Raw output, logs and the scored forecasts are in
the folder `I1335-atend-dh370/` of choptuik-large-d-raw2.

![Growth rate of waves with l lobes against D where the light rings end, and all of them on one curve](../solver/newmath/at_ring_end_collapse.svg)

**Verdict** (*numerical evidence*).

- At D_end = 3.46268 every l from 4 to 256 still grows. Re λ = 0.270, 0.341, 0.399, 0.448, 0.485, 0.523, 0.551 for l =
  4, 8, 16, 32, 64, 128, 256 (D/2 − 1 = 0.7313). The loss (D − 2)/2 − Re λ falls as l rises and is not zero at the end.
- The collapse L^(1/6) × loss against L^(2/3) ε, the first guess, **fails** the 5 % bar. Over all 34 points with l
  ≥ 16 the worst point is 86.8 % off one curve. Where the points are close to the end (s ≥ 0.05) it is still 13.9 % off,
  and at s = 0 it is up to 9.9 % off. It does not follow from the equation either (section 7): at D_end the
  loss goes as L^(−1/5), and the scaling variable is L^(4/5) ε.
- With the exponents of the cubic oscillator, L^(1/5) × loss against L^(4/5) ε, all points with s_C ≥ −0.1 lie within
  3.9 % of one curve (24 tested points, l = 16 to 256, D 3.4575 to 3.5). It fails (38.3 %) when the deep side below the
  end is included: at D 3.45, l = 64, s_C = −0.35, where the loss is small and every relative error is magnified. So the
  scaling holds in the oscillator's variable, on the side of the end where the loss is O(1).
- The measured loss at D_end is above the forecast by +11.2, +8.8, +8.6, +5.7, +5.0 % for l = 16, 32, 64, 128, 256. The
  forecast constant c = 0.5218 is approached from above: L^(1/5) × loss is 0.580, 0.568, 0.566, 0.550, 0.546.
- How many l grow: the largest growing l follows the forecast end of growth to +1 to +5 % in ε (l = 8 to 128, stored
  onsets) and to 5 % at D 3.475 (crossing between l = 128 and 256 at 137.7, forecast 144.6). It does **not** follow
  ε^(−3/2) with the constant 0.356 at l ≤ 256: L ε^(3/2) rises 0.117 → 0.191 (a third to a half of 0.356), and the
  local exponent is −0.54, not −0.67.
- The wave moves with D. Below the end (D 3.45) it sits on the stable ring (0.0 to 0.3 of the way to the unstable ring).
  At D_end it sits between the two rings (0.4 to 0.9). Above the end (D 3.475) it is on or beyond the unstable ring of
  D 3.4575 (1.0 to 2.4).
- Not done: scalar-type gravity at D 3.45 (section 6).

## 1 States and checks

The backgrounds at D 3.45, 3.4575, 3.46268, 3.466 and 3.47 are solved by `rtshoot walk` from the stored states, not
interpolated (walk tables in the raw folder; M 96, constraint at most 5e-22). D 3.475 is the stored state. Each is
sampled at 320 nodes (`waves_higher.py sample`) and read by `waves_higher.py Sampled`. The rate solver is the one of
`wave_lobes.py` (fifth order upwind, RK4, block Arnoldi, one thread). `waves_higher.py own` on the six samples: the
field reproduces the solution's own field to 2.3e-3 at most (bar 3e-3) and the constant to 3.7e-11 (bar 1e-4), control
`--mutate=a1` exits 1 with a field error of 1.8. The scheme is fifth order in N, so the finer value of a pair is
expected to be closer to the limit than the pair difference by about 1/30. That order is assumed from the scheme, not
measured here.

## 2 Rates (`at_ring_end_rates.csv`)

47 (l, D) rows. Every pair of the two finest N agrees to 5e-3: the largest difference is 4.2e-3 (l = 128, D 3.45, N 3200
and 6400), and 33 of the 47 are below 5e-5. D 3.475 and 3.5 use the stored rows for l = 8 to 128 (`stored`); there are
no stored rows at D 3.49 and no state at 3.5, so D 3.49 is not in the set. At D 3.475, l = 4 and 256 are new.

| l | 3.45 | 3.4575 | 3.46268 | 3.466 | 3.47 | 3.475 |
|---|---|---|---|---|---|---|
| 16 | 0.4966 | 0.4408 | 0.3991 | 0.3712 | 0.3365 | 0.2915 |
| 32 | 0.5860 | 0.5100 | 0.4480 | 0.4046 | 0.3490 | 0.2748 |
| 64 | 0.6483 | 0.5711 | 0.4852 | 0.4189 | 0.3289 | 0.2031 |
| 128 | 0.7174 | 0.6464 | 0.5229 | 0.4153 | 0.2610 | 0.0365 |
| 256 | 0.7242 | 0.7035 | 0.5514 | 0.3765 | 0.1043 | −0.3108 |

Re λ of the finer resolution. At D 3.45 the large l approach D/2 − 1 = 0.725 from below (l = 256: 0.724).

## 3 Collapse (`at_ring_end_collapse.csv`, `at_ring_end_collapse.svg`)

The bar: all tested points with l ≥ 16 within 5 % of one curve. A point is tested when at least two other l cover its s;
the curve is the median of the other l's PCHIP curves in s. ε = D − D_end with D_end = 3.46270, L = l + (D − 3)/2.
Worst deviation, percent (`--smin` is the lowest s kept; s is the form's own variable):

| form | all points | s ≥ −0.1 | s ≥ 0.05 | control exponent 1/3, s ≥ −0.1 | control D_end + 0.005, s ≥ −0.1 |
|---|---|---|---|---|---|
| A: L^(1/6) × loss against L^(2/3) ε (first guess) | 86.8 FAIL | 22.8 FAIL | 13.9 FAIL | 41.3 | 82.1 |
| B: L^(1/6) × (loss − P s^(3/2)/T_h) against L^(2/3) ε | 86.6 FAIL | 20.9 FAIL | 9.0 FAIL | 30.9 | 82.0 |
| C: L^(1/5) × loss against L^(4/5) ε (oscillator) | 38.3 FAIL | 3.9 PASS | 3.5 PASS | 24.7 | 66.9 |

The controls (`--mutate=exp3`, `--mutate=dend`) all exit 1 and so spread the points, as required. For form C
the picture and the table use `--smin=-0.1`.

Where each fails (more than 5 % off):

- A (among others): l = 16 to 64 at D 3.45 and 3.4575, l = 16, 32, 128 and 256 at D_end (up to 9.9 %), l = 16 and 32 at
  D 3.5, and l = 256 at D 3.47 and 3.475 (12.2 and 13.9 %).
- C: only l = 64 at D 3.45 (38.3 %, s_C = −0.35), l = 64 at 3.4575 (5.6 %, s_C = −0.15) and l = 128 at 3.4575 (6.1 %,
  s_C = −0.25).

Among the 24 tested points (s_C ≥ −0.1) the forecast loss is below the measured one by up to 12.0 % (l = 16, D 3.4575).
It is above it at two points: l = 32, D 3.5 (−1.0 %) and l = 256, D 3.475 (−0.03 %). The gap shrinks with l, as a 1/L
correction would; the forecast lists such a term as dropped.

## 4 How many l grow (`at_ring_end_onsets.csv`, `at_ring_end_onsets.svg`)

| source | l | D | ε | L ε^(3/2) | forecast l* |
|---|---|---|---|---|---|
| stored onset | 8 | 3.52113 | 0.05843 | 0.117 | 8 |
| stored onset | 16 | 3.50436 | 0.04167 | 0.138 | 16 |
| stored onset | 32 | 3.49146 | 0.02877 | 0.157 | 32 |
| stored onset | 64 | 3.48221 | 0.01952 | 0.175 | 64 |
| stored onset | 128 | 3.47575 | 0.01306 | 0.191 | 128 |
| crossing, this run (linear in ln l) | 128 to 256 | 3.475 | 0.01230 | 0.188 | 144.6 |

The forecast end lies within +5.0, +2.6, +1.7, +1.3, +1.2 % of ε of the stored onsets. The slope d ln ε / d ln l is
−0.542 for the stored onsets and −0.554 for the forecast. ε^(−3/2) with 0.356 would need L ε^(3/2) = 0.356: the data
stay at 0.12 to 0.19 and rise slowly, as the forecast says (the zero-point term still cuts the constant by 46 % at l =
128). At D 3.466 and 3.47 Re λ is still positive at l = 256 (0.377, 0.104), so the crossing is above 256 there. The
crossing at D 3.5 (l = 18.7) is not in the table above; it comes from two points a factor 2 apart.

## 5 Where the wave sits (`at_ring_end_wave.csv`, `at_ring_end_wave.svg`)

The wave is the leading Floquet eigenvector, with density x (|r|² + |s|²) per ln x, followed over the first half echo.
The table gives its x at phases 0, 0.25, 0.5, 0.75 as a fraction of the way from the stable ring to the unstable ring (0
stable, 1 unstable), and the width σ in ln x at the start.

| l | D | fraction at 0 / 0.25 / 0.5 / 0.75 | σ (ln x) | rings from |
|---|---|---|---|---|
| 32 | 3.45 | 0.12 / 0.30 / 0.25 / 0.08 | 0.275 | D 3.45 |
| 32 | 3.46268 | 0.36 / 0.89 / 0.75 / 0.36 | 0.343 | D 3.4575 |
| 32 | 3.475 | 0.99 / 1.73 / 1.55 / 1.06 | 0.414 | D 3.4575 |
| 128 | 3.45 | 0.01 / 0.10 / 0.10 / 0.06 | 0.112 | D 3.45 |
| 128 | 3.46268 | 0.53 / 0.69 / 0.79 / 0.72 | 0.277 | D 3.4575 |
| 128 | 3.475 | 2.32 / 2.37 / 2.32 / 2.23 | 0.469 | D 3.4575 |

Closed rays exist only below D_end, so at D 3.46268 and 3.475 the rings are those of D 3.4575; the two rings are
0.01 apart in x there, so fractions above 1 mean "beyond the ring pair" rather than a distance. The width shrinks with l
below the end (0.275 to 0.112) and grows above it. The pattern fits a wave trapped by the stable ring below the end that
leaves the pair when the rings are gone.

## 6 Not done, and what was found

- Scalar-type gravity at D 3.45, l = 6, 8, 10 by `cone_match.py`: not done. The stock settings give NaN at D 3.45. The
  RK4 background step 5e-4 is unstable (stable at 1e-4 and below, and the same to three digits down to 1e-5), the
  centre series diverges above x ≈ 0.005, and the cone series above u ≈ 0.2 (D ≥ 3.85 is where the solver was run).
  With the series cut (x ≤ 0.003, u ≤ 0.15), us = rho = 0.1 and h = 5e-5, l = 6 builds but does not converge from
  eight guesses (Re 0.3, Im 0.4 to 3.2; σ_min/σ_max stays at 6e-5 and λ stays within 0.01 of the guess). No rate is
  quoted. A solver that works at D 3.45 needs a rewrite of the series ranges in `cone_match_bg.py`; that is not
  attempted here.
- D 3.49 and 3.50: no rows (no stored state or rate).
- The stored `ring_end_rings.csv` gives x = 0.3418 (stable) and 0.3963 (unstable) at D 3.45. The closed rays of the new
  samples (`light_rays.py`) give 0.049 and 0.064 at phase 0. The two disagree by a factor of about 6. The time origin
  is probably different. The new values are the ones used in section 5. The stored x are not used.
- The raw folders `I1335-ringend-dh170` and `I1335-ringsup-dh610` hold walk tables, not states; the `.rts` states were
  in `I1335-ringstay-dh170`.

## 7 Forecast (written and pushed before any run; commit 4358599b0)

Source: `solver/newmath/at_ring_end.py forecast` on the stored rings (`ring_end_rings.csv`, D 3.39 to 3.462, degree
2,2,2) and Delta(D) of the walk tables. No rate enters, except that the growth ends of the stored table are compared
afterwards (a post-hoc check, not a forecast).

### What the equation gives

RING_END.md 3: ln|lambda| - n T_h/2 = -L eps^(3/2) P - (m + 1/2) |Im theta|, with Im theta = sqrt(Q/2) eps^(1/4) at
small eps. Stored: P(0) 3.4997, Q(0) 22.603, E1(0) 23.096, T_h 1.70274, n/2 0.73135, D_end 3.46270.

1. The first guess does not follow from the equation. The equation gives, with eps = s L^(-2/3): loss = n/2 - Re
   lambda = [P s^(3/2) + (m + 1/2) sqrt(Q/2) s^(1/4) L^(-1/6)] / T_h. The first term is O(1) and has no L; the L^(-1/6)
   is the size of the zero-point correction to it, not the scale of the whole loss. So L^(1/6) x loss against L^(2/3)
   eps does not collapse at s > 0. What does collapse is L^(1/6) x (loss - P s^(3/2)/T_h) against s, to sqrt(Q/2)
   s^(1/4) / (2 T_h).
2. At eps = 0 the equation gives zero loss (Im theta = 0): c = 0. The equation does not hold there. The ring pair is a
   saddle-center, and the wave is the quantum cubic oscillator H = p^2/2 + b q^3/3 + a eps q at hbar = 1/L, time 1 per
   half echo. Q = 2 sqrt(ab) and P = (2/3) a^(3/2) b^(-1/2) give a = 7.7025, b = 16.5828 (same units as the planted
   check of ring_end_waves.py, 8.16 and 16.2). Scaling by hbar gives the scaling variable alpha = 1.4284 L^(4/5) eps
   (not L^(2/3) eps) and loss = 1.8060 x L^(-1/5) x |Im e_0(alpha)| with e_0 the lowest resonance of P^2/2 + X^3/3 +
   alpha X; e_0(0) = 0.39769 - 0.28894 i. So at D_end: Re lambda = n/2 - c L^(-1/5), c = 1.8060 x 0.28894 = 0.5218
   (exponent 1/5, not 1/6).
3. f: at alpha >> 1, |Im e_0| = (2/3) alpha^(3/2) + (1/2) alpha^(1/4) (checked: alpha = 3 gives 4.1225 vs 4.1221). At
   alpha < -3 it is below 1e-9 (the wave is bound by the stable ring). At alpha = 0 it is 0.2889.

### Assumptions

Leading order of the map near the saddle-center (cubic normal form, no quartic term, no sqrt(eps) corrections to a and
b); P, Q at their D_end values (E1 not used); m = 0 is the least damped level; T_h and n/2 fixed at D_end; the half-echo
flow of time 1 is the whole story (no echo-to-echo variation of the amplitude beyond n/2). Corrections: relative
O(sqrt(eps)) about 8 to 14 % at eps = 0.01 to 0.02, and L^(-1/3). At l = 4 the semiclassical picture (L = 4.7) is not
expected to hold better than qualitatively.

### Predicted numbers (uniform formula; full table in `at_ring_end_forecast.csv`)

Re lambda at D_end 3.46270: l = 4: 0.340; 8: 0.389; 16: 0.433; 32: 0.471; 64: 0.504; 128: 0.534; 256: 0.559 (n/2 =
0.7313). Growth ends (D where Re lambda = 0), uniform formula against the stored table (l = 8 to 128): 3.52404 / 3.50544
/ 3.49196 / 3.48247 / 3.47591 against 3.52113 / 3.50436 / 3.49146 / 3.48221 / 3.47575 (+5.0, +2.6, +1.7, +1.3, +1.3 % of
eps). Local exponent d ln eps / d ln L of the ends: -0.53, -0.55, -0.57, -0.58 for neighboring l from 8 to 128, drifting
slowly toward -2/3. The leading constant of eps^(-3/2): L eps^(3/2) -> n T_h / (2 P) = 0.356, approached from below only
for L far above 10^3; at l = 128 the zero-point term still cuts the constant by 46 %. So the largest growing l follows
eps^(-3/2) only as a limit; the fitted exponent over l = 8 to 128 is about -1.8 in l against eps. Below the end at D
3.45 the loss is 0.345 (l = 4), 0.20 (16), 0.052 (64), 0.007 (128), 0.00004 (256): large l are bound and grow at nearly
n/2. At D 3.466 the loss is not monotone in l: minimum 0.294 near l = 64.

### Collapse (largest / smallest over l = 16 to 256 at fixed s = L^(2/3) eps, percent above 1)

| s | L^(1/6) x loss (first guess) | L^(1/6) x (loss - classical) | loss |
|---|---|---|---|
| 0 | 9.6 | 9.6 | 73.6 |
| 0.05 | 0.8 | 4.8 | 59.5 |
| 0.1 | 6.1 | 3.0 | 49.3 |
| 0.2 | 16.5 | 1.5 | 35.9 |
| 0.4 | 29.4 | 0.7 | 22.4 |
| 0.8 | 41.3 | 1.1 | 12.1 |

Prediction: the first guess fails the 5 % bar for s above about 0.1 and at s = 0 (about 10 %). The corrected form
(middle) holds within 5 % for s >= 0.05 and fails the bar only at s = 0 (alpha-scaling there). The L^(1/5) x loss
against L^(4/5) eps form (alpha scaling) is the cubic normal form itself and should hold to the size of the corrections
listed above, best for small eps. Controls: exponent 1/6 -> 1/3 spreads the first guess further; D_end shifted by 0.005
spreads all of them.
