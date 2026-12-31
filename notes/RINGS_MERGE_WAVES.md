# Waves where the light rings end (#1335)

Status: forecast written, runs pending. The verdict goes here when the runs are done.

## 1 Forecast (before any wave run)

Source: `solver/newmath/at_ring_end.py forecast` on the stored rings (`ring_end_rings.csv`, D 3.39 to 3.462, degree 2,2,2) and Delta(D) of the
walk tables. No rate enters, except that the growth ends of the stored table are compared afterwards (a post-hoc check, not a forecast).

### What the equation gives

RING_END.md 3: ln|lambda| - n T_h/2 = -L eps^(3/2) P - (m + 1/2) |Im theta|, with Im theta = sqrt(Q/2) eps^(1/4) at small eps.
Stored: P(0) 3.4997, Q(0) 22.603, E1(0) 23.096, T_h 1.70274, n/2 0.73135, D_end 3.46270.

1. The task's premise does not follow from the equation. The equation gives, with eps = s L^(-2/3):
   loss = n/2 - Re lambda = [P s^(3/2) + (m + 1/2) sqrt(Q/2) s^(1/4) L^(-1/6)] / T_h.
   The first term is O(1) and has no L; the L^(-1/6) is the size of the zero-point correction to it, not the scale of the whole loss. So
   L^(1/6) x loss against L^(2/3) eps does not collapse at s > 0. What does collapse is L^(1/6) x (loss - P s^(3/2)/T_h) against s, to
   sqrt(Q/2) s^(1/4) / (2 T_h).
2. At eps = 0 the equation gives zero loss (Im theta = 0): c = 0. The equation does not hold there. The ring pair is a saddle-center,
   and the wave is the quantum cubic oscillator H = p^2/2 + b q^3/3 + a eps q at hbar = 1/L, time 1 per half echo.
   Q = 2 sqrt(ab) and P = (2/3) a^(3/2) b^(-1/2) give a = 7.7025, b = 16.5828 (same units as the planted check of ring_end_waves.py, 8.16 and 16.2).
   Scaling by hbar gives the scaling variable alpha = 1.4284 L^(4/5) eps (not L^(2/3) eps) and
   loss = 1.8060 x L^(-1/5) x |Im e_0(alpha)| with e_0 the lowest resonance of P^2/2 + X^3/3 + alpha X; e_0(0) = 0.39769 - 0.28894 i.
   So at D_end: Re lambda = n/2 - c L^(-1/5), c = 1.8060 x 0.28894 = 0.5218 (exponent 1/5, not 1/6).
3. f: at alpha >> 1, |Im e_0| = (2/3) alpha^(3/2) + (1/2) alpha^(1/4) (checked: alpha = 3 gives 4.1225 vs 4.1221). At alpha < -3 it is below 1e-9
   (the wave is bound by the stable ring). At alpha = 0 it is 0.2889.

### Assumptions

Leading order of the map near the saddle-center (cubic normal form, no quartic term, no sqrt(eps) corrections to a and b); P, Q at their
D_end values (E1 not used); m = 0 is the least damped level; T_h and n/2 fixed at D_end; the half-echo flow of time 1 is the whole story (no
echo-to-echo variation of the amplitude beyond n/2). Corrections: relative O(sqrt(eps)) about 8 to 14 % at eps = 0.01 to 0.02, and L^(-1/3).
At l = 4 the semiclassical picture (L = 4.7) is not expected to hold better than qualitatively.

### Predicted numbers (uniform formula; full table in `at_ring_end_forecast.csv`)

Re lambda at D_end 3.46270: l = 4: 0.340; 8: 0.389; 16: 0.433; 32: 0.471; 64: 0.504; 128: 0.534; 256: 0.559 (n/2 = 0.7313).
Growth ends (D where Re lambda = 0), uniform formula against the stored table (l = 8 to 128):
3.52404 / 3.50544 / 3.49196 / 3.48247 / 3.47591 against 3.52113 / 3.50436 / 3.49146 / 3.48221 / 3.47575 (+5.0, +2.6, +1.7, +1.3, +1.3 % of eps).
Local exponent d ln eps / d ln L of the ends: -0.53, -0.55, -0.57, -0.58 for neighboring l from 8 to 128, drifting slowly toward -2/3.
The leading constant of eps^(-3/2): L eps^(3/2) -> n T_h / (2 P) = 0.356, approached from below only for L far above 10^3; at l = 128 the
zero-point term still cuts the constant by 46 %. So the largest growing l follows eps^(-3/2) only as a limit; the fitted exponent over l = 8 to 128 is about -1.8 in l against eps.
Below the end at D 3.45 the loss is 0.345 (l = 4), 0.20 (16), 0.052 (64), 0.007 (128), 0.00004 (256): large l are bound and grow at nearly n/2.
At D 3.466 the loss is not monotone in l: minimum 0.294 near l = 64.

### Collapse (largest / smallest over l = 16 to 256 at fixed s = L^(2/3) eps, percent above 1)

| s | L^(1/6) x loss (task's form) | L^(1/6) x (loss - classical) | loss |
|---|---|---|---|
| 0 | 9.6 | 9.6 | 73.6 |
| 0.05 | 0.8 | 4.8 | 59.5 |
| 0.1 | 6.1 | 3.0 | 49.3 |
| 0.2 | 16.5 | 1.5 | 35.9 |
| 0.4 | 29.4 | 0.7 | 22.4 |
| 0.8 | 41.3 | 1.1 | 12.1 |

Prediction: the task's form fails the 5 % bar for s above about 0.1 and at s = 0 (about 10 %). The corrected form (middle) holds within 5 %
for s >= 0.05 and fails the bar only at s = 0 (alpha-scaling there). The L^(1/5) x loss against L^(4/5) eps form (alpha scaling) is the
cubic normal form itself and should hold to the size of the corrections listed above, best for small eps. Controls: exponent 1/6 -> 1/3 spreads
the task's form further; D_end shifted by 0.005 spreads all of them.
