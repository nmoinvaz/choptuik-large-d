# What the center sends out while it reverses, and whether it closes the loop (#1326)
Notation as in [CENTER_EXACT.md](CENTER_EXACT.md) and [REST_LENGTH.md](REST_LENGTH.md): n = D − 2, s = √(D−1), h half a
period, d = nh/2, w₀ = 2 artanh(1/s), m² = 2 − n/4, λ = (d + iπ)/w₀, T the time left at the center. a and b are the
center's times −ln T at which a light ray leaves and returns. All numbers are computed, in
[flip_wave.csv](../solver/newmath/flip_wave.csv). The derivation of the loop is *formal*.

**Verdict.**
1. **Counted through rest and reversal the loop closes at D 3.5 to 4.5, solutions 3 to 6,** nothing fitted. From
   ln(r/T) = 2 to 4 the sum is 0.97 to 1.05 within 0.011 of a turn. A second form, equal to it in first order, gives
   0.85 to 1.06 within 0.016. So 1 is met within 0.07 or 0.15, and my bar of 0.05 is **missed**. At D 5 digits run out.
2. **This is a test and no prediction.** At a solution the sum has to be 1 in linear theory. At four fields that are no
   solutions it is not 1: it follows the measured misfit, 0.33 to 1.40 in size and round the turn (section 4).
3. **The reversal's part is no single number for each D.** At D 4 it is 0.22, 0.14, 0.09, 0.06 for solutions 3 to 6
   (b − a = 2). *Not forecast:* for one solution it hardly changes with D.
4. **The older sums miss something else.** Their "share of the rest" is not the time at which a ray leaves the center.
   They leave out the second half of the rest, and some begin at points that do not exist (section 5).

![Left: the part of the rest and that of the reversal for solutions 3 to 6. Right: the whole loop at solution 4 and at four fields that are no solutions, against the measured values](../solver/newmath/flip_wave.svg)

## 1. Setting
The exact reversal (Kol) is n ln r = ln cosh χ + sθ, n√2φ = θ + s ln cosh χ. χ and θ are flat coordinates through it.

1. **The small field** Φ = r^(n/2) (1 + sech²χ/n)²/tanh χ · δy, δy at given r and φ, obeys Φ_TT = Φ_XX + [m² + 2/sinh²χ
   − 3/(4 cosh²χ)] Φ. Found from numbers before, now *checked symbolically* for every n and wave (`equation`). Near χ =
   0 its solutions go like 1/χ and χ², without a logarithm, so a path beside that point in the complex plane leads on.
2. **The weight** φ = v^(−λ)(1 + O(Uv)), v = −X − T and U = T − X on the plane of a rest, obeys the same equation with
   all reversals in it and takes the factor −e^d per rest. It serves rest and reversal, so nothing has to be joined.
3. **The loop.** Cut the plane half way between two reversals. There Φ jumps by the difference of two tails. If the
   field is smooth on the cone, the flux of Φ against φ along a curve b − a = const over one half period is the flux of
   that jump: the closed form of the tails times κ, |κ − 1| < 0.02 from solution 3 on.

## 2. First forecast, 2027-01-02 10:37 UTC, before the first number, and outcome
"Reversal" was the piece of rays that leave from 0.8 to 1.05 of the rest, its size 1 less the older sums to 0.8.

| D, solution | 4, 3 | 4, 4 | 4, 5 | 4, 6 | 3.5, 4 | 4.5, 4 | 5, 4 |
|---|---|---|---|---|---|---|---|
| forecast | 0.09 at −0.30 | 0.05 at −0.40 | 0.03 at −0.47 | 0.04 at −0.49 | 0.03 at +0.33 | 0.15 at −0.35 | 0.21 at −0.28 |
| found, curve 2 | 0.21 at −0.12 | 0.16 at −0.14 | 0.10 at −0.16 | 0.07 at −0.20 | 0.20 at −0.14 | 0.15 at −0.19 | 0.17 at −0.31 |

It **failed** but for D 5: the older sums mean other rays (section 5). Second, the whole loop was to be 1 within 0.05
for ln(r/T) above 1.5, at D 5 from 2 on. It did not say which form. Distance from 1 on the curves b − a = 4, 5, 6; a
dash where two weights differ by more than 0.03:

| D, solution | on the plane of r and φ | along the light rays |
|---|---|---|
| 3.5, 4; 3.7, 4 and 5 | 0.07, 0.07, 0.05; 0.02, 0.06, 0.05; 0.07, 0.04, 0.03 | 0.15, 0.09, 0.05; 0.11, 0.08, 0.05; 0.13, 0.07, 0.04 |
| 4, 3 and 4 | 0.06, 0.02, 0.01 and 0.02, 0.05, 0.04 | 0.08, 0.06, 0.07 and 0.08, 0.06, 0.04 |
| 4, 5 and 6 | 0.05, 0.03, 0.02 and 0.06, 0.01, 0.03 | 0.10, 0.05, 0.03 and 0.11, 0.07, 0.06 |
| 4.5, 4, 5 and 6 | 0.05, 0.03, 0.03; 0.05, 0.04, 0.04; 0.07, –, – | 0.10, 0.06, 0.07; 0.09, 0.04, 0.05; 0.08, –, – |
| 5, 4 and 5 | 0.09, 0.07, 0.09 and –, 0.02, 0.18 | 0.10, 0.17, 0.36 and –, 0.09, 0.24 |
| within 0.05 | 19 of 33 | 5 of 33 |

## 3. Two forms of one sum, and what is of second order
- **They differ in second order only.** With P = Φ the difference per unit of (a + b)/2 is (Pφ_U − φP_U)(U_s + 2U_k) −
  (Pφ_v − φP_v)(v_s − 2v_k), k = b − a (*by hand*), and both last factors vanish without a small field. Neither the cut
  nor the two ends enter.
- **Neither is right to second order.** The first is exact for any linear wave on these curves, the second 26 to 80 %
  off on a planted one (run once). So I took the first, but had seen the second at all D before: no blind choice.
- **Is the field small near the center's reversal?** Not inside ln(r/T) = 0: there its rms is 0.09 to 0.16, where y
  itself swings by 2/3. At 0.4 it is 0.02 to 0.09, at 1.3 0.02 to 0.04, and the sum is still 0.06 to 0.4 off.
- **Digits.** An error of 10⁻⁶ in the center's field moves the sum by less than 10⁻⁴, v off by 0.001 by 0.004 to 0.01
  (`sway`). The weight sets the limit: two of them agree within 2×10⁻⁴ for solution 4 up to D 4.5, 0.001 and 0.02 for 5
  and 6 at D 4. Where it fails the summand grows: 5 for solution 4, 50 for 6, 10⁵ for 7 at D 5.

## 4. Second forecast, 2027-01-02 11:49 UTC: fields that are no solutions
If they gave 1 too, the test would be empty. Four held fields of D 4, chosen by their measured value alone. Bar: 0.12.

| half period, size | measured with a push | on r and φ, curves 5 and 6 | along the rays | largest miss |
|---|---|---|---|---|
| 4.938, 5.750 | 0.43 at +0.12 | 0.33 at +0.13, 0.33 at +0.14 | 0.34 at +0.13, 0.34 at +0.14 | 0.10, held |
| 5.352, 5.433 | 1.39 at +0.23 | 1.34 at +0.24, 1.40 at +0.24 | 1.36 at +0.23, 1.50 at +0.23 | 0.09 and 0.11, held |
| 6.721, 6.924 | 1.00 at +0.42 | 1.03 at +0.42, 1.00 at +0.42 | 1.02 at +0.42, 1.03 at +0.42 | 0.03 and 0.04, held |
| 4.505, 4.811 | 0.69 at −0.42 | 0.89 at −0.40, 0.93 at −0.39 | 0.91 at −0.41, 1.01 at −0.39 | 0.30 and 0.36, **missed** |

- The miss fits tails of 0.91 at −0.03 of a turn of their closed form (curve 5), as in REST_GAIN_REVIEW.md, section 7.
- **Controls,** solution 3, curves 4 to 6, 0.99 to 1.03 as it stands: mass 2 in the weight 0.84 to 1.10 at −0.19 to
  −0.25 of a turn. No reversals in it 1.29 to 1.48 at −0.16 to −0.23. A center that reverses less sharply (its harmonics
  times e^(−(n/40)²)) 1.05 to 1.09. A planted wave comes back within 10⁻⁵, also from inside a reversal on.

## 5. The reversal's own part
Rays that leave within 0.4 of the center's reversal in −ln T, curve b − a = 2.5, ln(r/T) = 0.8 to 1.0:

| solution | D 3.5 | 3.7 | 4 | 4.5 | 5 |
|---|---|---|---|---|---|
| 3 | | | 0.24 at −0.12 | | |
| 4 | 0.15 at −0.16 | 0.15 at −0.16 | 0.16 at −0.16 | 0.16 at −0.15 | 0.16 at −0.16 |
| 5 | | 0.11 at −0.18 | 0.11 at −0.18 | 0.11 at −0.18 | 0.11 at −0.18 |
| 6 | | | 0.07 at −0.18 | 0.07 at −0.19 | |

- **It falls by a third with each solution** and mostly turns the sum back. It depends on the curve: 0.14, 0.16, 0.19 on
  2, 2.5 and 3 (solution 4, D 4). Only the whole loop does not. Nor is the wave one: at ln(r/T) = 0.4 the small field of
  solution 6 differs from that of 5 by 26 %, of 3 by 52 %. Their v differ too.
- **The older sums** (`older`): at ln(r/T) = 1 the shares 0.05 to 0.7 are rays that left from about 0 to 0.5–0.6. The
  share 0.05 lies beyond the last reversal's line for solution 3 at D 4 and 4 at D 4, 4.5 and 5: no such point exists.
- **Periods from D alone** ([PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md)): without this part h comes out too long by 0.8,
  0.45, 0.25, 0.14 % through the turn (D 4, 0.55 of a turn per unit of h), where 4.7, 2.6, 1.8, 1.3 % are missed. Sign
  and trend are right, the size is a sixth to a ninth. So it does not explain them.
- **Open:** the second order, why this part does not depend on D, and the ringing after a reversal, which was not done.

`solver/newmath/flip_wave.py equation`, `planted`, `check`, `plot --check` exit 0, with the planted faults it names 1.
