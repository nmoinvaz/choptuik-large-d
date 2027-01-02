# What the center sends out while it reverses (#1326)

Notation as in [CENTER_EXACT.md](CENTER_EXACT.md) and [REST_LENGTH.md](REST_LENGTH.md): n = D − 2, s = √(D−1), h half a period, d = nh/2, w₀ = 2 artanh(1/s),
m² = 2 − n/4, λ = (d + iπ)/w₀, a and b the center's times at which a light ray leaves and returns.

## 1. Setting (*formal*)

The reversal number 1, at the end of the rest, is exact (Kol): n ln r = ln cosh χ + sθ, n√2φ = θ + s ln cosh χ. χ and θ are flat coordinates that run through it. In the rest before it
they are the plane of the rest, X = θ cosh(w₀/2) − (d + χ) sinh(w₀/2), T = (d + χ) cosh(w₀/2) − θ sinh(w₀/2).

1. **The small field.** δy is y less that of the exact reversal at the same r and φ. Φ = r^(n/2) (1 + sech²χ/n)²/tanh χ · δy obeys Φ_TT = Φ_XX + [m² + 2/sinh²χ − 3/(4 cosh²χ)] Φ.
   At χ = 0 its solutions go like 1/χ and χ², without a logarithm. So every one of them runs through the line on a path beside it in the complex plane, above or below, with the same result.
2. **The weight** is the wave φ = v^(−λ)(1 + O(Uv)) at the light cone, v = −X − T, U = T − X, that obeys the same equation with the lines of all reversals in it and takes the factor −e^d per
   rest. In a rest it is the weight that was used so far, with all factors of passage and all parts that are thrown back. One function serves rest and reversal, so nothing has to be joined.
3. **The closed loop.** Cut the plane into pieces, one for each reversal, along the lines half way between two of them. In its piece Φ holds the center's wave and the tails of the
   neighbors, which are small waves there. At the cut it jumps by the difference of two tails. A field that is smooth at the cone then has

       flux of Φ against φ along a curve r(time) through rest AND reversal, one half period  =  flux of the jump along the cut  =  target × κ ,

   where κ is the tails' part over its closed form (LOOP_SECOND_ROUND.md section 3), 1 − 0.74 e^(−0.665 h) at D 4. So in linear theory the gain of the whole loop is 1 at every depth, and what
   misses is of second order in Φ.

## 2. Forecast, 2027-01-02 10:42 UTC, before the first number

Curves b − a = const, the center's field exact. The share of the rest is that of the time a at which a ray leaves the center; the center reverses at 0 and 1. "Reversal" is the piece from 0.8 to
1.05. The forecast is 1 less what the stored rows of center_exact.csv give for 0.05 to 0.8 (sum to 0.8 plus the change by the exact wave), so it assumes that linear theory closes.

| D | solution | rest, 0.05 to 0.8 | the reversal | bar on the reversal |
|---|---|---|---|---|
| 4 | 3 | 1.03 at +0.01 | 0.09 at −0.30 | 0.06 |
| 4 | 4 | 1.04 at 0.00 | 0.05 at −0.40 | 0.05 |
| 4 | 5 | 1.03 at 0.00 | 0.03 at −0.47 | 0.05 |
| 4 | 6 | 1.04 at 0.00 | 0.04 at −0.49 | 0.05 |
| 3.5 | 4 | 1.02 at −0.01 | 0.03 at +0.33 | 0.06 |
| 4.5 | 4 | 1.09 at +0.02 | 0.15 at −0.35 | 0.08 |
| 5 | 4 | 1.06 at +0.03 | 0.21 at −0.28 | 0.12 |

Bars are distances in the complex plane.

1. **Does the whole loop give 1 within 0.05?** Yes at D 3.5, 4 and 4.5, on curves with ln(r/T) above 1.5. At D 5 only farther out, from ln(r/T) = 2 on. On curves closer in, ln(r/T) = 0.6 to 1, it
   misses by 0.05 to 0.2, since Φ is not small there while the center reverses.
2. **Is the reversal's part the same in every solution?** Over r^(n/2) φ at the place of the center's reversal it is one complex number for solutions 4 to 6 at D 4, within 15 % and 0.03 of a turn.
   Solution 3 lies farther off.
3. Mass 2 moves the phase of the whole loop by more than 0.1 of a turn. Without the reversal's potential in φ the loop misses 1 by more than 0.2.

## 3. Second forecast, 2027-01-02 11:56 UTC: fields that are no solutions

Written after the whole loop was seen at the solutions, before it is calculated at any other field. At a solution the sum has to be 1 in linear theory, since the field is smooth on the cone. So
it must be something else where the field is not smooth. Four of the held fields of REST_GAIN_REVIEW.md section 6 (D 4) are taken, chosen by their measured value alone: small, large, and two near
half a turn. Their center's course over the whole half period goes through the same calculation.

| field (h, A) | measured, 1 − c/c_t |
|---|---|
| 4.938, 5.750 | 0.43 at +0.12 |
| 5.352, 5.433 | 1.39 at +0.23 |
| 4.505, 4.811 | 0.69 at −0.42 |
| 6.721, 6.924 | 1.00 at +0.42 |

- **Held** if the sum on the two farthest curves is within 0.12 of the measured value in the complex plane, in all four. κ − 1, at most 0.04 here, is not corrected.
- **The test is empty** if the sum is nearer to 1 than to the measured value in any of them.
- An error of 10⁻⁶ in the center's field changes the sum by less than 10⁻³ for solutions 3 to 5, and v moved by 0.001 by 0.002 to 0.005.
