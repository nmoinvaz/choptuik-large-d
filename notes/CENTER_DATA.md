# The rate at the center between two reversals: what the data say about an equation (#1326)

Notation: F = √2 |dφ/d ln T| at the center, T the proper time left, τ = −ln T counted from the field's reversal, ′ =
d/dτ, h half a period, x = τ/h, η = arcoth F, s = √(D − 1), n = D − 2. All results are computed from stored solutions.

**Answer.**

1. **No equation of first or second order in F alone.** Neighboring solutions pass the same pair (F, F′) with an F″ that
   differs by a factor of two or in sign. So F and F′ do not fix what follows. A third order is not tested: the fields
   at hand have too few free numbers for that.
2. **One simple law is left in the middle of a long rest: η grows evenly,** that is F″ = 2F F′²/(F² − 1). It holds at D
   = 4 and 3.8. At other D it bends: F′ = −b (F² − 1)^p, p = 1.11 at D = 3.4, 1.00 at 4 and 0.72 to 0.85 from 4.5 on.
3. **η′ = b + A(τ) + Z(h − τ)** describes the whole rest. A is a decaying oscillation after the reversal, Z a growing
   part before the next one, and both are measured on the solution before. From solutions 3 to 5 this gives solution 6
   at D = 4 within 0.015 in F. Carrying on the curve of equal x misses by 0.094, and by 0.031 in the middle.
4. **The period stays open.** b is not derived, h goes in, and A and Z have no formula.

![Left: the rate at the center for solutions 3 to 6. Right: the growth of arcoth F per unit of time, level in the middle](../solver/newmath/center_data.svg)

## 1. Data

F is a sum of odd harmonics for 25 states, D 3.4 to 7 (`center_data_harmonics.csv`), and for D = 4 in
`solution_harmonics.csv`. 65 fields at D = 4 whose period and size are held off a solution
([REST_LENGTH.md](REST_LENGTH.md), section 7) give F″ within 0.0015 (`center_data_held.csv`). Largest difference of two
grids or two programs, x from 0.1 to 0.9:

| states | F | F′ | F″ | F‴ |
|---|---|---|---|---|
| D 4, solutions 3 and 4 two programs, 5 and 6 two grids | 4×10⁻⁸ | 2×10⁻⁶ | 6×10⁻⁵ | 4×10⁻³ |
| D 4.5 to 7 | 7×10⁻⁷ | 10⁻⁵ | 2×10⁻⁴ | 5×10⁻³ |
| D 3.4 and 3.5, worst beside the reversals | 4×10⁻⁵ | 3×10⁻³ | 0.2 | 20 |

## 2. No equation of the center's own

![Left: F″ against F′ at F = 2 for 65 held fields and the solutions. Right: what two forecasts of solution 6 miss](../solver/newmath/center_data_law.svg)

| D | solutions | F where their F′ agree | F″ of the two |
|---|---|---|---|
| 4 | 3 and 4 | 1.87 | 0.11, 0.25 |
| 4 | 5 and 6 | 2.63 | −0.34, 0.46 |
| 6 | 6 and 7 | 2.06 | −0.17, 0.36 |

The held fields say the same: at one F their F″ lies up to 0.35 off one curve of F′, more than 170 times the error.

## 3. The level in the middle

With η′ ~ (sinh η)^q the law is F′ = −b (F² − 1)^(1 − q/2), and q = 0 is even growth. q is read on windows that start at
least 3 after the reversal and end at least 4 before the next one, in every rest with h > 8.8. On made-up rests with a
known q and the ends of solution 6 the reading is 0.02 to 0.13 too low (`planted`), which is corrected here.

| D | solution | q read, range over windows | q corrected | η at both ends of the line | 2 arcoth s |
|---|---|---|---|---|---|
| 3.4 | 5 | −0.27 (−0.35 to −0.21) | −0.23 | 0.18, 1.32 | 1.54 |
| 3.8 | 6 | −0.11 (−0.15 to −0.06) | −0.07 | 0.18, 1.32 | 1.38 |
| 4 | 6 | −0.04 (−0.14 to +0.04) | 0.00 | 0.20, 1.31 | 1.32 |
| 4.5 | 6 | +0.22 (+0.12 to +0.31) | +0.31 | 0.31, 1.26 | 1.19 |
| 4.77 | 7 | +0.49 (+0.41 to +0.62) | +0.56 | 0.36, 1.25 | 1.14 |
| 5 | 7 | +0.27 (+0.20 to +0.31) | +0.36 | 0.41, 1.26 | 1.10 |

- The shorter rests give −0.29 (D 3.4, solution 4), −0.21 (D 3.5, 4) and +0.08 (D 4, 5), so q is good to about 0.1. No
  formula for q(D) was found. From D = 5.5 on no stored rest is long enough.
- Carried on to the next reversal, the line ends at η = 1.25 to 1.32 at every D, F = 1.16 to 1.18. At D = 4 this is
  close to 2 arcoth s, the boost of one exact reversal. At other D it is not, so that is a coincidence.

## 4. The ends (D = 4)

- F against the time to go before a reversal is one curve: solutions 4 to 6 agree within 1.5 % from 0.2 to 0.5, 2.7 % at
  1, 4 % at 0.1. After a reversal it is none (16 % apart at τ = 1), but η′ less its level is one within 0.05.
- η′ dips, then crests 0.73 (solution 6) and 0.83 (5) later. Half a turn of a wave on the static region is 1.81.
- Z is no single exponential: its local rate falls from 1.54 to 1.21. At D = 6 it starts at 1.71, where 2(s − 1) = 2.47.
- No closed form fits. A pair of poles, the isotropic collapse, is 20 % too high 0.1 before a reversal, 9 % too low 3
  before it, and gives 0.64 in place of 3.12 at τ = 1 after one. A homogeneous collapse cannot reverse, since φ̇ goes
  like a^(−n−1). A free wave fixes nothing: the field at the center is then the incoming one.

## 5. Forecasts written first, and what came out

| # | forecast | outcome |
|---|---|---|
| a, b4 | no F′ = f(F): F′ at F = 2 differs by 1.3 to 1.6. F″ of held fields by more than 5 % at a crossing | held, 1.39; held |
| b1, b2 | F″ of solutions 5 and 6 from the others within 3 and 10 % | **failed,** wrong by its own size and more: there is no surface |
| c | F″/F′² is one function within 10 %, 2F/(F² − 1), x 0.15 to 0.5, solutions 5 and 6; off by more than 20 % at D 6 | **failed** below x = 0.4, where the oscillation reaches; held from there on; D 6 held, 21 to 77 % |
| d | the growing part has the rate 1.46 within 10 %, no clean decay after the reversal | **failed** at other D, and it is no single exponential |
| e1, e2 | one curve within 5 % after, 3 % before a reversal | **failed** after; before, held from 0.2 on |
| f | solution 6 within 0.03 in the middle, a plain continuation does as well | 0.015; the continuation is twice as bad |

**Solution 6 from 3 to 5.** Nothing is fitted. In the first and last unit of τ 1/F is carried on as a polynomial in 1/h,
A and Z are those of solution 5, and b makes the ends meet. An equal step of h in place of its value changes nothing. F
in place of η misses by 0.100, 1/F by 0.026, so the data prefer η, but not by much. At D 4.5 and 5 ln(F − 1) does as
well. At D 6 and 7 the curve of equal x is better.

**Forecast for solution 7 at D = 4,** not solved, h = 13.059 from [STORY_OSCILLATOR.md](STORY_OSCILLATOR.md): F = 2.06,
1.77, 1.57, 1.44, 1.34, 1.30 at x = 0.3 to 0.8, each ± 0.015, the miss at solution 6 (`center_data.csv`).

**For the relations.** Sharpens R289: arcoth F grows evenly in a long rest at D 3.8 and 4 only. New, refuted: the rate
at the center obeys F″ = f(F, F′), D 4 to 6, solutions 3 to 7.

`python3 solver/newmath/center_data.py surface`, `line`, `planted`, `ends`, `course`, `seven`, `plot --check`; each
`--mutate=` (`plant`, `noise`, `rate`, `ends`, `plain`, `bare`) exits 1. Raw: raw3 f8dbdfb I1326-timing-rpi5,
I1326-restheld2-mac, I1326-sixdown-dh170; raw2 5f9a0999 I1326-growthdd, I1326-flow6-mm5, I1326-flow7-mm5,
I1326-below35-dh370; and the folders in center_pole.csv.
