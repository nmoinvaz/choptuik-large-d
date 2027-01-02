# The slowing of the center during a rest, calculated from the dimension alone (#1326)

Notation of [PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md): n = D − 2, s = √(D − 1), $`w_0 = 2\,\mathrm{arcoth}\,s`$, ν =
π/w₀, h half the period, τ = −ln(time left), F the rate of the center. $`I_q = T_q`$: the wave of the core cancels what
the tails of the later reversals leave on the past light cone at the power λ_q = (nh/2 + iπ(2q + 1))/w₀. Numbers are
computed, the derivation is *formal*. Script and table: [period_tilt.py](../solver/newmath/period_tilt.py).

**Verdict.**
1. **Yes, for D 3.15 to 4.9.** With arcoth F = y₀ + bτ two conditions give h, the slope b and the place of the line.
   Nothing solved goes in. h of solutions 4 to 6 is −1.3 to +0.1 % off (34 rows, rms 0.8 %, constant rate 2.9 %).
2. **The miss falls with each solution:** rms 1.7, 1.0, 0.5, 0.1 % for 3 to 6. The reading is good to 0.5 to 1 %.
3. **The slope is off by 6 % in the median** (−11 to +15 %), the rate where the field is zero by 0.02.
4. **The third power gives no further number** (section 3), and the burst before the next reversal is not calculated.

![Left: rate of the center at D 4, solved and calculated. Right: the miss of h with the slope and with a constant rate](../solver/newmath/period_tilt.svg)

## 1. Two conditions for four numbers

- **A constant rate cannot be smooth at two powers** (*by hand*). From q to q + 1 its I/T grows by
  $`e^{2\nu|\mathrm{Im}\,q_c|}`$, q_c the complex rapidity of its tail: 1.3×10⁴ at D 4, 6×10⁵ at D 5. T₁ is no larger
  than T₀, so the second condition is I₁ = 0. A falling rate makes it possible.
- **Each power reads the center at one time** (*by hand*, `check`). For F = 3/s the phase is stationary 2ν(2q + 1)/R
  before the middle of the rest, $`R^2 = n(64-17n)/(n+1)`$: 1.1 and 3.2 for q = 0 and 1 at D 4.
- **So the two reversals drop out,** and the line is carried on smoothly in their place. Its three numbers are b and its
  place in the plane, h is the fourth. Two complex conditions are four real ones, so no part of I₁ was picked.
- **Beginning.** The line begins where it enters the region between the two light cones of the point O (F = 2.4 to 31).
  The integrand is 10⁻⁴ of its peak there. **Stop:** of six times, where the part closing the sum at the cone is least.
- **Other candidates for b.** The local growth law gives the step (section 3), the core's own growth holds no b.

## 2. Results (`solve`, `score`)

h less the solved one in %, in brackets that of the constant rate (below D 3.4 from its closed form):

| D | solution 3 | 4 | 5 | 6 | b calculated (solved), from solution 4 on |
|---|---|---|---|---|---|
| 3.4 | −1.6 (4.8) | −0.8 (3.4) | −0.7 (2.8) | | 0.141 (0.122), 0.114 (0.100) |
| 4 | −1.6 (4.7) | −0.8 (2.6) | −0.2 (1.8) | 0.0 (1.3) | 0.142 (0.135), 0.115 (0.112), 0.096 (0.099) |
| 4.5 | +2.7 (5.1) | −1.3 (2.8) | −0.7 (1.7) | +0.1 (1.2) | 0.134 (0.128), 0.116 (0.117), 0.090 (0.099) |
| 5 | +1.1 (5.5) | no root | −0.4 (2.0) | −0.1 (1.3) | 0.108 (0.111), 0.090 (0.101) |

- **The solved slope** is read from 0.25 to 0.6 of the rest. With four other parts, from 0.1, 0.15, 0.2 or 0.3 to 0.5 or
  0.6, the median miss is 5 to 9 % and the largest 17 %.
- **Largest gap to the solved rate** from 1.0 after the reversal to the stop: 0.16, 0.13, 0.22 at D 4 (4 to 6), 0.41 and
  0.42 at D 3.4. After the first fifth of the rest it is 0.06 in the median, 0.24 at most.
- **Steps of h** from solution 4 on are 0.0 to 0.3 % too long at D 3.4 to 3.5 (constant rate −2.9 to −3.2 %). From D 3.7
  on they are 0.3 to 4.5 % too long, no better than its −0.5 to −2.1 %.
- **D 5 to 5.5: not valid,** though the numbers are good (10 of 12 roots, rms 0.7 %). I₁ reads the center after its
  reversal only if h > 12ν/R, that is 5.1, 6.4, 8.1, 11, 20 at D 3.4, 4, 4.5, 5, 5.5. Solutions 3, 4, 5 fail this from D
  3.9, 4.3, 4.5 on. At D 6 only 3 and 4 have a root, at D 7 none.

## 3. Limits

- **The slope alone does not repair h.** With b solved but the line cut at the reversals, as in `none`, h stays 1.4 to
  2.6 % too long at D 4.5 (run once, without a command).
- **The third power** (`third`). For a constant rate I₂ reads the center before its reversal, or at most 1.6 after it,
  in all rows. On the calculated line it is 0.003 to 0.03 of its natural size without being asked for, and changes by as
  much from curve to curve. So linear theory ends at q = 2. No power reads the burst.
- **Long rests** (`ask --more`, `limit`). b h rises with h, to 1.09 at D 4 (h = 14.9) and 1.33 at D 3.4 (13.9). Carried
  on in 1/h it ends near 1.1 and 1.4. Held there, the step is 1 and 3 % longer than that of a constant rate, and 0.1 %
  shorter at D 5 (b h 0.74). Solved: +0.9 to +1.6, +1.9 to +3.3, −0.6 to +0.5 %.

## 4. What was chosen, and what had been seen (`choices`, D 3.5, 4 and 4.5, solutions 4 to 6)

| choice | seen before it was made | range | h moves by, % | b by |
|---|---|---|---|---|
| beginning | all misses of a version that began at F = 5 | F = 8, 6, 5 | 0.3, 1.4, 2.9 at D 3.5; 0.0, 0.1, 0.4 at D 4 | 5 % |
| stop | h at D 4 and 4.5 for several stops | 0.25 to 0.45 h after the field's zero | −0.8 to +0.7 | 14 % |
| curve ln(r/T), mean of 0.6 and 1 | set in an earlier note | 0.3 to 1.5 | −0.5 to +1.6 | 14 % |
| family, slope of arcoth F ∼ (sinh)^p, p = 0 | known to fit at D 4 | p = ±0.25 | −0.4 to +0.9 | 10 % |

- **The stop.** At D 3.5 and 4 the closing part falls with every later stop, since the center nears the cone. So the
  best is the last of the list, 0.35 h. At 0.45 h every h is 0.1 to 0.2 % shorter, solution 6 too. From D 4.5 on the
  rate nears √(8/(10 − D)) there, where the drift terms grow.
- **Never compared with any version:** D 3.15 to 3.35, and solution 5 at D 3.4 and 3.45. Rms 1.0 % on seven rows from
  number 4 on (constant rate 4.2 %), 1.6 % on three of solution 3 (7.2 %).

## 5. Predictions, each committed before its run, and checks

| commit | prediction | outcome |
|---|---|---|
| c9f88ead7 | h within 1.5 %, b within 15 % at D 4 and 5; two roots at D 3.4 | held at D 4 and 5; **failed** at D 3.4, +11 and +7.6 %, and numbered wrongly |
| 013f4894f | all D, rms 0.7 to 1.4 % | **failed,** 2.5 %: the line began at F = 5, the end of a table |
| b58ee49c5 | changed program: 1.2 % rms and 2 % each up to D 4.9; fails above D 5.2 | first part held; second **failed,** it does not |
| 6c02b37f6 | D below 3.4, later solutions 5: too short by 1.4 to 2, 0.7 to 1.4, 0.3 to 0.8 % | held, 10 of 10. I said less than 6 % for the constant rate at solution 3, it is 7.2 % |

Exit 0: `check`, `score`, `third`, `limit`, `plot --check`, `solve --D=4,4.5`. Exit 1 as they must:
`check --mutate=closing` and `half`; `solve --D=4,4.5` with `--mutate=mass` (rms 7.4 %), `power` (half way from λ₀ to
λ₁, 3.5 %) and `slope` (a rising rate as a start: no root). **A power a little off does not fail:** 0.9 to 1.2 for q = 1
moves h by up to 1.8 % (first version). Planted numbers come back within 10⁻¹⁰. Flux, closing part, tail and factor are
those of PERIOD_FROM_ENDS.md. No second program.
