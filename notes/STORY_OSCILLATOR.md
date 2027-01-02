# Equations of electronic oscillators against the higher solutions (#1326)

Notation as in [REST_LENGTH.md](REST_LENGTH.md): h half the period, A the size at the center, F the center's rate, D = 4
unless said. All numbers are computed, in [story_oscillator.csv](../solver/newmath/story_oscillator.csv). No field
equation was solved anew. The derivations are *formal*.

| Candidate | Verdict |
|---|---|
| A loop that closes with the gain 1 and whole turns | **same equation,** and at D 4 its gain follows from the center without a constant. Above D 4 it comes out 10 to 24 % high |
| Oscillator with a fixed delay | refuted: it has equal steps in 1/h. Here h has them (1.814 to 1.852), 1/h falls from 0.083 to 0.018 |
| Periodic orbits beside an orbit that joins saddles (Shil'nikov) | a picture only. Its step, its count and its limit fail |
| Flip-flop at its metastable point | the law of the waiting time, known. Its nonlinear part holds only away from the center |
| Sensitivity to a pulse at each moment | the curve is that of a wave on the static region. Near such orbits an oscillator's can diverge (Shaw et al., arXiv:1103.5647, abstract) |

![Gain of the loop in the complex plane at D 4 and 4.5](../solver/newmath/story_oscillator.svg)

## 1. The loop

**What is definition.** Cut the loop at the light cone. The misfit is c, the calculated part of the tails c_t, and L = 1
− c/c_t. A solution has c = 0, so L = 1 there by definition, whatever c_t is. P029 is the polar plot of L, Nyquist's.
Not definition: L is a single exponential over 92 held fields (rms 0.6 %), and what follows.

**Its points of gain 1** (`zeros`). Two real conditions, size and phase, for two unknowns, h and A. The fit is free, no
closed form, and leaves out all fields within 0.4 of solutions 2 and 3 (61 stay). Misses in percent of a step:

| exponents | solution 2, h and A | 3 | 4 | other points |
|---|---|---|---|---|
| linear | +1.3, +0.3 | −2.5, −1.2 | −7.7, −3.5 | one near solution 1, 0.40 too long |
| quadratic, looked at inside the fields | +2.1, +0.2 | +0.5, +0.6 | | none |

Linear exponents have one point per turn by construction. Only the second row can show others.

**The gain from the center alone** (`gain`). REST_LENGTH.md section 1 has a constant C, and
[the review](REST_LENGTH_REVIEW.md) asks for 1 and finds 0.6. Two parts were missing:

1. The factor of the later reversals belongs to each moment, not to the mean rate: 0.79 to 0.86 in place of 0.6.
2. The tail was that of a *steady* core. But F falls during a rest. To first order y = Φ_F(z) − (dF/dτ) E₂(z), with E₂
   from the perturbation equations of `growth_low_d.py`. It adds 20 to 32 % at D 4. Two identities test E (`core`).

| solution | 2 | 3 | 4 | 5 | 6 | D 4.5: 4, 5, 6 | D 5: 4 to 7 |
|---|---|---|---|---|---|---|---|
| steady tail, as known | 0.988 | 0.972 | 0.958 | 0.955 | 0.952 | 1.25, 1.26, 1.29 | 1.61 to 1.86 |
| both parts in: size | 1.047 | 1.028 | 1.036 | 1.025 | 1.029 | 1.12, 1.11, 1.10 | 1.19 to 1.24 |
| phase, turns | +0.048 | +0.013 | −0.000 | −0.002 | −0.002 | +0.015, +0.006, +0.004 | +0.033 to +0.006 |

- **At D 4 no constant is left,** while the tails fall by 250 from solution 3 to 6. Nothing was fitted. Curves and
  window are those of REST_LENGTH.md. Others give 0.96 to 1.19 and up to 0.045 of a turn: that is how well L is known.
  Mass 2, the change of F with the wrong sign, no factor, or h 5 % too long break it.
- **At D 4.5 and 5 the gain misses.** The size is past the bar set beforehand, 0.1 at D 4.5 and 0.2 at D 5, at all
  three solutions of D 4.5 and at solutions 5 to 7 of D 5. The phase is within its bar. Why is not known.

- **h and A.** With the course of a solution's own rate, L = 1 gives h within 0.20 % and A within 0.36 %. With the
  course of solution 3, h of 4, 5 and 6 comes out −0.9, −1.2 and −1.4 % off (−2.0 to −2.9 % before).
- **The next solution.** With the courses of two solutions carried on linearly (`next`), L = 1 gives h of solutions 5
  and 6 within 0.04 and 0.06 %, A within 0.6 and 0.3 %. An equal step of h gives 0.05 and 0.12 %, so this does not show
  that the loop knows more. For solution 7, not solved: period 26.118, an equal step 26.095.
- **What it still takes from the solved solution:** the course of F over the rest, and one number that places the center
  against the light cone. So the period is not closed. An equation for the course of F is what is missing.

**The count by Nyquist's criterion** (`count`). For a real growth rate the loop has size 1, and only its phase turns.

- The map over half a period has exactly **2k growing numbers** for solutions 2 to 4, all of the solution's own
  symmetry: the 2k − 1 modes and the rate of the light cone. So the loop's count is 2k, two for each turn. The odd
  number comes from one of them being a choice of the light ray, no mode.
- This moves the question, it does not answer it. The calculated phase misses that extra root by 0.10 to 0.13 of a half
  turn. It ends at 2k less 0.45 to 0.58 at D 3.5 and less 0.01 to 0.10 at D 4, but 2k plus 0.09 to 0.23 from D 4.5 on,
  one root too many. The fastest mode decides, and its phase is not derived ([GROWTH_LOW_D.md](GROWTH_LOW_D.md)).

## 2. Saddles

Half a turn of the static solution's own oscillation is π/√(2n − n²/4), n = D − 2. Beside such a saddle each further
orbit has half a turn more per passage (*by hand*). At D 4 this is 1.814, the step from solution 2 to 3 (`steps`,
`rest`).

- **The step fits at D 4.0 to 4.1 only.** Solved over static is 1.38 at D 3.005, 1.11 at 3.5, 0.81 at 5 and 0.42 at 7.
  From D 10 on the static solution does not oscillate, and the solutions are there. The agreement at D 4 is a crossing.
- **No orbit to converge to.** The center's least rate less 1 falls only by 1.22, 1.16 and 1.13 per solution, and A
  grows by 1.8. Kol's solution is not regular at the center, so it is no point of the same space.
- **The count grows,** 2k − 1. Beside a saddle with finitely many directions it cannot. A long wave has room for more
  the longer it is (Sandstede and Scheel, Physica D, 2000, known to me from a summary).

## 3. A pulse during a rest

REST_KICK.md (branch wip/i1326-kick-surface) was committed 43 seconds before my forecast and read after. Three values
were known to me. A pulse scatters on the static region by 4Ψ_UV = m²Ψ, nothing fitted (`pulse`, `score`).

- **Half way to the light cone** it gives all 12 shifts of solutions 2 and 3 within a factor 2 (0.57 to 0.86), over a
  range of 1900. From 0.15 to 0.55 of the rest the shift falls 30 and 76 times. Calculated: 35 and 86. The rate 1.464
  gives 10 and 28, the fastest mode 84 and 1100. So no single growth rate describes these shifts.
- **Elsewhere it is poorer:** near the cone 9 of 12. At 0.1 in solution 2 the sign is wrong. Blind, at 0.2 and 0.3: all
  8 signs, 5 of 8 sizes.
- **The second-order part** (`log`) is 0.73 of the square of the first for a flip-flop. Half way in solution 3: 0.76,
  0.75 and 0.85. In solution 2 0.30 to 1.53. Near the center it is negative, −1.2 to −11: the law fails there.
- **Forecast, solution 4, half way** (`carry`), per unit pulse at 0.15, 0.25, 0.35, 0.45, 0.55 of the rest: 47965,
  13282, 3522, 883, 205, each ± 20 %. The common factor 0.567 is read from solutions 2 and 3.

## 4. Forecasts and commands

Each was committed before its numbers. **Held:** the zeros, the count, the gain at D 4, h and A from the own course.
**Failed:** the gain at D 4.5 and 5; the closed-form slopes give the step of h 8 to 9 % too long (bar 5 %, `loop`); the
closest approach on the light cone falls by 15.5 and 4.7, not 8.5; the flip-flop's second order; the blind places (5 of
8). The course of solution 3 did better than I wrote. The center's part of `rest` was known to me.

`python3 solver/newmath/story_oscillator.py CMD`, the commands and planted faults are in its docstring. `gain`, `loop`,
`score` and `log` exit 1 for the misses above, the others 0, each planted fault 1. `score`, `log` and `write` need the
tables of REST_KICK.md in `solver/matter/data`, or `--kick=DIR`.
