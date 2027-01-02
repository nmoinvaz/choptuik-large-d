# The half periods from the dimension alone, within 2 to 4 % (#1326)

Notation: n = D − 2, s = √(D − 1), $`w_0 = 2\,\mathrm{arcoth}\,s`$, h half the period, τ = −ln(time left) since a
reversal of the center, F the rate and A the size of √2|φ| there. $`I_0`$ and $`T_0`$ are the two sides of the condition
of [REST_LENGTH.md](REST_LENGTH.md) section 1: the wave of the core has to cancel what the tails of the later reversals
leave on the past light cone at the power $`\lambda = (nh/2 + i\pi)/w_0`$. $`I_1`$ is the same for the next power
([CENTER_COURSE.md](CENTER_COURSE.md)). The derivation is *formal*, the numbers are computed. Script
[period_from_ends.py](../solver/newmath/period_from_ends.py).

**Verdict.**

1. **With no solved solution put in, two equations give h of all solutions** (section 1). Put in is D and one
   simplification: the rate of the center is constant. From D 3.4 to 5.5 h of solutions 4 to 6 is too long by 1.2 to 3.8
   %. The miss shrinks with each further solution.
2. **One root for each solution and none besides,** D 4, h from 3.5 to 14, F from 1.3 to 3.1.
3. **With the two ends of the course from ONE solved solution** h of the others follows within 0.7 % at D 4 and 0.2 % at
   D 5 (section 2).
4. **It explains the period. It is no better forecast** than an equal step of h where two solutions are solved (section
   3).
5. **Not explained:** the size A, 12 to 14 % too small with a constant rate at D 4, and the course of F itself.
   **Nothing is shown at D 6 and 7** (section 5).

![Half periods calculated from the dimension alone against the solved ones, D 3.4 to 5.5, and the miss in percent](../solver/newmath/period_from_ends.svg)

## 1. No solved solution (`none`, `roots`)

The center moves with one constant rate F, so A = Fh/2. Its wave is the tail of the steady self-similar core of that
rate, with the factor of the later reversals. The center reverses on the line of the exact reversal, and the sum starts
there. $`I_0 = T_0`$ is two real equations for h and F.

| D | 4 | 5 | 6 | 7 | F |
|---|---|---|---|---|---|
| 4 | +2.6 % | +1.8 % | +1.3 % | +1.1 % against an equal step | 1.76 |
| 4.5 | +2.8 % | +1.7 % | +1.2 % | | 1.64 |
| 5 | +3.3 % | +2.0 % | +1.3 % | +0.9 % | 1.55 |

- **The forecast** was written after D 4 and 5 had been tried: too long by less than 5.5 % for solution 4, 3.5 % for 5
  and 2.5 % for 6, at every other stored D from 3.4 to 5.5. It held in all 26 dimensions. Solution 3 is 4.5 to 5.5 % too
  long.
- **What was chosen:** the curves ln(r/T) = 0.6 and 1. Others from −0.5 to 1.5 give +0.7 to +2.8 % at D 4 and +0.4 to
  +4.9 % at D 5. Where the sum stops does not matter for a constant rate.
- **Mass 2** in place of 2 − n/4 is off by −5 to +12 % and fails at all nine solutions tried.
- **The roots** were searched without the solved values. All others that turned up first were errors of a loop with too
  few points.

## 2. The ends from one solution (`one`, `ends`)

Put in, unchanged for every h: F(τ) for the first 1.0 and the last 0.5 of the rest of one solution, and the place v of
its reversal. Between them artanh(1/F) is the cubic that joins both ends, plus one number m times sin²πu. Unknown are h
and m.

| D | input | solution 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|
| 4 | 5 | +1.7 % | +0.7 % | | +0.6 % | |
| 4 | 4 | +1.6 % | | +0.2 % | +0.2 % | |
| 5 | 5 | +0.7 % | −0.1 % | | −0.2 % | −0.1 % |

- **The seven for solutions 4 to 7 were forecast** within 1 % (D 4) and 0.5 % (D 5), and held. A constant h/k is closer
  in two of them.
- **Good to about 0.5 %,** not to the digits shown. Other lengths of the ends, stops and curves give −0.6 to +1.0 % for
  solution 6 from 5 at D 4.
- **Nothing that goes in knows the h that comes out.** v was the suspect. It is the distance in the plane between the
  center's reversal and the line of the exact one (*by hand*: on the plane that line is T cosh(w₀/2) − X sinh(w₀/2) =
  nh/2). Moving it by 0.05 moves h by 0.1 %.
- **How well the ends must be known,** solution 6 from 5 at D 4: the first stretch 10 % too fast or slow −0.4 or 0.0 %,
  the last one −1.3 or +2.5 %, 3 % in the last one 0.5 to 0.6 %.
- **Which equation fixes what.** They act together. At the right size of $`I_0`$ its turn falls by 0.53 to 0.58 per unit
  of h (D 4), one turn per solution. With m held instead, the turn alone puts h anywhere from 10.2 to 12.0, the size
  alone from 9.2 to 13.5.
- **$`I_1`$ is not needed.** With it and a second number of the middle five of the seven are worse.
- **Controls:** mass 2 misses by 2.7 to 8.8 % at all ten. The two ends exchanged miss at D 4 (0.5 to 9.6 %), **but not
  for solutions 6 and 7 at D 5** (−0.3 and 0.0 %): there h does not know the shape of the course.
- One further root, h 8.21, needs F below the range of the tables. Its gain changes by a factor of 50 with the curve, so
  it is none.

## 3. Both ends carried on from solutions 4 and 5 (`two`)

With the common end of the course, L − a e^(−h/2), its departure and the arrival carried on, and $`I_0 = T_0`$,
$`I_1 = 0`$: +0.21 % (solution 6, D 4), +0.16 % (6, D 5), +0.21 % (7, D 5). An equal step of h is closer in all three:
−0.12, −0.06, −0.09 %.

## 4. The ends of the sum

The sum starts at the reversal in section 1 and at 0.04 of the rest in 2 and 3. A start from 0.015 to 0.05 moves h by up
to 0.3 %, except for one case without a root. It stops at 0.65. The wave that is then between curve and light cone is
added as a finite part (the idea is that of the expert of the pole paper, checked here): for a constant rate the sum is
then the same for every stop within 8×10⁻⁴, and two ways to take the finite part agree (`check`).

## 5. D 6 and 7: nothing is shown

F falls below $`\sqrt{8/(10-D)}`$ there, and the core's wave no longer oscillates. Calculated without splitting it, the
gain of the solved solutions is 0.4 to 4 in size, not 1. Asked only for the same gain as the input solution 5 has, six
settings scatter from −12 to +7 % and solution 7 has no root. Run once, without a command here.

## 6. Predictions

Committed before the runs, on wip/i1326-period.

| commit | prediction | outcome |
|---|---|---|
| 3053cd4f4 | both ends from 4 and 5: 0.8, 0.5 and 0.6 %; corrected by the miss at 5: 0.15 and 0.3 % | first part held; corrected **missed** at D 4 (−0.32 %) |
| its second | one solution: 1 % at D 4, 0.5 % at D 5; beats constant h/k in all three at D 5, at most two of four at D 4 | held |
| | no root between the solutions with F above 1.2 | held, after an error of mine was found |
| | D 6 within 1 %, D 7 within 2 %, from solution 5 | **missed** |
| d915d6321 | no solved solution: the bars of section 1 | held in every case |

## 7. Checks

`check` (`--mutate=sign` exits 1), `none --D=4,4.5,5 --mutate=mass` (1), `one` (`--mutate=mass`, `swap` 1),
`roots --kind=none`, `plot --check`. `two` exits 1, as the equal step wins. `roots --kind=one` exits 1: solution 2 is
5.6 % off and its two curves differ by 1.3.

**For the table of relations:** half periods of solutions 4 to 7 ↔ smoothness on the past light cone at one power with a
core of constant rate; condition; numerical evidence; D 3.4 to 5.5; within 4 %, one root per solution at D 4. And R276:
with the ends of one solution within 0.7 and 0.2 %.
