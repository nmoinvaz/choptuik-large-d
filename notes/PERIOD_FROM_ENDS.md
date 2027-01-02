# The next half period from the two common ends of the center's course (#1326)

Notation as in [CENTER_COURSE.md](CENTER_COURSE.md): h half the period, F the rate at the center, τ = −ln(time left) since a
reversal, l the length of a reversal from the slope of the rate at it, $`I_q`$ and $`T_q`$ the two sides of the condition for the
power q on the past light cone. Solutions 4 and 5 are the only ones that are read.

## 1. What is put in

- **After a reversal** (from the round of 2 January): time left over l is $`L - a\,e^{-h/2}`$, L and a from solutions 4 and 5. With
  x = ln(L/(L − u)), u the proper time over l, $`\ln\tilde F_k = G(x) + E(x - h_k/2)`$. G and E follow from the two solutions, no form is
  assumed. Used up to x = h₅/2 − 1.
- **Before a reversal:** F at equal time in units of the next l, the difference of 4 and 5 carried on like $`e^{-h/2}`$. Used for the last 1.0
  in τ.
- **Between:** artanh(1/F) is the cubic that joins both ends smoothly, plus $`m_1\sin^2\pi u + m_2\sin^2\pi u\cos\pi u`$.
- **The place** of the center against the light cone at the reversal, $`v_k = v_5 + b(e^{-h_5/2} - e^{-h/2})`$, b from 4 and 5.
- **Unknown:** h, m₁, m₂. A is half the integral of F over the rest, so it is no further unknown.
- **Equations:** $`I_0 = T_0`$ and $`I_1 = 0`$, four real ones for three unknowns, solved by least squares (ln(I₀/T₀), I₁ over its largest running sum).
- **The ends of the sum.** It starts at 0.04 of the rest. It stops at 0.65 (q = 0) and 0.7 (q = 1), and the wave that is then between the
  curve and the light cone is added as a finite part (the expert's term, desk/gap3). For a planted core of constant rate the result is then the same for
  every stop, to five digits. What lies before 0.04 is left out. Curves ln(r/T) = 0.6 and 1, mean of both.

## 2. Training, solution 5 from 3 and 4

h off by +0.61 % at D 4 and +0.04 % at D 5; over other curves and stops +0.54 to +0.82 and −0.04 to +0.25 %. An equal step of h is off by +0.05 and −0.16 %.

## 3. Forecast, committed before any run with solutions 4 and 5 as ends

1. *As it stands* h of solution 6 is within 0.8 % at D 4 and within 0.5 % at D 5, h of solution 7 at D 5 within 0.6 %.
2. *Corrected by the miss at solution 5 itself* (the same method asked for the h of 5, from the ends of 4 and 5) within 0.15 % at D 4 and 0.3 % at D 5.
3. **The rival** is the equal step, h₆ = 2h₅ − h₄. I expect it to win at D 5 and to be near the corrected value at D 4. The method counts as a better forecast only
   if it is closer than the equal step in more than half of all cases that can be run.
4. Control: mass 2 in place of 2 − n/4 must be off by more than 1 %.

*Outcome, 10:04 UTC:* +0.20 % (solution 6, D 4), +0.20 % (6, D 5), +0.18 % (7, D 5). Point 1 held. Point 2: −0.32 % at D 4, **missed**, and
+0.20 % at D 5, held. The equal step wins all three (−0.12, −0.06, −0.09 %).

## 4. One solution as the only input: forecast, committed before its runs

**Input:** F as a function of τ from a reversal to τ = 1.0 and over the last 0.5 before the next one, and v, all from ONE solution, unchanged for every
h. Nothing is carried on, so L and a are not used. The middle is the cubic.

- *Form A:* $`I_0 = T_0`$ alone, unknown h and m₁ (m₂ = 0). Two real equations, two unknowns.
- *Form B:* both conditions, unknown h, m₁, m₂, least squares.

**Training with solution 3 as input** (D 4; D 5), h off in percent. Form A: solution 3 itself +1.2; +0.1, 4: +0.4; 0.0, 5: +2.9; +0.1. Form B: +1.9; +0.7, +1.3; +1.3,
+0.6; +0.7. So $`I_1`$ makes h worse, and form A is the one that is forecast.

**Form A:** at D 4 h of 6 and 4 from 5, and of 5 and 6 from 4, all within 1 %. At D 5 h of 4, 6 and 7 from 5, all within 0.5 %. Form B is worse in most cases.

**Rival:** constant h/k: at D 4 +0.15 % (5 to 6), −0.41 % (5 to 4), +0.41 % (4 to 5), +0.56 % (4 to 6), at D 5 −1.02, +0.63, +1.10 %. Form A beats it in all three at
D 5 and in at most two of four at D 4.

**Controls that must be off by more than 1 %** (solution 6 from 5, D 4, form A): mass 2, the two ends exchanged. Input 5 % too long in τ: I expect more than 0.5 % only, since the
ends hardly know their own period. Leaving $`I_1`$ out is form A itself. It does not fail in training, so $`I_1`$ is not what fixes h.

**Roots, D 4, input solution 5, form A,** h from 4 to 14 in steps of 0.25 with m₁ = −0.3, 0 and 0.3: one root within 2 % of each of solutions 3, 4, 5 and 6, one near 13.05,
where the equal step puts solution 7, and none between that has F above 1.2 throughout the middle.

*Outcome, run 10:10 UTC (roots 10:13 and 10:17), forecast d. 10:09.* Form A, h off in percent:

| D | input | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|
| 4 | 5 | +1.80 | +0.68 | (+0.49) | +0.56 | +1.2 against the equal step |
| 4 | 4 | +1.60 | (+0.39) | +0.19 | +0.23 | +0.1 against the equal step |
| 5 | 5 | +0.73 | −0.12 | (−0.23) | −0.19 | −0.09 |

In brackets: the input itself. All seven within the bars. Constant h/k is closer for 4 and 6 from 5 at D 4 and farther in the other five. Form B is worse in five
of seven. Controls: mass 2 −6.7 %, ends exchanged no root, input 5 % too long in τ lands on another root (17.6 %). The first search for 6 from 4 fell to
the root of 5; the list of all roots found it. Roots at D 4 from 5: 4.072, 5.765, 7.557, 9.390, 11.259, 13.201, and three more at 4.562, 8.094 and 8.100. In the first two
of these F rises again in the middle, in the third it is 1.19. So *none between with F above 1.2* is **missed**.

## 5. D 6 and 7: forecast, committed before the runs with solution 5 as input

F falls below $`\sqrt{8/(10-D)}`$ there and the core's wave no longer oscillates. It is taken as the real first-order field from the field equations, with the
weight of loop_second_round.py that has the later reversals in it. Without the two exponentials I find no stable finite part at the light cone, so the sum is
left open. The gain of a solution is then **not 1**: 0.4 to 4.1 in size for solution 4 at D 6, by curve and stop. So the relation itself is not shown at D 6.
What can be asked is less: has the calculated gain of the next solution the same value as that of the input? h and m₁ are solved for that.

*Training* at D 6 from solution 4, on ln(r/T) = 0, 0.3, 0.6 and stops 0.55, 0.7: solution 5 −2.0 to +1.0 % (one of six without a root), solution 3 −1.6 to +0.4 %.

*Forecast* from solution 5, the median over the same six settings: h of 4, 6 and 7 within 1 % at D 6 and within 2 % at D 7. Constant h/k is off by −2.3, +1.5,
+2.5 % and −4.1, +2.9, +5.0 %, and is beaten in all six.

*Outcome of section 5, 10:35 UTC.* D 6: 4 −0.3 % (six settings from −11.6 to +3.8 %), 6 −1.8 %, **missed**, 7 no root, **missed**. D 7: 4 0.0 %, 6 +1.5 %, 7 no root,
**missed**. The single settings scatter by several percent, so nothing is shown at D 6 and 7.

## 6. How well the ends must be known (10:39 UTC)

Solution 6 from 5 at D 4, 7 from 5 at D 5: the first stretch 10 % too fast moves h by −0.4 and −0.3 %, the last one by −1.3 and −0.5 %, 10 % too slow by +2.8 % (D 4).
3 % in the last stretch is 0.7 % in h. So crude ends are enough for 1 to 3 %.

## 7. No solved solution at all: forecast, committed before its runs

**What is put in:** D. The rate F is one constant during the whole rest, v = 0 (the center reverses on the line of the exact reversal), the sum starts at the reversal.
Unknown: h and F. Equation: $`I_0 = T_0`$, two real ones. A = Fh/2.

*Found by trying, 10:42 UTC, so no evidence:* D 4, solutions 4, 5, 6: h +2.6, +1.8, +1.3 %. D 5, 4 to 7: +3.3, +2.0, +1.3, +0.9 %. F is 1.76 and 1.54 to 1.55 for all of them. Curves
ln(r/T) from −0.5 to 1.5 give +0.4 to +4.9 %, all positive. Mass 2 in place of 2 − n/4: −2.8 to −5.0 % at D 4, −5.0 to +8.4 % at D 5.

**Forecast** for every solution from number 4 on that hp/data/solutions_all_D.csv holds with D from 3.4 to 5.5, except D 4 and 5: h is too long in every case, by less than 5.5 % for solution 4, 3.5 %
for 5, 2.5 % for 6, 2 % from 7 on, and at one D by less for each higher solution. Mass 2 misses these bars in most cases. Below D 3.6 I am less sure, since the rests are
longest and the tail falls slowest there.

*Outcome of section 7, 10:51 UTC: held in every case,* 26 dimensions and all their solutions from 4 on, +1.7 to +3.8 %. Each search began at 1.02 times the
solved h, so the list of all roots is still owed.
