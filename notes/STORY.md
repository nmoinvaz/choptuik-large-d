# The story of the higher solutions: reversals, rests and what sets the period (#1326, #1331)

This note tells in one place what was found about the discretely self-similar (DSS) solutions beside Choptuik's, and
which relations hold, which are guesses and which failed. All numbers are computed. What is more than that is marked:
*derived* (by hand, from the field equations), *exact* (checked symbolically) or *certified*. A *conjecture* is a guess
from values. The proofs stand in the notes that are linked, each relation with its row in
[RELATIONS.md](../RELATIONS.md) (R…), each result in [findings.csv](../findings.csv) (F…), each graph in
[choptuik-large-d-graphs](https://github.com/nmoinvaz/choptuik-large-d-graphs).

Older graphs use plain words: *flip* for a reversal, *wait* for a rest, *echo* for one period Δ. Notation: n = D − 2,
s = √(D − 1), w = 2 arcoth s, h = Δ/2, g = √2 dφ/d ln r on the past light cone of the singularity. At D = 4, s = √3
and w = ln(2 + √3) = 1.317.

## The story in short

1. A collapse tuned to the threshold of black-hole formation repeats itself on smaller and smaller scales. At D = 4
   solution 1 is 31 times smaller after each period, and so is the mass inside. The ratio of mass to size stays. A
   small error grows by about 10⁴ per period, so it ends in a black hole or disperses ([K002](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/collapse/K002-tight-packing-not-mass.svg), [G053](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/growth/G053-why-a-small-change-grows.svg)).
2. Solution 1 is not alone. At D = 4 six DSS solutions are known, at D = ∞ 62, up to number 125. Solution k has 2k − 1
   growing modes, so only solution 1 is reached by tuning one number.
3. On the light cone the field's rate g is a square wave with rounded edges ([F032](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F032-one-oscilloscope-wave.svg)). A flat part is a *rest*: g stays at
   ±1, the value of a static solution. An edge is a *reversal*.
4. From D = 3.2 to 6 the reversals of solutions 3 and up are nearly the same on the light cone, close to an exact solution found by Kol in 2005. What differs from solution to solution is the length of the rests ([P026](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/periods/P026-flips-stay-waiting-grows.svg)).
5. So the question for the period is: **what sets the length of a rest?** It lasts until a small part has grown large.
   The size of this part and the length of the rest are one number, 15 times smaller and 1.85 longer for each solution
   at D = 4, so this does not say what sets it. The condition that the field is smooth on the past light cone picks the
   lengths that are allowed. With a center of constant rate it gives them from D alone within a few percent from
   solution 4 on (R292). The true course of the center is not derived.

![The six solutions at D = 4. Left: one period of each as a ring, its two reversals in color and its rests pale; the ring of solution 1 has no rest, since its reversals meet. Right: the period of each solution against D from 4 to 10](../paper/reversal/periods.svg)

The figure is that of the paper on reversals. Each ring is one period at D = 4, and equal lengths are equal times.

**Why solution 1 has no rest.** At D = 4 its two reversals follow each other too soon. Two exact reversals at their distance cross where the rate is 0.86, before it has reached that of a rest, and solution 1 turns back at 0.82. At the distance of solution 2 they cross at 0.989 (R277, [F041](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F041-two-flips-cross-too-early.svg)). Counted in time, with a rest as |g| > 0.9: two exact reversals take 3.95, and the whole period of solution 1 is 3.45 ([F037](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F037-squeezed-hard-gets-intense.svg)). The count depends on that bound, the crossing does not.

This holds near D = 4 only. Solution 1 turns back 0.01 to 0.06 below the crossing from D = 3.14 to 4, and 0.14 and more
below it from D = 8 on: there its reversal is another one than Kol's, and no member of the family of exact solutions
that holds Kol's (R279). Close to D = 3 the rate rises again and passes that of a rest, up to 1.16 at D = 3.000006.

## One number for each solution

p = nΔ/(4w) stands in four places. All four are the period in other units, so they are one fact. At D = 4, p = Δ/(2w) is
1.31, 2.92, 4.30, 5.70, 7.10 and 8.50 for solutions 1 to 6
([cone_number.csv](../solver/newmath/cone_number.csv), [P027](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/periods/P027-one-number-runs-through-everything.svg), R272).

| What | Relation | Status |
|---|---|---|
| period | Δ = 4wp/n, at D = 4 Δ = 2 ln(2 + √3) p | p is defined by it; the exact statement is Δ = 2w(1 + 2J/n) with the solution's own w (*exact*, R012), which is that of the exact reversal within 1 % from solution 2 on and 0.02 % at solution 4 |
| what ends a rest | its size at the last reversal goes like e^(−4wp/(s + 1)), at D = 4 about 0.641 e^(−1.93p) | *derived* from the exact reversal; its size in the solutions is not independent of h |
| wall between center and light cone | a small wave meets the wall p²/ρ² | *derived* up to a gap in the argument (R269) |
| smoothness on the light cone | a field that is not smooth there contains the distance to the power p | *derived* (R087, R241), with the solution's own area in place of w: 1.63, 2.95, 4.30, 5.70, 7.10 and 8.50 at D = 4; real part of the exponent first in C. Ecker et al., arXiv:2602.10185, Eq. (156), constant case in Christodoulou's work |

How p grows with the number k of the solution:

- **At D = 6 and 7 the steps rise from 1.91 to 1.99** with the number of the solution, toward 2, the step 8w/n of h. The
  closure relation gives it where the center no longer matters (R260).
- **At D = 4 it adds 1.40, and p ≈ 1.40 k + 0.10.** This is a description, no law. It follows from the dimensions beside
  D = 4 and is met within 0.1 % by solutions 3 to 6.
- **p = √2 k is refuted** ([P028](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/periods/P028-sqrt-two-only-a-point.svg), R273). From D = 3.5 to 5 without D = 4, 15 fits give slopes from 1.398 to 1.402 and
  offsets from 0.08 to 0.11; √2 k needs 1.414 and 0. Synthetic data with √2 k were recognized. Whether the steps tend to
  √2 for high solutions is open.

## The reversal

| Relation | Status | Where |
|---|---|---|
| The reversal is r^n = cosh χ · e^(sθ), from a static solution to its time reverse | *exact*; Kol, hep-th/0502033, Eq. (3.10); at D = 4 Christodoulou's orbit at k² = 1/3 | R067, R073 |
| On a light ray dg/dτ = (1 − g²)(s + g); one reversal has the area w | *exact* | R068 |
| Higher solutions come closer to it: at D = 4 solution 6 within 7×10⁻⁶ in area | computed; that the limit is exact is open | R069, F1426 |
| The reversal starts on the light cone and moves inward on the exact path | computed | [F025](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F025-flip-runs-inward-on-exact-path.svg), R072 |
| Half a period is a boost by w | computed | R070 |
| The same equation describes the switching of a small magnet and the inversion of Kasner epochs inside black holes | *exact*, an analogy | F1370, F1495 |

**The rounded edges.** The push g'/(1 − g²) − g is a square wave of height s without its fast parts ([F014](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F014-push-is-a-filtered-square-wave.svg), R076). The
fast parts die exponentially, as fast as the nearest singularity at complex time is near. For one exact reversal this
distance is π/(2(s + 1)) (*derived*), 0.575 at D = 4. Where the push turns between two tails it is π/(4s). Solution 1,
which has no rest, keeps little more than the first harmonic.

**The two poles at the center.** Beside each reversal at the center the rate of the field has a pair of poles at complex
time, one above and one below real time ([C010](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/center/C010-pole-at-complex-time.svg)). Their strength is 1/√(D − 1) (*exact*, R088). There the field equations
give the isotropic collapse of a scalar field. They set how sharp the reversal at the center is. They do not set the
rest (R271).

## The rest

- **Only the rests grow.** At D = 4 a period of solutions 2 to 6 has two reversals of 3.91 to 3.96 together, against
  3.948 for two exact ones (R266). [REST_PARTS.md](REST_PARTS.md).
- **Gravity stands still in a rest, the field does not** ([F023](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F023-field-moves-gravity-stands-still.svg), R082). The strength 2m/r^(D−3) is 1/(D − 2) at every
  distance outside the core: one half at D = 4, 95 % at D = 3.05, and 1, that of a horizon, only at D = 3 ([F034](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F034-black-hole-wall-and-ours.svg)). Space
  is a cone whose distances are stretched by √((D − 2)/(D − 3)) ([F031](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F031-space-during-a-wait.svg)). This is why no rest exists at D = 3.
- **What ends a rest** grows at the rate 2(s − 1) until the next reversal and comes 12.9 to 15.3 times smaller in the
  next
  solution between D = 3 and 4.5 ([F026](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F026-what-ends-the-rest-starts-smaller.svg), [F027](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F027-fifteen-times-smaller-near-four-dimensions.svg), R267). It is the small remainder of contributions up to 25 times larger
  that nearly cancel (R268).
- **The wall.** A small wave on its way from the center to the light cone has to pass a wall, as in alpha
  decay (R269). Only the equation is the same. The wall sets the phase of the wave and not the length of a rest: what a wave keeps behind it fits the small part at D = 4 and not at other D (R286, [F042](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F042-nuclear-decay-fits-only-here.svg)). The wall is no gravity, and it stands at the light cone. It comes from asking the wave to repeat itself ([STORY_WALL.md](STORY_WALL.md)).
- **Two relations between the period and the center** (D = 4):
  1. A phase of this wave grows by one full turn from each solution to the next (R098). Computed on solutions 2 to 6,
     within 0.02 of a turn at D = 4.
  2. The growing tails of all later reversals add up to a part that is not smooth on the light cone, and the wave of the
     center has to cancel it (R276). The tails' part is *derived* in closed form, twice. The center's wave is known up
     to one complex constant for each D. Off the solutions the misfit is a sum of two such parts: on 92 fields between
     solutions 2 and 3 the misfit on the light cone is the sum of the two, and the center's part makes one turn from one solution to the next, 1.000 from 2 to 3 and 1.001 from 3 to 4 ([P029](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/periods/P029-one-full-turn-between-solutions.svg)). [REST_LENGTH.md](REST_LENGTH.md), review:
     [REST_LENGTH_REVIEW.md](REST_LENGTH_REVIEW.md).
- **The loop closes when the reversal is counted in.** From the light cone to the center and back is a loop, and a solution sits where the wave comes back with the gain 1 and no turn. Summed over the rest alone the gain is 0.83 to 1.03 ([CENTER_EXACT.md](CENTER_EXACT.md)). What was missing is the wave that the center sends while it reverses, 0.22 to 0.06 for solutions 3 to 6 at D = 4. With it the gain is 0.97 to 1.05 from D = 3.5 to 4.5, and 0.85 to 1.06 in a second form of the sum ([F068](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F068-loop-with-the-flip-counted-in.svg), [FLIP_WAVE.md](FLIP_WAVE.md), R276, R298). Four fields that are no solutions were read the same way: three give back the measured misfit and not 1. So the test can fail. It is no forecast of a period. The derivation is formal, and closer to the center terms of second order matter.
- **What is left fades with the rest.** The miss goes like e^(−L), L the length of the rest (R290, [P035](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/periods/P035-one-overall-arrow-of-misses.svg)). It is no second round of the loop: that was calculated and does not fit ([LOOP_SECOND_ROUND.md](LOOP_SECOND_ROUND.md)).
- **The dimension alone gives the ladder of periods, roughly.** Put in a center of one constant rate, the exact reversal and a smooth field on the past light cone. The condition then has one root for each solution and, at D = 4, none besides ([F064](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F064-ladder-from-the-dimension-alone.svg), R292). From solution 4 on h comes out 1.2 to 3.8 % too long, D = 3.4 to 5.5. For long rests the step from one solution to the next is a closed formula in D, met by 65 computed steps within 4.3 % from D = 3.2 to 12 ([F065](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F065-formula-for-the-added-wait.svg), R291). The derivation is formal. The factor with which a wave passes a reversal is derived (R296). Nothing on the way triggers a reversal: only those lengths are allowed that leave the field smooth. [PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md).
- **Not closed is the course of the center.** Its rate falls during a rest, which the constant rate leaves out. With the start and the end of one rest read from a single solution the same condition gives the other half periods within 0.7 % ([F059](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F059-one-wait-gives-the-others.svg)). The center has no equation of its own for this course; the ingoing wave sets it (R293, [CENTER_COURSE.md](CENTER_COURSE.md), [CENTER_BALANCE.md](CENTER_BALANCE.md), [CENTER_DATA.md](CENTER_DATA.md)). Against the share of half a period it is nearly one curve for solutions 3 to 6 (R289, [F044](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F044-center-runs-one-stretched-course.svg)). In artanh(1/F), F the rate, it is a straight line in the middle of a rest at D = 3.8 and 4 only ([F045](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F045-boost-angle-grows-evenly.svg)).
- **The center has to slow down.** A reversal and a center of constant rate are one shape at two speeds (R295, [S039](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/solutions/S039-from-gravity-to-the-wait.svg)). A center of constant rate can be smooth on the light cone at one power only (R297), and the field of a solution is smooth at every power. So the slowing is fixed by smoothness, in linear theory. [CORE_FORMULAS.md](CORE_FORMULAS.md) has the fourteen formulas that carry this story.

## Gravity, mass and growth

All computed, [STORY_GRAVITY.md](STORY_GRAVITY.md):

- Over a period the mean strength of gravity against that of a rest is the mean of g², 0.39 in solution 1 and 0.88 in
  solution 6 at D = 4 (R083, *derived*). From solution 2 on it is the period in other units.
- The mass that is lost leaves through the light cone. At D = 4 it is 96.8 % per period in solution 1 and more than
  99.95 % in solutions 2 to 6. It goes in bursts just before the field reverses.
- The period places all growth rates but the fastest, from D = 4 to 6 within 2.1 % (R284). Each further solution adds
  two growing modes and one turn of the wave. The two are one count (R035, R098).

## Close to three dimensions

Solution 3, D = 3.2 to 3.0017 ([cone_number.csv](../solver/newmath/cone_number.csv), stored states):

| D | period | largest miss of two exact reversals | dent, then spike on the light cone | spike at | light of the center's burst arrives at |
|---|---|---|---|---|---|
| 3.2 | 14.62 | 0.006 | none | | |
| 3.05 | 14.96 | 0.012 | none | | |
| 3.01 | 14.62 | 0.020 | 0.887, 0.895 | 0.763 | 0.747 |
| 3.004 | 14.38 | 0.049 | 0.841, 0.893 | 0.796 | 0.790 |
| 3.0017 | 14.20 | 0.103 | 0.805, 0.920 | 0.815 | 0.813 |

Places are parts of the time from one reversal to the next.

- **The reversals follow the exact one almost down to D = 3, and the rests shrink** below D ≈ 3.1 ([F033](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F033-wait-gets-a-dent.svg), R274). So the
  period of solution 3 is largest at D = 3.067, where the two balance. In solution 2 both shrink.
- **The dent comes with light from the center** ([F035](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F035-dent-is-light-from-center.svg), R275). There the field has a second burst late in the rest: 10.9,
  14.9 and 20.2 times the rate of a rest. The clock at the center makes it: the rate there is the wave times the clock, and the clock climbs again while the wave does not grow (R281, [F043](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F043-clock-makes-the-second-burst.svg)). Light from the light cone never gets there (R283). Only solutions 2 and 3 have a second burst.
- **Solution 2 has the second burst too, and there it makes the field reverse three times** ([F036](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F036-burst-makes-three-flips.svg)). Its light arrives
  during a reversal, where the cone feels a push most. The spike follows the light by 0.006 of half a period at D =
  3.002 and by 0.002 at 3.00009. From D = 3.0006 down the rate on the cone then has three zeros in half a period in
  place of one. The burst grows from 5.9 at D = 3.005 to 12.4 at 3.00009, about half as fast, as a power of D − 3, as in
  solution 3.

## Infinite dimension

- A solution sits where a near part, from the center, and a far part cancel (R265). Read at states that are no
  solutions, the two parts alone place solutions 6 to 33 within 0.01 of a step to the next one.
  [NEAR_PART.md](NEAR_PART.md).
- The far part is a known factor times a sum of resonances, two orders *derived* (R262). The near part is measured and
  has no formula (R263). A small third part is not excluded.
- The periods reach finite D by a series in 1/(D − 2), one linear problem per order, nothing fitted. It reaches D = 4 for solution 1, 4.33 for solution 2 and 5.5 to 9.3 for solutions 3 to 7 ([P013](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/periods/P013-period-derived-from-infinite-d.svg), R002).

## Which solution a collapse reaches

- Started next to solution 2 or 3 and tuned in strength alone, a collapse goes over to solution 1 ([K016](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/collapse/K016-from-solution-two-to-choptuik.svg), R173, R261).
- To stay near solution 2 it needs three tuned numbers, as many as solution 2 has growing modes (R264).

## Ideas that failed

| Idea | What speaks against it |
|---|---|
| p = √2 k at D = 4 | the dimensions beside it (R273) |
| the poles at complex time set the length of a rest | their distance hardly changes, and in the wrong direction (R271) |
| turns of light around a ring count the solutions | the steps are neither equal nor a simple fraction (R270) |
| the largest field at the center gives a second equation for the period | its slope has no limit in the data (R227) |
| one filter makes the square waves of all solutions | the shares differ from solution to solution (R079) |
| the reversal of solution 1 at high D is another member of Kol's family | the best member misses by 12 % at D = 10 and 27 % at D = 20 (R279) |
| the second burst at the center near D = 3 is light from the light cone | that light never reaches the center (R283) |
| the solutions are periodic orbits near a saddle-focus, as in Chua's circuit | the step fits near D = 4 only (R288) |
| a wall sets the length of a rest, as in a nuclear decay | it fits at D = 4 and misses by factors of 1.5 to 2.8 at D 3.5, 5, 6 and 7 (R286) |
| each rest adds growing modes | solutions 2 and 3 keep all their modes at D 12 to 16, where no rest is left ([STORY_GRAVITY.md](STORY_GRAVITY.md)) |
| the loss of mass drives the growth of an error | from D = 3 to 10 the one rises and the other falls (R285) |
| a pulse at the center during a rest shows what ends the rest | it moves the next reversal, but through the growing modes (R287, [REST_KICK.md](REST_KICK.md)) |
| the strength of the center's reversal sets the rest | at D = 4 the wave that decides seems to leave the center when it is steady; at D = 5 most of it leaves just after the reversal, so this is open there ([REST_LENGTH.md](REST_LENGTH.md)) |
| the dent near D = 3 is light of the center's own reversal | that arrives at 0.29, the dent is at 0.74 to 0.82 |

## Open

1. The course of the field at the center during a rest, from D alone. With it the periods would follow to better than a
   few percent.
2. The terms of second order in the loop, close to the center.
3. Whether the limit of high solutions is exactly Kol's solution with one reversal.
4. Why the clock at the center climbs again near D = 3. Solution 4 should show it from D = 3.12 to 3.15 down.
5. What the reversal of solution 1 is above D ≈ 5, where it turns back far below the crossing of two exact ones.
6. Where the rests of the higher solutions end: at D 15 to 39 for solutions 3 to 10 ([F039](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/flips/F039-where-each-wait-ends.svg)), and not at one value of k/(D − 2).
7. A formula for the near part at D = ∞.
8. Solutions 3 to 6 at D = 4 on a grid that reaches past the light cone.

[STORY_REVIEW.md](STORY_REVIEW.md) goes through this story claim by claim. It counts 12 independent computed facts
behind it.
