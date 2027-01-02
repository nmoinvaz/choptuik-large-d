# The second burst at the center near D = 3 (#1326)

![Six panels: the wave through the center, the center's field over half a period, the height against D - 3, what builds the wave behind the burst, the pause against D, and two states side by side](../solver/newmath/second_burst.svg)

**Verdict.** All results here are computed from stored states, with no new solve.

1. Only solutions 2 and 3 have a second burst at the center. Solution 1 (154 states, D 3.0000057 to 3.5) and solution 4
   (10 states, D 3.15 to 3.5) have none.
2. Its height grows as (D − 3)^−0.19 in solution 2 and (D − 3)^−0.36 in solution 3. There is no common power.
3. It is not an echo from the cone. Light from the cone never reaches the center, the delay is not fixed, and the
   incoming wave behind the burst has the burst's sign only out to about half the way to the cone.
4. Height times width is not fixed.
5. The burst is made by the clock at the center, not by a stronger wave
   ([why only 2 and 3](#why-only-solutions-2-and-3)).
6. Solution 4 should burst too, starting between D ≈ 3.12 and 3.15. Its lowest stored state is 3.15. This is a
   forecast.

Gravity builds the wave that arrives, the larger part of it by turning the outgoing wave back. So that wave is in part a
reflection, off the gravity inside ξ ≲ 0.5 and not off the cone. That says what the wave is made of. It does not say why
there is a burst: solution 1 carries nearly the same wave and has none.

## The measure

At the center f = √2 dφ/dln T, with T the proper time left, against τ = −ln T. The stored states are read as they are,
with no new solve. The reversal is the zero of f with the largest |f| beside it, and has one spike on each side. The
second burst is the largest other maximum of |f| above 1.2 times b, the median of |f| over half a period. Its width is
twice the distance, on its later side, to where |f| falls to (height + b)/2. Its area is the change of φ over that
width. [second_burst.py](../solver/newmath/second_burst.py) has the commands and the raw folders.

| sol | D | spike after reversal | second burst | width in τ | area | delay μt | 2m/r^(D−3) in core |
|---|---|---|---|---|---|---|---|
| 2 | 3.01 | 48.7 | 5.23 | 0.466 | 1.64 | 0.545 | 0.99278 |
| 2 | 3.002 | 82.8 | 6.93 | 0.267 | 1.22 | 0.572 | 0.99842 |
| 2 | 3.0001 | 639 | 12.12 | 0.131 | 1.02 | 0.615 | 0.99994 |
| 2 | 3.0000437 | 1969 | 14.22 | 0.109 | 0.99 | 0.628 | 0.999972 |
| 3 | 3.01 | 51.6 | 10.87 | 0.197 | 1.36 | 0.447 | 0.99275 |
| 3 | 3.004 | 64.4 | 14.86 | 0.107 | 1.01 | 0.477 | 0.99811 |
| 3 | 3.0017 | 101.2 | 20.20 | 0.069 | 0.88 | 0.506 | 0.99859 |

The delay is μt from the reversal to the burst, t the time of the conformally flat coordinates
([RT_FORMULATION.md](RT_FORMULATION.md)). The core value is the largest over ξ ≤ 0.5. In every state it lies between
the static solution's 1/(D − 2) and 1.

A second burst is first seen at D 3.02 in solution 2 and 3.067 in solution 3, and in every stored state below. These
onsets move with the threshold of 1.2 b.

## The height

Fits over D ≤ 3.01, 59 states of solution 2 and 10 of solution 3. The bar: a power fitted without the two lowest D
forecasts them within 5 %.

| | solution 2 | solution 3 |
|---|---|---|
| D, lowest to highest | 3.0000437 to 3.01 | 3.0017 to 3.01 |
| q in (D − 3)^−q, all states | 0.186 | 0.359 |
| q without the two lowest | 0.186 | 0.360 |
| local q, low end and high end | 0.194, 0.184 | 0.318, 0.311 |
| miss of the two lowest | 0.45 % | 0.53 % |
| control: D shuffled | 32 % | 25 % |
| control: the other solution's law | 434 % | 65 % |

Solution 2's power holds over 2.3 decades of D − 3. Solution 3 passes the bar on under one decade: its q over all
states (0.36) is above both end values, so the local power is not settled. The spike after the reversal is not one power
in solutions 2 and 3: its local q goes from 1.41 to 0.41 and from 0.69 to 0.21.

Between two resolutions the height differs by at most 4.4×10⁻⁷ of itself (16 states). That is an estimate of the
discretization error, not a bound. On the planted case the measure is right to 2.8×10⁻⁵.

## Is it a reflection?

**From the cone: no.** In these coordinates the null lines are ln(1 ± ξ) − μt = const, so the cone ξ = 1 is itself an
incoming null line. Its light never reaches the center. There is no trip to the cone and back to compare with: the trip
out takes μt = ln 2 = 0.693, and the trip back never ends.

**At a fixed time: no.**

| | solution 2 | solution 3 |
|---|---|---|
| delay μt after the reversal, D ≤ 3.01 | 0.545 to 0.628 | 0.447 to 0.506 |
| change of the delay from D 3.01 to the lowest D | 15 % | 13 % |
| spread of the lead in τ before the next reversal, D ≤ 3.005 | 17 % | 2.5 % |

A mirror at a fixed ξ = x would need the delay ln((1 + x)/(1 − x)) to be the same. It gives x from 0.22 to 0.30, a
spread of 38 % over the two solutions. Solution 3's lead before the next reversal is steady, solution 2's is not.

**From further out: no.** Follow the incoming wave (s₄ + d₄)/2 back along the null line that reaches the center at a
spike. The table gives how far out it keeps the sign it has at the center (D ≤ 3.01).

| ray that arrives at | solution 2 | solution 3 |
|---|---|---|
| the spike before the reversal | ξ = 0.88 | ξ = 0.88 to 0.89 |
| the spike after the reversal | 0.14 to 0.18 | 0.13 to 0.17 |
| the second burst | 0.52 to 0.53 | 0.38 to 0.41 |

Beyond about half way to the cone the wave behind the second burst has the other sign. Between two resolutions these
places move by at most 0.02. They are read linearly between nodes 0.1 to 0.15 apart. A cubic with the exact slopes puts
the second burst's at 0.50 to 0.505 and 0.38 to 0.39.

**Outward.** In the figure the burst leaves the center as a level band, which is a wave that nothing disturbs. It
reaches the cone, where [STORY.md](STORY.md) has it make the dent (R275).

## What builds the wave

Write a = (s₄ + d₄)/2 for the incoming wave, ā = (s₄ − d₄)/2 for the outgoing one, c = (s₂ + d₂)/2 and
c̄ = (s₂ − d₂)/2 for the two gravity fields, and n = D − 2. Integrated along the incoming line from ξ = b to the center,
the wave equation gives, exactly,

```math
a(0)=(1-b)\,a(b)+\int_0^b\frac{n\,(a+\bar a)}{2\xi}\,d\xi-\int_0^b\frac{n\,\bar a\,c}{2\mu}\,d\xi-\int_0^b\frac{n\,a\,\bar c}{2\mu}\,d\xi
```

The four terms are what is carried in, the spreading of the wave, gravity turning the outgoing wave back, and gravity
growing the incoming one. Take b at the sign change, so nothing is carried in. The shares of a(0), D ≤ 3.01:

| | solution 2 (59 states) | solution 3 (10 states) |
|---|---|---|
| gravity turns the outgoing wave back | 50 to 93 % | 54 to 85 % |
| gravity grows the incoming wave | 32 to 48 % | 49 to 57 % |
| spreading | −40 to +19 % | −41 to −3 % |

Counted from the last node (ξ = 0.90 to 0.945) instead, what is carried in from there is −11 to −3 % of a(0) in solution
2 and −4 to +1 % in solution 3. The turned-back part is then 106 to 137 % and 155 to 173 %.

So the spreading of the wave, which gives a wave in two space dimensions its wake, does not make the burst. Gravity
does. The turning back is not at one place either. Its largest density along the line is at ξ < 0.07 in 50 of the 59 and
8 of the 10, and at ξ = 0.34 to 0.47 in the rest. It is never within 0.1 of where the line crosses the reversal's
outgoing light (ξ = 0.22 to 0.30).

The two sides of the identity differ by at most 1.7 % of a(0) on these lines, from interpolating between nodes. Scaling
the spreading or the turned-back term by 1.1 breaks it (4.3 % and 18 %). The split belongs to these coordinates and
their frame. The spreading and growing terms act on a wave that is partly made on the way, so the shares are a
bookkeeping along one line and not separate causes.

## Why only solutions 2 and 3

At the center the rate splits exactly into two factors:

```math
\Bigl|\frac{d\phi}{d\ln T}\Bigr| \propto \text{wave}\times\text{clock},\qquad
\text{wave}=\frac{|a(0)|}{\mu},\qquad\text{clock}=\frac{\mu T}{N},
```

with N the lapse at the center, so that N = −dT/dt. In all 79 states with a burst, the clock gives 96 % or more of the
rise into the burst. The wave's logarithm rises by 0.04 at most, and mostly falls. The two factors are read in the
time t of this gauge. Another time would share the rate out differently, though the rate itself would not change.

**No term of the split is too small.** The split of the last section, taken at the same time in every solution: the line
that reaches the center at μt = 0.5 after the reversal, from ξ = 0.45. Values are in units of μ, positive with the sign
of the field after the reversal. The last three columns are means over ξ = 0.3 to 0.5.

| sol, D | burst | a(0) | carried | spreading | turned back | grown | outgoing \|ā\| | gravity \|c\| | 2m/r^(D−3) |
|---|---|---|---|---|---|---|---|---|---|
| 2, 3.002 | yes | 16.2 | 1.9 | 5.2 | 6.8 | 2.0 | 5.0 | 10.2 | 0.998 |
| 3, 3.0017 | yes | 19.8 | −2.9 | −5.8 | 19.4 | 9.2 | 10.4 | 8.9 | 0.998 |
| 2, 3.02 (onset) | yes | 12.4 | 1.6 | 4.6 | 3.4 | 2.7 | 5.1 | 8.3 | 0.975 |
| 3, 3.067 (onset) | yes | 10.2 | −1.5 | 1.4 | 2.0 | 8.4 | 9.6 | 8.1 | 0.912 |
| 1, 3.00175 | no | 19.0 | 2.6 | 4.0 | 8.4 | 3.8 | 3.3 | 12.5 | 0.998 |
| 1, 3.00022 | no | 20.8 | 2.9 | 8.2 | 8.0 | 1.3 | 3.6 | 14.4 | 1.000 |
| 1, 3.00001 | no | 19.7 | 3.9 | 23.9 | 0.9 | −9.0 | 5.5 | 15.9 | 1.000 |
| 4, 3.15 | no | 14.1 | −2.3 | 7.4 | −10.5 | 19.2 | 13.0 | 8.0 | 0.822 |
| 4, 3.3 | no | 13.1 | −2.1 | 4.1 | −8.3 | 19.2 | 11.7 | 6.8 | 0.695 |

No state of solution 1 is stored at D 3.0001. Solution 1 at D 3.00175 turns back more than solution 2 at 3.002, which
bursts: its outgoing wave is a third smaller, but its gravity is larger. Solution 4's outgoing wave is the largest of
all, and there the turned-back term works against the field. At the onsets the turned-back term is a half (solution 2)
and a tenth (solution 3) of its value near D = 3. Nothing switches on.

**No one number decides.** Five were tried, each a mean over ξ = 0.3 to 0.5 or a term of the split, with one threshold
chosen on solutions 2 and 3: 2m/r^(D−3) × |ā|, |ā|, |c|, 2m/r^(D−3), and the turned-back term. The bar was a balanced
hit rate of 95 % on those two, and 95 % of the states of solutions 1 and 4 on the side with no burst. None passes. At
μt = 0.5, |c| and 2m/r^(D−3) sort solutions 2, 3 and 4 well (99 % and 97 % on 2 and 3, all of 4) and put only 11 % and
9 % of solution 1 on the right side. Shuffled labels score 62 %.

**The pause.** Before a burst exists, the fall of the rate after the reversal already pauses: the slope of ln|rate|
has a maximum, still negative. A slope above zero there is the rate turning up, so it agrees with the bursts almost by
definition (no state of 284 differs). What the pause adds is that its slope runs smoothly through zero with D.

| solution | states with a pause | zero, read linearly | from D | onset seen |
|---|---|---|---|---|
| 1 | 12 of 154, far from zero | none | | none |
| 2 | 82 of 88 | 3.0235 | 3.025, 3.03 | 3.02 to 3.025 |
| 3 | 32 of 32 | 3.0626 | 3.08, 3.10 | 3.067 to 3.08 |
| 4 | 10 of 10 | 3.117 | 3.15, 3.175 | not reached |

The linear reading falls short. For solution 3 it lies at least 0.004 below the stored onset, and it drops to 3.047
from D 3.10 and 3.12 and to 3.019 from D 3.12 and 3.14. Solution 2 does the same farther out. Solution 4's states are
that far from its onset. So solution 4 should begin to burst between D = 3.12 and 3.15: above its reading of 3.117,
and below 3.15, where it has no burst. It is a forecast: no state below 3.15 is stored.

**Solution 1.** Up to μt ≈ 0.4, solution 1 at D 3.00175 looks like solution 2 at 3.002. Then solution 1 runs on into its
next reversal and solution 2 turns over. Solution 1's half period is μt = 0.71 to 1.07, the others' 1.49 to 1.74. The
pause comes at μt 0.49, 0.35 and 0.25 near the onsets of solutions 2, 3 and 4. Continued to solution 1 it would fall
later still, where solution 1 is already climbing into its next reversal. That last step is a guess from three points.

The split closes to 1.6 % on the rows of the table, except for solution 2 at 3.002 (2.1 %) and solution 1 at 3.00022
(2.3 %), over the bar of 2 %. The error comes from interpolating between the 8 stored nodes. Over all states it reaches
5.6 %.

## Height times width

It runs from 1.54 to 2.44 in solution 2 and from 1.39 to 2.14 in solution 3 (spreads of 58 % and 54 %). The area, the
change of φ, falls from 1.64 to 0.99 and from 1.36 to 0.88 as D → 3.

## What this says about R084

Solution 1's swing on the cone splits in two below D 3.20 ([REVERSAL_SWITCH.md](REVERSAL_SWITCH.md)). Its center has no
second burst at any stored state. So that split is not the light of a second burst at the center.

## Open

- Why the clock at the center climbs again after the reversal: what makes the lapse fall there.
- Why solution 1's half period is half the others'.
- Solution 4 below D 3.15, against the forecast of 3.12.
