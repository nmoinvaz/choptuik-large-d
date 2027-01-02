# The second burst at the center near D = 3 (#1326)

![The wave on a line through the center, the center's field over half a period, the height against D - 3, and what builds the wave behind the burst](../solver/newmath/second_burst.svg)

**Verdict** (*numerical evidence* throughout).

1. Only solutions 2 and 3 have a second burst at the center. Solution 1 (154 states, D 3.0000057 to 3.5) and solution 4
   (10 states, D 3.15 to 3.5) have none.
2. Its height grows as (D − 3)^−0.19 in solution 2 and (D − 3)^−0.36 in solution 3. There is no common power.
3. It is not an echo from the cone. Light from the cone never reaches the center, the delay is not fixed, and the
   incoming wave behind the burst has the burst's sign only out to about half the way to the cone.
4. Height times width is not fixed.

**Why:** gravity builds the wave behind the burst on its way in, the larger part of it by turning the outgoing wave
back. So in that part it is a reflection, but off the gravity inside ξ ≲ 0.5, not off the cone and not at one place. It
then goes out to the cone. What sets that outgoing wave and that gravity is still open.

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

## Height times width

It runs from 1.54 to 2.44 in solution 2 and from 1.39 to 2.14 in solution 3 (spreads of 58 % and 54 %). The area, the
change of φ, falls from 1.64 to 0.99 and from 1.36 to 0.88 as D → 3.

## What this says about R084

Solution 1's swing on the cone splits in two below D 3.20 ([REVERSAL_SWITCH.md](REVERSAL_SWITCH.md)). Its center has no
second burst at any stored state. So that split is not the light of a second burst at the center.

## Open

- Why the outgoing wave and the gravity it meets have these values at ξ ≲ 0.5.
- Why solutions 2 and 3 and not 1. No stored state of solution 4 below D 3.15 was read.
