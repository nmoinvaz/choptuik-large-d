# RT_LOW_END: how the walk toward D = 3 was checked at its low end

Issue #1328. Code: [`solver/rt/rt_low_end.py`](../solver/rt/rt_low_end.py), `rt_turn.py`, `rt_rest.py` and `rt_sizes.py`
beside it, and `rtshoot` ([RT_FORMULATION.md](RT_FORMULATION.md)). Data: `solver/rt/rt_low_end.csv` (the solved points),
`rt_turn.csv`, `rt_rest.csv` and `rt_sizes.csv` (tables of those scripts). Here ε = √(D − 3),
W = ε ω₁, M is the number of points in t, g = −dε/dΔ and Q = −g/(dg/dΔ). The first solution only.

## 1. What M decides

`rtshoot` exits 1 and prints "a false root" where the constraint, which it does not impose, is above 10⁻³ or 1000 times
the top quarter of the harmonics. Below ε 0.0027 every state trips this bar, at M 128 and at M 192. The cause is the
unit: the constraint is measured in ω₁'s units and ω₁ grows as 1/ε, while the share of the top harmonics has no unit.
The ratio of the two therefore grows along the walk at M 128, from 2×10³ at ε 0.0130 to 1.2×10⁵ at 0.00239, and is 5×10³
to 6×10⁴ at M 192. The bar stays, since it finds the false root of the second solution, whose constraint does not fall
as M grows. What decides here is the fall: a state counts as solved if from M 128 to M 192 the constraint falls at least
100 times, Newton ends at its floor and Δ keeps its value.

A fall says little where M 128's constraint goes through zero, which it does near ε 0.00245 (it changes sign, and so
does the difference of the two resolutions). There M 192's own constraint is the number to read.

| ε | Δ at M 192 | constraint, M 128 | M 192 | top quarter, M 192 | M 128 − M 192 in ε | in Δ |
|---|---|---|---|---|---|---|
| 0.0026842558 | 2.2654378879 | 0.23 | 3.4×10⁻⁴ | 1.4×10⁻⁸ | −4.5×10⁻¹³ | 3.5×10⁻¹¹ |
| 0.0026422558 | 2.2798463858 | 0.46 | 3.5×10⁻⁴ | 1.6×10⁻⁸ | −9.9×10⁻¹³ | 1.2×10⁻¹⁰ |
| 0.0026242558 | 2.2868153916 | 0.57 | 2.9×10⁻⁴ | 1.8×10⁻⁸ | −1.1×10⁻¹² | 1.7×10⁻¹⁰ |
| 0.0025972557 | 2.2983773254 | 0.73 | 1.0×10⁻⁴ | 1.9×10⁻⁸ | −1.2×10⁻¹² | 2.6×10⁻¹⁰ |
| 0.0025732557 | 2.3100081135 | 0.86 | 1.8×10⁻⁴ | 2.1×10⁻⁸ | −1.2×10⁻¹² | 3.1×10⁻¹⁰ |
| 0.0025592558 | 2.3175079182 | 0.91 | 4.0×10⁻⁴ | 2.2×10⁻⁸ | −1.4×10⁻¹² | 3.1×10⁻¹⁰ |
| 0.0025352558 | 2.3318761114 | 0.95 | 8.5×10⁻⁴ | 2.4×10⁻⁸ | −1.4×10⁻¹² | 2.3×10⁻¹⁰ |
| 0.0025002386 | 2.3574136780 | 0.81 | 1.5×10⁻³ | 2.7×10⁻⁸ | 1.4×10⁻¹² | −4.7×10⁻¹¹ |
| 0.0024593664 | 2.3984195159 | 0.21 | 1.7×10⁻³ | 3.1×10⁻⁸ | 2.0×10⁻¹² | 4.9×10⁻¹⁴ |
| 0.0024326753 | 2.4377558832 | 0.51 | 8.0×10⁻⁴ | 3.5×10⁻⁸ | 6.3×10⁻¹² | −5.4×10⁻¹⁰ |
| 0.0024130740 | 2.4807302659 | 1.4 | 5.0×10⁻⁴ | 3.8×10⁻⁸ | 5.1×10⁻¹¹ | −5.5×10⁻¹⁰ |
| 0.0023987017 | 2.5312498944 | 2.5 | 1.7×10⁻³ | 4.1×10⁻⁸ | 2.6×10⁻¹¹ | 2.3×10⁻⁹ |
| 0.0023935105 | 2.5595897235 | 3 | 2.0×10⁻³ | 4.2×10⁻⁸ | 2.6×10⁻¹¹ | −1.1×10⁻⁹ |
| 0.0023897940 | 2.5880482863 | 3.5 | 2.2×10⁻³ | 4.3×10⁻⁸ | 9.5×10⁻¹¹ | −9.2×10⁻⁹ |
| 0.0023883790 | 2.6023140492 | 3.6 | 2.2×10⁻³ | 4.3×10⁻⁸ | 1.5×10⁻¹⁰ | −1.3×10⁻⁸ |
| 0.0023872070 | 2.6166036783 | 3.8 | 2.2×10⁻³ | 4.4×10⁻⁸ | 1.9×10⁻¹⁰ | −1.7×10⁻⁸ |
| 0.0023862425 | 2.6309168631 | 3.8 | 2.1×10⁻³ | 4.4×10⁻⁸ | 2.2×10⁻¹⁰ | −1.8×10⁻⁸ |
| 0.0023848052 | 2.6596127595 | 3.8 | 1.7×10⁻³ | 4.5×10⁻⁸ | 2.1×10⁻¹⁰ | −1.6×10⁻⁸ |
| 0.0023842722 | 2.6739949429 | 3.6 | 1.5×10⁻³ | 4.6×10⁻⁸ | 1.8×10⁻¹⁰ | −1.2×10⁻⁸ |
| 0.0023838261 | 2.6883996212 | 3.4 | 1.1×10⁻³ | 4.6×10⁻⁸ | 1.4×10⁻¹⁰ | −7.6×10⁻⁹ |
| 0.0023834408 | 2.7028265625 | 3.1 | 6.6×10⁻⁴ | 4.6×10⁻⁸ | 9.4×10⁻¹¹ | −3.4×10⁻⁹ |
| 0.0023830918 | 2.7172755445 | 2.8 | 1.1×10⁻⁴ | 4.6×10⁻⁸ | 5.7×10⁻¹¹ | 2.3×10⁻¹⁰ |
| 0.0023827559 | 2.7317463530 | 2.4 | 5.6×10⁻⁴ | 4.6×10⁻⁸ | 3.1×10⁻¹¹ | 2.7×10⁻⁹ |
| 0.0023820351 | 2.7607526259 | 1.3 | 2.2×10⁻³ | 4.6×10⁻⁸ | 6.6×10⁻¹² | 3.8×10⁻⁹ |

The last two columns compare both resolutions at one μ, with M 128's curve through its 9 nearest points.

## 2. A turn, a floor or a blow-up

`python3 solver/rt/rt_low_end.py` differentiates ε(Δ) through the solved points, `--exact --M=192` uses only the slopes
that `rtshoot newton --slope=1` forms at M 192. No law is fitted. Q falls to 0 with slope −1 at a turn, stays constant
where ε has a floor that Δ → ∞ reaches exponentially, and grows where Δ blows up as a power. `--selftest` plants the
three and returns each, and an error of 10⁻⁷ in every fifth point shows in the spread (exit 0).

| ε | Δ | 10⁴ g | Q | spread of Q | dQ/dΔ |
|---|---|---|---|---|---|
| 0.0024326753 | 2.437756 | 5.585966 | 0.1035 | 1.6×10⁻³ |  |
| 0.0024130740 | 2.480730 | 3.657118 | 0.0989 | 7.4×10⁻⁴ | −0.108 |
| 0.0023987017 | 2.531250 | 2.142932 | 0.0898 | 4.5×10⁻⁴ | −0.179 |
| 0.0023935105 | 2.559590 | 1.546182 | 0.0838 | 1.9×10⁻⁴ | −0.213 |
| 0.0023897940 | 2.588048 | 1.086834 | 0.0777 | 5.5×10⁻⁵ | −0.212 |
| 0.0023883790 | 2.602314 | 0.901627 | 0.0750 | 8.0×10⁻⁵ | −0.193 |
| 0.0023872070 | 2.616604 | 0.742935 | 0.0728 | 1.3×10⁻⁴ | −0.156 |
| 0.0023862425 | 2.630917 | 0.608776 | 0.0713 | 3.9×10⁻⁴ | −0.100 |
| 0.0023848052 | 2.659613 | 0.407277 | 0.0729 | 1.4×10⁻³ | 0.056 |
| 0.0023842722 | 2.673995 | 0.337037 | 0.0798 | 1.2×10⁻³ | 0.478 |
| 0.0023838261 | 2.688400 | 0.285473 | 0.0967 | 1.8×10⁻³ | 1.174 |
| 0.0023834408 | 2.702827 | 0.251509 | 0.1420 | 3.8×10⁻³ | 3.138 |
| 0.0023830918 | 2.717276 | 0.234186 | 0.3564 | 0.014 | 14.842 |
| 0.0023827559 | 2.731746 | 0.232644 | −0.5960 | 0.042 | −65.819 |
| 0.0023820351 | 2.760753 | 0.273901 | −0.1068 | 0.013 | 16.865 |

**Q has a minimum near Δ 2.64 and rises after it, so this gives no sign of a turn up to Δ 2.688** (numerical evidence, M
192, with one point at M 256). Q falls from its peak of 0.1049 at Δ 2.40 to 0.0709 near Δ 2.64, by interpolation of g
between the solved points. Its slope never went below −0.21, far from the −1 of a turn. This says nothing about what
happens at D = 3. Forecasts written down at Δ 2.531, scored at Δ 2.60:

| law | 10⁴ g | Q | |
|---|---|---|---|
| solved, moved from 2.6023 to 2.60 by its own slope | 0.930 | 0.0754 | |
| a turn at 2.65 | 0.83 to 0.88 | 0.051 to 0.058 | misses |
| an exponential, Q as at 2.531 | 0.997 | 0.0898 | misses |
| Q falls on at 0.199 | 0.934 | 0.0761 | fits |

An earlier forecast, from the points down to Δ 2.411, had a turn at ε 0.002385 to 0.002403 and Δ 2.54 to 2.74.

**Marks for what comes next**, written on 2026-12-25 at 07:49 UTC, before any solve at M 192 below Δ 2.6023 had ended.
The walk at M 128 goes on to Δ 2.688 and shows a minimum of Q near 2.64 and a rise after it. That counts only if at M
192, on three points in a row past the minimum (2.660, 2.674, 2.688), Q lies above its smallest value by more than its
own spread and rises each time, and if g differs from M 128's at equal μ by less than a tenth of its change between the
points. If M 192 only repeats M 128, Q is 0.0729, 0.0801 and 0.0958 there and 10⁴ g is 0.407, 0.337 and 0.286. A Q that
stays at 0.0749 gives 10⁴ g 0.420, 0.346 and 0.286, so g alone does not tell the two apart. A Q that falls on at 0.20
gives 0.393, 0.312 and 0.244. A turn needs Q at 0.070 or less on three points in a row.

The marks pass. Q's smallest value on a solved point is 0.0713 at Δ 2.631, and the rows after it, scored with the points
to 2.688 only, are:

| Δ | Q | above 0.0713 by | spread of Q | g, M 128 − M 192, over its change from the row before |
|---|---|---|---|---|
| 2.660 | 0.0729 | 0.0016 | 0.0014 | 9×10⁻⁵ |
| 2.674 | 0.0801 | 0.0088 | 0.0011 | 4×10⁻⁴ |
| 2.688 | 0.0958 | 0.0245 | 0.0032 | 6×10⁻⁴ |

The first is narrow. It does not carry the result, since the walk at M 128 agrees with g there and its spread is far
smaller.

**One point at M 256**, at Δ 2.688 and the same μ. Forecast, written at 08:08 UTC before the M 192 solve there had
ended: from M 128 to 192 the constraint fell 640 to 2800 times (away from its zero) and the top quarter about 700 times,
and the same fall again would give a constraint near 10⁻⁶ (4×10⁻⁷ to 3×10⁻⁶) and a top quarter near 7×10⁻¹¹. M 128 minus
M 192 was 2×10⁻¹⁰ in ε, 2×10⁻⁸ in Δ and 2×10⁻⁹ in g, so M 192 minus M 256 should be about 10⁻¹³, 10⁻¹¹ and 10⁻¹², and at
most ten times that. The point fails, and with it any claim about Q, if g moves by a tenth or more of its change from
2.674 to 2.688, or if the constraint falls less than 100 times.

It passes. Both Newton solves end at |F| near 10⁻²³ or below:

| at Δ 2.688, one μ | M 192 | M 256 | M 192 − M 256 | forecast |
|---|---|---|---|---|
| constraint | 1.1×10⁻³ | 9.3×10⁻⁷ | falls 1200 times | 4×10⁻⁷ to 3×10⁻⁶ |
| top quarter | 4.6×10⁻⁸ | 1.5×10⁻¹⁰ | falls 300 times | 7×10⁻¹¹ |
| ε | 0.00238382607 | same | 1.2×10⁻¹⁷ | 10⁻¹³ |
| Δ | 2.688399621182 | same | −4.7×10⁻¹⁶ | 10⁻¹¹ |
| 10⁵ g | 2.854727984 | same | 8×10⁻¹⁶ in g | 10⁻¹² |

The three differences are far below the forecast, so its rule, a fall like the constraint's, is wrong for them. They are
also no larger than what the solver leaves (two solves of one μ from different starts differed by 1.3×10⁻¹⁵ in Δ), so
they bound the error of M 192 and give no rate. `rtshoot` still exits 1 at M 256: 9.3×10⁻⁷ is under 10⁻³ but over 1000
times the top quarter.

**Past the marks.** g has a smallest value too, 2.314×10⁻⁵ near Δ 2.726, at M 128 and at M 192. Q goes through infinity
there and is negative after it, so it says nothing more about a turn, and g itself is what to read. At M 128 g rises
again after that.

Forecast for M 192 at Δ 2.761 and 2.790, written at 08:38 UTC before either solve had ended: 10⁵ g = 2.7390 and 3.7000,
each ± 0.0003, which is M 128's g less a difference that goes through zero there. The rise counts as confirmed if
g(2.790) − g(2.7317) at M 192 is positive and more than 10 times M 128 − M 192 in g at equal μ.

**The last point**, at the μ of M 128's Δ 2.9658, at M 192 and M 256. Forecast, written at 08:45 UTC before either solve
had ended. M 192: Δ 2.96582, 10⁵ g = 18.990 ± 0.002, constraint 10⁻³ to 5×10⁻³, top quarter 5×10⁻⁸ to 10⁻⁷. M 256:
constraint 10⁻⁶ to 5×10⁻⁶, and it moves Δ by at most 10⁻¹⁴ and g by at most 10⁻¹³. The marks are those of 2.688: the
constraint at least 100 times below M 192's, and g within a tenth of its change from the solved point before.

**The slope at a turn.** With D fixed, J = F_z is singular at a turn, and a refinement of dΔ/dε on its factors diverges
near one: it did from Δ 2.467 to 2.518. With ε in μ's place among the unknowns the system is regular there. `rtshoot`
forms the tangent in μ and prints dε/dΔ, which goes through 0 at a turn. The walk goes in μ for the same reason
(`--var=mu`, `newton --fix=mu`). The sign of det J at fixed D is then the sign of dε/dμ and is no test of its own.

## 3. Three tests that say no

Each has planted cases (`--selftest`, exit 0), and its numbers are below.

- **Arclength** (`rt_turn.py`): along a branch that turns at ε_f, (dε/ds)² is a line in ε that meets 0 at ε_f. Planted
  turns at 0.0027 return 0.002700 and 0.002701. On the solved points the zero slides down with the walk and never stands
  still.
- **Rest** (`rt_rest.py`): near a steady solution the cycle gains its period in a slow part, whose smallest speed goes
  to 0. Planted: the share of the gained period in the slow part is 1.07 and 1.00 for the two cycles that come to rest
  and 1.95 for the one that slows everywhere alike.
- **Sizes** (`rt_sizes.py`): a field that grows as (ε − ε₀)^−r returns ε₀ and r. Planted (0.0024, 0.5) returns 0.00240
  and 0.500, and (0, 0.27) returns 0.00000 and 0.270.

| ε | Δ | largest W | s₂ | d₂ | s₃ | d₃ | s₄ | d₄ | smallest speed | median |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.0050223 | 2.0914 | 7.16 | 5.62 | 8.34 | 10.77 | 8.34 | 8.44 | 10.92 | 75.5 | 122 |
| 0.0031223 | 2.1857 | 8.52 | 6.79 | 10.45 | 12.69 | 10.45 | 10.22 | 13.30 | 91.0 | 160 |
| 0.0026843 | 2.2654 | 9.24 | 7.43 | 11.30 | 13.49 | 11.31 | 10.97 | 14.26 | 100.6 | 180 |
| 0.0025002 | 2.3574 | 9.76 | 7.89 | 11.70 | 13.88 | 11.71 | 11.34 | 14.73 | 106.3 | 192 |
| 0.0024594 | 2.3984 | 9.93 | 8.04 | 11.78 | 13.97 | 11.79 | 11.42 | 14.83 | 104.5 | 195 |
| 0.0024131 | 2.4807 | 10.21 | 8.28 | 11.86 | 14.05 | 11.86 | 11.49 | 14.92 | 101.4 | 199 |
| 0.0023987 | 2.5312 | 10.35 | 8.40 | 11.86 | 14.07 | 11.87 | 11.51 | 14.94 | 99.7 | 200 |
| 0.0023898 | 2.5880 | 10.49 | 8.52 | 11.84 | 14.07 | 11.85 | 11.50 | 14.93 | 97.7 | 200 |
| 0.0023862 | 2.6309 | 10.59 | 8.60 | 11.81 | 14.05 | 11.82 | 11.48 | 14.91 | 96.3 | 199 |

Down to ε 0.0023862 (M 128) no resting place appears and no field runs away: from Δ 2.48 to 2.63 the largest values
change by 4% or less, and the smallest speed goes from 106 at Δ 2.36 to 96, while the median speed stays at 199. So the
period grows because the cycle's path gets longer.

## 4. The start of a solve at M 192

M 192 minus M 128 is, to a cosine of 0.993 or more between neighboring points, the signed constraint of the M 128 state
times one slowly turning vector. A padded M 128 state is off by that whole difference, and from Δ 2.40 on Newton halved
its step from there, one Jacobian each time. Carrying the vector on from two or three solved points, scaled by the
constraint, starts the solve about 100 times nearer, and one Jacobian is then enough at most points.
