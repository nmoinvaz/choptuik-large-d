# RT_LOW_END: Δ of the first solution down to D 3.0000056

**Answer.** From its smallest value, 1.917 near D 3.00115, Δ rises as D falls, to 2.9658 at D 3.0000055852696, the last
point solved (numerical evidence: M 192 at 28 points, M 256 at 16). At a fixed D the change from M 192 to M 256 is at
most 1.3×10⁻¹² (section 2.1). Q has a minimum near Δ 2.64 and rises
after it, so this gives no sign of a turn up to Δ 2.688, and g, the inverse of Δ's slope in ε, keeps its sign down to
the last point. The rise is steepest near Δ 2.726, where g is smallest, and less steep after it: between D 3.00000625
and 3.00000559 Δ goes from 2.36 to 2.97. At the last point M 192's constraint passes near zero, so there it falls only
25 times to M 256, which misses the mark of 100 set beforehand. At Δ 2.915, away from that zero, it falls 1850 times
(section 2).

**Not claimed.** Nothing at D = 3, and nothing below D 3.0000055852696: whether Δ has a limit at D = 3, grows without
bound or turns back is open. The points are iterates of Newton's method with |F| near 10⁻²³ or below, not enclosures,
and one program gave all of them.

Issue #1328. Code: [`solver/rt/rt_low_end.py`](../solver/rt/rt_low_end.py), `rt_turn.py`, `rt_rest.py`, `rt_sizes.py`
and `rt_constraint_sign.py` beside it, and `rtshoot` ([RT_FORMULATION.md](RT_FORMULATION.md)). Data:
`solver/rt/rt_low_end.csv` (the solved points), `rt_turn.csv`, `rt_rest.csv` and `rt_sizes.csv` (tables of those
scripts). The points above are in [LOW_D_LIMIT.md](LOW_D_LIMIT.md).

Here ε = √(D − 3), W = ε ω₁, M is the number of points in t, g = −dε/dΔ and Q = −g/(dg/dΔ). 1/g is the size of Δ's slope
in ε, so Δ rises fastest per unit of ε where g is smallest.

![Δ of the first solution at every D, from 3 to 4, and stretched toward 3](../solver/rt/rt_low_end.svg)

(`python3 solver/rt/rt_low_end.py --plot`)

| D | Δ | 10⁵ g | M | constraint | M 128 − this row in ε | in Δ |
|---|---|---|---|---|---|---|
| 3.00000720522893418705468601219687 | 2.26543788791835 |  | 192 | 3.4×10⁻⁴ | −4.5×10⁻¹³ | 3.5×10⁻¹¹ |
| 3.00000698151545114357237444722103 | 2.27984638582349 |  | 192 | 3.5×10⁻⁴ | −9.9×10⁻¹³ | 1.2×10⁻¹⁰ |
| 3.00000688671824412493709796448731 | 2.28681539162783 |  | 192 | 2.9×10⁻⁴ | −1.1×10⁻¹² | 1.7×10⁻¹⁰ |
| 3.00000674573700010228094470221549 | 2.29837732544012 |  | 192 | 1.0×10⁻⁴ | −1.2×10⁻¹² | 2.6×10⁻¹⁰ |
| 3.00000662164499987127896929450799 | 2.31000811351209 |  | 192 | 1.8×10⁻⁴ | −1.2×10⁻¹² | 3.1×10⁻¹⁰ |
| 3.00000654979000014321854905574583 | 2.31750791818779 |  | 192 | 4.0×10⁻⁴ | −1.4×10⁻¹² | 3.1×10⁻¹⁰ |
| 3.00000642752199997431716838036664 | 2.33187611140530 |  | 192 | 8.5×10⁻⁴ | −1.4×10⁻¹² | 2.3×10⁻¹⁰ |
| 3.00000625119304578801397119833861 | 2.35741367800870 |  | 192 | 1.5×10⁻³ | 1.4×10⁻¹² | −4.7×10⁻¹¹ |
| 3.00000604848299545072105680197079 | 2.39841951585352 |  | 192 | 1.7×10⁻³ | 2.0×10⁻¹² | 4.9×10⁻¹⁴ |
| 3.00000591790912148631088493104316 | 2.43775588323390 | 55.8596611 | 192 | 8.0×10⁻⁴ | 6.3×10⁻¹² | −5.4×10⁻¹⁰ |
| 3.0000058229263446247185274064455 | 2.48073026585962 | 36.5711808 | 192 | 5.0×10⁻⁴ | 5.1×10⁻¹¹ | −5.5×10⁻¹⁰ |
| 3.00000575377004250123716534977899 | 2.53124989441482 | 21.4293188 | 192 | 1.7×10⁻³ | 2.6×10⁻¹¹ | 2.3×10⁻⁹ |
| 3.00000572889228471974429504677853 | 2.55958972345129 | 15.4618209 | 192 | 2.0×10⁻³ | 2.6×10⁻¹¹ | −1.1×10⁻⁹ |
| 3.00000571111536524381661220384351 | 2.58804828630714 | 10.8683445 | 192 | 2.2×10⁻³ | 9.5×10⁻¹¹ | −9.2×10⁻⁹ |
| 3.0000057043541149611414133419927 | 2.60231404922844 | 9.0162664 | 192 | 2.2×10⁻³ | 1.5×10⁻¹⁰ | −1.3×10⁻⁸ |
| 3.0000056987573967765573177184713 | 2.61660367825479 | 7.4293513 | 192 | 2.2×10⁻³ | 1.9×10⁻¹⁰ | −1.7×10⁻⁸ |
| 3.0000056941533049449140567457134 | 2.63091686307653 | 6.0877554 | 192 | 2.1×10⁻³ | 2.2×10⁻¹⁰ | −1.8×10⁻⁸ |
| 3.00000568729565612850138142982621 | 2.65961275947162 | 4.0727732 | 192 | 1.7×10⁻³ | 2.1×10⁻¹⁰ | −1.6×10⁻⁸ |
| 3.00000568475410840920375680777104 | 2.67399494289793 | 3.3703696 | 192 | 1.5×10⁻³ | 1.8×10⁻¹⁰ | −1.2×10⁻⁸ |
| 3.00000568262673337462499150233898 | 2.68839962118203 | 2.8547280 | 192 | 1.1×10⁻³ | 1.4×10⁻¹⁰ | −7.6×10⁻⁹ |
| 3.00000568262673337456808431026113 | 2.68839962118203 | 2.8547280 | 256 | 9.3×10⁻⁷ | 1.4×10⁻¹⁰ | −7.6×10⁻⁹ |
| 3.00000568078996228503964365992486 | 2.70282656245714 | 2.5150902 | 192 | 6.6×10⁻⁴ | 9.4×10⁻¹¹ | −3.4×10⁻⁹ |
| 3.00000567912674439547633810631218 | 2.71727554446404 | 2.3418562 | 192 | 1.1×10⁻⁴ | 5.7×10⁻¹¹ | 2.3×10⁻¹⁰ |
| 3.00000567752582551483960741799912 | 2.73174635304588 | 2.3264373 | 192 | 5.6×10⁻⁴ | 3.1×10⁻¹¹ | 2.7×10⁻⁹ |
| 3.00000567409120892828449308142761 | 2.76075262589140 | 2.7390076 | 192 | 2.2×10⁻³ | 6.6×10⁻¹² | 3.8×10⁻⁹ |
| 3.00000566969045347508087643241488 | 2.78984378200537 | 3.6999514 | 192 | 4.0×10⁻³ | 1.1×10⁻¹³ | 5.5×10⁻¹⁰ |
| 3.00000565510224293101175227953024 | 2.84827460220537 | 7.1021817 | 192 | 7.0×10⁻³ | 3.2×10⁻¹¹ | −8.6×10⁻⁹ |
| 3.00000562341397986682386306340019 | 2.91538133192500 | 13.1353470 | 192 | 5.2×10⁻³ | 2.0×10⁻¹⁰ | 8.0×10⁻⁹ |
| 3.00000562341397986632534954461278 | 2.91538133192500 | 13.1353470 | 256 | 2.8×10⁻⁶ | 2.0×10⁻¹⁰ | 8.0×10⁻⁹ |
| 3.00000558526961528507160750563998 | 2.96581752723542 | 18.9896650 | 192 | 1.7×10⁻⁴ | 2.1×10⁻¹⁰ | 3.5×10⁻⁸ |
| 3.00000558526961528506864093659292 | 2.96581752723542 | 18.9896650 | 256 | 6.7×10⁻⁶ | 2.1×10⁻¹⁰ | 3.5×10⁻⁸ |

The constraint is in ω₁'s units. The last two columns are M 128 minus this row at one μ, with M 128's curve through its
9 nearest points. `solver/rt/data/rt_values.csv` has the rows whose constraint is at most 10⁻³, and there above 10⁻⁴
counts as preliminary.

## 1. What M decides

`rtshoot` exits 1 and prints "a false root" where the constraint, which it does not impose, is above 10⁻³ or 1000 times
the top quarter of the harmonics. Below ε 0.0027 every state trips this bar at M 128 and 192, and at M 256 every
state below 0.00265. The cause is the
unit: the constraint is measured in ω₁'s units and ω₁ grows as 1/ε, while the share of the top harmonics has no unit.
The ratio of the two therefore grows along the walk at M 128, away from the constraint's zeros, from 2×10³ at ε 0.0130
to 1.2×10⁵ at 0.00239. It is 2×10³ to 1.5×10⁵ at M 192 and 2×10² to 5×10⁴ at the 16 points at M 256. The bar stays,
since it finds the false root of the second solution, whose constraint does not fall as M grows. What decides here is
the fall: a state counts as solved if from M 128 to M 192 the constraint falls at least 100 times, Newton ends at its
floor and Δ keeps its value.

A fall says little where M 128's constraint goes through zero, which it does near ε 0.00245 and again near Δ 2.79 (it
changes sign, and so does the difference of the two resolutions). There M 192's own constraint is the number to read.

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
| 0.0023820351 | 2.760753 | 0.273901 | −0.1154 | 0.013 | 16.569 |
| 0.0023811112 | 2.789844 | 0.369995 | −0.0858 | 8.1×10⁻³ | 1.018 |
| 0.0023780459 | 2.848275 | 0.710218 | −0.0920 | 7.7×10⁻³ | −0.106 |
| 0.0023713739 | 2.915381 | 1.313535 | −0.1234 | 5.5×10⁻³ | −0.469 |
| 0.0023633175 | 2.965818 | 1.898967 | −0.1535 | 0.018 | −0.595 |

Q falls from its peak of 0.1049 at Δ 2.40 to 0.0709 near Δ 2.64, by interpolation of g between the solved points. Its
slope never went below −0.21, far from the −1 of a turn.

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

**Past the marks: g has a smallest value too,** 2.314×10⁻⁵ near Δ 2.726, at M 128 and at M 192. Q goes through infinity
there and is negative after it, so it says nothing more about a turn, and g itself is what to read. The forecast for M
192 past it, written at 08:38 UTC before either solve had ended, was M 128's g less a difference that goes through zero
there:

| Δ | 10⁵ g, forecast | solved, M 192 | M 128 − M 192 in g at one μ |
|---|---|---|---|
| 2.761 | 2.7390 ± 0.0003 | 2.739008 | 4×10⁻¹⁰ |
| 2.790 | 3.7000 ± 0.0003 | 3.699951 | 1×10⁻¹⁰ |

The rise was to count if g(2.790) − g(2.7317) at M 192 is positive and more than 10 times that difference. It is
1.37×10⁻⁵, 9500 times the largest of the three, 1.4×10⁻⁹ at 2.7317. So the rise of g is confirmed.

**The last point**, at the μ of M 128's Δ 2.9658, at M 192 and M 256. Forecast, written at 08:45 UTC before either solve
had ended. M 192: Δ 2.96582, 10⁵ g = 18.990 ± 0.002, constraint 10⁻³ to 5×10⁻³, top quarter 5×10⁻⁸ to 10⁻⁷. M 256:
constraint 10⁻⁶ to 5×10⁻⁶, and it moves Δ by at most 10⁻¹⁴ and g by at most 10⁻¹³. The marks are those of 2.688: the
constraint at least 100 times below M 192's, and g within a tenth of its change from the solved point before.

| Δ 2.9658, one μ | M 192 | M 256 | marks and forecast |
|---|---|---|---|
| Δ | 2.96581752723542244 | 2.96581752723542255 | moves by 1.1×10⁻¹⁶: forecast holds |
| 10⁵ g | 18.98966501887 | 18.98966501892 | moves by 5×10⁻¹⁶, its change from 2.915 is 5.9×10⁻⁵: **passes** |
| constraint | 1.7×10⁻⁴ | 6.7×10⁻⁶ | falls 25 times, not 100: **fails**. Both forecasts miss |
| top quarter | 4.4×10⁻⁸ | 1.4×10⁻¹⁰ | below the forecast at M 192 |

So this point does not pass as set. Two solves at M 192 from different starts, on two machines, agree in all 27 digits
printed. The reason for the miss was looked up afterwards: read with its sign by the equations of `rt_shoot_check.py`,
which are not the solver's, M 192's constraint goes from +5.2×10⁻³ at Δ 2.915 to −1.7×10⁻⁴ here with the same shape in t
and ξ (cosine −0.997). It went through zero before between 2.717 and 2.732. Near such a zero a ratio of two constraints
says little, as at M 128's zeros (section 1). `rt_constraint_sign.py` gives the table, `rt_constraint_sign.csv`. It
exits 1 when a size is off by more than 5% from `rtshoot`'s, as with `--mutate=o1`.

**The mark tested away from the zero**, at Δ 2.915, where M 192's constraint is 5.2×10⁻³. Forecast, written at 09:29 UTC
before the M 256 solve started: the constraint 10⁻⁶ to 10⁻⁵, 500 to 5000 times below M 192's. If the zero is the reason
for the miss at 2.966, it falls at least 100 times here, to 5.2×10⁻⁵ or less. The changes follow the square of the
constraint, which gives ε at both M 256 points so far (1.4×10⁻¹⁷ against 1.2×10⁻¹⁷ solved, 4×10⁻¹⁹ against 7×10⁻¹⁹): M
192 − M 256 is 4×10⁻¹⁶ in ε, 1.5×10⁻¹⁴ in Δ and 4×10⁻¹⁵ in g, each within a factor of 3. How it is read, fixed now:

- At least 100 times, and g within a tenth of its change to its neighbors: the end of the walk is quoted at Δ 2.9658,
  with the sentence that M 192's constraint passes near zero there. The missed mark stays a miss.
- Under 100 times: the last point quoted as solved is Δ 2.6884, the last one with an M 256 partner that passed. At 2.915
  and 2.966 Δ and g then agree on two grids and the constraint is not shown to converge.

The first case holds:

| Δ 2.915, one μ | M 192 | M 256 | M 192 − M 256 | forecast |
|---|---|---|---|---|
| constraint | 5.2×10⁻³ | 2.8×10⁻⁶ | falls 1850 times: **passes** | 10⁻⁶ to 10⁻⁵, 500 to 5000 times |
| 10⁵ g | 13.13534695082 | 13.13534695042 | 4.0×10⁻¹⁵ in g: **passes** | 4×10⁻¹⁵ |
| ε | 0.00237137386 | same | 1.05×10⁻¹⁶ | 4×10⁻¹⁶, misses by a factor 3.8 |
| Δ | 2.915381331924997 | 2.915381331924999 | −2.1×10⁻¹⁵ | 1.5×10⁻¹⁴, misses by a factor 7 and in sign |
| top quarter | 4.4×10⁻⁸ | 1.4×10⁻¹⁰ | falls 300 times | none |

g's change to its neighbors is 6.0×10⁻⁵ and 5.9×10⁻⁵. So the end of the walk is quoted at Δ 2.9658. The miss there stays
a miss. The two ratios:

| Δ | constraint with its sign, M 192 | cosine with the row before | constraint, M 256 | ratio |
|---|---|---|---|---|
| 2.848 | +7.0×10⁻³ | 0.995 | | |
| 2.915 | +5.2×10⁻³ | 0.994 | 2.8×10⁻⁶ | 1850 |
| 2.966 | −1.7×10⁻⁴ | −0.997 | 6.7×10⁻⁶ | 25 |

**The slope at a turn.** With D fixed, J = F_z is singular at a turn, and a refinement of dΔ/dε on its factors diverges
near one: it did from Δ 2.467 to 2.518. With ε in μ's place among the unknowns the system is regular there. `rtshoot`
forms the tangent in μ and prints dε/dΔ, which goes through 0 at a turn. The walk goes in μ for the same reason
(`--var=mu`, `newton --fix=mu`). The sign of det J at fixed D is then the sign of dε/dμ and is no test of its own.

### 2.1 Every stored D below 3.0101 on two grids

`solver/rt/data/rt_values.csv` keeps in `grid_change` how far Δ at a fixed D moves from the next smaller M to the row's
own. It estimates the error of the smaller M, so it is a cautious error for the larger one (*numerical evidence*, not a
bound). `rt_values.py check` computes the column again from the rows, and `--mutate=grid` exits 1.

| D | largest M | largest change of Δ |
|---|---|---|
| 3.0000056 to 3.00001 | 256 | 1.3×10⁻¹² |
| 3.00001 to 3.0002 | 192 | 8.3×10⁻¹⁶ |
| 3.0002 to 3.001 | 192 | 5.4×10⁻²² |
| 3.001 to 3.0048 | 128 or 192 | 3.7×10⁻²⁰ |
| 3.0048 to 3.0101 | 128 | 2.2×10⁻²⁴ |

Fifteen of the 16 points at M 256 have a partner at M 192 and the same μ. The constraint falls 160 to 6500 times
between them, except at Δ 2.7173 (42 times) and 2.9658 (25 times), where M 192's own constraint passes near zero.

## 3. Forecasts that missed

The first three laws were written down at Δ 2.531, scored at Δ 2.60:

| law | 10⁴ g | Q | |
|---|---|---|---|
| solved, moved from 2.6023 to 2.60 by its own slope | 0.930 | 0.0754 | |
| a turn at 2.65 | 0.83 to 0.88 | 0.051 to 0.058 | misses |
| an exponential, Q as at 2.531 | 0.997 | 0.0898 | misses |
| Q falls on at 0.199 | 0.934 | 0.0761 | fits |

The other misses:

- From the points down to Δ 2.411: a turn at ε 0.002385 to 0.002403, Δ 2.54 to 2.74. The branch passes both without one.
- Q falling on at 0.20, which fits at 2.60, gives 10⁴ g 0.244 at Δ 2.688. Solved: 0.285.
- The constraint at the last point: 1.7×10⁻⁴ at M 192 against 10⁻³ to 5×10⁻³, and 6.7×10⁻⁶ at M 256 against at most
  5×10⁻⁶.
- The change from M 192 to M 256 at Δ 2.915, by the square of the constraint: ε 3.8 times too large, Δ 7 times and of
  the wrong sign. That of g holds.
- The change from M 192 to M 256 at Δ 2.688: too large by 10³ to 10⁴ (section 2), and the top quarter too low by a
  factor 2.


## 4. Three tests that say no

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

## 5. The start of a solve at M 192

M 192 minus M 128 is, to a cosine of 0.993 or more between neighboring points, the signed constraint of the M 128 state
times one slowly turning vector. A padded M 128 state is off by that whole difference, and from Δ 2.40 on Newton halved
its step from there, one Jacobian each time. Carrying the vector on from two or three solved points, scaled by the
constraint, starts the solve about 100 times nearer, and one Jacobian is then enough at most points.
