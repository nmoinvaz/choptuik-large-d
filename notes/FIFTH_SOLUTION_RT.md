# The fifth echoing solution below D 6.25, in Reiterer and Trubowitz's form (#1326)

**Verdict.** Solution 5 has shooting-form values at eleven points from D 7.5 down to D 6, on 96 points down to D 6.125
and on 128 at D 6, where the echo is 10.465991947. Each has a second setting that starts from the point's own state, so
it does not catch what section 9 describes. D 5.75 to 4 are not reached. *Numerical evidence.*

**The D 6 value is in doubt.** Solves of D 6 from another start also say `SOLVED`, up to 8.3×10⁻⁵ away from it
(section 14). A walk below D 6 that kept each start's Δ gives no points.

## 1. From the log grid to the shooting form

The stored states of solution 5 (`hp/data/points_log_s5.csv`, D 6.25 and up) are on a grid in the logarithm of the
radius. `solver/rt/log_to_rt.py`, made for solution 4, maps one to a start for
`rtshoot newton`, which solves the equations of [RT_FORMULATION.md](RT_FORMULATION.md) with the constraint joined in
the weak directions.

| D | Δ, shooting form, 96 points | stored Δ | difference | error by the equations' rows | constraint |
|---|---|---|---|---|---|
| 7 | 8.278286184024 | 8.278286184495 | −4.7×10⁻¹⁰ | 1.1×10⁻⁹ | 2.8×10⁻¹¹ |
| 6.7947 | 8.647489141802 | 8.647489143377 | −1.6×10⁻⁹ | 2.0×10⁻¹⁰ | 2.4×10⁻¹⁰ |
| 6.6 | 9.031752038732 | 9.031752045880 | −7.1×10⁻⁹ | 3.5×10⁻¹⁰ | 1.5×10⁻¹¹ |
| 6.4205 | 9.418868089121 | 9.418868088903 | +2.2×10⁻¹⁰ | 2.3×10⁻¹⁰ | 1.2×10⁻⁹ |
| 6.25 | 9.818630875217 | 9.818630875883 | −6.7×10⁻¹⁰ | 1.4×10⁻¹⁰ | 1.4×10⁻¹⁰ |

At D 6.7947 and 6.4205, which are not rows of `points_log_s5.csv`, the stored Δ is the log grid's state's own.

On 96 points the noise levels must end at 10⁻²⁴ or finer. Stopped at 10⁻¹⁹, the equations do not determine Δ (error
10⁻⁶, the width of the prior), and agreement with the stored value would only show that the start was kept.

With the solver's default settings D 6.25, 6.4205 and 6.7947 did not solve: at noise 10⁻¹⁹ the steps stayed near
10⁻⁷, above that stage's goal of 10⁻⁹. They solve with `--curve=1e-14 --tol=1e-4`, which lets steps of 10⁻⁷ pass that
stage; D 7 and 6.6 solve with the defaults.

## 2. A solve can keep a wrong Δ

The weak directions are held by a prior around the start. At D 6.5, two solves started from a prediction that used
four neighbouring states, and one from a prediction that used five.

| start Δ | end Δ | goal of the steps | outcome | error by the equations' rows |
|---|---|---|---|---|
| 9.243304250 | 9.243304042 | 10⁻⁴ | SOLVED | 1.1×10⁻⁶ |
| 9.243304250 | 9.243302945 | 10⁻⁸ | NOT SOLVED | none printed |
| 9.243318532 | 9.243318020 | 10⁻⁶ | SOLVED | 5.8×10⁻⁸ |

A sixth-order polynomial in 1/D through the stored values from D 7.5 to 6.25 gives 9.2433179 (without D 7.5:
9.2433197). So the first two solves stayed about 1.4×10⁻⁵ from the solution. The first ended with the word SOLVED.

A point here counts only when the error by the equations' rows is below 3×10⁻⁷, which refuses that solve. The goals of
the steps are 10⁻⁶.

## 3. Which noise level determines Δ

The error by the equations' rows equals the prior's width, about 10⁻⁶, when the last noise level is too high. The
solve then returns its start's Δ, whatever it is. A second number of points checks nothing in that case.

| points | last noise level | error by the equations' rows |
|---|---|---|
| 64 (D 7, 6.7947, 6.6) | 10⁻¹⁹ | 1.3×10⁻⁶ to 1.4×10⁻⁶ |
| 128 (D 6.25) | 10⁻²² | 9.9×10⁻⁷ |

On 96 points the runs that count end at 10⁻²⁴ or 10⁻²⁶. D 6 on 128 points reaches its error at 10⁻²²
(section 10). At D 7.5 the error by the rows is 1.4×10⁻¹⁰ at both, and the step at 10⁻²⁶
on the factors in hand diverges.

## 4. A kick test of what the data determine

The solver's `--kick` moves a converged state along its weakest directions, by a chosen amount, and solves again.
The prior is then centred on the moved state, so a solve that only keeps its start cannot come back.

At D 6.35 on 96 points, at noise 10⁻¹⁹, 10⁻²², 10⁻²⁴:

| kick | shift of Δ | outcome | Δ against the unkicked solve |
|---|---|---|---|
| 10⁻⁴ | +1.0×10⁻⁵ | diverged | none |
| 10⁻⁵ | +1.0×10⁻⁶ | SOLVED | −1.1×10⁻⁸ |

So the equations fix Δ there to about 10⁻⁸, and one J reaches only about 10⁻⁶ from the solution. One stage at 10⁻²⁴
alone diverged from the 10⁻⁵ kick.

## 5. A state solved from a poor start spoils the next prediction

A walk predicts each start from solved points. The prior keeps the weak directions of a solved state near its own
start, so a state keeps there what was wrong with its start, and predictions through such states get worse.

At D 6.125 a walk through solved states gave Δ = 10.132992 with an error by the rows of 1.2×10⁻⁶, which the bar
refuses. At D 6 the top quarter of the harmonics came to 1.4×10⁻⁶. Neither was a shortage of harmonics: from a
prediction by the states converted from the log grid, D 6.125 solves on 96 points with a top quarter of 1.3×10⁻⁸ and
Δ = 10.132946404568, 4.6×10⁻⁵ away.

Points from a predicted start are solved in two runs, both with J factored in double-double:

| run | noise levels | `--curve` | why |
|---|---|---|---|
| 1 | 10⁻¹², 10⁻¹⁵, 10⁻¹⁷, 10⁻¹⁹ | 10⁻⁷ or 10⁻⁸ | a new J before a finer stage; the step on the old one can diverge |
| 2 | 10⁻¹⁹, 10⁻²², 10⁻²⁴ | 10⁻¹⁴ | the goal of the steps stays at 10⁻⁶, which they reach |

| D | Δ, 96 points | error by the equations' rows | constraint |
|---|---|---|---|
| 7.5 | 7.508786834095 | 4×10⁻¹⁰ | 5×10⁻¹⁰ |
| 6.7 | 8.829995730552 | 5×10⁻⁹ | 2×10⁻¹⁰ |
| 6.35 | 9.580229716886 | 9×10⁻⁹ | 6×10⁻¹⁰ |
| 6.125 | 10.132946404568 | 2×10⁻⁸ | 1×10⁻⁹ |

D 7.5 starts from its log grid's state (stored Δ 7.508786832074), in run 2's settings.

## 6. Second settings at 96 points

Each point was solved again on 96 points with other nodes, other series orders and another weight of the constraint.

The error is the largest of three numbers from that solve: the error by the rows, and the shift and the error when the
equations are fitted without the constraint.

| D | echo | second setting minus it | error |
|---|---|---|---|
| 7.5 | 7.508786834 | +6.2×10⁻¹⁰ | 1.0×10⁻⁷ |
| 7 | 8.278286184 | +1.4×10⁻¹⁰ | 5.3×10⁻⁸ |
| 6.7947 | 8.647489142 | +2.5×10⁻¹⁰ | 1.1×10⁻⁸ |
| 6.7 | 8.829995731 | -5.0×10⁻¹⁰ | 3.4×10⁻⁸ |
| 6.6 | 9.031752039 | -7.0×10⁻¹¹ | 1.6×10⁻⁷ |
| 6.5 | 9.243317105 | +1.3×10⁻⁹ | 8.3×10⁻⁷ |
| 6.4205 | 9.418868089 | +1.8×10⁻⁹ | 1.6×10⁻⁹ |
| 6.35 | 9.580229717 | +1.9×10⁻¹⁰ | 8.8×10⁻¹⁰ |
| 6.25 | 9.818630875 | +7.9×10⁻¹⁰ | 2.5×10⁻⁹ |
| 6.125 | 10.132946405 | -7.4×10⁻¹⁰ | 1.2×10⁻⁷ |

At D 6.5 the second solve's own error is over the 3×10⁻⁷ bar. The table asks only that the two agree to 10⁻⁶, so that
point's second setting is a weaker check than the others.

At D 6.7 the first two solves ended with an error of 10⁻⁶. The third, one stage at 10⁻²⁴ from the converged state, gives
the row above.

The 64-point values at D 7, 6.7947 and 6.6 ended at 10⁻¹⁹ and are not second values (section 3).

At D 6.25 a solve on 128 points at 10⁻²⁶ differs from the 96-point value by +5.0×10⁻¹⁰. Its equations without the
constraint leave Δ to 3.2×10⁻⁷, over the 3×10⁻⁷ bar, so it is a check and not the point's value. A restart at 10⁻³⁰,
below what double-double resolves, ended 6.5×10⁻⁷ away with "SOLVED". The error of the equations alone, 7.0×10⁻⁷, shows
that one to be unsolved.

## 7. Where the last stage stops

Below noise 10⁻²² the weak steps have a floor, seen between 5×10⁻⁶ and 3×10⁻⁴ at D 6 and 7.5. A goal of 10⁻⁶ on the
last step is then often not reached, and a run that passes it does so by chance. The later runs stop at 3×10⁻⁵, about
the width of the prior (`--pass=3e-5 --tol=3e-5`). Such a run counts only if its last step also moved Δ by less than
3×10⁻⁷.

At D 6 on 128 points a last stage at 10⁻²⁴ diverged in both settings, so those runs end at 10⁻²².

## 8. Below D 6.25, 96 points are too few

The top quarter of the harmonics of t measures the truncation.

| D | points | top quarter of harmonics |
|---|---|---|
| 6.25 | 96 | 2.4×10⁻⁹ |
| 6.125 | 96 | 1.3×10⁻⁸ |
| 6 | 96 | 2.6×10⁻⁷ |
| 6 | 128 | 1.5×10⁻⁹ |

So D 6 has no 96-point value, and the walk below it is on 128 points.

A start on 128 points is extrapolated in 1/D from the states above. Its largest residual was 3×10⁻⁵ at a step of 0.125
that solved, and 8×10⁻⁵ to 1×10⁻⁴ at the step from 6 to 5.875, which diverged. So each step is the largest whose start
has a residual under 3×10⁻⁵.

## 9. Two points that passed the bar and were wrong

The 96-point values at D 6.9 and 6.5 met the bar and are refused. Their starts were predicted through states that were
themselves predicted.

| D | accepted Δ | error by the rows | constraint | top quarter of harmonics | fits of the other points |
|---|---|---|---|---|---|
| 6.9 | 8.453778213618 | 1.6×10⁻⁷ | 2.5×10⁻⁸ | 3.2×10⁻⁷ | 8.4537760 to 8.4537765 |
| 6.5 | 9.243318020105 | 5.8×10⁻⁸ | 5.1×10⁻⁹ | 5.9×10⁻⁹ | 9.2433171 to 9.2433173 |

Both were solved again from a prediction by the six states converted from the log grid. D 6.5 gives 9.243317104554,
9.2×10⁻⁷ below the accepted value, with an error by the rows of 3.3×10⁻¹⁰ and a constraint of 4.1×10⁻¹¹.

D 6.9 gives 8.453776027659, 2.19×10⁻⁶ below the accepted value and 5×10⁻⁸ from the fits. The equations without the
constraint leave that solve's Δ to 9.3×10⁻⁷, over the 3×10⁻⁷ bar, so D 6.9 has no value here.

So the bar does not bound the error of Δ. A second setting does not either: at D 6.5 it agreed to 5.1×10⁻⁸, because it
starts from the first solve's state. A point now also needs a top quarter below 10⁻⁷, which refuses D 6.9.

With J factored in f64, the solves from these predictions diverged at noise 10⁻²²: the weak directions reach singular
values of 10⁻²⁰.

## 10. D 6 on 128 points

The start is predicted by 1/D from the solved states at D 6.125 to 6.7947, moved to 128 points. Its Δ is 10.465993259,
1.3×10⁻⁶ above the solution. J is factored in double-double.

| run | noise levels | last step below | outcome | Δ | error by the equations' rows |
|---|---|---|---|---|---|
| 1 | 10⁻¹² to 10⁻¹⁹ | 3×10⁻⁵ | SOLVED | 10.465992043867 | 9.9×10⁻⁷ |
| 2 | 10⁻¹⁹ to 10⁻²⁴ | 3×10⁻⁵ | diverged at 10⁻²⁴ | none | none |
| 2 | 10⁻¹⁹, 10⁻²² | 3×10⁻⁵ | SOLVED, one step at 10⁻²² | 10.465992103347 | 9.7×10⁻⁷ |
| 2 | 10⁻¹⁹, 10⁻²² | 5×10⁻⁶ | SOLVED | 10.465991947073 | 1.8×10⁻⁹ |

The last row is the point, with a constraint of 9.2×10⁻¹⁰ and a top quarter of harmonics of 1.5×10⁻⁸. It took 33
minutes on 3 threads after the 51 of run 1, with a peak of 4.2 GB.

The third row passes on its first step and does not determine Δ. A step goal of 3×10⁻⁵ is too loose at this noise.

The second setting has the other nodes, series orders and constraint weight of section 6, and ends at 10⁻²². From the
point's state it was SOLVED with an error by the rows of 8.9×10⁻⁷, which checks little. Solved again from that state it
gives 10.465991944845, 2.2×10⁻⁹ below the point, with an error by the rows of 2.8×10⁻⁹. The equations without the
constraint leave that Δ to 3.1×10⁻⁸.

## 11. Controls

`rt_control.py state` refuses a state with a large constraint. The D 6.25 state counts (exit 0, constraint
1.4×10⁻¹⁰). The same state scaled by 1.05 is refused (exit 1, constraint 4.7×10⁻²), and counts with `--mutate=nobar`
(exit 0).

`rt_control.py scaled` solves a scaled state again. With its default noise levels the start scaled by 1.05 ends without
SOLVED (exit 1). The state unscaled does not pass those levels either: it diverges at 10⁻²⁴ on f64 factors. So that
refusal shows nothing on its own, and both starts are run with a ladder ending at 10⁻¹⁹.

With the ladder `--noise=1e-12,1e-19 --tol=3e-5` on the D 6.25 state:

| start | `--mutate` | exit | what it prints |
|---|---|---|---|
| unscaled, `--scale=1.0` | none | 0 | counts, 7×10⁻¹¹ from the state's Δ |
| unscaled, `--scale=1.0` | `ref` | 1 | not counted, 10⁻⁵ from the moved reference |
| scaled by 1.05 | none | 1 | not counted, the solve ends without SOLVED |

The table's controls, with `--low=6.1`: without a mutation it exits 0; `jump`, `check`, `end`, `constraint`,
`second`, `nodes` and `orders` each exit 1. `own` needs points on 192 points, which this set does not have.

## 12. The points

```
python3 solver/rt/rt_low.py table OUT --series=hp/data/points_log_s5.csv --write=hp/data/points_rt_fifth.csv
```

writes `hp/data/points_rt_fifth.csv` and exits 0 with eleven points counted. OUT is the folder `I1326-low5-mm5/walk` of
the raw-data repository `choptuik-large-d-raw2`. The points agree with the polynomial in 1/(D−2) through their neighbors
to 9.4×10⁻⁷ or better inside the range.

## 13. What is not reached

D 5.75, 5.5, 5.25, 5 and 4 have no value. The echo at D 5 was forecast before any solve there, by two rules from
solutions 3 and 4, as 13.80 and 13.82. Neither is scored.

- A point on 128 points takes about 85 minutes on 3 threads for its two runs, and its second setting as long again.
- A walk through predicted states keeps the predicted Δ (section 5), so each point has to be solved in turn.
- The steps have to be small: the step from 6 to 5.875 diverged.
- D 5 was expected to need 192 harmonics, which were not tried.

## 14. At D 6 the Δ follows the start

**This solver does not determine Δ at D 6.** From one start or another it ends `SOLVED` at values 8.3×10⁻⁵ apart, and
prints errors of 10⁻⁷. *Numerical evidence.*

All solves use 128 points, noise 10⁻¹², `--prior=1e-6` and `--fast=1`. "Held" is the point of section 12,
10.465991947, moved through the last unknown alone.

| start | start Δ | end Δ | error by the equations' rows | constraint |
|---|---|---|---|---|
| held, Δ moved by +10⁻³ | 10.466991947 | 10.465991947 | 9.9×10⁻⁸ | 5×10⁻¹¹ |
| held, Δ moved by +1.02×10⁻⁴ | 10.466093814 | 10.465991947 | 9.9×10⁻⁸ | 5×10⁻¹¹ |
| Δ moved by +1.02×10⁻⁴, fields moved with it | 10.466093814 | 10.466075163 | 9.9×10⁻⁸ | 5×10⁻⁹ |

The fields of the third start move along the difference of the states at D 6.25 and 6.125.

- The printed error is the prior's width. With `--prior=1e-4` it is 100 times larger in all three rows, and Δ moves by
  1.2×10⁻⁷ at most.
- The prior outweighs the equations' row for a direction with singular value below noise/prior, here 10⁻⁶. At least
  241 of the 256 weak directions of the first row are at or below 4×10⁻¹².
- One `SOLVED` line does not show it. The constraint is small in every row, and the smallest singular value goes
  from 4×10⁻²⁰ to 5×10⁻¹⁴ with no relation to the miss.
- What shows it is a second start with other fields, and a printed error that grows with `--prior`.
- Without `--fast=1` the first row moves by 3×10⁻⁹ and stays `SOLVED`. The third start then stops on a pivot that is
  not a number.
- multidouble's `dd_matmul` rounded once, in place of its fast sums, moves Δ by 8×10⁻¹⁷ at most at D 6, 6.25 and 6.6.

The third start was not carried to finer noise, so 10.466075163 is not a value of Δ either. The point of section 10
ends at noise 10⁻²² with an error of 1.8×10⁻⁹, and every solve behind it started within 2×10⁻⁶ of it.

The runs are in the folder `I1326-s5walk-mm5` of the raw-data repository `choptuik-large-d-raw2`. From that folder,
`python3 why/table.py` prints them and exits 0. `--mutate=error` and `--mutate=prior` each break one of its two checks.

