# Reiterer–Trubowitz's equations at large D: the lost digits and the cure (#1328)

The shooting solver `rtshoot` (solver/rt/shoot; equations in [RT_FORMULATION.md](RT_FORMULATION.md)) refused its first
Newton step at D 30, 40 and 100, even from a state that solves the equations to 1e−10.

**Verdict: cured up to D 140, not at 250 or 1000. The solver walks to D 130 from its own solutions at D 4, 6 and 10,
with no state of ours, and reaches D 140 by a loop over two grids.** Δ agrees with hp/data/delta_all.csv to 6e−15 up to
D 70, where the table's errors are as large, to 1.1e−16 from D 72 to 100, to 2.5e−14 at D 130, and to 2.6e−13 at D 140.

- **What loses the digits.** ω₄ at the center (`d4(0)`), by harmonics. An ingoing wave is focused there by a factor G,
  so the equations at the first node see `d4(0)` only through 1/G. At M 32 the smallest singular value of the Jacobian
  is 6e−4 at D 4, 3e−18 at D 15.5, 9e−40 at D 40 and 1e−57 at D 69.
- **A second loss was a defect.** The quad-double solves rounded the constants made from D, such as 1/(D − 3), to
  double-double. The error 1e−33, times G, moved `d4(0)` by 1.8e−12 at D 40 and Δ by 5.7e−16.
- **What cures it.** Newton without the weak directions: a truncated singular value decomposition (P. C. Hansen, BIT 27
  (1987) 534). The singular directions below a cut keep the start's values. The cut comes down in stages, each from the
  solution of the last. The constants now have the precision of the solve.
- **What the cure leaves open.** The harmonics of `d4(0)` left out come from the predictor, unchecked by the solve.
- **Where it ends.** The walk, with the last node at ξ 0.9, ends at D 130. At D 140 its solve ends with |F| 9e−55 and Δ
  7.2e−10 off: `mu`'s own singular value, 2e−53, is below the last cut, and nothing fixes Δ. The loop with a second grid
  ending at 0.8 brings Δ to 2.6e−13 off. At D 145 it is at −6.6e−11 after two rounds, and it did not
  start at D 150 ([below](#the-last-node-nearer-to-the-center)).
- **Against the Gundlach form.** From the same rough start RT needs more digits and more time, and at D 100 it fails
  where the Gundlach form takes 24 s. Its weak low harmonics come from its last node at ξ 0.9 (below).

## The solve

    rtshoot predict START STATE... --to=D --by=D^-1/2 --taper=7
    rtshoot newton START OUT --prec=q --weak=80 --iter=6 --plan_tol=1e-42 --kt=50 --kc=90 --ks=90 --chord=1e-20 \
        --inner=1e-20 --cut=1e-10,1e-14,1e-18,1e-22,1e-30,1e-36,1e-40,1e-44,1e-48,1e-20 --dirs=dirs.csv

This is the form from D 86 on; below that the cuts end at 1e−36, without `--inner`. Each choice comes from a failure:

1. The first cut is high: a step's error is the square of the start's error over the smallest singular value kept.
2. `--chord` forms a new Jacobian near the solution. One formed at an error e hides the singular values below about e².
3. A last step at the cut 1e−20 takes |F| from 1.9e−37 to 1.35e−53 at D 40.02 and does not move Δ in 28 digits.
4. `--inner` solves the strong directions again after each weak step. Without it D 86 failed at the cut 1e−44.
5. `--taper` predicts the high harmonics from fewer states. All 14 multiplied the noise left out by 60 at each point.

## The constants of D

An independent program ([RT_RESIDUAL_HP.md](RT_RESIDUAL_HP.md): 192 bits, equations from the paper, no shared code)
checked the states of both builds at D 40.020065. The largest mismatch is 3.4e−47 with the new constants. With the old
ones it is 1.0e−33 at the light cone and 3.9e−34 at the center, where 1/(n + D − 2) and 1/(D − 3) enter, and nothing in
the blocks between. Old minus new Δ along the same walk is −2.0e−26 at D 15.5, −3.6e−20 at D 30.46 and 5.7e−16 at D
40.02 (15 points: solver/rt/data/rt_constants.csv). hp without its pinned harmonics has 1.88845166449061539504027635 at
D 40.020065 (folder `I610-mac`), 3e−23 from the new value; the 1.6e−15 to delta_all.csv is the bias of those pins.

## The walk

M 32, each start from the walk's last 14 states, 3 or 4 threads, 420 to 590 MB. *Left out* counts the directions below
the lowest cut. *Estimate* sums, over them, the pull on Δ times the smaller of the step the residual asks for and the
state's own component: first order, not a bound. The constraint is not imposed. All points: solver/rt/data/.

| D | Δ | Δ − delta_all.csv | its err | left out | estimate | constraint | s |
|---|---|---|---|---|---|---|---|
| 15.5 | 2.2351992460075536064961 | 1.9e−27 | 1e−16 | 0 | – | 1.7e−16 | 88 |
| 20.043653 | 2.1111402926144795259760 | 1.7e−20 | 1e−16 | 0 | – | 4.7e−16 | 95 |
| 30.464812 | 1.9603551914927837355418 | 1.7e−17 | 1e−16 | 0 | – | 7.5e−19 | 86 |
| 40.020065 | 1.8884516644906153950403 | 1.6e−15 | 2e−15 | 8 | 4.1e−22 | 1.2e−17 | 207 |
| 72 | 1.7830868580304831721851 | 1.6e−18 | 3e−19 | 28 | 3.5e−15 | 1.0e−16 | 182 |
| 90 | 1.7559673679725325624629 | −1.1e−18 | 8e−24 | 24 | 1.8e−11 | 1.2e−16 | 243 |
| 100 | 1.7450264844328230045595 | −1.1e−16 | 3e−23 | 26 | 4.3e−11 | 1.2e−16 | 278 |
| 110 | 1.7360338652083671716930 | −1.5e−15 | 4e−23 | 26 | 5.9e−9 | 1.2e−16 | 273 |
| 122 | 1.7271518824891992354131 | −7.9e−15 | 1e−22 | 28 | 1.6e−8 | 1.3e−16 | 281 |
| 130 | 1.7221251554148839821284 | 2.5e−14 | 2e−21 | 30 | 9.4e−9 | 1.3e−16 | 619 |
| 140 | 1.7166359689930824779695 | 7.2e−10, not solved (by the loop: −2.6e−13) | 1e−20 | 32 | 3.6e−8 | 1.4e−16 | 520 |

At M 48 and D 100 (double-double, from the same prediction) the constraint is 6.9e−24 and Δ is M 32's to 1e−21, since
both carry the predictor's weak part: this confirms the constraint, not Δ.

## Two errors at D 100

- **What the solve knows by itself: 1.5e−8.** Its SOLVED line sums |residual / singular value × pull| over the 26
  directions left out: an estimate, not a bound. From harmonic 5.5 up it is rounding, 1e−66, over values down to 3e−67.
- **What the comparison shows: 1.1e−16.** Without the table nobody could claim 16 digits.

Δ must not depend on the cut, nor come from the predictor. The last two columns are Δ − delta_all.csv, for the walk's
solution and for one from the same prediction with `mu` moved so that Δ is off by 1e−8:

| lowest cut | left out (walk) | first harmonic of `d4(0)` left out | the walk | start moved by 1e−8 |
|---|---|---|---|---|
| 1e−40 | 31 | 0.5 | −3.2e−16 | 7.4e−11 |
| 1e−44 | 28 | 2.5 | −3.9e−16 | 1.1e−14 |
| 1e−48 | 26 | 3.5 | −1.1e−16 | 5.9e−16 |
| 1e−52 | 24 | 4.5 | −4.4e−17 | 4.8e−17 |
| 1e−55 | 22 | 5.5 | −1.9e−17 | 5.2e−17 |

- So the walk's 1.1e−16 is mostly harmonics 3.5 and 4.5, carried by the predictor, not M 32 against the table's M 48.
- The solve finds Δ, not the predictor. Moved by 1e−6 instead, it fails: the step along `mu`'s direction has the right
  sign and size, but only 1/32 of it is accepted. The walk's own prediction was 3.5e−16 off. This tests no harmonic
  above 5.5.

The constraint cannot replace the lost rows: a unit change along the directions of `mu` and of harmonics 0.5 to 6.5
breaks it by 1e−7 or less, along strong ones by 1e−3 (`dconstraint` of `--dirs`): the weak directions solve them all.

## Checks

| check at M 32 (log) | result |
|---|---|
| D 4, 6, 10 with the new constants (`reg_*`) | every digit of solver/rt/data/rt_values.csv |
| D 20.04, prediction 3.3e−6 off in Δ (`n_20.043653_d`) | the walk's Δ in all 27 digits, nothing left out |
| D 100 from a mapped state of the Gundlach form (`d100_dd`) | 7.1e−18 from the table; 33 directions still carry the start's own values, `d4` at the center among them |
| control: no cut, from the walk's predictions (`zero_*`) | not solved at D 20.04 and D 100, as it must |
| control: `mu`'s direction left out, D 20.04 (`strong_*`) | not solved, 1.1e−7 off |

## Against the Gundlach form (hp/form_s.py), M 32, the same 4 cores

*Pinned* solves for harmonics 1 and 3 of p₁, holds 5 to 13 at the neighbors' values and has zeros above.
solver/rt/data/rt_vs_gundlach_seconds.csv.

D 100:

| solver | start: neighbors' D | its error in Δ | s to 1e−12 | s in all | final error | MB |
|---|---|---|---|---|---|---|
| RT | its walk's own 14 | −1.4e−16 | 101 | 202 | −1.1e−16 | 433 |
| RT | 82 86 90 95 105 | 3.0e−10 | never | 396 | −3.7e−6, a false root (constraint 1.1e−11) | 596 |
| Gundlach, pinned | 82 86 90 95 105 | −2.9e−11 | 10 | 24 | 6.9e−13 | 226 |
| Gundlach, pinned | 94 to 106 | 6.9e−13 | 14 | 28 | 6.9e−13 | 185 |
| Gundlach, solved to harmonic 11 | 94 to 106 | 6.9e−13 | 14 | 805 | −1.3e−15 | – |

D 1000:

| solver | start: neighbors' D | its error in Δ | s in all | final error | MB |
|---|---|---|---|---|---|
| Gundlach, pinned | 250 300 519 1414 4000 | −2.3e−10 | 101 | −3.0e−10 | 285 |
| Gundlach, solved to harmonic 7 | the same | −2.3e−10 | 1034 | 5.3e−11 | – |
| RT | none: the mapping from Gundlach's state overflows | – | – | – | – |

The runs are not equal. RT ran in quad-double, Gundlach in double-double. The first row of RT starts from its own walk,
thousands of times closer than the best start of Gundlach's. "Seconds in all" leaves out making the neighbors. At D 1000
the neighbors were sparse, so 101 s to 3.0e−10 shows how rough a start the form takes, not its best. The runs past
harmonic 7 there and 11 at D 100 were stopped at their time limits.

## Why the Gundlach form does not need the digits

The weakest singular values. The Gundlach form's columns are scaled (`scale_s`) and RT's are not, so compare trends, not
sizes (solver/rt/data/gundlach_sigma.csv, rt_weak_by_harmonic.csv):

| system | D 100 | D 1000 |
|---|---|---|
| The Gundlach form, harmonics 1 and 3 of p₁ solved, the rest held (pinned) | 2.0e−11 | 3.6e−12 |
| The Gundlach form, up to harmonic 13 solved | 6.3e−28 | 2.6e−26 |
| The Gundlach form, all 31 solved | 6.5e−38 | 5.3e−27 |
| RT, last node 0.9: `mu`, harmonics 0.5 and 1.5 of `d4(0)` | 3.4e−40, 5.5e−41, 2.9e−44 | – |
| RT, last node 0.7: the same | 1.3e−12, 2.4e−13, 1.5e−11 | – |
| RT, last node 0.7: harmonic 14.5 | 7.3e−44 | – |

- **The high harmonics are weak in both forms, and both hold them:** the Gundlach form at the neighbors' values, RT by
  its cut. The Gundlach form needs no more digits at D 1000 than at D 100: with all 31 solved its weakest value is
  larger there.
- **The low ones are weak in RT because of its last node.** The Gundlach form's weakest value goes like E(x) = ((1 −
  x²)/x²)^((D−2)/2) at the last node x ([FACTORED_FORM_S.md](FACTORED_FORM_S.md) §12, measured at M 3). At 0.7, form
  S's, E is above 1 at every D. At 0.9 it loses 0.31 digits per unit of D; RT's harmonics 0.5 and 1.5 lose 0.34. E
  predicts a gain of 31 digits at D 100 for RT's node moved from 0.9 to 0.7. The gain is 28 to 33.
- **What RT pays at 0.7.** Its equations do not impose the constraint, and an error grows like ξ^−(D−2) over the last
  panel: 1.5e15 at D 100, 1e154 at D 1000. The largest singular value grows alike (2e7 to 3e19 at D 100), so the net
  gain is about 16 digits. The Gundlach form computes 1/a² from the momentum constraint at every x and has no such
  growth (an argument, not a test).
- **So RT would need** its last node at 0.7 or less, the constraint imposed in the last panel, and its high harmonics
  held.

## The digits RT needs with its last node at 0.9: an extrapolation

log₁₀ of the smallest singular value, fitted to 11 and 12 solutions from D 60.9 to 100
(solver/rt/data/rt_digits_needed.csv). Quad-double holds about 64 digits, octo-double about 125. The gap between the
shapes is no error bar.

| harmonic of `d4(0)`, shape | D 100 | D 130 (measured) | D 150 | D 250 | D 1000 |
|---|---|---|---|---|---|
| 0.5, a + bD | −40.3 | −50.4 (−50.1) | −57.2 | −91 | −345 |
| 0.5, a + bD + c ln D | −40.2 | −50.1 (−50.1) | −56.6 | −88 | −322 |
| 1.5, a + bD | −43.6 | −53.9 (−53.5) | −60.8 | −95 | −353 |
| 1.5, a + bD + c ln D | −43.5 | −53.5 (−53.5) | −60.0 | −92 | −326 |

## The last node nearer to the center

Against rounding, which grows like the largest singular value, a last node x loses (1 − x²)^((D−2)/2): 0.36, 0.22 and
0.15 digits per unit of D at 0.9, 0.8 and 0.7. The walk ended near D 135 at 0.9, so the same digits would end near D 220
at 0.8 and 335 at 0.7. This is a rule, not a result. With 0.9 kept, 16 more digits move the end by 45 to 50 in D, to
near 180.

| D | last node | start | result | Δ − delta_all.csv |
|---|---|---|---|---|
| 130 | 0.8 | the walk's D 130 | solved for all directions above 3e−29; the next cut, 1e−34, stalls | 2.5e−14, 4.0e−16 from the walk's |
| 140 | 0.8 | the walk's D 140, 7.2e−10 off | not solved: the step is right but only 1/8192 of it is taken | 7.2e−10 |
| 140 | 0.7 | the same | not solved, max F 3.6e−14 | – |

At D 130 the move to 0.8 raises `mu`'s singular value from 3.9e−50 to 4.3e−25 and harmonic 0.5's from 7.9e−51 to
8.8e−26. E predicts 24 digits. The equations' rounding rises from 1e−55 to 3e−41, so the net gain is about 11 digits,
less than the rule's 18. The solve's own estimate of what Δ can still move falls from 5.2e−6 to 2.0e−10 (first order).
What is left of the 2.5e−14 is harmonic 2.5 of `d4(0)`, which first order puts at −8e−14.

A step's second-order error grows over the last panel by x^−(D−2): 2e13 at 0.8 and 2e21 at 0.7, D 140. So a nearer node
keeps the digits but needs a start within about 1e−14. The walk's prediction for D 140 was 4e−13 off.

**The loop that takes D 140 back.** Each round takes one whole step in the weak directions on the grid ending at 0.8
(`--leap=1`), then solves the strong ones on the grid ending at 0.9, where the same factor is 2e6. A round takes 5 to 8
min.

| round | cut at 0.8 | max F after the leap | max F after the strong solve | Δ − delta_all.csv |
|---|---|---|---|---|
| start | – | – | 9e−55 | 7.2e−10 |
| 1 | 1e−26 (`mu`) | 1.3e−4 | 6e−55 | −9.0e−11 |
| 2 | 1e−31 (and harmonics 0.5, 1.5) | 6.5e−4 | 1.5e−54 | −2.6e−12 |
| 3 | 1e−31 | 7.0e−12 | 5.7e−55 | −2.15e−12 |
| 4 | 1e−34 (and harmonic 2.5) | 3.6e−5 | 7.5e−55 | −2.6e−13 |

Δ is −2.6e−13 off at D 140, inside the goal of 1e−12. Harmonics 3.5 and up are still the predictor's. Their singular
values at 0.8, 1e−36 and less, are too near what the equations' rounding leaves, 1e−37 to 1e−39. The solve does not know
its own error: after round 1 it said SOLVED at −9.0e−11 too. Each cut came from the singular values, but only the table
shows that Δ is inside the goal.

**D 145, not at the goal.** Predicted from 14 states of the walk (max F 2.5e−7), the strong solve on 0.9 ends 4.0e−9
off. A round at the cut 1e−28 brings Δ to −2.8e−10, a second at 1e−33 to −6.6e−11, each about 4.5 min. It was still
falling when the time ran out.

**D 150 did not start.** Predicted from D 140's new state its max F is 7e−6 or more. Its strong solve on 0.9 stood
2.3e−7 off at step 4 (max F 6.4e−7) and was stopped by hand, since the forecast called 1e−8 a failure.

## What fails

- **The Moebius variable** for the light cone's series, D 100, tail at ξ 0.7: 4.4e−26 against 4.7e−21 at order 90,
  2.9e−42 against 7.7e−37 at order 150. It saves a quarter of the orders and no digits.
- **Rows on the growth of the series at the light cone.** A unit change along any weak direction changes the coefficient
  at the radius of convergence by 1e33 to 1e35 at order 60, 1e36 to 7e37 at order 72, all alike: the rows separate
  nothing.
- **Higher harmonics left out of the unknowns** (up to 10 of 16): the smallest value is 1e−21 at D 30, and the solve
  fails.
- **One global series in RT's variables** (D 100, H 6 harmonics, orders 30 to 80): Newton fails, or converges to a Δ off
  by 0.02 to 0.14.
- The forecast of 2026-12-24 named the focused wave rightly. It put the loss in the top harmonics only, and the smallest
  value at 1e−21 at D 40: it is 9e−40, and harmonics 0.5 to 5.5 are weak too.

## Reproduce

Logs, states and job files: folder `I1328-large-dh610` of the raw-data repository. This writes both tables and exits 0;
with `--mutate=ref` (reference moved by 2e−12) or `--mutate=dirs` (controls read as solves) it exits 1. The second
writes the three tables against the Gundlach form, with `--mutate=ref` or `sigma` as controls, the third the Gundlach
form's singular values:

    python3 solver/rt/rt_large_D.py ../choptuik-large-d-raw/I1328-large-dh610/log --write
    python3 solver/rt/rt_vs_gundlach.py ../choptuik-large-d-raw/I1328-large-dh610 --write
    python3 solver/rt/gundlach_sigma.py ../choptuik-large-d-raw/I1328-large-dh610/bench/g100_A/jump_s_D100.0000.npz
