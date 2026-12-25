# Reiterer–Trubowitz's equations at large D: the lost digits and the cure (#1328)

The shooting solver `rtshoot` (solver/rt/shoot; equations in [RT_FORMULATION.md](RT_FORMULATION.md)) refused its first
Newton step at D 30, 40 and 100, even from a state that solves the equations to 1e−10.

**Verdict: cured up to D 100. The solver walks there from its own solutions at D 4, 6 and 10, with no state of ours.** Δ
agrees with hp/data/delta_all.csv to 6e−15 up to D 70, where the table's errors are as large, and to 1.1e−16 from D 72.

- **What loses the digits.** ω₄ at the center (`d4(0)`), by harmonics. An ingoing wave is focused there by a factor G,
  so the equations at the first node see `d4(0)` only through 1/G. At M 32 the smallest singular value of the Jacobian
  is 6e−4 at D 4, 3e−18 at D 15.5, 9e−40 at D 40 and 1e−57 at D 69.
- **A second loss was a defect.** The quad-double solves rounded the constants made from D, such as 1/(D − 3), to
  double-double. The error 1e−33, times G, moved `d4(0)` by 1.8e−12 at D 40 and Δ by 5.7e−16.
- **What cures it.** Newton without the weak directions: a truncated singular value decomposition (P. C. Hansen, BIT 27
  (1987) 534). The singular directions below a cut keep the start's values. The cut comes down in stages, each from the
  solution of the last. The constants now have the precision of the solve.
- **What the cure leaves open.** The harmonics of `d4(0)` left out come from the predictor, unchecked by the solve.
- **Where it ends.** The pull of harmonic 1.5 on Δ is 0.04, and its singular value falls from 3.6e−38 at D 82 to 2.9e−44
  at D 100. Quad-double's residual, 1e−66, then fixes Δ to 1e−12 only up to about D 135 (extrapolated, not run).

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
the blocks between. The same walk with both, M 32 (change = first minus second; all 15 D from 15.5 to 40.02 in
solver/rt/data/rt_constants.csv):

| D | Δ, constants in double-double | Δ, constants in quad-double | change |
|---|---|---|---|
| 15.50 | 2.235199246007553606496185 | 2.235199246007553606496185 | −2.0e−26 |
| 30.46 | 1.960355191492783735505610 | 1.960355191492783735541812 | −3.6e−20 |
| 40.02 | 1.888451664490615961509646 | 1.888451664490615395040308 | 5.7e−16 |

hp without its pinned harmonics has 1.88845166449061539504027635 at D 40.020065 (folder `I610-mac`), 3e−23 from the new
value. The 1.56e−15 to delta_all.csv is the bias of those pins.

## The walk

M 32, each start from the walk's last 14 states, 4 threads, 420 to 580 MB. *Left out* counts the directions below the
lowest cut. *Estimate* sums, over them, the pull on Δ times the smaller of the step the residual asks for and the
state's own component: first order, not a bound. The constraint is not imposed. All points: solver/rt/data/.

| D | Δ | Δ − delta_all.csv | its err | left out | estimate | constraint | s |
|---|---|---|---|---|---|---|---|
| 15.5 | 2.2351992460075536064961 | 1.9e−27 | 1e−16 | 0 | – | 1.7e−16 | 88 |
| 20.043653 | 2.1111402926144795259760 | 1.7e−20 | 1e−16 | 0 | – | 4.7e−16 | 95 |
| 30.464812 | 1.9603551914927837355418 | 1.7e−17 | 1e−16 | 0 | – | 7.5e−19 | 86 |
| 35.833229 | 1.9154585558074750365768 | 5.6e−15 | 7e−15 | 0 | – | 2.5e−18 | 94 |
| 40.020065 | 1.8884516644906153950403 | 1.6e−15 | 2e−15 | 8 | 4.1e−22 | 1.2e−17 | 207 |
| 63.70336 | 1.8005753624389692786034 | −1.1e−15 | 2e−15 | 26 | 8.7e−20 | 8.4e−17 | 239 |
| 72 | 1.7830868580304831721851 | 1.6e−18 | 3e−19 | 28 | 3.5e−15 | 1.0e−16 | 182 |
| 82 | 1.7665895049123543262457 | 8.3e−18 | 1e−24 | 30 | 1.9e−13 | 1.1e−16 | 195 |
| 90 | 1.7559673679725325624629 | −1.1e−18 | 8e−24 | 24 | 1.8e−11 | 1.2e−16 | 243 |
| 100 | 1.7450264844328230045595 | −1.1e−16 | 3e−23 | 26 | 4.3e−11 | 1.2e−16 | 278 |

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
| D 100 from a mapped state of Gundlach's form (`d100_dd`) | 7.1e−18 from the table; 33 directions still carry the start's own values, `d4` at the center among them |
| control: no cut, from the walk's predictions (`zero_*`) | not solved at D 20.04 and D 100, as it must |
| control: `mu`'s direction left out, D 20.04 (`strong_*`) | not solved, 1.1e−7 off |

## The forecast of 2026-12-24, scored

| forecast (ω₄ as a free wave on a frozen background) | result |
|---|---|
| the loss is a focused wave, in `d4(0)` | right at every D |
| only in the top harmonics; at 5.5 the factor stays below 1e4 | wrong: at D 58.5 harmonic 5.5 has 4e−40, 1.5 has 5e−30 |
| smallest singular value 1e−15, 1e−19, 1e−21, 1e−23 at D 20, 30, 40, 60 | wrong: 6e−23, 1e−31, 9e−40, 1e−52 |
| false if it falls at 1.1 digits per unit of D past 40 | it falls at 0.6 digits per unit from 40 to 69 |
| cure: solve for harmonics up to 10 of 16 only | wrong: smallest value 1e−21 at D 30, and what the cut leaves, over that, is 1e6 |

## Reproduce

Logs, states and job files: folder `I1328-large-dh610` of the raw-data repository. This writes both tables and exits 0;
with `--mutate=ref` (reference moved by 2e−12) or `--mutate=dirs` (controls read as solves) it exits 1:

    python3 solver/rt/rt_large_D.py ../choptuik-large-d-raw/I1328-large-dh610/log --write
