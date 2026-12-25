# Echoing solutions near D 46: solutions 8 to 10 (#1326), report of the win2 task agent

**2026-12-24.**

## Verdict

**Solution 8 is not solved**, and 9 and 10 were not tried. This says nothing on whether 8 exists: the walk that was used
also fails on a known case.

1. **Solution 6 is marched on M 48 from D 59 to D 74**, with no harmonic held, tied by the D 59 state's ratios. Tied to
   its own tail ratios it is solved up to D 71.84, where Δ = 1.650198056153. D 74 itself was not reached with its own
   ties: extrapolated, Δ(74) = 1.635922292 ± 7.0e-8 (the spread over the fit's degree).
2. **M 32 is too coarse for solution 6** at D 50 and D 59: Δ is off by -8.8e-4 and +2.6e-4. At D 50, M 64 agrees with
   M 48 to 2.0e-8.
3. **7 is not solved on M 48**, by two walks and two direct starts. It stands as "M 32, not confirmed at M 48", its
   uncertainty 2.6e-4, taken from 6 at D 59.
4. `ladder_reduce.py` could stop off its zero, by up to 4.2e-7 in Δ. t5 fixed it (ef3fef6e).

## Grid

`hp/data/ladder_8up_grid.csv` (kf 5, the tail tied by the state's own ratios):

| solution | D | M | Δ on the coarser | Δ on the finer | change |
|---|---|---|---|---|---|
| 6 | 50 | 32 to 48 | 1.8684353146265 | 1.8675537003789 | -8.82e-4 |
| 6 | 59 | 32 to 48 | 1.7573667882176 | 1.7576248133469 | +2.58e-4 |
| 5 | 74 | 32 to 48 | 1.6431441780584 | 1.6431440885483 | -9.0e-8 |
| 6 | 50 | 48 to 64 | 1.8675537003789 | 1.8675536802823 | -2.0e-8 |

Every M 48 value of 6 is good to about 2e-8, on the evidence of the last row alone.

**Is the M 32 state of 7 a solution on M 48?** No. `hp/data/ladder_8up_resid.csv` puts each M 32 state on M 48 and
takes the largest residual before any step, by harmonic:

| solution, D | max \|F\| | up to 15 | up to 31 | 32 to 47 |
|---|---|---|---|---|
| 5, 74 | 1.8e-9 | 8.1e-14 | 5.3e-10 | 9.9e-10 |
| 6, 74 | 1.0e-8 | 2.5e-12 | 2.5e-9 | 4.8e-9 |
| 6, 59 | 7.5e-8 | 1.0e-11 | 1.4e-8 | 3.1e-8 |
| 7, 74 | 4.2e-8 | 4.6e-11 | 8.8e-9 | 1.7e-8 |

States solved on M 48 leave about 1e-35. The largest part is at harmonic 30, the edge of M 32. 6 at D 59 is further off
than 7 and has an M 48 solution nearby, so the residual does not mark 7's M 32 row as an artifact.

## The near double roots at M 48

Status: numerical evidence.

From a resampled state, |F| falls by exactly 4 while the Newton step halves. One direction, in the top harmonics of m
at the two nodes nearest the horizon (x = 0.6, 0.7) and of c, sees x² = a with a tiny a. Double-double and quad-double
give the same iterates, so it is not rounding. M 32 has no such phase. Solutions 3, 5, 6 and 7 all show it at M 48.

**The rule** (`hp/ladder_8up_double.py`):

1. When a step is half the last one and |F| a quarter (to 2%), take twice Newton's step.
2. If the next Newton step points back (cosine below -0.9), the state is where the two roots meet. Move along it by
   sqrt(|F| now / |F| before) of the distance before.
3. The side keeps the sign taken the first time in that direction. The first time, it is the side with the smaller top
   harmonics. A tie gives no point.
4. No damping once a step is below 1e-15.

Twice Newton's step alone cycles: it lands between the roots, and the next step goes all the way back.

**Tests** (`hp/ladder_8up_double_test.py`, and `diag_tests.py` in the raw folder for the first four):

| test | result | mutation |
|---|---|---|
| planted 1e-17 from a converged point | plain ratios 0.250 five times; rule 9 steps, plain over 14 | smooth direction: exit 1 |
| planted 1e-14 | plain ratios 0.250 five times; rule 13 steps, plain over 24 | |
| solution 3, M 32, t = 0.05 (no double root) | 4 steps, plain 4 | factor 2 always: exit 1 |
| solution 3, M 48 (has the double root) | 9 steps, plain 13 | |
| sign kept, from each root | not decided (exit 1), see below | not run |

Plants of 1e-10 and 1e-6 are outside the x² = a regime: at 1e-10, |F| is 4.7 and Newton damps by 0.002. No state of
solution 1 in this form exists at D 74, so solution 3 stands in.

**The sign test is not decided:** the planted root is nearer than 0.1 of the distance to neither root. Both roots solved
to
|F| 3.9e-47 and 5.4e-58 differ by 9.1e-22 in the largest weighted entry. From either side, the rule's point (|F| 7.2e-55
from root p) is 1.5e-20 from both. So further directions are nearly double. The bar was not changed, and the flip
mutation was not run, since it would prove nothing. Δ is not affected:

| root | Δ |
|---|---|
| p | 1.632482890927637097795913597 |
| m | 1.632482890927637097796440838 |

The roots stored at |F| 1.2e-32 gave 1.632482890927637060693 and 1.632482890927637063706, so Δ is good to about 4e-17
there.

**The rule speeds up a point. It does not make a walk work.**

- **Two roots of 7 at D 74** (its first point): Δ differs by -7.0e-28, A by 2.1e-28, the top harmonics by 1.6e-24 or
  less. For the table they are one solution.
- **Their s differs by 9e-23**, 35 times |s|. s must vanish at a solution, so the walk on s depends on the root.
- **There are several near-double directions.** The difference of the two roots lies 94% off the direction Newton
  halves along (cosine 0.065). Later points meet new directions ("pair 2"), where no sign has been kept.
- **Both walks fail.** 7's and 6's solves reach points where "the next one is" about 3000 "of it", whatever the step.
  7's walk had moved Δ from 1.6324828909 to 1.6328651497 in three points, still moving.
- The 1.7e-20 stall of the plain run is **not** shown to be this: from the rule's first point, plain Newton does not
  stall at the next t.

**Plain Newton on the full system** for 6 at D 74, no direction held (`hp/ladder_8up_full.py`), fails at its first step.
The start is the M 32 state put on M 48 (|F| 1.0e-8, Δ 1.6359689617). Newton's step is 5.0e-2. Damped by 256 it still
moves Δ by 8.0e-6, past the 1e-7 band round 1.6359689617455, so the stop rule ends it (`logs/w6.log`). The rule: at most
8 steps, the band, and a state saved only at a floor of 1e-31. Its control, the reference moved by 10 bands on a solved
M 32 state, exits 1; without it, 0.

## A march in D with no harmonic held

`hp/ladder_8up_march.py` starts each D from a polynomial through the last solved states and takes Newton on the whole
tied system. Runs of 6 from the M 48 states at D 50 and 59, and from the M 32 states there:

| M | D step tried | outcome |
|---|---|---|
| 48 | 0.25, 0.01, 0.002, 0.001 | not solved; 0.001 ends the march (exit 1) |
| 32 | 0.25, 0.125 | not solved |
| 32 | 1e-6, constant start | not solved |

Newton gains two quadratic steps and then asks for a step that no damping accepts.

**The script is sound** (status: numerical evidence).

- Solution 1 on M 32, D 74 to 74.000001 from one stored state: solved quadratically to |F| 3.6e-63 (`logs/mc1c.log`).
- The full solve of 6's stored M 48 state at D 59 passes (`logs/x59.log`).
- With a D step of 0.25 solution 1 fails too (`logs/mc1.log`, `mc1b.log`). That start is constant, off by about 1e-3.
  dh370's march of solution 2 is a different method: `form_s.py release_ls`, octo-double, the upper harmonics held and
  released one at a time, from degree-5 starts good to 1e-7.
- The Jacobian, in multiple precision against central differences, is off by about 1e-15 in the horizon's m rows. That
  is 0.2% of its action along the weakest step of one run, so it is not what stops Newton (`logs/df3.log`).

**The jumping step** (`logs/dj.log`, `dj2.log`) is a weak direction, mostly the metric field: c and c0 carry 84% to 87%
of its square, p1 about 8%, mostly harmonics 0 to 8. It is not the time shift (cosine 0.19 or less, and the phase row
pins that) and not harmonics 9 and up.

| solution, D, start | largest weighted step / \|F\| |
|---|---|
| 6, 59.25, line through D 50 and 59 | 3.0e13 |
| 6, 59.000001, constant | 2.4e11 |
| 3, 74.00625, constant | 1.7e8 |

### The march built up from a tiny step

A start must be within Newton's radius. `ladder_8up_march.py` now begins with a D step of 1e-8 and builds the predictor
from the solved states: a secant, then higher degrees up to 5, the step kept where two degrees agree. Test first:
solution 1 on M 32 from D 74 reaches 74.25 in 5 solves (`logs/bt1.log`, exit 0).

Two faults of the first run, both fixed:

- The D 59 seed (|F| 1.7e-35) is 1.1e-15 off the quadratic through later points. With nodes 1e-8 apart the degree 3
  weights are near 9e7. The march dropped that seed.
- The floor test ended a solve at |F| 4.5e-30, above the 1e-31 needed. It now looks for a floor only below that.

### What it took

- **Newton's radius is near 3e-9 to 5e-9** in the weighted unknowns. A first step of 3.4e-9 to 6.6e-9 did not converge.
- **The predictor:** degree 8 through the last nine states, a D step of 0.27, about 4 minutes a point on 4 threads. On
  the solved states degree 8 misses 3 to 5 times less than degree 5 (`diag_deg.py`). Spread sets of three to five points
  miss more than the last six (`diag_nodes.py`).
- **Newton ends at |F| 1e-31.** At the largest gain seen, about 3e14, that is 3e-17 in the state.
- Under the largest step of 0.27 no start failed. Above it, three did (D 62.74, 63.9 and, before the D 59 seed was
  dropped, 59.0015).
- These points are for the first march. The own-tied march above D 63 used degrees 3 to 7 and D steps up to 0.34. Its
  points short of D 74 end at |F| 1e-26 in the last runs. A first step of 3.9e-9 or 5.8e-9 did not converge there.

The states are in `hp/data/ladder_8up_march.csv`. Rows marked `first` are tied by the D 59 state's ratios: walk states,
not values to quote.

Solution 6 on M 48, kf 5, tied to its own ratios:

| D | Δ | A | h3/h1 | \|F\| |
|---|---|---|---|---|
| 63.00000 | 1.719281872341486 | 7.2428996 | 0.20424 | 1.0e-47 |
| 63.97257 | 1.710712717253406 | 7.2235313 | 0.20304 | 7.3e-43 |
| 65.98024 | 1.693852578688735 | 7.1853042 | 0.20065 | 3.4e-40 |
| 68.16197 | 1.676696843215278 | 7.1462405 | 0.19819 | 3.2e-35 |
| 69.86197 | 1.664097102171730 | 7.1174412 | 0.19636 | 1.1e-36 |
| 71.84197 | 1.650198056153259 | 7.0855617 | 0.19432 | 6.8e-32 |

49 of the 108 rows are own-tied.


## Tying a state to its own ratios

`ladder_reduce.py`'s rule gives every tail ratio from p1's quotients q3 and q5. Two ways to tie a state to its own:

1. **Rounds:** march from the state's ties to the rule's, take the rule's from the state reached, and repeat
   (`hp/ladder_8up_retie.py`). Each round leaves about 1/15 of the ratios' distance, so it needs 6 or 7 rounds.
2. **First order** (`hp/ladder_8up_ties.py`): one Jacobian and five solves give where the ties meet the ratios. Then one
   march to those ties.

At D 63, round 1 moved Δ by -1.37e-6. The first-order step from there moves it by +2.25e-7. Its check holds the Jacobian
against the two states of round 1: Δ moved -1.3856e-6 against -1.3675e-6, and p1's quotients are off by 3e-4. A direct
Newton solve from the predicted state fails (first step 7.4e-7), so the solve is a march.

| D = 63, solution 6 | Δ | ties from the rule's |
|---|---|---|
| the march (D 59 state's ties) | 1.719283015389956 | 1.5e-2 |
| round 1 | 1.719281647871806 | 9.9e-4 |
| predicted to first order | 1.719281872449 | |
| solved at those ties | **1.719281872341486** | 2.0e-8 |

One more round moves the last by -9.6e-12 (`logs/ck63.log`, exit 0). Its mutation, the derivatives' sign turned, exits
1.

### At D 74

A march in the ties from the D 74 state fails past x = 0.064 of the way (the next steps x = 0.095, 0.132 and 0.2 do not
converge: first step 6e-11, then 2e-8). The mixture of the D 59 ratios and the D 74 ratios has a near double root there.

So the march went in D again, from the own-tied D 63 state (`states/own_march`, `logs/om*.log`):

- A solved D whose ties are too far from the rule's is tied to them and solved again before the predictor uses it. The
  threshold was 1e-11, then 1e-8 and 3e-7 in the last runs. The stored states are within 3.6e-11 of the rule up to
  D 70.6 and within 8.5e-9 above (`diag_ties_off.py`, `logs/ties_off.log`).
- Points close together spoil a high degree. Degrees 3 to 7 are used, chosen by the miss on solved states
  (`diag_deg_own.py`).
- The step test asked by the coordinator, ten times shorter per Newton step, rejects all 38 solved points of the first
  march, whose second step is longer than the first. What runs is: first step below 1e-6, and from the fourth step on
  each at most half the one before.

**D 74 with its own ties was not solved.** The march was stopped, to write up before the time cap, at D 71.84197
(Δ 1.650198056153259, A 7.0855617, h3/h1 0.19432, |F| 6.8e-32). The last points took 4 to 8 minutes each.

The own-tied minus first-tie difference is small and smooth, so `hp/ladder_8up_march74.py` extrapolates it to D 74
and adds it to the first march's value there. This is an extrapolation and not a solve.

| D 74, solution 6 | Δ | minus the extrapolation |
|---|---|---|
| extrapolated, own ties | 1.63592229275 ± 7.0e-8 | |
| first-order meeting point from the D 74 state | 1.635922583320 | 2.9e-07 |
| first march, D 59 state's ties | 1.635938949962 | 1.7e-05 |
| M 32, kf 11 | 1.6359689697732 | 4.7e-05 |

The ± is half the range over degrees 4 to 7, not an error bound. The test predicts the last solved point from rows one
unit or more below it: degrees 4 to 7 miss by 1.1e-9 4.0e-10 1.0e-8 3.5e-8 (`logs/m74.log`, exit 0). `--mutate=delta`
exits 1. The gap to D 74 is about twice the test's.

## M 64 at D 59

The walk of 6 on M 64 from its M 48 state: its first point has Δ 1.7576248133469616 (|s| 1.4e-25), the M 48 state's
value to all 17 digits printed. It was stopped there. Only `s`, `t` and Δ of that point were stored; the state on disk
is a later walk point.

## Solution 7 on M 48

The forecast at D 74, written before any solve (`forecast7.py`, `logs/forecast7.log`): Δ 1.6328 ± 6e-4, A 7.655 ± 0.015.
The bar is the spread over fit choices; leave-one-out of 6 misses by -8e-4 to -2.1e-3.

The walk from the M 32 state at D 66, resampled, with 6's ratios (`states/seven`, `logs/w766.log`):

**7 is not solved on M 48.** Status: numerical evidence.

| try | D | outcome |
|---|---|---|
| walk, 6 directions held (`w766`) | 66 | \|F\| 2e-42 with s 1.4e-23 left, gains 9e25, next step 0.45; stopped after it only halved |
| direct start, M 32 state padded (`s74`) | 74 | no first step |
| direct start, index from 5 and 6 to the padded state (`s74`) | 74 | first step 0.227 |
| walk, 6 directions held (`w774b`) | 74 | gains 1e17, then 8e27 on the retaken directions; no point in 55 minutes, stopped |

At D 66 the walk's two points have Δ 1.690773 and 1.690985, A 7.8459 and 7.8454, h3/h1 0.2131. The M 32 value there is
1.690461. These are not solutions: s must vanish.

A direct start from M 32 cannot be expected to work. The two grids differ by about 3e-4 in Δ for 7 at D 66, and Newton's
radius on M 48 is near 3e-9 in the weighted unknowns.

## Solutions 6 and 7 at D 74, M 32

| solution | kf | ks | Δ | A |
|---|---|---|---|---|
| 6 | 11 | 500 | 1.6359689697732 | 7.0525968 |
| 7 | 9 | 500 | 1.6324830215082 | 7.6627690 |
| 7 | 11 | 500 | 1.6324828909536 | 7.6627690 |

`hp/data/ladder_8up.csv` has every stage. 7 at kf 13 did not converge, run before the fix. These rows are M 32 rows:
read them with the grid section.

## Solution 8 at D 74

All of these ran on M 32 before the fix of `ladder_reduce.py`. The residue it left was about 1e-30 in s, against |s| of
5e-25 here.

| start | first Newton step | outcome |
|---|---|---|
| index from 4 to 7, x = 1/(n + 1) | 7.6 | held and Newton walk, next step 7 to 9 |
| index from 4 to 7, c = 2, 4, 7 | 11, 8.8, 9.0 | not run |
| recurrence of the differences, 4 to 7 | 8.3 | not run |
| index from 3 to 7, c = 1 | 0.35 | walks: next step 0.35, 0.58, 0.75, 1.1, 2.6, 38 |
| index from 3 to 7, c = 2 | 1.1 | not run |

- A start for 7 with a first step of 0.34 does converge.
- Pseudo-arclength along s(t) = lam s(start) from the 3 to 7 start turned back at lam 0.47 after 14 steps. The control,
  7 from a start with first step 13, only reached lam 0.79 in 25 steps. So the method is not validated.
- kf 7, and quotients extrapolated from 4 to 7, walked too.

**The 3 to 7, c = 1 start run again with the fixed `ladder_reduce.py`** (kf 5, Newton approach, `logs/s8h.log`): the
walk takes points, with the next step growing 0.35, 0.58, 1.0, 1.5, 3.6, 7.4, 31, 120, and ends with "no shorter next
step". Δ went from 1.63095 to 1.63233. No zero.

## The fault in ladder_reduce.py

`at()` carried s as two doubles and never renormalized them. `stage()` took the Newton step, |s| and |F| from the first
alone. A shifted start printed |s| 3.8e-40 while 1.2e-30 sat in the second part, with Δ off by 1.7e-8. After the fix,
the stored states restarted with no shift (`hp/data/ladder_8up_restart.csv`):

| state | change of Δ |
|---|---|
| 7, D 74, kf 11, four states | -1.3e-7 to +4.2e-7 |
| 3, 4, 5, 6 at D 74, 6 at D 46 and D 50, 7 at kf 9 | 1.3e-11 or less |

The four kf 11 states of 7 now agree in pairs: 7e-15 at `ks` 400, 1.1e-12 at `ks` 500. The pairs differ by 6.6e-6,
which is the horizon series. `ks` 600 moves the `ks` 500 value by 1.4e-13.

## hmob at M 48

Max |F| of the horizon block at one resampled state of 7, D 74 (`logs/hmobt.log`). **Use `hmob` 0 or 4 for every M 48
run.**

| M | hmob | ks 400 | ks 600 |
|---|---|---|---|
| 48 | 0, 4 | 3.0e-10 | 3.0e-10 |
| 48 | 8 | 2.9 | 33 |
| 48 | 16 | 4.6e15 | 9.6e24 |
| 32 | 0, 4, 8, 16 | 2.8e-15 | 2.8e-15 |

## Commits

- `285aa4b02` ladder_8up_start: cut the states to shared nodes before index
- `275112b30` ladder_8up_start: drop it, ladder_start index cuts the nodes now
- `25b9e7581` ladder_8up_table: table the solutions from the seventh up, with checks
- `b6bf0609f` ladder_8up_c: choose the c of x = 1/(n + c) by left-out misfit
- `7686b2b08` ladder_8up_c: score c on chosen left-out states
- `4e751166f` ladder_8up: fit the tail quotients and re-solve a state with its tail
- `20e95898f` ladder_8up: follow the reduced system past folds by arclength
- `937fc47c5` ladder_8up: tabulate the sixth and seventh solutions at D 74
- `54442fc34` ladder_8up: give a stage's point 80 Newton iterations in the re-solve
- `95ec3853a` ladder_8up: table Delta and harmonics of pairs of stored states
- `21db398f5` ladder_8up: restart the solved states and retake their table
- `71a01ba7c` ladder_8up: add the M 48 state of the sixth solution at D 50 to the restarts
- `633c7dc7d` ladder_8up: table the grid's effect on the sixth solution at D 50 and 59
- `84ff5c457` ladder_8up: add the fifth solution at D 74 to the grid table
- `9fb3e27ac` ladder_8up: add the sixth solution at D 50 on M 64 to the grid table
- `0f0ff3413` ladder_8up: add a Newton iteration for a near double root
- `35773a9b4` ladder_8up: keep the side of the near double root by sign
- `ea73dd746` ladder_8up: take a side only where Newton's step goes back
- `fdbe66297` ladder_8up: table the residual of M 32 states on M 48 by harmonic
- `fff0f3fa1` ladder_8up: solve the whole tied system under a stop rule
- `77bea3a38` ladder_8up: march a solution up in D with no harmonic held
- `b05de09fe` ladder_8up: build the march's predictor up from the first step
- `a42b8150a` ladder_8up: give each D of the march 16 Newton steps
- `b254c5f88` ladder_8up: stop the march's floor test above its bound
- `02d68c31f` ladder_8up: test the near double root rule, planted and by side
- `9f0274e40` ladder_8up: table the march of the sixth solution on M 48
- `fc9bed9aa` ladder_8up: keep the march's step where Newton needs a few more steps
- `ba50bc946` ladder_8up: let the march's step growth be given
- `1d331486f` ladder_8up: tie a marched state to its own ratios
- `aab568f1c` ladder_8up: add the march of the sixth solution to D 63
- `b94ba1314` ladder_8up: end the march's Newton at its bar, take a higher degree
- `43e502ad7` ladder_8up: find where a state's ties meet its own ratios
- `443ef6d88` ladder_8up: add the march of the sixth solution to D 74
- `373c395d5` ladder_8up: try two direct starts for the seventh solution on M 48
- `6cfc0b339` ladder_8up: give the march to new ties its steps, and keep its states
- `d7e682ff6` ladder_8up: tie each marched state to its own ratios
- `029ce3adb` ladder_8up: ask the march's later steps to halve, not to shrink tenfold
- `277f2f6ec` ladder_8up: choose the march's step from the predictor's own points
- `ef2f890c7` ladder_8up: add the own-tied rows to the march table and its check
- `73806a17b` ladder_8up: stop the march's first solve early where it is tied again
- `bb09fe985` ladder_8up: take the state's Newton step before reading its quotients
- `1fc2a6f77` ladder_8up: solve the march's middle points to 1e-26, the end to 1e-31
- `20a0efc47` docs: refresh the folder list for the ladder_8up files
- `c0a6c1e00` ladder_8up: extrapolate the own-tied sixth solution to D 74
- `6320ee89f` docs: refresh the folder list for ladder_8up_march74.py

## Commands

Run from `hp/` with the venv `venv-forms-rate`; `run/<name>.cmd` in the raw folder holds each full command,
`logs/<name>.log` its output.

| command | exit | decisive line |
|---|---|---|
| `ladder_8up_march_table.py --check` | 0 | each inner Δ of the first-tie and own-tied rows lies on its neighbors' polynomial: ok |
| `ladder_8up_march_table.py --check --mutate=delta` | 1 | FAIL, 1e-5 off |
| `ladder_8up_ties.py states/own63b/at_ties.npz --before=states/boot6/D63.0.npz` | 0 | Jacobian Δ moved -1.15767e-6, states -1.14305e-6: ok |
| the same with `--mutate=sign` | 1 | u off by 2.0: FAIL |
| `ladder_8up_double_test.py sign ...` (`sg`) | 1 | sign kept, none: FAIL (not decided, see above) |
| `diag_tests.py planted 1e-17 ...` (`pl17`) | 0 | the rule 9 steps, plain over 14: ok |
| `ladder_8up_march.py states/march1c ... --to=74.000001` (`mc1c`, solution 1) | 0 | \|F\| 3.6e-63 |
| `ladder_8up_march.py` on solution 1 to D 74.25 (`bt1`) | 0 | 5 solves, \|F\| 6.2e-55 |
| `ladder_8up_full.py grid/m48_6_59b.npz ...` (`x59`) | 0 | \|F\| 3.0e-36 |
| `ladder_8up_full.py grid/h0_6_74.npz ...` (`w6`) | 1 | not solved: no floor within the rule |
| `ladder_8up_seven.py ...` (`s74`) | 1 | padded no step; index first step 0.227 |
| `ladder_reduce.py states/geo/g1.npz ...` (`ctlg1`, control for 7 on M 32) | 0 | SOLVED, \|F\| 4.5e-42 |
| `ladder_8up_march74.py` | 0 | the last own point predicted within 4e-8: ok |
| `ladder_8up_march74.py --mutate=delta` | 1 | FAIL |

From the root, all exit 0: `wrap_prose.py --since origin/wip/i1326-curve`, `proof_status_lint.py`, `check_links.py`,
`check_csv_makers.py`, `make_doc_index.py check`, and `check_la_sites.py` in `solver/proof` (0 left). The D 63 check of
`ladder_8up_ties.py` was run again with the final code (`logs/ck63n.log`): the same, exit 0, and its mutation exit 1.

## Not done

- Solution 8 at any D, and 9 and 10.
- 6 at D 74 on M 48 with its own ties: extrapolated only. 7 on M 48 at any D.
- The centre series at kc 260 against 520 on the near double root.
- The stall of the plain run at 1.7e-20 was not reproduced from its own route.
- Solution 7 at kf 13.
- The checks the task asks of a new solution: there is none.

## Wrong in the notes or tools

- The leave-one-out check of the quotients misses its 1e-3 bar for 7 predicted from 3 to 6 and from 4 to 6 at c = 1.
- A start's whole-state misfit does not rank starts: c = 7 has an eighth of the misfit of c = 1 and a first step 38
  times as large (7 from 4 to 6).
- `ladder_reduce.py` at M 48: its 25 Newton iterations are too few for a point, and its walk on s assumes one root.

## Proposed findings row

Numerical evidence: on M 32 the sixth echoing solution's Δ is off by -8.8e-4 at D 50 and +2.6e-4 at D 59 (M 64 agrees
with M 48 to 2.0e-8). On M 48 it is solved with its own tail ratios from D 63 to 71.8; near double roots near the
horizon limit Newton's radius to 3e-9. The seventh is not solved on M 48; the eighth was not found.

## Proposed issue comment

Solution 8 near D 46 is not solved, and 9 and 10 were not tried.

Solution 6 is now solved on M 48, tied to its own tail ratios, from D 63 to 71.84. Extrapolated to D 74,
Δ = 1.635922292 ± 7.0e-8; M 32 is 4.7e-05 above that.

Solution 7 is not solved on M 48, so it stays an M 32 result.
