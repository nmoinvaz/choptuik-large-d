# Report: rtshoot at large D (#1328), dh610, 2026-12-25

**Verdict.** RT's solver now walks from its own solutions at D 4, 6 and 10 to D 130, and reaches D 140 by a loop over
two grids, with Δ inside 1e−12 of hp/data/delta_all.csv at every D (1.1e−16 at D 100, 2.5e−14 at D 130, 2.6e−13 at D
140). It does not reach D 250 or 1000: with the last node at ξ 0.9 the rounding left in the equations, 1e−55, over
`mu`'s own singular value, 2e−53, no longer fixes Δ at D 140, and past it the loop's start is too far off.

**D 140, by the loop.** One weak step on a grid ending at ξ 0.8, then the strong directions solved on the one ending at
0.9, 5 to 8 min a round. Δ − table goes from 7.2e−10 to −9.0e−11, −2.6e−12, −2.15e−12 and −2.6e−13 in four rounds, as
`mu`, then harmonics 0.5 and 1.5, then 2.5 of d4(0) are solved. Harmonics from 3.5 up are the predictor's. The solve
does not know its own error: it said SOLVED at −9.0e−11 too, so the table is what shows the goal is met.

**D 150 did not start.** Its strong solve from the prediction stood 2.3e−7 off at step 4 and I stopped it by hand (my
forecast called 1e−8 a failure).

**D 145 is not at the goal.** Its strong solve ends 4.0e−9 off; two rounds of the loop give −2.8e−10 and −6.6e−11. Still
falling when the time ran out. D 170 was not tried.

## What was asked

| asked | result |
|---|---|
| Solved at D 30, 40, 100 | yes, Δ within 1e−12 of the table |
| D 250 and 1000 | no: the digits needed grow by 0.33 to 0.35 per unit of D (extrapolated: 91 at D 250, 320 to 350 at D 1000) |
| constraint falls with M | yes at D 40.02 (1.5e−15 at M 32, 4.6e−24 at M 48) and at D 100 (1.2e−16, 6.9e−24) |
| two M agree on Δ | yes, but at D 100 both carry the same predictor's weak part, so this confirms the constraint and not Δ |
| same root from a start moved by 1e−6 | at D 20.04 yes (3.3e−6 off, all digits back); at D 100 no: 1e−8 comes back, 1e−6 does not |
| below D 20 nothing worse | D 4, 6, 10 return every digit of rt_values.csv |

At D 100 from the mapped state, 33 directions still carry the start's own values, d4 at the center among them.

## Corrections to what I reported on the way

- "Form S has no such loss" was wrong. Form S's high harmonics are as weak; it holds them. Its low ones are not weak.
- "The last node at .7 gives no gain" was wrong. At D 20 and 40 I saw none; at D 100 the low harmonics gain 28 to 33
  digits, about 16 of them net of rounding.
- The first test of the series at the center moved d4(0) alone, off the light cone's regularity. It was withdrawn.
- The SOLVED line of rtshoot can be wrong: at D 140 it says SOLVED with |F| 9e−55 and Δ is 7.2e−10 off, because mu
  itself is left out. rt_large_D.py treats that run as a control that must fail. `--dirs` shows mu among the weak
  directions.

## Defects found

- Quad-double solves rounded D's constants to double-double (fixed in eqs.rs; it moved Δ by 5.7e−16 at D 40.02).
- hp/src/model.rs passes double-double parameters to its quad lanes (lines 657, 679, 776, 799). Not tested there.
- hp's pinned harmonics bias delta_all.csv by 1.6e−15 at D 40.02.
- notes/RT_FORMULATION.md 17.6 says the last node moved from .9 to .7 "lifts this wall: D 28 to 40 then solves". My runs
  at D 20 and 40 found no gain; at D 100 the low harmonics gain as it says. Not edited.
- Raw commit 6bd1b0d8b, mine, dropped 1379 rows of INDEX.md. Restored in 210ee52ed; pushraw.sh now refuses lost rows.
- `--slope` and `--fix` use central differences on the walk's nodes; `--perturb` gives NaN there. Not fixed.

## What failed, with the reason

| cure | reason |
|---|---|
| solve for harmonics up to 10 of 16 | what the cut leaves, over the smallest value, is 1e6 at D 30 |
| walk in double-double alone | Δ drifts by 1.8e−14 at D 42 to 5e−12 at D 54 |
| quad-double alone from a predicted start, D 23.83 | the start is too far for one cut |
| predictor in 1/D | misses by 1e−7 where D^−1/2 misses by 3e−9 |
| d4's last harmonics started at zero | off by 6e−15, constraint 1.4e−14 |
| rows on the series at the center or at the light cone | they separate no direction |
| one global series in RT's variables, D 100 | fails, or Δ 0.02 to 0.14 off |
| Moebius variable | saves a quarter of the orders, no digits |
| last node .7 or .8 alone at D 140 from the .9 state | the last panel multiplies the second-order error by 2e21 or 2e13 |
| Gundlach's form without pins, or releasing them jointly | the jump fails |
| RT from Gundlach's rough start, D 100 | a false root 3.7e−6 off, constraint 1.1e−11 |

## Forecasts scored in the last hours

| forecast | result |
|---|---|
| the walk ends near D 135 | right: 130 solves, 140 does not |
| D 140 within 3e−13 at .9 | wrong: 7.2e−10 |
| Δ inside 1e−15 up to D 122 | wrong: 1.5e−15 at 110, 7.9e−15 at 122 |
| D 140 solves at .7 | wrong |
| mu's singular value 1e−26 or above at .8, D 140 | right: it enters at the cut 1e−26 |
| D 140, one round of the loop: 1e−15 | wrong: −9.0e−11 |
| D 140, cut 1e−31: below 1e−12, then near 1e−14 | wrong: −2.6e−12, then −2.15e−12 |
| D 140, cut 1e−34: below 1e−13 | wrong: −2.6e−13, inside the goal of 1e−12 |
| D 150 fails if its first strong solve is more than 1e−8 off | it failed: 2.3e−7 |
| D 145: strong solve near 1e−8 off, round 1 about 1e−9, round 2 1e−10 or better | right: 4.0e−9, −2.8e−10, −6.6e−11 |
| D 130 at .8: below 1e−17 | wrong: 2.5e−14, as at .9. The miss is harmonic 2.5 of d4(0), first-order −3e−14 and −5e−14 |

## Commits (branch wip/i1328-rt-large-d, tip 602cd3f02 before this file)

- 602cd3f02 rtshoot: take D 145's rounds into the table
- 4e6273384 notes: the loop's rounds at D 140, 145 and 150
- 24a0e9811 rtshoot: read the loop at D 140 as a solve
- f84eb0518 notes: D 140 by a leap at 0.8 and a strong solve at 0.9
- da14af1e5 rtshoot: leave D 140's spoiled singular values out of the table
- f42904d07 notes: the singular values at D 130 with the last node at 0.8
- 5e2035cff rtshoot: name the CSV of form S's singular values in its script
- 289abf334 notes: the walk to D 130 and the benchmark against Gundlach's form
- c2fd38e0f rtshoot: list the weak directions by harmonic and last node
- b9d106b95 rtshoot: write the digits RT needs, and form S's weakest directions
- 5b8b68617 rtshoot: add timed runs against Gundlach's form
- 94376396a rtshoot: add svals --scaled and resid --cone

## Commands

| check | exit | line |
|---|---|---|
| `rt_large_D.py RAW/log --write` | 0 | PASS, 463 rows |
| the same, `--mutate=dirs`, `--mutate=ref` | 1, 1 | |
| `rt_vs_gundlach.py RAW --write` | 0 | three CSVs |
| the same, `--mutate=ref`, `--mutate=sigma` | 1, 1 | |
| `gundlach_sigma.py ... --k=31 --mutate=dd` | 1 | check 4.9e+01; at `--k=13` it does not fire (6.3e−28 is within double-double) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 263 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 53 results |
| `check_links.py` | 0 | 2314 links, 0 broken |
| `make_doc_index.py check` | 0 | pass, after `write` |
| `check_la_sites.py` in solver/proof | 0 | 3081 sites, 0 left |
| `check_csv_makers.py` | 0 | 497 CSVs |

RAW is folder I1328-large-dh610 of the raw-data repository. rt_vs_gundlach.py and gundlach_sigma.py need multidouble's
package (requirements-dd.txt).

## Not done

- D 145 to the goal. D 150, D 250 and D 1000. M 48 in quad-double at D 100 (jobs/after/60.sh, about 1 h): it would not
  have ended before 18:45.
- The harmonics of d4(0) from 3.5 up are the predictor's at D 100; no solve here checks those above 5.5.

## Next command

From out-1328d (a third round at D 145, 4.5 min): `T=4 ./lift2.sh 145 1e-33 1 st/n_145_c1_qd.rts d`.

## Proposed findings row

*Numerical evidence.* RT's shooting solver reaches D 130 from its own D 4, 6, 10 by Newton with the weak singular
directions held (cut lowered in stages): Δ 1.1e−16 off delta_all.csv at D 100, 2.5e−14 at D 130, 2.6e−13 at
D 140 by a loop over two grids (last nodes ξ 0.8 and 0.9).
The digits needed grow by 0.33 to 0.35 per unit of D with the last node at ξ 0.9. Gundlach's form at D 1000 takes 101 s
(3.0e−10). notes/RT_LARGE_D.md.

## Proposed issue comment

RT's solver now walks from its own solutions at D 4, 6 and 10 to D 130 at M 32. Δ − delta_all.csv: 1.7e−17 at D 30.5,
1.6e−15 at D 40, −1.1e−16 at D 100, 2.5e−14 at D 130. There the walk ends: the last node at ξ 0.9 loses 0.33 to 0.35
digits per unit of D, and quad-double runs out. A loop over grids ending at 0.8 and 0.9 gives D 140 to −2.6e−13. D 145
is at −6.6e−11 after two rounds, and D 150 did not start. Gundlach's form at D 100 takes 28 s against RT's 202 s, and at
D 1000 101 s for 3.0e−10, where RT has no start. The nearer last nodes, the digits needed and the failures are in
notes/RT_LARGE_D.md. Branch wip/i1328-rt-large-d.
