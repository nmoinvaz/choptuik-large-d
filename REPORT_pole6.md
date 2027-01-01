# The reversal at the center in solution 6, and the panels for a paper (#1326)

## Verdict

Solution 6 has the center residue 1/sqrt(D - 1) (D 4 to 7, largest difference 7.3e-4, at D 4), and on the past light
cone each higher solution from 1 to 6 reverses closer to the exact one. The paper's claim holds for solutions 4 to 6,
not for 1 to 3: 4 to 6 keep within 0.6 % of the exact curve's largest rate up to D 5.5 and 3.7 % up to D 8.
All of it is numerical evidence.

| solution | states | D | largest departure | first over 1 % | over 3 % | over 10 % |
|---|---|---|---|---|---|---|
| 1 | 12 | 3.3 to 8 | 65.9 % | all D | all D | all D |
| 2 | 14 | 3.2975 to 7 | 11.8 % | all D | all D | D 7 |
| 3 | 44 | 3.2 to 7.9 | 5.4 % | D <= 3.45 and D >= 4.4 | D 6.4 | none |
| 4 | 31 | 3.35 to 8 | 3.6 % | D 6 | D 8 | none |
| 5 | 25 | 4 to 8 | 2.5 % | D 6.5 | none | none |
| 6 | 6 | 4 to 8 | 1.7 % | D 8 | none | none |

Sentence for the paper: "At the solved states from D = 3.35 to 5.5, solutions 4, 5 and 6 reverse along the exact
solution to within 0.6 % of its largest rate, with no fitted number, and to within 3.7 % up to D = 8."

Not "from D 3.2": no solution above 3 is solved below D 3.35. Solution 3 is 1.1 to 1.3 % off from D 3.2 to 3.35.

## Forecasts

| forecast | result |
|---|---|
| F1: residue within 1e-3 (85 %) | held on the finest grid (7.3e-4); coarser D 4 grids miss by up to 6.7e-3 |
| F2: K within 0.6 % of solutions 2 to 5 (75 %) | held: 0.33 %, at D 7 against solution 3 |
| F3: area within 1e-5 at D 4 (80 %) | held: -6.7e-6 on all three grids |
| F4: the reader agrees with the other program to 1e-4 | failed for the residue at D 4 (1.2e-2); held for delta |

F4's cause: the flow grids at D 4 do not resolve the high harmonics (note, section 1).

## Commits

Branch `wip/i1326-pole6`, from origin/main.

| commit | title |
|---|---|
| 5c48e18d3 | newmath: read the center's singularity from flow states |
| 07cb51931 | newmath: compare each solution's reversal with the exact one |
| 6d2b2c4dd | newmath: add solution 6's third grid at D 5 |
| d08eeb678 | notes: add solution 6 at the center and the reversal departures |
| e848878e1 | notes: list the solution 6 note in the index |
| d3588d909 | notes: name the raw folder of the solution 6 runs |
| 96f40d186 | notes: say where solution 3 passes 1 % and which pairs were compared |
| 9877bd3fa | notes: credit the earlier areas and rate misses |

- Note: `notes/CENTER_POLE_SIXTH.md`.
- Graphs: `solver/newmath/reversal_panels.svg`, `solver/newmath/reversal_departure.svg`.
- Raw: `choptuik-large-d-raw2`, folder `I1326-pole6-m3`, at 557866a3.

## Commands

From a fresh extraction of raw c88f06e8e and raw2 e9c09059b. `cps` is `solver/newmath/center_pole_sixth.py`, `rp` is
`solver/newmath/reversal_panels.py`.

| command | exit | decisive line |
|---|---|---|
| `cps read` | 0 | 25 rows, CSV unchanged |
| `cps known` | 0 | 8 PASS, delta within 2.2e-5 of itself |
| `cps known --mutate=clock` | 1 | no reading |
| `cps residue` | 1 | D 4: +1.2e-2 (solution 4, grid 1); D 6.25 and 7: 6.6e-5 |
| `cps residue --mutate=clock` | 1 | no reading |
| `cps tails` | 0 | 4 PASS |
| `cps tails --mutate=clock` | 1 | harmonics off by 1.0 |
| `cps score` | 0 | F1, F2, F3 PASS |
| `cps score --mutate=dim`, `s_n`, `k` | 1 | F1 7.7e-2, F3 -4.46e-1, F2 1.24 % |
| `rp states` | 0 | identity 1.1e-11 on 34 flow states; 149 states |
| `rp states --mutate=dim` | 1 | identity 2.1e-1 |
| `rp check` | 0 | 11 states of reversal_speed.csv within 4.9e-5; 17 states of both programs |
| `rp check --mutate=shift`, `swap` | 1 | FAIL |
| `rp plot --check` | 0 | both graphs match |
| `rp plot --check --mutate=stale` | 1 | FAIL |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py check` | 0 | pass |
| `check_csv_makers.py` | 0 | 1499 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

The mutations were run once on the first pass, on the same code and data. The rerun covers the commands without them.

## Not done, and limits

- The two `git clone` commands of the note were not run. The rerun read the same two commits by `git archive`.
- Solution 5 at D 4 is not in both programs, as the task supposed: the other program has it from D 6. The known cases
  are solutions 3 and 4 at D 4 and solution 5 at D 6.25 and 7.
- No center reading of solution 6 at D 8.
- Nothing past D 8, and no statement about the limit in the solution number.
- The task message asks both for a `running` label with a "started" comment and for no comment on any issue. I
  followed the second: neither was done.

## Wrong in the notes

Nothing found. The figures of REVERSAL_FORMULA.md section 3 (0.147, 0.014, 0.002, and 0.85) and of F1426 agree.

## Proposed findings row

numerical evidence:

> At D 3.2 to 8, on the past light cone, each higher echoing solution (1 to 6) reverses closer to the exact
> dg/dtau = (1 - g^2)(sqrt(D - 1) + g) (45 pairs, none reversed). Of its largest rate, 4 to 6 keep within 0.6 % to
> D 5.5 and 3.7 % to D 8, 3 within 5.4 %; 2 misses by 6 to 12 %, 1 by 40 to 66 %. Solution 6 has the center residue
> 1/sqrt(D - 1).

## Relations rows

| id | verdict | new wording |
|---|---|---|
| R068 | confirms | none; area of solution 6 at D 4 within 6.7e-6 (already in F1426) |
| R069 | sharpens | domain "solutions 1 to 6, D 3.2 to 8"; add to how_well: "the rate misses less with each solution at every D (45 pairs); 4 to 6 within 0.6 % of the largest rate to D 5.5, 3.7 % to D 8; from D 5.3 the miss of 3 to 6 grows with D" |
| R088 | extends | domain "solutions 1 to 6"; solution 6, D 4 to 7, within 7.3e-4 |
| R091 | extends | domain "solutions 2 to 6"; solution 6 within 0.33 % of 2 to 5 |

No new row.

## Proposed issue comment

> Solution 6 at the center: the residue is 1/sqrt(D - 1) from D 4 to 7 (largest difference 7.3e-4, at D 4), and K is
> within 0.33 % of solutions 2 to 5. On the past light cone each higher solution reverses closer to the exact one.
> Solutions 4 to 6 keep within 0.6 % of its largest rate up to D 5.5 and 3.7 % up to D 8. Solutions 1 and 2 do not
> follow it (40 to 66 %, 6 to 12 %). Numerical evidence. Note: notes/CENTER_POLE_SIXTH.md.
