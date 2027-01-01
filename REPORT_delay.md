# Report: the delay of the strongest gravity (#1326, task delay)

Branch `wip/i1326-delay` from origin/main 326921d5. Raw folder `I1326-delay-dh370` (raw-data repository, f10a7491).
Written 2027-01-01 16:55 UTC, about 1 h 20 min into the 5 h cap.

## Verdict

No lead derives the lag. With nothing fitted, none of the three leads is within the 0.05 bar at D 3.5, 4, 5 and 6, and the
constants of the exact reversal (my lead 4) fail too (*numerical evidence*). What the lag depends on is D only: at one D it
agrees within 0.3 to 1.4 % between solutions 3 to 6, while h differs by 23 to 66 % and F max by 5 to 15 %.

The lead-1 time is also not an independent check: it restates the lag through another measured time (the time of F's maximum),
and it is the wrong time. The lag's meaning in space: at the peak the exact shell is at 1/312, 1/121, 1/40 and 1/27 of the core
radius at D 3.5, 4, 5, 6.

## Commits (on `wip/i1326-delay`)

| commit | what |
| :-- | :-- |
| 5d4ae298d | newmath: add delay_core.py, three leads for the delay of the strongest gravity |
| 54806989e | newmath: add delay_core.csv rows and the score table of delay_core.py |
| fb8d0dbe6 | newmath: skip runs off the grid in delay_core iso, rerun ray and iso |
| 4326ca3fc | notes: add DELAY_FORMULA.md, three leads for the delay tried and missed |
| afd387c6f | notes: wrap DELAY_FORMULA.md prose at 120 |
| 9d217d15e | newmath: correct the family maximum in DELAY_FORMULA.md, rates to 80 |

`REPORT_delay.md` is in a last commit of its own.

## Commands and exit codes

All from the worktree root with `/home/nathan/Source/venv-1326k/bin/python`. Log: raw folder `ev/controls.txt`.

| command (`solver/newmath/delay_core.py ...`) | exit | meaning |
| :-- | :-- | :-- |
| `check` | 0 | self-similar family ends on 1/n at D 3.5 to 6; planted ray in a constant gb/g1 equals ln(c/(c−X0)) |
| `check --tab=DIR` | 0 | also F max against `reversal_core.csv` max_after: +1.8, +0.7, +0.4, +0.4 % (bar 3 %) |
| `check --mutate=n` | 1 | n shifted by 0.1 |
| `check --mutate=sign` | 1 | ray with gb/g1 sign flipped |
| `check --tab=DIR --mutate=scale` | 1 | F scaled by 1.05 (+5.4 to +6.9 %) |
| `family`, `events`, `ray`, `iso`, `score` | 0 | write `delay_core.csv` (465 rows), tables in `ev/*.log` |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py write` then `check`, `check_csv_makers.py`, `check_la_sites.py` | 0 | after the last commit |

The first `check` run failed: the planted ray's tail was linear (xe/(tail−xe)) and the exact one is logarithmic. The tail is
now ln(tail/(tail−xe)). The first log is `ev/controls_first.txt`.

The family maximum was first quoted as a supremum of 0.5427 at D 4 from rates up to 6. Rates to 80 give 0.5436, and the
claim "measured peak above the family at every D" held only at D 3.5 and 4. Corrected in 9d217d15e.

## Forecast scored

| forecast | result |
| :-- | :-- |
| lead 1 reduction only, peak near the minimum of F within 0.1 | reduction only: right. The peak is near F's maximum, not its minimum, and 0.01 to 0.33 before it (wrong detail) |
| lead 2 cannot give a delay | it gives one, with a free distance L; its lag falls from 1.4 to 0.9 with L at D 4. Fails as forecast, for another reason |
| lead 3 wrong size "by an order" | wrong by a factor 3 to 4, growing with D (3.0 at D 4, 4.1 at D 6). My "100 core radii" estimate was wrong: the core is about r_c and the shell about 3.6 core radii away |
| lead 4 fails at D 5 and 6 | w misses +0.198, +0.033, −0.133, −0.293 at D 3.5, 4, 5, 6: fails at D 3.5, 5, 6 |
| most likely: failed leads plus a narrowed statement of what the delay depends on | as forecast |

## Results

| D | lag (mean of s3 to 6) | lead 1: F max − arrival | lead 2, L = 1.15 / 1.5 / 2 | lead 3: ray to the center | w |
| :-- | :-- | :-- | :-- | :-- | :-- |
| 3.5 | 1.2929 | 1.35 | 1.99 / 1.48 / 0.97 | 0.62 (unreliable) | 1.491 |
| 4 | 1.2840 | 1.30 to 1.43 | 1.09 / 1.03 / 0.91 | 3.81 to 3.82 | 1.317 |
| 5 | 1.2318 | 1.48 to 1.49 | 1.16 / 1.06 / 1.00 | 4.26 to 4.28 | 1.099 |
| 6 | 1.2553 | 1.57 to 1.59 | 1.56 / 1.26 / 1.18 | 4.95 to 5.32 | 0.962 |

The ± here is the range over solutions, not an error bar. Lead 1 is the time from the shell's arrival at the core to the
maximum of the center's rate F (flat-core relation, F = T/r_c), lead 2 the isolated bounce of `center_flip`, lead 3 the
clock of the ingoing ray from the shell's place at arrival to the center.

## What is not done

- The equation of the lag. It needs the core's deviation from the regular self-similar family near the peak; the measured C
  at the peak is above the family's largest C (rate 80) at D 3.5 and 4 only (0.7397 vs 0.7328, 0.5476 vs 0.5436); at D 5 and 6 it is below (0.3462 vs 0.3479, 0.2518 vs 0.2544).
- D 3.5 and D 7 rays (X_core at or under the table's floor 2.5e-3; no convergence at D 7), one D 3.5 state only for lead 1.
- The D 7 lags (1.26 to 1.52, disagree between solutions; R238 already flags it).
- No independent second implementation of F: my F and `reversal_core.csv` share the tables and the flat-core relation.
  Family C_max uses `reversal_core.orbit`, so it shares the ODE.

## Wrong in the notes

Nothing found wrong. One thing is unclear: R238 says the delay "equals arrival of the reversal at the core", but the lag
is defined as the delay minus that arrival, so the equality is the statement that this lag is the same for all solutions at
a D, which it is, and the lag itself is not zero (1.22 to 1.29).

## Proposed findings row (≤400 chars)

F689: the delay of the strongest gravity (lag 1.29, 1.28, 1.23, 1.26 at D 3.5, 4, 5, 6) has no formula from the light-ray time to the center (3.0 to 4.1 × the lag), the center's F turnaround (misses +0.06 to +0.33) or the isolated bounce (free distance); it depends on D only (1.4 % over solutions 3 to 6, h differs 23 to 66 %). Numerical evidence; raw I1326-delay-dh370.

## Proposed issue comment

The delay lag of R238 was tried with three leads and nothing fitted: the ray from the shell to the center takes 3.0 to 4.1 times the lag, the center's rate F peaks 0.10 to 0.33 after the strongest gravity, and the isolated bounce has a free distance. None reaches the lag within 0.05. The lag depends on D only. `notes/DELAY_FORMULA.md`, `solver/newmath/delay_core.py`.

## Relations

| row | proposal |
| :-- | :-- |
| R238 | unchanged; add "depends on D only: h differs by 23 to 66 % between solutions at one D, the lag by at most 1.4 %" and point to DELAY_FORMULA.md |
| R096 | unchanged; add that the measured peak C of the core exceeds the largest C of the self-similar family at D 3.5 and 4 (0.7397 vs 0.7328; 0.5476 vs 0.5436), so there the family alone does not give the peak; at D 5 and 6 it does not exceed it |
| new | the exact shell is at exp(−lag e^w) of the core radius at the peak: 1/312, 1/121, 1/40, 1/27 at D 3.5, 4, 5, 6 (derived from the definition of the lag) |
