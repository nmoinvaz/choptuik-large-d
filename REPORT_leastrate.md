# leastrate (#1326)

**Verdict.** Statement 5 is corrected. Neighbors k and k + 1 cross once each for k = 2 to 7, and the common value is not
one number. No link with rest ends, period steps or light rings was found. Results are computed.

| k, k+1 | D | ± (interpolation) | least rate |
|---|---|---|---|
| 2, 3 | 10.09 | 0.012 | 1.350 |
| 3, 4 | 11.42 | 0.020 | 1.316 |
| 4, 5 | 12.49 | 0.0002 | 1.297 |
| 5, 6 | 13.44 | 0.041 | 1.286 |
| 6, 7 | 14.33 | 0.033 | 1.277 |
| 7, 8 | 15.28 | 0.045 | 1.271 |

- Statement 5: D 3.3 to 9 solutions 4 to 7 change by 5.6, 3.6, 2.9, 2.4 %; to D 20 by 22.5, 15.0, 10.2, 6.9 %.
- D 9 and below the higher solution is the slower (177 of 177), D 15 to 20 the faster (18 of 18).
- At D 20, solutions 7 to 11 carried on in k give 1.259 ± 0.003 (three forms). Other starts give 1.248 to 1.285. Not a
  D = infinity limit: the least rate still falls with D there.
- The task text said they nearly meet near D 12 to 13 at 1.29 to 1.31. The crossings run to D 14.3 (6-7) and 15.3
  (7-8), down to 1.277 and 1.271.
- 8-9, 9-10, 10-11 cannot be read: solutions 9 to 11 are solved from D 19.

## Commits (wip/i1326-leastrate, from merge/batch478)

- 3ee0e3146 forecast
- 20fa2ee96 statement 5, center_least.py, crossings
- e1c8e6db0, 701b499c8 note index (e1c8e6db0 also adds rows the base lacked)
- a7c7778ee cite the fine-grid state
- raw3 02bf2be, folder I1326-rpi5-leastrate

## Commands

| command (solver/newmath) | exit | decisive line |
|---|---|---|
| center_least.py check | 0 | one crossing each for k = 2 to 7 |
| center_least.py check --mutate=middle | 1 | 4-5 at D 12.40, quoted 12.49 |
| center_least.py check --mutate=coarse | 1 | 2-3 cross three times |
| center_least.py check --mutate=log | 1 | forms give 1.32 to 3.34 |
| center_ringing.py check | 0 | all five statements |
| center_ringing.py check --mutate=unit, rate, beta, sign, unused | 1 | each |
| center_ringing.py rate --mutate=unused | 1 | 390 points, bar 389 |
| center_ringing.py rate --mutate=middle | 1 | at D 3.999, 4.12, 5.808, quoted 12.49 13.45 14.33 |
| center_ringing.py plot --check | 0 | picture is that of the CSV |

wrap_prose, proof_status_lint, check_links, make_doc_index check, check_csv_makers, check_la_sites: exit 0.

## Forecast score

- Part 1: counts missed (412 and 259 written, 389 and 258 found: the count as written held unconverged rows). Ranges and
  D 20 values held. Crossings 4-5 and 5-6 held, 6-7 missed (D 14.33, 1.277).
- Part 2: one crossing each held; "under 1 per step" missed at one step (1.08). Falling value and no link held. The
  limit 1.259 misses 1.26 to 1.27 by 0.001.
- D 8.5 solve: held (1.4237, share 0.505).

## Wrong in the accepted table

`center_course_table.csv`, solution 2 at D 8.5, is a state on a grid of n0 = 14: F_least 1.3691, and 1.4237 on n0 = 26.
It passes the unconverged rule (off 2.0e-7). My earlier statement that the table has no jumps but those of coarse D
spacing was wrong. The table is not changed; `center_least.py` leaves the row out by name. The other used flow rows are
on grids of n0 20 or more. Fix: put the fine state into the table and drop the exception.

## Not done

- No D = infinity limit.
- The table's row is not replaced, and CENTER_COURSE_DATA.md's fits were not rerun without it.
- Python is out-checks2's venv, since venv-choptuik lacks numpy.

## Proposed findings row

Numerical evidence: neighboring solutions k, k+1 (k = 2 to 7) have the same least rate of a rest at D 10.09, 11.42,
12.49, 13.44, 14.33, 15.28, where it falls from 1.350 to 1.271. No link with rest ends, period steps or light rings.
Below the crossing the higher solution is the slower, above it the faster. At D 20 the least rate levels off in k near
1.26.

## Proposed relations.csv rows (no ids)

R251, R246 and R080 are unchanged.

```
Reversals and rests,D where neighbors have the same least rate of a rest,solution number k,"Solutions k and k + 1 cross once for k = 2 to 7, at D 10.09 to 15.28, about one unit of D per step. The common value falls from 1.350 to 1.271.",law,numerical evidence,"solutions 2 to 8, D 3.2 to 20","interpolation spread 0.05 in D or less; 7 and 8 across a step of 3.9 in D",,,notes/CENTER_RINGING.md,yes
Reversals and rests,D where neighbors have the same least rate of a rest,D where the rests end,"No link: the rests end 3.4 to 14 higher in D, further off as k grows. Equal period steps and the ends of the light rings are at other D too.",none,refuted,solutions 3 to 7,the forecast of no link held,F1529,,notes/CENTER_RINGING.md,yes
Reversals and rests,least rate of a rest at D = 20,solution number k,"Rises with k from 1.162 (4) to 1.251 (11) and levels off near 1.259.",law,numerical evidence,"solutions 4 to 11, D 20","± 0.003 over three forms from solution 7; 1.248 to 1.285 with the first solution",,,notes/CENTER_RINGING.md,yes
```

## Proposed issue comment

The least rate of a rest is nearly flat in D only to D 9 (solutions 4 to 7 change by 2.4 to 5.6 %); up to D 20 it
falls by 7 to 22 %. Neighbors k, k + 1 (k = 2 to 7) have the same least rate once, at D 10.1 to 15.3, where it falls
with k from 1.350 to 1.271; above that D the higher solution is the faster. No link with where the rests end, with
equal period steps or with light rings. See notes/CENTER_RINGING.md.
