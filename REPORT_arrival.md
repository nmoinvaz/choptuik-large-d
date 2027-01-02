# arrival (#1326): how the center's rate arrives at the next reversal

Numerical evidence, computed from tracked tables. t is the time in ln T left before the next reversal, F the rate at
the center. The *fall* is the line of arcoth F over 0.15 to 0.6 of the rest, the *climb* F less the fall.

## Verdict

```
 F
 │ peak
 │  ╲          one curve at one D (solution 4 up); across D it does not collapse here
 │   ╲
 │    ╲___     one scale of time joins D 4.5 to 8 to D 4 here (t >= 0.5)
 │        ╲____________●______________  own fall (differs from rest to rest)
 │               least rate: where the one climb is as steep as the rest's own fall
 └──────────────────────────────────────── t, time left before the reversal
```

1. One curve at one D: from solution 4. F spreads 3.9, 1.7, 2.9, 4.3, 5.9 % at t = 0.3, 0.6, 1, 1.5, 2 (D 3.5 to 10).
   No climb of every solution reaches t = 3; over the whole rest they spread 32.8 % there. Units of l gain nothing.
2. Across D: no named scale fits from t = 0.3 (best named, n/2, misses 11.5 %; a free factor 10.9 %). From t = 0.5 a
   free factor joins D 4.5 to 8 to D 4 within 3.1 % (2(s - 1) 4.8 %). Against D 5 or 6 that needs t >= 0.8. Peaks of F
   differ (5.99 at D 3.5, 1.71 at D 8), so no scale of time alone joins them. Nothing happens at D 10.
3. Not one exponential strictly. Local rate 1.61 to 1.81 at t = 1 for D 3.4 to 6, 1.18 to 2.53 from t = 0.5 to 2. It
   does not follow the solution (0.08). A line holds ln(climb) within 0.1 over 1.9 units or more only up to D 4.05.
4. No fixed time (spread 15 to 43 %), share (13 to 53 %) or size (112 % or more at the worst D). Own fall plus the climb
   of the longest rest gives the least rate's time within 0.04 and F within 0.013 (solutions from 4, D 3.4 to 5).

Each statement with its windows: the table of item 1 for the climb alone over four line windows is 8.3, 7.6, 13.5,
32.2 % at t = 0.3 to 1.5, so the climb alone is within 5 % only with the base line, to t = 1.

What fails: solution 2; the peak across D; one exponential (short rests, D 8 and up, the drift); a fixed time, share or
size for the start. The test of item 4 fits each rest's own fall and does not predict the fall. It is a consequence of
item 1 and a straight fall, shown on the least rate; it is not a separate law.

## Commits (branch wip/i1326-arrival, base origin/merge/batch479 at 201b17071)

- 9ccbe87eb notes: forecast how the center's rate arrives at a reversal
- 12412aac2 notes: measure how the center's rate arrives at a reversal
- f6d388a1a notes: say where the arrival's bounds hold
- a2166e896 docs: count the new script in the folder list (SOFTWARE.md, generated: 306 to 307)
- a last commit with this file (to drop)

Files: notes/CENTER_ARRIVAL.md (60 lines), solver/newmath/center_arrival.py, .csv, .svg; generated lines in
notes/README.md and SOFTWARE.md.

## Commands, on a2166e896

From the root, `python3 solver/newmath/center_arrival.py <command>`:

| command | exit | decisive line |
|---|---|---|
| check | 0 | 38 ok, 0 FAIL |
| one --mutate=shift | 1 | F from solution 4: 19.3 where 3.9 is stated |
| scales --mutate=level | 1 | free factor from t = 0.3 against D 4: 12.1 for 10.9 |
| left --mutate=rate | 1 | rate at t = 1: 1.77 to 1.99 for 1.61 to 1.81 |
| begin --mutate=slope | 1 | time missed by 0.115 for 0.04 |
| planted --mutate=bent | 1 | planted rate 1.6 reads 1.99 |
| write, plot, plot --check | 0 | CSV and SVG come out byte for byte the same |

From the root, each exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`; and `check_la_sites.py` in solver/proof.

The bars in the script are the computed values to their last digit (regression bars). The forecast is separate.

## Forecast

Score in /home/nathan/Source/out-arrival/forecast.md. Half wrong: from solution 3 it is not within 5 % (4 is needed); l
is the worst scale, not the best; the late collapse across D was not forecast; the start is at no fixed time. Time: cap
5 h, about 40 min used.

## Deviation

Python: /home/nathan/Source/out-checks2/venv/bin/python, because venv-choptuik has no numpy. One process, one thread,
nice 10. No raw output folder (nothing outside the repository was produced), so no NEXT.md.

## Wrong in the notes

Nothing found.

## relations.csv

No row covers the climb. Related: R289, which stands and can be sharpened. New wording for R289: "Against the share of
half a period F at the center is nearly one curve in the middle of a rest, 15 to 60 %, and artanh(1/F) a straight line
there. The climb at the end of the rest is one curve against the time left, not against the share."

New rows (topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, graph, source, asked):

```
Center,rate of the field at the center before the next reversal,time left before it,From solution 4 on it is one curve at one D.,law,numerical evidence,"solutions 4 to 7, D 3.5 to 10, time left 0.3 to 2","F spreads 1.7 to 5.9 %; the climb over the fall to 5 % only up to 1 and with one line window",,,notes/CENTER_ARRIVAL.md,
Center,rate of the field before a reversal,dimension D,"One factor of time joins D 4.5 to 8 to D 4 away from the peak of the rate; at the peak none does.",equality,numerical evidence,"solution 5 (highest below it), D 4 to 8, time left 0.5 to 2","3.1 % with factors 1.29 1.61 1.90 2.19 at D 5 to 8; 2(s-1) misses 4.8 %; against D 5 or 6 only from 0.8",,,notes/CENTER_ARRIVAL.md,
Reversals and rests,least rate of the center in a rest,climb before the next reversal,"It sits where the climb, the same in every rest at one D, is as steep as the rest's own fall; at no fixed time or share.",equality,numerical evidence,"solutions 4 to 7, D 3.4 to 5; D 6 and 7 less well","time within 0.04 and F within 0.013 with the longest rest's climb; 0.05 and 0.076 at D 6, 7",,,notes/CENTER_ARRIVAL.md,
```

## Proposed findings row

Numerical evidence: before a reversal the center's rate is one curve at one D from solution 4 (F within 6 % to t = 2,
D 3.5 to 10). Across D one factor of time joins D 4.5 to 8 to D 4 within 3.1 % from t = 0.5, not at the peak. The least
rate sits where that climb is as steep as the rest's own fall (time off 0.04, D 3.4 to 5).

## Proposed issue comment

The climb of the center's rate before a reversal, from the stored solutions (numerical evidence):

- One curve at one D from solution 4 on (1.7 to 5.9 % from 0.3 to 2 units of ln T before it, D 3.5 to 10).
- Across D no named scale works near the peak. Away from it one factor of time joins D 4.5 to 8 to D 4 within 3.1 %.
- It is only roughly exponential: the rate is 1.6 to 1.8 one unit before the reversal and drifts elsewhere.
- It starts at no fixed time or share. The least rate sits where this one climb is as steep as the rest's own fall.

notes/CENTER_ARRIVAL.md has the tables, the picture and what fails.
