# tiltsteps (#1326): the step of h with the slowing of the center

## Verdict

```
rms miss of the step h(k+1) - h(k), D 3.2 to 4.95.  one # = 0.1 %

constant rate, as in the formula before     ################  1.64 %  (33 steps)
with b h of the solved rests                ######            0.64 %  (33 steps)
with b h calculated, nothing solved         ######            0.58 %  (29 steps, to D 4.9)
difference of the two calculated h          ###############################################  4.70 %  (same 29)
```

All numbers are computed. Status: numerical evidence.

1. **Your numbers come back.** 33 steps, 1.64 to 0.64 %. Over the five windows of period_tilt.py: 0.60 to 0.78 %.
2. **The ends' part is not small, and it is not the +0.15 %.** Read on the roots of period_tilt.csv it is -1.7 to
   +1.4 rad. Up to D 4.15 it falls at each of 19 steps (0.044 to 0.126 rad), which alone makes the step short
   (-1.19 % in the mean), while the miss there is long (+0.34 %). Above D 4.15 the reading scatters from -5.3 to
   +13.9 % and says nothing. It rests on roots whose own steps miss by 1.1 to 7.7 % rms, so it does not give the
   ends' part of the solved rests. The +0.15 % stays unexplained. It is also a cancellation: -0.23, +0.73, -0.14 % in
   D 3.15 to 3.55, 3.55 to 4.15, 4.15 to 4.95.
3. **Nothing solved goes in: 30 steps, rms 0.58 %** (29 up to D 4.9, each within 1.1 %). The formula on calculated b h
   is far better than the difference of the calculated h's themselves (4.70 %).
4. **D 5 to 5.7 is not the meeting of the two roots.** At D 5.6 the step that misses most (3 to 4, +2.27 %) has no part
   of its rest below sqrt(8/(10 - D)). From one solution to the next the share below grows while the miss falls.
   What goes with the miss is the rest's length: the lowest power reads the center 2 nu/R before the exponent's place,
   and R goes to 0 at D 5.765, so on a short rest it reads before the reversal, where the line does not apply.
   Correlation -0.97 on 10 steps. This is a correlation, not a proven cause.

## Commits

Branch wip/i1326-tiltsteps, from origin/wip/i1326-tilt (083b3c481).

- 69c5a3b3b newmath: add the slowing of the center to the step of h
- d12e174d8 newmath: test the sign of the ends' part in tilt_steps.py
- last: this report (drop it)

## Commands

From the root, `python3 solver/newmath/tilt_steps.py <command> --table=<center_course_table.csv>`. The table is on
origin/main and not on the tilt branch, so the runs read a copy of it. After a merge the default path is right.

| command | exit | decisive line |
|---|---|---|
| steps | 0 | rms 0.60 to 0.78 % on every window, constant rate 1.64 % |
| steps --mutate=wrongbh | 1 | 1.74 to 2.43 % |
| steps --mutate=halfturn | 1 | 49.41 to 49.65 % |
| ends | 0 | exponent() at b h 0 is the closed alpha within 2e-15; E falls at each of 19 steps |
| ends --mutate=wrongbh | 1 | the mean miss turns short, -1.75 % |
| ends --mutate=sign | 1 | closed alpha missed by 7 |
| calculated | 0 | 29 steps, rms 0.58 % against 1.67 % |
| calculated --mutate=wrongbh | 1 | 1.11 % |
| calculated --mutate=halfturn | 1 | 49.77 % |
| low | 0 | 3 PASS; correlation -0.97 |
| low --mutate=rate | 1 | 100 % of the rest below |
| low --mutate=noshift | 1 | correlation +0.71 |
| write --check | 0 | tilt_steps.csv is what write gives |

All at d12e174d8, logs in out-tiltsteps (all.log).

Repository checks at 69c5a3b3b, each exit 0: wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py,
make_doc_index.py check, check_csv_makers.py, solver/proof/check_la_sites.py.

## Bars changed after seeing results

- **ends:** the first bar asked for what I forecast (E changes little, mean of E alone under 0.5 %). It failed
  (ends.forecast-bar.log). The bar now states the sign of E's change up to D 4.15.
- **calculated:** the first bar ("better than a constant rate") passed under --mutate=wrongbh. Now: under 1 % and under
  half of the constant rate's.
- **low:** --mutate=rate halved the meeting rate at first and could not fail. It doubles it.

## Forecast (forecast.md, 14:30 UTC)

| # | forecast | result | score |
|---|---|---|---|
| 1 | 33 steps, 1.64 and 0.64 % | the same | held |
| 2 | \|E\| at most 0.5 rad, changes under 0.03, takes the miss toward 0 | up to 1.74 rad, 0.085 in the median, wrong sign | missed |
| 3 | about 30 steps, rms 1.2 % | 30 steps, 0.58 % | count held, rms missed |
| 4 | miss grows with the share of the rest below the meeting rate | no share below where it misses most | refuted |

## Deviations and limits

- Python: out-checks2/venv (venv-choptuik has no numpy).
- exponent() is nested in period_tilt.limit(), so the script takes its code object. Moving it to module level would be
  cleaner. That is for the owner of the tilt branch.
- The first ends run was too slow (the core's table at five D). I stopped my own process and kept the planted check at
  D 5 only.
- No raw output beyond logs, so no raw folder.
- Not done: the ends' part on solved rests, and a test that separates the cause in 4.

## In the notes

- Nothing found wrong. The task quotes 0.58 to 0.78 % over four windows. The five windows of period_tilt.py give 0.60
  to 0.78 %.
- PERIOD_TILT.md section 2 takes steps as differences of calculated h and finds them no better than a constant rate from
  D 3.7 on. The same b h in the step formula gives 0.58 %. Worth a line there.

## relations.csv

- **R291, sharpened.** Add to how_well: "the move away below D 4.3 is taken by the slowing of the center: rms 0.64 %
  on 33 steps, D 3.2 to 4.95".
- New rows, without id (topic, thing_a, thing_b, relation, kind, status, valid_for, how_well):

```
Echoing period,step h(k + 1) − h(k) of the half period,slowing b h of the center in a rest,"One more turn of the phase of the core's wave from one solution to the next, h′S′ − hS = 2π, with S read at b h of each solution. The ends' part is left out.",law,numerical evidence,"solutions 3 and up, D 3.2 to 4.95","rms 0.64 % on 33 steps with solved b h, 0.58 % on 29 with calculated b h; 1.64 % for a constant rate"
Echoing period,miss of the step at D 5 to 5.7,share of the rest below F = √(8/(10 − D)),The miss does not come from the part of the rest where the two roots of the center's wave have met.,none,refuted,"solutions 3 to 6, D 5 to 5.7","+2.27 % at D 5.6 with no part below"
```

## Proposed findings row (numerical evidence)

> The step of h with the center's slowing misses 0.64 % rms on 33 steps, D 3.2 to 4.95 (constant rate 1.64 %). With the
> slowing calculated, nothing solved goes in: 0.58 % on 29 steps. Numerical evidence.

## Proposed issue comment

The step h(k+1) − h(k) follows from one more turn of the core's wave, h′S′ − hS = 2π, with the center's slowing b h of
each solution in S. With b h from solved rests it misses 0.64 % rms on 33 steps from D 3.2 to 4.95, against 1.64 % for a
constant rate. With b h calculated from D alone it misses 0.58 % on 29 steps to D 4.9. The ends' part that the formula
drops does not explain its mean miss of +0.15 %. At D 5 to 5.7 the miss stays, and it goes with the short rests, not
with the rate at which the two roots of the center's wave meet (numerical evidence).
