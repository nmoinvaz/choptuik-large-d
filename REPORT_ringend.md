# Report: why light drifts out of solution 1 near D 3.46 (#1335)

Written 2026-12-30 03:40 UTC. Branch `wip/i1335-ringend`. Raw folder `I1335-ringend-dh170` (raw-data repository, commit eaa0d3c44).

## Verdict (numerical evidence)

The two rings of solution 1 are the two fixed points of a saddle-node of the half-echo map. They meet at D_end = 3.4627
(3.46246 to 3.46284 over five analytic fits: a spread over quantity and degree, not an error bar). Both traces go to +2,
det = 1, the separation goes as sqrt(D_end − D). A ray started on the last stable ring stays for a number of half echoes
that falls as (D − D_end)^(−0.270) (range −0.322 to −0.227): the area-preserving exponent −1/4, not −1/2.

The step-2 bar is **missed** by the map (+31.3 % at D 3.475, +32.1 % at D 3.5, bar 15 %). The flow forecast is within it
(+1.0 %, −4.7 %). Step 2b: the formula's ends are +13.4, +7.4, +4.5, +2.9, +2.1 % of the distance from D_end for l = 8 to 128
(bar a met); bar b (|Re λ difference| < 0.03) is missed at l = 8, 16, 32 and met at l = 64, 128. The controls fail.

Step 3: the identities hold to 1.2e-9. The need and the supply depend on the gauge and the weight and are smooth through
D_end. The end is the merger; the supply running out is **not** a cause, and no cause beyond the merger is claimed.

Step 4: solution 2's pair ends in a saddle-node at D_end = 3.74122 (range 3.74118 to 3.74123; four pairs D 3.73125 to
3.73925, none at D 3.74525 and 3.75). Its lower pair ends at 3.33827 (two rows). Solution 3 is not settled by the stored rows.

## Commits (the last commit is this report and is to be dropped; the branch tip without it is aff4f0a4d)

16 commits from `1f1cdf98a` to `aff4f0a4d` on `wip/i1335-ringend`: the tools (`ring_end.py`, `ring_end_waves.py`,
`plot_ring_end.py`), seven tracked CSV tables, `notes/RING_END.md`, and the solution 2 tables (`aff4f0a4d`).

## Commands and results

| Command | Exit | Decisive line |
|---|---|---|
| `ring_end.py track` (solution 1, four samplings) | 0 | det 1 to 1e-8; none at D 3.46455, 3.46689 (`r1/track_rt_c.log`) |
| `ring_end.py fit` D ≥ 3.39 / D ≥ 3.43 | 0 | D_end 3.46269 / 3.46266 (`r3/fit_lo3.39.log`, `fit_lo3.43.log`) |
| `ring_end.py planted`; with `--mutate=dissip`, `shift`, `traces` | pass; each FAILED | worst forecast error 5.4 %; mutations: 22.8 % and worse, or a failed check (`r2/planted_*.log`) |
| `ring_end.py rays --own` | 0 | own ray returns to 1e-6 at 20 returns (`r4/own_ok.log`) |
| `ring_end.py rays --own --mutate=start` | 1 | FAILED: the ring's own ray comes back to 1e-6 at 20 returns (`r4/own_mut.log`) |
| `ring_end.py score` | FAILED (as the result) | bar at D 3.475 and 3.5 against the map missed; exponent −0.270 (`r3/score.log`); `--mutate=exp` fails its exponent check |
| `ring_end.py margin`; `--mutate=shift` | all checks pass; FAILED | supply meets need of merged ring at D_end + 0.00885; mutation: margin −0.00900 |
| `ring_end_waves.py predict`; halve, nozp, flip mutations | bar a met; each MISSED | bar a +13.4 to +2.1 %; mutations at l = 8: +70 %, +181 %, nan (`r3/predict_*.txt`) |
| `rtshoot walk` (solution 2, `--top=1e-9`, M 96) | 0 | four states solved, 65 min (`r4/w4_walk.log.keep`) |
| `ring_end.py track` solution 2, four states | 0 | traces −1.371/+7.087 to +0.300/+4.034 |
| `ring_end.py track --scan=1` D 3.74525, 3.75 | 0 | `none` |
| `ring_end.py fit` solution 2 | 0 | D_end 3.74122 (6 estimates 3.74118 to 3.74123) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 399 files gained long prose lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3365 links, 0 broken |
| `make_doc_index.py write`, `check` | 0, 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 3215 sites, all exempt |
| `check_csv_makers.py` | 0 | 1033 tracked CSVs, 931 named by a script |

The fit for solution 2 has no mutation of its own; it runs the code that the planted check and its mutations cover. The
exit codes of the mutation rows other than `rays --own` are read from the logs' FAILED lines, not from a recorded status.

## Not done

- The step-2 map forecast misses its bar; the cause was not checked (cubic and higher terms).
- The l^(−1/2) offset of the wave formula is unexplained.
- The identities were computed in the polar gauge only at D 3.45.
- No second implementation of the return map.
- Solution 2: D_end rests on four pairs, the last 0.002 below the end; one second sampling (D 3.73925). The identities were not computed for it. The lower pair has two rows only.
- Solution 3 was not walked; its end is open, the forecast "another kind" is not supported and not refuted.
- No sampling closer than 0.002 to D_end for solution 2 (the walk took 65 minutes for four states against 20 forecast).

## Wrong in the notes (reported, not edited)

- `notes/LIGHT_RAYS_HIGHER.md` line 11: "Solution 1 ends between D = 3.3 and 3.5" and the table's "last D with a ring 3.3". Rings exist up to D 3.4622; the end is 3.4627.
- Its verdict: "ends between D = 3.73125 and D = 3.83125": solution 2's pair ends at 3.7412 (D 3.83125 is not in `rings_all.csv`, whose next row is D 3.93125).

## Proposed findings row

`#1335 ring end: solution 1's two rings merge in a saddle-node at D 3.4627, solution 2's at 3.7412 (numerical evidence); the map forecast of the ray above the end misses its 15 % bar (+31 %), the flow forecast holds; the supply-and-need identity gives no cause (conjecture: merger only); solution 3 unsettled.`

## Proposed issue comment

Closed rays of solution 1: two rings meet in a saddle-node at D_end = 3.4627 (traces both to +2, det 1, separation ∝ √(D_end − D); 3.46246 to 3.46284 over five analytic fits). A ray started on the last ring leaves as (D − D_end)^(−0.27), the area-preserving −1/4. The normal-form forecast of the map misses the 15 % bar (+31 % at D 3.475); the flow forecast holds. The two rings alone give the wave end to +13.4 to +2.1 % (l = 8 to 128); the growth-rate bar is missed at l ≤ 32. The identities give no cause: need and supply depend on gauge and weight. Solution 2's pair ends the same way at 3.7412 (four pairs, none at 3.74525); solution 3 is not settled. Raw: I1335-ringend-dh170; note: notes/RING_END.md.

| Scenario | Expected behavior |
|---|---|
| D < 3.4627 | two rings, one stable, one unstable, det 1 |
| D > 3.4627 | no ring; a ray started on the last ring leaves after ~(D − D_end)^(−0.27) half echoes |
| D 3.73125 to 3.73925 (solution 2) | pair as for solution 1; none at D ≥ 3.74525 |
