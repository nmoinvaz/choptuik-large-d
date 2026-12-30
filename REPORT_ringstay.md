# #1335 REPORT: how long light stays just above the end of the light rings

Machine dh170-fedora, started 04:01 UTC 2026-12-30, report written 06:20 UTC (cap 10:01). Branch `wip/i1335-ringstay`, raw folder `I1335-ringstay-dh170` of `choptuik-large-d-raw2` (tip 2a61642e).

## Verdict

The 31 % miss of the map in RING_END.md section 2 is the map's start, not a cubic term. The old code starts at rest and adds the whole push f(x₀) before the first move. The ray's first step in x is 0.346 to 0.361 f, and the rings alone give 0.3366 f (the x share of the kick in the Jordan frame at the merger, V = 2.5403 (x − x_c) + 0.3292 (y − y_c)). The scored blind forecast, the return map extended in D from the states at or below the end, met its bar at all five D (miss −0.00 to −0.01 %; bar 5 % and 10 %); it is *numerical evidence*, and the match shows that P is smooth in D, not that a normal form holds. The corrected map gives the rays' slope of the count, −0.239 to −0.266 at D_end = 3.462678 (old map −0.271 to −0.285), not −0.270 exactly: the five-point slope moves by 0.02 for 2e-5 in D_end. Wave ends with the rule's D_end miss by +11.6, +6.4, +3.8, +2.3, +1.6 % (l = 8 to 128), bar (a) met.

## Commits (branch tip 3624a2361 before this report's own commit)

| commit | what |
|---|---|
| d20091f11 | ring_stay.py, the return map extended past the end |
| cc53dff29 | planted check with start and cubic controls |
| dd420cbd4 | forecast and D_end scan |
| 4bdbff2b1 | frame, split, exponent |
| 8ca3a3ff3 | score |
| eb27de66c | sampling option (nodes 240) |
| 112ff78a5 | tables script, plot script, planted start away from rest, `--mutate=deg` |
| d6cad4718 | tables and picture |
| 3624a2361 | notes/RING_STAY.md, pointer in RING_END.md, doc index |

Raw: 2af64312 (the blind forecast, pushed 04:51 before any ray), 2a61642e (everything else).

## Commands, exit codes, decisive lines

| command | exit | decisive line |
|---|---|---|
| `ring_stay.py forecast --sol=1` and `--sol=2` (RK4 1600, 160 nodes) | 0 | five counts written to forecast.md before any ray |
| `ring_end.py rays` at N 1600 and 3200, sol 1 and 2 | 0 | own ring returns to 1e-6 at 20 returns (1.81e-10) |
| `ring_stay.py score` N1600, N3200, nq240 (sol 1, 2) | 0 | all five within the bar, −0.00 to −0.01 % |
| `ring_stay.py score --mutate=scale` | 1 | the bars fail |
| `ring_stay.py planted` | 0 | all pass, count to 1e-6 from rest and from V = 0.004 |
| `ring_stay.py planted --mutate=start` | 1 | first step checks fail |
| `ring_stay.py planted --mutate=cubic` | 1 | cubic coefficient and f fail |
| `ring_stay.py planted --mutate=deg` | 1 | six extrapolated counts fail |
| `ring_stay.py frame`, `split`, `exponent` | 0 | share 0.33662; table; slopes of section 4 |
| `ring_end_waves.py predict --Dend=3.462678 --deg=2,2,2 --mdeg=2` | 0 | misses +11.6 to +1.6 %; bar (b) misses at l ≤ 32 |
| `plot_ring_stay.py --check` (and after editing the svg) | 0 (1) | the file is current (differs) |
| `ring_stay_tables.sh` | 0 | CSVs equal the r3 outputs bit for bit (cmp) |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_la_sites.py`, `check_csv_makers.py`, `check_numbers.py --selftest` | 0 each | all pass |

## Not done

- The first-order first step is 1.5 to 3.8 % under the ray's; the second order in D − D₀ and the ring's move were not separated.
- The split of S2 and H is order dependent at D ≥ 3.5 and was told so; H comes from one fit.
- Forecast checked at five D of solutions 1 and 2, D − D_end ≤ 0.027; no forecast at D 3.55, 3.6.
- No second implementation of P; the step-count and sampling tests share its code. The forecast at 240 nodes still starts from the 160-node ring (good to about 1e-10).
- The asymptotic −1/4 is derived for the model, not measured.
- Not opened: ring_stay.svg (this machine is not the coordinator's). The issue-post steps of the task message were not done (no comments on the issue).
- The second walk landed at D 3.483, not at 3.4825; the forecast and table use 3.483.

## Wrong or stale in the notes (not edited, apart from the pointer line)

- RING_END.md section 2: "the cubic and higher terms of the map … are the candidate"; section 6: "the cause (the cubic and higher terms of the map) was not checked". The cause is the start (V = 0). I changed only the sentence after the old table to point to RING_STAY.md; section 6 still says it.
- RING_END.md's verdict and section 3 give wave misses of +13.4 … +2.1 % with D_end 3.46270; with the rule's 3.462678 they are +11.6 … +1.6 %. Its −5 % and −4 % are from a degree-1 merger fit.
- The task's range for the exponent (−0.270, D_end ≈ 3.462657) is the midpoint of the low and the high end at that D_end; at the rule's D_end the rays give −0.239 (low) and −0.266 (high).

## Proposed findings row (at most 400 chars)

F685 (*numerical evidence*): the 31 % miss of the section 2 map of RING_END.md is its V = 0 start (the ray's first step is 0.346 to 0.361 of the push; the rings give 0.3366 by the x share of the kick in the Jordan frame). The return map extended in D from the states below the end forecast five blind counts (D 3.4685 to 3.75, solutions 1 and 2) to −0.01 %, bar 5 and 10 %. Notes/RING_STAY.md.

## Proposed issue comment

Cause found for the missed bar of the map forecast: the old map starts at rest and adds the whole push before the first move. The ray's first step in x is 0.346 to 0.361 of the push; the rings alone give 0.3366 (the x share of the kick in the Jordan frame at the merger). The blind forecast written before any ray, the return map extended in D from the states at or below the end, met its bar at all five D.

| scenario | expected |
|---|---|
| sol 1, D 3.4685, 3.483, 3.49 (δ 0.1) | forecast 2.794, 1.719, 1.429 half echoes; rays 2.794, 1.719, 1.429; misses ≤ 0.01 % |
| sol 2, D 3.74525, 3.75 (δ 0.0391) | forecast 2.009, 1.347; rays 2.009, 1.347 |
| old map start (V = 0) | misses −21 to −37 % |
| count against D − D_end, 1e-4 to 5e-3 | slope −0.24 to −0.27 with the end by the rule (3.462678); asymptote −1/4 |
| wave ends, l = 8 to 128, D_end 3.462678 | +11.6, +6.4, +3.8, +2.3, +1.6 %; bar (a) met |

Notes/RING_STAY.md, code solver/newmath/ring_stay.py, branch wip/i1335-ringstay, raw I1335-ringstay-dh170.
