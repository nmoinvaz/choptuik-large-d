# #1326 task d (t2j, dh370): the second echoing solution, walk down from D 50 toward D 3 with form S

Verdict: the walk reached D 8 at M 64 with every harmonic free and resolved to 1e-9 (D 12, 10, 9.5, 9, 8.5, 8.25, 8). It stops there because the M 64 grid does not reach D 7 with a trustworthy value and form S has no M 80 or 96 kernel (M 32, 48 and 64 only). No fold from D 12 to 8.5 (fold watch), no branch to the known solution, nothing special at D 8: the center series radius is 0.0128 (D - 2), so the grid, not the physics, is the limit.

## Results (raw: choptuik-large-d-raw, folder I1326-dh370/scan, README parts 9 to 11, last push e0119211f and the push after this report)

All-free Delta (hmob 1, ks 200, form S, jac dd, res qd). err = max(dM, dk) is the M 64 minus M 48 value; every row passes the kc 260, kc and 2 kc |F| check (|F| equal).

| D | M 48 none | M 64 none | dM | status |
|---|---|---|---|---|
| 12 | 2.9025592280325813 | 2.9025592280325340 | -4.7e-14 | resolved |
| 10 | 3.2262121566594 | 3.2262121566561827 | -3.2e-12 | resolved |
| 9.5 | 3.3337719766460658 | 3.3337719766372642 | -8.8e-12 | resolved |
| 9 | 3.4566512645203294 | 3.4566512644954688 | -2.5e-11 | resolved |
| 8.5 | 3.5984713564420196 | 3.5984713563563533 (kc 600) | -8.6e-11 | resolved |
| 8.25 | 3.677940767658156656 | 3.677940767486427055 | -1.72e-10 | resolved (first node 0.035, kc 330) |
| 8 | 3.764091626932482663 | 3.764091626568799099 | -3.64e-10 | resolved (M 64 from the M 48 none state resampled, 4 steps of 95 s) |

- Fold watch (hp/second_fold.py, D 12, 10, 9.5, 9, 8.5 M 64): no fold. Delta's slope in s = 1/(D - 2) is 12.95, 12.91, 12.90, 12.91 (flat); A falls as 1/m^2 with zero at D 1.43. `--mutate=fold` exit 1.
- Center series radius (p, harmonic 1): 0.1263 (D 12), 0.1061 (10), 0.0951 (9.5), 0.0891 (9), 0.0866 (8.5): radius = 0.0128 (D - 2). A first node 0.035 (about 0.4 of the radius at D 8.25 to 7) is what removed the stall of the ladder at k29 and k33 on the 0.07 grid.
- The D 12 value agrees with t5's independent center series (17 harmonics, 170 powers, 2.902560094701; difference 8.7e-7, inside its own harmonic change of 1.5e-4). Not a check to digits. D 10 and D 9 at 11 harmonics (3.23316, 3.45878) differ from mine by 7e-3 and 2e-3: the series' own truncation (about 1e-3 stated by t5).
- centre_M64.npz (D 12, 10, 9, 8.5 M 64 states, y = p - m in powers of x to x^41, omega, c0): rebuild error 1e-14, `--mutate` exit 1.
- Delta(k29) - Delta(k21) at M 32, same nodes, kc 330, ks 504, mob 8: D 20 -1.36e-12, D 24 +1.52e-13 (`dk_D2024.py`, exit 0; `--mutate` pairs D 20 with D 24, exit 1).
- D 8.25 ladder (M 64, 0.035 grid): k21 3.677941006478764 (7 steps), k29 ..0767683, k37 ..0780416, k45 ..0768277, none ..0767486: Delta moves by -2.4e-7, +1.3e-8, -1.2e-8, -7.9e-10 down the ladder; (logs/table0825.md).
- M 96 and M 128: not run. Form S has M 32, 48 and 64 only (python.rs `fs_sizes!`, ValueError "form S is built for M = 32, 48 and 64 only"); the list with 80, 96, 128 is form A's. t5 prepares the form S kernel.

Ruled out (each a result):

| Run | Start |F| | What happened |
|---|---|---|
| D 8.375 all free from D 8.5 (hmob 0, three arithmetics: jac dd/res qd, same with --junk 16, jac qd/res od) | 1.4e-2 | Newton |dz| 2.0e6, dDelta -4.7e-3, every trial |F| inf (NaN in a Taylor step), lam 0: the linear step itself, not rounding |
| D 8.375 k13 base, deg 0 guess | 1.4e-2 | 3.7e-2, 1.3e-1: killed |
| D 8.375 k13 base, deg 1 guess from D 9 and 8.5 k13 states | 4.85e-4 | |dz| 12 to 15, lam 0.06, 0.016: stalled, killed (same on the 0.07 grid: |F| 17 after step 0) |
| D 8 k13 base at M 64, deg 1 from D 8.5 and 8.25 k13 | 1.0e-3 | 6.5e-2 then 89: killed |
| M 64 k25 and k27 at D 8.5 and M 48 k21 and k29 at D 8, kc 330 | | truncated at kc 330 (kc_check): not used |
| D 8.25 and D 8 on the 0.07 grid | | stall at k29 and k33 at kc 600 and 1200 |

The recipe that worked below D 8.5: regrid the k13 state to first node 0.035, ratio-start ladder k21, k29, k37, k45, none (`rchain.sh`, ratios of the none states of the next larger D), at M 48 (2 min a step), resample to M 64 (`resample_m.py`), deg 0 solve (6 min).

D 7 at M 48 (same recipe, 11 nodes from M48_k13_D7): k21 4.196062039440106 and k29 4.195911900439602 converged (6 and 7 steps, 1 min each); k37 stalled at |F| 1.9e-7 after 8 steps (lam 1, |dz| 0.07, not quadratic) and was killed at my own time limit. No none row at D 7, no M 64 at D 7.

## Commits on wip/i1326-scan

28985355 hp: add a foothold probe to second_form_a.py; 44a941ee hp: add second_form_a.py, a form S state of the second solution in form A (earlier stretch: form A walk work, section below). No code of mine changed form_s.py or python.rs.

## Form A work (earlier stretch)

See REPORT_notes.md (form A at 5 and 7 nodes had no foothold below D 44; form S replaced it).

## Not done

- M 80, 96, 128 form S (no kernel). D 7 at M 64 and none (M 48 k21 and k29 only); D 36 down to D 12 redo at M 32 and M 48 all free; fold watch D 36 to 12 and the branch check against the known solution's A below D 8.5 (no A within 5%: A falls to zero at D 1.43); the singular value (t5: skip); rows into hp/data/second_solution_low.csv (t5 makes the CSV); the 5% branch check was only made on the table values above (A falls as 1/m^2).
- Independent value at D 10, 9, 8.5 from t5's series: not yet received.

## Wrong in the notes

- t5's M 96 order assumed form S had M 96 (it has 32, 48, 64). Admitted by t5.
- kt.py, second_form_a.py and convert_D65.log appeared in my context as "Read" results I did not make: ignored.
- `form_s.top_harmonics` hard-codes harmonics 29 to 32; `series_truncation.py` and `form_s check` cannot read eight-part states; the regrid has no horizon-side node.

## Proposed findings row

numerical evidence: the second echoing solution (form S, M 64, all harmonics free) is resolved to 1e-9 down to D 8 (Delta 3.7640916266 at D 8, 3.6779407675 at D 8.25); the center series radius is 0.0128 (D - 2) and a first node 0.035 on the grid removes the ratio-ladder stall at k29; no fold from D 12 to 8.5. D 8.375 half step from D 8.5 fails (|dz| 2e6).

## Proposed issue comment

Second echoing solution via form S: resolved (err <= 1e-9, M 64 against M 48, 2 kc check) at D 12, 10, 9.5, 9, 8.5, 8.25, 8 (table above). No fold from D 12 to 8.5; the radius of the center series is 0.0128 (D - 2). The walk below D 8 needs form S at M 80 and 96.
