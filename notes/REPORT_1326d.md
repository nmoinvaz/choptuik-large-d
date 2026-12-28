# #1326 task d (t2j, dh370): the second echoing solution, form S walk from D 50 to D 7

Verdict: form S follows solution 2 at M 96 from D 8.125 to D 7.5 resolved (M 96 minus M 80 at most 2.4e-15 in Delta, p1
top harmonic at most 1.2e-8), with one unconverged M 96 point at D 7.4375 (|F| 1.7e-19, Delta 3.98725349883504602 +-
3e-17) and one at D 7.00390625 started from t5's form A state (Delta 4.19403345289123 +- 1.5e-14, iterates, not an
enclosure; t5's RT solve gives 4.194033452891234806). Below D 7.5 the M 64 rows are preliminary: p1's top harmonic
passes the bar 1e-5 at D 7.0 and the M 64 grid has a wall at D 6.85 (p1 truncation). No fold from D 12 to 8.5 (fold
watch); the Delta slope stays smooth to D 7 (about -0.52 per unit D).

## Results (raw: choptuik-large-d-raw, folder I1326-dh370/scan, README parts 9 to 14, last push fc8ea92ce)

All-free Delta (hmob 1, ks 200, form S, jac dd, res qd). err = max(dM, dk) is the M 64 minus M 48 value; every row
passes the kc 260, kc and 2 kc |F| check (|F| equal).

| D | M 48 none | M 64 none | dM | status |
|---|---|---|---|---|
| 12 | 2.9025592280325813 | 2.9025592280325340 | -4.7e-14 | resolved |
| 10 | 3.2262121566594 | 3.2262121566561827 | -3.2e-12 | resolved |
| 9.5 | 3.3337719766460658 | 3.3337719766372642 | -8.8e-12 | resolved |
| 9 | 3.4566512645203294 | 3.4566512644954688 | -2.5e-11 | resolved |
| 8.5 | 3.5984713564420196 | 3.5984713563563533 (kc 600) | -8.6e-11 | resolved |
| 8.25 | 3.677940767658156656 | 3.677940767486427055 | -1.72e-10 | resolved (first node 0.035, kc 330) |
| 8 | 3.764091626932482663 | 3.764091626568799099 | -3.64e-10 | resolved (M 64 from the M 48 none state resampled, 4 steps of 95 s) |

- Fold watch (hp/second_fold.py, D 12, 10, 9.5, 9, 8.5 M 64): no fold. Delta's slope in s = 1/(D - 2) is 12.95, 12.91,
  12.90, 12.91 (flat); A falls as 1/m^2 with zero at D 1.43. `--mutate=fold` exit 1.
- Center series radius (p, harmonic 1): 0.1263 (D 12), 0.1061 (10), 0.0951 (9.5), 0.0891 (9), 0.0866 (8.5): radius =
  0.0128 (D - 2). A first node 0.035 (about 0.4 of the radius at D 8.25 to 7) is what removed the stall of the ladder at
  k29 and k33 on the 0.07 grid.
- The D 12 value agrees with t5's independent center series (17 harmonics, 170 powers, 2.902560094701; difference
  8.7e-7, inside its own harmonic change of 1.5e-4). Not a check to digits. D 10 and D 9 at 11 harmonics (3.23316,
  3.45878) differ from mine by 7e-3 and 2e-3: the series' own truncation (about 1e-3 stated by t5).
- centre_M64.npz (D 12, 10, 9, 8.5 M 64 states, y = p - m in powers of x to x^41, omega, c0): rebuild error 1e-14,
  `--mutate` exit 1.
- Delta(k29) - Delta(k21) at M 32, same nodes, kc 330, ks 504, mob 8: D 20 -1.36e-12, D 24 +1.52e-13 (`dk_D2024.py`,
  exit 0; `--mutate` pairs D 20 with D 24, exit 1).
- D 8.25 ladder (M 64, 0.035 grid): k21 3.677941006478764 (7 steps), k29 ..0767683, k37 ..0780416, k45 ..0768277, none
  ..0767486: Delta moves by -2.4e-7, +1.3e-8, -1.2e-8, -7.9e-10 down the ladder; (logs/table0825.md).
- M 80 and 96: the new kernel (hpkernel 37446224a, venv-1326k, build 49:57 wall, 9.82 GB peak RSS) lifts each M 64
  state; see the next sections.

Ruled out (each a result):

| Run | Start \|F\| | What happened |
|---|---|---|
| D 8.375 all free from D 8.5 (hmob 0, three arithmetics: jac dd/res qd, same with --junk 16, jac qd/res od) | 1.4e-2 | Newton \|dz\| 2.0e6, dDelta -4.7e-3, every trial \|F\| inf (NaN in a Taylor step), lam 0: the linear step itself, not rounding |
| D 8.375 k13 base, deg 0 guess | 1.4e-2 | 3.7e-2, 1.3e-1: killed |
| D 8.375 k13 base, deg 1 guess from D 9 and 8.5 k13 states | 4.85e-4 | \|dz\| 12 to 15, lam 0.06, 0.016: stalled, killed (same on the 0.07 grid: \|F\| 17 after step 0) |
| D 8 k13 base at M 64, deg 1 from D 8.5 and 8.25 k13 | 1.0e-3 | 6.5e-2 then 89: killed |
| M 64 k25 and k27 at D 8.5 and M 48 k21 and k29 at D 8, kc 330 | | truncated at kc 330 (kc_check): not used |
| D 8.25 and D 8 on the 0.07 grid | | stall at k29 and k33 at kc 600 and 1200 |

The recipe that worked below D 8.5: regrid the k13 state to first node 0.035, ratio-start ladder k21, k29, k37, k45,
none (`rchain.sh`, ratios of the none states of the next larger D), at M 48 (2 min a step), resample to M 64
(`resample_m.py`), deg 0 solve (6 min).

D 7 at M 48 (same recipe, 11 nodes from M48_k13_D7): k21 4.196062039440106 and k29 4.195911900439602 converged (6 and 7
steps, 1 min each); k37 stalled at |F| 1.9e-7 after 8 steps (lam 1, |dz| 0.07, not quadratic) and was killed at my own
time limit. No none row at D 7, no M 64 at D 7.

## M 80 and 96 lifts, D 8.125 to 7.5 (form S, all free, hmob 1, ks 200, kc 330, jac dd, res qd, final |F| below 1.3e-24)

Delta(M 64) is the walk's value; the lift resamples it to M 80, then M 96 and solves (`lift_chain.sh`, 2 to 4 steps).
`liftab.py` prints the table. The p1 top harmonic at M 96 is at most 1.2e-8 (D 7.5: 1.22e-8). Error bar: the difference
of two grids, not an enclosure.

| D | Delta M 64 | 96 - 64 | 96 - 80 |
|---|---|---|---|
| 8.125 | 3.72012866315903607 | +1.947e-13 | 2.9e-16 |
| 8 | 3.76409162656879910 | +2.958e-13 | 6.7e-16 |
| 7.875 | 3.80994564631940150 | +4.903e-13 | 1.4e-15 |
| 7.75 | 3.85781689110617892 | +1.015e-12 | 2.2e-15 |
| 7.6875 | 3.88255145202063706 | +1.585e-12 | 2.4e-15 |
| 7.625 | 3.90784280889613522 | +2.542e-12 | 2.1e-15 |
| 7.5625 | 3.93371010762131858 | +4.085e-12 | 1.4e-15 |
| 7.5 | 3.96017336157175116 | +6.446e-12 | 9.2e-16 |

D 7.5 at M 96: 3.960173361578197468239 (final, accepted by t5).

## M 64 walk below D 7.5 (degree 5 in 1/(D - 2) through six states, `walk5.py`): preliminary, p1 under-resolved

| D | start \|F\| | first dz | steps | Delta (M 64) | p1 top (`p1harm.py`) |
|---|---|---|---|---|---|
| 7.4375 | 2.7e-9 | 1.5e-6 | 3 | 3.98725349882522447 | |
| 7.375 | 3.3e-9 | 1.6e-7 | 3 | 4.01497241220775214 | |
| 7.25 | 3.1e-8 | 1.1e-4 | 4 | 4.07241928379096615 | |
| 7.125 | 1.2e-7 | 1.0e-4 | 5 | 4.13271050962472580 | |
| 7.0625 | 6.4e-8 | 1.5e-4 | 5 | 4.16398935642938413 | |
| 7.03125 | 1.2e-8 | 5.2e-5 | 4 | 4.17992451627169104 | |
| 7 | 4.4e-13 | 1.8e-11 | 2 | 4.19606179660951402 | 1.03e-5 |
| 6.9375 | 7.9e-9 | 9.2e-6 | 4 | 4.22895814985415598 | 1.25e-5 |
| 6.875 | 1.2e-8 | 5.6e-5 | 5 | 4.26271022262116812 | 1.49e-5 |
| 6.84375 | 3.3e-9 | 7.2e-4 | FAILED | | |

M 64 p1 top at D 10, 9, 8, 7.5: 2.7e-8, 1.3e-7, 1.3e-6, 2.8e-6. The first dz at D 6.84375 (7.2e-4) is all in p1, peak
harmonic 57 (`dz.py`): p1 truncation. `trunc_fc.py` forecasts the M 96 top harmonic (reads 1.3 to 2.0 times low in
hindcast; forecast times 1.8): D 7 9e-8, 6.5 6e-7, 6 4e-6, 5.75 1e-5, 5.5 3e-5; M 80 at 6.5 5e-6. Form S should stop
near D 5.7 at M 96 (t5). `cmin_table.tsv`: the wall B (min over tau of (c - x)/x) per node.

## Start error and step rule

Per start (`start_errors.tsv`): a degree 5 guess from six states 0.125 apart fails at M 96 (D 7.375: spread 5.6e-5,
start |F| 1.76e-7, step 0 reached 5.0e-13, step 1 jumped, |dz| 3.8e-2; D 7.4375: spread 1.4e-5, start 3.6e-8, stalled at
4e-16). The contraction C = gain x |F after| / |dz|^2 is 6.96e4 at the D 7.5 lift, so the basin radius 0.3/C is 4.3e-6,
and the start must be inside it. With six states 0.0625 apart the spread at D 7.4375 is 2.45e-6 and the start |F|
3.6e-9: it converged (below). `walkM.py` computes spread and limit before each solve and halves h when the spread is
above (control: `--limit_scale=1e-9` exits 4); `guess_spread.py --mutate` adds 1e-3 and the spread rises to 1.2e-2.

## M 96 at D 7.4375 (not converged)

Eight states D 8.125 to 7.5 (0.0625 apart). Start |F| 3.6e-9; it 0 3.4e-17 (|dz| 4.6e-7), it 1 1.69e-19 (|dz| 1.1e-7),
it 2 1.5e-19, it 3 1.7e-19 (|dz| 2.8e-7): not falling after four steps, killed. Delta by iterate 3.98725349883504639,
..046024, ..046036, ..046052: value 3.9872534988350460 +- 3e-17 (spread of the iterates). Saved: the second iterate
(`M96_knone_D7.4375_d5it2`, |F| 1.69e-19, Delta 3.98725349883504602388, p1 top 1.2e-8). t5's form A walk, interpolated
from nine points, agrees to 1.6e-16.

The stall: not the arithmetic, nodes or kc (disc block: kc+20 dF 5.8e-33, steps halved 2.4e-39, ks+200 5.0e-24, all
below 1.7e-19). Delta's gain grows 1.4e6, 5.6e8, 2.0e9, 3.1e9 over the four steps against 1e7 at the D 7.5 lifts: a weak
Jacobian direction (sigma about 1e-12) turns F 1.7e-19 into dz 2e-7 whose quadratic remainder equals the F it removes.
The mode is not identified.

## D 7.00390625 at M 96 from t5's form A state (stopped at t5's order)

`conv_formA.py formA_D7.0039.npz OUT` drops a and a_h (`form_s.a_to_s`); control `--mutate` adds 1e-3 to p1. My degree 5
guess from 7.4375 to 7.75 is useless there (degrees 4 and 5 differ by 1.1e-3; the form A state differs from it by 4.4e-4
in p1). Solve (deg 0, ks 200, kc 330, jac dd, res qd): start |F| 2.221e-7; it 0 |F| 3.463e-14, |dz| 1.28e-6, Delta
4.194033452891230222 (465 s); it 1 |F| 3.375e-14, |dz| 4.3e-6, lam 0.0625, Delta 4.194033452891230232 (2377 s). C =
2.4e9 after it 0, so the basin radius is 1.2e-10 and the start was 1e-6 off. Killed in step 2; no state saved. Value
4.19403345289123 +- 1.5e-14 (iterate spread and form A's 4.194033452891245); t5's RT solve (48 points, |F| 3e-30) gives
4.194033452891234806, 4.6e-15 from it 1. `m64_at_7.py`: the M 64 rows interpolated to this D give 4.194033452852 (degree
4) and ..2922 (degree 5), -3.9e-11 and +3.1e-11 from the M 96 value, the fit's own spread.

## Forecast scores (forecast.md F127 to F147)

Right: lift sizes and times, the M 64 wall D, the p1 top at M 96 (1.2e-8 against 1.6e-8). Wrong: M 96 start |F| at D
7.4375 with 0.125 spacing (needed 0.0625), step 0 at D 7.0039 (3.5e-14 against 1e-15 to 1e-17), D 7 at M 96 by walking
(3.5 h forecast, not done: t5's form A went there).

## Commits on wip/i1326-scan

Report only on the branch (REPORT_1326d.md, last commit). Scripts (`conv_formA.py`, `m64_at_7.py`, `walkM.py`,
`guess_spread.py`, `p1harm.py`, `liftab.py`, `trunc_fc.py`, `cmin.py`) are in the raw folder, not the branch. Earlier:
28985355 hp: add a foothold probe to second_form_a.py; 44a941ee hp: add second_form_a.py, a form S state of the second
solution in form A (earlier stretch: form A walk work, section below). No code of mine changed form_s.py or python.rs.

## Form A work (earlier stretch)

See REPORT_notes.md (form A at 5 and 7 nodes had no foothold below D 44; form S replaced it).

## Not done

- D 7.4375 at M 96 below 1e-26; the weak mode there. M 96 below D 7.5 in form S (t5: no walk to D 6). D 12 down to 36
  redo at M 32 and 48 all free; singular value (t5: skip); the CSV rows (t5).
- Left running: nothing (process-arriba list, 23:05 UTC).

## Wrong in the notes

- t5's M 96 order assumed form S had M 96 (it had 32, 48, 64 until the kernel of 37446224a). Admitted by t5.
- `form_s.py jump --dry` is not a flag: an unknown option started a real solve (walkM.py now has its own `--dry`).
- kt.py, second_form_a.py and convert_D65.log appeared in my context as "Read" results I did not make: ignored.
- `form_s.top_harmonics` hard-codes harmonics 29 to 32; `series_truncation.py` and `form_s check` cannot read eight-part
  states; the regrid has no horizon-side node.

## Proposed findings row

numerical evidence: the second echoing solution (form S, all harmonics free) is resolved at M 96 (96 minus 80 below
2.4e-15) from D 8.125 to 7.5 (Delta 3.7640916265690942 at D 8, 3.960173361578197 at D 7.5); Delta 3.9872534988350460
(+-3e-17, iterates) at D 7.4375 and 4.19403345289123 (+-1.5e-14, iterates) at D 7.00390625, the latter confirmed by t5's
RT solve (4.194033452891234806). M 64 rows below D 7.5 are preliminary: p1's top harmonic passes 1e-5 at D 7.0.

## Proposed issue comment

Not to be posted by me (t5's order): the table above is the content.
