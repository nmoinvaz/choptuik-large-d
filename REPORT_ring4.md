# #1335: where solution 4's last pair of light rings ends

## Verdict

Solution 4's last real pair of light rings ends at D 3.9272. The ± is 4e-4, the variation over sets of stored states (3.92685 to 3.92759 with the
stored states, 3.92744 to 3.92750 with two states solved here at D 3.92 and 3.94); the three fits of one set agree within 4e-5. Neither is an enclosure.

The ends of the last pairs are 3.46268, 3.74047, 3.87042 and 3.9272, with steps 0.2778, 0.1300 and 0.0567 (ratios 0.468 and 0.437).
The limit is not determined: six rules of one or two constants fitted to the four ends give limits from 3.92 to 4.41, and none predicts the fourth end from
the first three within 0.009 in D (the end's own error is 4e-4). D = 4 is neither supported nor excluded.

## Commits (branch wip/i1335-ring4, tip 125b51ab9; raw folder I1335-ring4-dh170 in choptuik-large-d-raw2, 48cb6a94)

| commit | what |
|---|---|
| b37dc5eaf | `ring_map_fourth.py known`: solution 3's last pair again from stored states |
| 5fef050eb | `follow`: solution 4's last pair to its merger and the ring above, D 3.91 to 4.1 |
| cfd396db5 | `ends` (three fits of the merger) and `selftest` with a planted pair |
| 90e5bbf3c, 71efd101b | `rules`: six rules tested on the four ends; k/n, Delta and Delta sqrt(n) at each end |
| 17cb10d53 | `ring_map_ends_plot.py` and `ring_map_ends.svg`: the ends of all pairs, solutions 1 to 4, with `--check` |
| 71520c282, 22e44ded5 | `follow --add=`; the table and ends with the states solved at D 3.92 and 3.94 |
| 7ffb9789f, 125b51ab9 | `ring_map_fourth_rules.csv` and its quantities file; SOFTWARE.md folder list |

New files: `solver/newmath/ring_map_fourth.py`, `ring_map_fourth.csv`, `ring_map_fourth_ends.csv`, `ring_map_fourth_rules.csv`,
`ring_map_fourth_rules_quantities.csv`, `ring_map_ends_plot.py`, `ring_map_ends.svg`. No notes edited, README and papers untouched.

## Commands and results

Every exit code below is from the run at the end of the session, from `solver/newmath/` with venv-1326s5.

| command | exit | decisive line |
|---|---|---|
| `ring_map_fourth.py known --rt=rt --out=r6/known` | 0 | solution 3 last pair meets at D 3.87048 (states below), stored 3.87042, difference +2.9e-06, bar 1e-4: ok |
| same with `--mutate=window` | 1 | FAIL: no ring is found inside the window x >= 0.25 |
| `ring_map_fourth.py follow --rt=rt --out=r3/f3 --csv=r3/f3.csv` | 0 | the real pair ends at D 3.92719 |
| `follow ... --add=3.92,3.94` | 0 | the real pair ends at D 3.92748 |
| `ring_map_fourth.py ends ring_map_fourth.csv` | 0 | stored: real2 3.92719, real3 3.92716, complex 3.92720; new: 3.92748, 3.92746, 3.92749; spread 4.0e-5 and 3.7e-5, bar 1e-3: ok |
| `ring_map_fourth.py selftest` | 0 | ok |
| same with `--mutate=truth` | 1 | FAIL |
| `ring_map_fourth.py rules --selftest` | 0 | planted 4.1 - 0.6/k: miss 1e-15, limit 4.100000: ok |
| same with `--mutate=power` | 1 | planted 4.1 - 0.6/k^2 through D_inf - c/k: miss +6.7e-02: FAIL |
| `ring_map_ends_plot.py --out=ring_map_ends.svg --check` | 0 | 10 pairs, 10 drawn, 0 off; marks at the D of their titles to 5.3e-05 |
| same with `--mutate=shift` | 1 | 6 off by more than 2e-3 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 444 files gained prose lines over 120 |
| `proof_status_lint.py`, `check_links.py` (0 broken of 3997), `check_csv_makers.py` (1394 CSVs), `make_doc_index.py check`, `check_la_sites.py` (0 left) | 0 | pass |

The script needs no 80-bit `np.longdouble`.

## Solution 4 (text for RING_MAP.md)

The last pair of solution 4 is at D 3.7, 3.8 and 3.9 the pair of the net search (`ring_map.py pairs`): at D 3.9 the rings are at x 0.15466 and 0.18416 with
traces -35.1 and +54.8, as in RING_RESONANCES.md section 6. `ring_map_fourth.py follow` follows it by interpolating the stored states in D (quadratic through
the three nearest) and continues above the merger as a ring at complex x. The two rings meet at D 3.9272 (mean x about 0.170, turns about 2.603, linear
between D 3.925 and 3.93). The distance between the two rings gives the merger three ways (`ends`): q = ((x2 - x1)/2)^2 linear on the last two real D
(real2), quadratic on the last three (real3), and (Im x)^2 linear over the complex rows within 0.012 above real2 (complex). They agree within 4e-5. The complex
ring above the merger has x 0.1698 - 0.0046i at D 3.93, 0.17082 - 0.02578i at D 4.0 and 0.17279 - 0.04244i at D 4.1, turns 2.597, 2.442 and 2.250
(`ring_map_fourth.csv`). The averaged-background estimate of RING_RESONANCES.md (3.9275) agrees with 3.9272.

| solution | end of the last pair | turns at the end | step |
|---|---|---|---|
| 1 | 3.46268 | 0.9834 | |
| 2 | 3.74047 | 1.5118 | 0.2778 |
| 3 | 3.87042 | 2.0264 | 0.1300 |
| 4 | 3.9272 | about 2.603 | 0.0567 |

(The step is from the row above.) Rules tested on these four ends (`ring_map_fourth_rules.csv`): a rule is fitted to the first two ends and must give the third,
then fitted to the first three and must give the fourth, with a bar of 0.01 in D. Misses on the third end from the first two and on the fourth from the first three:

| rule | miss on E3 | miss on E4 | limit of the fit to all four |
|---|---|---|---|
| k/n linear in k | -0.0123 | +0.0091 | 4.160 |
| D_inf - c/k | -0.0374 | -0.0198 | 4.070 |
| D_inf - c/sqrt(k) | -0.0069 | +0.0156 | 4.405 |
| D_inf - c/k^2 | -0.0785 | -0.0681 | 3.915 |
| steps s/k | +0.0089 | +0.0382 | none |
| steps s/k^2 | -0.0605 | -0.0670 | 3.947 |

No rule keeps the bar on both. The planted check (`rules --selftest`) recovers D_inf of a planted D_inf - c/k and fails a planted c/k^2. Against the pole data,
k/n at the four ends is 0.6837, 1.1491, 1.6039, 2.0756 (steps 0.465, 0.455, 0.472, nearly constant) and Delta sqrt(n) is 4.119, 10.876, 16.123, 21.330
(steps 6.76, 5.25, 5.21); Delta at each end is read from three stored D (spread between two triples 5e-3 at solution 2, 1.1e-3 at solution 4, smaller at 1 and 3).
The steps of k/n are nearly constant, but three steps do not make a rule, and none is claimed.

## Second check of solution 4's merger

Two new states of solution 4 (solver/rt/shoot, `rt_s4_low.py predict`, M 128, 2 threads): D 3.92 in 2398 s (Delta 15.40060534649548, constraint 5.1e-8) and D 3.94
in 2975 s (Delta 15.3017626, constraint 4.4e-8). Their rings are within 1e-4 in x of the interpolated ones (D 3.92: 0.161853 and 0.177460 against 0.161976 and
0.177352; D 3.94: 0.169920 against 0.169935). The merger from the two new states plus the stored ones is 3.92746 (real3) against 3.92716: +3.0e-4, inside the
bar of 1e-3 and the same size as the variation over state sets. This is a second set of stored states of the same solver, not a second gauge: both sets go
through the RT gauge sampler and the same `ring_map.py` code, so the check does not test the gauge.

## Not done

* A second gauge for the merger. Solution 4 is stored only in the RT gauge (.rts states), so the check above uses a second set of states.
* The new states are at M 128 only. A state at M 192 exists only at D 4.0 and `rtshoot` (walk0/bin) has no M 160; no M comparison of the merger.
* `turns` of the complex ring: `turns_im` is 3.5 and 7.8 at D 3.93 and 3.932 in the stored set (2.9 and 7.0 in the new one) and below 1e-3 from D 3.934. Its real
  part is smooth. I did not find why, and I did not use it.
* Rules with three constants, and the half period or the pole data as a fitted rule. They fit three numbers with three constants, so they are not a test.
* The forecast of the merger was 3.94 (3.92 to 3.96): the result is 3.9272, a miss of -0.013, inside the range (forecast.md, scored).

## Wrong or odd in the notes

* RING_END.md gives 3.7412 for solution 2's last end, RING_MAP.md and `ring_map_merger.csv` 3.74047 (the second study's value). Not fixed.
* `ring_map.py` reads `sys.argv` at import, so a wrapper has to cut argv before importing it.

## Proposed findings row

Numerical evidence: solution 4's last light-ring pair ends at D 3.9272 (±4e-4, spread over state sets); ends 3.46268, 3.74047, 3.87042, 3.9272, steps 0.2778, 0.1300, 0.0567. Six rules fitted to ends 1 to 3 miss end 4 by 0.009 or more; the limit is undetermined, D = 4 neither supported nor excluded. ring_map_fourth.py, ring_map_ends.svg.

## Proposed issue comment

Solution 4's last pair of light rings ends at D 3.9272 (numerical evidence; ± 4e-4 is the variation over two sets of stored states, and three fits of one set agree within 4e-5).
The known case, solution 3, gives 3.87048 against the stored 3.87042 (`--mutate=window` exits 1). Above the end the pair continues as a complex ring, followed to D 4.1
(`ring_map_fourth.csv`). The ends of the last pairs are 3.46268, 3.74047, 3.87042 and 3.9272, steps 0.2778, 0.1300, 0.0567.

| rule (fitted to ends 1 to 3) | miss on end 4 |
|---|---|
| k/n linear in k | +0.0091 |
| D_inf - c/k | -0.0198 |
| D_inf - c/sqrt(k) | +0.0156 |
| D_inf - c/k^2 | -0.0681 |

The limit is not determined; D = 4 is neither supported nor excluded. Raw: choptuik-large-d-raw2 I1335-ring4-dh170 (48cb6a94); code: wip/i1335-ring4.
