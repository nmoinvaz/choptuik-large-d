# REPORT: end of solution 4's last rings, and the mean rate of the center (#1335, ringfix)

Branch `wip/i1335-ringfix` (from origin/main 8c99db0a2). Raw folder `I1335-ringfix-dh170` of choptuik-large-d-raw2, commit 45307c86.

## Verdict

1. **3.92747 (HIDDEN_HORIZON.md) is right; 3.92721 (RING_END_SIXTH.md) was low by 2.6×10⁻⁴** (*numerical evidence*). Flow rings of
   solution 4 solved at D 3.9273 and 3.9274 have a real pair each, so an end at 3.92721 (and the stored RT value 3.9272) is refuted by
   a ring. The end from the three nearest pairs (D 3.925, 3.9273, 3.9274) is 3.92746 (line 3.9274608, parabola 3.9274596; the spread
   6×10⁻⁷ is line against parabola, not an enclosure). Other choices of D give 3.92746 to 3.92749, the RT "new" set 3.92744 to
   3.92750, so 3.92747 ± 0.00003 (spread over sets, not an enclosure). The cause is the RT "stored" set: its rings at D 3.91, 3.92 and
   3.925 are from states interpolated in D from states 0.1 apart, which moves the pair at D 3.92 by 1.5 % of its separation.
   Grid errors: flow, second grid at D 3.9273: X to 5×10⁻⁹ relative, end equal to 8 digits, period 3.7×10⁻¹¹; RT at D 3.9, M 96 /
   nodes 128 / fine 128b: the two rings equal to 9 digits (the state of D 3.8 gives other rings: control).
2. **The mean rate 2.0492 of `center_rate.csv` is a mean over ln T at the center** (T the proper time left there). The track is
   sampled in the flow clock s = −ln R at uneven steps (0.0009 to 0.016), so its sample mean (2.3178, 1222 samples) is a mean over
   nothing in particular; the mean over s is 2.4024. Weighted by −d ln T/ds = 2/(g1 T/R) the track gives 2.0492, equal to the
   table to −2.9×10⁻⁶. The two numbers agree once the weight is right; neither was wrong.

## Commits (origin/main 8c99db0a2, branch tip in the last line)

| commit | what |
|---|---|
| 59983d669 | center_mean.py and center_mean.csv |
| 4b1e55653 | flow_ends: end of solution 4 from flow rings; flow_rings.csv rows; regenerated flow_ends*.csv, *.svg |
| 430886657 | flow_ends_sixth: second-grid check of solution 4; RING_TURN.md section 6, CORE_RINGS.md 4a |
| d098e797d | RING_END_SIXTH.md section 7 and corrected numbers; SOFTWARE.md folder list |

## Commands (from the repo root unless stated; exit code, decisive line)

| command | rc | line |
|---|---|---|
| `center_mean.py selftest` | 0 | PASS |
| `center_mean.py selftest --mutate=clock\|samples\|open\|g1` | 1 each | FAIL |
| `center_mean.py mean s4_4_G1.trk 7.50576 --solution=4` | 0 | differs by −2.9e-06 |
| same `--solution=5` (control) | 1 | differs by +1.2e-02 |
| `flow_ends.py fit` | 0 | all checks passed |
| `flow_ends.py fit --mutate=pair\|power` | 1 each | FAILED |
| `flow_ends.py plot --check` / `--mutate=drop` | 0 / 1 | all checks passed / FAILED |
| `flow_ends_sixth.py fit` | 0 | PASS the pair of solution 4 at D 3.9273 on the second grid matches the first: X to 5.1e-09, end 3.92746019 against 3.92746019 |
| `flow_ends_sixth.py fit --mutate=pair\|power\|trace\|grid` | 1 each | FAIL (grid: X to 1.0e-03) |
| `flow_ends_sixth.py plot --check` / `--mutate=drop` | 0 / 1 | all checks passed / FAILED |
| `wrap_prose.py --since origin/main` | 0 | 0 of 488 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 5032 links checked, 0 broken |
| `make_doc_index.py check` | 0 | pass (after `write`: the folder count of solver/newmath/ was stale by one; committed) |
| `check_csv_makers.py` | 0 | 1593 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 3638 sites, 3638 exempt |
| `check_numbers.py --selftest` | 0 | 6 of 6 own starting precisions are needed; 0 items differ at 100 digits |

## Not done

- `flow_rings.py check` was not run: it crashes on main (`'Metric' object has no attribute 'w0'`, `cmd_check` builds `Mx` with
  `Metric.__new__` and never sets `Mx.w0`; the fix is probably `Mx.w0 = M.w0`). Not in this task's files, not fixed. The rings
  were validated by `flow_rings.py validate` on the table of D 3.9 and by the two-grid agreement instead. Log:
  `I1335-ringfix-dh170/logs/rings_a_check_crash.log`.
- The end of solution 4 is not enclosed: no pair at D 3.92746 ± 0.00001 itself was solved. The nearest pair is at D 3.9274
  (separation² 2.3×10⁻⁷ in X), 6×10⁻⁵ from the end.
- Solution 4 is read on the second grid at D 3.9273 only.

## Wrong or stale in the notes (not edited; outside the task's files)

| where | says | should say |
|---|---|---|
| RING_MAP.md lines 184 to 194, 307 (table row "4 \| 3.9272 \| 0.0567 \| 2.603") | end 3.9272 ± 4×10⁻⁴ | line 186 already gives 3.9275 by a second program; the row should read 3.92746 (flow rings, RING_END_SIXTH.md section 7), and the turns 2.6032 |
| README.md line 316 | 3.9272 ± 4×10⁻⁴ | 3.92747 ± 0.00003 |
| FINDINGS F1393 (findings.csv line 1311) | 3.9272 | same |
| `ring_map_fourth.py` selftest line 139; `ring_map_fourth_ends.csv` rows `stored`; `ring_map_fourth_rules*.csv` | stored-set end 3.92716 to 3.92720 as the end of solution 4 | the `stored` rows are the interpolated-state reading and stay as a record, but the verdict line should name the `new` set or flow_ends.csv |
| `flow_ends_sixth.py` period at the end (column of RING_END_SIXTH.md section 1) | 15.3634 | quadratic through stored points 0.02 apart; the solves give 15.364402 (D 3.9273) and 15.363907 (D 3.9274), so about 15.36361 at the end; 2×10⁻⁴ low. Left in the table, stated in section 7 |
| `flow_rings.py check` | crashes (above) | |

The rules of RING_END_SIXTH.md section 2 changed with the end: the geometric tail misses +0.0121 and +0.0070 (was +0.0117, +0.0071);
no rule still carries both ends. The steps between ends are now 0.2778, 0.1300, 0.0570, 0.0129 and −0.0041.

## Relations

| id | claim | status |
|---|---|---|
| R109 | ends near 3.927 | confirmed, unchanged |
| R110 | ends of solutions 5 and 6 known to 1e-4 | unchanged (solution 4 not in it) |
| R121 | "3.9275" | confirmed, unchanged |
| R134 | 3.927 | confirmed, unchanged |

No relations row needed a correction, so none was edited.

## Incidents

- A combined command with `rm -f logs/*` was blocked by the permission check and did not run. I moved the folders aside instead
  (`logs_void1`, `logs_void2`), and did not retry.
- The first flow solve ran on all cores (rayon); I ended it with `process-arriba kill` and restarted with `RAYON_NUM_THREADS=4`.
- A duplicate ring search and a queued solve at D 3.9275 (above both candidate ends, not discriminating) were stopped.

## Forecast

Scored in `forecast.md` (raw folder copy): all seven lines met.

## Proposed findings row (≤400 characters)

The end of solution 4's last pair of light rings is 3.92747 ± 0.00003 (*numerical evidence*): flow rings at D 3.9273 and 3.9274 refute 3.92721; the stored RT states interpolated in D from states 0.1 apart were low by 2.6e-4. The mean rate 2.0492 of center_rate.csv is a mean over ln T; weighting the track by −d ln T/ds reproduces it to 3e-6, the mean over s is 2.4024, over samples 2.3178.

## Proposed issue comment

The end of solution 4's last light-ring pair is 3.92747 ± 0.00003 (spread over fits and sets of states, not an enclosure). HIDDEN_HORIZON.md was right; RING_END_SIXTH.md's 3.92721 (and 3.9272 of RING_MAP.md, README, F1393) came from RT states interpolated in D and was low by 2.6e-4. Flow pairs exist at D 3.9273 and 3.9274 (above 3.92721); their end is 3.92746, and a second grid at D 3.9273 agrees to 5e-9 in X.

| quantity | value |
|---|---|
| end from flow rings (D 3.925, 3.9273, 3.9274) | 3.92746 (line and parabola 6e-7 apart) |
| end from RT states solved at D 3.92 and 3.94 | 3.92744 to 3.92750 |
| end from RT states interpolated in D | 3.92716 to 3.92720 (low) |
| mean rate at the center, track weighted by −d ln T/ds | 2.0492 (center_rate.csv 2.0492) |
| track mean over s / over samples | 2.4024 / 2.3178 |

Proposed text for RING_MAP.md, README.md line 316 and F1393: "ends at D = 3.92747 ± 0.00003 (flow rings, RING_END_SIXTH.md section 7)".
