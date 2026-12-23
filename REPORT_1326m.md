# #1326 report (t2h, dh370-fedora): the second echoing solution in form S, D 250 down to D 36

## Verdict

The second solution continues in D from 250 to 36 without a fold: at every point the plain start from the solved states
settled in 3 or 4 steps and Δ landed within 1.6e-8 of its forecast (D 65 to 36). The real axis shows one gauge rate and
one real growing rate at D 250 and D 100, as for the known solution (second: 1.9963 and 1.9837; known: 2.0117 and
2.0278). These are real rates, not a mode count: the scan does not see complex pairs or double roots. Status: *numerical
evidence*. My D 36 agrees with t2j's full solve to 2.9e-28 (t5's number, two solve routes).

The two Δ cross at D = 44.42 (the second is below the known one above D 44.42 and above it below). At that D, A =
|p1 harmonic 1| √n is 4.2995 (second) and 3.0490 (known): the states are far apart, so the crossing is not a meeting.

## Commits

Branch `wip/i1326-lowcount`, tip `02b65473`. Raw: `I1326-dh370/low`, commit e1e5dba5d of choptuik-large-d-raw.

```
6cbc49a5 hp: add second_low.py, convert, rates and count of the second solution
5a137c59 hp: add refit to second_low.py, a horizon node for form S states
62ed3932 hp: add second_rates.py, real rates of the second solution in form S
31975bf5 form_s release_ls: add --settle, a held solve before the first step
b337aa31 second_walk: add --plain, a start from the states alone (#1326)
a35d0142 hp: replace second_low.py with second_low_table.py, a table maker with a check   (78 chars, left for t5)
1ed12fa6 hp: add held and held_step to second_low_table.py
9dc38912 hp: add second_fold.py, fold signs of the branch in D
eb9f56d1 hp: plant second_fold's fold below the table and fail on NaN
c441c4e9 hp: make second_fold's zero-width slope a NaN, not a crash
aa963655 hp: add second_solution_low.csv, the second solution from D 250 to 36
02b65473 notes: add MODE_COUNT section 11, the second solution D 250 to 36
```

The last commit (REPORT_1326m.md) follows this file.

## The table (`hp/data/second_solution_low.csv`)

| D | Δ second | max\|F\| | free to | held | Δ known | known − second | A second | A known |
|---|---|---|---|---|---|---|---|---|
| 250 | 1.56308621308656 | - | h13 | - | 1.6849552059 | +0.12186899 | 3.7828 | 2.7772 |
| 220 | 1.57215635666476 | 2.798e-31 | h11 | h13 seed, step +1.108e-15 | - | - | 3.7983 | - |
| 200 | 1.57970272698879 | 1.957e-31 | h11 | h13 seed, step -4.875e-16 | 1.6950887525 | +0.11538603 | 3.8111 | 2.7917 |
| 170 | 1.59432169322563 | 5.508e-40 | h13 | - | 1.7039883896 | +0.10966670 | 3.8361 | 2.8046 |
| 140 | 1.61514205021027 | 1.027e-34 | h13 | - | 1.7166359683 | +0.10149392 | 3.8715 | 2.8229 |
| 120 | 1.63474269557817 | 3.201e-33 | h13 | - | 1.7285112430 | +0.09376855 | 3.9050 | 2.8402 |
| 100 | 1.66209211774414 | 3.044e-31 | h13 | - | 1.7450264844 | +0.08293437 | 3.9516 | 2.8645 |
| 80 | 1.70294621305562 | 2.048e-36 | h19 | h21 seed, step +4.428e-17 | 1.7695679143 | +0.06662170 | 4.0213 | 2.9010 |
| 65 | 1.74988615293768 | 1.066e-46 | h21 | - | 1.7975572204 | +0.04767107 | 4.1015 | - |
| 55 | 1.79525799889953 | 3.498e-33 | h13 | - | 1.8243819944 | +0.02912400 | 4.1792 | - |
| 50 | 1.82469855095516 | 4.651e-40 | h13 | - | 1.8416595030 | +0.01696095 | 4.2297 | - |
| 44 | 1.86881799357073 | 2.498e-32 | h19 | h21 seed, step +2.129e-17 | 1.8673527337 | -0.00146526 | 4.3055 | - |
| 39 | 1.91594178364821 | 5.131e-41 | h13 | - | 1.8945210441 | -0.02142074 | 4.3867 | - |
| 36 | 1.95051827854115 | 6.691e-42 | h13 | - | 1.9142684062 | -0.03624987 | 4.4465 | - |

D 250 has no F in its file; the D 220 and D 200 rows are states whose h13 was held at the start's value (D 220: step
+1.108e-15, D 200: −4.875e-16 in Δ). Known Δ and A come from the raw states for D ≥ 74 and Δ from `delta_all.csv`
(cubic in s through dense rows with err < 1e-10) below; known A below D 74 is not stored in the CSV (fit of the
`up*_D` states:
2.91588 at D 74 against 2.915877 from the M 32 h13 state; 3.0490 at D 44.42).

### Held and free at D 80 and D 44 (full residual counts harmonics up to 21)

| D | free and solved | held | held step (Δ part) | full residual (kfreeze 21) |
|---|---|---|---|---|
| 80 | h3 to h19 (h15 hit the Delta floor, h17 took λ = 0, h19 moved h15, h17, h19) | h21 at its zero seed | +4.428e-17 | 2.048e-36 |
| 44 | h3 to h19 | h21 at its seed | +2.129e-17 | 2.50e-32 |

## D 44: change of Δ with each harmonic

| harmonic released | Δ after it | change |
|---|---|---|
| 3 | 1.8688179935124265926 | |
| 5 | 1.8688179935385096049 | +2.608e-11 |
| 7 | 1.8688179935399131819 | +1.404e-12 |
| 9 | 1.8688179935400909949 | +1.778e-13 |
| 11 | 1.8688179935401309048 | +3.991e-14 |
| 13 | 1.8688179935401186871 | −1.222e-14 |
| 15 | 1.8688179935703551355 | +3.024e-11 |
| 17 | 1.8688179935707637509 | +4.086e-13 |
| 19 | 1.8688179935707387851 | −2.497e-14 |
| 21 | 1.8688179935707387851 | 0 (held at its seed) |

h13 to h21: +3.06e-11. Other points: D 80 −6.7e-12, D 65 +1.5e-13. All below the 1e-8 limit, so D 39 and D 36 ran to
h13 only.

## Fold test (`hp/second_fold.py`)

s = 1/(D − 2), m = slope between neighbouring points, 1/m² → 0 at a fold. Result on the 14-row table: no fold called,
exit 0. Δ second: m 16.35 (D 235) to 14.50 (D 37.5), 1/m² 0.00374 to 0.00476. A second: m 27.85 to 25.06, 1/m² 0.00129
to
0.00159. Δ known (control, `delta_all.csv`): m 8.28 at D 37.5, 1/m² 0.01458. No 1/m² bends down. (The mismatch with t5's
9.93 down to 9.17 at D 65 was t5 summing Δ and its parts; agreed.)

Jacobian singular values and Δ gain (raw `I1326-dh370/low/cond`, `COND_README.txt`): they cannot serve as fold signs.
The
weakest singular values are junk (1e-25 to 1e-17, Δ component below 1e-3) and the Δ gain varies from 1e17 to 1e25 with
no
trend, in the known solution as much (second D 100/80/65: 1.4e25, 1.0e23, 7.4e20; known D 100/80/74: 1.2e20, 2.1e18,
4.3e17).

## Rates (real axis, 14 points on 0.2 to 6.6, 4 parts, form S M 32 kfreeze 13)

| solution | D | gauge | real growing | rate 0 |
|---|---|---|---|---|
| second | 250 | 0.9496168763 | 1.9962594076 | +2.05e-11 |
| second | 100 | 0.8858690290 | 1.9837093052 | −2.2e-12 |
| known | 100 | 0.9340982832 | 2.0278459364 | −2.5e-23 |
| known | 250 | not scanned | 2.0117010649 (control, h31 state) | +4.1e-11 |

Sign changes only in (0.69, 1.18) and (1.68, 2.17). The ± of a root is its last secant step (1.7e-12 to 6.8e-11), not
an enclosure.

## Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| `second_low_table.py LOW table.csv --known=... --check` | 0 | OK: 14 rows equal |
| same with `--mutate=delta` | 1 | FAIL: differ [('250', 'Delta'), ...] |
| `second_fold.py data/second_solution_low.csv` | 0 | no fold called |
| same with `--mutate=fold` | 1 | FOLD CALLED |
| `second_fold.py` on a table with a duplicate D | 1 | NaN slope |
| `second_rates.py` control on the known D 250 state | 0 | root 2.0117010649 vs 2.01170106494, off 3.0e-12 |
| same with `--mutate=delta` | 1 | off by 7.5e-02 (BAD) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 155 files gained prose lines over 120 (1 on the first run, fixed) |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 1662 links, 0 broken |
| `make_doc_index.py write` / `check` | 0 / 0 | check: pass (SOFTWARE.md count 403 to 407 committed) |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale |
| `check_csv_makers.py` | 0 | 249 tracked CSVs |

## Not done

- No D 33 and below (t5 stopped the ladder at 36; t2j walks lower by full solves).
- No complex-pair or double-root search in the rates; real scan only.
- No known A in the CSV below D 74.
- No D 220 and D 200 harmonic 13 solve (held at the start's value).
- D 55, 50, 39 and 36 only to h13 (shift below 1e-8 where measured).
- No rates below D 100.

## Wrong or awkward

- Commit a35d0142's title is 78 characters (the gate ran after the push); t5 rewords it.
- `form_s.py cond` takes only form A states ("each part must have length 577" on S); `cond/jacsv.py` does the S
  Jacobian.
- `walk6.sh` writes "STOP: harmonic N is not released" and exits, though `release_ls` goes on to kmax: the systemd
  unit shows failed for D 65, a clean run.
- `make_index.py` wants the folder README's first line as `# I1326-dh370: ...`; the brief said `# I1326-dh370/low:
  ...`. `low/README.md` has the latter.

## Proposed findings row

```
2026-12-23,dh370,"choptuik-large-d",tool-gap,"form_s.py cond takes only form A states and the Jacobian's weakest singular values and Δ gain are junk at low D, so a fold needs 1/m² of Δ and A in 1/(D-2) (second_fold.py); the second solution has no fold from D 250 to 36 (numerical evidence)."
```

## Proposed issue comment

The second echoing solution continues from D 250 down to D 36 in form S with no fold (numerical evidence): 1/m² of Δ
and of the first-harmonic amplitude A rises, with m the slope in s = 1/(D − 2), and the known solution's does too. At
D 250 and D 100 the real axis shows one gauge rate and one real growing rate (second 1.9963 and 1.9837, known 2.0117
and 2.0278); these are real rates, and the scan does not see complex pairs or double roots. The two Δ cross at D
44.42, where A is 4.2995 against 3.0490, so the solutions do not meet there. D 36: Δ = 1.95051827854115, agreeing to
2.9e-28 with t2j's full solve in form S. Table: hp/data/second_solution_low.csv; notes/MODE_COUNT.md section 11; raw
I1326-dh370/low (e1e5dba5d).
