# REPORT #1331: which echoing solution does a tuned collapse end on (D = 12, n = 10)

## Verdict

No tuned family ended on solution 1. Solution 1's own data, tuned or untuned, hold echo 2.3892 for 6 half echoes (the
same either way), and solution 2's three families hold echo 2.9026 for 3 half echoes, then fade or collapse with echo
2.92 to 3.03 and no peak near 0.0545 (numerical evidence, double-double, edge law of notes/WHICH_SOLUTION.md).

The tuned strength moves because (a) float64 flags are noise below dp of about 1e-8, and (b) in double-double the edge
cone moves it by 6.1e-9 against a bracket width of 5e-14. The step 1 bar (same strength from two J and two d) is **not
met**; the step 2 bar (5 more half echoes than untuned) is **not met** (gain 0).

Branch `wip/i1331-cutpick`. Notes: `notes/WHICH_SOLUTION.md`. Raw: `I1331-cutpick-dh370` in choptuik-large-d-raw2.

## Commits (origin/main..wip/i1331-cutpick)

```
62176648e solver/matter: add one_strength, collapse tuned in one strength
2b89000d8 solver/matter: one_strength runs in double-double
5a67f521a solver/matter: one_strength check with floor, drop and noise controls
425af135a solver/matter: one_strength side is fade below .02, collapse above .1
ead5105ef solver/matter: one_strength recone, peaks table script
7b00c8c08 solver/matter: one_strength step cap option, peak plot script
1e58a2c23 solver/matter: one_strength reopen accepts a stalled end as a side
aff703c6b solver/matter: one_strength peaks table and picture, held bar at 0.0545
dc62c7ccf solver/matter: one_strength ocol option, plain pulse base, table of s2_a
4f3521232 solver/matter: one_strength plain pulse row in table and picture
0e2451e7d notes: WHICH_SOLUTION, which solution a one-strength collapse ends on
5c667b3c9 notes: solution 2 ends with a larger step cap; long rows in the table
```
(this report is added in a last commit.)

## Commands, exit codes, decisive lines

| command | rc | decisive line |
|---|---|---|
| `one_strength.py check` (r17) | 0 | 4 PASS |
| `one_strength.py check --mutate=floor` | 1 | FAIL edge, b - w(1) -6.48e-01 |
| `one_strength.py check --mutate=drop` | 1 | FAIL echo, 9.0e+00 |
| `one_strength.py check --mutate=noise` | 1 | FAIL smoothness, 7.1e-10 |
| `plot_one_strength.py --check` | 0 | PASS: 52 points, the stored picture is the same |
| `plot_one_strength.py --mutate=drop` | 1 | picture differs |
| `one_strength_table.py` (CSV, 9 logs) | 0 | s1 held 4 and 5 peaks, s2 held 0 |
| `check_csv_makers.py` / `--mutate=plant\|stale\|gone` | 0 / 1 / 1 / 1 | 1096 tracked CSVs, all named |
| `wrap_prose.py --since origin/main` | 0 | 0 of 407 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `check_la_sites.py` (solver/proof) | 0 | 3215 sites, 3215 exempt |

Runs (raw folder rounds): r3/r4 solution 1 tuned; r18 untuned (echo 2.3892 x 6, peaks .05451 .05450 .05450 .05431 .05223
.04651 .04268); r9 solution 2 tuned; r19 solution 2 untuned (same four peaks); r20 solution 2 ends at 900000 steps (s2_b
fade at 6 peaks, s2_c fade at 6, s2_a collapse at 5); r15 plain pulse (hovers at peaks .35 to .44, no echo).

## Not done

- The control "solution 2 with a second strength tuned stays longer on 2.9026 than with one": needs a nested
  double-double bisection (about 5 h or more), and float64 cannot resolve it. `run`/`run_dd` have no second-direction
  option.
- D = 4 (step 4); the plain pulse in double-double.
- J, c and d halving in double-double for step 1 (1 to 2 h each); only float64 and the cone change were measured.
- Hernanz not ported (D = 4 double null); its two points (characteristic edge, e^sigma anchor mode) are in the notes.
- No picture opened (dh370 has no `open`, and the Previews rule skips non-coordinator machines).

## Anything wrong in the notes

- Issue bracket for s2_a (-2.7e-4 to -2.4e-4) has no change of side on the light-ray edge (both ends collapse); the ray
  stage found -4.2935e-4 and the double-double reopen 7.5e-6.
- `cone_run.py` as given has no floor on b (b - w(1) reaches -1e2 and nan ends on the upper side) and its side flag was
  a peak threshold; both were replaced in `one_strength.py`.

## Proposed findings row

```
2026-12-31,dh370,"one_strength.py",rule-misfire,"numerical evidence: no tuned family ended on solution 1 at D 12; sol 1 untuned = tuned (6 echoes), sol 2 leaves 2.9026 after 3 half echoes, p_c moves 6e-9 with the edge cone; side flag on a peak threshold bisects a peak crossing, not a fade/collapse boundary"
```

## Proposed issue comment

#1331: tuned in one strength, no family ended on solution 1 at D 12 (numerical evidence, double-double, edge law of
notes/WHICH_SOLUTION.md). Solution 1's own data tuned or untuned hold echo 2.3892 for 6 half echoes (gain 0).
Solution 2's three families hold 2.9026 for 3 half echoes, then fade (s2_b, s2_c) or collapse (s2_a) with echo 2.92
to 3.03. The tuned strength moves by 6.1e-9 with the edge cone, against a bracket width of 5e-14, so the step 1 bar
is not met. Not done: second-strength control, D = 4, J/d in double-double. Branch wip/i1331-cutpick; raw
I1331-cutpick-dh370.
