# Report: solutions 6 and 7 from the flow program (#1326)

## Verdict

The flow program in double-double decides the period of solution 6 from D 7.4 to 8.25 and does not decide that of solution 7.
Solution 6 agrees with the stored periods to 2.4e-12 at D 7.4 to 7.8 (accepted by the rule at D 7.6 and 8.25; D 7.4, 7.8 and 8
lack starts moved to both sides). Solution 7 at D 9.3 stalls at residual 1e-7 (first grid) and 4e-6 (fine grid) with h undecided,
and D 11.75 drifts; its starts, converted from the Python states, are the limit.

## Branch and commits (`wip/i1326-flow67`, tip listed in the last hc message)

- f5cef7b63 newmath: keep flow predict's core shift inside the cone series (the predict patch: c = min(th, -1.0), assert sum <= 0.8;
  control c = -0.3 is refused)
- 84692bef4, c9d8c6ee6, 2ddb94e9f notes (`notes/SIXTH_SEVENTH_FLOW.md`, indexes); 1c29dc483, 92ae2ff57, 0c9d23497 newmath
  (`flow67_periods.py`, `.csv`, `.svg`).
- Raw: folder `I1326-flow67-dh610` of choptuik-large-d-raw2, raw commit d38419e8 (r1 and r2 void).

## Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| `flow67_periods.py check <raw folder>` | 0 | flow67_periods.csv is the table of the logs |
| same with `--mutate=period`, `grid`, `moved` | 1, 1, 1 | differs from the table of the logs |
| `flow67_periods.py plot --check` / with `--mutate=period` | 0 / 1 | |
| `wrap_prose.py --since origin/main` | 0 | 0 of 456 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | |
| `check_links.py` | 0 | 4689 links checked, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | check: pass |
| `check_csv_makers.py` | 0 | |
| `solver/proof/check_la_sites.py` | 0 | |

## Periods (`solver/newmath/flow67_periods.csv`; error = spread of the solves, at least 1e-11)

| solution | D | period | grids | starts moved | accepted | new - stored |
|---|---|---|---|---|---|---|
| 4 | 5 | 11.16955146069 | 2 | +-1e-2 | yes | -3.6e-12 |
| 5 | 7 | 8.278286185236 | 2 | +8e-3 | no | +1.2e-9 |
| 6 | 7.4 | 8.87401499861201 | 1 | no | no | -9.9e-13 |
| 6 | 7.6 | 8.5322580851125 | 2 | +-9e-3 | yes | +5.1e-13 |
| 6 | 7.8 | 8.21789336108232 | 2 | +8e-3 | no | +3.2e-13 |
| 6 | 8 | 7.92795535629315 | 2 | no | no | -8.4e-13 |
| 6 | 8.25 | 7.59597908381849 | 2 | +-8e-3 | yes | -1.8e-7 (inside stored 4.6e-7) |

D 7.4, 8 (first grid), 8.25, 4 and 5 were made with the build before `cfl` (rtol 1e-12); D 7.6, 7.8 and the D 8 second grid
have rtol 1e-14 and cfl 5. No error below 1e-11 is stated, so no cfl 2.5 run was made.

## D 7.6 finding

Three faults: (1) predict moved the core by c = th (about -0.4) and the cone series diverged (patch above); (2) walks from
D 7.5 alone or a short base reached small residuals at wrong periods (8.577358 at 5.8e-6; 8.5321208 at 6.6e-7, 1.4e-4 below the
stored 8.532258085112), so a falling residual does not fix h; (3) the cure is D and h from the stored curve, with predict moving
only the fields. The period then wandered to -6e-5 (D 7.6) and -2.8e-3 (D 7.8) and returned.

## Not done

- D 7.8 -0.1 % start did not finish (residual 3.3e-9 at step 2 at the deadline), so D 7.8 is not accepted.
- D 7.4 and D 8: no +-0.1 % starts; D 7.4 no second grid.
- Solution 7: no period at any D. D 9.3 coarse and fine grids stall; D 11.75 drifts; the walk down from it and the element
  integration from both ends at D 9.3 were not started.
- Solution 5 at D 7 is not accepted (the -0.1 % start ended at residual 4e-5).
- Solution 6 below D 7.4: another task.

## Wrong or to check in the notes

- The older notes' R087 wording in `/home/nathan/Source/out-flow67/RELATIONS.md` (197 rows) differs from current main (230 rows);
  I used main.
- No wrong statement found in notes I read.

## Process slips

A 1 s foreground sleep and `sleep 0` in commands; an `rm -rf` of a void run folder; the status to t5 due at 09:25 went at 09:55.

## Proposed findings row (numerical evidence)

Flow program (double-double, cfl 5) decides solution 6 periods at D 7.4 to 7.8 to 2.4e-12 of the stored ones (accepted at D 7.6, 8.25); solution 7 at D 9.3 stalls at residual 1e-7 to 4e-6 with h undecided. Numerical evidence; error at least 1e-11.

## Proposed issue comment

Solution 6 from the flow program: D 7.4 8.87401499861201, D 7.6 8.5322580851125, D 7.8 8.21789336108232, D 8 7.92795535629315, D 8.25 7.59597908381849, each within 2.4e-12 of the stored period (D 8.25 within 1.8e-7, inside the stored 4.6e-7), errors at least 1e-11. D 7.6 and 8.25 pass the rule (two grids, starts moved by +-0.1 %); D 7.4, 7.8 and 8 do not have both starts. Solution 7: no period; the converted starts stall at D 9.3. Note `notes/SIXTH_SEVENTH_FLOW.md`, table `solver/newmath/flow67_periods.csv`, raw `I1326-flow67-dh610`.

## Relations (owner edits relations.csv; not edited here)

- R215: extend to solution 6 at D 7.4 to 7.8 ("...keeps the period it was given, as solution 5 at D 6 and solution 6 at D 7.5 to 7.8 show").
- R202: add kappa_h of 3.6e10 to 3.4e11 at 14 to 56 pieces for solution 5 at D 7 in float64.
- R087, R046, R047, R011: no change.
- New rows (topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, source) are in section 5 of the note.
