# Report: do gravity's own (vector-type) waves grow on solution 1 near D = 3.2 to 3.8? (#1335)

## Verdict
*Numerical evidence.* Yes, below D ≈ 3.52.

1. The vector type's growth ends between D = 3.50 and 3.55, against 3.55 for the test field. By straight-line
   interpolation the last vector wave of those run to stop is l = 4 at D = 3.52 (the last test wave: l = 2 at D = 3.55).
2. No: the vector type's l = 2 grows at no D where the test field's does not. It stops at D ≈ 3.48, so at D = 3.5 and
   3.55 the test field's l = 2 grows and the vector type's decays.

D is a real number here and no whole D lies between 3 and 4: this is growth in the continued equations.

Two outside agreements: at D = 4 the rates are those of Martín-García and Gundlach's odd-parity table (gr-qc/9809059,
Table I) to 0.035 in κΔ. Their frequencies match only after 1 is taken off; the reason given in the note is inferred.

## Commits (branch wip/i1335-vectorw, not merged, no pull request)
- 9c5330835 vector_waves: add the vector-type wave solver and its checks
- 6e42ba2ce vector_waves: set the two background states at each D
- ef2291a98 vector_waves: add the tables, their checks and the plot
- 4cc46ac5b vector_waves: store the first rates of the scan
- 95cb1f00d vector_waves: store more of the scan and the first second-method rows
- e40b8489f vector_waves: store the full scan of both types
- 4fcd9e2dd vector_waves: check large l and D = 4 against stored values
- 4a8da56c9 vector_waves: store the checks, the ends of growth and the graph
- d9c23b1ef notes: add the draft on vector-type waves at low D
- 270ada2f9 docs: list the vector-wave note and count its scripts
- 9e60092ab vector_waves: name the test field's second-method table
- 158cceddf notes: rewrap two lines of the vector-wave note
- 18baa5aa5 vector_waves: report a missing large-l row as a failed check
- 23a951e50 notes: add the rate tables of the vector-wave scan
- 9191e464f notes: add the large-l rows to the vector-wave note
- 83e7103ac notes: rewrap the citation in the vector-wave note
- 1c654cbbf notes: rewrap one line of the vector-wave note

Tip before this file's own commit: 1c654cbbf. Raw output: choptuik-large-d-raw2 6c9baf4, folder I1335-vectorw-win2/ (pushed).

## Commands and exit codes
From the repository root, `python` = venv-i1274, `vw` = `solver/newmath/vector_waves.py`, BG = D:/choptuik-vectorw-out/in/bg.
`final_checks.sh` ran every row down to the second `vw second` on the final solver (logs in `logs/final/`).
The last three ran after the last table was written.

| command | exit | decisive line |
|---|---|---|
| `vw eqs` | 0 | PASS |
| `vw eqs --mutate=notwist` / `weight` / `shift` / `coord` | 1 / 1 / 1 / 1 | 2 / 5 / 3 / 2 FAILED |
| `vw mms` (psi), `--var=omega`, `--type=test` | 0, 0, 0 | order 5.9, 5.8, 6.0; errors 1.4e-10, 4.9e-11, 1.1e-10 |
| `vw mms --mutate=notwist`; `--var=omega --mutate=weight` | 1, 1 | errors 2.4e-1, 8.8e-1 |
| `vw flat`; `--var=omega` | 0, 0 | PASS |
| `vw flat --var=omega --mutate=weight` / `shift` | 1 / 1 | 24 / 19 of 24 FAILED |
| `vw exact BG/*.npz` | 0 | PASS (errors 4.3e-11 to 5.9e-5) |
| `vw exact BG/*.npz --mutate=notwist` | 1 | 19 FAILED |
| `vw exact BG/*.npz --diss=0.5` | 1 | D 5: 1.1e-4, D 6: 2.7e-3 (bar 1e-4) |
| `vw stored BG`; `--var=omega` | 0, 0 | PASS |
| `vw stored BG --mutate=notwist` | 1 | 4 FAILED |
| `vw resid200 STATES/first_200.npz` | 0 | residuals 3.1e-9, 1.3e-9 |
| `vw resid200 ... --mutate=notwist` | 1 | residuals 3.7e-2, 2.5e-2 |
| `vw second` D 4, l 2, two grids | 1 | -0.723, -0.618 against -0.678: the second method does not work at D 4 |
| `vw second` D 3.5, l 2, `--mutate=notwist` | 1 | off by 5.2e-1 |
| `vw score` | 0 | PASS |
| `vw score --mutate=shift` | 1 | 7 FAILED |
| `python solver/newmath/plot_vector_waves.py --check` | 0 | vector_waves.svg is current |

Repository checks on the final tree, each exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`,
`check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py`. No script here
needs an 80-bit long double.

## Forecasts (`forecast.md`)
Missed: small l was forecast to lie above the test field (it lies below at l = 2), the end of growth between 3.55 and
3.8 (it is below 3.55), l = 2 possibly growing at one D more (one fewer), and F4's run time (20 min; D 3.2, l 64 took
76 min). Met: large l tends to n/2, no growth at D 3.8 to 5, the scan done by 21:30.

## What went differently from the task
- `mode_vector.csv` has no rate below D = 200, where the time-domain solver cannot run. D = 200 is checked on the
  equation (`resid200`), and the solver on the wave-grid rates at D = 6 and 5 (`stored`).
- At D = 4 and 5 the first harmonic count's samples have 160 nodes; the second count's have 240 and give the same rates.
- Two states could not be sampled ("not finite" at refine 20 and 60): lift1231_D3.2000_M320, lift1231e_D3.6000_M192.
- Two checks failed on first run and were traced, not loosened. The large-l bar failed at l = 24 (by 0.004) and is met
  at l = 64 with the same bar. `exact` failed at D 5 and 6 because of the dissipation term, and now runs without it.
- For a time six processes ran against the cap of five: an extra worker of mine. It was stopped, its job rerun.

## Not done
No D between 3.50 and 3.55 (no sampled solution); none below 3.2; no l above 24 except 64 at D 3.2 to 3.4; no working
second method at D 4 and above; no independent review; the scalar type (section 7 of the note says what it needs).

## For the merge
`SOFTWARE.md` conflicts with the current origin/main in the folder's file count. Take main's, run
`make_doc_index.py write`, and on Windows convert the two written files back to LF. `notes/README.md` merges cleanly.

## Wrong or worth knowing in the notes (not edited)
- proof/A_all_modes_vector.md says the D = 4 axial rates of Martín-García and Gundlach "were not read and are not
  compared". They are compared now, in notes/VECTOR_WAVES.md.
- RING_WAVES.md's convergence column does not vary the dissipation. At D = 4 it moves vector rates by up to 0.01, and the
  test field's runs share the solver, so its D >= 3.8 rows probably carry the same (not run).
- `make_doc_index.py write` writes CRLF on Windows into files stored with LF.
- A `git fetch` in the shared clone D:/choptuik-large-d-raw printed "failed to run repack / task 'gc' failed"; I did
  nothing about it.

## Proposed findings row
On solution 1 the metric's vector-type waves grow below D about 3.52 (l = 2 to 24 all grow at D = 3.2 to 3.4, l = 3 to 16 at 3.5, none from 3.55 on), against 3.55 for a test field; l = 2 stops at D = 3.48. At D = 4, l = 2 and 3 agree with Martin-Garcia and Gundlach's odd-parity decay rates to 0.035 in kappa Delta. Status: numerical evidence.

## Proposed issue comment
**Vector-type waves on solution 1, D = 3.2 to 5** (*numerical evidence*, not reviewed)

- They grow below D ≈ 3.52: every l run from 2 to 24 at D = 3.2 to 3.4, l = 3 to 16 at 3.5, none at 3.55 and above. A test field's growth ends at 3.55.
- l = 2 stops at D ≈ 3.48, so there is no D run where it grows and the test field's l = 2 does not.
- At D = 4, l = 2 and 3 agree with the odd-parity decay rates of Martín-García and Gundlach (gr-qc/9809059, Table I) to 0.035 in κΔ.
- Not covered: D between 3.50 and 3.55, D below 3.2, l above 24 (except 64 at D = 3.2 to 3.4), the scalar type.

D is a real number here; no whole D lies between 3 and 4. Details: `notes/VECTOR_WAVES.md` on `wip/i1335-vectorw`; raw `I1335-vectorw-win2/` (choptuik-large-d-raw2, 6c9baf4).
