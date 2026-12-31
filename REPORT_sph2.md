# REPORT: nonspherical modes on solution 2 near four dimensions (#1335)

Machine dh170-fedora. Finished 2026-12-31 14:05 UTC (cap 15:26). Status word for every result: *numerical evidence*,
float64 only. Notes: notes/NONSPHERICAL_SECOND.md. Code: solver/newmath/nonspherical_second.py. Tables:
solver/newmath/nonspherical_second_rows.csv, _verdict.csv, _ladder.csv.

## Verdict

Nonspherical modes grow on solution 2 on both sides of D = 4. Found at D = 4.13125: two scalar-type modes at each of
l = 2, 3, 4, one test-field mode and one vector-type mode at each l. Found at D = 3.93125 (scalar type): two at l = 4,
one at l = 3 that pass the constraint bar, and three more at l = 2 and 3 that miss it by a factor of 1 to 3 (M_t 1 to
3×10⁻³ against 10⁻³). No winding count was made, so these are "found", not "counted".

| solution 2, D | type | l | growing modes found | rates (Re λ) |
|---|---|---|---|---|
| 3.93125 | scalar | 2 | 0 kept (4 growing, none passes) | +1.603, +0.635, +0.543, +0.315 (dropped) |
| 3.93125 | scalar | 3 | 1 kept (+1 marginal) | +0.334 (+0.535) |
| 3.93125 | scalar | 4 | 2 | +0.461, +0.314 |
| 4.13125 | scalar | 2, 3, 4 | 2, 2, 2 | l 2: +0.552, +0.197; l 3: +0.375, +0.144; l 4: +0.229, +0.055 |
| 4.13125 | vector | 2, 3, 4 | 1, 1, 1 | +0.250, +0.159, +0.062 |
| 4.13125 | test | 2, 3, 4 | 1, 1, 1 | +0.271, +0.175, +0.073 |
| 4.53125 | scalar | 2, 3, 4 | 2, 1, 0 | l 2: +0.403, +0.048; l 3: +0.096 |
| 4.53125 | vector, test | 2 | 1, 1 | +0.096, +0.045 |
| 4.73125 | scalar | 2, 3, 4 | 2, 0, 0 | l 2: +0.340, +0.008 |
| 4.93125 | scalar | 2, 3, 4 | 1, 0, 0 | l 2: +0.285 |
| 5.03125 | scalar | 2, 3, 4 | 1, 0, 0 | l 2: +0.260 |
| 5.43125 | scalar | 2 | 1 | +0.183 |
| 5.73125 | scalar | 2 | 1 | +0.145 |
| 5.93125 | scalar | 2, 3, 4 | 1, 0, 0 | l 2: +0.125 |

Where each growth stops (scalar): l = 4 before D 4.53, l = 3 before D 4.73, the second l = 2 mode between 4.73 and 4.93.
One scalar l = 2 mode still grows at D 5.93125 (+0.125); a line through its last three rates reaches zero near D = 7,
which is a line through three points. Vector and test at D ≥ 4.73 did not converge (boundary rows at x = 1), so "none
converged" there is not "none grow". Every ± in the notes is a difference between two runs of the same mode (grid, time
step, x_min), named in the column `dre_max`; none is an enclosure. `dre_max` ≤ 2.5×10⁻⁴ for every kept growing row.

## Commits (branch wip/i1335-sph2, on origin/main 5382f3f8c)

Tip before this file: 62f5e8f04. 17 commits, oldest first: 978030143, 5f37cdf96, dea7baa5c, 2b78b516c, f55582150,
6086460e0, 64fe4573a, b1f4cbbcb, cd38ecb9a, eec24c7b9, 0edc6f934, 9ea83ae2f, 1ea09c17a, d14d855b1, 6c7c3d559,
8e3fff87c, 62f5e8f04. Raw: choptuik-large-d-raw2, folder I1335-sph2-dh170, commit 46c770f0.

## Commands, exit codes, decisive lines

All from solver/newmath with the venv python, `nice -n 10`, one thread. Logs are in the raw folder (`r2/final/` for the
controls).

| command | exit | decisive line |
|---|---|---|
| `state` (solution 1, D 3.5, .rts) | 0 | checks ok |
| `score` road l = 2 (time domain) | 0 | both stored rates kept, miss 0.0 |
| `score` road l = 3 | 0 | both kept, miss ≤ 1e-6 |
| `score` on `shiftbg` background (1.01) | 1 | FAIL nearest kept none |
| `score` on `sw rates --mutate=coupling` | 1 | FAIL nearest kept none |
| `score` on `sw --wrongl=1` | 1 | FAIL nearest kept none (E_tr 0.32, G_tt 0.28 for the mode that passed M_t) |
| `road` (frequency domain, l = 2) | 0 | +0.442720+1.178028i, miss 2.3e-4 (bar 1e-3) |
| `road --mutate=shift` | 1 | FAIL l 2: +0.447820 +0.975730i, largest miss 2.0e-01 |
| `road --mutate=coupling` | 1 | FAIL l 2: −0.787108 +1.073944i, largest miss 1.2e+00 |
| `sample --mutate=p`, then `sw bg` | 1 | tt 8.9e-02 (bar 1e-5) |
| `sample --mutate=norm`, then `sw bg` | 1 | tt 5.2e-05 (bar 1e-5) |
| `sw plant` D 5.03125 l = 2 | 0 | PASS; leading mode kept (M_t 7.0e-6), +10⁻² on K dropped |
| `sw plant --eps=0` | 1 | FAIL: the same with 0 added to K is kept |
| `wrap_prose.py --since origin/main` | 0 | 0 of 437 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3918 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1311 tracked CSVs |
| `check_la_sites.py` (solver/proof) | 0 | 401 files |
| `make_tables.sh` rerun | 0 | no diff in the three CSVs |

## Forecast score (forecast.md, written 03:55 UTC before the first solution 2 run)

12 of 15 cells match (table in the notes, section 6). Misses: D 4.13 scalar l = 4 (forecast 1, found 2); D 5.93 scalar
l = 2 (forecast 0, found 1); vector D 4.13 l = 4 (forecast 0, found 1). D 3.93 forecasts: l = 2 "3 or more kept"
missed (0 kept); l = 3 "2 to 3" missed (1 kept); l = 4 "2" hit; "M_t falls below 1e-3 at x_min 0.0004" missed;
"M_t falls 2× at dxi 0.014" missed.

## Not done

- D = 3.73125: sampled background misses the bar 1e-5 (8e-5 at best, nt 512 and 1024, Nq 400 and 800).
- D = 3.93125: vector type and test field not run. The marginal scalar modes have an M_t floor of 1 to 3e-3 that does
  not fall with x_min (0.0016, 0.0008, 0.0004) or with spacing (0.014 against 0.02). Cause not found. The background
  solves the equations to 7e-7 at Nq 800.
- No winding count of any family; l ≥ 5 not run; vector and test at D ≥ 4.73 unconverged.
- Both the frequency-domain and the time-domain road passed, but the frequency domain cannot be used on solution 2 at
  D 4.13 (c − x < 0 over x ≈ 0.04 to 0.17, minimum about −0.0063).

## Wrong or limiting in the existing notes and code (not changed)

1. `round_edges.py` and `cone_match.py` assume c − x > 0 everywhere. On solution 2 at D 4.13 this fails, so their
   method does not apply there; the time-domain route is the only one used for solution 2.
2. `scalar_waves.py`'s auto-refine (x_min × 0.6 twice, only marginal modes) stops near x_min 0.0036 and keeps nothing
   at D 4.13. M_t of a physical growing mode there is 0.65, 1.6e-2, 1.2e-4 at x_min 0.01, 0.004, 0.0016, so the default
   filter drops physical modes unless x_min is set by hand (`--refine=0`). Unphysical modes keep M_t 0.6 to 0.9.
3. `scalar_waves.py bg` fails for D 3.73125 at every sampling tried and for D 3.93125 at Nq 400.
4. A mode with the wrong l does not change M_t or M_r; only E_tr and G_tt fire, so a filter on M_t and M_r alone cannot
   fail that control.

## Proposed findings row

```
F<n>, D 3.93 to 5.93: nonspherical modes found on solution 2 at l = 2 to 4 for D 4.13 (scalar 2 each, vector 1,
test 1) and at D 3.93 (scalar l = 4 two, l = 3 one); l = 2 scalar still +0.125 at D 5.93. Found, not counted.
Numerical evidence.
```
(about 270 characters)

## Proposed issue comment (#1335)

Solution 2 has growing nonspherical modes on both sides of D = 4, found by the time-domain route (the frequency-domain
route needs c − x > 0, which solution 2 does not have at D 4.13). At D 4.13125 each of l = 2, 3, 4 has two scalar-type
modes (l = 2: +0.552, +0.197), one test-field mode (+0.271, +0.175, +0.073) and one vector-type mode (+0.250, +0.159,
+0.062). At D 3.93125 the scalar type has two at l = 4 and one at l = 3 that pass the constraint bar, plus three
marginal ones at l = 2 and 3 (M_t 1 to 3e-3). Scalar l = 4 ends before D 4.53 and l = 3 before D 4.73. One scalar l = 2
mode still grows at D 5.93125 (+0.125). D 3.73125 was not reached: its background misses the bar. The modes are found,
not counted. Numerical evidence; the road reproduces solution 1's stored l = 2 and l = 3 rates, and every control fails
as it should. Branch wip/i1335-sph2, raw I1335-sph2-dh170 in choptuik-large-d-raw2.
