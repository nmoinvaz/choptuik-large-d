# ringfifth report (#1335)

## Verdict

1. Pair 2 (m = 2) of solution 5 ends at D = 3.5087 ± 0.0010 (fold, orders 1, 2, 3 give 3.5093, 3.5085, 3.5084; the ± is
   the spread over order, not an enclosure). Bracket: present at D 3.507, absent at 3.5095 and 3.515 (window nets of 115
   and 70 starts, index sum 0). Forecast 3.518 ± 0.012: met. *numerical evidence*.
2. The partner zero of R105, 3.5102, is above the bracket by 0.7×10⁻³ to 3.2×10⁻³. It is not the end. Solution 4's m = 3
   was +2.1×10⁻³ the same way. The fold won the D 3.5095 test that was written down beforehand.
3. D 3.45 holds three pairs (m = 0, 1, 2), six rings, index sum 0. Pair 3 is not found by a window net of 47 starts (weak
   evidence of absence). The ray of pair 2 has 4.497 turns there; the forecast 5.3 ± 0.3 is missed.
4. Second grid (G2): the six rings of D 3.45 match to 3×10⁻⁵ or better in X and P, and five of six traces match within
   10⁻³. The trace of the m = 0 partner (−23243) differs by 1.2×10⁻³: above its bar, not loosened, cause not found. Pair 2
   is absent on G2 at D 3.515 too (70 starts).
5. Solution 4 at D 3.10 and 3.08 is not done, as instructed. The RT walk there is about ten times over an 8 h cap on one
   thread (win2 needed 1 to 1.1 h per D at M 224), and another agent walks it with the flow program. Its forecast numbers
   (n(3.10) 3.98 to 3.99; a fifth pair born at 3.07 ± 0.02, absent at 3.10) stay untested.

## Commits (branch wip/i1335-ringfifth, built on wip/i1335-ringcount c794e5149)

ring_count.py and RING_COUNT.md are not on main, so this branch carries the ringcount commits beneath it.

| commit | content |
|---|---|
| a28d26bcd | `ring_fifth_rings.csv`, `ring_fifth_ends.csv`, `ring_grid_compare.py`, two rows in `data/csv_makers.csv` |
| 8635bea8c | `notes/RING_FIFTH.md`, regenerated `notes/README.md` and `SOFTWARE.md` folder list |
| last | `REPORT_ringfifth.md` (drop it) |

Raw output: `I1335-ringfifth-dh170/` in choptuik-large-d-raw2, main c1b667a7. The ring tables `met/` and `met2/` (73 MB) are
left out; `flow_rings.py table` remakes them from the states.

## Commands

| command | exit | decisive line |
|---|---|---|
| `flow_period solve` G1, D 3.515 to 3.45 (10 states) | 0 except D 3.475 | 2 to 3 Newton iterations each, last residual ≤ 2.7×10⁻¹⁸ |
| `flow_period solve` D 3.475 (step 0.025 from nodes 0.008 apart) | 1 | residual rose 0.563 to 0.938, unsolved after 5775 s; redone as steps of 0.01 |
| `flow_period solve` G2, D 3.515 without predictor | killed | residual 2.66, step 0.000 after 11553 s; redone from the regridded G1 state |
| `flow_period solve` G2, D 3.515 and 3.45 | 0 | last residuals 6.0×10⁻¹⁸ and 1.1×10⁻²¹ |
| `flow_period solve` G2, D 3.507 | stopped | cost; not needed for the G2 ring check |
| `ring_count.py flow` and `net` (G1 and G2) | 0 | "all checks passed", index sum 0 at every D |
| `ring_count.py ends --rings=ring_fifth_rings.csv` | 0 | solution 5 pair 2: bracket 3.507 to 3.5095, fold 3.50874 |
| `ring_grid_compare.py g1 g2 --solution=5` | 1 | 1 of 6 above its bar: pair 0 partner trace +1.2×10⁻³ |
| `ring_grid_compare.py ... --mutate=shift` / `--mutate=drop` | 1 / 1 | both controls fire |
| `wrap_prose.py`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, `check_la_sites.py` | 0 | all pass after `make_doc_index.py write` |
| `check_numbers.py --selftest` | 0 | 0 items differ from the natural run when every check starts at 100 digits |

## Not done

- Solution 4 at D 3.10 and 3.08 (above).
- A G2 state at D 3.507, so the fold end is not recomputed on G2.
- Pair 3 is searched only in X 0.0015 to 0.0055, P 550 to 1800 at D 3.45.
- The G2 trace miss of the m = 0 partner is not traced to a cause (no third grid).

## Wrong or unclear in the notes

- `ring_count.py fold --log` raises ValueError on rows with negative y (pairs 0 and 1 of solution 5); it works on a one-pair file.
- RING_COUNT.md section 8 lists the solution 5 count below D 3.5 and the m = 2 end as not done; RING_FIFTH.md does them.
- The forecast put the pair 2 ray at 5.3 ± 0.3 turns at D 3.45; found 4.497. The turns at the end are 4.23, not near 5.

## Proposed findings row

*numerical evidence*: Solution 5's m = 2 pair ends at D 3.5087 ± 0.0010 (fold spread), bracket (3.507, 3.5095); D 3.45 holds three pairs, six rings. The R105 partner zero 3.5102 lies above the end, as for solution 4's m = 3 (+2.1×10⁻³). G2 agrees to 3×10⁻⁵ in X and P; one trace of 6 is 1.2×10⁻³ off.

## Proposed issue comment

Solution 5, pair m = 2, ends at D 3.5087 ± 0.0010 (fold, orders 1 to 3; present at 3.507, absent at 3.5095 and 3.515, index sum 0 at each). The partner zero 3.5102 is above the end by about 2×10⁻³, the same sign as solution 4's m = 3. D 3.45 has three pairs and six rings. A second grid reproduces the rings to 3×10⁻⁵ in X and P; the trace of one very hyperbolic ring differs by 1.2×10⁻³, above the 10⁻³ bar. Solution 4 below 3.15 is left to the flow walk. Note: RING_FIFTH.md.

## Relations

| id | verdict |
|---|---|
| R105 | partner zero 3.5102 is above the end (+0.7×10⁻³ to +3.2×10⁻³); same sign as solution 4's m = 3; *numerical evidence*, not a test of whole rotation |
| R106 | not tested |
| R107 | does not bear on solution 5 |
| R035, R005, R108, R123 | not tested |
