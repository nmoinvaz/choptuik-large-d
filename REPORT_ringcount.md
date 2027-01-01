# REPORT (ringcount, #1335): pairs of light rings of solutions 4 and 5 toward D = 3

Branch `wip/i1335-ringcount`, from origin/main 42143b921. Raw folder `I1335-ringcount-dh170` (raw2 0f71baf1). Note
`notes/RING_COUNT.md`, code `solver/newmath/ring_count.py`, figure `solver/newmath/ring_count.svg`.

## Verdict
1. Solution 4 has 1, 2, 2, 3, 4, 4 pairs at D 3.8, 3.6, 3.5, 3.3, 3.2, 3.15 (*numerical evidence*): the December forecast
   is met. The fourth pair (m = 3) ends at D 3.2028. No fifth pair at D 3.15; the swings n of the averaged ring are 3.68
   there. A fifth pair is expected at D 3.07 to 3.09 (*conjecture*, from n(D) and n - m at the four ends; the same
   method put the m = 3 end at 3.180 to 3.193 against 3.2028).
2. Solution 5 has 2 pairs at D 3.6 and 3 at D 3.5. D 3.45 is not stored, so no count there. Ends: m = 0 at 3.94036,
   m = 1 at 3.7431 +- 0.0013 (spread over extrapolation order; t5's 3.7452 +- 0.0015 is the same data through another
   function and agrees), m = 2 only in (3.5, 3.533). The m = 2 end is not to 1e-3: no stored state between.
3. The count is complete as far as four checks that can fail reach: index sum 0 at every D of both solutions, continuation of every
   ring through all stored D, the n(D) ceiling (solution 4 only), and window nets with a control at D 3.5.
4. R105: only one non-trivial test exists (solution 4 m = 3 partner zero 3.2049 against 3.2028, 2.1e-3). R106 not
   re-tested. R107 stays refuted.

## Commits (branch, oldest first)
- 207ee87c6 ring_count: add flow rotation number, multiple-shooting rings and planted selftest
- fbdeadddf ring_count: add the rt table command and the flow net and follow
- 364f881fc newmath: add fold and flow commands to ring_count
- f90c7e45f ring_count: extrapolate the ends by order, planted end check
- c2459d773 ring_count: add net and merge commands, seeds at their own D
- 241229610 ring_count: add ends table, figure and net summary
- b66594197 ring_count: add swings of the averaged ring and the next birth
- e02e57d4b ring_count: add notes on the pairs of solutions 4 and 5 toward D 3
- c794e5149 notes: correct the partner test and the window nets in RING_COUNT

## Commands (exit code, decisive line)
| command | exit | line |
|---|---|---|
| `ring_count.py selftest` | 0 | all checks passed |
| `selftest --mutate=wrap`, `--mutate=sense`, `--mutate=order` | 1, 1, 1 | FAILED (each mutation caught) |
| `ring_count.py ends --rings=ring_count_rings.csv --out=...` | 0 | all checks passed (index sum 0 at every D) |
| `ends --mutate=drop`, `ends --mutate=reference` | 1, 1 | FAILED: index sum of solution 5 D 3.6; reference end outside bracket |
| `ring_count.py svg --check`, `svg --check --mutate=shift` | 0, 1 | current; FAILED: svg is current |
| `ring_count.py swings --bg=BG4RC`, `swings --mutate=order` | 0, 1 | n(D) monotone; FAILED on the mutation |
| `wrap_prose.py --since origin/main` | 0 | 0 of 489 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 59 results in the reference |
| `check_links.py` | 0 | 5041 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 3638 sites, 3638 exempt |
| `check_csv_makers.py` | 0 | 1597 tracked CSVs |
| `check_numbers.py --selftest` | 0 | 0 items differ from the natural run when every check starts at 100 digits |

## Not done
- Solution 5: m = 2 end to 1e-3 (needs a solved state at D about 3.51 to 3.52, a new walk); the count at D 3.45 and the
  m = 3 pair (no state below D 3.5); n(D), so no swings ceiling.
- R106 at any end; the window nets at D 3.533, 3.567, 3.6 are negative results and nets miss rings (wide nets found 8 of
  14 rings of solution 5).
- The fold extrapolation of solution 4 m = 0 (spread 0.11) and the m = 0 bracket of solution 5 above 3.94 are no tests.
- The fifth pair of solution 4 (D about 3.07) is not observable in the stored states (D >= 3.15).

## Wrong or unclear in other notes
- `flow_rings.py check` crashes on main (findings row added).
- `flow_ends.csv` solution 4 "last" 3.9272078 is superseded by 3.92747 (ringfix).
- `flow_ends.csv` solution 5 "last" and my fold use the same three tables, so they do not check each other.
- My own first claim that solution 4's m = 2 partner has a stable window in (2, 2.5) was wrong: it is stable at D 3.25
  and 3.3 at rotation numbers 2.5634 and 2.6248 (corrected in the note).
- Solution 5 m = 2 forecast (3.58 +- 0.04) missed: the end is below 3.533.

## Proposed findings row (status: numerical evidence)
Solution 4 has 4 pairs of light rings at D 3.15 to 3.2 (ends 3.9275, 3.6496, 3.3869, 3.2028) and solution 5 has 3 at D 3.5 (m = 2 end in (3.5, 3.533), m = 1 at 3.7431 +- 0.0013); a fifth pair of solution 4 is expected near D 3.07 to 3.09 (conjecture). Note RING_COUNT.md.

## Proposed issue comment
Solutions 4 and 5 toward D = 3 (notes/RING_COUNT.md, branch wip/i1335-ringcount, raw2 I1335-ringcount-dh170).

| scenario | result |
|---|---|
| solution 4 pairs at D 3.8, 3.6, 3.5, 3.3, 3.2, 3.15 | 1, 2, 2, 3, 4, 4 |
| solution 4 m = 3 end | 3.2028; no fifth pair at D 3.15 |
| solution 4 m = 4 birth | D 3.07 to 3.09 (conjecture) |
| solution 5 pairs at D 3.6, 3.5, 3.45 | 2, 3, not stored |
| solution 5 ends m = 0, 1, 2 | 3.94036; 3.7431 +- 0.0013 (order spread); in (3.5, 3.533) |

## Relations
| id | status |
|---|---|
| R105 | partly confirmed: one non-trivial test (2.1e-3, solution 4 m = 3); not testable for solution 5 |
| R106 | not re-tested; the n - m version is low in the same direction (back-test 0.010 to 0.023) |
| R107 | refuted again (solution 4 has 4 pairs at D 3.15 and a fifth is expected) |
