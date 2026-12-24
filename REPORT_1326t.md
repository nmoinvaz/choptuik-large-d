# #1326: the third and fourth solutions at D 1291, and the walk down

## Verdict

Numerical evidence that a third echoing solution exists at large D. It starts from the M = 7 zero Z1 and was solved
from D 1291 to D 47 with harmonics to 11 free. It does not meet the task's residual bar of 1e-48 with harmonic 13 free
(2.2e-31 at D 1291). The fourth (Z2) was not solved: Newton did not converge. That does not show it is absent.

## Acceptance, Z1 at D 1291

| criterion | result | met |
| --- | --- | --- |
| control passes | second solution: Delta less 1.4e-28 off stored, residual 3.1e-59 | yes |
| full residual <= 1e-48 after harmonic 13 | 2.2e-31, full solve stopped at its floor | no |
| Delta inside the forecast [1.400107, 1.403585] | 1.402486272951 | yes |
| A within 1% of Z1's 4.3591 | 4.3991 (+0.92%) | yes |
| A more than 5% from the others | second 3.6908, known 2.7305 | yes |
| held Delta misses the final one by > 1e-20 | 1.8e-9, itself out of line (below) | yes |

## The solution

Limit at D = infinity, polynomial in 1/(D - 2), 4 to 7 points. The +- is the spread over fits, not a bound.

| rows | Delta | +- | w/w_inf | A | left-out test |
| --- | --- | --- | --- | --- | --- |
| harmonic 13 held, 23 D | 1.38529862 | 1.3e-7 | 1.186671 | 4.3651655 | PASS |
| harmonic 13 free, 10 D | 1.38529868 | 2.0e-7 | 1.186671 | 4.3651656 | FAIL |
| M = 7 zero Z1 | 1.386560 |  | 1.185592 | 4.359122 |  |

The fit misses the M = 7 zero by 1.26e-3 in Delta. That is about the size of the second solution's M = 7 to limit
shift in w/w_inf (+0.0011), which explains it but proves nothing. A prediction with no harmonic cut is still needed.
By the 1/n rule written before the fit, the verdict was "another solution". The bar held no truncation error.

Against t5's values (another start, `ladder_reduce.py`; shared: form S, the crates, the kernel), here minus t5:

| D | held | 13 free | 15 free |
| --- | --- | --- | --- |
| 58 (t5: h11 free) | +5.5e-10 | -1.6e-8 | -1.2e-8 |
| 47 (t5: h23 free) | -6.6e-8 | -6.8e-9 | +2.7e-10 |

## Disagreements and failures

- D 300 and 1291: freeing harmonic 13 moves Delta by 3.1e-9 and 1.8e-9. The neighbors suggest about 6e-10 and 8e-11.
  The cause is not known. Those full-solve rows have error "open". At D 300 harmonic 15 adds another 2.6e-9.
- A harmonic 15 solve from the held state at D 300 did not converge in 12 steps. It decides nothing.
- The full solves stop at a floor, and the first-order bound gain x |F| reaches 6e-2 (D 80). It is not usable there.
- The harmonic 13 free limit fails its left-out test at D 58, 80 (spacing too coarse), 250, 300 and 896. On D >= 250
  without D 300 it still misses by up to 1.5e-9. No bar was changed.
- At `--ddelta 1` the release rule passed harmonics 9 and 11 at D 1291 without taking their last steps (dDelta -5.3e-13
  and -5.2e-11).
- The kfreeze-21 first-order shifts are noise at these gains (D 360: -6.6e-10, after re-convergence +1.36e-8).
- Forecasts missed: the Z1 retry, the Z2 own-step run, the D 80 harmonic 13 value (-2.5e-8 against < 5e-9).
- Z2 at D 1291: not converged by held solve, full solve, or releases from the seed. Delta 1.3193 is not a solution.

## Commits

Branch `wip/i1326-third-solve`, from `origin/wip/i1326-third-seed`; tip b1b56df5 before this report.

- tools: `ks_gate.py --down/--ks0`, `third_solution_slopes.py`, `_fit.py`, `_csv.py`, `_compare.py`, `_limit.py`
- tables: `hp/data/third_solution{,_slopes,_compare,_limit}.csv`
- `SOFTWARE.md` folder list

Raw: choptuik-large-d-raw, folder `I1326-mm5/` (`third/`, `README.md`), commit 0bd9349c6.

## What ran

| command | rc | decisive line |
| --- | --- | --- |
| `first_order_mp.py point --M=7` (tuned, R 0.09, 0.10) | 0 | Delta_1 agree to 1.4e-13 |
| `second.sh second 1291 220 4 8 ...` | 0 | VERDICT second D 1291: PASS |
| `second.sh z1 1291 ...` | 2 | STOP, the held solve did not converge |
| `second_own.sh z1 1291 ...` | h13 143 | h13 stopped by hand; h11 state taken |
| Z2: `form_s.py jump`, held and `--jac qq` | 1 | NOT converged |
| Z2: `release_ls` from the seed | cap 2 h | not all harmonics released |
| `walk_own.sh z1 ...` | 2 | stop rule; went on with `walk_plain.sh` |
| `walk_plain.sh z1p ...` (to D 47) | 0 | stopped at D 47 as ordered |
| `h13full.sh`, `h15full.sh` (10 D) | 1 | NOT converged (stopped at the floor) |
| `h15held.sh 300 ...` | 1 | end state max \|F\| 5.5e-8 |
| `third_solution_csv.py ... --check` / `--mutate=low` | 0 / 1 | 0 differ / 141 differ |
| `third_solution_compare.py ... --check` / `--mutate=scale` | 0 / 1 | 0 differ / 12 differ |
| `third_solution_limit.py --rows=held` / `--mutate=point` | 0 / 1 | PASS / FAIL |
| `third_solution_limit.py` (13 free) | 1 | FAIL, five left-out points |
| `wrap_prose.py`, `proof_status_lint.py`, `check_links.py` | 0 | |
| `make_doc_index.py check`, `check_la_sites.py`, `check_csv_makers.py` | 0 | |

Series length: at kc 600 every state checked has max |F| <= 2.3e-27. The control, kc 40 at D 58, gives 2.1e-9.

## Not done

- Residual 1e-48 with harmonic 13 free.
- Z2 beyond D 1291 (left until the S1 run speaks).
- The walk below D 47 (stopped on order). D 45 and 46 not solved.
- A row error for harmonic 17 and above.
- The cause of the D 300 and 1291 rows.

## Notes

No error found in the repository's notes. `release_ls` at 0014a466 did not pass `--own` to its inner solves with
`--res od`; 1d21d341 fixes it.

## Recommended tasks

1. S1's next zero near w/w_inf 1.187 from the all-harmonic amplitude series.
2. Z1 at M = 9.
3. Diagnose the D 300 and 1291 full solves: the smallest singular values of the Jacobian with harmonic 13 free.

## Proposed findings row

numerical evidence: a third echoing solution at large D follows the M = 7 zero Z1. Form S, D 1291 to 47, harmonics to
11 free; D = infinity fit Delta 1.3852986 +- 1.3e-7 (spread), w/w_inf 1.186671, A 4.36517 (Z1 at M = 7: 1.386560,
1.185592, 4.359122). Residual with harmonic 13 free only 2e-31 at D 1291.

## Proposed issue comment

A third echoing solution is supported numerically, from the zero Z1. It is solved from D 1291 to D 47 with harmonics to
11 free. Its D = infinity fit gives Delta 1.3852986 +- 1.3e-7, omega/omega_inf 1.186671 and A 4.36517, near but not at
the M = 7 zero (1.386560, 1.185592, 4.359122). The fourth was not solved.

The acceptance table, commands and failures are in raw folder `I1326-mm5/` (commit 0bd9349c6) and branch
`wip/i1326-third-solve`.
