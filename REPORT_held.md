# held (#1326): is the period of solutions 1 to 6 at D = 4 held by flow_period

## Verdict

Solutions 1 to 4 are held at 0.1 % (solution 4 on the + side only). Solution 5 is held at 10⁻⁹ only. For solution 6 the
test was not completed. Status: *numerical evidence*.

| solution | μ, h free (a) | h held +0.001 % (c) | +0.1 % (c) | −0.1 % (c) | period error μ allows | stated error |
|---|---|---|---|---|---|---|
| 1 | 5.6×10⁻²⁷ | 3.1×10⁻⁷ | 3.1×10⁻⁵ | 3.1×10⁻⁵ | 6×10⁻²⁵ | 6.4×10⁻¹⁴ |
| 2 | 1.5×10⁻²⁷ | 5.6×10⁻⁹ | 5.5×10⁻⁷ | 5.8×10⁻⁷ | 2×10⁻²³ | 1.7×10⁻¹² |
| 3 | 1.5×10⁻²⁷ | 3.1×10⁻¹¹ | 2.9×10⁻⁹ | 3.3×10⁻⁹ | 5×10⁻²¹ | 1.9×10⁻¹¹ |
| 4 | 1.1×10⁻²² | 4.8×10⁻¹⁴ | 4.2×10⁻¹² | not converged | 3×10⁻¹³ | 3.4×10⁻¹¹ |
| 5 | 2.7×10⁻²⁴ | 10⁻⁹ off: 4.0×10⁻²² | not completed | not run | 1.3×10⁻¹⁰ | 7.6×10⁻¹⁰ |
| 6 | 5.1×10⁻²¹ | not completed | not completed | not run | 3×10⁻⁴ | 1.9×10⁻¹² |

- The planted blind solve falls back to the level of (a) for solutions 1 to 3, so the test can fail. It did not converge
  for solution 4 and was not run for 5 and 6.
- Solution 6: the 3×10⁻⁴ assumes all of the residual lies along the weakest direction. To first order the residual left
  moves the period by 2×10⁻¹⁶. With h free from 10⁻⁹ off it returns within 1.3×10⁻¹⁵.
- The 0.1 % solves of solutions 5 and 6 run detached since 07:53 UTC and end by about 09:40 UTC (NEXT.md).

## Commits (branch wip/i1326-held, from ca51d7b1d)

`c227eff0b` to `ec2938aa5`: the key `hold=1`, `solver/newmath/held.py`, `held.csv`, `held.svg`, section 6 of
[notes/FLOW_PERIOD.md](notes/FLOW_PERIOD.md). `8aa33d824`, `7d6093b36`, `a095d6b96`, `ba01d8b13`: solution 6's further
run, its last rows, and the corrected wording. The last commit is this file.

Raw: folder I1326-held-mm5 in choptuik-large-d-raw3, `9c127e8`.

## Commands

| command | exit | decisive line |
|---|---|---|
| `python3 solver/newmath/held.py verify solver/newmath/held.csv` | 0 | every bar passes but the expected ones |
| the same with `--mutate=held` | 1 | |
| the same with `--mutate=blind` | 1 | |
| `held.py plot solver/newmath/held.csv --check` | 0 | held.svg is current |
| `wrap_prose.py --since origin/main` | 0 | 0 of 515 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py write`, then `check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | |
| `check_csv_makers.py` | 0 | |

The expected failures of `verify`: solution 6's allowed error is above the stated one, and solution 5 held 10⁻⁹ off is
146 times above its free solve, under the factor of 1000 that was set for shifts of 0.001 %.

## Forecast

Scored in the raw folder's forecast.md. Missed: (a) is lower than forecast for solutions 1 to 3, and (c) is lower for
solutions 3 and 4. The grids do not agree to 10 % for solutions 4 (1.7 times) and 6 (14 times).

## Not done

- Held solves of 5 and 6 at 0.1 % (running). No −0.1 % solve of either.
- No run with fewer than 50 powers: the first grid already has 50. 64 was run.
- The other matching distances (x1 = 0.15, 0.3) have the free solve and the first-order value, no held solve.
- The test with `solver/rt`.
- The second grid of solution 3: its free solve was stopped after two steps. Only its first-order value exists.

## Wrong on the way

An earlier text of section 6 (in `ec2938aa5`) said that solutions 5 and 6 were too stiff for the shifts and that the
held solves of solution 6 did not converge. Neither was shown: the solves were stopped after one to three steps, and
solution 5 had none at 0.1 %. Corrected from `7d6093b36` on.

## Relations

- R087 (smoothness on the cone sets the period): not tested here. A held period agrees with it.
- R215 (a solver that damps the direction keeps the period it was given): neither confirmed nor refuted. The solver it
  names was not run.
- New row, no id: flow_period's period at D = 4 is held at 0.1 % for solutions 1 to 4, *numerical evidence*.

## Proposed findings row

At D = 4, flow_period holds the periods of solutions 1 to 4: held 0.1 % off, the closing error stays
above the free solve's by 10¹⁰ or more and grows with the shift (*numerical evidence*). Solution 5 was held at 10⁻⁹
only; the test of solution 6 was not completed.

## Proposed issue comment

Held the half period fixed in flow_period at D = 4. Solutions 1 to 4: at 0.1 % off, the closing error stays far above
the free solve's and grows with the shift, and a planted blind solve removes it for 1 to 3. Solution 5: done at 10⁻⁹
only. Solution 6: not completed. Details in notes/FLOW_PERIOD.md section 6.
