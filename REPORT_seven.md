# Solution 7 toward four dimensions (#1326)

## Verdict

*Numerical evidence.* Solution 7 is accepted at D 5, 6 and 7. The step rule passes its one blind test, at D 5.
**D 4.5 and D 4 are not reached**, so the forecasts 3.125 and 3.708 and the 13 modes at D 4 are not tested.

| D | period of solution 7 | error (spread of the finer solves, not a bound) | step from 6 | rule | rule minus step | growing modes |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | not reached | | | 3.708 | not tested | not tested |
| 4.5 | not reached | | | 3.125 | not tested | |
| 5 | 19.136887221606 | 1.2e-8 | 2.657478 | 2.657747 | +0.010 % | 13 |
| 6 | 14.291849970900 | 3.1e-9 | 1.916786 | 1.924847 | +0.42 % | 13 |
| 7 | 11.033541221794 | 2.0e-9 | 1.379720 | 1.387224 | +0.54 % | |
| 9.3 | 7.260914428485 | 5.6e-10 | | | | |

- The D 5 forecast (step 2.658, period 19.1374, within 1.2 %) held.
- D 6 and 7 are above the rule's stated range. My forecast file has no blind forecast there.
- The walk stopped at D 4.69 (period 20.964761442057, one solve, not accepted). At D 4.6848 Newton stalls at residual
  1.9e-7 from a start at 1.6e-6. The periods stay smooth up to there. The cause is not found.
- Known case: solution 6 at D 7 returns the stored period within 2e-12 (bar 1e-10).

Figure: `solver/newmath/flow_seven.svg`. Note: `notes/FLOW_SEVEN.md`.

## Commits

Branch `wip/i1326-seven`, tip `2a5baa014`, 31 commits over origin/main. I rewrote the commit messages once, near the
end, to add the missing bodies. Tips seen before 17:57 UTC have other hashes. The tree did not change in that rewrite.

The work, in order:

- `newmath:` the program `flow_seven.py` (start, walk, moved, table, check, plot, modes, count, drift, known) and its
  tables `flow_seven{,_solves,_drift,_modes}.csv`, `flow_seven.patch`, `flow_seven.svg`.
- `notes:` `FLOW_SEVEN.md`, plus the regenerated `notes/README.md` row and `SOFTWARE.md` folder count.
- Last, and to be dropped: `REPORT_seven.md`.

`SOFTWARE.md` conflicts with today's origin/main (the folder counts). Run `make_doc_index.py write` after the merge.

Raw: choptuik-large-d-raw2, folder `I1326-flow7-mm5`, pushed at `1f25fa44`.

## Commands

From the worktree root. `R` is the raw folder, `P` is `solver/newmath/flow_period/target/release/flow_period`,
`F` is `solver/newmath/flow_seven.py`. Python is venv-1326k.

| command | exit | decisive line |
|---|---:|---|
| `F check` | 0 | D 5: 19.13688722160636 +- 1.2e-8, step 2.657477752 rule 2.657747 |
| `F check --mutate=grid`, `side` | 1 | FAIL: not accepted by its solves |
| `F check --mutate=period` | 1 | FAIL: period |
| `F check --mutate=rule` | 1 | FAIL: rule, miss, step further than 1.2 % from the rule |
| `F check --mutate=drift` | 1 | drift 6.7192e21, Newton step 6.6520e+21 FAIL |
| `F count` | 0 | D 5: 13 and 13 modes above the cone's rate, largest difference 2.0e-09 |
| `F count --mutate=mode` | 1 | G3 has 12 above the cone's, not 13 |
| `F count --mutate=cone` | 1 | the smallest rate times h is not the cone's kappa |
| `F count --mutate=grid` | 1 | the grids differ by 1.0e-05 |
| `F plot --check` | 0 | flow_seven.svg matches the table |
| `F table $R` | 0 | 115 solves, 4 accepted |
| `F modes $R/rates/k7 6 5 --bin=$P` | 0 | D 6: 13 and 13 modes, largest difference 1.1e-08 |
| `cargo build --release` of flow_period | 0 | |
| `F known $R/in/s6_7.txt <folder> --bin=$P` | 0 | 1.4e-12 and -1.5e-12 from the stored period |
| the same with `--mutate=known` | 1 | -1.0e-9 from the stored period FAIL |
| `F build <dir>` | 0 | |
| `F drift $R/sol/s7_5_G3_down.txt --bin=<built>` | 0 | drift 6.7192e21 check 6.7192e21 |
| the same with `--mutate=drift` | 1 | drift 3.2122e32 check -2.4873e21 FAIL |
| `wrap_prose.py --since origin/main` | 0 | 0 of 470 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4858 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | check: pass |
| `check_csv_makers.py` | 0 | 1520 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |

The first run of `known` into a new folder crashed, because the folder did not exist. Its exit 1, also under
`--mutate`, proved nothing. Fixed, and both rows above are from the rerun. `make_doc_index.py` needs Python 3.14;
I ran it with venv-1128m, which I did not change.

## Not done

- D 4.5, D 4 and the mode count there.
- `walk` and `moved` were not rerun into a clean folder. They take hours.
- A start built from two shorter solutions does not work: Newton's first step has length 0 in all three tries.
- Solution 7's periods are not compared with the 1/(D - 2) series (relations row R002).
- Complex mode rates at D 5 and 6 differ between the grids and are not counted.

## Wrong or outdated in the notes

- `notes/PERIOD_CLOSURE.md` section 5 says the values 3.708, 3.125 and 2.658 "are not solved". D 5 is solved now:
  2.657478.
- The flow67 state of solution 7 at D 9.3 carries the series range `x1=0.05 xs=0.2`. With it the residual stays near
  4e-6 and the period drifts, at 20, 32 and 40 pieces and at k 30, 40 and 60. With `x1=0.2 xs=0.4` it converges. So
  the undecided period there comes from the series range on this state. I did not rerun that branch's coarse-grid case.
  Logs: `$R/d93/`.

## Proposed findings row

Status: numerical evidence.

> Solution 7 is solved at D 5, 6 and 7 from the flow of one function. At D 5 its period is 19.13688722 and the step
> from solution 6 is 2.657478, 0.010 % under the step rule's value stated before the solve. It has 13 growing modes
> above the light cone's rate at D 5 and 6, on two grids. D 4.5 and 4 are not reached (numerical evidence).

## Relations rows

- **R230, confirmed on a new solution.**
  - valid_for: "solutions 3 to 7, D 3.5 to 5.5 (solution 7 at D 5 only)"
  - how_well: "22 steps within 1.2 %, and the step 6 to 7 at D 5, stated before it was solved, within 0.011 %; above its
    range, 0.42 % at D 6 and 0.54 % at D 7; fails below D 3.5, by 4.4 % at D 3.15"
  - source: add `notes/FLOW_SEVEN.md`
- **R033, confirmed at finite D for k = 7.**
  - valid_for: "k = 1 to 11 at D = ∞; k = 1 to 7 at finite D"
  - how_well: add "13 real for solution 7 at D 5 and 6, two grids; complex rates there not settled"
- No new row.

## Proposed issue comment

> Solution 7 is now solved at D = 5, 6 and 7. Before, it was solved down to D = 9.3.
>
> | D | period | step from solution 6 | step rule | rule minus step |
> |---:|---:|---:|---:|---:|
> | 5 | 19.136887221606 | 2.657478 | 2.657747 | +0.010 % |
> | 6 | 14.291849970900 | 1.916786 | 1.924847 | +0.42 % |
> | 7 | 11.033541221794 | 1.379720 | 1.387224 | +0.54 % |
>
> The rule's value at D = 5 was written down before the solve. It has 13 growing modes at D = 5 and 6.
> D = 4.5 and 4 are not reached: the walk in D stalls at D = 4.69, for a reason not yet found. Note:
> notes/FLOW_SEVEN.md.
