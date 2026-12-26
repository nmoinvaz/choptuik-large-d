# #1328 rtshoot tests and loose ends: report (draft)

Worktree `/home/nathan/Source/choptuik-1328rttest`, branch `wip/i1328-rt-tests` from d01bf78b5.

## 1. Review of d01bf78b5 (`--pass=E`, `dirs` constraint column)

What is wrong, in order of weight:

1. **The task text and the code disagree on what E bounds.** The task says a stage is handed over when "|F| falls below E".
   The code (`strong.rs`, `if size < pass`) compares the size of the step |dz|, and the doc comment says "once a step is below
   e". The code and the comment agree. The task text is the wrong way round. The tests follow the code.
2. **The small step is dropped, not applied.** The `break` is before `add(x, dz)`, so the next stage starts from x without the
   step that triggered the hand-over. Harmless for a step below E, but a stage's last step is lost.
3. **`.fold(0.0, f64::max)` swallows NaN** in the new `dconstraint` column: `f64::max(0.0, NaN)` is 0, so a NaN constraint
   change prints as 0. `tails` keeps a NaN on purpose ("a NaN stays"); `max::<P>` in strong.rs does the same.
4. **The `done &&` change in the skip test** (`if done && seen... == out`) stops a stage from being skipped when the stage
   before it was passed on, not done. It costs one Jacobian per passed stage and is otherwise right.
5. **`theta` is 0.0 when `--pass` hands over at iteration 0**, since `theta` is set only by an accepted step.
6. **The column's step is fixed at 1e-6** and there was no way to vary it, so the halving property could not be tested.
   Added here: `--dstep=h` (default 1e-6) and the control `--mutate=dcon` (the old formula, the size of the constraint at the
   changed state).

## 2. Verdict

d01bf78b5 is correct as built. `--pass` hands a stage over by the size of the step, as its comment says, and the `dirs`
column is the change over the step after the fix. Two tests pin both (tests/pass.rs), each with a control that fails.
Items 2 to 6 are done, except that item 4's script is repaired, not removed (section 4).

## 3. Commits (branch wip/i1328-rt-tests, from d01bf78b5)

| hash | title | item |
|---|---|---|
| fe44f4cd1 | rtshoot: add --dstep and tests of --pass and the dirs constraint column | 1 |
| a6b58c444 | rtshoot: add the eqrhs subcommand and check eqs.rs against Omega | 2 |
| cff5b06b4 | rt: keep D's second part in rt_shoot.py and check it | 3 |
| 70fbf1667 | rt: print rt_solve_mapped's diff only where hp has a row | 4 |
| abaa2cab5 | rtshoot: add a README with the staged solve and how to judge a solve | 5, 6 |
| e1e60eef5 | rtshoot: wrap the README at 120 and update the folder counts | 5, 6 |
| 21d8bef75 | rtshoot: format the new test and eqrhs files with rustfmt | 1, 2 |
| (last) | REPORT_1328rttest.md, t5 drops it | |

`src/main.rs` got only the `dcon` mutate arm, `"dstep"` in the known list, `mod rhs;` and one dispatch arm.

## 4. Commands, exit codes, decisive lines

### Item 1 (tests/pass.rs, debug build, --features few-sizes)

| command | exit | decisive line |
|---|---|---|
| `cargo test --locked -j 2 --features few-sizes --test pass` | 0 | 2 passed (about 83 s and 90 s) |
| the stop case without `--pass` | 1 | `stage 1e-2 NOT done`, no `stage 1e-1` line |
| the same with `--pass=1e-9` | 0 | `stage 1e-2 passed on`, then `stage 1e-1 ` |
| the same with `--pass=1e-15` (control) | 1 | `stage 1e-2 NOT done` |
| dirs at `--dstep=1e-10` and `5e-11`, change ratio | 0 | every left-out row 2.0 +- 0.05 |
| the same with `--mutate=dcon` (the old formula) | 0 in test | some row 1.0 +- 0.05, so the assertion on the new column would fail |

### Item 2 (`python3 solver/rt/rt_shoot_rhs_check.py --exe=<debug rtshoot>`)

| run | exit | decisive line |
|---|---|---|
| default, D 4, 3.2, 11.5, both variables (six comparisons) | 0 | relative difference 1.4e-32 to 1.0e-31, bar 1e-28 |
| `--mutate=o1`, `o2`, `o3`, `o4` | 1 each | relative difference 5e-4 to 9e-4 |

The bar is a relative error against the largest right side of the field, at M 16, on random trigonometric fields. It is not
an enclosure.

### Item 3 (`python3 solver/rt/rt_shoot_dlow_check.py --exe=<debug rtshoot> --hp=1`)

| run | exit | decisive line |
|---|---|---|
| default, D 3.2 and the pair (4, 1e-10) | 0 | `regrid --D=3.2` is off the decimal by 9.9e-33; resid max\|F\| 6.1e-11 for the pair; hp seg 0 mismatch equals resid block 1 to 2 digits |
| `--mutate=reader` (drops D's low part in the reader) | 1 | the round trip fails |
| `--mutate=lo` | 1 | the low part is lost on regrid |
| `--mutate=hp` (hp run on the lo = 0 state) | 1 | hp mismatch does not equal resid's block |

The hp part runs with `--only=seg0` (about 80 s); a full hp check of the state takes more than 10 min and was not run.
Result: rtshoot parses the same decimal into both parts only through `rt_shoot.py regrid --D=` (see section 6).

### Item 4 (`solver/rt/rt_solve_mapped.py`)

The script does not crash with the arguments of RT_FORMULATION.md. I found one crash and two misleading outputs.

| run | exit | result |
|---|---|---|
| D 4, `--grids 24x21,32x41` | 0 | diffs +2.35e-2 and -6.40e-7, both converged |
| D 10, `gg_D10_M48_Ng48.npz`, `--grids 24x21` | 1 | mixed Newton not converged, Delta_xi0 3.958 against hp 2.521 |
| D 4, 24x21, `--arb_its 4` (1490 s) | 1 | `mixed NOT converged to 4.0e-25; ... diff +2.35e-02` |
| a profile at D 4.0000123 (no row in delta_all.csv), before the fix | 1 | `TypeError: unsupported format string passed to NoneType.__format__` at the print, after the record is written |
| the same after 70fbf1667 | 0 | `hp None diff none (D is not in delta_all.csv)` |

The comparison is wrong in this way: a grid whose mixed Newton did not converge printed a diff as if it were a comparison.
It is now marked "(not converged: no comparison)". A coarse grid that did converge (24x21 at D 4) gives +2.35e-2: that is
discretization error of the grid, not an error of the script. Nothing is tested for this script beyond the runs above.
Only RT_FORMULATION.md (lines 213, 437) and `rt_summary.py` (line 90) name it, and I91-mac/solve_mapped2.jsonl holds its
records, so I kept it. Removal is the alternative if t5 wants none.

### Items 5 and 6 (solver/rt/shoot/README.md, 75 lines)

| command | exit | decisive line |
|---|---|---|
| `rtshoot newton tests/d4_M32.rts out.rts --cut=1e-1 --weak=100 --kt=20 --kc=40 --ks=40 --plan_tol=1e-12` (debug, 37.7 s) | 0 | `SOLVED (91 directions left out, up to s 9.9e-2, Delta can move by 3.0e-14) D 4 Delta 3.44545240222783115593912753 M 32` |

The README quotes the first 20 digits of Delta. The run's text is in `readme_out.log` of this folder.

### Whole crate

| command | exit | decisive line |
|---|---|---|
| `cargo test --locked -j 2` (default sizes, 09:46 to 10:32 UTC) | 0 | 13 unit, cli.rs 8, pass.rs 2 passed |
| `cargo check --locked --all-targets --features all-sizes` | 0 | Finished |
| `wrap_prose.py --since d01bf78b5` (after `--write` on the README) | 0 | 0 of 288 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 53 results in the reference |
| `check_links.py` | 0 | 2496 links checked, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | check: pass |
| `check_la_sites.py` (solver/proof) | 0 | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 0 | 624 tracked CSVs |

The forecast and its score are in `forecast.md`. The test run was a debug build; no release build was needed.

## 5. Not done

- A full hp check (`rt_shoot_check_hp.py` without `--only`) of the D 3.2 state: more than 10 min, stopped. Segment 0 only.
- The other `rs.write` callers (`rt_d3_start.py:46` and others) pass no low part. They write eps states for new targets, so
  nothing was changed there.
- No test for `rt_solve_mapped.py`; its fix was run by hand on one profile (exit 0, section 4).
- The `walk` option text in the README was read against the code only, not run.

## 6. Wrong or missing in the notes and the task text

- The task text says a stage is handed over when "|F| falls below E". The code and its comment use the step size.
- RT_LARGE_D.md (line about "Delta can move by") says the estimate takes the smaller of the step and the state's own
  component. strong.rs sums |-r/s * pull| over the left-out directions with no cap by the state's component. The same
  note calls it "first order, not a bound". The README follows the code. Needs a decision which of the two is meant.
- `rtshoot` has no decimal parser: `--to=D` and the other numbers are one f64, so a decimal D there has a zero low part. Only
  `rt_shoot.py regrid --D=` writes both parts.
- `rt_solve_mapped.py`: see item 4. A coarse grid that converges is still off the table by 2.35e-2 at D 4 (24x21).
- Parsing a printed double with `mp.mpf(str)` gives the decimal, not the double (cost one false mismatch of 1e-17 in item 2).

## 7. Proposed findings row (status word: checked)

checked: rtshoot's --pass (step size, not |F|), the --dirs constraint column (change over the step, halves with --dstep) and eqs.rs against Omega at D 4, 3.2, 11.5 (1e-31 relative); rt_shoot.py kept only D's first part, now both (rt_shoot_dlow_check.py); rt_solve_mapped.py crashed at a D with no hp row. Each check has a mutation that fails.

## 8. Proposed issue comment

#1328 done on wip/i1328-rt-tests (tip: see the hc message). d01bf78b5 is right as built; --pass compares the step size, not |F|, as its comment says. Added tests/pass.rs (--pass, dirs column halves with --dstep, control --mutate=dcon), `rtshoot eqrhs` with rt_shoot_rhs_check.py (eqs.rs against Omega at D 4, 3.2, 11.5, 1e-31 relative, 4 mutations exit 1), rt_shoot.py's D low part with rt_shoot_dlow_check.py (3 mutations exit 1), a fix of rt_solve_mapped.py's crash at a D with no hp row, and solver/rt/shoot/README.md. Open: the RT_LARGE_D.md description of "Delta can move by" does not match strong.rs.
