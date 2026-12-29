# Report: hp/loop_check.py reaches switch_dd again (branch wip/i1326-loopchk)

## Verdict

`switch_dd` was not reached because `f64floor` never leaves lam 1. On this build every f64h step at the floor is
accepted by the line search, so no step is retried or cut, and the stall rule (stall=2) ends the run at step 5 before
any step fails. The new case `f64hcut` (the same start and settings with the stall rule off) is cut to lam 1/16 at
step 6, takes the driver's switch (rule: `lam < 0.25`), and both engines agree bit for bit. Every one of the 17 cases
agrees; the three controls fire with exit 1 and no Traceback.

Not done: one single-process run of all 17 cases (exit 0 with the `need` check) did not fit in the time. The cases ran
in six single-thread processes instead, so the `need` check (which only runs when one process has every case) did not
run. Its content is shown from the logs below.

## Commits (branch wip/i1326-loopchk, on origin/main 042699e3c)

    fb88056fa loop_check: say in the docstring that every run prints the paths reached
    dff93cdc8 loop_check: print what the cases did not reach
    7bc9c3ee9 loop_check: add f64hcut, which reaches switch_dd past the floor

The permission check declined a `git rebase --autosquash` plus force-push meant to fold the docstring commit into
dff93cdc8, so it is a separate commit. Squash it if wanted.

## Why switch_dd is not reached

The rule is `dd_finish and jac in (f64h, f64g, f64hg) and m <= DENSE_M_MAX and (lam < 0.25 or retry_dd or products
unconverged)` (hp/python/hpkernel/driver.py:374, mirrored in multisolver's loop). In `f64floor` each f64h step
(horizon block in double-double) gives a decrease, so the line search accepts at lam 1 and there is no `retry_dd`.
The run is `|F|` 3.9e-7, 1.7e-13, 6.0e-21, 3.8e-28, 6.5e-30, 5.9e-30, then the stall rule fires (two accepted steps
without halving). Only the plain f64 Jacobian (`f64retry`) fails at the floor; f64h does not.
The same run on an older kernel (venv-1326s5) gave the same flags, so this is not a change of the last crates.

## Commands and results

All from `hp/` in the worktree, venv ~/Source/venv-loopchk, `nice -n 10`, `OPENBLAS_NUM_THREADS=1`. Logs are in
raw2 folder I1326-loopcheck-dh170 (and ~/Source/out-loopchk).

| Command | Exit | Decisive line |
|---|---|---|
| `hp/build.sh` (low-memory recipe, 6 jobs) | 0 | `hpkernel avx2 multidouble avx2`; 1:36:13, 16.1 GB peak (largest process) |
| `loop_check.py --threads=1 --cases=far,f64gfar` | 0 | far 6 steps converged, bit for bit; f64gfar within the bound |
| `--cases=stall,calls` | 0 | both 5 steps, lam [1,1,1,.5,.5], end stall, bit for bit |
| `--cases=refuse,f64,f64h` | 0 | bit for bit each |
| `--cases=f64retry,dd4,delta` | 0 | bit for bit each |
| `--cases=retry,dd4retry,f64g,f64gblock` | 0 | retry: `retry_dd at 0, 1, 2`; f64g and f64gblock within the bound |
| `--cases=f64floor,f64hcut,f64hg` | 0 | f64floor: 6 steps at lam 1, end stall; f64hcut: `switch_dd at 6`, lam 1/16, 1/64, 1/256, end line search, bit for bit |
| `--cases=f64hcut --mutate=ulp` | 1 | `record 0 dDelta` differs; `control ulp: fires` |
| `--cases=f64hcut --mutate=armijo` | 1 | `record 5 F` differs; `control armijo: fires` |
| `--cases=f64g --mutate=jvp` | 1 | `step 2 products: 3 against 0`; `control jvp: fires` |
| `--cases=f64,f64h` | 0 | `reached ['polished'], not reached ['dd4 retry', ... 'switch_dd']` |

jvp acts only on the f64g cases (the code's own rule), so its control runs on `f64g`; ulp and armijo run on the new case.

No log has a Traceback. Overflow RuntimeWarnings come from the line search's non-finite trial residuals, as before.

Left-out new case: not run as one process. In the logs, the 16 old cases reach everything but `switch_dd`: the union of
the `reached` lines of processes 1 to 5 (no f64hcut) is lam < 1, stall, line search, polished, dd4 retry, retry_dd,
products, and the other two cases of process 6 (f64floor, f64hg) mark none. So the old set ends with
`FAIL: the cases did not reach ['switch_dd']`, as on main. `--cases=f64,f64h` shows the new "not reached" print on a
partial run.

## Lints (root of the worktree, final state)

`wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`,
`check_csv_makers.py`, and `check_la_sites.py` in solver/proof: all exit 0. `make_doc_index.py write` changed nothing.
notes/SOLVER_HP.md does not quote the check or its cases, so it is unchanged.

## What is not done

- A single-process run of all 17 cases with exit 0. About 2 to 4 hours at one process on this loaded machine.
  Needs `cd hp && python3 loop_check.py` in a venv with a build of this worktree.
- The first full run at 6 threads was stopped after one case (`run_all_stopped.log`); the six-process split replaced it.

## Wrong or odd in the notes and the script

- The script prints `PASS: every case bit for bit` also for a partial `--cases` run that reached few paths. Not changed.
- The case list in the docstring said f64floor reaches switch_dd; it does not, and now says so.
- The forecast for the build (15 to 20 min, from notes/SOLVER_HP.md) was wrong for multishoot 15.0.0: 1.5 h and
  16 GB. The notes' build figures are for multishoot 5.3.2.

## Proposed findings row (tool-gap)

loop_check.py runs 17 cases in one process and takes 2 to 4 h at M 80 on a loaded dh170; per-case cost drops about 3x in
separate single-thread processes, but the `need` check then never runs. A `--procs` option (cases in a pool, one
aggregate check) would fix it. Status: numerical evidence.

## Proposed issue comment

loop_check.py reached switch_dd on no case because f64floor never retries or cuts a step: its f64h steps are accepted at
lam 1 and the stall rule (stall=2) stops the run at step 5. New case f64hcut (same start, stall rule off) is cut to
lam 1/16 at step 6 and switches to exact steps; both engines agree bit for bit. All 17 cases agree (13 bit for bit, the 4 f64g cases within their bound).
The controls ulp and armijo (on f64hcut) and jvp (on f64g) each exit 1 with no Traceback. Raw: I1326-loopcheck-dh170
in choptuik-large-d-raw2 (commit 872c077cc). Branch wip/i1326-loopchk, tip fb88056fa. Not done: one single-process run of all cases.
