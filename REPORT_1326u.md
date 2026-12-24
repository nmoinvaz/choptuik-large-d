# #1326 on the Surface laptop: the second echoing solution at D = 2,000 and its harmonics above 13

**Verdict.** VERDICT second D 2000: PASS. Δ(2000) = 1.504463994557712604 with p1's harmonics to 17 released at M = 48.
h17 moved it by 1.1e-15, which is the size of what is left out. The same tail is done at D = 360, 519 and 300. At
D = 747 it is not: h13 and h15 are not released. D = 896 was not run. Status: numerical evidence.

Raw output: folder `I1326-surface/` of the raw-data repository; its README has the commands.

## D = 2,000 at M = 32

PASS in 168 min: Δ = 1.5044639945576891841, full residual 7.1e-68. The forecast in the task (1.504464 within 2e-6)
held. The sharper forecast sent after the run missed: 8.7e-12 away against a bar of 7e-12, a spread over fits.

| stage | Δ | change | residual | min |
|---|---|---|---|---|
| held | 1.50446399455345171225512 | | | 6.8 |
| h5 | 1.50446399455668178231739 | 3.23e-12 | 4.50e-42 | 33.8 |
| h7 | 1.50446399455725902858798 | 5.77e-13 | 1.39e-43 | 33.1 |
| h9 | 1.50446399455726886469965 | 9.84e-15 | 1.37e-41 | 20.8 |
| h11 | 1.50446399455719001968641 | -7.88e-14 | 2.29e-44 | 21.7 |
| h13 | 1.50446399455768918409995 | 4.99e-13 | 7.13e-68 | 51.3 |

- **Against the extrapolations in 1/(D - 2):** -3.44e-9 from the 4-point value, -1.46e-7 from the 3-point one.
- **Known point.** The held solve at D = 1,291 gives win2's Δ to all 40 printed digits (bar 1e-15). Iterations 0 to 3
  took 162 s here and 161 s on win2.

## Real rates at D = 2,000

`hp/second_rates.py` of `wip/i1326-rates` (e55e57fc, unchanged). On win2's D = 1,291 state the root is 6.8e-9 from
1.99956365595177 (bar 1e-6), and `--mutate=slave --it_max=6` exits 1.

| rate | result |
|---|---|
| gauge | 0.99329347175108 |
| exact rate 0 | det M's zero at +2.9e-7, double-double |
| growth | 1.9997343669546625 in double-double; 1.99973428 from two quad-double signs, an interpolation |

One quad-double sign each at 3.4, 6.7 and 11.1 is +1. A real scan sees neither complex pairs nor double roots, and one
sign per point does not see a pair of zeros between two points.

## Harmonics above 13 at D = 2,000

The h13 state at 48 time samples, then h13 to h17 with the od residual (`B_tail/`, 4a3dc682).

| step | Δ after it | change | min |
|---|---|---|---|
| M 32 state | 1.504463994557689184099945 | | |
| h13 at M 48 | 1.504463994557689184774293 | +6.7e-19 | 73 |
| h15 | 1.504463994557713702169309 | +2.45e-14 | 147 |
| h17 | 1.504463994557712604354167 | -1.10e-15 | 89 |

h19 was stopped unfinished: at D = 1,291 it moved Δ by 3e-18.

## The same tail at D = 360, 519, 300 and 747

`C_tail/`, 4a3dc682. Minutes include one rerun at D 360 and, at D 519, about 25 with the process suspended.

| D | M 32 with h13 | M 48 after h13 | change | after h15 | change | after h17 | change | min |
|---|---|---|---|---|---|---|---|---|
| 360 | 1.542701599615321113679931 | 1.542701599615321213248493 | +9.96e-17 | 1.542701599615209280921443 | -1.12e-13 | 1.542701599615200906820159 | -8.37e-15 | 90 |
| 519 | 1.528455446069680485066035 | 1.528455446069680479636433 | -5.43e-18 | 1.528455446069658655813557 | -2.18e-14 | 1.528455446069654533556934 | -4.12e-15 | 130 |
| 300 | 1.551978070707519733324606 | 1.551978070707519735304361 | +1.98e-18 | 1.551978070707312669016381 | -2.07e-13 | 1.551978070707302613591283 | -1.01e-14 | 111 |

- D 300's h17 change is just above 1e-14, so h19 ran: Δ = 1.551978070707302490153801, change -1.23e-16.
- At all three, h17 moves Δ by less than h15 and every final residual is at most 5.4e-48.
- 48 samples alone (M 32 with h13 to M 48 after h13) change Δ by at most 1.0e-16.
- The released M 32 rows of `second_solution.csv` are therefore off by 1.2e-13 (D 360), 2.6e-14 (D 519) and
  2.2e-13 (D 300), not by 1e-11.

**D 747 at M 48 is not finished.**

| harmonic | state | Δ |
|---|---|---|
| M 32 with h13 | | 1.518583293874149772490828 |
| h13 at M 48 | **not released**: one outer step accepted, at \|F\| 2.7e-24 | 1.518583293874154550672414 |
| h15 | **not released**: \|F\| stalls at 5e-25, a cut of 5.4x | |

No error is quoted for h15 or for this Δ. The inner solve ends near 5e-25 at every step length tried of h13's second
outer step and of h15's first. win2's h13 solve of the M 32 system reached 6.9e-41. The `--tol 1e-44` rerun from h13's
state does the same: two inner steps cut |F| to 5.0e-25 and the third is refused at every length. I stopped it after
that one trial: the rule to stop on two weak steps in a row cannot fire, since a solve ends at its first refused step.

**Control from a moved start** (D 360, h13 only): from Δ + 1e-10, Δ after h13 differs from the unmoved run's by
9.83e-28 (bar 1e-15). It needed an undamped settle (`settle_full.py`): once Newton is on the solution family, where Δ
is barely held, `release_ls`'s line search cuts each step to 1/64.

## Commits

- Code run: b56179ca (D 2,000 at M 32), 4a3dc682 (the tails). `wip/i1326-up` holds no code change, only this report.
- Raw-data repository, `I1326-surface/`: tip 8a7ed2f3. `INDEX.md` is left alone (the sparse clone lacks the other
  folders' README files).

## Commands

| command | exit | decisive line |
|---|---|---|
| `bash hp/build.sh`, 4 jobs | 0 | `hpkernel avx512 multidouble avx512`, 107 min |
| `known_point.py` on the two `jump.log` | 0 | `ours - win2 0.0  bar 1e-15: PASS` |
| the same, `--mutate=start` | 1 | `FAIL` |
| `second.sh second 2000 230 6 20 1.50446 1.50447` | 0 | `VERDICT second D 2000: PASS` |
| `verdict_controls.sh` | 0 | `controls fired` |
| `cpoint.py check D360`, `D519`, `D300` | 0 | `pass` |
| the same, `--mutate=order`, `resid`, `row` | 1 | each names its failure |
| `cpoint.py same D360 D360_moved` | 0 | `differ by +9.83e-28, bar 1e-15: pass` |
| the same, `--mutate=moved` | 1 | `FAIL` |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` (D 2,000's report) | 0 | pass |
| `check_csv_makers.py`, `solver/proof/check_la_sites.py` (the same) | 0 | pass |

The `cpoint.py` lines are in `C_tail/controls.log`.

## Not done

- D 747's tail, and D 896 (dropped for time).
- No run past M = 48, and no independent check of Δ: `verdict.py` and `cpoint.py` read the same kernel's residuals.
- D = 4,000.

## Wrong or surprising

- `--tol 1e-48` can end in a false Delta floor (h17 at D 360 and D 300). A full step whose inner solve ends near 1e-45
  is refused, a damped step is accepted, and the rule reads its pending part as a floor. `--tol 1e-44` releases it.
- `--settle 1` and its line search creep along the flat direction instead of converging (the control).
- D 747 at M 48 stalls near 5e-25. The cause is not known.
- `verdict.py` exits 0 when it prints FAIL, and `second.sh` then ends with rc 0.
- `second.sh` asks `qq` Jacobians at harmonics 9 and 11; `win2_D1291_rls.log` shows `qd` there.
- The task's sparse-checkout patterns omit `/RAW_DATA_REPO`, so `raw_out.py` would refuse every output path.
- My own errors: the first control moved every sample, which is noise and not a moved start; `D360/run.log` and
  `D519/run.log` say `release rc 0` whatever the exit code was.
- Forecasts: part B's held. Part C's h15 changes came in below my first forecast at D 360, 519 and 300, and D 747
  did not finish.
- The shared disk fell to 2 GiB free and stopped the run once. I deleted my own `hp/target` (308 MB).

## Proposed findings row

Numerical evidence (#1326): harmonics 15 and 17 at M = 48 move the second solution's Δ by -1.2e-13 (D 360), -2.6e-14
(D 519), -2.2e-13 (D 300) and +2.3e-14 (D 2,000) from the M = 32 value with harmonics to 13. Δ(2000) =
1.504463994557712604, h17's change 1.1e-15. D 747 and 896 are not measured.

## Proposed issue comment

Harmonics above 13 move the second solution's Δ by at most 2.2e-13 at the four D measured, well under 1e-11
(numerical evidence). Δ(2000) = 1.504463994557712604, with 1.1e-15 as the size of what is left out.

| D | Δ with harmonics to 17 | change from the M 32 value |
|---|---|---|
| 300 | 1.551978070707302613591283 | -2.17e-13 |
| 360 | 1.542701599615200906820159 | -1.20e-13 |
| 519 | 1.528455446069654533556934 | -2.60e-14 |
| 2000 | 1.504463994557712604354167 | +2.34e-14 |

D 747 (h13 and h15 not released at M 48) and D 896 are not done. Raw folder `I1326-surface/`.
