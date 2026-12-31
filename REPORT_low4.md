# Fourth echoing solution below D 5 (#1326): report

## Verdict

Solution 4 is followed in Reiterer and Trubowitz's coordinates from D 6 down to D 3.9, not to D 3. Δ(4) = 15.0115190519 and
Δ(3.9) = 15.5005447194 are still rising, with 96 and 128 harmonics within 8e-7 and two node settings within 4e-11 at both.
D 3.8 (Δ = 16.017825619) is solved but not counted: 96 and 128 harmonics differ by 1.2e-6. *Numerical evidence.*

| criterion | verdict | number |
|---|---|---|
| period within 1e-6 of the stored one at three of D 5 to 6 | met | 7 of 7 within 4.9e-7 |
| exactly D 4 is a point | met | 15.0115190519 |
| a solved point at least every quarter dimension toward D 3.01 | not met | counted down to D 3.9, in steps of 0.1 below D 5 |
| each point on two numbers of harmonics or two node settings | met | see the table of the note |
| forecast before step 3 | D 4 inside the range | 14.8 (14.2 to 16) against 15.0115; turn over near D 3.07 not reached |
| control: start scaled by 1.05 not counted | met | exit 1 |
| control: large constraint refused | met | exit 1 |
| step 4, solution 5 | not started | |

## Commits (branch wip/i1326-low4)

```
7645001aa rt: map a log-grid state to a shooting state
981529877 rt: check the mapped a against the state's radial equation
6487bf37c rt: add controls on what counts as a shooting point
eca407a00 rt: say how the fourth solution's RT points table is written
82135d8ae rt: let the scaled-start control take the noise list and tolerance
8ed82bad0 rt: taper the walk's prediction and stream the solve's log
b549a23c4 rt: carry the fourth echoing solution from D 5 to 4.6
9d2fd1e67 rt: add the D 4.5 point of the fourth solution
c8af55cf7 notes: index the fourth solution's RT note
a36550c19 rt: add the D 4.4 and 4.3 points of the fourth solution
4314f20cf rt: carry the fourth echoing solution to D 4.2
ab4be3f02 rt: carry the fourth echoing solution to D 4
0c2819689 rt: add the D 3.9 point of the fourth solution
f73094ea7 rt: record that D 3.8 of the fourth solution does not count yet
6309bc2ed rt: give the D 5.3 point its second node setting
```
A last commit adds this file as `REPORT_low4.md`, to be dropped.

## Commands, exit codes, decisive lines

Run from /Users/nathan/Source/out-low4 unless said. `L4` is the worktree, `py` is venv-1326k's python.

| command | exit | decisive line |
|---|---|---|
| `py L4/solver/rt/log_to_rt.py` solution 3 D 10, unmutated | 0 | Delta by RT's formula minus the state's +1.3e-11; ok |
| the same with `--mutate=cone` | 1 | FAIL: the lapse on the stored cone misses the cone's equation by 6.2e-04 |
| the same with `--mutate=lam`, `n`, `w` | 1 each | FAIL: the light rays or a are off, nothing written |
| `./rtl10 newton` on that state | 0 | SOLVED, D 10 Delta 3.911370253241 M 48; constraint 7.6e-12 |
| first solves D 5 to 6 (`s/`, `solves/step2.py`) | 0 | 7 of 7 within 4.9e-7 of the stored period |
| `py L4/solver/rt/rt_control.py state s/start_5.rts` | 1 | FAIL: constraint 2.2e-6 |
| the same with `--mutate=nobar` | 0 | counts |
| `./ctl/ctl2.sh s105 --scale=1.05` | 1 | FAIL: not counted, the solve exits 2 without SOLVED |
| `./ctl/ctl2.sh s6 --scale=1.000001` | 1 | FAIL: not counted, +6.3e-06 from the unscaled period |
| `./ctl/ctl2.sh s8 --scale=1.00000001` | 0 | counts, +5.1e-08 |
| `./ctl/ctl2.sh s8_ref --scale=1.00000001 --mutate=ref` | 1 | FAIL: -9.9e-06 from the moved reference |
| `py L4/solver/rt/rt_low.py table s4walk --series=hp/data/points_log_s4.csv --skip=4.597826,4.249412,3.8 --write=hp/data/points_rt_fourth.csv` | 0 | 19 points count, 0 fail |
| the same with `--mutate=jump` | 1 | 13 points count, 6 fail |
| the same with `--mutate=check`, `end`, `constraint` | 1 each | 18 points count, 1 fail |
| the same without 3.8 in `--skip`, no mutation | 1 | D 3.8: M 96 +1.2e-06, FAILS a second value |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py` | 0 each | run at 6309bc2ed |
| `./drivew.sh walk`, `./drive2.sh fine`, `polish.py` (chain.sh, second.sh, chain4.sh), each solve | 0, 1, 2, -15 | 70 solves in s4walk/walk.jsonl: 53 exit 0; 13 exit 1, 3 exit 2 (refused or failed); 1 ended by me |

## Not done

- D 3.75 to 3.01. The 96-point solves no longer pass below D 3.9. The next size after 128 that rtl10 has is 192
  (144 is not compiled), estimated near 10 GB, the whole memory budget.
- D 3.8 as a counted point: it needs a second number of harmonics within 1e-6 of the 128 value.
- The forecast turn over (largest period about 19.5 near D 3.07) is untested.
- Step 4, solution 5 from D 6.25 to 7.
- `notes/FOURTH_SOLUTION_RT.md` and the table are new. No other note, picture or `solutions_all_D.csv` was touched.

## Found wrong or worth knowing

- `rtshoot resid` panics when its output is piped to `head` (broken pipe). Harmless, not changed.
- The solve holds the weak directions near the start. A start off by 1e-6 of itself stays off by 6e-6 in the period, so
  the start-scaled control at 1e-6 is a FAIL, and SOLVED alone is not a point. The second solve from the result is needed.
- A walk state solved with f64 factors only is too noisy to predict from. Every point needs the exact solve on 128.
- With `--noise=1e-12,1e-19` a stage must reach a step of 1e-6 before the next one. From a predicted start at D 4.4 it
  stalls at 3e-5 and the solve is refused after 627 s. With 1e-16 in between it goes through (`solver/rt/shoot/src/strong.rs`,
  the stage's goal).
- One D 4.65 solve ended SOLVED at 12.337337 and is 1.4e-5 from its neighbors' line. It is marked not taken in
  `walk.jsonl`, its log renamed `M128/suspect_4.65.log`. No value there is quoted.
- The seconds of the first seven solves were recorded as 0. I filled them from their logs (`ctl/seconds.py`; the old
  file is `ctl/walk.before_seconds.jsonl`).
- The message of commit a36550c19 names D 4.4 and 4.3. Its CSV holds only 4.4; 4.3 entered one commit later.
- Branch pushes used `git push -f`, as the task's command says. No pushed commit was rewritten.
- My own slip: I once started a walk without ending the one before it, 8 solver threads for about 4 minutes (budget 5).
- Step 4 (solution 5 from D 6.25 to 7) was not started. Another session on this machine is solving solution 5 in
  /Users/nathan/Source/out-low5.

## Proposed findings row

Numerical evidence: the fourth echoing solution is followed in RT coordinates from D 6 to 3.9. Delta(4) = 15.0115190519 and Delta(3.9) = 15.5005447194, still rising; at both, 96 and 128 harmonics agree to 8e-7 and two node settings to 4e-11. D 3.8 (16.017825619) does not count: 96 and 128 differ by 1.2e-6.

## Proposed issue comment

> Solution 4 is followed from D 6 down to D 3.9 in RT's coordinates, not to D 3. Δ(4) = 15.0115190519 and Δ(3.9) =
> 15.5005447194, still rising (numerical evidence).
>
> | criterion | verdict | number |
> |---|---|---|
> | period within 1e-6 of the stored one at three of D 5 to 6 | met | 7 of 7 within 4.9e-7 |
> | exactly D 4 is a point | met | 15.0115190519 |
> | a solved point at least every quarter dimension toward D 3.01 | not met | counted down to D 3.9, in steps of 0.1 below D 5 |
> | each point on two numbers of harmonics or two node settings | met | see the table of the note |
> | forecast before step 3 | D 4 inside the range | 14.8 (14.2 to 16) against 15.0115; turn over near D 3.07 not reached |
> | control: start scaled by 1.05 not counted | met | exit 1 |
> | control: large constraint refused | met | exit 1 |
> | step 4, solution 5 | not started | |
>
> Note `notes/FOURTH_SOLUTION_RT.md`, points
> `hp/data/points_rt_fourth.csv`, branch `wip/i1326-low4`. Raw: choptuik-large-d-raw2, `I1326-low4-mm5/` (c06bd874).
>
> Failed or short: below D 3.9 the 96-point solves differ from the 128-point ones by more than 1e-6; one D 4.65 solve
> ended SOLVED but 1.4e-5 off its neighbors and is left out; step 4 was not started.
>
> Recommended tasks:
> - **Carry solution 4 from D 3.9 toward 3 on 128 and 192 harmonics.** Why: Δ is still rising. Acceptance: D 3.5 solved
>   on both, within 1e-6 of each other, constraint under 1e-6. Depends on: a machine with 12 GB free for one solve.
