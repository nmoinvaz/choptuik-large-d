# #1335: test fields with large angular number on solutions 2 and 3

## Verdict (numerical evidence)

- **The contradiction on solution 3 was the second program's resolution.** It needed degree 160 or more and 3200 time
  steps or more; it had 96 or 128 and 1600. At D 4.1, l = 16 it gives +0.1816 + 0.0501i and `ring_waves.py` with damping
  100 gives +0.18156 + 0.0501i.
- **Solution 3's ends by both programs on two grids:** 4.1566 to 4.1568 at l = 16 and 4.0450 to 4.0453 at l = 32.
- **One agreement does not pass.** At D 4.05, l = 32 the second program's imaginary part moves by 1.6e-3 between degrees
  320 and 384 (bar 1e-3). Its real part, which alone sets the end, moves by 5e-6.
- **l = 64 on solution 2 ends at D 3.8013** (forecast: 3.795 from the light rings, 3.803 from the rule's fit).
- **Limit on solution 2:** 3.751 by the rule (fit through l = 16, 32, 64), 0.010 above the ring end 3.7412, under the
  0.02 bar. The fit choices spread it from 3.61 to 3.77 (3.70 to 3.77 with power laws). With the damping 100 rates in
  place of the damping 5 ones it is 3.745.
- **`ring_waves.py`'s default damping of 5 is not grid-converged on solution 3.** Its own checks do not show this.
  Solution 3's ends change by 0.001 or less.

## Commits

Branch `wip/i1335-waves3`, rebased onto origin/main 62f7a9321 (the trial and the rebase were without conflicts; the three commits of
the earlier task that main already holds are gone). Main had added two l = 8 rows of a review to the same note; they are kept.

- `4ae771f3a` newmath: forecast the l = 64 end and save wave runs part by part
- `2c4ec4905` newmath: test ring_waves.py's mode in the second program's operator
- `79ebe1a6a` newmath: check the second program's mode across degrees and time steps
- `6e2323f6b` newmath: let a wave run stop on its leading rate alone
- `5a1a38035` newmath: keep a wave run's block so a stopped run goes on
- `ef1cec980` newmath: find where growth ends on each grid of both programs
- `0ad0d5568` newmath: tables of the second program's wave on solution 3
- `92200d7fb` newmath: record Delta of the two newly solved wave states
- `ebb7c7e4e` newmath: keep wave rates of each grid and damping apart
- `e8e48440b` notes: add l = 64 and the second program's miss on solution 3
- `027a20cf3` waves_higher: give agree rows their damping and onsets the half step
- `48f688ed6` notes: rewrite the higher-l note for solution 3's two programs
- `b5846791e` waves_higher: add l = 64 and l = 32 rows and redo ends and limit
- `b8d3ce9d7` notes: quote the score file's ends for solution 3
- `4d9c21ae2` waves_higher: name the commands of the second program's tables
- `cf5855203` waves_higher: let onsets use a failed agreement's stable real part
- `b411f89d0` waves_higher: add solution 3's two-program tables and onsets
- `c25630478` waves_higher: keep the onsets table to the solution asked for
- `e42ff8159` notes: give solution 3's ends by both programs and the grid runs
- `bf18dc1ac` waves_higher: give the limit with solution 2's damping 100 rates
- `4b2272a93` notes: add the l = 32 ends on two grids and the agreeing case
- `2af2151b5` waves_higher: redraw with l = 64 and add the speed control
- `02205fb1e` notes: give the limit with solution 2's damping 100 rates
- `a0c16c8c1` notes: add the half time step run at D 4.05
- `78df3d07c` notes: update the index for the higher-l note
- `6fb4d650f` notes: add the degree 256 reading at D 4.05
- `6997ccf16` notes: name what the grid table holds
- `0f2a8cceb` notes: add the half inner edge run at D 4.05
- `d78fae629` notes: say which ends on solution 2 have one program

## Commands

Run from `solver/newmath` of the worktree; `R3` is `out-waves3`. Exit code and the deciding line of each check:

| command | exit | line |
|---|---:|---|
| `agree` D 4.10, l 16 (192, 256, 3200; 6400) | 0 | difference 1.8e-05 |
| `agree` D 4.10, l 16 (160, 192, 3200; 6400) | 0 | difference 5.6e-04 |
| `agree` D 4.16, l 16 (160, 192) | 0 | difference 6.5e-04 and 3.0e-03 on the two grids |
| `agree` D 4.00, l 32 (320, 384, 6400; 12800) | 0 | difference 2.5e-04 and 3.1e-03 |
| `agree` D 4.05, l 32 (320, 384, 6400; 12800) | **1** | FAIL: degree 384 imaginary part 0.136716 against 0.135129; difference 1.3e-03 and 1.5e-03 |
| `agree`, spectra run with `--mutate=speed` | 1 | FAIL: difference 5.4e-01 (bar 5e-03) |
| `residual`, solution 2 l 8 | 0 | residual 4.88e-05 (bar 3e-02) |
| `residual --mutate=l` | 1 | FAIL: residual 1.57e+00 |
| `residual --mutate=speed` | 1 | FAIL: residual 1.13e+00 |
| `residual`, solution 3 D 4.1 l 16, degrees 96, 128, 192 | 1 | degree 96 FAIL 3.71e-02; 128 and 192 ok 8.2e-03 |
| `echo` of the new solution 2 state | 1 | FAIL no state has a stored row (D 3.80625 has none) |
| `echo` of the new solution 3 state | 0 | relative 1.9e-15 |
| `collect`, `ends`, `ends --swap`, `score`, `gather`, `onsets` | 0 | the tables |
| `plot_waves_higher.py --check` | 0 | 15 dots match the CSVs |
| `plot_waves_higher.py --check --mutate=drop` / `move` | 1 / 1 | FAIL the dots are not the rows |

Final checks on the rebased tree, from the root (`check_la_sites.py` from `solver/proof`):

| check | exit |
|---|---:|
| `wrap_prose.py --since origin/main` | 0 |
| `proof_status_lint.py` | 0 |
| `check_links.py` | 0 |
| `make_doc_index.py write`, then `check` | 0 |
| `check_csv_makers.py` | 0 |
| `check_terms.py` | 0 |
| `check_la_sites.py` | 0 |
| `paper/light/check_paper.py` | 0 |

Raw output: `I1335-waves3-surface/` of choptuik-large-d-raw2, pushed (65183bd1).

## Forecasts

`forecast.md` has F1 to F17 and their scores. The misses that matter: damping 100 at l = 64 (F13), the D 4.1, l = 32
rate (F14) and the l = 64 run time.

## Not done

- D 4.05, l = 32: the agreement does not pass as above. Degree 256 gives -0.026165 + 0.135870i, 1.0e-3 from degree 320 by the
  rule's measure.
- On solution 3 at l = 32 the time step and the inner edge were halved at one point only (D 4.05, damping 100: the rate
  moves by 1e-4 and not at all to the digits printed).
- Damping 100 at l = 64 is on the main grid only, so which of −0.0787 and −0.0703 is right there is not settled.
- Solution 2 has no second program above l = 8.
- Solution 3 has no limit: two l only.
- D 3.83125 at l = 64 is on the main grid only.
- The second program's extra eigenvalues at high degree are not explained.

## Wrong in the notes or elsewhere

- The merged `notes/WAVES_HIGHER.md` said the second program does not find solution 3's wave. It was short of degree and
  time steps. Fixed on the branch.
- The merged note says damping hardly moves the rates. That holds on the main grid near the ends, not on finer grids of
  solution 3. Fixed on the branch.
- `ring_waves.py`'s default `--diss=5` (section 7 of the note). Not changed: the task does not name that file.
- `notes/README.md` is made again by `make_doc_index.py write` on the branch.
- The merged note's sentence that at l = 16, D 3.88 the second program finds no smooth mode on solution 2 rests on
  degrees 96 and 128. Degree 160 or more with 3200 steps was needed on solution 3, so it is worth running there.

## Deviations from the work rules

- 21 commits have a title and no body.

## Proposed findings row

numerical evidence: "Test fields of large angular number l on solutions 2 and 3 stop growing nearer their light ring end as l rises.
Solution 2: D 3.8013 at l = 64; fit of l = 16, 32, 64 gives 3.751 against 3.7412 (3.61 to 3.77 over fits). Solution 3: two
programs give 4.157 (l = 16) and 4.045 (l = 32). Numerical evidence."

## Proposed issue comment

> Solution 3's two programs now agree: the second one was short of degree and time steps. Its ends are 4.157 at l = 16
> and 4.045 at l = 32. On solution 2, l = 64 ends at 3.8013, and the fit through l = 16, 32, 64 puts the limit at
> 3.751, 0.010 above the light rings' end 3.7412 (3.61 to 3.77 over fit choices). `ring_waves.py` needs damping 100 on
> solution 3's fine grids. One agreement (D 4.05, l = 32) misses its degree test in the imaginary part.
