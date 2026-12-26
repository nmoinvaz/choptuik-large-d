# t1rc report: the certificate's numbers for Lean (#1329, #361)

## Verdict

The four boxes' numbers are in json without running a box again (3328 numbers, none below its source), and
`lean/DSS/NKBoxNumbers.lean` holds all four. Boxes 1 and 3 pass with the printed R. Boxes 2 and 4 pass with R raised in
`NKStored` (2.41e-12 and 1.48e-14, your 07:37 ruling), and `box2_check` and `box4_check` still close.

CI: lean.yml run 51919727366 on 24569eadc succeeded. `DSS.NKBoxNumbers` built, and the review reported 230 PASS, 0 FAIL,
every control caught. The one later commit, 17d459180, changes only `check_leannk.py`.

## Per box

| box | R in NKStored | X'F value against the program's R | closing margin | Z + C r |
|---|---|---|---|---|
| 1 | 9.18e-14 | -0.04% | 9.14e-14 | 0.701204 |
| 2 | 2.41e-12 (printed 2.38e-12) | +0.57% | 2.03e-12 | 0.876170 |
| 3 | 1.45e-13 | -0.75% | 1.36e-13 | 0.887258 |
| 4 | 1.48e-14 (printed 1.46e-14) | +0.25% | 1.29e-14 | 0.963026 |

The closing margin is -(R + (Z - 1) r + C r^2/2). Source: logs/r_write.log.

## What the 07:37 ruling became in the code

- `gen_nk_numbers.py` has `R_LEAN = {2: "2.41e-12", 4: "1.48e-14"}` and refuses a value below the printed one. Its new
  mutations `no_table` and `low_table` exit 1.
- `b{i}_Rbar`, `b{i}_nums`, `b{i}_close` and `control_program_R` are gone (56 theorems). `progR` still fails on boxes 2
  and 4: the column does not hold with the program's R.
- The eight files that fix `box2.R` and `box4.R` are untouched. `data/nk_box*.json` are unchanged.
- The 1% limit on a raise, which I had added, is gone with `b{i}_Rbar`: a raise is now a named value in `R_LEAN`.
- `check_leannk.py` holds its own copy of the two values; `check_leanbind.py` has the new box 2 R.
- `control_box4_R_big` (1e-13) still fails the closing inequality (check_leannk, part A).
- Hits for 2.39e-12 and 1.47e-14 in lean/ and proof/FORMAL.md before the change: NKStored.lean (box 2, box 4) and
  check_leanbind.py:94. None in FORMAL.md.

## Box 4's platform

The fields copied from the run's samples (own, R, tV, tF, high, wide, n, B) are Windows AMD64's. q, k, TE, tE and the
control run are arm64 macOS's. On arm64 the norms differ from the stored ones at 10 of 55 nodes, at most 1.3e-15
relative. On x86 those ten nodes give the stored norms bit for bit, 100 of 100, and the one-ulp control exits 1 (your
run; raw I361-box4norms-win2 at e2f73a89d, whose logs I read). The json's `control` still lists only nodes 5 and 25.

## Commits (branch wip/i361-box-numbers)

- 65dd39e9b solver: add a bit check of a box's stored norms for another machine
- 298bc68e3 solver: let the check of the box numbers take the boxes from 1 on
- 676fd5b36 lean: let the box-number generator take a list of boxes
- 14a395da7 proof: say where Lean's numbers for the four boxes come from
- fb78c827b proof: wrap a long line of the box numbers note
- 516a7df70 docs: rebuild the software index
- 1eae6d93e solver: add box 4's numbers from the samples made on Windows
- 58b132ebd lean: check the box numbers with the program's join formula
- 3b3ce0522 lean: add the numbers of boxes 1 and 3
- 752590a4a proof: record box 4's platform and the two failing columns
- 69aa4b898 lean: raise a box's X'F bound where the program's R does not hold
- f20275ae4 lean: add the numbers of all four boxes
- e2bd7dbbd lean: import and review the box numbers
- b4f597e4f proof: record the raised R of boxes 2 and 4 and their closing margins
- e1da341a9 lean: let the stored-number generator raise a box's R
- 934bf97cf lean: hold the X'F column against the stored R of every box
- 344e3e8ab lean: regenerate the stored and box numbers with the raised R
- 0830cbfcd lean: give the checks of the stored numbers the raised R
- 24569eadc proof: record the raised R in NKStored and the x86 norm check
- 17d459180 lean: make the conj mutation of check_leannk.py reach its test

The first five commits of the task (the script, boxes 1 to 3, the distances) are already on main.

## Commands, exit codes, decisive lines

Scripts run from solver/inner_conv unless a path says otherwise; logs are in out-361num/logs.

| run | exit | line |
|---|---|---|
| box 1, 2, 3 (`nk_box_numbers.py box N`) | 0 | PASS, every control; join of the stored samples = record |
| box 4 without `--samples-on` | 1 | 13 controls: n differs at 10 nodes (at most 1.3e-15), q at 3 |
| box 4 `--samples-on="Windows AMD64" --checked-there=5,25` | 0 | PASS; Z 0.9589, R 1.46e-14 = record |
| box 4 `--nodes=5 --samples-on=... --mutate=rho` | 1 | n differs by 9.7e-4; no file written |
| `check data` (four boxes) | 0 | PASS: 3328 numbers, 0 below their source |
| the same, `--mutate=nearest` | 1 | FAIL: 1654 below their source |
| `extra ... --check` / `--mutate=down` | 0 / 1 | distances not below / 12, 23, 34, rec below |
| `box 1 --mutate=rho`, `box 2 --mutate=te` (two nodes) | 1 / 1 | controls fire |
| nk_box_norms.py box 2 node 0 / `--mutate=ulp` | 0 / 1 | 10 of 10 bit equal / 9 of 10 |
| nk_box_norms.py box 4 node 5, arm64 | 1 | 5 of 10 bit equal, at most 8 ulp |
| gen_nk_numbers.py, then `--check` | 0 / 0 | wrote; ok |
| the same `--check --mutate=no_table,low_table` | 1 each | file differs; 2.30e-12 is below the printed R |
| check_leannk.py | 0 | OK |
| the same, with each of its 13 mutations (table below) | 1 each | each prints its FAIL line |
| check_leanbind.py | 0 | all checks passed |
| gen_nk_box_numbers.py `--selftest` | 0 | all ten mutations caught |
| gen_nk_box_numbers.py, then `--check` | 0 / 0 | wrote; ok |
| the same `--check --mutate=c0,shift,q,eps1,res,ydist,rec,rho,high,progR` | 1 each | each adds its own FAIL line |
| lean/review/check_leansmooth.py (imports the generator) | 0 | all checks passed |
| the same, `--mutate=ctl_eps,ctl_tau,ctl_cos` | 1 each | 1 FAILED |
| gen_nk_box_numbers.py `--review --errors=24,23,17` | 0 | 56 theorems: 56 printed, 56 broken |
| lean.yml run 51916230002 (e2bd7dbbd) | failure | build and coverage pass; MustFail counts 24, 22, 22 against 20 |
| lean.yml run 51919727366 (24569eadc) | success | 230 PASS, 0 FAIL; `Built DSS.NKBoxNumbers`; 9159 jobs |
| wrap_prose --since origin/main, proof_status_lint, check_links | 0 | 0 new long lines; 0 listed; 0 broken |
| make_doc_index write and check, check_csv_makers, check_la_sites | 0 | pass; no CSV added |

The run's own code (127a62bd8) also differs from the Windows samples on arm64, so the cause is the platform.

## MustFail counts

Each `wrong_*_cos` theorem raises two errors (the copied `refine` fails on a `¬` goal, then the bullet after it), so a
MustFail file's header is its theorem count plus its `cos` theorems. No local Lean run: I read this off run
51916230002.

## Every mutation of the two checks

| script (lean/review) | mutation | exit | FAIL line | Traceback |
|---|---|---|---|---|
| check_leannk.py | none | 0 | no | no |
| check_leannk.py | Z | 1 | yes | no |
| check_leannk.py | round | 1 | yes | no |
| check_leannk.py | lean | 1 | yes | no |
| check_leannk.py | join | 1 | yes | no |
| check_leannk.py | raise | 1 | yes | no |
| check_leannk.py | C | 1 | yes | no |
| check_leannk.py | R | 1 | yes | no |
| check_leannk.py | inverse | 1 | yes | no |
| check_leannk.py | conj | 1 | yes | no |
| check_leannk.py | zero | 1 | yes | no |
| check_leannk.py | B | 1 | yes | no |
| check_leannk.py | A | 1 | yes | no |
| check_leannk.py | rows | 1 | yes | no |
| check_leanbind.py | none | 0 | no | no |
| check_leanbind.py | cos | 1 | yes | no |
| check_leanbind.py | eps | 1 | yes | no |
| check_leanbind.py | tau | 1 | yes | no |
| check_leanbind.py | rho | 1 | yes | no |
| check_leanbind.py | closes | 1 | yes | no |
| check_leanbind.py | join | 1 | yes | no |
| check_leanbind.py | q | 1 | yes | no |
| check_leanbind.py | high | 1 | yes | no |
| check_leanbind.py | dg | 1 | yes | no |
| check_leanbind.py | ellipse | 1 | yes | no |
| check_leanbind.py | omega | 1 | yes | no |
| check_leanbind.py | nodeq | 1 | yes | no |

Source: logs/mutations_table.txt, at 24569eadc plus the change of 17d459180.

## Not done

- `BoxNumbers.Check` is not filled directly: the json lacks the numbers in section 3 of lean/review/leanbind_table.md.
- The fifth box is not part of the task.

## Wrong or out of date in the notes (not edited)

- proof/FORMAL.md row 75 says the data are missing; the json files now exist.
- lean/review/leanbind_table.md names nk_box_numbers{1,2} on the wip branch; boxes 1 to 4 now exist.
- lean/README.md names `box_bound` with the generator; the generator now uses `NKBoxAllow.box_bound_prog`.
- On origin/main `check_leannk.py --mutate=conj` never reaches its test: it exits 1 from a crash (`mp.mpf` of a complex
  number). Fixed on this branch in 17d459180.

## What went wrong on my side

- An early `git worktree add ~/Worktrees` run in the main checkout made a stray worktree and branch `Worktrees`. I
  checked they were mine and removed both; main was unchanged.
- The permission check declined one command (nested zsh expansions it could not parse). I stopped and asked; t5 allowed
  plain separate commands.
- I amended and force-pushed one of my own note commits on the wip branch (3b4c75fce to 06b68809b) before t5 asked for
  new commits only.
- A grep with an empty variable hung on stdin; I stopped my own task.

## Proposed findings row (numerical evidence)

Lean's box numbers come from the stored A_all runs without rerunning a box. With the radius from q >= qbRat and tau
carried to it, boxes 1 and 3 pass with the printed R; boxes 2 and 4 need R larger by 0.57% and 0.25% (2.41e-12,
1.48e-14), and then close.

## Proposed issue comment

The numbers of all four boxes are now in `solver/inner_conv/data/nk_box_numbers{1..4}.json`, read from the stored runs,
and in `lean/DSS/NKBoxNumbers.lean`. Boxes 2 and 4 need a slightly larger residual bound than the program's (2.41e-12
and 1.48e-14), because the Lean theorem evaluates tau at its own radius. `NKStored` now carries these bounds, and both
boxes still close.
