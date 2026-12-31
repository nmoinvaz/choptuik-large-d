# REPORT: how far light turns as a collapse nears the threshold, D 3.4 to 4 (#1335)

Written 2026-12-31 02:50 UTC. Branch `wip/i1335-raymax`, raw folder `I1335-raymax-dh370` of `choptuik-large-d-raw2`.
Status word: *numerical evidence*.

## Verdict

The collapse never reaches the level the echoing solution allows, at any D from 3.475 to 4. A ray of the echoing
solution turns at most 3.46π (D 3.8), 4.08π (3.7), 5.15π (3.6), 6.12π (3.55), 8.23π (3.5) and 11.52π (3.475), and the
rays of the collapses that start in the echoing part turn 36 to 59 % of that (0 of 14 cases within the 5 % bar).
The cause is the start set: the collapse's own start set, put into the stored solution, gives 2.20 to 4.89π at D 3.475
and 1.38 to 2.23π at D 3.8, and the collapse's echoing part lies inside that range at all six D.

Above the end of the rings the climb goes over into a level at D 3.55 to 3.8 (5 to 7 decades from p*; one echo is 4.2 to
4.6 decades, and 4.2 to 7.2 decades are predicted). At D 3.5 and 3.475 the level is beyond the 8 decades that the p*
bracket allows (forecast only: 6.9 to 9.6 decades). At D 3.44 (rings) the turn keeps rising (5.07π bump, 7.04π shell at
8 decades). The first ring of the spacetime is 19.1 % (D 3.44) to 10.7 % (3.8) and 7.3 % (D 4) below p* for the bump
and 13.3 % to 3.7 % and 0.49 % for the shell. The bump's ring is in the initial data. The shell's forms in the first
swing at D ≤ 3.8 and in the first echo at D 4, so it is a property of the family and the first swing, not of the
threshold. The point of change between D 3.8 and 4 was not located.

## Commits (all on `wip/i1335-raymax`, tip below; titles ≤ 72 characters, no trailer)

Branch tip before the last commit: `3e495e4f8`. The list is `git log origin/main..wip/i1335-raymax`: the code
(`solver/newmath/turns_collapse.py`, `plot_turns_collapse.py`), the tables `turns_collapse*.csv`, the figure
`turns_collapse.svg`, the note `notes/LIGHT_TURNS_COLLAPSE.md` and the regenerated `notes/README.md`/`SOFTWARE.md`. Two
commit titles over 72 characters were reworded (rebase of my own branch, force-pushed as the task allows).

## Commands (exit code, decisive line)

| Command | Exit | Decisive line |
|---|---|---|
| `turns_collapse.py flat` | 0 | 0.999959π (bar 1) |
| `flat --mutate=twice` | 1 | FAIL 1.999917π |
| `echo` D 5 | 0 | 1.5934π (table 1.5974) |
| `echo --mutate=twice` | 1 | FAIL |
| `halves` | 0 | D 5 level 1.5928π vs echo table 1.5974π |
| `halves --mutate=twice` | 1 | FAIL level 3.1857π |
| `compare` | 0 | planted 3 % agrees, 10 % does not; 22 rows; agree within 5 %: 0 |
| `compare --mutate=shift` | 1 | FAIL |
| `echotable` | 0 | D 5 gap +0.000 % |
| `echotable --mutate=shift` | 1 | FAIL D 3.475 gap +2.000 % |
| `replaysum` | 0 | 57 groups; collapse maximum 3.175π |
| `replaysum --mutate=shift` | 1 | FAIL |
| `pstarcheck` / `--mutate=drop` | 0 / 1 | D 4 p* of the bump still brackets the threshold; with `NC_DROP_DELTA=1` (a source term dropped) it does not |
| `matched` (4 phases, 6 half echoes) / `--mutate=twice` | 0 / 1 | recount of the largest ray |
| `plot_turns_collapse.py --check` / SVG edited by one byte | 0 / 1 | is current / DIFFERS |
| `wrap_prose.py --since origin/main` | 0 | 0 of 413 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3502 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | 0 | check: pass |
| `check_la_sites.py` (solver/proof) | 0 | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 0 | 1146 tracked CSVs |

D 4 planted truth (N 160): bump 1.880π and 7.302 %, shell 2.067π and 0.488 %, as in RING_THRESHOLD.md.

## What is not done

1. D 3.475 and 3.5: the level is not reached within 8 decades (p* bracket 5 × 10⁻¹⁰ relative). Forecast only.
2. No run beyond k = 8; double precision would allow 15 but the bracket of p* does not.
3. N 320 only at D 3.5, 3.6 and 3.8. The shell at D 3.8, N 320 has k = 1 to 7 (its p* bisection was stopped by hand at
   a relative bracket of 3.4 × 10⁻⁹, so k = 8 is outside the bracket).
4. No shell run at D 3.9, so where the shell's ring leaves the first swing is not located.
5. The matched maximum depends on the phases sampled (D 3.5: 3.97π at 96 phases; an earlier 98-phase sampling found a
   spike of 5.18π at one phase, about 2.07π elsewhere): a lower bound. The verdict holds for these samplings only.
6. No Rust is committed. The null-cone program is a private copy; patches `nc/raymax_crate{2,3,4}.diff` are in the raw
   folder, against the crate of another task. The cases ran with the crate2 build.
7. `open` does not exist on this machine; I used `xdg-open` on the SVG, which I cannot confirm shows a window.

## Disclosures

- The step 2 runs started about 6 minutes before `forecast.md` was pushed (it was written first).
- One time a seventh process ran beside the six allowed. A `pgrep` slipped into a command and was replaced by
  `wait-arriba proc --full`. A SIGUSR2 hit an `xargs` of mine. The stopped p* bisection of the shell at D 3.8, N 320 was
  ended with `process-arriba kill --full`, which left an orphan of the null-cone program that a second kill ended.
- The D 3.475 bump sample was borrowed from another task's raw folder (read only).
- Two controls (`matched --mutate=twice`, `compare --mutate=shift`) could not fail in their first form; both were
  redesigned, the old output is in a void folder. Rounds `r1` and `r2` of step 1 are void.
- The shell D 3.8 N 320 angle runs were made in parallel (`s2/par38.sh`, five at a time) instead of through `case.sh`,
  and their `.rays` files were copied into the case's work folder so that the build reads them.
- 179 MB of scan files were copied into the raw push worktree by a first `rsync`; I moved them to the Trash before any
  commit and added excludes.
- Forecast scoring is in `forecast.md`: 8 of 9 step 1 values in range; the dense-sampling lift (4.5 to 6π), "3 echoes at
  D 3.5" and "shell p_ring/p* below 1 %" were wrong.

## Wrong in the notes

None found. RING_THRESHOLD.md's D 4 numbers (1.88π, 2.07π, 7.3 %, 0.49 %) reproduce. I did not recheck its D 3.4 anchor
(20.27 % at N 320).

## Proposed findings row (≤ 400 characters)

`Collapses near the threshold turn 36 to 59 % of the echoing solution's level at D 3.475 to 4 because their rays start inside the part that has not echoed; the climb levels off at 5 to 7 decades from p* for D 3.55 to 3.8 and is beyond 8 decades at D 3.5 and 3.475; the first ring is a property of the family (bump: initial data), not the threshold. Numerical evidence; N 160 and N 320 agree to 0.4 %.`

## Proposed issue comment (for t5 to post)

> raymax (#1335), `wip/i1335-raymax`, note `notes/LIGHT_TURNS_COLLAPSE.md`, raw `I1335-raymax-dh370`. *Numerical evidence.*
>
> The most a ray turns in the echoing solution (rays from the cone, inside the cone only) is 11.52π at D 3.475, 8.23π
> at 3.5, 6.12π at 3.55, 5.15π at 3.6, 4.08π at 3.7, 3.46π at 3.8, 2.74π at 4 and 1.60π at 5 (D 3.4 and 3.425 have rings:
> ≥ 14.4π, growing with the follow time). Collapses of the bump and the shell reach 36 to 59 % of that in the echoing
> part, none within 5 %. The collapse's own start set placed in the stored solution gives 2.2 to 4.9π at D 3.475, so
> the gap is the start set, not the physics. The level is reached at 5 to 7 decades from p* at D 3.55 to 3.8, as the
> number of echoes predicts (4.2 to 7.2 decades), and is beyond 8 decades at D 3.5 and 3.475 (forecast only).
>
> | D | step 1 | collapse, echoing part (bump / shell) |
> |---|---|---|
> | 3.475 | 11.52 | 4.26 / 4.11 (still rising) |
> | 3.5 | 8.23 | 3.73 / 3.64 (still rising) |
> | 3.55 | 6.12 | 3.07 / 3.04 |
> | 3.6 | 5.15 | 2.64 / 2.65 |
> | 3.7 | 4.08 | 2.13 / 2.16 |
> | 3.8 | 3.46 | 1.93 / 1.96 |
> | 4 | 2.74 | 1.61 / 1.61 |
>
> First ring below p*: bump 19.1 % (D 3.44) to 10.7 % (3.8) and 7.3 % (4); shell 13.3 % to 3.7 % and 0.49 %. The bump's
> ring is in the initial data; the shell's forms in the first swing at D ≤ 3.8 and in the first echo at D 4. N 160 and
> N 320 agree to 0.4 %.
