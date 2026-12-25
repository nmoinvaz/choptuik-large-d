# Review of proof/A_all_modes_box.md and mode_box.py (#361)

## Verdict

**No fault found in points 1 to 6 and 8 that changes a count or a bound's validity.**

**The line Re −0.1 is not complete.** It reached Im λ = 3.215 of 3.822 at 22:00 UTC. At 23:46 UTC it reached 3.391,
with one gap from 3.320 to 3.350. The line Re 1.5 is complete. So the certificates give one mode right of Re λ = 1.5
for every D ≥ 2002, and not yet "one physical growing mode".

The full text is `proof/A_all_modes_box_review.md` on branch `wip/i361-modes-box-review`.

| point | verdict |
|---|---|
| 1 argument | right, but badly explained |
| 2 operator at e > 0 | right |
| 3 field errors, `moved_by` | right |
| 4 bordered inverse | right, but badly explained |
| 5 `heavy` | right, but badly explained |
| 6 paths that leave the box | right, but badly explained |
| 7 records | Re 1.5 right; Re −0.1 incomplete; two field files allowed |
| 8 independent count | right: 3 at a = −0.1, 1 at a = 1.5, at e = 0, 1/4000, 1/2000 (float64 evidence) |
| 9 faulty copies | none of 8 gives the unchanged numbers; 5 still pass the strip |

Latest: at 00:10 UTC (25 Dec) the line Re −0.1 reached Im 3.431 of 3.822, with no gap, and `cover` still exits 1
(late_0010/cover.log). The review quotes its own 23:46 state.

## To change (none blocks the count)

1. Note, section 1: say "with odd harmonics". The counts 3 and 1 are counts for those.
2. Note, section 2: continuity in e is argued for A and B only. Add ‖I (H(e) − H(0))‖ ≤ ρe.
3. `fields` reads no certificate. The radius is typed. It should read it and compare ω.
4. The program uses a weighted step that the note does not state. It holds by the 1% margin in La.
5. The aliasing weight 1.3h covers r ≤ 0.13, as the lines were run. The default `--rmax` is 0.2. Use 1.5.
6. Note: "K̄ the operator of the fields" is the operator on the finite box. The paths need χ and their two sentences.
7. `mode_path.py` checks no radius and only one field file's hash. `fields` should store the hash of `poly.json`.
8. Run `nk_box.py margin` on `nk/box1p`. Its samples come from code older than 83eee7bdd.

Two field files are allowed for one line. Both radii are certified, the two zeros are the same solution, and both cover
the same box of e.

## Merging

- `SOFTWARE.md` conflicts with the base, which moved 93 commits. Take the base's file, then run
  `python3 make_doc_index.py write`.
- The branch was reviewed on base 7e407acdf. Since then `mode_path.py` changed only its short control (c0a566823, which
  the review names).
- Drop the last two commits (`REPORT_361mbrev.md`).

## Commits

- 8eacbfc2f inner_conv: add a second float64 writing of the box's K for review
- bf4c312a1 inner_conv: give the box review's back check a control
- 41716cdd3 inner_conv: add the box review's weight check and faulty copies
- 9581a3792 proof: review points 1-6 and 8 of the all-large-D mode count
- 7e952cb1f inner_conv: check a line's records from two field files in the box review
- 92bee9074 inner_conv: test the box review's shift bound against perturbed fields
- f7d0ff23a proof: review the box mode count's bound on the solution's shift
- 29469ad68 proof: require certificates for both centers in the box review's join
- 9a9a5a2d8 inner_conv: read a second certificate from the join's verdict
- 0d97170fc inner_conv: let the box review run one strip with an expected outcome
- f2b2519f8 proof: review the box mode count against faulty copies of the program
- fcd57dd8f proof: review the records of the box mode count as far as they go
- 4aa21c9b2 proof: shorten the records section of the box review
- d7142ed8a docs: list the box review's scripts in the folder index
- a79413d2b proof: add the reruns and the second certificate to the box review
- 3145c5635 proof: run the box review's norm check at J = 30
- e3350b85d inner_conv: say which block size the box review's norm check needs

## Commands and exit codes

The documented commands, run again from `solver/inner_conv` (`recheck.sh`, output in `recheck.log`):

| command | exit | decisive line |
|---|---|---|
| `mode_box_review.py back P` / `--mutate=c` | 0 / 1 | PASS / FAIL |
| `node P` / `--mutate=noE` | 0 / 1 | PASS 2.1e-16 / FAIL 2.0e-01 |
| `norms P R --J=30`, Re −0.1 and 1.5 | 0, 0 | worst 0.059% and 0.001% |
| the same with `--mutate=noE` | 1 | FAIL 79.666% |
| `count P --e=1/4000 --a=-0.1 --want=3` | 0 | PASS want 3, also at `--J=30` |
| `count P --e=1/4000 --a=1.5 --want=1` | 0 | PASS want 1, also at `--J=30` |
| the first with `--mutate=noE` | 1 | FAIL want 3 |
| `weights F1` / `--mutate=tight` | 0 / 1 | S3 −1.46% / +1.08% |
| `moved P` / `--mutate=low` | 0 / 1 | PASS / FAIL |
| `mode_box.py join`, Re 1.5 | 0 | NO MODE, 17 pieces, largest column 0.7552 |
| `mode_box_review.py cover`, Re −0.1 | 1 | the line ends at Im 3.214812 (incomplete) |
| `--mutate=far` / `--mutate=drop` | 1 / 1 | may be another solution / gap at 2.109358 |

`norms` without `--J=30` fails (3.9%). The review's command lacked it; fixed in 3145c5635.

Longer runs, not repeated:

| command | exit | decisive line |
|---|---|---|
| `mode_box_review_mutants.py F1 R --row=1` | 0 | PASS; base 0.0 from the record |
| the same with `--mutate=null` | 1 | FAIL null |
| `one`, Re 1 from −0.04, `--want=refused` | 0 | refused, near column 9.0 |
| the same disc at Re 1.5, `--want=refused` (control) | 1 | the strip passes |
| `--row=11 --only=base` on Re 1.5 | 0 | PASS, 0.0 from the record |
| `--row=2 --only=base` with the `mb2` fields | 0 | PASS, 0.0 from the record |
| `mode_box.py check F1 30 17` | 0 | PASS, 1.1e-15 |
| the same with `--mutate=energy` | 1 | FAIL, 1.5e-6 |
| `nk_box.py join` on box1p, in a copy of `boxcode14` | 0 | CLOSES, r 8.26e-15, the same lines as `join33.log` |
| `wrap_prose.py --since origin/wip/i361-convergent` | 0 | 0 files gained long lines |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` | 0 | pass |
| `check_csv_makers.py`, `solver/proof/check_la_sites.py` | 0 | pass |

## Not done

- The line Re −0.1 past 3.215. Its records past 3.215 were only joined with `cover`: to 3.391 with a gap at
  23:46 UTC, to 3.431 with none at 00:10.
- `nk_box.py margin` on box1p.
- Nothing on a second box: there is none to review.
- `sides` was checked by reading, not rerun.

## Seen beside the task

The pieces of the line shrink as Im λ rises: r fell from 0.06 to 0.02, and t5's runs have refusals with a near column
of 0.99 and 1.03 (`mb2/top2.log`). The line may be slow to finish.

## Proposed findings row

The review of the count of growing modes at large D (#361) finds no fault in the argument, operator or bounds that
changes a count. Certified (mode_box.py): one mode right of Re λ = 1.5 for every D ≥ 2002. 
The line Re −0.1 was incomplete (3.215 of
3.822 at 22:00 UTC), so three modes right of −0.1 is numerical evidence only: a float64 count gives 3.

## Proposed issue comment

Review of `proof/A_all_modes_box.md` is in `proof/A_all_modes_box_review.md`. No fault found that changes a count or a
bound. An independent float64 count gives 3 modes right of Re λ = −0.1 and 1 right of 1.5 at e = 0, 1/4000 and 1/2000.
The line Re 1.5 is certified. The line Re −0.1 was not complete at the time of the review, so the certified statement is
one mode right of 1.5 for every D ≥ 2002. Eight small repairs are listed in the review.
