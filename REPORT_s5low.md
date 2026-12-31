# Report on #1326: solution 5 below D 6 (dh610, branch wip/i1326-s5low)

**Verdict.** No point below D 6 was solved here; the walk went to another machine. What was found is at D 6: the shooting solver holds its start. Three starts, 2.4×10⁻⁵ and 3.7×10⁻⁵ apart, each end SOLVED (or nearly) with an error by the rows of 10⁻⁹ to 10⁻⁸, and continuing the stored state and the first end state at exact factors does not bring them together (stopped in the 10⁻²² stage). So the error by the rows is no error of the period above about D 5 for solution 5, and the D 6 value has to be decided on the log grid. *Numerical evidence.* The D 6 milestone (the stored 10.465991947073 within 10⁻⁸) is not met.

## Commits (branch wip/i1326-s5low, tip ec5e756c2 before this report)

- 3d7454e97 notes: add the forecast of solution 5 at D 5.75 to 4
- ec5e756c2 notes: add D 6 from two starts to the fifth solution's note
- the last commit holds this file as REPORT_s5low.md

Raw folder: `I1326-s5rt-dh610` in choptuik-large-d-raw2 (renamed from I1326-s5low-rt-dh610 on t5's word; the name I1326-s5low-dh610 is taken in the first raw repository).

## Runs (all from `/home/nathan/Source/out-s5low`, build of this branch, `scripts/solve.sh`, `fast.sh`, `cont.sh`)

| run | what | exit | decisive line |
|---|---|---|---|
| build | `cargo build --profile quick --locked --features large-sizes` | 0 | rtshoot built after 19 min |
| D 6, runs a and b | `solve.sh 3 res/r1 6 res/r1/start_6.rts` | 0 | SOLVED Δ 10.46596793780, rows 1.7e-8; 3835 s and 3479 s, peak 2.9 GB |
| D 6, fast | `fast.sh 5 res/r1 6 ...` | 1 | NOT SOLVED Δ 10.46596789732 after 16 Jacobians, 8943 s, peak 3.4 GB |
| D 6, second start | `fast.sh 3 res/r2 6 ...` | stopped | 7th Jacobian, Δ 10.4660292, rows 1.5e-8 |
| D 6, stored state continued | `cont.sh 4 res/r3/stored.rts in/walk128/6.rts` | stopped | 9 Jacobians, Δ 10.4659919 to 10.4659921 |
| D 6, first end state continued | `cont.sh 4 res/r3/mine.rts res/r1/6.rts` | stopped | 10 Jacobians, Δ 10.4659678 to 10.4659681 |
| pre-submit checks | wrap_prose.py --since origin/main; proof_status_lint.py; check_links.py; make_doc_index.py check; check_csv_makers.py; solver/proof/check_la_sites.py | 0 each | |

The table of the D 6 runs is `res/d6_table.txt`, made by `scripts/d6_table.py`. Two first attempts of `cont.sh` exited 2 (a shift error in the script) and are void (`res/r3/void_*.log`).

## Not done

- No state at D 5.875 to 4. The walk, the controls (scaled start, large constraint), the forecast scores below D 6 and `points_rt_fifth.csv` are untouched.
- The memory of a 192-harmonic solve was not measured; 128 harmonics peak at 2.9 GB (exact) and 3.4 GB (fast).
- The two continuations did not reach noise 10⁻²⁶ and the 160 and 192 harmonic solves were dropped on t5's word.
- Fast settings (f64 factors, tol 10⁻⁸) are no faster than the exact two runs at D 6.

## Wrong or unclear in the notes (not fixed)

- notes/REVERSAL_FORMULA.md §7: its table of J steps (D 6: 1.76, 1.92, 1.97, 1.99; D 4: 1.32, 1.35, 1.39) does not match J steps from the stored Δ with the stated definition (D 6: 1.9095, 1.9197, 1.9486, 1.9699; D 4: 1.614, 1.378, 1.400).
- notes/FIFTH_SOLUTION_RT.md §10 and §12 take the second setting that starts from the point's own state as a check; section 15 shows it checks little.
- check_links.py prints "19 broken" with exit 0 in this worktree; I added no link.

## Proposed findings row

friction: a solve that starts 2.4e-5 from another start at D 6 ends SOLVED with rows error 1e-9 to 1e-8 and keeps its own period (weakest singular value 2e-14); rtshoot's error by the rows says nothing about the period of solution 5 above D 5. Numerical evidence, raw I1326-s5rt-dh610.

## Proposed issue comment

Solution 5 at D 6 on rtshoot, 128 harmonics: three starts (Δ 10.465969, 10.465992, 10.466030) each solve to an error by the rows of 1e-9 to 1e-8 and keep their own period; exact continuation to noise 1e-22 does not merge them. The fast settings (f64 factors) agree with the exact ones to 4e-8 but are no faster here. Table in notes/FIFTH_SOLUTION_RT.md section 15, raw in I1326-s5rt-dh610.
