# M = 3: the center-series link with a second program (#364, #361)

## Verdict

The link holds at M = 3 on both solutions (numerical evidence). The integrated lateral jump equals the predicted one,
with no fitted constant, at u = 0.02 and 0.01 for harmonics 1 and 3, and on two directions where only the weak
multipliers move. It fails at u = 0.04, where the asymptotic sum is cut early. Solution 2 fails one radius check (K3).

Check rows of the CSV, each the worst over its points and both harmonics:

| test | solution 1 | solution 2 |
|---|---|---|
| K5, u = 0.02 | 2.0e-5 | 5.3e-4 |
| K5, u = 0.01 | 3.5e-15 | 5.4e-13 |
| weak part after subtracting the strong modes, u = 0.01 | 1.1e-6 | 5.6e-4 |
| weak modes alone (K7), u = 0.02 and 0.01 | 1.2e-6 | 1.65e-4 |
| jump at the zero over the jump off it | 2.7e-98 | 5.3e-76 |

K5 at u = 0.04, point A(1 + 1e-3), harmonics 1 and 3: 0.21 and 0.34 (solution 1), 1.4 and 1.1 (solution 2). The
bar is 1e-2. The sum's smallest term over the jump is then 0.35 to 1.7, so the prediction itself is no better.

The largest error in K5 is the cut of the asymptotic sum. A finer integration changes the jump by under 1e-59.

## Commits (branch wip/i364-link-m3, base origin/wip/i361-convergent f82c0780d)

| commit | what |
|---|---|
| 45e0a6d65 | the program |
| 3e8ccbffd | integration-error check, three more mutations |
| 5b748bc53 | comparison mode, block radii and nearest singularities |
| 9727a6a4c | comparison: sum y+ to j = 120, a mutation for that check |
| 06f0c6116 | comparison at all 20 stored points; CSV rows of both solutions |
| 252e22d0a | CSV rows of the comparison |
| 8e941121c | "Three harmonics" (60 lines) in proof/A_stokes_link_review.md; SOFTWARE.md's folder count |

Commit bodies were rewrapped to 72 columns and force-pushed to the wip branch; the trees are unchanged.
`SOFTWARE.md` is outside the files the task names: `make_doc_index.py write` changed one count, 64 to 65.

Files: `solver/inner_conv/stokes_link_check3.py`, `solver/inner_conv/data/stokes_link_check3.csv`.

## Commands

From solver/inner_conv, venv-i1326u python, one thread, below-normal priority, two processes at most. Each ran through
`out-364m3/run.cmd NAME ARGS`; the log is `NAME.log`.

| arguments of stokes_link_check3.py | exit | decisive line |
|---|---|---|
| `--sol=1 --csv=data/stokes_link_check3.csv` | 0 | all checks pass (843 s) |
| `--sol=2 --csv=data/stokes_link_check3.csv` | 1 | K3: ratio up to 119.31, radius 0.0483 (890 s) |
| `--mode=compare --csv=data/stokes_link_check3.csv` | 0 | all checks pass (1240 s) |
| `--mutate=sign` | 1 | K4, K5 (1.00), K5w, K7 |
| `--mutate=norm` | 1 | K5 (0.50), K5w, K7 |
| `--mutate=zero` | 1 | K1, K3 (radius 0.0059), K5b, K7 |
| `--mutate=series` | 1 | K0 (3.5e-12), K0c, K0d, K1, K3, K4, K5, K5w, K7 |
| `--mutate=swap` | 1 | K4, K5 (1.55), K5w, K7 |
| `--mutate=dir` | 1 | K7 (\|K3/K1\| 5.0e3) |
| `--mutate=b` | 1 | K2 |
| `--mutate=fast` | 1 | K0b (9.5e-13) |
| `--mutate=step` | 1 | K0d (1.0) |
| `--mode=compare --mutate=stored` | 1 | K8 (0.50), K8b (0.50) |
| `--mode=compare --mutate=zero` | 1 | K8c (4.3e-3 by integration, 1.0 by the series) |

The solution runs and their mutations used the code of 5b748bc53. The commits after it change only the comparison
and the docstring.

Checks from the root, all exit 0: `wrap_prose.py --since origin/wip/i361-convergent`, `proof_status_lint.py`,
`check_links.py`, `make_doc_index.py write` then `check`, `check_csv_makers.py`, and `check_la_sites.py` (run in
solver/proof). The program needs no 80-bit longdouble.

## One failure of my own, fixed

The first comparison run exited 1 on K8c (`compare_first.log`): my series sum for y+ was off by 100%. It summed to
j = 260, past the depth 200 at which the zero is closed. The difference from the stored value is 4.7e-14 at j = 100
to 200, 9.1e-3 at 220 and 5.4e56 at 260 (`k8c_cut.log`). The sum now stops at j = 120, as `stokes_link.py` does.
No bar was changed. One other criterion changed after data, in the first trial: K1 compares the stored `log10_top`
with harmonic 3, which it is, where I had first read harmonic 1.

## Against the forecast

| item | forecast | found |
|---|---|---|
| exponents, which modes dominate | Re γ within 0.03, strong dominate | right |
| weak over strong | about 1e-7 (from the task) | \|K1/K3\| 3e-6 along A and ω, 3e-8 along D3 |
| K5 | under 1e-2 at 0.02 and 0.01, maybe not at 0.04 | right |
| radius, solution 2 | 0.05 to 0.09 | 0.048 |
| other checks on solution 2 | all pass | K3 fails |
| Newton for one zero | 10 to 30 min | about 1.5 min |

## Not done

- The order j at which the weak modes first show was not measured. The fit used j = 220 to 260.
- The comparison with `stokes_link.py` covers solution 1 only: its stored M = 3 rows are at that zero.
- Midpoints in python-flint, no enclosures. Nothing is certified.
- No independent review of this program.
- K3 fails on solution 2 and its bar is kept, so `--sol=2` exits 1. The bar (single ratios under 40) does not suit a
  conjugate pair of nearest singularities (|u| 0.048, arg ±0.81π); the radii from blocks of 40 terms are steady.

## Shared with stokes_link.py

The model's equations (from the notes), python-flint and the stored zero (start and comparison). Not the recursion,
the jump integrator, the amplitude fit or the exponents. All but `--mode=compare` was written before
`stokes_link.py` was read. The form of the equations is that of `stokes_link_check.py`, the M = 1 check.

## In the notes

- A_stokes_link.md, the sentence "At M = 3 the weak modes, 10⁻⁷ of the largest": that holds where only S₃ moves
  (1.2e-7 in the Y₁ amplitudes along D3). Along A and ω they are 1.5e-5. The sentence on the changed C2 criterion,
  which says "where only S₃ moves", is right. S₁ there is small, not zero.
- The C9 value 1.1e-11 at M = 3 is the stored integration's own error: this program's integration gives the stored
  series sum (4.7e-14).
- A_stokes_link_review.md section 8 says M = 3 has no independent check. The new section supersedes it; I did not
  edit section 8.

No error found in the notes' equations.

## Proposed findings row

`#364/#361 (numerical evidence): a second program confirms the M = 3 link: jump = prediction, no fitted constant, to
2.0e-5 (u = 0.02) and 3.5e-15 (0.01) on solution 1, 5.3e-4 and 5.4e-13 on solution 2; the weak modes alone to 1.2e-6
and 1.65e-4. Fails at u = 0.04 (asymptotic sum cut). The 20 stored points agree: amplitudes 1.6e-5, jump 8.6e-7.`

## Proposed issue comment

> M = 3 link checked with a second program, `solver/inner_conv/stokes_link_check3.py` (numerical evidence).
>
> | relative difference, jump against prediction | ω/ω∞ 1.0156 | ω/ω∞ 1.1286 |
> |---|---|---|
> | u = 0.02 | 2.0e-5 | 5.3e-4 |
> | u = 0.01 | 3.5e-15 | 5.4e-13 |
> | weak modes alone | 1.2e-6 | 1.65e-4 |
>
> No constant is fitted to the jump. It fails at u = 0.04, where the asymptotic sum is cut early. The stored amplitudes
> and jumps of `stokes_link.py` agree at all 20 points (1.6e-5, 8.6e-7). The second solution fails the single-ratio
> radius bar because its nearest singularities are a conjugate pair; block radii give 0.048.
>
> Details: "Three harmonics" in `proof/A_stokes_link_review.md`, branch `wip/i364-link-m3`.
