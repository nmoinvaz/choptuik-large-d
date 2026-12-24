# Report: a second program for the M-harmonic solutions (#360)

## Verdict

The second program closes at M = 9, and at every odd M from 1 to 25, on a solution of the model of Theorem A at
D = inf. At M = 9, Delta = 1.64389466342629385 +- 4.8e-18 and omega/omega_inf = 0.99999944435229691 +- 3.5e-18 (ball
enclosures), and both meet the first program's. This is not Theorem A(9): there is no box in (A, omega) and no Jacobian
of the multipliers, and the program has not been reviewed.

## Commits

Branch `wip/i360-cut-second`, from `origin/wip/i361-convergent` at 127a62bd8. That branch has since moved to e7b03a507
(13 commits, with a review of A_all_truncation.md). I did not merge it. Combining the two gives one conflict, in the
generated SOFTWARE.md: take either side and run `make_doc_index.py write`. The new commits add rows to `trunc_cut.csv`
and change none, so the comparison below holds against the new file too.

| commit | title |
|---|---|
| 4b514667b | proof: show the M-harmonic model and the series system are one |
| dd914ef5d | nk_cut_second: prove the M-harmonic system has a solution at D = inf |
| 29a281f36 | nk_cut_second: table M = 1 to 25 and compare with the first program |
| 6a4e84f24 | proof: report the second program's results and what M = 9 gives |
| 52d43f36d | docs: regenerate the folder index for the second M-harmonic program |
| 9bac44d79 | proof: cite the review that ties conv.py's system to the model |
| last | this report, as REPORT_360cut.md (drop it) |

## Commands

From `solver/inner_conv`, one thread. Logs are in this folder.

| command | exit | decisive line | log |
|---|---|---|---|
| `nk_cut_second_model.py` | 0 | same model | model.log |
| `... --mutate=early` and `late`, `--product=cZ`, `cY`, `YY`, `cE` | 1 each | NOT the same | model_*.log |
| `... --mutate=swap`, `oneshot` | 1 each | NOT the same | model_swap.log, model_oneshot.log |
| `nk_cut_second.py table --Ms 1,3,...,25 --dir D --csv data/nk_cut_second.csv` | 0 | 13 of 13 close; rerun gives the same CSV byte for byte | table.log, table_repro.log |
| `nk_cut_second.py verify --centre D/centre_M9.json --probe 3` | 0 | Z 0.666821, Y0 2.1824e-18, probe passes | doc_commands.log |
| `... --mutate wshift` | 1 | Y0 1.7822e-03 is too large | doc_commands.log |
| `... --mutate ainv` | 1 | Z 1.694059 >= 1 | doc_commands.log |
| `... --mutate drop` | 1 | Y0 3.8993 is too large | doc_commands.log |
| `... --mutate early` | 1 | Y0 1.1734 is too large | doc_commands.log |
| `... --mutate late` | 1 | Y0 1.9996 is too large | doc_commands.log |
| `... --probe 3 --mutate tabs` | 1 | closes (Z 0.333411), probe: 31 failures | doc_commands.log |
| `... --probe 3 --mutate farj` | 1 | closes, probe: 7 failures | doc_commands.log |
| `nk_cut_second_compare.py` | 0 | 30 of 30 comparisons meet, at 13 values of M | doc_commands.log |
| `nk_cut_second_compare.py --mutate shift` | 1 | 0 of 30 meet | doc_commands.log |

From the root: `wrap_prose.py --since origin/wip/i361-convergent`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`, and `check_la_sites.py` in solver/proof each exit 0.

The table run took 167 s and 4.0 GB at its peak, one thread (table.log). Both forecasts held (forecast.md). I stopped my
own first table run at M = 17 and restarted it: the CSV printed rounded midpoints with the radius of the unrounded ball.
The committed CSV covers the rounding.

## Independence

`nk_point.py`, `nk_fixed.py`, `nk_cert.py`, `trunc_*.py` and `data/trunc_*.csv` were not read before the M = 9 verdict
(verdict_M9.md, 2026-12-24 19:28 UTC). Before it I had seen: A_all_truncation.md sections 1 to 3, the zeros quoted in
#360's comments, and the `KNOWN` and `ZEROS` tables of conv.py. The start values are copied from `ZEROS` and carry no
weight in the bounds. The two programs share the model's equations, python-flint and numpy.

## Not done

- No independent review of the program or the note.
- No box in the data and no Jacobian of the multipliers.
- M above 25 was not run.
- `nk_point.py`'s code was not read against the model; only its definitions in A_all_truncation.md section 2.
- At M = 3, 5, 7 only omega was compared with Theorem A's intervals, so no identification with its zeros is claimed.

## Found in the notes (not edited)

1. A_lemmas_M.md section 1 writes the last term of the V equation as [CEhat P]. The code computes [[C Ehat] P].
2. At e7b03a507, A_all_truncation.md's claim table says `conv.py`'s system is the model (*proved*, the review's point
   1), and its section 2 still ends "What is not shown: that the cuts of `conv.py` are those of A_lemmas_M.md section
   1". The review agrees with Lemma M, by another route.
3. A_stokes_link.md leaves open that `conv_mp.py`'s system is the M-model. I did not compare `conv_mp.py`'s code, so
   that stays open.

The header of A_cut_second.md names its writer, as 16 of the 26 A_*.md notes do. Drop the line if it is not wanted.

## Proposed findings row

Status: certified, once a review accepts the program. Until then the note says "closes".

> The M-harmonic model of Theorem A and the series system are one (Lemma M, proved). A second program closes on a
> solution at D = inf for odd M = 1 to 25. M = 9: Delta = 1.64389466342629385 +- 4.8e-18, omega/omega_inf =
> 0.99999944435229691 +- 3.5e-18; meets the first program. No box in the data: not Theorem A(9).

## Proposed issue comment

A second program, `solver/inner_conv/nk_cut_second.py`, closes on one solution of the M-harmonic system at D = inf for
every odd M from 1 to 25 (branch `wip/i360-cut-second`, proof/A_cut_second.md). It shares no code with `nk_point.py`.

| M = 9 | value |
|---|---|
| Delta | 1.64389466342629385 +- 4.8e-18 |
| omega/omega_inf | 0.99999944435229691 +- 3.5e-18 |
| radius of the zero / of uniqueness | 6.7e-18 / 3.5e-10 |

Both values meet the first program's. Lemma M shows that the system is the model of Theorem A. With Braaksma's theorem
this gives a zero of the multipliers at M = 9, once a review accepts the program. It does not give Theorem A(9): that
still needs a box in (A, omega) with exactly one zero and a nonsingular Jacobian there.
