# Review of the every-real-D proof (#1326)

## Verdict

**The theorem holds.** f_c ≠ f_1 at κ = ∞ for every real n ≥ 4, so Theorem B holds at every real D > 3. An independent
certificate by another method gives a gap of at least 0.513 and overlaps all 128 balls of the reviewed CSV.

**The barrier joins the start line without a gap.** Every row starts at Re ω = 22 from the disc |e| ≤ 0.12, and every
point of that line, with the half line to its right, has |ω| ≥ 22 > 20.

**The reviewed program did not prove two things**, both repaired on this branch:

| item | was it a gap? | were the reviewed 64 pieces right without the repair? |
|---|---|---|
| sheet of the start root | yes: `Walk()` accepts a certified root of another sheet | yes: the repaired run changes no field but seconds |
| Krawczyk's derivative over a box that need not hold x | yes: the test as written can return a box without a root | yes: no radius grows and midpoints are unchanged |

Also: the lemma's "≤ 0.866" is false (0.866428; write 0.867), and Theorem B step 2 needs "for small w". The full table
of steps is in `notes/NO_ECHO_EVERY_REAL_D_review.md`.

## t5's four items

1. `Walk.__init__` requires 0 < Im L < π for the whole ball of L = u − 1 − 2m²ω, at m and at its mid value.
   **Two starts keep another test, where that inequality cannot hold.** The piece that reaches m = 0 has L = 0 there
   (it takes |u − 1| < ½ and |2m²ω| < 1). Starts by the center keep |u| < ½, since past the bottom line Im L > π.
2. `--mutate=sheet` exits 1 at the new test: "the start at Re omega = 22 has a root on another sheet of ln(1 + z)".
3. All 64 pieces and the program's controls rerun. With repair 1 the CSV is the same outside `seconds`.
4. The hull is a real gap in the test, so it is repaired in its own commit. That changes numbers:

| column | rows changed | largest change |
|---|---|---|
| e1_r | 2, smaller | 7.3e-12 |
| ec_r | 1, smaller | 3.6e-12 |
| emax | 49 | 3.0e-11 |
| left | 59 | 7.9e-11 |

The cause is the wider derivative in `krawczyk()`, the only change between the two runs. Midpoints, gaps, pass flags
and step counts are bit-identical. The committed CSV is now the repaired program's.

## Commits (base 408114e7b)

```
89b82eda2 newmath: add a referee's certificate for f_c != f_1 at every real n
e54ecd746 newmath: enclose e(-1) of both solutions on 64 pieces, gap 0.513
ff2a64587 newmath: check the lemma's constants and the start root's sheet
3db679236 newmath: probe the continued branch, and step 2 of Theorem B at w = 2
d074ba262 newmath: record the probe of all 64 pieces
1951d0a45 newmath: run the sheet demonstration on the reviewed program
84dbb4938 newmath: check the sheet of the start root                              (repair 1)
ca4672a3f newmath: take Krawczyk's derivative over the hull of box and point     (repair 2)
09ca686fb newmath: run the probe on the reviewed program
a4c22a76c newmath: add the step 2 row to the lemma's CSV
e5ebdd019 notes: review of the proof that Theorem B has no exception
```

## Commands (from `solver/newmath`, at most 2 processes)

`R` = `no_echo_every_real_D_review.py`, `P` = `no_echo_every_real_D.py`.

| command | exit | decisive line | log |
|---|---|---|---|
| `R --csv=no_echo_every_real_D_review.csv --procs=2` | 0 | 64 pieces cover m 0..0.5, smallest gap 0.5131 | cert.log |
| `R --mutate=sign` | 1 | barrier at the start fails | mutations.log |
| `R --mutate=same` | 1 | smallest gap −0.0013 | mutations.log |
| `R --mutate=coef` | 1 | n = 4 exact solution outside the enclosure | mutations.log |
| `R --mutate=drop` | 1 | m covered only to 0.1328125 | mutations.log |
| `R --compare=no_echo_every_real_D.csv` | 0 | 128 balls compared, note's four bounds and 7 rows agree | compare.log |
| the same with `--mutate=shift` | 1 | balls apart | compare_mut.log |
| `R --lemma` | 0 | all rows ok | lemma.log |
| `R --lemma --mutate=lemma` | 1 | 0.8664275 ≤ 0.866 NOT SO | lemma_mut.log |
| `..._review_sheet.py --csv` | 0 | the reviewed start check accepts a root of another sheet | sheet.log |
| the same with `--mutate=repair` | 1 | refused by the repaired test | sheet_mut.log |
| `..._review_probe.py --procs=2 --csv=..._review_probe.csv` | 0 | 64 pieces: no hole, CSV bit-identical | probe.log |
| the probe with `--mutate=branch`, `rect`, `bound` | 1, 1, 1 | FAIL pieces [40] | probe_mut_*.log |
| repair 1: `P --mutate=sheet`, `same`, `coef`, `drop`, `lemma` | 1 each | FAIL | r1_mut_*.log, mut_sheet.log |
| repair 1: all 64 pieces (two runs, below) | 0 | 64 rows, 64 ok; 0 fields differ outside seconds | r1_full.log, r1_rest.log |
| both repairs: `P --mutate=sheet`, `hull`, `same`, `coef`, `drop`, `lemma` | 1 each | FAIL | r2_mut_*.log |
| both repairs: all 64 pieces in four `--pieces=` runs | 0 each | 16 of 16 pass, four times | r2_part*.log |

From the root: `make_doc_index.py write` 0, `make_doc_index.py check` 0, `wrap_prose.py --since origin/main` 0 (1 before
two lines of the new note were rewrapped), `proof_status_lint.py` 0, `check_links.py` 0, `check_la_sites.py` (in
solver/proof) 0, `check_csv_makers.py` 0 (checks.log).

## How the runs went

- The probe's first run was stopped by me after 14 pieces, to add the continued-branch count.
- Repair 1's full run was stopped for low memory after pieces 0–45. Pieces 46–63 ran separately.
  Sessions on other tasks held several GB per process then.
- Both repaired CSVs are assembled from the runs' row lines by `logcsv.py` (out folder), not written by one `--csv` run.
- Repair 2's first run was stopped by me: the planted Krawczyk case failed for its own reason (an exact residual never
  gets containment in 15 steps). The plant now uses a ball residual, and passes and fails as it should.
- I removed the four mutation logs of that stopped run with `rm -f` on a variable path. The next run recreated them.

## Not done

- Nobody independent has read the two repairs.
- My certificate encloses values along its own paths only. No singularity between them rests on the program's rows,
  which I read and probed but did not recompute by another method.
- The CSV's balls are still rounded to nearest, not outward (at most a unit in the last place).
- `gfun` and `gprime` still use the principal branch's derivative bounds with nothing to keep the continued branch out.
  The probe finds no such use in the 64 pieces.

## Wrong or out of date in the notes (not edited)

- `NO_ECHO_EVERY_REAL_D.md`: "≤ 0.866"; "At x = 22 elsewhere, the root with Im z > 0" (needs the principal logarithm);
  the list of four mutations (now six); Gaps, "Nobody has checked this yet".
- `NO_ECHO_LARGE_D.md`: step 2, "crossed only downward" (for small w); Results, Theorem B and gap (2) still state a
  finite set of exceptions.
- `NEW_MATH.md`: the verdicts still say "outside a finite set".

## Proposed findings row

> Theorem B has no exceptional dimension: f_c ≠ f_1 at κ = ∞ for every real n ≥ 4 (certified, trusted code
> python-flint/FLINT), so infinitely many echo-free solutions at every real D > 3. An independent certificate agrees
> (gap ≥ 0.513). The program's start-sheet and Krawczyk tests were repaired; its balls stand.

## Proposed issue comment

> Reviewed the proof that Theorem B has no exceptional dimension. It holds. Two tests of the program proved less than
> they should and are now repaired; all 64 pieces pass.
>
> | scenario | expected behavior |
> |---|---|
> | a start root on another sheet of the logarithm | refused at the start |
> | Krawczyk's point outside its box | derivative taken over the hull of both |
> | the 64 pieces of m | all pass; midpoints and gaps unchanged |
