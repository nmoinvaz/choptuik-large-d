# #1330: growing modes of echoing solutions 6 and 7 at D = infinity

**Verdict: an l = 2 gravitational wave grows on solution 6, at rate 0.3319 ± 5.3225i at both (90,31) and (110,35).**
Solution 6 has 11 growing spherical modes and solution 7 has 13, besides the shifts 0 and 1 (*numerical evidence*,
float64). Solution 7 has two growing l = 2 pairs, 0.8439 ± 4.7806i and 0.2982 ± 5.3579i.

| solution | period (from the state's omega) | fastest spherical rate, two blocks | growing modes | largest change of one |
|---|---|---|---|---|
| 6 | 1.1694176 | 4.331878816, 4.331878816 | 11 | 7.2e-9 |
| 7 | 1.1192519 | 4.843937403, 4.843937403 | 13 | 1.9e-8 |

t5's forecasts were 4.33 and 4.85.

## Method

The test field of proof/A_all_modes_shift.md (rate L - 2) in v = u/(u + a), from the ladder's states. No change of
center, and float64 is enough: the task expected double-double, which the u = 0 program needs. The states are
`e25/n6.txt` and `e25/n7.txt` of I1326-law-mm5. The list is the dense eigenvalues refined by Newton; the count is the
winding of det M from 48 and 96 pieces a side. The branch is made from origin/merge/tensor-b d6f5db0a9, which reached
main only during the run.

## Commits

- f552bf00c inner_conv: count modes on a test field in the ladder variable
- 63116a49f inner_conv: judge the test field's list on the spherical rates
- 871d8ba0e inner_conv: table the test field's counts for solutions 1 to 6
- 2b921fa26 notes: count the growing modes of echoing solutions 6 and 7
- 4ba7e10ff notes: give the sizes, rates and commands of solutions 6 and 7
- bfdc033ea notes: add the controls' table for solutions 6 and 7 and index the note
- 75243fdb2 notes: give the memory of solution 6's list
- d0f954903 notes: record the second program's count on solution 6
- 926f8ef4d notes: limit the wave claim to tensor type, as the shift note does

Raw: choptuik-large-d-raw, folder I1330-mm5, commit c28a3e251.

## Commands and exit codes

`M` is `solver/inner_conv/mode_field.py`. Logs are in the raw folder's `logs/`.

| command | exit | decisive line |
|---|---|---|
| `M spectrum` sols 1-5, two blocks each | 0 | `PASS spectrum_J90_M31` (the largest) |
| `M walk` sols 1-5, 48 and 96 pieces | 0 | winding 9, 11, 13, 15, 17 = the list |
| `M spectrum` sol 6 (90,31), (110,35) | 0 | `PASS spectrum_J110_M35` |
| `M walk` sol 6 (110,35), 48 and 96 | 0 | winding 21 = the list |
| `M spectrum` sol 7 (100,33), (110,37) `--top=1.08` | 0 | `PASS spectrum_J110_M37` |
| `M walk` sol 7 (110,37), 48 and 96 | 0 | winding 23 = the list |
| `M spectrum` sol 7 at `--top=1.05`, both blocks | 1 | FAIL: an eigenvalue too near the top side |
| `M table` and `M table --check` | 0 | `PASS table` |
| `M check` | 0 | det M(z)/det(z - L) - 1 at most 3.4e-13 |
| `M check --mutate=term` | 1 | `FAIL check (mutation term)` |
| `M spectrum --mutate=q`, `--mutate=shift` | 1, 1 | 0, 1, 2 missed by 2.6, 0.50 |
| `M walk --mutate=scale`, `--mutate=drop` | 1, 1 | `not a count`; winding 9, list 8 |
| `M table --mutate=mode`, `--mutate=count` | 1, 1 | `FAIL table (mutation ...)` |

| command (in `solver/newmath`) | exit | decisive line |
|---|---|---|
| `paper_review_phys_limits.py --to=6 --matrix=49` | 0 | solution 6, period 1.169417645 |
| `paper_review_phys_modes.py --sol=6 --J=115 --M=21 --near=...` | 0 | winding 13, 11 growing, 13 listed |
| the same without `--near` (ended by me in its winding) | 143 | FAIL: 6 of 13 listed, shift 0 missed |
| `paper_review_phys_modes.py --planted`, `--mutate=oldrule` | 0, 1 | 0 and 6 failures |
| `paper_review_phys_modes.py --sol=1 --J=60 --M=15`, `--mutate=half` | 0, 1 | winding 3; a rate at 4.46 for 1 |

Repository checks, all exit 0: wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py,
make_doc_index.py write and check, check_csv_makers.py, solver/proof/check_la_sites.py.

## Second program

`solver/newmath/paper_review_phys_modes.py` on solution 6, at (J, M) = (115, 21): winding 13 on -0.1 < Re L < 20, so 11
growing. It solves the spherical equations with the perturbed metric, from its own solution 6, so it does not use the
shift theorem. Its growing rates differ from mine by at most 1.3e-4 and its shifts by 7.2e-4. Its `--near` points were
my rates to two decimals, so only its winding number is independent of my list. It took 2090 s and 1.6 GB.

The two share no repository code, only numpy and scipy. Its solution is from paper_review_phys_limits.py, which shares
the equations, the starting numbers, the radius and the size rule with the ladder's program that made my states.

## Not done

- Nothing is certified. Walks were made on the larger block only. The second program ran at one size.
- Solution 7 was not run through a second program.
- modes_by_solution.csv is not extended: modes_all_csv.py reads the old program's outputs, so the rows are in
  data/mode_field.csv.
- Spherical rates L = 1, 2 (mod i omega) are outside the shift theorem.

## Wrong in the notes

No wrong number found. Double-double, which the task expected, was not needed in this form.

origin/main took merge/tensor-b during the run (and changed A_all_modes_shift.md). My note's wording follows main's.
Merging the branch conflicts in SOFTWARE.md only, a generated file: take main's and rerun `make_doc_index.py write`.

## Proposed findings row (status: numerical evidence)

```
At D = infinity echoing solutions 6 and 7 have 11 and 13 growing spherical modes besides the two shifts, so 2n - 1 holds to n = 7. Float64 count on a massless test field, list = winding at two block sizes; a second program gets 11 on solution 6. A tensor-type l = 2 wave grows: 0.3319 +- 5.3225i on 6; 0.8439 +- 4.7806i and 0.2982 +- 5.3579i on 7.
```

## Proposed issue comment

> Yes: at D = ∞ solution 6 has 11 growing spherical modes and solution 7 has 13, besides the shifts 0 and 1
> (*numerical evidence*, float64). A tensor-type gravitational wave with l = 2 grows on both.
>
> | criterion | verdict | solution 6 | solution 7 |
> |---|---|---|---|
> | whole winding from 48 and 96 pieces, equal to the list | pass | 21 = 21 | 23 = 23 |
> | growing rates move under 1e-3 | pass | 7.2e-9 | 1.9e-8 |
> | 0, 1, 2 within 1e-3 | pass | 5.4e-7 | 1.8e-6 |
> | a mutated operator exits 1 | pass | on small blocks of solution 1 and on the table | |
>
> Ran: mode_field.py spectrum and walk on solutions 1 to 7 (exit 0; solution 7 at `--top=1.05` exit 1, rerun at 1.08),
> and paper_review_phys_modes.py on solution 6 (winding 13, 11 growing, exit 0; growing rates within 1.3e-4).
>
> Raw: choptuik-large-d-raw, I1330-mm5, c28a3e251.
>
> Failed or weaker than asked: the second program without `--near` listed 6 of the 13. It ran at one size.
> Solution 7 has no second program.
>
> Recommended tasks:
> - Count solutions 8 and 9 with mode_field.py; why: tests 2n - 1 further; accept: winding = list at two sizes, growing
>   rates stable to 1e-3; needs converged states of 8 and 9.
> - A second reader for the converse in A_all_modes_shift.md; why: every count on the test field rests on it; accept:
>   each step checked or a finding filed.
> - Search points for paper_review_phys_modes.py above solution 5; why: its default search misses 7 of 13 on solution
>   6; accept: list = winding without `--near`, exit 0.
