# #1329, third piece: the shift theorem on a background with φ ≠ 0

Branch `wip/i1329-leanshift3`, from the tip of `wip/i1329-leanshift2` (11abb60e1). Started 2026-12-29 18:06 UTC, done
18:30 UTC.

## Verdict

Done, items 1 and 2. Over any base there is exactly one background with given data `φ₀`, `a₀` at `s = 0`
(`Back.exists_of_data`, `unique_of_data`), and the series theorems of the earlier pieces (onto, one to one,
multiplicity) therefore hold for backgrounds with `φ ≠ 0`. `cosBack` is one with all hypotheses discharged:
`φ₀ = cos(2πτ/T)`, `h = T/2`, `ε = −1`, `a₀ = e^{−τ}`, with only `T ≠ 0`, `σ ≠ 0` and `ν ∉ {1, e^{T/2}, −e^{T/2}}`.
Item 3 did not arise: the frame (`Base`, `Back`) is unchanged, so every old statement compiles as before.

What this does not give (stated in the headers of both files): the series in `z` are formal and may diverge, since the
data at `s = 0` of a real solution are special; regularity at the center is not used, so the result is about the formal
linear problem and not about a solution of the field equations.

## Commits

| Commit | What |
|---|---|
| fa0b79799 | the recursion `Seq` and its uniqueness; congruence of the right-hand sides |
| 71d35f6f8 | `Back.exists_of_data`, `unique_of_data`, `existsUnique_of_data` |
| cef57e52b | `ModeShiftNontriv.lean`: `dataBack`, the series theorems on it, `cosBack` |
| 10985867f | `#print axioms` and the broken statements of the 32 new theorems (third MustFail file) |
| dcaf84a19 | `check_leanshift.py back` with three mutants |

## Commands

| Command (from `lean/` unless noted) | Exit | Decisive line |
|---|---|---|
| `lake build DSS.ModeShiftBack DSS.ModeShiftNontriv` | 0 | `Build completed successfully (2831 jobs).`, no warnings |
| `lake env lean review/Axioms_leanshift.lean` | 0 | 147 theorems, only propext, Classical.choice, Quot.sound (126, 20, 1) |
| `lake env lean review/MustFail_leanshift.lean` | 1 | 87 errors, as the header says |
| `lake env lean review/MustFail_leanshift_2.lean` | 1 | 52 errors, as the header says |
| `lake env lean review/MustFail_leanshift_3.lean` | 1 | 45 errors, as the header says |
| `analyze_mustfail.py` on file 3 | 0 | 32 wrong_ theorems, 45 errors, 0 without error, 0 suspicious |
| `covstatic.py` (13 modules) | 0 | 147 theorems, 147 printed, 147 breaks; the four lists empty |
| `check_leanshift.py back` (root) | 0 | PASS: both equations through order `z²`, periods through `z³` |
| `check_leanshift.py back --mutate=eps` | 1 | `T phi_n = eps phi_n, eps = 1: fails at [0, 1, 2, 3]` |
| `check_leanshift.py back --mutate=weight` | 1 | both equations fail at orders 0–2 |
| `check_leanshift.py back --mutate=sign` | 1 | `a_s = ...` fails at orders 0–2 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 391 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3262 links checked, 0 broken |
| `make_doc_index.py check` | 0 | pass |
| `check_csv_makers.py` | 0 | 949 tracked CSVs |
| `check_la_sites.py` (solver/proof) | 0 | 3215 sites, all exempt |

No `sorry`, no new axiom, no `native_decide` in the two new files. The permission check declined no command.

## What the Lean files contain

```
ModeShiftBack.lean      generic over Base K R (K a field, char 0)
  Seq, Seq_unique       sequence with a given x₀ and x_{n+1} = F n (x₀..x_n), and its uniqueness
  rφ, ra, pF            the right-hand sides of φ_s = a ∂(a ∂φ) and a_s = −σ (a ∂φ)² a
  sol_heat, sol_ds_a    the series solφ, sola solve both equations
  eqs_unique            two solutions with equal data are equal
  equiv_eqs             (ε Sφ, ℓ Sa) solves the same equations when ε² = 1
  Back.exists_of_data   a Back B with the data; every coefficient has the period (by uniqueness)
  Back.unique_of_data
ModeShiftNontriv.lean   the smooth base
  dataBack              exists_of_data over smoothBase h, for a₀ = e^{−τ} p
  smooth_existsUnique, dataBack_unique, dataBack_multiplicity
  cosBack, cosBack_φ_ne, cosBack_onto, cosBack_inj, cosBack_multiplicity
```

## Not done

- Convergence of the series in `z` for the data of `cosBack` or any other data (open, as in row 158).
- That `φ₀`, `a₀` come from a solution with a regular center.
- `σ = 0` (the pair does not decouple; row 156).

## Wrong or stale in the notes

- FORMAL.md row 157 says a `φ ≠ 0` "needs the recursion of `φ` and `a` in `z`". Rows 159–160 close that; the sentence
  should say what remains open (convergence).
- `lean/README.md` and `lean/review/coverage.txt` were not edited (not allowed); they need the two new modules and the
  third MustFail file `MustFail_leanshift_3.lean` (45 errors).

## FORMAL.md rows

Rows 159–161 are in `~/Source/out-leanshift/rows.md`, 7 columns in the first table and 4 in the second (counted by
script).

## Proposed findings row

```
Proved in Lean: over any Base there is exactly one Back with given data phi0, a0 at s = 0 (a0 a unit, T phi0 = eps phi0, l T a0 = a0), so onto, one to one and multiplicity hold for phi != 0, e.g. phi0 = cos(2 pi tau / T), h = T/2. Series are formal and may diverge; regularity at the center is not used.
```

## Proposed issue comment

Piece 3 of #1329 is done on `wip/i1329-leanshift3`. A background over any base is fixed by its data `φ₀`, `a₀` at
`s = 0`, and it is the only one with those data. The onto, one to one and multiplicity theorems therefore hold for
`φ ≠ 0`, and `cosBack` (`φ₀ = cos(2πτ/T)`, `h = T/2`, `ε = −1`) has them with only `σ ≠ 0` and
`ν ∉ {1, ±e^{T/2}}`. The series are formal and may diverge, and regularity at the center is not used. Rows 159–161.
