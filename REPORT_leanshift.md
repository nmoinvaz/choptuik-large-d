# #1329: the shift theorem for growing modes in Lean 4

## Verdict

Items 1–3 are proved in Lean over an abstract algebra with two derivations and over smooth real functions of (s, t).
Items 4–6 (one to one, onto, multiplicity) are proved over an abstract frame, and again on formal power series in
z = s/t² with coefficients in an algebra of functions of τ. Each rests on named conditions: `Z0` at s = 0 for the frame,
and `ODE0` (three ordinary differential equations in τ) for the series model. Convergence of the series in z is not
shown. No `sorry`, no new axiom, no `native_decide`. No error in the note was found.

Branch `wip/i1329-leanshift`, tip `80dadee57` before this report's own commit. 7 Lean files, 1570 lines, 74 theorems,
each printed by the axioms file (only propext, Classical.choice, Quot.sound) and each broken at least once.

## What is proved

| item | theorem (file) | assumed |
|---|---|---|
| 1 Proposition | `Curve.shift_lin` (`ModeShift`), `shift_lin_real` (`ModeShiftReal`) | none |
| 2 error equations | `Curve.err_ds` | none |
| 3 powers | `Curve.shift_power` | `S` an algebra map with `D S = ℓ S D`, `S φ = ε φ`, `S σ = σ` |
| 4 one to one | `Frame.inj` (`ModeShiftMult`), `series_inj` | `Z0`, `ν ≠ 1` |
| 5 onto | `Frame.onto` (`ModeShiftOnto`), `fwd_exists`, `a_unique`, `series_onto` | `Z0` |
| 6 multiplicity | `Frame.multiplicity`, `multiplicity_finrank`, `series_multiplicity` | `Z0`, `ν ≠ 1` |
| series model | `Series.volterra`, `Back.frame`, `z0_of` (`ModeShiftSeries`) | `ODE0`, `ν ≠ εℓ` |
| a base for it | `Series.smoothBase` (`ModeShiftSmooth`) | none |

`Z0 F ν` has five conditions at s = 0: `L0_onto`, `L0_ker` (ν ≠ ±ℓ), `D0_onto`, `D0_ker_u` (ν ≠ 1), `D0_ker_a`
(ν ≠ εℓ). They are the note's exclusions λ ≢ 1, 1 + iω, 2 + iω and the solvability of the equations at s = 0.
In the series model `volterra` (the step in s, no t-derivative) and `const_fixed` are proved, and `z0_of` derives
`D0_ker_u` and `D0_ker_a` from the two exclusions. `ODE0` holds `L0_onto`, `L0_ker` and `D0_onto`.

## Commits (origin/main..HEAD, 21 before this file)

Last six, newest first:

    80dadee57 lean: break the multiplicity statements at their conclusion
    0a4e5b077 lean: check the series recursion against the exact solution
    3b0c0ad3b lean: add the smooth functions of tau as a series base
    1966379ad lean: review the series frame's theorems
    f9590151b lean: restate onto, one to one and multiplicity on series
    5a0500376 lean: make the series background a frame

The earlier fifteen are items 1–6 over the abstract frame and the first review files.
The longest title is 68 characters.

## Commands

| command | exit | decisive line |
|---|---|---|
| `lake build DSS.ModeShiftSmooth` (builds all seven) | 0 | `Build completed successfully (2267 jobs)` |
| `lake env lean review/Axioms_leanshift.lean` | 0 | 74 theorems: 57 with `[propext, Classical.choice, Quot.sound]`, 17 with `[propext, Quot.sound]` |
| `lake env lean review/MustFail_leanshift.lean` | 1 | 87 errors, as the header says; `analyze_mustfail.py`: 74 wrong_ theorems, 0 without error, 0 suspicious |
| `covstatic.py` (7 files) | 0 | 74 theorems, 74 printed, 74 breaks; the four lists are empty |
| `rg "sorry\|native_decide\|^axiom" lean/DSS/ModeShift*.lean` | 1 | no match |
| `check_leanshift.py`; `converse`; `volterra` | 0 | PASS |
| `--mutate=sign\|gauge\|coef\|rate`; `converse --mutate=drift\|metric`; `volterra --mutate=weight\|index` | 1 each | FAIL |
| `wrap_prose.py --since origin/main` | 0 | 0 of 389 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3262 links checked, 0 broken |
| `make_doc_index.py check` | 1 before `write`, 0 after | SOFTWARE.md's folder list was stale (the lean/review/ file count) |
| `make_doc_index.py write` | 0 | wrote notes/README.md and SOFTWARE.md's folder list |
| `check_csv_makers.py` | 0 | 949 tracked CSVs |
| `check_la_sites.py` (solver/proof) | 0 | 0 left, 0 stale exemptions |

`check_leanshift.py` uses exact rationals and sympy and no Lean. `volterra` compares the recursion
x_{n+1} = e⁻²(M x_n + r_n)/(n + 1) with the series of the exact solution of e² x′ = M x + r.

## Not done

- Convergence: the modes of the series model are formal in z. Analyticity on a disc, and that the series' modes
  are all the modes, are not covered (note §4).
- `ODE0`: the three conditions at s = 0 need ordinary differential equations in τ (a Floquet-type solve over one echo).
  They are a named hypothesis, not proved.
- `Frame`'s fields `volterra` and `const_fixed` are proved only in the series model. In the abstract frame they
  are fields.
- `smoothBase` has no background over it: no smooth `Back` (a solution φ with the heat equation and the shift
  property) is built, so the series theorems are not yet applied to a concrete solution. Periodicity in τ is not
  part of the base.

## The note

Nothing wrong found. The exclusions of the Theorem match the `Z0` conditions one to one. The note's "power" of a
(λ + 1) is the Lean `ℓ S a = εν a`, with S the change of scale by one echo.

## Process notes

- `git stash list` is shared by all worktrees. A `git stash -u` with nothing to stash followed by `git stash pop`
  applied another branch's stash (wip/i1328-third-low) to this worktree. It conflicted in two files. I reset those two
  files to HEAD. The stash entry is intact. No other file of that task was touched. Logged in the findings file.

## Proposed findings row

```
F511 | proved in Lean (#1329) | the shift theorem's Proposition, powers, one to one, onto and multiplicity (7 files, 74 theorems, no sorry); series model with ODE0 and Z0 as named hypotheses; convergence in z not covered
```

## Proposed issue comment

Shift theorem for growing modes, in Lean (`wip/i1329-leanshift`, tip `80dadee57`; `lean/DSS/ModeShift*.lean`).

Proved: the Proposition and the error equations (algebraic and for smooth functions of (s, t)); the power of the pair;
one to one, onto and multiplicity over a frame that carries the conditions at s = 0 (`Z0`), and the same on formal
series in z = s/t² (`ODE0` named). 74 theorems, axioms only propext, Classical.choice, Quot.sound, each broken once
(87 errors). Not covered: convergence in z and the τ-equations of `ODE0`. No error found in the note.

| scenario | result |
|---|---|
| ν ≠ 1, ν ≠ εℓ, ODE0 | series map onto, one to one, same multiplicity |
| ν = 1 or ν = εℓ | not covered (the note's exclusions) |
| analytic modes | not covered |
