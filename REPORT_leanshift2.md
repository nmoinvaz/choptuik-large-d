# REPORT_leanshift2: ODE0 on smooth functions, a smooth background, a geometric bound (#1329, second piece)

**Verdict.** All three items are done and pushed (branch `wip/i1329-leanshift2`). Items 1 and 2 are *proved* in Lean:
`Back.ode0` proves `L0_onto`, `L0_ker` and `D0_onto` for every background over `smoothBase h`, and `smoothBack` gives
one smooth background (φ = 0, which is trivial). Item 3 is *proved* in Lean in the form "geometric bounds on the
coefficients of the system give a geometric bound on the solution's"; it is not applied to the background's own series,
and it gives absolute convergence in a seminorm, not a sum (`smoothFns` is not complete). No sorry, no new axiom,
no `native_decide`; the axioms printed are propext, Classical.choice and Quot.sound only.

## Commits (branch from c36998c70)

| commit | what |
|---|---|
| 6b577ad73 | `ModeShiftODE.lean`: `antideriv`, `ode1`, `ode_hom`, `const_of_smoothD`; start of `ModeShiftODE0.lean` |
| 3dff62b5f | `ModeShiftODE0.lean`: `Back.ode0` |
| 6265e64bb | `ModeShiftSmoothBack.lean`: `smoothBack`, `smooth_onto`, `smooth_inj`, `smooth_multiplicity`, `smoothBack_multiplicity` |
| 152c1847d | `ModeShiftConv.lean`: `coeff_bound`, `summable_radius`, `supN`, `smooth_coeff_bound` |
| 87cf5f8f5 | review files (Axioms, MustFail, MustFail_2), `check_leanshift.py ode0` and `conv`, `DSS.lean` imports |

## Item 1: which exclusion each condition is

Set σ = s² (needs σ ≠ 0), f ± a/s as coordinates. Each condition is a first-order equation y′ = c y + r.

| condition | what it is | exclusion of the note |
|---|---|---|
| `D0_onto` | `α f′ = p`: an integral | none (existence). The note's λ ≢ 2 + iω (power of u, step 3) is `D0_ker_u`, `ν ≠ 1`, which row 153 already derives |
| `L0_onto` | two integrals in f ± a/s | none (existence) |
| `L0_ker` | the kernel ψ(A, B), constants A, B; the shift acts on it as ψ(A, B) ↦ ℓψ(A, B) (ε = 1) or ℓψ(B, A) (ε = −1), so the shifted equation is bijective iff `ν ≠ ℓ` and `ν ≠ εℓ` | λ ≢ 1 (mod iω) of the note, the one used in "exactly one solution" of Onto step 1 and in One to one |

For ε = 1 the two conditions are the same. For ε = −1 both signs are needed. The note's "mod iω" covers both, but
`Z0.D0_ker_a` has only `ν ≠ εℓ`. The Lean theorem therefore takes `ν ≠ ℓ` and `ν ≠ εℓ`. That is not a gap in the note.
The map from ν to the note's λ is my reading, not a theorem.

## Item 2

- φ = 0 is trivial: κ = 0, so the pair equations decouple. `a = e^{−τ} p` with `p` a unit of period `h`.
- A nonzero φ is not simple. A φ independent of z fails the heat equation (it needs `a·φ₀′` constant), and a full φ
  needs the recursion of φ and a in z. Not built.
- No new field in `Base`. Periodicity is already carried by `Back.S_a` (ℓ T α = α) and `Back.S_φ` (T φ₀ = ε φ₀),
  and `ode0` uses them. I did not add a periodicity field to `smoothBase`, because the base has no use for it
  (the multiplier enters only through the background).

## Item 3: the exact statement

`Series.coeff_bound`. Let `N` be a seminorm on the coefficient algebra with `N(xy) ≤ N(x) N(y)`. Let the six series of
`ds x = m₁₁x + m₁₂y + r₁`, `ds y = m₂₁x + m₂₂y + r₂` have `N(coeff i ·) ≤ A qⁱ` (A, q ≥ 0), let `N(e⁻²) ≤ c₀` and
`N(coeff 0 x), N(coeff 0 y) ≤ K` with `K ≥ 1`. Then `N(coeff n x), N(coeff n y) ≤ K Qⁿ` with
`Q = max 1 (max q (3 c₀ A))`. `summable_radius`: `Σ N(xₙ) rⁿ ≤ K/(1 − Q r)` for `Q r < 1`.
`supN a b` (sup over `[a, b]`) is such an `N` on `smoothFns`, so `smooth_coeff_bound` needs only the bounds on the six
series and on the constant terms. Mathlib had what was needed (`Seminorm`, `ContinuousMap` norm, geometric series).

What the theorem does not give:

- The coefficients of the background's own series (κ, c) are not shown to be geometric. They are hypotheses.
- In the step f_s = δκ − a Dκ, a_s = σ(κp − f Dκ) the source `r = (δκ, σκp)` contains `δκ = Dp − gκ`. D raises a
  coefficient's weight by its index, so a geometric bound on r needs bounds on the τ-derivatives of the mode's series.
  This is not shown, and the analyticity of the modes in z (the note's "A mode with summable harmonics ...") stays open.
- Convergence is absolute in `N`. `smoothFns` is not complete, so no sum is formed there.

## Commands (all from the worktree)

| command | exit | decisive line |
|---|---|---|
| `lake build` of the four new modules | 0 | Build completed successfully (2778 jobs) |
| `lake env lean review/MustFail_leanshift.lean` | 1 | 87 errors, 74 wrong_ theorems, 0 without error, 0 suspicious |
| `lake env lean review/MustFail_leanshift_2.lean` | 1 | 52 errors, 41 wrong_ theorems, 0 without error, 0 suspicious |
| `lake env lean review/Axioms_leanshift.lean` | 0 | 115 printed: 98 with propext, Classical.choice, Quot.sound; 17 with propext, Quot.sound |
| `covstatic.py ... leanshift` | 0 | 115 theorems, 0 private, 115 printed, 115 breaks; four lists empty |
| `check_leanshift.py`, `converse`, `volterra`, `ode0`, `conv` | 0 | PASS |
| `check_leanshift.py ode0 --mutate=sign`, `conv --mutate=Q` | 1 | FAIL (as it must) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 390 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py check` | 0 | pass |
| `check_csv_makers.py` | 0 | 949 tracked CSVs |
| `check_la_sites.py` (solver/proof) | 0 | 3215 sites, 3215 exempt |

The mutations of `MustFail_leanshift_2.lean` are my own choice (one per theorem, a sign, a factor, a swapped
constant or a hypothesis). The count of 100 errors per file forced the second file, `MustFail_leanshift_2.lean`.

## Not done

- A nonzero φ in `smoothBack`, and the recursion of φ and a in z.
- σ = 0 in `ode0` (the pair does not decouple there).
- Geometric bounds for the background's own coefficients and for `D` of the modes (see item 3).
- FORMAL.md rows are in `~/Source/out-leanshift/rows.md`, rows 155 to 158, 7 and 4 columns (counted by script); I did
  not edit FORMAL.md, README or the notes.

## Anything wrong in the notes

Nothing wrong. One point to state in `A_all_modes_shift.md`: step 1 of Onto needs σ ≠ 0 in the Lean proof (it
diagonalizes the pair with s² = σ). The note has σ ≠ 0 implicitly, since c_s = σκ²c.

## Proposed findings row (≤400 chars)

```
lean | ODE0 and the geometric bound on smooth functions of τ | proved (Lean, #1329): L0_onto, L0_ker and
D0_onto hold over smoothBase h for σ ≠ 0, ν ≠ e^h, ν ≠ εe^h; one smooth background (φ = 0, trivial);
coefficients of the series solution are bounded by K Qⁿ from geometric bounds on the system. Not shown: bounds
for the background's own series and for D of the modes.
```

## Proposed issue comment

Second piece of #1329 is on `wip/i1329-leanshift2` (tip: see the last commit). `ODE0` is proved for smooth functions of
τ (σ ≠ 0, ν ≠ e^h, ν ≠ εe^h): `D0_onto` and `L0_onto` are integrals with no exclusion, `L0_ker` is the note's λ ≢ 1 (mod
iω). One smooth background exists (φ = 0, trivial). The series solution's coefficients are bounded by K Qⁿ when those of
the system are bounded geometrically. Open: bounds for the background's series and the τ-derivatives of the modes, and a
nonzero φ.
