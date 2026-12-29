# #1329, sixth piece: a finite-e background from the data φ₀, a₀, in Lean

Branch `wip/i1329-leanbg`, from `b3295a387` (`merge/i1329-leansurj`). Started 2026-12-29 20:24 UTC. Rows for FORMAL.md
are in `rows.md` (172–177, not entered in FORMAL.md). The hand derivation is `bg.md`, beside them.

## Verdict

Done, items 1 to 3. At finite `e`, for formal series in `s`, the background is determined by `φ₀` and `a₀` alone, and
the momentum relation follows from the other three. Lean proves that for every such pair with `T φ₀ = ε φ₀`
(`ε² = 1`), `ℓ T a₀ = a₀`, `a₀` a unit, there is exactly one solution of wave, `∂_s a = −E a` and metric, that it is
shift equivariant, and that it satisfies mom. So an `FBack` exists. Row 169's theorem is applied to one with `κ ≠ 0`:
`φ₀ = cos τ`, `a₀ = e^{−τ}`, `e = 1/2`, `ν = −1`.

* Free data: `φ₀` and `a₀` only. `E` is fixed at every level by the metric equation, `a_{n+1}` by comm,
  `φ_{n+1}` by wave.
* Exclusions: `e ≠ 0`, `e₁ ≠ 0`, `1 + e + 2 e n ≠ 0` and `1 + 2 e₁ (n + 1) ≠ 0` for every `n`. All hold for
  `e ∈ (0, 1)`, that is `D > 3`. `e = 0` is excluded: the wave equation then has no `φ_{n+1}` term.
* Mom: `M = D E − κ ζ (1 − e + 2 e s E)` obeys `e₁ 2 e s ∂_s M = e₁ (−(1 + e) + 2 e (e s² ζ² − 3 s E + h s κ²)) M`
  (`theta_mom`). Coefficient `n` is `e₁ (1 + e + 2 e n) M_n = (terms in M_{<n})`, so `M = 0` by induction.

## Commits

| Commit | What |
|---|---|
| 011800f5e | `ModeShiftBgM`: `theta_mom` |
| bef275c93 | `ModeShiftBgFix`: agreement of series, contraction fixed point |
| 44d07133d | `ModeShiftBg`: the three equations level by level; `phi_fix_iff` |
| e2af2d269 | `ModeShiftBg2`: uniqueness, shift equivariance |
| b014b6c29 | `ModeShiftBg3`: `mom_zero`, `exists_FBack` |
| 9e34331cd | `ModeShiftBg4`: the cos background, `cos_u_of_mode` |
| fc21bfd12 | `MustFail_leanshift_6`, `Axioms`, `check_leanshift.py bg` |

## Commands

| Command (from `lean/` unless noted) | Exit | Decisive line |
|---|---|---|
| `lake build DSS.ModeShiftBgM … DSS.ModeShiftBg4` (the six modules) | 0 | `Build completed successfully (2844 jobs).` |
| `lake env lean review/Axioms_leanshift.lean` | 0 | 286 theorems, only the three standard axioms; no sorry |
| `lake env lean review/MustFail_leanshift_6.lean` | 1 | 37 errors, as the header says |
| `analyze_mustfail.py` on file 6 | 0 | 25 wrong_ theorems, 37 errors, 0 without error, 0 suspicious |
| `covstatic.py` (the reviewed modules) | 0 | 286 theorems, 286 printed, 286 breaks; the four lists empty |
| `check_leanshift.py bg` (venv python, root) | 0 | PASS (about 33 s) |
| `check_leanshift.py bg --mutate=bgsE` | 1 | FAIL |
| `check_leanshift.py bg --mutate=bgdiag` | 1 | FAIL |
| `check_leanshift.py bg --mutate=bgmom` | 1 | FAIL |
| `check_leanshift.py bg --mutate=bgeps` | 1 | FAIL: `T phi_n = eps phi_n, eps = 1` |
| `bg/mom_check.py` (sympy) | 0 | the constraint propagates with the stated beta |
| `bg/mom_check.py --mutate=wave\|metric\|mom\|beta` | 1 | FAIL, each |
| `wrap_prose.py --since origin/main` | 0 | 0 of 392 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3287 links checked, 0 broken |
| `make_doc_index.py check` | 0 | pass |
| `check_csv_makers.py` | 0 | 958 tracked CSVs |
| `check_la_sites.py` (solver/proof) | 0 | 3215 sites, all exempt |

Logs are in `logs/` (`axioms6_final.log`, `mf6_final.log`, `bgf_*.log`, `momcheck_*.log`, `lint_*.out`). The bg
mutants fail on: the dropped `s E` term (`bgsE`), the wrong wave diagonal (`bgdiag`), the wrong momentum factor
(`bgmom`), and the wrong sign class `ε` (`bgeps`). No `sorry`, no new axiom, no `native_decide`, no raised heartbeat
limit. The permission check declined no command.

## What the Lean files contain

```
ModeShiftBgM.lean     theta_mom                                         (momentum defect, regular singular)
ModeShiftBgFix.lean   cg_*, fix_existsUnique                            (agreement to X^n, unique fixed point)
ModeShiftBg.lean      phi_contr, coeff_sEl_ds, phi_fix_iff              (the three equations as a fixed point)
ModeShiftBg2.lean     T_einv, Sr_sEl, exists_unique_Eqs, Eqs_equiv      (existence, uniqueness, shift equivariance)
ModeShiftBg3.lean     mom_zero, exists_FBack                            (mom from the other three; FBack from data)
ModeShiftBg4.lean     cosBg, T_cos, d_cos, cos_FBack, cos_u_of_mode     (κ ≠ 0 example at e = 1/2)
```

## What is not done

* Formal series only: no convergence of `Σ φ_n s^n`, no regularity at the center, no matching to a physical solution.
* The cos example is a datum, not a solution of the physical problem: nothing says `φ₀ = cos τ` is the `s = 0` slice of
  a regular DSS solution. It shows that row 169's hypotheses hold for `κ ≠ 0` at finite `e`, so the theorem is not only
  about the empty background.
* One `e` in Lean's example and in the numerical check. The general theorem `exists_FBack` is for every `e` with the
  exclusions above.
* `e = 0` is excluded: wave has no `φ_{n+1}` term, so the recursion does not run.
* `rows.md` is not entered in FORMAL.md, and no note was edited.

## Anything wrong in the notes

Nothing found. The note's mom propagation is not stated: it was derived here (`bg.md`, `theta_mom`).

## Proposed findings row

```
Lean proves that at finite e the DSS background in formal series in s is fixed by φ₀ and a₀ (with Tφ₀ = εφ₀, ℓTa₀ = a₀) and that mom follows from wave, comm and metric; with cos τ data at e = 1/2 (κ ≠ 0) the u-from-mode bijection applies (proved in Lean; evidence at e = 1/2; convergence, regularity at the center, a physical solution not shown)
```

## Proposed issue comment

Piece 6 of #1329 is on `wip/i1329-leanbg` (tip in the hc message). At finite `e`, for formal series in `s`, only `φ₀`
and `a₀` are free. Wave, comm and metric fix the rest level by level when `e ≠ 0` and `1 + e + 2 e n`,
`1 + 2 e₁ (n + 1)` do not vanish, and the momentum relation follows (it obeys a regular singular equation, so it
vanishes). The solution is unique and shift equivariant, so an `FBack` exists. Row 169 then holds for `φ₀ = cos τ`,
`e = 1/2`, `ν = −1`, which has `κ ≠ 0`. Convergence, regularity at the center and a physical solution are not shown.
FORMAL.md rows 172–177 are in `rows.md`; the hand derivation is `bg.md`.
