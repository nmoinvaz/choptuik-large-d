# #1329, fifth piece: every mode comes from one u, in Lean

Branch `wip/i1329-leansurj`, from `2d99c067e` (tip of `wip/i1329-leanreact`). Started 2026-12-29 19:29 UTC. Rows for
FORMAL.md are in `rows.md` (166–171, not entered in FORMAL.md). The hand proof for section 5 is `surj.md`, beside them.

## Verdict

Done, items 1 to 4. For formal series in `s`, at finite `e`, the gap "every mode comes from some `u`" is closed by a
proof (by hand) that Lean certifies. For every `p` with coefficients in `ker (ℓ² T − ν)^k` there is exactly one `u` with
coefficients in `ker (T − ν)^k` and `Φ u = D²u + κ a(u) = p`, where `a(0) = 0`. For every `p` there is exactly one `g`
with `g(0) = 0` and `ρ2(p, g) = 0`. So `u ↦ (Φ u, g(Φ u))` is a bijection of the `u` with `Ψ u = 0` onto the modes.

The sketch holds with three corrections.

* The condition on `ν` is not `ν ≠ 1`. The lowest coefficient of `Φ` at level `n` is `ξ_n²` with
  `ξ_n w = a₀ (∂_τ w − 2 n w)`, and `ξ_n` is a bijection of generalized eigenspaces in two stages: `ν ≠ ℓ^(2n)` and `ν ≠ ℓ^(2n+1)`. At `n = 0` the
  first is `ν ≠ 1`. The sign class of `κ` and `p` does not enter these; it enters the equivariance only (`ε² = 1`).
* `ρ1(u) = 0` must read `Ψ u = ρ1(Φ u, g(Φ u)) = 0`. With `a(0) = 0` the naive `g = D a + h κ D u` has
  `g(0) = h κ₀ f₀ ≠ 0`, so it is not the `g` with `g(0) = 0`.
* The `a(0) = 0` parametrization is not the `e = 0` theorem's (`D a = −σ κ f` at `s = 0`). The `u` is another `u`.
  No mode is lost.

## Commits

| Commit | What |
|---|---|
| 153842bc2 | `ModeShiftTri`: triangular solve on formal series |
| c2bc6af01, 6c9ecf7dd | `FBack`, `aMap`, `Φ`, equivariance, level structure |
| 6b95ec241, 34e1a4ca1 | `ξ_n` bijection of generalized eigenspaces; `Φ` bijection of the classes |
| 58350d16c | the `g` solve with `g(0) = 0` |
| bc0034a97 | the one to one statement, and the trivial smooth background |
| 4ee11d9c3 | `MustFail_leanshift_5.lean`, `Axioms`, renames of four theorems whose names clashed with older MUT keys |
| ba8366d52 | `check_leanshift.py surj` |

## Commands

| Command (from `lean/` unless noted) | Exit | Decisive line |
|---|---|---|
| `lake build DSS.ModeShiftSurj6 DSS.ModeShiftTri` | 0 | `Build completed successfully (2786 jobs).` |
| `lake env lean review/Axioms_leanshift.lean` | 0 | 261 theorems, only propext, Classical.choice, Quot.sound |
| `lake env lean review/MustFail_leanshift_5.lean` | 1 | 99 errors, as the header says |
| `analyze_mustfail.py` on file 5 | 0 | 89 wrong_ theorems, 99 errors, 0 without error, 0 suspicious |
| `covstatic.py` | 0 | 261 theorems, 261 printed, 261 breaks; the four lists empty |
| `check_leanshift.py surj` (venv python) | 0 | PASS (74 s) |
| `check_leanshift.py surj --mutate=xi` | 1 | FAIL: the inversion and `Φ` of the recovered `u` fail at levels 0–2 |
| `check_leanshift.py surj --mutate=nokappa` | 1 | FAIL: the same at levels 1, 2 |
| `check_leanshift.py surj --mutate=gauge` | 1 | FAIL: the inversion fails at levels 0–2 |
| `check_leanshift.py surj --mutate=kernel` | 1 | FAIL: the inversion fails at level 0 |
| `check_leanshift.py surj --mutate=equiv` | 1 | FAIL: `Φ(T u) = ℓ² T Φ(u)` fails at levels 0–2 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 393 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3262 links checked, 0 broken |
| `make_doc_index.py check` | 0 | pass |
| `check_csv_makers.py` | 0 | 949 tracked CSVs |
| `check_la_sites.py` (solver/proof) | 0 | 3215 sites, 0 left |

No `sorry`, no new axiom, no `native_decide`, no raised heartbeat limit in the new files. The permission check declined
no command.

## What the Lean files contain

```
ModeShiftTri.lean     sol, sol_eq, tri_unique, tri_order, tri_exists   (triangular solve on series)
ModeShiftSurj.lean    FBack, aMap, Phi, Phi_S, Phi_tri                 (a(0) = 0, equivariance, level n: xi_n^2)
ModeShiftSurj2.lean   ker_T, xi_T, xi_onto, ker_bij, stage1, stage2   (xi_n on generalized eigenspaces)
ModeShiftSurj3.lean   Delta_surj, Delta_inj, Phi_exists, Phi_unique    (Phi bijective on the classes)
ModeShiftSurj4.lean   g_exists, g_unique, Diag                         (g with g(0) = 0)
ModeShiftSurj5.lean   gOf, Psi, mode_of_u, u_of_mode                   (the one to one statement)
ModeShiftSurj6.lean   smoothFBack, smooth_u_of_mode                    (hypotheses exhibited, trivial background)
```

Hypotheses of `u_of_mode`: `hd` (`∂_τ` onto the functions), `Diag` (`1 + 2 e₁ (n + 1) ≠ 0`, true for `D > 2`), and the
`ν` conditions. All are named. `smoothFBack` (`φ = 0`, `e = 1/2`, `a = e^{−τ}`) satisfies them with `ν = −1`.

## What is not done

* Formal series only: no convergence of `Σ u_n s^n` or `Σ g_n s^n`, no regularity at the center.
* No background: the relations of `Bg` and `ℓ S a = a`, `S φ = ε φ` are hypotheses. The exhibit has `φ = 0`, so `a = 0`
  and `Φ = D²`: it shows the hypotheses are consistent, not that the theorem has content for `κ ≠ 0`.
* `g` gets no generalized-eigenspace class under the shift.
* The numerical check is at `e = 0` on the cos background of piece 3. No finite-`e` series is stored in an easy format.
  It shares the background code of `check_leanshift.py back`.
* `rows.md` is not entered in FORMAL.md, and no note was edited.

## Anything wrong in the notes

`A_all_modes_shift.md` §5 and the sketch: the three corrections above. The note's "ν ≠ 1" holds at level 0 only.

## Proposed findings row

```
Lean proves, for formal series in s at finite e, that Φ u = D²u + κ a(u) with a(0) = 0 is a bijection of the u in ker (T−ν)^k onto the p in ker (ℓ²T−ν)^k when ν ≠ ℓ^(2n), ℓ^(2n+1) for all n, that g with g(0) = 0 is unique given p, and so modes and solutions of Ψ(u) = 0 correspond one to one (proved in Lean; numerical evidence at e = 0; convergence, regularity and a background with κ ≠ 0 not shown)
```

## Proposed issue comment

Piece 5 of #1329 is on `wip/i1329-leansurj` (tip in the hc message). For formal series in `s`, every mode `(p, g)` with
`g(0) = 0` comes from exactly one `u` (with `a(0) = 0`) at finite `e`, so section 5's "Assumed" becomes "Proved, for
formal series in s". The condition on the multiplier is `ν ≠ ℓ^(2n)` and `ν ≠ ℓ^(2n+1)` for all `n`, not `ν ≠ 1`, and
`ρ1(u) = 0` reads `Ψ(u) = 0` with the exact `g`. Convergence, regularity at the center and a background with `κ ≠ 0`
are not shown. FORMAL.md rows 166–171 are in `rows.md`; the hand proof is `surj.md`.
