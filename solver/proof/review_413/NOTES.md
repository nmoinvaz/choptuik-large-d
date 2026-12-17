# Review of #413: `inv_precond` (enclosure of G_slow^-1 in lemma 6a)

Commits under review: aa45e999, 828a242a, 888b055c on c14f7154 (branch `wip/i413-precond-inv`).
Reviewed at 888b055c, `solver/proof/lemma6_jump_M.py` lines 511-547 and the call site in `main()`.
python-flint 0.9.0, FLINT 3.6.0, mpmath 1.3.0, Python 3.14.7 (venv-314, arm64 macOS).

## Part 1. Verdicts from the code alone

Written 2026-12-17 05:13 UTC, before reading the #413 thread, its raw `I413-mac/` logs or any report on the change.

The argument the code relies on, for one matrix G' in the ball G:

    R      exact point matrix (G.mid().solve(I, "approx").mid(): every radius 0, checked)
    E'     = I - R G'  lies in E = I - R*G (ball product: the containment principle of FLINT's acb_mat_mul)
    |E'_ij| <= ub(|E_ij|)                    acb_abs encloses the modulus over the box; .upper() rounds up
    ||E'||_inf = max_i sum_j |E'_ij| <= delta   each row sum in ball arithmetic, then .upper(); max of exact points
    delta < 1  =>  R G' = I - E' invertible, so G' and R are invertible
    X' = (R G')^-1 satisfies X' = I + E' X'   (exact identity, not a truncated series)
    ||X'||_inf <= 1/(1 - delta), ||X' - I||_inf = ||E' X'||_inf <= delta/(1 - delta) <= eps
    each entry: |Re (X' - I)_ij|, |Im (X' - I)_ij| <= |(X' - I)_ij| <= ||X' - I||_inf <= eps, so X' in X_0
    X' in X_k  =>  X' = I + E' X' in I + E X_k = X_(k+1)     (containment of ball + and *)
    G'^-1 = X' R in X_k R                       (X' R G' = I; R is the same point matrix as in E)

1. **Sound.** ‖I − R·G′‖∞ < 1 holds for every G′ in the ball, not only for its midpoint: E is formed from the
   ball G (not from mid(G)), every modulus and every row sum is taken as an upper bound (`abs(..).upper()`, the sum
   in ball arithmetic, then `.upper()`), and the comparison `delta < 1` is between exact points. R is the `.mid()` of
   FLINT's approximate solve, so its radii are 0 (checked: `R[i,j].rad() == 0`), and it is not changed between E and
   the final product `X * R` (the `perturbR` mutation changes it on purpose). Its accuracy is not relied on.
   Robustness note (not a soundness defect on any input seen): the row-sum maximum is Python's `max` over arbs,
   which skips a NaN row that is not first (`max([arb(0.5), arb('nan')])` is 0.5). A NaN in E comes from a NaN in G
   (it fills a whole column of E, so every row is NaN and `delta < 1` fails) or in R (a NaN row of R). In the second
   case `delta` would understate ‖E‖ while the NaN row then spreads through X R and H, and `rho6a` is NaN, so the
   lemma still fails. A guard that every row sum is finite would make the claim of the docstring hold on every input.
2. **Sound.** The tail of the Neumann series is fully carried by X_0 = I ± eps (each real and imaginary part), with
   eps = ub(delta/(1 − delta)), an upper bound of ‖X′ − I‖∞, so of every entry's modulus. The steps
   X_(k+1) = I + E X_k are not a truncated series: they apply the exact identity X′ = I + E′X′ to an enclosure
   of X′, so no further remainder term is needed. Dropping eps (X_0 = I) would be unsound: X_3 = I + E + E² + E³
   would miss E′⁴X′. It goes unseen when R is accurate (E's radius, of order ‖R‖ rad G, is then far above
   delta⁴), so only an argument or a crude R shows it; the control below uses a crude R.
3. **Sound.** Gsi = X R has G_slow's shape, (2M+3) × (2M+3), like `acb_mat.inv`'s result, and nothing downstream
   reads its radius or assumes a form: `Hm = Gf * Gsi` is a ball product that contains G_fast′ G_slow′^-1 for every
   pair, and ρ₆ₐ takes `abs(Hm[r, j])` and upper bounds. The decorrelation of G_fast and G_slow (both from one ball
   G) only widens H. The fallback to `acb_mat.inv` when delta ≥ 1 is the old route. The overlap check of the two
   enclosures is a consistency test only: overlap does not prove either one right.
4. **Sound.** `inv_precond` runs at the caller's precision (POST_PREC = 320 in `main` and in `inv_selftest`), and
   precision affects only the width. There is no float on the proof path: `arb(float("inf"))` is only the returned
   delta of the singular branch, `float(delta)` only prints and writes the JSON, and the approximate inverse's
   floating point is the preconditioner choice. The selftest's ball entries are dyadic, so `arb(num)/den` is exact.
   Cosmetic: `precond_delta` = inf would be written as `Infinity` (not standard JSON).

## Part 2. Second implementation (`indep_inv.py`), written and run before reading #413 or `I413-mac/`

Exact rational arithmetic (Fraction, FLINT's fmpq_mat), from the stored B alone: G_slow is formed exactly from B's
stored decimals (p rows: D rows over 67/1000; c rows: C rows; columns S and C), A = Gc^-1 exactly, and a perturbation
bound gives a disc of radius r_ij around A_ij for every G' in the ball (derivation in the script's docstring). Extra
checks: the exact inverses of Gc and 8 random vertices, and 4n² adversarial vertices (for each entry, part and sign,
the vertex that pushes that part outward most to first order; exact column by fmpq_mat.solve), must lie in each
enclosure. Log: `indep_all.log` (`--adv --K=8`, 6 min for all six B).

| B (raw) | n | own G_slow inside the code's | inv_precond meets the disc in every entry | largest radius: inv_precond / disc | acb_mat.inv / disc | exact inverses inside inv_precond's | adversarial vertices reach (inv_precond) |
|---|---|---|---|---|---|---|---|
| `I1159-mm5/step5-MC/.../lemma6a_M3_cert_B.json` (M = 3) | 9 | yes | yes | 2.023e-2 / 2.996e-2 = 0.675 | 1.60 | 9 of 9 | 0.973 |
| `I103-macm3/B_M5_sub1e-18.json` | 13 | yes | yes | 1.097e-4 / 1.556e-4 = 0.705 | 26435 | 9 of 9 | 0.986 |
| `I103-macm3/B_M5_sub1e-20w.json` | 13 | yes | yes | 1.379e-5 / 1.948e-5 = 0.708 | 24011 | 9 of 9 | 0.986 |
| `I104-win2/B_M5_sub1e-18.json` | 13 | yes | yes | 1.180e-4 / 1.668e-4 = 0.707 | 22811 | 9 of 9 | 0.986 |
| `I381-mac/B_M5_sub1e-18_phat.json` | 13 | yes | yes | 1.163e-4 / 1.651e-4 = 0.705 | 21991 | 9 of 9 | 0.986 |
| `I1159-mm5/step5-MC/.../lemma6a_M5_cert_B.json` | 13 | yes | yes | 1.163e-4 / 1.651e-4 = 0.705 | 21991 | 9 of 9 | 0.986 |

No adversarial vertex falls outside inv_precond's enclosure (0 of 324 at M = 3, 0 of 676 per B at M = 5), and they
reach 97.3-98.6% of its radius: the enclosure is within a few percent of the true spread and still contains it. The
ratio near 0.71 is the disc against the box: the disc's bound uses |Delta| <= rr + ri, about sqrt(2) times a part.
`main()`'s own path gives the same largest radius on the M = 3 B (2.023e-2, rho_6a 0.03405, was 0.04121) and on the
I103 copy `I413-mac/B_M5_sub1e-18_I103_order24.json` (1.097e-4, rho_6a 0.07901, was 0.2310); on the stored M = 5
certificate B, rho_6a 0.07900 (was 0.2105).

Inputs. The I413-mac copies equal I103's and I104's B apart from `lohner_order` and `note` (jq). At 700da3ae
`backward()` used `int(os.environ.get("LOHNER_ORDER", "24"))`, `VI.Lohner`'s order argument, and neither I103's .cmd
files nor I104's run_i104.sh set LOHNER_ORDER; both runs took 615 steps, as the order-24 B of I381 and step5-MC. The
claim holds as far as the records go (the shells' environments are not recorded). The second implementation reads the
original files, which it does not need to label.

Two points of the brief that do not hold: G_slow is 9 x 9 at M = 3 (2M + 3; 7 x 7 would be M = 2), and the M = 3
certificate's B is not in `solver/proof/lemmas_M_runs/` (only its rho_6a JSON is); it is raw
`I1159-mm5/step5-MC/lemmas_M_runs/lemma6a_M3_cert_B.json`, the run that wrote the stored JSON. The `--json` output
holds only the method's name under `Gslow_inv`, not the matrix, so the enclosures were taken from `inv_precond` itself.

## Part 3. Control (`controls.log`)

Mutation `noeps`, in a copy of inv_precond (`mutant()`): X_0 = I, the eps term that carries the Neumann tail dropped.

| input | R | delta | outcome |
|---|---|---|---|
| planted 13 x 13 point matrix | FLINT's (320 bits) | 4.3e-92 | not caught (exit 3): the tail, about delta^4, is far below every radius |
| planted 13 x 13 point matrix | cut to 24 bits | 9.2e-4 | caught: the exact inverse is 7e-18 outside; the unchanged copy with the same R contains it |
| I103 sub-box 1e-20w | FLINT's | 6.3e-5 | not caught (exit 3) |
| I103 sub-box 1e-20w | cut to 6 bits | 0.121 | caught: Gc^-1 and all vertex inverses outside; the disc and the code's own overlap check do not see it; the unchanged copy passes |
| I103 sub-box 1e-20w | cut to 4 bits | 0.305 | caught by all three: exact inverses, the disc, and the code's overlap with acb_mat.inv |
| M = 3 certificate B | cut to 4 bits | 0.257 | not caught: G's radius (1.4e-2) hides the tail |

The tail is invisible whenever R is accurate, because E's radius (about |R| rad G) dwarfs delta^4. A crude R, which
the argument allows, makes it visible. A second mutation, `midG` (E from mid(G)), is caught by the exact inverses only:
the intersection tests and the overlap check pass, so overlap alone is a weak test.

    cd solver/proof
    python3 review_413/indep_inv.py --planted --mutate=noeps --rbits=24       # exit 0: caught
    python3 review_413/indep_inv.py --planted --mutate=none --rbits=24        # exit 0: the copy with that R passes
    python3 review_413/indep_inv.py --mutate=noeps --rbits=6 <raw>/I103-macm3/B_M5_sub1e-20w.json

## Part 4. Defects and suggestions

No soundness defect found in `inv_precond` or its use.

1. Suggestion (makes the eps step a tested control instead of an argument): let inv_selftest run a point case with a
   crude R, and add the `noeps` mutation. With R cut to 24 bits the planted point case catches it (Part 3).

```diff
-def inv_precond(G, mutate=None):
+def inv_precond(G, mutate=None, rbits=None):
@@
         R = G.mid().solve(eye, algorithm="approx").mid()
     except ZeroDivisionError:
         return None, arb(float("inf"))
+    if rbits is not None:       # a cruder R (selftest): any R is allowed, and a crude one makes the tail visible
+        def cut(x):
+            m, e = (int(v) for v in x.mid().man_exp())
+            s = max(0, abs(m).bit_length() - rbits)
+            return (arb((abs(m) >> s) * (1 if m >= 0 else -1)) * arb(2) ** (e + s)).mid()
+        R = acb_mat([[acb(cut(R[i, j].real), cut(R[i, j].imag)) for j in range(n)] for i in range(n)])
     E = eye - R * G
@@
-    X = acb_mat([[(1 if i == j else 0) + acb(arb(0, eps), arb(0, eps)) for j in range(n)] for i in range(n)])
+    X = eye if mutate == "noeps" else acb_mat([[(1 if i == j else 0) + acb(arb(0, eps), arb(0, eps))
+                                                for j in range(n)] for i in range(n)])
```
   and in inv_selftest a third case `("point A, R of 24 bits", ball_mat(A, None), [("A^-1", Ainv)])` run with
   `inv_precond(G, mutate, rbits=24)`, plus `jump_inv_noeps` in mutations_M.py. Tried on a patched copy in memory
   (the file was not changed), on inv_selftest's own planted A: R of 24 bits gives delta 3.3e-4; A^-1 lies inside the
   clean enclosure and outside the noeps one. With FLINT's R, inside both.

2. Hardening (no reachable failure found): the row-sum maximum is Python's `max` over arbs, which skips a NaN that is
   not first (`max([arb(0.5), arb('nan')])` is 0.5). Probed: a NaN entry of G makes FLINT's approximate solve raise
   (None, inf); an infinite radius gives delta NaN (refused); a NaN in one S row of B is refused by the decimal reader
   (man_exp), and in the arb-string format it spreads through T * B into G_slow, so the lemma fails (`--nan-row`). The
   same `max` picks the row of rho_6a in `main()` (old code). A guard keeps the docstring's claim on every input:

```diff
-    delta = max(sum((abs(E[i, j]).upper() for j in range(n)), arb(0)).upper() for i in range(n))
+    sums = [sum((abs(E[i, j]).upper() for j in range(n)), arb(0)).upper() for i in range(n)]
+    if not all(s.is_finite() for s in sums):      # max() over arbs would skip a NaN row
+        return None, arb(float("inf"))
+    delta = max(sums)
```

3. Consequence downstream (found in the author's report, then rerun here): on the M = 3 certificate's B the coords
   mutation gives rho_6a = 0.9279 < 1, exit 0, where `step5_inventory.py` `jump_M3_coords` expects exit 2 (1.058
   under acb_mat.inv), and proof/A_lemmas_M.md says it is caught on the certificate's box. The catch rested on
   acb_mat.inv's overestimate. Not a soundness defect of inv_precond; the control and the note need updating (Bscale
   still fires at M = 3, 1.849). Also the stored lemmas_M_runs/lemma6a_M{3,5}_cert.json (0.04121, 0.2105) are still
   valid bounds, but a rerun of step 5 now gives 0.03405 and 0.07900.

## Part 5. What this review shares with the code under review

- python-flint 0.9.0 and FLINT 3.6.0: the exact side uses only fmpq_mat (inverse, solve) and Python's Fraction and
  integers; no arb or acb arithmetic is on its path. The comparison reads the code's balls with `man_exp`.
- The stored B files, and the state order [D_mu, S_mu, C_nu] and the scaling of the p rows by 1/xi_a, read from
  lemma6_jump_M.py's docstring and `slow_fast`. G_slow is formed here independently; that it lies inside the code's
  G_slow checks `load_B` and `slow_fast` as well.
- The code's `load_B`, `slow_fast` and `inv_precond` are called only to produce the enclosure under test; `mutant()`
  is a copy of `inv_precond` (for the control only).
- The idea of exact vertex inverses is also in the author's inv_selftest (planted matrix); here it is applied to the
  real balls, with adversarial vertices.

## Order of the work

- 05:13-05:14 UTC: Part 1 written and committed (f998d949), from the code alone.
- 05:14-05:28 UTC: Parts 2 and 3 run and committed (9f61327c, 4331172f), before reading anything about #413.
- 05:28 UTC: read issue #413 (no comments) and raw `I413-mac/README.md`, `noeps.py`, `noeps.log`. After that: the
  M = 3 coords rerun (finding 3) and this comparison. The author's numbers agree with these to the digits printed
  (largest radii 1.0975e-4, 1.1634e-4, 1.1796e-4, 1.3788e-5, 2.0234e-2; rho_6a 0.0790075, 0.0790022, 0.0340536), and
  the author's noeps experiment, which widened G rather than coarsening R, found the tail invisible, as Part 3 does
  with FLINT's R.
