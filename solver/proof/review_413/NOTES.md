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
