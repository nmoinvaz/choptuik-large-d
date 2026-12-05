# ℓ = 1 eigenvalues without det M: design (#1115)

Status: closed out on 2026-11-29 (numerical evidence); the design part was written before the prototype and before any run it judges. The diagnostics it cites are in
`I1115-mac/diag/` of the raw-data repository (`ladder.py`, `ladder.log`). The issue is #1115; the notes it builds on
are [ELL_ORTH.md](ELL_ORTH.md) (#1111 stage 2) and [ELL.md](ELL.md) §6.

## 1. Why M's small singular values do not depend on λ

The question of the issue: bad column scaling of the centre's high harmonics, which an equilibration fixes, or
near-dependent solutions, which need a reformulation. The data say near-dependent solutions.

The tests ran on the float64 block caches of #1111 stage 2 at k_c 55, D 16 (block 12 in double-double, rounded), with
k_c 31, D 10.5 beside them (`ladder.log`):

| test | result | reading |
|---|---|---|
| (1) the centre map G's decaying singular values for κ 0.7, 0.5, 0.35, 0.25 (2565 to 7173 RK4 steps) | equal to 0.01 in log10 | not RK dissipation |
| (2) the matching A = [−Q_G, Q_H] (orthonormal bases at node 11) at λ 2.2435, 2.2448, 2.2470 | its 11 values from 1e-8.8 to 1e-10.8 move by ≤ 0.01 in log10 with λ; K35 and chord-all agree to 0.01 | the ladder is fixed in λ and in the state |
| (2), κ dependence | the deepest value is 1e-9.6 at κ 0.7 and 1e-10.8 to 1e-11.1 at κ ≤ 0.5 | the bottom of the ladder moves with the RK step |
| (3) each centre column's image at node 11, alone | residual outside span(H) between 0.28 and 0.58 for all 111 columns; q harmonic 55's image is 1.2e-4 of the largest | no single harmonic is near-regular at the horizon |
| (4) G with its columns normalized | the decaying values rise by about 2 decades (bottom 1e-8.5 to 1e-6.4, k_c 55; 1e-7.0 to 1e-3.9, k_c 31) | column scale is a part of the decay; most of it is cancellation |

A is built from orthonormal bases, so no scaling of the centre data, the nodes or the horizon data enters it. Its
ladder is therefore a set of near-intersections of the centre-regular and horizon-regular subspaces at node 11:
combinations of high-harmonic ψ data whose images lie close to span[the other images, the horizon basis]. #1025 found
the same in M: normalizing the centre columns changed nothing.

## 2. Solve conditioning or eigenvalue conditioning

Two different failures can make an eigensolver on M(λ) miss λ₁.

- **Solve conditioning.** The exact M(λ) has a well-conditioned eigenvalue, but the computed M(λ)⁻¹V is wrong because M
  has small singular values that float64 does not resolve. Beyn's A₀ then fills with noise and its rank saturates.
  This is `planted_ill`: the floor is a direct summand (or a Schur complement of a well-conditioned chain) with no
  eigenvalue of its own and no coupling to the true one.
- **Eigenvalue conditioning.** The exact M(λ; z) has the eigenvalue, but the eigenvalue moves with the state z by more
  than the tolerance. No solve repairs this, because the exact answer itself moves.

The data at k_c 55 and 127 are of the second kind:

- Stage 1 of #1111 built M in double-double from each float64 state. ln|det M(2.238)| is −1591.07158 for K35 and
  −1591.88364 for chord-all, with the five LU variants within 3e-12, and the roots are ≥ 3.4e-3 apart. So the exact
  operators of the two states have different zeros.
- #1112 case (i) moved R0 (k_c 127, D 23) by one chord step on its own map: |dz| 8.07e-13, all in the strong band. det
  M's root moved by 5.3e-4, about 6.6e8 per unit |dz|.
- #1105 (k_c 55, D 16): the states' |F| ≈ 1.8e-10 lies in the weak selection pair, and blocks 0–9 carry 2e-14 in
  float64 and in double-double alike. So the strong band is pinned only at the float64 rounding of the residual, and
  a strong-band move of 1e-12 is within that.
- #1025: λ₁'s zero sits at the ladder's bottom. Its singular value passes down through the ladder and the member that
  goes to zero is a hybrid. The floor lift by size alone moved the root by a fixed +1.44e-2, the same at references
  0.1, 0.01 and 0.001 from the root, because it lifted that member.

So λ₁ of M(z) is ill-conditioned in z: it hybridizes with the ladder, and the couplings are set at the level of the
state's rounding. Beyn's method with an exact solve returns the zeros of det M(λ; z), which scatter between states as
det M's roots do.

**Consequence for the candidate fixes of the issue.** Each is exactly equivalent to M, so each keeps M's eigenvalues:

| fix | what it changes | why it cannot meet acceptance 3 |
|---|---|---|
| per-harmonic scaling of the centre data | the rounding of the solve | A is already scale-free and has the ladder; (4) lifts it 2 decades only |
| more shooting nodes | the rounding of the products | det M = det[−G, H] for any node set (ELL_ORTH.md) |
| an orthonormal (Riccati) transfer per block | the rounding of the subspace | this is `ell_orth.py`'s sweep; its floor-0 roots are det M's (#1111: 0.11782, 0.12759) |
| a matched inward/outward split (#1083) | where the matching is formed | det of the matching at another node is det M times a nonzero analytic factor; #1083 fixed a cancellation in forming det at low D |

They remain useful for the solve inside the eigensolver, where they decide whether Beyn's A₀ is noise.

What can change λ₁ is a change of the state or of the operator:

- **(S) a refined state.** The cause is the state's strong-band indeterminacy. A double-double residual
  (`i1101_weakdir.py ddres` exists) and chord steps on the stored SVD's strong band would pin the strong coordinates
  below 1e-15. With the measured 6.6e8 per unit |dz| that would bound the scatter by about 1e-6. This changes no
  operator: λ₁ stays the discrete eigenvalue of M.
- **(R) a reduced operator.** Remove the near-solutions from the matching. The tail drop of #1111 does this by the gap
  in the residuals ρ, which exists at k_c 55 and not at k_c 127. A lift of the floor (below) does it by λ-independence
  instead, which has not been tested at k_c 127. A reduced root is the root with the hybridization removed. It equals
  M's eigenvalue only if the couplings are negligible in the exact problem, so it is *conditional* on that.

## 3. The prototype (`solver/matter/ell_eig.py`)

A nonlinear eigensolver for an analytic T(λ) on a disc, generic over a solve of T(z)X = V:

1. **Beyn's contour integral** (Beyn 2012): the moments A_k = (2πi)⁻¹ ∮ λ^k T(λ)⁻¹V dλ by the trapezoid rule on N
   points (conjugate symmetry halves them for a real T), rank by the singular values of A₀ above a relative and an
   absolute bar, the eigenvalues from the reduced pencil, and the N/2 rule as an error estimate.
2. **Polish** of each one by residual inverse iteration (Neumaier 1985) and by Newton's method on the bordered system
   [T(λ), T′(λ)x; uᴴ, 0] (Ruhe 1973's successive linear problems are the fallback already in `ell_eigs.py`).
3. **The fix for the solve: a lift selected by λ-independence.** At two real references λ_a, λ_b on the disc's
   diameter, the singular triplets of T with σ < τ σ_max at both. A triplet is lifted only if its σ agrees between the
   references within δ_σ in log10 and its left and right vectors span the same subspaces there (largest principal angle
   below θ). The lift is W = σ_max U_f V_fᴴ, fixed, so T + W stays analytic. A floor that is λ-independent and
   decoupled keeps every eigenvalue under the lift (det(T + W) = det T times a nonzero factor), while the solve becomes
   well-conditioned. λ₁'s hybrid member, which moves with λ, is not lifted. This differs from `ell_eigs.floor_lift`
   (size alone), which lifted that member at k_c 55, D 17.

Real-data operator (changed before any real-data run): the matching at node 11 as an analytic family,
T(λ) = [−G(λ)T_r⁻¹, H(λ)R_r⁻¹], with G = Φ₁₁⋯Φ₁C₀ formed by the sweep (G = Q R₁₁⋯R₀ exactly) and T_r, R_r the
triangular factors at the disc's centre. At the centre T equals the orthonormal A of §1, and det T is det M times a
constant, so T has M's eigenvalues. M itself was the first choice; in M λ₁'s member lies near float64 rounding from
D 16.5 on (#1025), so a float64 solve cannot resolve it there, while in A it sits at 1e-12 to 1e-13. Each of the 13
blocks is a barycentric Chebyshev interpolant in λ of the cached real blocks (every block is an entire function of λ;
`ell_orth.ChebAll`'s nodes), checked at the disc's top point against the interpolant on the inner m − 2 nodes. T′ is
a four-point difference.

**What the planted tests showed the lifts mean** (P3, first runs; the bars were revised as recorded under P3):

| lift | decoupled floor (P2) | floor coupled to the eigenvalue (P3a, rel 1e-10) |
|---|---|---|
| none | fails once the floor is below rounding | the exact eigenvalue (1.9e-11 off) |
| by size (`floor_lift`'s rule) | passes | T₀'s decoupled eigenvalue (1.7e-12 off T₀'s, 2.1e-5 off the exact one) |
| by λ-independence | passes | neither: it kept 2 of 8 members and gave a value 2.6e-5 off the exact one |

So under coupling every lift is an operator change. Only the full decoupling (every coupled member lifted) has a
clean meaning, the decoupled eigenvalue, which is *conditional*. The λ-independent lift is a full decoupling exactly
when it excludes one candidate per eigenvalue (that eigenvalue's own member) and lifts the rest. On real data each
run reports the excluded count, and a value with more excluded members than eigenvalues inside is reported as
ambiguous, not as a root.

## 4. Pass criteria (fixed here, before any data)

Planted (the same code path as the real data):

- **P1** `planted` (`ell_eigs.py`'s quadratic family, n 40): every true eigenvalue inside found within 1e-10 after the
  polish, none extra. Control `--mutate=beyn` (λ weight dropped from A₁) must fail.
- **P2** `planted_ill` at rel 1e-2, 1e-13, 1e-17, decoupled and coupled, the cases and bar of `ell_eigs.py` (polished
  eigenvalues inside, merged within 1e-8, equal to the true ones inside within 1e-8): all 12 pass with the
  λ-independent lift, and at least one of the 1e-13 or 1e-17 cases fails without it (`--mutate=nolift`).
- **P3** `planted_hyb` (new): planted_ill's decoupled operator with the floor coupled to T₀ at strength η, chosen
  so that the Schur shift (η²/ε)|C||D| is 1e-4 of |T₀|. The exact eigenvalue near T₀'s then comes from the Schur
  complement T₀ − η² C (εE)⁻¹ D of the planted factors, which is well-conditioned. As first written (rel 1e-13): pass
  if that exact eigenvalue differs from T₀'s by more than 1e-6 and the lifted eigenvalue is T₀'s within 1e-8. Its
  first run failed: the λ-independent lift kept one member and returned no converged eigenvalue. That showed the bar
  had the two lifts' roles reversed. Revised once (rel 1e-10, so that the floor is resolved): the λ-independent lift
  must return the exact eigenvalue within 1e-8. That failed too (2.6e-5), which is the finding of the table in §3:
  a partial lift moves a coupled eigenvalue. P3a is recorded as failed and is not tuned further. This states what the lift
  computes when the floor is hybridized. In a second case T₀'s eigenvalue is made weak, as λ₁'s is in M: T₀ is
  multiplied on the left by a constant matrix that scales its left eigen-direction by 1e-6, which keeps every
  eigenvalue, so that its singular value (about 1.7e-8 of σ_max at the references) lies inside the lift's candidate
  range. (First written as 1e-11. Corrected before any run: the random orthogonal mixing rounds every entry at
  u|T₀|, so a direction scaled by δ is known only to u/δ, and at 1e-11 the eigenvalue itself would move by about 3e-5.
  The bar would then test rounding, not the lift.) Pass: the λ-independent lift
  keeps it (lifted eigenvalue T₀'s within 1e-8). Control `--mutate=sizelift` (selection by size alone, as
  `floor_lift`) must lift that direction and miss T₀'s eigenvalue by more than 1e-6.

Real data:

- **R1** k_c 55, D 16, K35 and chord-all on their cached blocks (9 Chebyshev nodes on [2.2435, 2.2470]):
  - the interpolant at the disc's points differs from a 7-node interpolant by ≤ 1e-12 of max |block|, else refused;
  - Beyn with the λ-independent lift, disc |λ − 2.24525| = 1.5e-3: the eigenvalues inside, their count and their
    N/2-rule differences;
  - pass if one real eigenvalue inside is within 1e-8 of the tail-drop root of its state (K35 2.2449455100, chord-all
    2.2449455094, λ_ref lo) and the two states' values are within 1e-8 of each other. This is the issue's
    "reproduce k_c 55's λ₁ to 1e-8". If the lifted value differs from the tail drop by more than 1e-8 but agrees
    between the states, it is reported as a second reduction, with the difference: the tail drop's own λ_ref spread
    is 1.5e-7, and the two need not coincide.
  - control: the same run without the lift. Its eigenvalues inside are reported; none is expected within 1e-5 of the
    tail-drop root (det M has no root in (2.2436, 2.2469) for either state, ELL_ORTH.md).
- **R2** k_c 127, D 23 on R0, R1, R2 and chord035 (chord035 and R2 share the 8351-step map):
  - the count and places of the eigenvalues in the disc 0.04–0.13 (centre 0.085, radius 0.05), with and without the
    lift;
  - the lift's selection reported per state (how many triplets pass each criterion, and the gap between lifted and
    kept in log10 σ and in λ-variation); a selection without a factor-10 gap in λ-variation is reported as no clean
    floor, as the tail drop's ρ was;
  - pass (the issue's acceptance 3) if R2 and chord035 have an eigenvalue within 1e-6 of each other. R0 and R1 lie on
    other step maps, so their κ difference enters. First written: "their agreement is reported against the κ spread
    of k_c 55 (2.1e-5 between κ 0.7 and 0.35), not held to 1e-6". Amended before any R0 or R1 data, on #1112's laptop
    cases (t5, 22:18 UTC): R2 re-solved onto R0's κ 0.7 map has det M's root at 0.04529076, against 0.11782 on its
    own map. The map change (with a 2.1e-9 strong-band move of the state) moves the root by 0.07, so no comparison
    across maps is a criterion here.
  - otherwise the stated reason, from the data of §2: the eigenvalue's sensitivity to the state times the state's
    strong-band indeterminacy.
- **R3** the refined-state test (S), `solver/matter/ell_eig_refine.py` (t5's go, 2026-11-28). R2 and chord035 (both on
  R2's 8351-step map) are each refined by chord steps on R0's stored SVD (#1110's `svd_r0`, strong band
  s/s_max ≥ 1e-5, weak and null coordinates kept) with the double-double residual (ell_ddm's blocks, values only, as
  `i1101_weakdir.py ddres`), until the strong part of F_dd stops falling by 2× per step (at most 6 steps). What R3
  adds is the double-double residual: #1112's cases (i)–(v) are chord re-solves with the float64 residual, and they
  are not repeated. At k_c 55 the float64 residual's strong part is off by 3.2e-13 from the double-double one, mostly
  in block 12 (#1105, `I1101-mac-weakdir/A/ddres_u40.log`).
  - Pass if the two refined states' det M roots (`i1101_weakdir.py root`, Rust block 12, tol 1e-6) agree to 1e-5,
    and each refined root moves by less than 1e-5 under one more refinement step (idempotence).
  - Control: the same states' float64 fixed points must be ≥ 1e-3 apart. They exist and are not rerun: R2 0.117824909
    and chord035 0.12759126742940735 (#1110, 9.8e-3 apart). #1112 (iv) is not a float64 re-solve: its chord steps
    raised |F| (3.124e-10, 3.586e-10, 4.446e-10), so its driver kept the first iterate, R2 itself (|dz| 0;
    #1112 comment 7246677794, raw `I1112-win` 63defd150; corrected on t5's word). Its root, 0.11780681, −1.8e-5
    from R2's 0.117824909, therefore measures the root determination on one unchanged state: the same order as R3's
    bar of 1e-5. R3 is judged on its bar as written, with the robust brackets reported beside it.
  - For scale beside #1112 (i)'s 6.6e8 per unit |dz|: (iii)'s state differs from R2's by 2.1e-9, all in the strong
    band, and its root moved by 0.07 (with R0's map in place of R2's), about 3.3e7 per unit |dz| (t5).
  - Also recorded: the refined states' distance from the unrefined ones by band (`coords`), and |F_dd| by band at
    every step.
  - If (S) passes, λ₁ of M is fixed for the discrete system at that map, and R2's eigensolver run (R2) is repeated on
    the refined states. If it fails with the strong part of F_dd at its floor, the scatter is not the strong band's
    float64 residual.

- **R4, the state-clean κ series at k_c 127, D 23** (t5's go, 2026-11-28; runs only if R3 passes by its criteria above,
  and otherwise stops with a report). Written before any of its roots.
  - States: R0 (κ 0.7, 4179 steps; 90d3e655, record d1a3a641), R1 (κ 0.5, 5847; 0124dbd2, 944a8179), R2 (κ 0.35,
    8351; R3's refined it 1) and K25 (κ 0.25, 11687; #1101's mm5 re-solve, a6360ccc, 19848ea0, named "R3" there).
  - Each of R0, R1 and K25 is refined as R3 did: `ell_eig_refine.py refine` on `svd_r0`, the same stop rule. Its
    det M root comes from `i1101_weakdir.py root` (Rust block 12, tol 1e-6) at the refined state, in a bracket
    around its unrefined root: R0 (0.02, 0.08), R1 (0.06, 0.14), K25 (0.10, 0.22) (K25 had no sign change in
    [0.105, 0.155], #1101). A bracket without a sign change is widened once to (0.02, 0.25); if it still has none,
    that point is missing and the series is reported without it.
  - Per-point error: the larger of R3's two measured values (the refined R2 − chord035 difference and the larger
    idempotence move). Assumed the same at every κ; that assumption is named in the result.
  - Pass (a regular κ series): the four roots monotone in κ; the two three-point orders p(0.7, 0.5, 0.35) and
    p(0.5, 0.35, 0.25) each in [1, 8], and within 0.5 of each other (k_c 55: 3.69 and 3.63). Then r₀ and p by the
    least-squares fit r₀ + A κ^p (`i1101_weakdir.py order`), with the two triples' extrapolations as a spread over
    fit choices, not an error bar.
  - Otherwise: "not a regular κ series at these states' resolution", with the roots.
  - Beside it, not a bar: the unrefined roots (0.0455917, 0.09500769, 0.117824909, K25 none in [0.105, 0.155]).
  - Where it runs (t5, 2026-11-28 22:45 UTC): the refinements on macm3 (one thread, while R3's roots run), and the
    three roots on the laptop (surface-laptop-4, its worktree at 0ee1d95d, whose root code is blob for blob this
    branch's), started before R3's verdict. They are used only if R3 passes by its bar as written; otherwise they
    are reported as unused. A root on the laptop and one on macm3 can differ by the root determination's own
    1.8e-5 (#1112 (iv)), which is far below the κ steps (about 0.02 to 0.05) and is added to the per-point error.

- **R5, the clean separation** (t5's go, 2026-11-29 02:50 UTC; written before its data). R2 and chord035 are
  refined again, each on its own SVD, starting from R3's refined states (it 1). The Jacobian is the complex-step
  `DSSEll.jacobian` at that state on its own map, as `svd_r0`; the stop rule is R3's. Then the det M root of each
  (Rust block 12, tol 1e-6, bracket (0.07, 0.10)), the two in parallel.
  - Power: the strong-band difference of the two re-refined states (`bands` on R0's SVD) must be at most 1e-14,
    else R5 has no power and is reported as such.
  - Reading: at the measured amplification of about 2.7e10 per unit |dz| and a strong difference near 1e-15, the
    strong band alone predicts agreement within about 1e-4.
    - Roots within 1e-4: the leftover strong-band difference carried R3's gap.
    - Roots more than 1e-3 apart: the weak and null coordinates are implicated (they are then the only difference
      that is large enough).
    - In between: inconclusive.

**R5's power check (2026-11-29 03:45 UTC, before its roots): fails as written.** Each state on its own SVD reaches a
strong part of F_dd of 5.0e-16 (R2) and 7.1e-16 (chord035). Their strong-band difference is 3.692e-13 in R0's SVD
basis and 1.857e-13 in each state's own, with weak 9.877e-7 and null 2.295e-7. Both states satisfy the strong equations
to their floors, yet their strong coordinates differ by 1.9e-13. That is the second-order shift that the weak-band
difference induces (|F″| |Δw|² of order 1e-12 over the strong singular values). The bar of 1e-14 could not be met
while the free coordinates are held apart. So by its rule R5 has no power. Its roots are reported as the total
effect on λ₁ of M of the free coordinates and the strong shift they induce, with floor noise removed, and not as a
separation of the bands.

Every value the λ-independent lift gives on real data (R1, R2) is labeled *conditional on the reduced operator* here
and in the posts: it is M's eigenvalue only if the couplings between λ₁ and the lifted floor are negligible in the
exact problem.

## 5. multisolver `eig`

A module `eig` in `~/Source/multisolver` on a branch, generic over a trait that solves T(z)X = V at complex z:

- `trait Pencil { fn n(&self) -> usize; fn solve(&self, z: C64, v: &[C64], p: usize) -> Result<Vec<C64>, String>;
  fn apply(&self, z: C64, x: &[C64]) -> Result<Vec<C64>, String>; fn deriv(&self, z: C64, x: &[C64]) -> ... }`
  (solve for Beyn and the residual inverse iteration, apply and deriv for the residual and the bordered Newton);
- `beyn(&P, centre, radius, n_points, probes, opts) -> BeynReport` (eigenvalues, the singular values of A₀, the rank,
  the N/2-rule estimate);
- `rii` (residual inverse iteration) and `bordered_newton` for one eigenpair;
- planted tests: a quadratic family against its companion linearization; a planted floor that is decoupled (as P2);
  each with a control that must fail (the λ weight dropped from A₁; the rank bar set to 0; the polish without the
  derivative). Complex arithmetic in f64, as `winding` does; the precision traits are not needed for this step.

A pull request, not merged by this task, and no release.

## 6. multishoot

Step 4 of the issue applies only if step 2 shows the fix belongs in the engine. By §2 the fix for acceptance 3 is not
in the solve, so step 4 is not taken unless R2 or R3 says otherwise.

## References

W.-J. Beyn, An integral method for solving nonlinear eigenvalue problems, Linear Algebra Appl. 436 (2012) 3839;
A. Neumaier, Residual inverse iteration for the nonlinear eigenvalue problem, SIAM J. Numer. Anal. 22 (1985) 914;
A. Ruhe, Algorithms for the nonlinear eigenvalue problem, SIAM J. Numer. Anal. 10 (1973) 674 (as cited in
`ell_eigs.py`).

## Results (in progress)

Raw output: `I1115-mac/` (diagnostics, the refinement pilot, R1) and `I1115-macm3/` (R2, R3). Status: numerical
evidence.

**Planted tests** (`ell_eig.py`, the Mac):

| test | result | verdict |
|---|---|---|
| P1 `planted`, 6 eigenvalues inside | 6 found within 1e-10, none extra; `--mutate=beyn` and `nopolish` exit 1 | PASS |
| P2 `planted_ill`, λ-independent lift | 12 of 12 cases; `--mutate=nolift` exits 1 | PASS |
| P3a `planted_hyb`, coupled floor | λ-independent lift 2.6e-5 from the exact eigenvalue (bar 1e-8) | FAIL (the finding of §3) |
| P3b `planted_hyb`, weak eigenvalue | λ-independent lift 2.7e-11 from T₀'s; `--mutate=sizelift` loses it | PASS |

**R1, k_c 55, D 16** (node-11 family, disc |λ − 2.24525| = 1.5e-3, N 32, p 12; interpolation check 1.8e-13):

| state, lift | eigenvalues inside, converged |
|---|---|
| K35, λ-independent (36 of 54 lifted, 18 excluded) | 2.2453056, 2.2454041, 2.2455219, 2.2457338, 2.2462532 |
| chord-all, λ-independent (36 of 54) | the same five, 2e-10 to 6e-9 from K35's |
| K35, size (54 of 54; rank saturated at 12) | 12 values from 2.245272 to 2.246569 |
| K35, none | rank 7, no polish converged (residual 4e-6) |

R1 fails its bar: no eigenvalue is within 1e-8 of the tail-drop root 2.2449455100. The lifted values are
*conditional on the reduced operator* and, by §3's rule (18 excluded members), ambiguous. In the node-11 form the
deep columns turn with λ (ELL_ORTH.md: up to 7e3 per unit λ), so a lift fixed at one point does not stay aligned
with the floor across the disc and makes eigenvalues of its own. They agree between the two states because the
ladder does.

**Exploratory, after R1 failed: Beyn on M itself at k_c 55** (`--op=M`, the same disc, the size lift below 1e-14
σ_max as `ell_eigs.floor_lift`; *conditional on the reduced operator*; raw `I1115-mac/r1m/`):

| state | lift | converged eigenvalue in the disc | residual | from its tail-drop root |
|---|---|---|---|---|
| K35 | size, 36 of 36 | 2.2449481299 | 1.9e-15 | +2.6e-6 |
| chord-all | size, 36 of 36 | 2.2449462412 | 3.0e-15 | +7.3e-7 |
| K35 | none | none (rank saturated, 12 of 12) | | |

- The size lift in M cuts the state scatter from det M's ≥ 3.4e-3 to 1.9e-6, and it makes no artifact cluster,
  unlike the node-11 form. It is a decoupling reduction close to the tail drop's (0.7e-6 to 2.6e-6 above it), but
  not the same one: its two states differ by 1.9e-6, where the tail drop's differ by 6.6e-10.
- One more value in K35's disc (Beyn 2.2449895) did not converge under residual inverse iteration (60 steps,
  residual 5e-10) and is not counted.

**R2, k_c 127, D 23** (macm3; node-11 family of R2 from #1111 stage 2's caches, 9 nodes on [0.094, 0.151], disc
|λ − 0.1225| = 0.025 inside them, not the note's 0.035–0.135, which would need new block sets; interpolation check
2.9e-13). The unlifted run found 573 of the 638 singular values below 1e-4 σ_max, and A₀'s rank saturated at 16 of
16 probes (5.7e13 down to 5.0e5, no gap). It was stopped at 22:41 UTC while polishing, to give its thread and memory
to R4's refinements. The lifted runs did not start. Reading: at k_c 127 the near-null set of the node-11 family is a
continuum, so no lift selection can be clean (R1's artifact cluster at k_c 55 came from 54 candidates). R2 gives no
eigenvalue count; acceptance 3 is answered by R3.

**Run notes (2026-11-28, 23:10 UTC).**
- R3's first driver capped each root at 9000 s, my error. One evaluation takes 1083 to 1222 s on one macm3 thread,
  and after three each root's bracket was still (0.03, 0.1699995). A second driver (`r3b.sh`) reruns a root the cap
  cuts off from its last robust bracket, with a 6 h cap. It then runs the extra-step roots in a ±0.003 bracket
  around the refined root, widened once to (0.03, 0.17) on refusal. The bars are unchanged.
- The laptop refused R4's r1ref and k25ref (exit 3, no evaluation): its float64 rebuild of their saved systems gives
  |F| 3.3055e-10 against 3.1317e-10 (+5.5%) and 3.4427e-10 against 3.1141e-10 (+10.6%), against the tool's 1e-2
  bar. r0ref rebuilt there within 0.1% (3.1962e-10 against 3.1992e-10) and runs. The float64 residual of these
  refined states thus moves by 5 to 10% between platforms, while their double-double strong part is 4e-13 to 8e-13.
  The float64 residual's platform rounding is of order 1e-11 here, far above the strong-band level that R3 resolves.
  The two refused roots run on macm3 (`r4b.sh`).

**R3, k_c 127, D 23: FAIL** (macm3, 2026-11-29; raw `I1115-macm3/r3/`). The double-double refinement removed the
strong-band difference between R2 and chord035 (6.644e-11 to 2.836e-13). Their refined roots are still far apart:

| state | det M root, unrefined | refined (it 1): robust bracket | det-linear root | status |
|---|---|---|---|---|
| chord035 | 0.12759127 | [0.08223922, 0.08258156] | 0.08228421 | nonrobust (4 evaluations of the restart) |
| R2 | 0.11782491 | [0.08786222, 0.08872175] | 0.08866400 | nonrobust (7 evaluations of the restart) |

- The two robust brackets are disjoint. The det-linear roots differ by 6.380e-3, against the bar of 1e-5 (and
  9.766e-3 unrefined).
- What the data do and do not separate (corrected the same night; the first version said that the strong band does
  not carry the scatter, which they do not show). After refinement the states differ in three bands: strong
  2.836e-13, weak 9.865e-7, null 2.346e-7. The weak and null coordinates are J's selection pair and its
  125-direction null ladder, where F = 0 does not fix the state. The refinement's own amplification (next item) is
  up to 2.7e10 per unit |dz| in the strong band, so the 2.8e-13 left there can give about 7.6e-3 by itself, more than
  the ≥ 5.3e-3 observed. The leftover strong difference and the weak and null coordinates are therefore not
  separated by R3.
- Either way λ₁ of M at k_c 127 is not fixed by these states: a strong-band difference at the refinement's floor
  (the chord on R0's SVD stalls at a strong part of F_dd of 4e-13 to 9e-13) is enough to move it by 1e-3 to 1e-2.
  Separating the two needs each state refined on its own SVD, which reached 7.9e-16 for R0, and then a root.
- The refinement itself moved the roots: chord035 by −0.0453 for a strong-band move of 1.692e-12 (about 2.7e10
  per unit |dz|), R2 by about −0.03 for 6.637e-11.
- Near chord035's root det M dips by about 3 in ln|det| within 4.5e-5 of 0.08228, where the sign is within the
  noise test's spread (dln 0.13). The root determination resolves it to a few 1e-5 there.

**R4: stopped by its rule** (R3 failed). For the record, refined R1 (κ 0.5): robust bracket [0.09220336, 0.09252409],
det-linear 0.09252066 (nonrobust), against 0.09500769 unrefined (−2.49e-3). The K25 root (macm3) was stopped after
one evaluation; r0ref (laptop) is stopped by t5.

**R3 complete, and R5's roots as they stand** (2026-11-29; raw `I1115-macm3/` 77acc4da5).

| root | robust bracket | det-linear root |
|---|---|---|
| R3, R2 refined (it 1) | [0.08786222, 0.08872175] | 0.08866400 |
| R3, R2 one more step (it 2) | [0.08880039, 0.08899266] | 0.08897334 (+3.09e-4) |
| R3, chord035 refined (it 1) | [0.08223922, 0.08258156] | 0.08228421 |
| R3, chord035 one more step (it 2) | (0.04749994, 0.06499988), stopped on t5's word | at least −0.017 |
| R5, R2 on its own SVD | (0.08479815, 0.09660678), 4 evaluations | |
| R5, chord035 on its own SVD | (0.07689951, 0.08379901), 4 evaluations | |

- R3 fails both parts: agreement (6.380e-3 against 1e-5) and idempotence (R2 +3.09e-4, chord035 at least −0.017).
- R5's two floor-clean states have disjoint brackets, so their roots are at least 9.99e-4 apart.
- macm3 became unreachable between 06:20 and 06:50 UTC, while R5's roots ran. The close-out stands on the brackets
  above (t5, 2026-11-29). If the roots finished, their values are added as a postscript.

## Summary (numerical evidence)

| acceptance item of #1115 | result |
|---|---|
| `planted_ill` passes at 1e-13 and 1e-17 with the fix, fails without | PASS: the λ-independent lift, 12 of 12; `--mutate=nolift` exits 1 (`ell_eigs.floor_lift` passes too) |
| k_c 55's λ₁ reproduced to 1e-8 | FAIL (R1). Exploratory and conditional: the size lift on M gives values 0.7e-6 to 2.6e-6 above the tail drop |
| k_c 127: eigenvalues agreeing to 1e-6 across states, or a stated reason | no agreement; the reason below |
| multisolver's planted tests pass and their controls fail | PASS: `eig` merged as multisolver 1607f10 (#31), with no release |

**The reason at k_c 127.** λ₁ of M moves with state coordinates far below what F = 0 fixes in float64, and the
discrete problem leaves some coordinates free:

| measurement | state change | root change | per unit \|dz\| |
|---|---|---|---|
| #1112 (i), float64 chord on its own map (R0) | 8.1e-13 strong | 5.3e-4 | 6.6e8 |
| R3, chord035 refined (double-double residual) | 1.692e-12 strong | −0.0453 | 2.7e10 |
| R3, R2 one more step | 4.068e-13 strong | +3.09e-4 | 7.6e8 |
| R3, chord035 one more step | 1.906e-13 strong | at least −0.017 | at least 9e10 |
| #1112 (iii), R2 onto R0's map | 2.1e-9 strong (and the map) | 0.07 | 3.3e7 |

- The double-double residual pins a state's strong band only as well as the Jacobian of the chord: 2e-13 to 4e-13
  on R0's SVD, and to a strong residual of 5e-16 to 7e-16 on the state's own (R5).
- Two such floor-clean states, R2 and chord035 on one map, still differ by 9.9e-7 in J's weak directions (the
  selection pair) and 2.3e-7 in its null ladder, and by the 1.9e-13 strong shift those induce. Their roots differ by
  at least 9.99e-4 (R5).
- The float64 residual of these states also moves by 5% to 10% between platforms (the laptop's rebuild), against a
  strong part of 5e-16 to 9e-13 in double-double.
- So no eigensolver or solve conditioning can fix λ₁ of M at k_c 127. The eigenvalue is set by coordinates that the
  state does not determine to the needed level.

**What this does not show.** Whether the continuum λ₁ is well-conditioned. A formulation whose λ₁ does not depend on
the free coordinates would decide it; #1116's global collocation is the independent check.

**Run notes, continued.** From about 05:00 UTC the root evaluations on macm3 slowed from about 1000 s to more than
2200 s, with three roots at once. First read as thermal, but macOS recorded no thermal or performance warning
(`pmset -g therm`). The cause is memory: by 06:18 UTC the three roots held about 4.7 GB RSS each (about 14 GB),
with 1.4 GB free, 1.1 GB of swap in use and 7.0 million swapouts. Earlier I put the roots at about 1 GB each; that
was sampled between their peaks.

## Proposed text for matter/ELL.md §6 (not applied)

**λ₁ at k_c 127 is not fixed by the converged states (#1115, `ELL_EIG.md`, raw `I1115-mac/`, `I1115-macm3/`;
numerical evidence).**
- Every formulation that is exactly equivalent to the mode matrix M keeps M's eigenvalues. That covers per-harmonic
  scaling, more shooting nodes, an orthonormal transfer and a matched split, and any eigensolver on M with any solve.
- At k_c 127, D 23, M's root moves with the state by 6.6e8 to 9e10 per unit |dz| in the strong band of the state's
  Jacobian. That is below the float64 residual's resolution: chord steps leave the strong coordinates uncertain by
  about 1e-12 there.
- A double-double residual, with chord steps on each state's own SVD, pins them to a strong residual of 5e-16 to 7e-16.
- Two such states on one step map (R2 and chord035) still differ along the Jacobian's free directions, the selection
  pair (9.9e-7) and the null ladder (2.3e-7), and their roots differ by at least 9.99e-4 (unrefined: 9.8e-3).
- The root of M at k_c 127 is therefore set by coordinates the discrete solution leaves free, and no solver repairs
  that. #1116's global collocation is the independent check of whether the growth rate itself is well-conditioned.
