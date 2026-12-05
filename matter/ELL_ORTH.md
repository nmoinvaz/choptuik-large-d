# ℓ = 1 growth rate without the near-solution ladder (#1111 stage 2)

The code is `solver/matter/ell_orth.py`. Its docstring has the method, the commands, the planted cases and the
references. The raw output is in `I1111-mac-s2/` of the raw-data repository. Status: numerical evidence.

## Why no exact reformulation helps

The mode determinant reduces exactly to a matching at the last node, det M(λ) = det[−G, H]. Here G is the
centre-regular block map from the centre data to node 11, and H is the horizon block. So every formulation that is
exactly equivalent to det M has det M's roots. That includes Godunov–Conte orthonormalization of the whole
centre-regular subspace, compound matrices, and a Riccati map built from the same discrete blocks. Stage 1 found the
root scatter in the exact discrete operator, so none of these can remove it. A ladder-free root has to change what is
matched.

## What the ladder is (k_c 55, D 16)

All numbers here come from the float64 blocks of K35 and chord-all at λ = 2.236 to 2.256 (`ell_fastm.block_lin`;
#1111 progress comments).

- **The centre map G.** 57 regular singular directions, 10⁰ to 10^−0.9 of the largest: the centre lapse c₀ and the
  ψ datum q at harmonic k = 1. Then 54 decaying ones, 10^−2.6 to 10^−8.8: the ψ datum q at harmonics k ≥ 3. These
  numbers are the same for both states.
- **The matching matrix A = [−Q_G, Q_H].** With orthonormal bases of the two subspaces, A has 54 singular values
  from 10^−5.2 to 10^−12.9, then a gap to 10^−0.9.
  - 53 of them are the same at every λ (within 0.03 in log10 over 0.02) and for both states.
  - The 54th is λ₁'s own. It has slope about 6e-11 per unit λ, and it is the value that differs between the states
    (10^−12.65 against 10^−12.91 at λ 2.245, double-double block 12).
  - So det M, the signed product of all of them, takes its root from a matching value of order 1e-12. The 0.8 in
    ln|det M| between the states is that value.
- **The near-solutions.** The images of the 44 deepest decaying directions (q at harmonics 9 to 55, centre-map
  singular values ≤ 10^−6.2) lie within span[the other images, the horizon basis] to a residual ρ_max ≤ 10^−6.0.
  Adding the next pair (s = 10^−6.0) raises it to 7.9e-4. These are high-frequency ψ waves that are regular at the
  centre and, to 1e-6 and below, regular at the horizon too, at every λ: a near-continuum. Their residuals are what
  the strong-band state difference of #1101 changes.
- **At k_c 31, D 10.5** the decaying images are never within 1.3e-2 of the others' span: there are no near-solutions.

## The method

The centre-regular subspace is propagated outward by QR after every block (Godunov; Conte). The deepest whole
singular directions of G are dropped, as many as keep their images within span[kept images, horizon] to
ρ_max < floor (default 3e-5, inside the k_c 55 gap). The rows are projected onto span[−Q_d, Q_H] at a reference
λ_ref. The root of det(P^T [−Q_d(λ), Q_H(λ)]) is found by Brent's method.

The condition then reads: span[kept centre images] and the horizon-regular subspace have a direction in common. The
dropped near-solutions and their residual directions no longer enter.

Two variants were tried and rejected on the float64 grid, before any double-double root:
- Dropping combinations of decaying directions by their residual. A combination weighted by 1/s turns with λ at up
  to 7e3 per unit λ, and its root moved with λ_ref by 1e-2.
- Dropping by the centre map's singular value alone. This drops modes at k_c 31 that are not near-solutions and
  moves that root by 1.2e-7 at θ = 1e-6.

## Results

The bars are in the README of the raw folder `I1111-mac-s2/`, written before the results they judge. Their revision
at 16:31 UTC (the method change) came before any double-double k_c 55 root existed.

| check | result | bar | verdict |
|---|---|---|---|
| `selftest`: planted root r, eight near-solutions at ρ 1e-5 … 1e-14, two noisy states | P1 3.2e-13 from r; P2 3.2e-13 and 3.2e-13 from r; P3 det M scattered (one root out of the bracket, the other 4.8e-3 off) | P1 ≤ 1e-9, P2 ≤ 1e-8, P3 > 1e-5 | PASS |
| controls `keepall`, `cutplus`, `lref` | each exits 1 | must fail | fire |
| k_c 31, D 10.5, floor 3e-5: against `d18_secant.py run` (hybrid det M) | 2.873007316352323 against 2.87300731635342 (det-linear), 1.1e-12 apart; nothing dropped (ρ_max ≥ 1.3e-2) | ≤ 1e-8 | PASS |
| k_c 31 control: floor 0.2 drops all 31 decaying directions | no root left in (2.870, 2.876) | moves > 1e-8 | fires |
| k_c 55, D 16, floor 3e-5, λ_ref lo: K35 against chord-all | 2.2449455100 and 2.2449455094, 6.6e-10 apart | ≤ 1e-5 | PASS |
| k_c 55 control: det M (floor 0) | no root in (2.2436, 2.2469) for either state; #1101's hybrid roots 2.24897 and (2.2416, 2.2456) | > 1e-5 apart or none | fires |
| interpolation check (9 nodes, every block) | ≤ 4.5e-15 (k_c 55), ≤ 3.7e-15 (k_c 31) | ≤ 1e-12 | PASS |

At k_c 55 the near-solution gap is the same in both states: ρ_max is 1.09e-6 at the cut (44 deepest directions)
and 7.7e-4 with one more pair. Every floor from 1e-5 to 1e-4 gives the same cut and the same root. At the root the
over-determined matching's smallest singular value is 6.2e-12 to 6.6e-12, and the next singular value of P^T A is
6.6e-7.

## Systematic

- **λ_ref** (the fixed projection P): the roots at λ_ref = 2.2436, 2.2469 and 2.2450 span 1.5e-7 (K35) and 1.3e-7
  (chord-all). The largest deviation comes from 2.2450, 5.5e-5 from the root. A λ_ref within about 1e-4 of the
  root is worse with a cut outside the gap (the float64 grid tests), so λ_ref should be a bracket end.
- **The floor** inside the gap does not move the root, because it does not move the cut. A floor inside the
  near-solution band (1e-6 at k_c 55) drops an incomplete set, and the roots scatter by up to 1.8e-4 between the
  states. So the defined root needs the gap, and every root record carries ρ_max at the cut and one past it.
- **What this root is.** It is the root of the matching with the near-solutions removed. It is not det M's root,
  which is not determined by states converged to |F| ≈ 2e-10. Its RK convergence in κ is the next test (below).

## Open

- k_c 127, D 23 (R2 against chord035): prepared for a runner. The commands are in the #1111 progress comment of
  16:33 UTC; they are not run here.
- The κ order of #1101 (K70, K50, K35, K25) with this root (pending).
- The selection pair of #1105 is a separate source of root shifts: about 2.3 per unit Δ along the valley. This method
  does not touch it.

## Proposed text for matter/ELL.md §6 (not applied)

**A root without the near-solution ladder (#1111 stage 2, `ell_orth.py`, raw `I1111-mac-s2/`, numerical evidence).**
det M reduces exactly to the matching at the last node, so any exactly equivalent formulation keeps its root
scatter. At k_c 55, D 16 the ladder is a set of near-solutions. The images of the 44 deepest decaying directions of
the centre map, the ψ datum at harmonics 9 to 55, lie within span[the other centre images, the horizon basis] to
1.1e-6 or less at every λ, and the state difference of #1101 changes these residuals. λ₁'s own matching value is of
order 1e-12 beneath them. Dropping those directions and projecting the matching onto its span at a reference λ gives
λ₁ = 2.2449455100 for K35 and 2.2449455094 for chord-all, 6.6e-10 apart, against ≥ 3.4e-3 for det M. The cut sits
in a gap of the residuals, 1.1e-6 to 7.7e-4. At k_c 31, D 10.5 there are no near-solutions (residuals ≥ 1.3e-2),
and the root is det M's to 1.1e-12.
