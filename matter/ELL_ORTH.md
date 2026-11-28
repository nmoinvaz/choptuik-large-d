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

(pending: the double-double k_c 55 runs)

## Systematic

(pending)

## Open

- k_c 127, D 23 (R2 against chord035): prepared for a runner. The commands are in the #1111 progress comment of
  16:33 UTC; they are not run here.
- The κ order of #1101 (K70, K50, K35, K25) with this root (pending).
- The selection pair of #1105 is a separate source of root shifts: about 2.3 per unit Δ along the valley. This method
  does not touch it.

## Proposed text for matter/ELL.md §6 (not applied)

(pending)
