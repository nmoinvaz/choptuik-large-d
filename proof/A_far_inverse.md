# An explicit inverse of the far operator, and what else stops the certificate below D 100 (#89, #361)

Status words as in [AGENTS.md](../AGENTS.md). Numbers are *numerical evidence* (float64,
`solver/inner_conv/far_inverse.py`, `far_whole.py`, states of `conv.py`) unless a status word says otherwise. Nothing
here is a certificate.

## Verdict

**The explicit inverse removes the far operator as the obstacle at D 60 (r 0.04) and D 50 (r 0.055). The certificate
does not close there in the present program. At D 60, ρ 41/1024 the terms that fail are cuts of the harmonic range, each
of the form |X'A| · Op · e^(−σk) with σ = 0.15, not rounding, so D 60 is not excluded. What is missing is listed at the
end of this section.**

- *Far operator.* Replacing the identity on the far space by the inverse A of its leading part brings the largest column
  of I − A(I − K) from 1.09 (A = I, D 60, r 0.04, J 90) to 0.13 with the Wiener–Hopf inverse with frozen multipliers
  (V2c) and to 0.033 with the exact dense inverse of the leading part (V3). Table 1. At D 40 it needs J ≥ 150 and r ≥
  0.055.
- *Block.* The two smallest singular values of the Jacobian of the near block are 1.5e-11 and 5.3e-11 at D 60, ρ 0.04,
  for every M (section 4), so |X'| is 1.7e10 and |X'A| is 5.3e8. The float64 residual |X'V − 1| of the block columns is
  at most 8.0e-5. With `--exact_rounding=1 --tol=1e-14` (row `exact_tol1e-14` of `data/far_whole_runs.csv`; terms by
  `far_whole.py save … --parts=1`, log `k/fc60_p.log` of the raw folder I89-farinv-dh370) err falls from 6.96 to 0.0152,
  of which 0.0149 is |X'A| · Op · 1e-13, a constant in errf; the err of the matrices' tolerance (2e-9) was the rest. The
  gap to float64 rounding is 0.34 in err (7.30 against 6.96 at tol 2e-9). Block (13818) and next (9.2e5) are the term
  |X'A| · Op · e^(−σk) of the harmonics that leave the box (k = 2Lm + 2 − m − M, Lm 91): 13820 and 9.2e5. It is linear in
  |X'A|, and σ = 0.15 is the largest weight whose norms contract. By that formula, not run, Lm near 127 (block) and 141
  (next) bring them below 0.3. High falls from 8.28 to 1.34, its terms being the far operator with A = I (0.0231 · 57.4)
  and err. Wide is its landing term (1.06e8 at M2 61, 651 of 654 at M2 141), linear in |X'A| and σ-limited the same way:
  M2 near 192 by extrapolation.
- *Radius.* The smallest singular value rises by a factor of 47 from ρ 0.040 to 0.045 at D 60, and is 5.8e-7 at 0.065.
  But the machinery does not run there: the contraction number of the E equation (State) is 1.06 at ρ 51/1024
  (`data/far_whole_q.csv`), and the near norms stop contracting at 0.047 (Op 983, block and next "inf"). Op_eff of
  A_FINITE_D_LOW.md puts the best ρ at 0.040 for the same reason.

*What a certificate at D 60 still needs*, none of it run:
1. Harmonic ranges Lm near 141 and M2 near 192. The terms of the table then add up to block 0.49 and next 0.74 with
   exact rounding, and about 0.34 more each in float64, so next needs Lm a little larger or a double-double block.
2. The far inverse as part of the bound, with the varying multipliers of section 3 bounded. High is 1.34 with A = I.
3. The second-order condition 2 Z₂ R < (1 − Z)², which was not computed. R is 1.5e-3 with a float64 center, and Z₂
   carries the factor |X'A| = 5.3e8. If the rest of Z₂ is of order one or more, R has to fall by six orders of magnitude
   or more: a double-double center, and more powers and harmonics in it.

So the lowest D for the present form is not decided by the far symbol alone; the inverse is necessary and not
sufficient. Weighted ℓ² (A_FINITE_D_LOW.md section 5) takes the far column below 1 without an inverse (0.60 at D 60,
0.84 at D 40, r 0.04, one column, a lower bound; its section 2) but leaves the block alone: the singular values above
are 2-norm quantities, and |X'|₂ is 2.1e10.

## 1. Setting

Powers q ≥ J + 2 of u = r x, odd harmonics ν, coefficient × r^q, so the ℓ¹ norm is the plain one and an operator's norm
is its largest column sum. K = dΦ at the solution. Its leading part is K0 = A c B c with (A_{q,ν}) = (1 +
e(2q+1))/(2q+1+iνω), (B)_{q→q−1} = 2q/((2q+iνω)ρ), and c = exp(IE), which has no negative powers of u
(`solver/inner_conv/c_change_89.py`). K − K0 holds the dE and dc terms: ‖K − K0‖ = 9.95e-3 at D 60, r 0.055 (`k/` of the
run).

At q ≥ J + 2 a column has no rows in the block, and K0 is a one-sided Toeplitz operator in the power with symbol κ c²/x,
where κ(q,ν) = (1 + e(2q+1))/(2q+1+iνω) · 2q/(2q+iνω) → e as q → ∞, |κ| ≤ e at |ν|ω ≲ 2q.

## 2. Lemma 1 (frozen κ): the inverse of 1 − κ c²/x

*Hypotheses.* 𝒜 = ℓ¹(odd and even harmonics) with convolution: a commutative Banach algebra whose characters are the
points of the circle of τ. Let c² = Σ g_k x^k with g_k ∈ 𝒜 (k ≥ 0) and Σ‖g_k‖_𝒜 < ∞ (so c² ∈ W₊ and the g_k sum
absolutely), κ a complex number, and (H1) |κ| sup_τ |c(x,τ)|² < 1 for |x| = 1 (the cone condition; with x = u/r this is
e·sup|c|²/r < 1 for κ = e); (H2) the equation x_h = κ g(x_h) has a solution x_h ∈ 𝒜 with ‖x_h‖_𝒜 < 1.

*Statement.* T(f) = (f_{p−q})_{p,q ≥ 0} on ℓ¹(ℕ; 𝒜) for f = Σ f_k x^k, f_k ∈ 𝒜. Then x − κ g(x) = (x − x_h) k(x), k ∈ W₊
= ℓ¹(ℕ; 𝒜), k is invertible in W₊, and T(1 − κ c²/x) is invertible with

  T(1 − κ c²/x)⁻¹ = T(k⁻¹) T((1 − x_h/x)⁻¹), ‖T(1 − κ c²/x)⁻¹‖ ≤ (Σ_n ‖(k⁻¹)_n‖_𝒜)(Σ_n ‖x_hⁿ‖_𝒜).

*Proof (by hand; status: proved given the cited facts).*
1. T(ab) = T(a)T(b) when a has only powers ≤ 0 or b only powers ≥ 0: the difference of the two is Σ_{m<0} a_{p−m}
   b_{m−q}, and p − m > 0 in the first case, m − q < 0 in the second. Gohberg–Krein [1], Böttcher–Silbermann [2]
   chapters 1 and 2 give the same factorization for scalar and block symbols.
2. 1 − κ c²/x = x⁻¹(x − κ g(x)) = (1 − x_h/x) k(x) with k(x) = 1 − κ Σ_{j≥1} g_j Σ_{i+l=j−1} xⁱ x_h^l (𝒜 commutes, so
   the division is exact).
3. k is invertible in W₊ = ℓ¹(ℕ; 𝒜), a commutative Banach algebra whose maximal ideals are the points (x, τ) of the
   closed disc times the circle (Bochner–Phillips [3] for ℓ¹ with values in a commutative algebra, with Gelfand's
   theory). So it is enough that k(x,τ) ≠ 0. For |x| = 1 and each τ the zeros of x − κ g(x,τ) are those of k and of x −
   x_h(τ); by (H1) and Rouché's theorem there is exactly one zero in the closed disc, and it is x_h(τ) with |x_h(τ)| <
   1. So k ≠ 0 on the closed disc.
4. By step 1, T(f_−)T(f_−⁻¹) = T(1) = T(f_−⁻¹)T(f_−) for f_− = 1 − x_h/x, and T(k⁻¹)T(k) = T(1) = T(k)T(k⁻¹) for k. So
   T(f) = T(f_−)T(k) has the stated inverse. The bound is Young's inequality on the columns, with (1 − x_h/x)⁻¹ = Σ x_hⁿ
   x⁻ⁿ. ∎

*Measured hypotheses* (`data/far_inverse_factors.csv`, κ = e, written by `far_inverse.py factors` with its default
harmonic cut and number of powers):

| D | r | sup\|x_h\| | ℓ¹(x_h) | ℓ¹(1/k) | Σₙ‖x_hⁿ‖ |
|---|---|---|---|---|---|
| 60 | 0.04 | 0.546 | 0.550 | 1.434 | 2.21 |
| 40 | 0.04 | 0.951 | 0.951 | 1.671 | 19.3 |

(H2) holds with room at D 60 and barely at D 40, r 0.04 (D 50, r 0.04: sup|x_h| 0.695, Σₙ 3.28). The finite harmonic cut
and number of powers make these *numerical evidence*, not a bound; a certificate would bound k⁻¹ by a Cauchy estimate on
a larger disc.

## 3. What is not proved: varying multipliers and the tail

V2c takes κ(q,ν) of the column's own (q,ν) and applies Lemma 1 to that column. The true K0 has κ varying with q and ν,
so I − V(I − K0) ≠ 0. With the resolvent identity V_κ' − V_κ = (κ' − κ) V_κ' S V_κ, S = T(c²/x), the difference is at
most
|κ' − κ| ‖V‖² ‖S‖, with ‖S‖ at most Op_eff 54.8 (A_FINITE_D_LOW.md section 1, D 60) and κ' − κ of order |ν|ω/q. Measured
(section 4): the V2c defect falls like 1/J (0.159 at J 60 to 0.0234 at J 400, D 60, r 0.055). A lemma for every column
needs a bound of |κ(q,ν) − κ(q0,ν0)| over the harmonics the column reaches: **conditional** on it, and not done. V3, the
exact inverse of K0 with multipliers frozen at the column's power, is a dense matrix on a finite section: *numerical
evidence* only (N 30 and N 90 give 0.01335 and 0.01333 at D 60, J 90, r 0.055; `data/far_inverse.csv`).

## 4. The numbers

Table 1 (`data/far_inverse.csv`; K0, N 30, L 14, nc 10; defect = largest column sum of |I − A(I − K0)|; r 0.055 unless
named).

| D | J | A = I | V1 (κ = e) | V2c | V3 | ‖(I−K)⁻¹‖ |
|---|---|---|---|---|---|---|
| 60 | 90 | 1.20 | 0.637 | 0.0857 | 0.0133 | 3.36 |
| 60 | 150 | 1.10 | 0.397 | 0.0438 | 0.00455 | 2.93 |
| 50 | 90 | 1.36 | 0.842 | 0.130 | 0.0223 | 4.58 |
| 40 | 90 | 1.59 | 1.457 | 0.391 | 0.0692 | 10.5 |
| 40 | 150 | 1.49 | 0.920 | 0.157 | 0.0212 | 7.55 |
| 60, r 0.04 | 90 | 1.09 | 0.893 | 0.131 | 0.0327 | 5.35 |

Controls (`far_inverse.py check`, exit 0): A = I reproduces the exact ℓ¹ column 1.2200 of `data/low_columns.csv`; V2c
and V3 are below 0.2 and 0.1 at J 90, N 12. `--mutate=kappa`, `noq`, `nomu` and `e` each exit 1 (V2c 0.2645, 0.4083,
0.7598; the E-mutation moves |F| to 1.5e-3). With κ × 1.1 (x_h moved by 10%) V3 at D 40, r 0.055 (dense K) goes from
0.0870 to 1.94 (`rep_D40_r055_N60.log`, `rep_D40_r055_N60_kappa.log` of the raw folder).

Block (`data/far_inverse_svmin.csv`: singular values of conv.py's pinned Jacobian, with ω, smallest three; M 13 states,
J 90).

| D | ρ 0.035 | 0.040 | 0.045 | 0.055 | 0.065 |
|---|---|---|---|---|---|
| 200 | 5.3e-9 | 6.1e-8 | 4.1e-7 | 5.9e-6 | 1.7e-5 |
| 60 | 7.7e-14 | 1.5e-11 | 7.1e-10 | 5.8e-8 | 5.8e-7 |
| 40 | 1.5e-17 | 3.7e-18 | 2.8e-14 | 1.9e-10 | 1.3e-8 |

The two smallest values at D 60, ρ 0.04 are 1.517e-11 and 5.266e-11 for M 13, 21 and 33 alike, and at ρ 0.055 5.80e-8,
5.79e-8 and 5.79e-8 (`data/far_inverse_svmin_M.csv`). So they belong to ρ and e, not to the truncation in M. Whole bound
at D 60, M 33, J 84, M2 61 (`data/far_whole_runs.csv`):

| ρ | \|X'\| | err | block | next | high (A = I) | wide(M2 141) |
|---|---|---|---|---|---|---|
| 41/1024, tol 2e-9 | 1.7e10 | 7.3 | 13826 | 9.2e5 | 8.28 | 661 |
| 41/1024, tol 1e-14 | 1.7e10 | 0.015 | 13818 | 9.2e5 | 1.34 | 654 |
| 48/1024 | 2.8e8 | 0.35 | inf | inf | 1.94 | 6.8e7 |

`far_whole.py sv` (exit 0; `--mutate=pin` exits 1): the top singular values of X' are 2.1e10 and 6.9e9 and the residual
|X'V − 1| of the saved matrices is at most 8.0e-5 (median 3.2e-10), so the inverse of the block is good. The terms that fail
are truncation terms, not rounding (verdict).

## 5. What the inverse would give for high powers

Full K (not K0), r 0.04, J 90, N 60, L 14, nc 30 (`k/rep_D60_r04_N60.log`, `rep_D50_r04_N60.log` of the raw folder; ‖K −
K0‖ is 2.96e-3 and 2.90e-3):

| D | ‖K‖ | A = I | V2c | V3 | ‖A‖ (V2c) | ‖(I−K)⁻¹‖ |
|---|---|---|---|---|---|---|
| 60 | 1.089 | 1.089 | 0.135 | 0.0354 | 5.25 | 5.36 |
| 50 | 1.252 | 1.252 | 0.575 | 0.128 | 12.2 | 12.5 |

Lemma 7 of nk_point.py gives 8.28 for the high powers at D 60 with A = I (`far_whole_runs.csv`). With A the far column
is the defect above plus the dc and dZ terms of Lemma 7, which I did not model. At D 40, r 0.04 the K0 defect is 2.46
(V2c) and 0.486 (V3), ‖(I−K)⁻¹‖ 516 (`data/far_inverse_rho.csv`). The columns next to the block and the harmonic leak of
the far space are not modelled: the A-model of the whole bound is **not done**.

## References

1. I. C. Gohberg, M. G. Krein, Systems of integral equations on a half line with kernels depending on the difference of
   arguments, Uspekhi Mat. Nauk 13 (1958) no. 2, 3–72; AMS Transl. (2) 14 (1960) 217–287. *(verified)*
2. A. Böttcher, B. Silbermann, *Analysis of Toeplitz Operators*, 2nd ed., Springer 2006, ISBN 978-3-540-32434-8.
   *(verified)*
3. S. Bochner, R. S. Phillips, Absolutely convergent Fourier expansions for non-commutative normed rings, Ann. of Math.
   43 (1942) 409–418. *(verified)*
