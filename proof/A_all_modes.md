# A_all_modes: how many growing modes the D = ∞ solution has (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. No independent review yet.

Theorem M of [A_all_spacetime_review.md](A_all_spacetime_review.md) turns one count at D = ∞ into a statement for every
large D: exactly one growing physical mode. This note proves the count by computer. Code:
`solver/inner_conv/mode_cert.py`. The notation is that of [A_all.md](A_all.md), with e = 1/n = 0.

## 1. The claim

At the zero (Y, ω) of F at D = ∞ let

```math
K(\lambda)h = A_\lambda\big(G\,I(Yh) + c\,B_\lambda(W\,I(Yh) + c\,h)\big),\qquad
A_\lambda = \frac{1}{2j+1+\lambda+i\mu\omega},\qquad B_\lambda:\ u^{j+1}\mapsto\frac{2(j+1)}{2j+2+\lambda+i\mu\omega}\,u^j,
```

with I f = ½∫₀^u f, W = cY and G = cZ. A perturbation e^{λτ}h with odd harmonics is a mode exactly when h = K(λ)h. The
modes with even harmonics are those with odd ones at λ + iω, and λ, λ + 2iω are the same mode. So the strip |Im λ| ≤ ω
holds every spherical mode once.

**Claim.** For Re λ ≥ −0.1 and |Im λ| ≤ ω, 1 − K(λ) has exactly three singular points, counted with multiplicity.

Three are known exactly: 0 (shift of θ), 1 (shift of t) and 2 (shift of r² at D = ∞). So the claim says that these are
all, and that each is simple. That is the hypothesis of Theorem M.

## 2. Counting on a contour

Let P be the projection on the block j ≤ J, |μ| ≤ M, and Γ the boundary of the rectangle a ≤ Re λ ≤ b, |Im λ| ≤ ω.

**Lemma 1.** Suppose that for each λ on Γ there is a matrix X₀ on the block for which, with X′ = X₀ on the block and the
identity elsewhere, every column of 1 − X′(1 − K(λ)) has norm below 1. Then the number of singular points of 1 − K
inside Γ is the winding number of det(1 − PK(λ)P) along Γ.

*Proof.* Put K_s = PKP + s(K − PKP), 0 ≤ s ≤ 1. A column of 1 − X′(1 − K_s) for a unit vector e in the block is
(1 − X₀(1 − PKP))e plus s times the rows of Ke outside the block. For e outside the block it is s·X′Ke, because 1 − X′
vanishes there. So its norm is largest at s = 1, and 1 − K_s is invertible on Γ for all s. K is compact and analytic in
λ for Re λ > −1, so the number of singular points inside Γ, with multiplicity, does not change with s (Gohberg and
Sigal 1971). At s = 0 the operator is a finite matrix and the identity, and the number is that of the zeros of its
determinant. ∎

By the reflection h_{j,μ} → conj h_{j,−μ}, K(λ̄) is the mirror image of K(λ). So the lower half of Γ gives the same
phase as the upper half, and the count is the phase over the path b → b + iω → a + iω → a, divided by π.

**To the right.** For p ≥ 1 and R = Re λ > 1, 2p/((2p − 1 + R)(2p + R)) ≤ 1/(4R − 3). So

```math
\|K(\lambda)\| \le \frac{1}{4R-3}\Big(\frac{\|c\|^2}{\rho} + \frac{\|c\|\|W\|\|Y\|}{2}\Big) + \frac{\rho\,\|Y\|\|G\|}{2(1+R)},
```

which is below 1 from some b on (`mode_cert.py right`). There are no singular points beyond.

## 3. One piece of the contour

Take a piece λ = l + ut, −r ≤ t ≤ r, with |u| = 1. X₀ is the float64 inverse of 1 − PK(l)P. The bounds below hold on the
whole disc |t| ≤ r.

**The series.** With a = 1/(2j+1+l+iμω) for the row and b likewise for the middle harmonic, K(l+t) = ΣK_m t^m, and an
entry of K_m is a sum over paths of ±a^{m−i+1}b^{i+1} times products of the fields. The program computes X₀K_m for m ≤ D
on the block's rows and K_m for m ≤ D_o on the others, and adds r^m times the column sums. What is left is bounded path
by path: S_m is the sum of the moduli of all paths of order m, with the weights of X₀ on the block's rows, computed from
the moduli of the matrices. Beyond m = 45, S_m r^m ≤ (m+1)q^m S₀ with q = r·max(|a|, |b|/(2(j+1)/ρ)) < 0.4. D is the
first order beyond which the rest is under 4·10⁻³.

**The rest of the space** is treated as in A_all.md 3, with three changes. σ is the smallest Re λ on the disc.

- |A_λ| ≤ 1/(2j+1+σ), and ρ‖B_λ‖ ≤ β = max(1, 2/(2+σ)).
- |Im λ| ≤ ω on Γ, so |μω + Im λ| ≥ (|μ| − 1)ω. The bounds for high harmonics use (M₂ + 1 − s)ω in place of
  (M₂ + 2 − s)ω, and (L_m + 1)ω outside the box.
- In the product of A_λ and B_λ, 2p = t + 1 − Re λ with t = 2p − 1 + Re λ. So it is at most 1/(2x) + (1 + max(0,
  −σ))/x², x = (M₂ + 1 − s)ω.

The columns with μ < 0 are computed too, since the reflection changes λ to λ̄.

**Errors.** The fields of the program belong to a center within R of the zero. ‖Y − Ȳ‖ ≤ R and |ω − ω̄| ≤ R change c by
at most ‖c‖(exp(ρ(2‖Y‖R + R²)/4) − 1), and then W, Z and G. The factors change by at most κ|ω − ω̄| relative to
themselves: κ = 1/(1+σ) for |μ| = 1, and 3/(2ω) for |μ| ≥ 3, where |μω + Im λ| ≥ (2/3)|μ|ω. Rounding is bounded as in
A_all.md 4, on the sums of moduli.

## 4. The phase

On the piece X₀(1 − PK(l+t)P) = 1 − N(t), and the columns of N(t) are among those bounded in section 3, so ‖N(t)‖ ≤ ν <
1. Along the piece

```math
\log\det(1-N(t)) = -\sum_{k\ge1}\frac{\operatorname{tr}N(t)^k}{k}
```

is one continuous branch, so its difference between t = r and t = −r is the change of log det(1 − PKP): X₀ is constant
and cancels. The pieces meet at the same λ, so the changes add up.

The program takes k ≤ 6. An operator T on ℓ¹ has nuclear norm at most the sum of its column sums, and at most the sum
over the rows of the largest modulus in the row; call the smaller τ(T). Then |tr T S| ≤ τ(T)‖S‖. With N₃ = N³ and ν₃ =
‖N₃‖ the terms k ≥ 7 add up to at most

```math
\frac{\tau(N_3)\,\nu_3}{1-\nu_3}\Big(\frac{\nu}{7}+\frac{\nu^2}{8}+\frac{\nu_3}{9}\Big).
```

An error E of N changes log det(1 − N) by at most τ(E)/(1 − ν), ν now with the error included. For the series and the
rounding τ(E) is at most the sum of the errors of the block's columns. For the fields' errors E = X₀·A_λ·δ, and
τ(E) ≤ ‖X₀‖·Σ|a|·‖δ‖, the sum over the block.

The errors of all pieces, divided by π, are added. The count is certain when the sum of the phases divided by π is
within ½ of an integer, errors included.

## 5. The run

*To be filled in from the logs.*
