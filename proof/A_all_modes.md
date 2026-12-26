# A_all_modes: how many growing modes the D = ∞ solution has (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Reviewed in
[A_all_modes_review.md](A_all_modes_review.md), the argument, the program and the final records.

**Status: *certified*,** with `mode_cert.py`, `nk_point.py`, `nk_fixed.py` and `nk_cert.py` at cb468e0f4, python-flint
0.9.0, FLINT 3.6.0 and the error bound of float64 matrix products as the trusted code. It rests on the solution at D = ∞
of [A_all.md](A_all.md) section 6. The review's own operator gives the same phases to 8.4×10⁻⁷ and the same count in
float64.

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

A mode here has Σ|h_{j,μ}|ρ^j finite. This loses no mode analytic at u = 0: one with any positive radius of convergence
has this sum finite ([A_all_modes_disc.md](A_all_modes_disc.md), Theorem 1).

Three are known exactly: 0 (shift of θ), 1 (shift of t) and 2 (shift of r² at D = ∞). So the claim says that these are
all, and that each is simple. That is the hypothesis of Theorem M.

## 2. Counting on a contour

Let P be the projection on the block j ≤ J, |μ| ≤ M, and Γ the boundary of the rectangle a ≤ Re λ ≤ b, |Im λ| ≤ ω.

**Lemma 1.** Suppose that for each λ on Γ there are a matrix X₀ on the block and a θ < 1 for which, with X′ = X₀ on the
block and the identity elsewhere, every column of 1 − X′(1 − K(λ)) has norm at most θ. Then the number of singular
points of 1 − K inside Γ is the winding number of det(1 − PK(λ)P) along Γ.

*Proof.* Put K_s = PKP + s(K − PKP), 0 ≤ s ≤ 1. A column of 1 − X′(1 − K_s) for a unit vector e in the block is
(1 − X₀(1 − PKP))e plus s times the rows of Ke outside the block. For e outside the block it is s·X′Ke, because 1 − X′
vanishes there. So its norm is largest at s = 1, and 1 − K_s is invertible on Γ for all s. K is compact and analytic in
λ for Re λ > −1, so the number of singular points inside Γ, with multiplicity, does not change with s (Gohberg and
Sigal 1971). At s = 0 the operator is a finite matrix and the identity, and the number is that of the zeros of its
determinant. ∎

By the reflection h_{j,μ} → conj h_{j,−μ}, K(λ̄) is the mirror image of K(λ). So the lower half of Γ gives the same
phase as the upper half, and the count is the phase over the path b → b + iω → a + iω → a, divided by π. Both ends of
this path are real, where the determinant is real, so the phase must be a multiple of π.

The program runs the top edge at the float64 number h̃ nearest ω. The two heights differ by d ≤ 2.3×10⁻¹⁵, the radius of
the ball included. Write K(λ) = A_λN_λ, and let λ on the edge and λ′ above or below it, |λ′ − λ| ≤ d. Then
X′(K(λ′) − K(λ)) = X′A_λ((λ − λ′)A_λ′N_λ′ + N_λ′ − N_λ), so with the X′ of the point λ a column changes by at most 355
‖X′A_λ‖d ≤ 9×10⁻⁶ (`mode_cert_table.py edge`, from the norms of the fields and the bound of X′A in every record of that
edge). The largest column there is 0.8615. So 1 − K is invertible at every point between the two heights.

**To the right.** For p ≥ 1 and R = Re λ > 1, 2p/((2p − 1 + R)(2p + R)) ≤ 1/(4R − 3). So

```math
\|K(\lambda)\| \le \frac{1}{4R-3}\Big(\frac{\|c\|^2}{\rho} + \frac{\|c\|\|W\|\|Y\|}{2}\Big) + \frac{\rho\,\|Y\|\|G\|}{2(1+R)},
```

which is below 1 from some b on (`mode_cert.py right`). There are no singular points beyond.

## 3. One piece of the contour

Take a piece λ = l + ut, −r ≤ t ≤ r, with |u| = 1. All bounds of columns below hold on the whole disc |t| ≤ r.

**The inverse of the block, bordered.** Put F₀(t) = 1 − PK(l+t)P on the block, of size n, and let X₀ in Lemma 1 be
F₀(t)⁻¹ itself. It is large in a few directions only. Take k = 6 vectors V, W̃ that span them approximately (from the
singular vectors of F₀(0)⁻¹) and the bordered matrix

```math
\hat B(t) = \begin{pmatrix} F_0(t) & 50\,\tilde W\\ V^* & 0\end{pmatrix},\qquad
\hat B(t)^{-1} = \begin{pmatrix} T(t) & Z_1(t)\\ Y_1(t) & s(t)\end{pmatrix},
```

with the rows of V* scaled. By the Schur complement, whenever B̂(t) and the k × k matrix s(t) are invertible,

```math
F_0(t)^{-1} = T(t) - Z_1(t)\,s(t)^{-1}\,Y_1(t),\qquad \det F_0(t) = \det\hat B(t)\,\det s(t).
```

Any choice of V and W̃ is allowed: a bad one only makes the bounds large. T, Z₁ and Y₁ are of moderate size and change
slowly, and the large part of F₀⁻¹ is in s⁻¹, which is a small matrix.

**The bordered inverse.** X̂ is the float64 inverse of B̂(0) and N(t) = 1 − X̂B̂(t). With ν ≥ ‖N(t)‖ on the disc, ν < 1,
B̂(t)⁻¹ = (1 − N(t))⁻¹X̂. The last k columns Z(t) and the last k rows Y(t) of B̂(t)⁻¹ are computed as polynomials in t
from the recursion that B̂Z = (0, 1) and YB̂ = (0, 1) give order by order. Let r_Z and r_Y bound what the polynomials
miss in these two equations, by row and by column. Then Z(t) is within ‖X̂‖r_Z/(1 − ν) of its polynomial, and Y(t)
within ‖r_Y‖_∞ times the column sums of |X̂|/(1 − ν). The error of s is bounded by |Y(t)|r_Z.

**r_Z and r_Y in integers.** The error of s is multiplied by ‖s⁻¹‖, up to 5×10¹⁰, so the worst-case rounding of float64
matrix products, about 10⁻¹² here, would be too much. K is a product of convolutions and diagonal factors:

- (k g)(p, v) = ρ/(2p)·(Ȳ∗g)(p − 1, v), for the powers p ≤ N₁ + 1 and |v| ≤ L_m,
- e(t) = B-factor(t)·[W̄∗kg + c̄∗g] one power down, for the powers ≤ N₁ and |μ| ≤ L_m,
- K(l+t)g = a(t)·(c̄∗e(t) + Ḡ∗kg) on the block.

For g = Z(t) this gives the coefficient of each t^m with one new product of each kind per order, because 1/(d + t) turns
into the recursion d·p_m + p_{m−1} = s_m. For Y(t) the same is done from the left, with the convolutions reversed. The
program does it with integers times 2⁻¹⁶⁰ and FLINT's products of integer polynomials (class `Thin`). The numbers of X̂,
of Z and Y and of the fields are float64 numbers, so they enter exactly, and only cuts at 2⁻¹⁶⁰ ≈ 7×10⁻⁴⁹ are made. A
cut enters an entry through at most 10⁴ coefficients times entries of Z or Y of at most 10¹¹, and the recursions amplify
it by less than 2. So the cuts add up to less than 10⁻³⁰ an entry. The orders above the last one kept are bounded by the
sums of moduli of the next paragraph. The products q(t) = Y(t)PKe for all columns e of the box come from the same step.

**The series.** With a = 1/(2j+1+l+iμω) for the row and b likewise for the middle harmonic, K(l+t) = ΣK_m t^m, and an
entry of K_m is a sum over paths of ±a^{m−i+1}b^{i+1} times products of the fields. What is left above an order is
bounded path by path: S_m is the sum of the moduli of all paths of order m, with the weights of the rows in question,
computed from the moduli of the matrices. Beyond m = 39, S_m r^m ≤ (m+1)q^m S₀ with q = r·max(|a|, |b|/(2(j+1)/ρ)) <
0.4.

**Columns.** For a column e in the block, (1 − X′(1 − K))e is the part of Ke outside the block, plus the paths that
leave the box and come back. For a column e outside the block but in the box it is −X′Ke, and

```math
\|F_0^{-1}PKe\| \le \|\hat X PKe\| + \frac{\|N\,\hat X PKe\|}{1-\nu} + \sum_p \|Z_p\|\,\big|\big(s(t)^{-1}\,Y(t)PKe\big)_p\big| .
```

**The inverse of the border's matrix.** s(t)⁻¹ has norms up to 10¹⁰, and its large direction turns with t, so it is not
s(0)⁻¹ up to a small factor. In x = t/r let s̄ = Σ S_m x^m be the computed polynomial, with |s − s̄| ≤ ε_s in the norm.
The program computes the Taylor polynomial W of s̄⁻¹ with 400 bits, up to the order where its coefficients are below
10⁻³⁰ of the first, and encloses the coefficients of s̄W − 1 in ball arithmetic; let ϱ be the sum of their norms. ϱ < 1
gives s̄⁻¹ = W(s̄W)⁻¹ on the disc and ‖s̄⁻¹‖ ≤ ‖W‖/(1 − ϱ), where ‖W‖ is the norm of Σ|W_m|. If det F₀ had a zero in the
disc, W would not converge and the piece is refused. With q(t) = Y(t)PKe, computed as a polynomial with an error ε_q,
x̄ = s̄⁻¹q is Wq up to ‖W‖(ϱ‖q‖ + ε_q)/(1 − ϱ). The product Wq is formed order by order: its coefficients are small,
though those of W are not. Last, s⁻¹q = (1 + s̄⁻¹(s − s̄))⁻¹x̄ differs from x̄ by at most ε/(1 − ε)·‖x̄‖ with ε =
ε_s‖W‖/(1 − ϱ).

**The rest of the space** is treated as in A_all.md 3, with these changes. σ is the smallest Re λ on the disc.

- |A_λ| ≤ 1/(2j+1+σ), and ρ‖B_λ‖ ≤ β = max(1, 2/(2+σ)).
- |Im λ| ≤ ω + ĥ on the disc, ĥ = max(0, |Im l| + r − ω), so |μω + Im λ| ≥ (|μ| − 1)ω − ĥ. The bounds for high harmonics
  use (M₂ + 1 − z)ω − ĥ in place of (M₂ + 2 − s)ω, and (L_m + 1)ω − ĥ outside the box.
- In the product of A_λ and B_λ, 2p = t + 1 − Re λ with t = 2p − 1 + Re λ. So it is at most 1/(2x) + (1 + max(0,
  −σ))/x², x = (M₂ + 1 − z)ω − ĥ.
- The columns of X′A in the block are bounded one by one, by χ(m) for harmonics |μ| ≥ m, with χ decreasing. A path that
  starts at a harmonic beyond z and lands in the block at |μ| = m shifts by more than z − m, so the paths into the block
  add up to at most Σ_m (χ(m) − χ(m+2))·S(z − m), with S(q) the bound for shifts beyond q.
- In χ the error of s acts on a column y of Y, not on x̄. s̄⁻¹y has norm at most 1ᵀ|W||y| + ‖W‖ϱ/(1 − ϱ)·‖y‖, and the
  error of s adds at most ε/(1 − ε) times this, times the largest entry of |Z|. ϱ is stored with every piece (`trunc`).

The columns with μ < 0 are computed too, since the reflection changes λ to λ̄.

**Errors.** The fields of the program belong to a center within R = 2.2×10⁻¹⁵ of the zero. The radius comes from the
certificate of [A_all.md](A_all.md) at this center, `nk_point.py inf130.json inf 60 31 --Jc=130 --Mc=71`, which closes
with r = 2.1×10⁻¹⁵. ‖Y − Ȳ‖ ≤ R and |ω − ω̄| ≤ R change c by
at most ‖c‖(exp(ρ(2‖Y‖R + R²)/4) − 1), and then W, Z and G. The factors change by at most κ|ω − ω̄| relative to
themselves, κ = max(3/(2ω), 1/0.7). This changes a column of X′K by at most ‖X′A‖ times the change of the rest. Rounding
is bounded as in A_all.md 4, on the sums of moduli.

## 4. The phase

On the piece X̂B̂(t) = 1 − N(t) with ‖N(t)‖ ≤ ν < 1. Along it

```math
\log\det(1-N(t)) = -\sum_{k\ge1}\frac{\operatorname{tr}N(t)^k}{k}
```

is one continuous branch, so its difference between t = r and t = −r is the change of log det B̂: X̂ is constant and
cancels. For s̄ the change is the integral of tr(s̄⁻¹s̄′) along the piece, taken with W and integrated term by term,
with an error of at most 2kϱ‖W‖Σm‖S_m‖/(1 − ϱ). From s̄ to s it moves by log det(1 + H) at each end, H = s̄⁻¹(s − s̄)
with ‖H‖ ≤ ε. Its first term is a trace, at most Σ_c (ε_s)_c·max_p|(s̄⁻¹)_{cp}| with (ε_s)_c the bound of column c of s
− s̄, and the terms of higher order add at most kε²/(2(1 − ε)). The two changes add up to that of log det F₀. The pieces
meet at the same λ, so the changes of all pieces add up.

The program takes k ≤ 6. An operator T on ℓ¹ has nuclear norm at most the sum of its column sums, and at most the sum
over the rows of the largest modulus in the row; call the smaller τ(T). Then |tr T S| ≤ τ(T)‖S‖. With N₃ = N³ and ν₃ =
‖N₃‖ the terms k ≥ 7 add up to at most

```math
\frac{\tau(N_3)\,\nu_3}{1-\nu_3}\Big(\frac{\nu}{7}+\frac{\nu^2}{8}+\frac{\nu_3}{9}\Big).
```

An error E of N changes log det(1 − N) by at most τ(E)/(1 − ν), ν now with the error included; τ(E) is at most the sum
of the errors of the columns.

F₀ here is the box block of the center's operator: it is made of the fields of the center, not of the zero, and it
leaves out the paths that leave the box and come back. Lemma 1 is applied to the operator of the zero, whose columns the
errors of section 3 cover. For the determinant put K_s = K̄₀ + s(K − K̄₀) with K̄₀ = 1 − F₀ on the block and 0
elsewhere. The left-out paths and the center's error are added to each column by the triangle inequality, so the columns
of 1 − X′(1 − K_s) are bounded in the same way for all s, and the count is again that of det F₀.

The errors of all pieces, divided by π, are added. The count is accepted only when the sum of the phases divided by π is
within its error of an integer and the error is below ½.

## 5. The run

Center `inf130.json` (130 powers, 71 harmonics), ball of radius 2.2×10⁻¹⁵ ([A_all.md](A_all.md) section 6), block J =
60, M = 31, a = −0.1, b = 73. For Re λ ≥ 73, ‖K(λ)‖ ≤ 0.987. The program is mode_cert.py at cb468e0f4. Its hash, those
of the modules it uses and that of the center are in every record (raw `I361-modes/`), and `join` refuses records that
differ in them. Two arm64 Macs ran the pieces, 3 to 70 minutes a stretch. All pieces are in
`solver/inner_conv/data/mode_cert.csv`, written by `mode_cert_table.py`.

| stretch | from | to | pieces | largest column | phase/π | its error |
|---|---|---|---|---|---|---|
| right | 73 | 73 + iω | 1 | 0.8215 | +0.233979 | 6.7×10⁻⁷ |
| top1 | 73 + iω | 3 + iω | 17 | 0.8615 | +0.112065 | 5.0×10⁻⁴ |
| top2 | 3 + iω | 0.5 + iω | 5 | 0.6932 | +0.000186 | 1.3×10⁻³ |
| top3 | 0.5 + iω | −0.1 + iω | 3 | 0.7116 | −0.000030 | 3.6×10⁻⁴ |
| left1 to left3 | −0.1 + iω | −0.1 | 16 | 0.7227 | +2.653800 | 2.0×10⁻⁴ |
| **sum** | | | **42** | **0.8615** | **3.000000** | **2.3×10⁻³** |

The phase must be a multiple of π, so it is 3π, and by Lemma 1 there are three singular points. They are the known 0, 1
and 2.

    mode_cert.py run inf130.json 60 31 --radius=2.2e-15 --from=73,0 --to=73,3.82213590495805 --r=8 --out=right.jsonl
    mode_cert.py join right.jsonl top1.jsonl ... left3.jsonl --corners=73,3.82213590495805,-0.1 --want=3

*Controls.*

| run | result | exit |
|---|---|---|
| a smaller contour, Re λ from −0.1 to 1.5 (27 pieces) | 2.000004 ± 2.3×10⁻³: 0 and 1 | 0 |
| a loop about 1, Re λ from 0.9 to 1.1 | 1.000000 ± 3.5×10⁻⁶ | 0 |
| the same loop with `--mutate=half`, which leaves λ out of B | 0.000000 ± 2.2×10⁻⁶, the mode at 1 is gone | 1 |
| `--mutate=inverse`, the inverse of the block times 2.1 | no piece passes | 1 |
| `join --want=2`, a missing piece, a wrong corner, records of two programs | refused | 1 |
| `mode_cert_table.py edge --mutate=height`, the top edge off by 10⁻⁶ | largest column 4.0×10³ | 1 |
