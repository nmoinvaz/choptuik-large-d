# A_all_modes_box: how many growing modes the solution has at every large D (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Not reviewed.

[A_all_modes.md](A_all_modes.md) counts the growing modes at D = ∞. [A_all.md](A_all.md) section 7 has the solution for
every real D in a box. This note joins the two: if no mode crosses a line Re λ = a for any D of a box that starts at
D = ∞, the count at D = ∞ holds in the whole box. Code: `solver/inner_conv/mode_box.py`. Notation as in those notes,
e = 1/n = 1/(D − 2), e₁ = e/(1 − e).

## 1. The operator at finite n

Let I f = ½∫₀^u f, H = (1 − e)/(1 + e(2j + 1)) on the power j, and

```math
A_{\lambda,e} = \frac{1+e(2j+1)}{2j+1+\lambda+i\mu\omega},\qquad B_{\lambda,e}:\ u^{j+1}\mapsto\frac{2(j+1)}{2j+2+\lambda+i\mu\omega}\,u^j .
```

A perturbation e^{λτ}h of the solution at n is a mode exactly when h = K(λ, e)h, where K(λ, e)h = A(G·I d + c·z) and
d, z solve

```math
d = H\,(Y_1 h + Z_1 z + R_1 d),\qquad z = B\,(W\cdot I d + c\,h),
```

with Y₁, Z₁, R₁ the derivatives of (1 + e₁(2T + 2))E = P + e₁uE(P − E) in Y, Z and E (`nk_point.py`,
[A_all.md](A_all.md) section 2). At e = 0 this is the K(λ) of [A_all_modes.md](A_all_modes.md). `mode_box.py check`
tests it against the two modes that are known at every n: λ = 0 with h = ∂_θY and λ = 1 with h = (2T + 1 + ω∂_θ)Y.

## 2. Only the line has to be checked

Let Σ(e) be the set of λ with Re λ > −1 for which 1 − K(λ, e) is not invertible, each with its multiplicity.

- **Period.** Multiplication by e^{2iθ} turns K(λ + 2iω, e) into K(λ, e). So Σ(e) is a set on the cylinder of λ modulo
  2iω(e), and its part with a < Re λ < b has only two edges: the circles Re λ = a and Re λ = b.
- **The right edge.** ‖K(λ, e)‖ < 1 for Re λ ≥ b and every e of the box (`mode_box.py sides`).
- **Fredholm.** For Re λ ≥ a the columns of K beyond some power and some harmonic have norms below a number less than 1
  (`mode_box.py sides`). So 1 − K is a finite-rank change of an invertible operator, and Σ(e) is discrete there.
- **Continuity.** The solution is continuous in e, because each box has one zero in its ball for every e. A and B change
  by a bounded factor times a small number when e and ω change, so K(λ, e) is continuous in e in norm, and analytic in
  λ.

**Lemma 1.** Let the box be 0 ≤ e ≤ e₂. If 1 − K(λ, e) is invertible for Re λ = a, 0 ≤ Im λ ≤ ω(e) and every e in the
box, then the number of points of Σ(e) with Re λ > a, on the cylinder and with multiplicity, is the same for every e in
the box.

*Proof.* The reflection h_{j,μ} → conj h_{j,−μ} maps Σ(e) to its mirror image in the real axis, and with the period
this covers the circle Re λ = a. Substitute λ = σ + iω(e)s. The rectangle a ≤ σ ≤ b, −1 ≤ s ≤ 1 no longer depends on e,
its edges s = ±1 are identified, and 1 − K is invertible on the other two for every e. The number of singular points of
an analytic Fredholm family inside a contour does not change under a continuous change of the family that keeps it
invertible on the contour (Gohberg and Sigal 1971). If a singular point lies on s = ±1, shift both edges by the same
small amount. ∎

**Two lines.** With a = −0.1 the count is 3 at e = 0, so it is 3 in the box: λ = 0, λ = 1 and one more. With a = 1.5
the count at e = 0 is 1 (λ = 2), so in the box exactly one mode has Re λ > 1.5. It is the third one, and it is real,
since its mirror image must be itself (on the line Im λ = 0, where it starts at e = 0, and by continuity it stays there:
the other fixed line of the mirror, Im λ = ω, is at a positive distance). So every spherical perturbation that grows,
other than the shifts of the scale and of the time that give λ = 0 and λ = 1, belongs to one mode.

A box that does not start at e = 0 has to share its first e with one that does.

## 3. One piece of the line

A piece is λ = l + rx, |x| ≤ 1, with Re l = a, and e = e_c + hy for all real y in [−1, 1] at once. X′ is the exact inverse
of the block of 1 − K̄(λ, e), with K̄ the operator of the fields below, and the identity elsewhere. If every column of
1 − X′(1 − K) has norm below 1, then X′(1 − K) is invertible, and so is 1 − K, because X′ is a bijection.

**The fields.** The box certificate gives the solution as polynomials in y. The program evaluates the state in ball
arithmetic at K_f = 12 Chebyshev nodes of y, forms c, W, G, Y₁, Z₁, R₁ there, and interpolates them. A field differs from
its polynomial by at most the sum of

- the Chebyshev orders ≥ N_y = 9, which are dropped,
- the balls of the states and the rounding of the interpolation, each times the Lebesgue constants,
- 4 sup|f|R^{1−K_f}/(R − 1) on the ellipse with half axes' sum R, by the norms `nk_box.py` has on ellipses,
- the powers of H above the box of the state, frozen there, so that the fields are analytic on the ellipse,
- the distance of the zero from the center, by the radius of the box's verdict.

**The bordered inverse** is that of [A_all_modes.md](A_all_modes.md) section 3, with x and y as variables:
B̂(x, y) = ((F, 50W̃), (V*, 0)), B̂⁻¹ = ((T, Z), (Y, s)), F⁻¹ = T − Zs⁻¹Y. Its parts need very different accuracy.

| part | how it is computed | accuracy needed |
|---|---|---|
| X̂B̂(x, y) − 1 and X̂K̄e for the columns e outside the block | the matrices K_m(y) of the orders x^m, m ≤ 6, at 4 nodes of y, in float32 | 10⁻³ |
| Z(x, y), Y(x, y), and q = YK̄e | polynomials in x at the 9 nodes of y, with measured residuals | 10⁻¹² |
| s⁻¹ | a polynomial in x and y in 300 bits, its product with s̄ enclosed | relative 10⁻³ |

- *What the first row leaves out.* Cauchy's estimate in x on a larger circle and in y on an ellipse, with the majorant of
  section 4 for ‖K̄‖ there; the energy equation's iteration by its contraction factor; the powers of the fields above
  the ones used; the rounding of float32.
- *The residuals of the second row.* The unknowns are Z and also d and z for each of its columns, so every equation is
  linear in the unknowns with polynomial coefficients. The coefficient of each x^m is formed with products whose main
  part is exact: both factors are split on grids so coarse that every partial sum is a float64 number (`xmul`). What is
  left is bounded with γ_k. Between the nodes of y the residual is a polynomial of known degree; its interpolant is
  bounded by the Lebesgue constant and its aliased orders by the Chebyshev norms of the factors.
- *From residuals to errors.* If B̂Z̄ = (0, 1) + r_Z after d and z are eliminated, then Z − Z̄ = −B̂⁻¹r_Z. The same holds
  for Y, and s has the error |Y|r_Z.

**Columns.** As in [A_all_modes.md](A_all_modes.md) section 3: for e in the block the part of Ke outside the block; for e
outside, that part, ‖X̂K̄e‖ + ‖N X̂K̄e‖/(1 − ν) and Σ_p‖Z_p‖|(s⁻¹q)_p|. Then come the paths that leave the box, the
columns beyond it, and ‖X′A‖ times the change of K when the fields and ω move by their errors.

## 4. The rest of the space

E satisfies d = H(Y₁h + Z₁z + R₁d), so with β ≥ max(1, 2/(2 + σ)), σ = Re l − r, and

```math
q = \tfrac{\beta}{2}\|Z_1\|\|W\| + \|R_1\| < 1,\qquad \|d\| \le d_0\|h\|,\quad d_0 = \frac{\|Y_1\|+\frac{\beta}{\rho}\|Z_1\|\|c\|}{1-q},
```

one has ‖A⁻¹K‖ ≤ β‖c‖²/ρ + d₀(β‖c‖‖W‖ + ρ‖G‖)/2. The same sums over paths, with every shift recorded, give the size
of what shifts the harmonic by more than k or raises the power by more than k (`tails`): the convolutions of the fields'
norms by order. Every column beyond the box is bounded as in [A_all.md](A_all.md) section 3, with the factor 1 + e(2j+1)
of A bounded by its two terms apart.

