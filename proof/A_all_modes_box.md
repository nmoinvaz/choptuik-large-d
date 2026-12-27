# A_all_modes_box: how many growing modes the solution has at every large D (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).

**For every real D ≥ 10026/13 = 771.23…, and at D = ∞, the solution has exactly one growing physical mode**
(*certified*, spherical perturbations): three modes have Re λ > −0.1, of which λ = 0 and λ = 1 are the shifts of the
scale and of the time. The third is real and larger than 1.5. Both lines are complete on four boxes, in
`solver/inner_conv/data/`:

| D | Re λ = −0.1: pieces, largest column | Re λ = 1.5 | tables |
|---|---|---|---|
| 2002 to ∞ | 43, 0.9661 | 17, 0.7552 | `mode_box_left.csv`, `mode_box_right.csv` |
| 10018/9 to 2002 (section 6) | 53, 0.9657 | 17, 0.9491 | `mode_box2_left.csv`, `mode_box2_right.csv` |
| 10022/11 to 10018/9 (section 7) | 57, 0.9668 | 18, 0.9680 | `mode_box3_left.csv`, `mode_box3_right.csv` |
| 10026/13 to 10022/11 (section 7) | 61, 0.9657 | 19, 0.9526 | `mode_box4_left.csv`, `mode_box4_right.csv` |

A mode counts here if its series at the center has a radius above e m². **Every C^∞ mode from the center to a little
past the cone counts too** (*proved*, Theorem E of [A_all_modes_energy.md](A_all_modes_energy.md)): with Re λ > −0.1 it
is analytic. The theorem needs only C^k with k ≥ k1(D), 1060 at D = 2002.

**Reviewed once**, the first box in [A_all_modes_box_review.md](A_all_modes_box_review.md) (sections 1 to 4 and
`mode_box.py`), the second in [A_all_modes_box2_review.md](A_all_modes_box2_review.md), the third and fourth in
[A_all_modes_box3_review.md](A_all_modes_box3_review.md): no fault found in the argument,
the operator, the fields' error terms or the bounds that changes a count. The pieces of the line Re λ = −0.1 above Im λ
= 3.215 were made after that review, by the same program, and pass the review's own checks (section 5).

[A_all_modes.md](A_all_modes.md) counts the growing modes at D = ∞. [A_all.md](A_all.md) section 7 has the solution for
every real D in a box. This note joins the two: if no mode crosses a line Re λ = a for any D of a box that starts at
D = ∞, the count at D = ∞ holds in the whole box. Code: `solver/inner_conv/mode_box.py`. Notation as in those notes,
e = 1/n = 1/(D − 2), e₁ = e/(1 − e).

## 1. The operator at finite n

Let I f = ½∫₀^u f, H = (1 − e)/(1 + e(2j + 1)) on the power j, and

```math
A_{\lambda,e} = \frac{1+e(2j+1)}{2j+1+\lambda+i\mu\omega},\qquad B_{\lambda,e}:\ u^{j+1}\mapsto\frac{2(j+1)}{2j+2+\lambda+i\mu\omega}\,u^j .
```

A perturbation e^{λτ}h of the solution at n with odd harmonics is a mode exactly when h = K(λ, e)h; those with even
harmonics are those with odd ones at λ + iω. The counts below are counts for odd harmonics, which is all the program
works on (on all harmonics every mode would count twice per period). Here K(λ, e)h = A(G·I d + c·z), where
d and z solve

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
  λ. H itself is not continuous in norm at e = 0 (H_j(e) → 0 as j → ∞ while H_j(0) = 1), but d enters K only through
  I d, and ‖I (H(e) − H(0))‖ ≤ ρe. The other terms with e (Z₁, R₁, e₁uE Y) are O(e) in norm.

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

A piece is λ = l + rx, |x| ≤ 1, with Re l = a, and e = e_c + hy for all real y in [−1, 1] at once. X′ is the exact
inverse of the block of 1 − K̄(λ, e), with K̄ the operator of the fields below on the finite box of powers and harmonics
(the paths that leave the box are added afterwards, section 4), and the identity elsewhere. If every
column of 1 − X′(1 − K) has norm below 1, then X′(1 − K) is invertible, and so is 1 − K, because X′ is a bijection.

**The fields.** The box certificate gives the solution as polynomials in y. The program evaluates the state in ball
arithmetic at K_f = 12 Chebyshev nodes of y, forms c, W, G, Y₁, Z₁, R₁ there, and interpolates them. A field differs
from its polynomial by at most the sum of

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

- *What the first row leaves out.* Cauchy's estimate in x on a larger circle and in y on an ellipse, with the majorant
  of section 4 for ‖K̄‖ there; the energy equation's iteration by its contraction factor; the powers of the fields above
  the ones used; the rounding of float32.
- *The residuals of the second row.* The unknowns are Z and also d and z for each of its columns, so every equation is
  linear in the unknowns with polynomial coefficients. The coefficient of each x^m is formed with products whose main
  part is exact: both factors are split on grids so coarse that every partial sum is a float64 number (`xmul`). What is
  left is bounded with γ_k. Between the nodes of y the residual is a polynomial of known degree; its interpolant is
  bounded by the Lebesgue constant and its aliased orders by the Chebyshev norms of the factors. The program divides
  each residual by a weight v = 1 + e(2j + 1) at a node of y, takes the largest, and multiplies by the Lebesgue constant
  La. With weights that depend on y the factor needed is max_y Σ_n |L_n(y)| v(y_n)/v(y), which is 2.3873 here, and the
  program's La is 2.4228. So the step holds by the 1% margin in La (1.46% to spare) and would not at the Lebesgue
  constant itself (2.3619). The aliasing weight is 1.3h, which covers (2j + 1)h/(|D₁| − r) for r ≤ 0.13, the radius the
  lines were run with (`--rmax=0.13`); the default `--rmax` is 0.2 and the cap 0.29 + Re λ allows r = 0.19, where the
  factor is 1.41, so a run at those radii needs 1.5. The program has 1.3.
- *From residuals to errors.* If B̂Z̄ = (0, 1) + r_Z after d and z are eliminated, then Z − Z̄ = −B̂⁻¹r_Z. The same
  holds for Y, and s has the error |Y|r_Z.

**Columns.** As in [A_all_modes.md](A_all_modes.md) section 3: for e in the block the part of Ke outside the block; for
e outside, that part, ‖X̂K̄e‖ + ‖N X̂K̄e‖/(1 − ν) and Σ_p‖Z_p‖|(s⁻¹q)_p|. Then come the paths that leave the box, the
columns beyond it, and ‖X′A‖ times the change of K when the fields and ω move by their errors.

*Paths that leave the box.* A path from a harmonic |μ| ≥ z with shifts s_i ends at |m| ≥ z − Σ|s_i|. Let T(t) bound the
weight of all paths with Σ|s_i| ≥ t, and χ(m) the largest column of X′A at harmonics ≥ m, which does not increase. The
paths that end in the block weigh at most
```math
\sum_{m\ \text{odd}}^{M}\big(\chi(m)-\chi(m+2)\big)\,T(z-m),\qquad \chi(M+2)=0 .
```
The program's `into` is this sum. A path may leave and return any number of times, because only Σ|s_i| is used.

## 4. The rest of the space

E satisfies d = H(Y₁h + Z₁z + R₁d), so with β ≥ max(1, 2/(2 + σ)), σ = Re l − r, and

```math
q = \tfrac{\beta}{2}\|Z_1\|\|W\| + \|R_1\| < 1,\qquad \|d\| \le d_0\|h\|,\quad d_0 = \frac{\|Y_1\|+\frac{\beta}{\rho}\|Z_1\|\|c\|}{1-q},
```

one has ‖A⁻¹K‖ ≤ β‖c‖²/ρ + d₀(β‖c‖‖W‖ + ρ‖G‖)/2. The same sums over paths, with every shift recorded, give the size
of what shifts the harmonic by more than k or raises the power by more than k (`tails`): the convolutions of the fields'
norms by order. Every column beyond the box is bounded as in [A_all.md](A_all.md) section 3, with the factor 1 + e(2j+1)
of A bounded by its two terms apart.

## 5. Open points

Of the review's repairs, those of the text are made above. Three are not made, and none changes a count:

- `fields` reads no certificate: the radius of the box is typed on its command line, so a field file does not record
  that the certificate's radius covers it. It should read the certificate and compare ω (review, section 4).
- `mode_box.py join` refuses two field files for one line. `mode_path.py` takes them all on its command line and refuses
  a piece of any other file, or a disc wider than 0.13. A field file does not record its center: `fields` should store
  the hash of `poly.json`. The two versions of `mode_box.py`
  (sha256 ac5c21eabd5c and 6fe8b216c208) differ in `fields` alone (review, section 7).
- `nk_box.py margin` was not run on the second field file's box (`nk/box1p`), whose samples come from code older than
  83eee7bdd. On the center of the same box it found a rise of 1.0000313 at the 8 nodes of largest e, of 1.02 allowed
  (`nk/margin1.log`) (review, section 7). [A_all_q_ball.md](A_all_q_ball.md) 5 covers this box: its rise is at most
  1.00094 for every ε the program accepts, given that section's computed ‖W‖/‖Z‖.

**The left line, joined.** `mode_path.py` and the review's `mode_box_review.py cover` both accept the 43 records: they
cover 0 ≤ Im λ ≤ 3.830 without a gap, and ω(e) is at most 3.822136. The two field files belong to centers 8.4e-15 apart,
within the 9.0e-10 where the first box's zero is unique. The review's operator, built from the center alone, gives the
norm of the inverse within 0.23% at 12 points of the new pieces (`norms --J=30`).

    python3 mode_path.py F1.npz F2.npz R1.jsonl R2.jsonl R3.jsonl R4.jsonl --re=-0.1       # exit 0
                                                                       # --mutate=drop, short, hash, bigr: exit 1
    python3 mode_box_review.py cover P1 R1.jsonl ... R4.jsonl --re=-0.1 --fields=F1.npz --cert=data/nk_box1.json \
        --fields2=F2.npz --poly2=P2 --cert2=J2                                     # exit 0; --mutate=drop, far: exit 1

Records, logs and centers: raw folder I361-modebox-mm5 (R1 `first/b1_m01.jsonl`, R2 to R4 `second/b1_m01_top*.jsonl`).

## 6. The second box: D from 10018/9 to 2002

**For 1/2000 ≤ e ≤ 9/10000 the counts are again 3 and 1** (*certified*, spherical perturbations). At e = 1/2000 they are
those of the first box. Lemma 1 holds on any interval of e on which K is continuous, so the counts hold on the whole box
once two things are shown.

1. *The solution at e = 1/2000 is the first box's.* `nk_box_join.py` on the two centers: they are 1.49×10⁻¹⁷ apart in
   the norm of the certificates, whose radii are 6.14×10⁻¹³ and 1.31×10⁻¹⁴, so one ball lies in the other
   (`data/mode_box_joins.csv`).
2. *No mode crosses a line.* The lines Re λ = −0.1 and 1.5 are covered by 53 and 17 pieces, each for every e of the box.

The center is that of the second certificate of [1/2000, 13/10000] (radius 1.31×10⁻¹⁴, `join41.log`), written for the
smaller box. The two polynomials differ by 1.7×10⁻³² (`mode_box2_check.py poly`). The fields are made with the radius
2×10⁻¹⁴, which covers both.

*The program.* The records are from `mode_box.py` with sha256 c69e7c2db6dc. It sums the series of the tails until its
rest is below 10⁻¹⁶, where five terms were summed before: on this box ‖X′A‖ reaches 3.0×10⁷ and five terms are not
enough. The file in main differs from it in one summand, 10⁻¹⁵ added to a factor of the fields' errors. The run's factor
is a bound without it (review, section 1), and with it a column grows by at most 4.1×10⁻⁴.

    python3 mode_path.py F2A.npz a_m01_*.jsonl --re=-0.1       # exit 0; --mutate=drop, short: exit 1
    python3 mode_path.py F2A.npz a_p15.jsonl --re=1.5          # exit 0; --mutate=drop, short: exit 1
    python3 nk_box_join.py data/nk_box1.json BOX1_poly.json BOX2P.json BOX2P_poly.json    # exit 0; --mutate=shift: exit 1

BOX2P.json is the record of `join41.log` as a file: its box, rho and radius. Records and centers: raw folder
I361-modebox2a-mm5.

## 7. The third and fourth boxes: D from 10026/13 to 10018/9

**For 9/10000 ≤ e ≤ 13/10000 the counts are again 3 and 1** (*certified*, spherical perturbations), on the two boxes
[9/10000, 11/10000] and [11/10000, 13/10000]. The argument is section 6's.

1. *The solution is the second box's.* One certificate (radius 1.31×10⁻¹⁴, `join41.log`) covers [1/2000, 13/10000]. Its
   center is written again for each smaller box (`sub_box.py`), and the polynomials differ from it by 2.3×10⁻³² and
   1.5×10⁻³² (`mode_box2_check.py poly`). The fields are made with the radius 2×10⁻¹⁴, which covers both.
2. *No mode crosses a line.* Both lines are covered on both boxes, by 57 + 18 and 61 + 19 pieces, each for every e of
   its box.

The records are from `mode_box.py` with sha256 c69e7c2db6dc, as in section 6, at J = 72 and 84 and M = 31.
`mode_drive.py` chose the radii of the discs. It is not trusted: `mode_path.py` checks what they cover.

**The C^∞ modes.** Theorem E of [A_all_modes_energy.md](A_all_modes_energy.md) holds on these boxes too. Its inputs are
the bounds on c and R₁ of `data/cone_range.csv`, whose second box ends at e = 13/10000, and this count. The one number
that depends on D, the bound on max|c_x|, is 0.165 at the lowest D and must be below 1.

    python3 mode_path.py F2B1.npz lines/b1/*m01*.jsonl --re=-0.1       # exit 0; --mutate=drop, short, hash, bigr: exit 1
    python3 mode_path.py F2B1.npz lines/b1/*p15*.jsonl --re=1.5        # the same; F2B2.npz and lines/b2 for the fourth box
    python3 mode_energy_check.py number                                # exit 0; --mutate=bigm: exit 1

Records, logs, centers and the hashes of the field files: raw folder I361-modebox2b-mm5 of
[choptuik-large-d-raw2](https://github.com/nmoinvaz/choptuik-large-d-raw2).
