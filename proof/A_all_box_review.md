# Review of the certificate for a box of dimensions (#361)

Under review: sections 6 and 7 of [A_all.md](A_all.md), `solver/inner_conv/nk_fixed.py`, `nk_point.py` and `nk_box.py` at
commit 0df6d88c9.

## Verdict

Pending: the code has not been read yet.

## Section 7, re-derived before the code was opened

| item | verdict | what the code has to satisfy |
|---|---|---|
| interpolation between the nodes, Banach values | right | d below the number of nodes; one B for every column |
| its use on a maximum over columns | right | the set of columns is finite |
| rounded nodes | right | the rounding is of s, not of e |
| 1 − X′F′ and X′F analytic in the ellipse | right, conditions not all stated | \|e′\| \lt 1, Re e′ above −1/(2N₀+1), \|ω(e′) − ω(e_c)\| \lt ω(e_c), one ball for E |
| poles of H and the bound of H̃ | right | |
| \|H̃/H − 1\| | right up to the power N₀ | above N₀ the formula does not apply |
| τ_E, τ, τ_F | right in outline | the derivative's term too |
| the scalar inequality of `grow` | right | the majorant holds every dependence on d |
| \|T_k(s′) − T_k(s)\| ≤ min(2, k²\|s′−s\|) | right | the neighborhoods cover [a, b], ends included |
| weighted norms, factor 2 | right | the moved program runs at radius ρx |
| \|F′\| ≤ 2 + (1+\|e′\|)k·Op′ | right for the Y columns, not shown for the column of ω | a separate bound of F_ω |
| far columns between the nodes | right | norms raised over the whole neighborhood |
| one r for the box | right: both inequalities of Lemma 2 rise with R, Z and C | R, Z, C are suprema |
| phase condition along the center | right: it is linear | the coefficients x̄_k satisfy it |

Proofs of the less obvious ones:

- **Banach values.** For a functional ℓ of norm 1, ℓ∘f obeys the scalar theorem, which gives the tail of the series.
  For Ehlich and Zeller take Re(e^(iφ)ℓ∘p), a real polynomial.
- **Rounded nodes.** p(cos φ) is a trigonometric polynomial of degree d, so |dp/dφ| ≤ d·max|p| (Bernstein). Moving s by δ
  moves φ by at most δ/sin(π/2N) to first order, at most Nδ. So the cosine drops by at most dNδ.
- **grow.** Φ(E+d′, Y′, e′) − E = H̃′[G′ − G] + (H̃′/H − 1)E, where G is Φ before H and E = HG. A majorant with positive
  coefficients bounds G′ − G by its difference, and its derivative in d bounds the Lipschitz constant in the ball. So the
  inequality maps the ball into itself and a slope below 1 contracts it.
- **Cauchy.** (s, t) → K(x + sh + tk) is analytic for |s|, |t| ≤ (r₂−r)/2, so the mixed derivative is at most
  S/((r₂−r)/2)².

## Section 6, what the first review did not cover

| item | verdict |
|---|---|
| Φ′ and q | right |
| the enclosure of E, ‖Φ(E₀) − E₀‖/(1−q) | right if q holds on the whole ball |
| F′h, the column of ω, d₀, β, Op | right |
| the paths' weights σ and x | right |
| paths ending above N₁ cannot return | right: only B lowers the power, by one, and I or Z₁ makes it up before the next B |
| high powers | right |
| high harmonics, with the sharper part in e of 0df6d88c9 | right; `lift` and `beyond` compute the text's formula |
| second derivative, 4S/(r₂−r)² | right if S bounds X′K, or \|X′\| is multiplied in |

The sharper high-harmonics step. A path that ends at power p and rose q = p - j powers carries e·min(1, (2p+1)/x), and
p ≤ J+1+q. For y > 1 and every real q, q ≤ y^q/(e ln y), so the sum over paths is at most
(2J+3)·Op + 2·Op_y/(e ln y). This also holds for q = -1. `lift` is 2·Op_y/(e ln y), `beyond` takes the smaller of it
and Op, with the largest e and the smallest ω that the node serves.

## Findings

1. **The weighted norms of sections 6 are not upper bounds as computed (the proof has a gap).** `Norms(mt, sigma=…)` and
   `Norms(mt, x=…)` sum the float fields with the weight e^(σ|μ|) x^j, and add `mt.err` without the weight.
   `Fld.floats()` defines `mt.err` as a bound in the norm of radius ρ of everything left out: the powers above N, the
   harmonics above L and the tail of exp. Those are the terms the weight enlarges, so the sum does not bound the weighted
   norm of the field.
   - In `nk_point.py` this reaches the paths that leave the box (`cut`), the column of ω (`zw`), the terms
     e^(-σs)·Op_σ of `wide` and `lift`.
   - In `nk_box.py` the far columns use `Exact`, which encloses the moved fields and is right. `cut`, `zw` and `err` still
     use the float sums.

   The fix is to take the chosen σ and x from the float sums and to enclose those norms with `Exact`, moved from
   `nk_box.py` into `nk_point.py`.

## The run of box 1 and the older code

The run in `out-361/nk/box1` (J 60, M 31, 12 centers, 25 samples, box [0, 1/2000]) was made with an older `nk_box.py`,
`nk_point.py` and `nk_fixed.py`. Against 0df6d88c9 they differ in four things.

| difference of the old code | does it weaken the old verdict? |
|---|---|
| `max` where the new code has `top`, which keeps a NaN | no: all stored numbers of the 25 samples are finite |
| `join` does not check that a sample belongs to the run | no: each sample's index, count and own largest column are consistent |
| the high harmonics use the weaker bound in e, (1/x + e) | no: it is a larger upper bound of the same quantity |
| `v != 0` for `v is not Z0` | no: the same values |

The center and the inverse are free choices, so which version made `poly.json` and `X.npy` does not matter. The current
`join`, run on a private copy of the samples with the run tag added, prints the same six lines as `join25.log`: Z 0.7009,
r 6.14e-13, CLOSES. So the old verdict counts exactly as much as a new one would, which is subject to finding 1.
