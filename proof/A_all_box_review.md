# Review of the certificate for a box of dimensions (#361)

Under review: sections 6 and 7 of [A_all.md](A_all.md), `solver/inner_conv/nk_fixed.py`, `nk_point.py` and `nk_box.py`
at commit 0df6d88c9, and the fixes b812a23f7, 8cf68f039, 80f36ba02 and 6efbc32e1.

## Verdict

**Section 7 and the step from the nodes to the box hold. The code had one fault that could change a verdict, and it is
mended.** At 0df6d88c9 the weighted norms of section 6 were float sums, not bounds (finding 1). This reached
`nk_point.py` at every D and `nk_box.py`. So a run made with those norms proves nothing until it is repeated, box 1
included. Box 1's first repeat did not close (last section).

b812a23f7 encloses the norms. It also broke `nk_box.py`, and `nk_point.py` at D = ∞ (findings 7 and 3). 8cf68f039 mends
both.

6efbc32e1 takes findings 2, 4, 5, 6 and 8, and they hold (last section but one). No finding is open. The probes found no
value above a bound.

## Section 7, re-derived before the code was opened

| item | verdict | condition |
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
| \|F′\| ≤ 2 + (1+\|e′\|)k·Op′ | right; the code also bounds the column of ω, which the text leaves out | finding 6 |
| far columns between the nodes | right | norms raised over the whole neighborhood |
| one r for the box | right: both inequalities of Lemma 2 rise with R, Z and C | R, Z, C are suprema |
| phase condition along the center | right: it is linear | the coefficients x̄_k satisfy it |

Proofs of the less obvious ones:

- **Banach values.** For a functional ℓ of norm 1, ℓ∘f obeys the scalar theorem, which gives the tail of the series.
  For Ehlich and Zeller take Re(e^(iφ)ℓ∘p), a real polynomial.
- **Rounded nodes.** p(cos φ) is a trigonometric polynomial of degree d, so |dp/dφ| ≤ d·max|p| (Bernstein). Moving s by
  δ moves φ by at most δ/sin(π/2N) to first order, at most Nδ. So the cosine drops by at most dNδ.
- **grow.** Φ(E+d′, Y′, e′) − E = H̃′[G′ − G] + (H̃′/H − 1)E, where G is Φ before H and E = HG. A majorant with positive
  coefficients bounds G′ − G by its difference, and its derivative in d bounds the Lipschitz constant in the ball. So
  the inequality maps the ball into itself and a slope below 1 contracts it.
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

## The step from the nodes to the box, in the code

| quantity | verdict |
|---|---|
| `sample`: gap, `k2`, `de`, `low` | right: halfway to the neighbors, the ends included, with a margin of 1e-9 |
| `sample`: `w1` and k = 1/(1 − w1/ω) | right: bounds ω(e)/ω(e′) from above over the neighborhood |
| `change`: η = m·de/((1−e)(1+low·(m−1))) | right up to the power N, where H̃ = H |
| `change`: the change of H on E | right: row sums on the box, (1+gH)(1+max η) times the error beyond it |
| `Exact`: the moved fields, their remainders, the factor 2 | right in form; finding 2 |
| `bounds`: `near` enlarges the norms of `high` and `wide` | right; `cut`, `zw` and `err`: finding 1 |
| \|X′(e)A_e\| up to the neighbors | right: \|∂A_e/∂e\| ≤ 1, and X′ changes by at most Σ‖X_k‖min(2, k²·gap) |
| `wide` raised by (XA − XA0)·`moved` | right: the last term of `beyond` is linear in XA |
| τ_E, τ, τ_F | right in form; the added margins of float64 are far above the rounding |
| `ellipse`: t_k, `low`, `high`, the bound of H̃, q, d₀, Op | right |
| `join`: (max + τ + ε)/cos + ε + τ, the best ϱ and d | right: it is the inequality of section 7 applied to the frozen f |
| `join`: C from the raised norms of every sample | right |
| `join`: which samples belong to the run | finding 4 |

A column's bound at a node need not be analytic: it only has to be at least \|f(e_i)\|, so `cut` and `err` inside it do
no harm to the interpolation.

## Probes

`solver/inner_conv/nk_box_probe.py` computes F and F′ in complex128 from the equations, sharing no code with
`nk_point.py` or `nk_box.py`, and divides each value by the bound the certificate would use for it. A ratio above 1
would break it.

On a small box, [0, 1/1000] with J 16, M 9, 6 centers and 9 samples, at 40 real e between the nodes. This box is not
resolved and does not close: its near columns are bounded by 2.8e6. So its ratios against the bounds on the box are
weak.

| class | values | largest ratio |
|---|---|---|
| at a node: near column / z | 108 | 0.999999 |
| at a node: \|X′F\| / R | 9 | 0.984 |
| change of \|Y\| / what `grow` allows | 16 | 0.998 |
| change of \|E\| / what `grow` allows | 16 | 0.435 |
| near column / bound on the box | 1040 | 0.655 |
| \|X′F\| / bound on the box | 40 | 3.0e-7 |
| column j ≥ J+2 / nearest node's `high` | 240 | 0.728 |
| column \|μ\| > M₂ / nearest node's `wide` | 360 | 9.8e-7 |
| rise of the paths / Op_y | 360 | 0.054 |
| part of A_e with e, \|μ\| > M₂ / its bound | 1080 | 0.053 |
| τ, H frozen above 20 to 80 | 180 | 1.5e-12 |
| complex e on five ellipses, \|(1 − X′F′)h\| / B | 1200 | 0.0026 |
| complex e on five ellipses, \|F′h\| / its bound | 1200 | 0.024 |

On box 1 itself, [0, 1/2000] with J 60, M 31, at three nodes, both ends and 20 random e:

| class | values | largest ratio |
|---|---|---|
| at a node: near column / z | 54 | 0.995 |
| near column / bound on the box (0.7009) | 306 | 0.796 |
| column j ≥ J+2 / nearest node's `high` | 100 | 0.825 |
| column \|μ\| > M₂ / nearest node's `wide` | 140 | 0.086 |
| column of ω / its interpolation | 20 | 8.7e-5 |

Nothing is above its bound. These are values at sample points, not suprema.

The small box table is from the code of 80f36ba02, and 0df6d88c9's gives the same values. The box 1 table and the small
box's controls are from 0df6d88c9. The fix changes only how weighted norms are bounded, and the sizing below shows that
it moves them up at the weights in use. The rows are in `solver/inner_conv/data/nk_box_probe.csv`.

One more on box 1 and one at D = 300 (J 66, M 31, center `nk/v3/d300.json`), both with 8cf68f039:

| class | values | largest ratio | control |
|---|---|---|---|
| \|X′F\| in 150 bits / bound on the box (9.17×10⁻¹⁴) | 3 | 0.0047 | `shift`, ω moved by 10⁻¹²: exit 1 |
| column \|μ\| > M₂ at D = 300 / `wide` (0.7328) | 24 | 0.059 | `noidentity`: exit 1 |

The D = 300 test is weak. The largest column found is 0.043, so it would not see a bound too small by a factor below 17.
`--mutate=half` of the box 1 spot test exits 1.

**Controls** on the small box, each of which changes one step of a bound:

| `--mutate=` | what fails | exit |
|---|---|---|
| `cos` | near column against the bound on the box, and against its own interpolation | 1 |
| `gap` | change of \|Y\| against `grow`: ratio 1.996 | 1 |
| `notau` | τ for the column and for X′F | 1 |
| `power` | the part of A_e with e against its bound | 1 |
| `tau` | nothing: it halves only a τ ratio above 0.5, and the largest is 1.5×10⁻¹² | 0 |

So the run says little about τ beyond its sign: the true differences are 12 orders below the bound.

**`Exact` against fields built by the probe,** on one center of the small box, for `Exact`'s own box and for one barely
larger than Y's:

| class | values | largest ratio |
|---|---|---|
| weighted norm / `Exact`'s | 40 | 1.000 |
| distance from the moved state / its remainder | 40 | 0.977 |
| \|(H′ − H)E/H\| / what `change` forms | 8 | 1.000 |

With `--mutate=norem` and `--mutate=nodouble` it exits 1. `Exact` gave no value at σ = 0.5 and 0.85 or at x = 1.7, which
is safe and tests nothing. So this covers σ = 0.2 and x = 1.05 and 1.35. With 6efbc32e1's `nk_point.py` the table is the
same and the controls still exit 1.

**How much the fix moves the bounds,** at the weights `bounds` chose, D = 1000, J 60, M 31, center `nk/v_1000.json`:

| weight | Op, enclosed / float with its error |
|---|---|
| x = 1.2 | 1.000000 |
| x = 1.45 | 1.000000 |
| σ = 0.35 | 1.000000 |
| σ = 0.40 | 1.000229 |
| x = 1.5 | no value from `Exact` |

Z is 0.605939, and `nk/v4/d1000.log` has 0.6059. So at this D the float norms were wrong in principle and by little in
size. `--mutate=unweighted` exits 1.

## Findings

1. **Major. The weighted norms of section 6 are not upper bounds as computed.** `Norms(mt, sigma=…)` and
   `Norms(mt, x=…)` sum the float fields with the weight e^(σ|μ|) x^j, and add `mt.err` without the weight.
   `Fld.floats()` defines `mt.err` as a bound in the norm of radius ρ of everything left out: the powers above N, the
   harmonics above L and the tail of exp. Those are the terms the weight enlarges, so the sum does not bound the
   weighted norm of the field.
   - In `nk_point.py` this reaches the paths that leave the box (`cut`), the column of ω (`zw`), the terms
     e^(-σs)·Op_σ of `wide` and `lift`.
   - In `nk_box.py` the far columns use `Exact`, which encloses the moved fields and is right. `cut`, `zw` and `err`
     still use the float sums.

   Fixed in b812a23f7: the float sums only choose σ and x, and `Exact`, moved into `nk_point.py`, encloses the norms
   used.

2. **Minor. `Exact` drops the remainder of Y.** `F.rows()` returns the integer midpoints, and `Fld.of` of the moved rows
   starts at 0, so the moved state encloses the fields at the midpoints of Y. `Y.e` is small, but the largest weight is
   about e^(0.85·71) or 1.7^130.

   ```diff
   -move = lambda F: (lambda pw, ex: Fld.of([...], F.L))(...)
   +move = lambda F: (lambda pw, ex: Fld.of([...], F.L, F.e * up(pw[-1] * ex[-1]) * (1 + 1e-9)))(...)
   ```

3. **Minor at 0df6d88c9, major after the fix. `Exact` does not run at e = 0.** `State` sets `out` and `eps` only for
   e ≠ 0. A box never samples e = 0. b812a23f7 puts `Exact` on `nk_point.py`'s own path, so D = ∞ stops with
   `AttributeError` (a `State` at e = 0 given to `Exact`, exit 1). Fixed in 8cf68f039, where the same test exits 0.

   ```diff
   -s.memo[sg, x] = n, row, f * (st.out + 2 * st.eps)
   +s.memo[sg, x] = n, row, f * (getattr(st, "out", 0.0) + 2 * getattr(st, "eps", 0.0))
   ```

4. **Minor. The run tag does not identify the run.** `tag()` hashes `poly.json` only. `join` then accepts samples made
   with another `X.npy`, other box options or another version of the code.

   ```diff
   -... hashlib.sha256(open(f"{s.dir}/poly.json", "rb").read()).hexdigest()[:16]]
   +... hashlib.sha256(open(f"{s.dir}/poly.json", "rb").read() + open(f"{s.dir}/X.npy", "rb").read()
   +        + open(__file__, "rb").read() + repr(sorted((k, v) for k, v in kw.items() if k != "mutate")).encode()).hexdigest()[:16]]
   ```

5. **Minor. The edges of the range are printed with 6 digits**, rounded to nearest. For a b that is not a round number
   the printed lower edge of D can be below the proved one.

6. **Text. Section 7 leaves out conditions and one term.** Proposed sentences, after "The bound B on the ellipse":

   > E, the exponential, B and A_e are analytic for e′ in the ellipse when |e′| ≤ 1 there, Re e′ > −1/(2N₀+1),
   > |ω(e′) − ω(e_c)| < ω(e_c), and `grow` gives one ball for E. The bound of |F′| also holds the column of ω,
   > (1+|e′|)k(Op_z·|Z| + |G|)k/ω.

7. **Major. b812a23f7 breaks `nk_box.py`.** Both stop the run; neither can give a wrong verdict. Fixed in 8cf68f039.
   - `nk_box.py inverse` calls `Matrices`, which line 26 no longer imports: `NameError`.
   - `Point.bounds` calls `near` for `far` before it sets `s.exact`, and `nk_box.py`'s `near` reads `p.exact`:
     `AttributeError` at every node.

   ```diff
   -from nk_point import Norms, Point, grow, kw, pack, unpacked
   +from nk_point import Matrices, Norms, Point, grow, kw, pack, unpacked
   ```

8. **Text. Section 6 does not say why the enclosed moved fields are the moved fields.** `State` certifies a fixed point
   of the moved equation. Proposed sentences, after "encloses the moved fields with their remainders":

   > That fixed point is the moved E. Φ commutes with the change of variables, so from one polynomial the iterates in
   > the two frames are images of each other. Both converge, and convergence in l¹ is convergence of each coefficient.

   This needs the polynomial to lie in both balls of contraction. It does to within rounding; the program does not check
   it.

## The fix, b812a23f7, 8cf68f039 and 80f36ba02

**The fix is right.** Every weighted norm used as a bound now comes from `Exact`, and a weight with no enclosure gives
an infinite bound. 80f36ba02 changes only which weight is asked for: the next lower one that has an enclosure. A minimum
of upper bounds is an upper bound, so no bound changes. Finding 2 was left in `Exact`; 6efbc32e1 mends it.

The probe tests `Exact` at σ = 0.2 and x = 1.05 and 1.35, and `nk_weight_check.py` at more weights, up to where `Exact`
gives a value. No test covers a weight where it gives none.

Every float norm and float sum that is left in `bounds`, `nk_point.main` and `nk_box.sample`:

| norm or sum | used as | verdict |
|---|---|---|
| `sig`, `pw`, `sigf`, `lift`, \|Z\| in the column of ω | bound | enclosed now |
| `fs`, `fx`; `good` in the τ of `sample` | the choice of σ and x | no bound needed |
| `b0` | the middle of `err` and `zw` | right: each use adds `big_.op − b0.op` or `mt.err` |
| `big_`, `far`, the norms given to `curvature` | bound at weight 1 | right: `mt.err` is in that norm |
| `lost` in `zw` | the stored part of Z and G outside the box | right: the next line adds `mt.err`, with no smaller factor |
| `normY`, `nX`, `aw` | moduli of the center and of X′ | right: margins of 1e-12 and 1e-9 |

A large weight can overflow inside a moved `State` (my `Exact` probe prints the warnings). This is safe. The error
becomes NaN, every test `q < 1` is then false, and the bound is infinite or NaN, which does not close.

`nk_weight_check.py` at 8cf68f039, on the D = 1000 center `nk/v_1000.json`, exits 0: `Exact` is below the lower value at
none of the 6 weights where it gives one, and gives none at σ = 0.45 and x = 1.5. With `--mutate=unweighted` it exits 1.
The float norm with its unweighted error is below the true norm at 6 of the 8 weights here, by 3.1% at σ = 0.45. Section
6 of A_all.md says 5 of 8. The sixth is x = 1.2, by 9×10⁻⁹, so the count depends on the center.

## Findings 2, 4, 5, 6 and 8 at 6efbc32e1

| finding | the change | verdict |
|---|---|---|
| 2 | the moved `Y` carries `Y.e` times the largest weight, x^N e^(σL) | right: `Y` is a polynomial inside its box, so `Y.e` is rounding there |
| 4 | the tag hashes the options but `mutate`, `poly.json`, `X.npy` and the three programs | right: mutated samples have their own file names |
| 5 | the edges of the range are printed as fractions | right |
| 6 | section 7 states the conditions and the column of ω | agrees with `ellipse` and `change`; \|e′\| is at most `high` |
| 8 | the coefficient of u^j in E follows from those of lower powers | right, and better than what I proposed: it needs no contraction |

On the small box the whole run of 6efbc32e1's `nk_box.py` goes through and `join` reaches a verdict. A join with another
`--tol`, and one with an `X.npy` changed in one entry, say that a sample belongs to another run (exit 1).

So samples made by older code, box 1's and box 1b's among them, are refused by this `join`. Join them with their own
code.

## The run of box 1 and the older code

The run in `out-361/nk/box1` (J 60, M 31, 12 centers, 25 samples, box [0, 1/2000]) was made with an older `nk_box.py`,
`nk_point.py` and `nk_fixed.py`. Against 0df6d88c9 they differ in four things.

| difference of the old code | does it weaken the old verdict? |
|---|---|
| `max` where the new code has `top`, which keeps a NaN | no: all stored numbers of the 25 samples are finite |
| `join` does not check that a sample belongs to the run | no: each sample's index, count and own largest column are consistent |
| the high harmonics use the weaker bound in e, (1/x + e) | no: it is a larger upper bound of the same quantity |
| `v != 0` for `v is not Z0` | no: the same values |

The center and the inverse are free choices, so which version made `poly.json` and `X.npy` does not matter. The `join`
of 80f36ba02, run on a private copy of the samples with the run tag added, prints the same five lines as `join25.log`
(exit 0): Z 0.7009, r 6.14e-13, CLOSES. So the old verdict counts exactly as much as a new one would, which is subject
to finding 1.

The repeat in `nk/box1b` does not close: `join25.log` says that a sample is not finite or belongs to another run. The
logs of nodes 18 to 24 of 25, those of largest D, say `near columns inf`. Its code, `boxcode6`, has 8cf68f039's
`nk_point.py` and `nk_box.py`, without 80f36ba02's step down to a weight that has an enclosure. So box 1 does need
80f36ba02. `nk/box1c` repeats it with 6efbc32e1's code. Its nodes 18 and 24 are finite; it had not finished when this
was written.
