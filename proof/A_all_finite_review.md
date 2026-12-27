# Review of the finite-dimension certificate `nk_point.py` (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, as an independent check of the bounds. Status words
as in [AGENTS.md](../AGENTS.md). Reviewed: `solver/inner_conv/nk_point.py` at commit f075b38a (branch
`wip/i361-convergent`, "take nk_point.py's inverse at the final center"; its parent 0c1e23c3 added the file), on a base
of 0948bba47. Method: section 1 was derived from the docstring and `A_all.md` before I read `Matrices`, `Norms` and
`main` (lines 60–171 of the file). I had by accident already seen lines 1–60 (`State`), so the E-equation part of
section 1 was not blind. Probes: `solver/inner_conv/nk_point_probe.py`.

**Note added after the review.** Rows 9 to 11 of section 2 take the float weighted norms as bounds. They are not: the
errors they add carry no weight (finding 1 of [A_all_box_review.md](A_all_box_review.md), mended since by enclosed
norms). The guard of finding 1 below has been added.

## Verdict

**I could not break `nk_point.py` at f075b38a: no bound I tested was exceeded, and nothing I found changes a number.**
The status of the finite-dimension bounds is *numerical evidence* from this check, not *certified*: it is one reviewer's
reading of the code against a derivation (sections 1 and 2) and a set of probes on one family of centres (section 3).

* Every bound has the form the derivation gives (section 2, 23 rows): the contraction of E and its enclosure, Y₁, Z₁,
  R₁, d₀, Op, the sum-of-shifts argument behind `cut`, `high`, `wide` and the ω column, the symmetry for μ < 0, the
  second derivative by Cauchy. Two rows are slack and not proof (findings 1 and 2).
* Against an independent F, F′ in float64 on larger boxes (dual numbers, no use of the formulas d, dZ, dK), no column of
  1 − X′F′ exceeded its bound in 624 planted columns at e = 1/50, 1/500 and 0 (and 10 further planted centres for E),
  nor on a centre at D = 2000 that closes. The largest ratios of exact to bound are 0.9955 to 1.0000 for columns whose
  bound is the sum of the matrix entries (distance of the exact vector from the code's, over what the code adds: 0.003
  at most), 0.934 for `high` (its bound is within 7% of the exact column), 0.999 for the ω column at e = 0 (its bound is
  that tight), 0.988 for E, 0.90 for the enclosure of c, W, Z, G (planted, ε 10⁻⁷), 0.06 for `wide`, 8×10⁻³ for `sup`,
  7×10⁻⁵ for the second derivative.
* The certificate closes at D = 2000 (Z 0.7635, R 1.47×10⁻¹¹, C r 0.081): Δ = 1.649074314 ± 3.1×10⁻¹⁰, with the direct
  solve inside.
* Eight controls fail as they must (exit 1): Z₁ dropped, R₁ with the wrong sign, A_e without e, `rem` = 0 after one
  inner step, E's ε not carried, the reflection of X′ broken, the box matrices rounded to single precision, and `cut` =
  0 at tight boxes; two more of the reference's own equations (e → 1.01e, B without 2(j+1)); and nk_point's
  `--mutate=shift` and `--mutate=inverse` at the closing configuration (both exit 1, as above).
* **Not fine:** `sup` has no guard r2 < ω (finding 1: unsound for ω ≤ 2.5, i.e. D ≲ 10; safe at D ≥ 50), the factor 1.02
  on q is a slack (2), and the driver as committed did not reach a centre that closes in my three runs (3; one line
  fixes it). Findings 4–6 are about error messages and sharpness.
* **What the check shares with the code:** the equations (my F is a transcription of the docstring), checked separately
  against `conv.py`'s undivided equations to 10⁻¹⁰ (the residual probe); numpy and the Fourier product of scipy; nothing
  of python-flint's field arithmetic (the reference is float64, and 200-bit python-flint only for E).


## 1. On paper

Notation as in the docstring: e = 1/n, e₁ = e/(1−e), I = ½∫₀^u, H = diag 1/(1+e₁(2j+2)), A_e = (1+e(2j+1))/(2j+1+iμω),
B: u^{j+1} → 2(j+1)/(2j+2+iμω) u^j, weights ρ^j so that ‖f‖ = Σ|f_{j,μ}| ρ^j, and |(Y, ω)| = ‖Y‖ + |ω|.

**The map.** Z = B(cY), c = exp(IE), P = ½(Y² + e u Z²) and E = H(P + e₁ u E(P−E)) =: Φ(E; Y, ω). The power j of Φ uses
E only at powers < j (c_j uses E_{<j}, Z_j uses c_{≤j+1} and so E_{≤j}, u Z² at j uses Z_{<j}, u E(P−E) at j uses
E_{<j}), so Φ has a unique formal fixed point, and in the ρ-norm a contraction when q < 1 (below). F(Y, ω) = (Y − A_e(c
B(cY)), Y_{0,1} + Y_{0,−1}).

**Contraction of the E equation.** ‖H‖ ≤ 1, ‖u f‖ = ρ‖f‖, ‖B‖ ≤ 1/ρ, ‖I‖ ≤ ρ/2. A change δE gives δc = c·IδE,
δZ = B(W IδE) with W = cY, δP = e u Z δZ and δΦ = H((1+e₁uE) δP + e₁ u(P−2E) δE). So

  DΦ_E δE = H(Z₁ B(W I δE) + R₁ δE),  Z₁ = e u(1+e₁uE)Z,  R₁ = e₁ u(P−2E),

and ‖DΦ_E‖ ≤ q = ½‖Z₁‖‖W‖ + ‖R₁‖. If ‖Φ(Ẽ) − Ẽ‖ ≤ d for a polynomial Ẽ and q < 1 holds on the ball of radius d/(1−q)
around it, the fixed point E* lies in that ball: ‖E* − Ẽ‖ ≤ d/(1−q). Then c* = c̃ exp(I(E*−Ẽ)), so ‖c* − c̃‖ ≤
‖c̃‖(e^{ρε/2} − 1) with ε = d/(1−q); W, Z, P follow by ‖Y‖, 1/ρ and ½eρ(2‖Z‖+δZ)δZ. The inequality "q on the ball ≤ q at
its centre" is not exact: q moves with ε by about e₁ρ(2ε + …), a relative change of 2ε/‖P−2E‖. A slack factor covers it
for ε ≲ 10⁻²‖E‖.

**Derivative along h.** With d = δE:
  d = H(Y₁h + Z₁ dZ + R₁ d), Y₁ = (1+e₁uE)Y,  dZ = B(W I d + c h),  dK = A_e(G I d + c dZ), G = cZ,
and F′h = (h − dK, h_{0,1} + h_{0,−1}). Resolvent: ‖d‖ ≤ d₀‖h‖ with d₀ = (‖Y₁‖ + ‖Z₁‖‖c‖/ρ)/(1−q), the same q.
Then ‖dK‖ ≤ ‖A_e‖·Op‖h‖, Op = ‖c‖²/ρ + d₀(‖c‖‖W‖ + ρ‖G‖)/2.

**Derivative in ω.** ∂_ω of the factor of B is −iμ/(2j+2+iμω) times itself, and of A_e it is −iμ/(2j+1+iμω) times
itself; both have modulus ≤ 1/ω for real ω. With Z′ = (−iμ/(2j+2+iμω))Z, ‖Z′‖ ≤ ‖Z‖/ω:

  d_ω = H(Z₁(Z′ + B(W I d_ω)) + R₁ d_ω), so ‖d_ω‖ ≤ ‖Z₁‖‖Z′‖/(1−q);
  K_ω = A_ω G + A_e(G I d_ω + c Z′ + c B(W I d_ω)), A_ω = (−iμ/(2j+1+iμω))A_e;
  ‖K_ω‖ ≤ A_max‖G‖/ω + A_max·opz·‖Z‖/ω, opz = ‖c‖ + ‖Z₁‖·back/(1−q), back = (‖c‖‖W‖ + ρ‖G‖)/2.

**What a shift costs.** K is a sum of products of fields with the diagonal A_e, B, I, H. A path through the product
terms moves the harmonic by Σ sᵢ where sᵢ is the harmonic of the i-th field factor used; |harmonic of the output − μ| ≤
Σ|sᵢ|. With the weight e^{σ|s|} on every field's harmonic, the same sum for Op in the weighted norms (submultiplicative,
and ‖A_e‖, ‖H‖, ‖B‖, ‖I‖ do not grow: they are diagonal in the harmonic) bounds the mass of all paths with Σ|sᵢ| ≥ s by
e^{−σ s}·Op_σ. That covers an output beyond a box and a middle harmonic beyond it with one bound. The resolvent
(1−q_σ)⁻¹ is in Op_σ with q_σ from the weighted norms; if q_σ ≥ 1 that σ is not allowed. B lowers the power by one and
the integral raises it by one; with x^j weights the same argument gives x^{−k}Op_x with ‖B‖_x ≤ 1/(ρx), ‖I‖_x ≤ ρx/2:
the power never falls by more than 1 along a path, so what leaves a box in the power does not come back.

**Columns j ≥ J+2.** Every output power is ≥ j−1 ≥ J+1 (d ≥ j: Y₁h ≥ j, Z₁ carries a factor u over dZ ≥ j−1; I d ≥ j+1;
dZ ≥ j−1), outside the block, so X′ is the identity there and the ω-row of F′ is not hit. A_e at such a power is ≤
1/(2J+3) + e: **the diagonal does not decay below e**, so ‖Ke‖ ≈ e‖c‖²/ρ at high powers, a floor that needs e < ρ/‖c‖².
The bound (1/(2J+3)+e)(‖c‖²/ρ + d₀·(‖c‖‖W‖+ρ‖G‖)/(2(J+3))) uses ‖I d‖ ≤ ρ‖d‖/(2(J+3)).

**Columns |μ| > M₂, j ≤ J+1.** Let a = (M₂+2−s)ω with shifts of middle and last harmonic ≤ s; A_e B has modulus
(1+et′)(t+1)/(√(t′²+a²)√((t+1)²+a²)) with t′ ≥ t = 2j+1 (c only raises the power), so ≤ (t+1)/(t²+a²) + e ≤ 1/(2a) +
1/a² + e. A_e alone ≤ 1/a + e. The rest moves by more than s: weight A_max (outside the block) or |X′A| (into the block,
which needs a shift of at least M₂+2−M). The term e is crude: for a ≫ t it should be e t/a. It floors the bound at e·Op.

**Complex ball, Cauchy.** On |δY| + |δω| ≤ x with x < ω: B(ω′) and A_e(ω′) expand in δω with coefficient k-th power
bounded by (|δ|/ω)^k times their modulus, so a factor k = 1/(1−x/ω) each (it needs x < ω: the poles). E on the ball: the
majorant of Φ in (δY, δω, δE) around the centre, with c′ = c exp(IδE), ‖c′‖ ≤ ‖c‖e^{ρd/2}, ‖Z′‖ ≤ ‖c′‖‖Y′‖k/ρ: if
step(d) ≤ d for the majorant and its slope is < 1 at d, the fixed point E′ exists on the whole ball and lies within d of
E. Then sup ‖X′A c′B(c′Y′)‖ ≤ |X′A|k²‖c′‖²(‖Y‖+x)/ρ, and for
|x₀′ − x₀| ≤ r the second derivative along a unit h is ≤ 2 sup/(x−r)² (Cauchy on the disc of radius x−r).

## 2. The code, one row per function or bound

"Upper bound?" is the answer after reading the code against section 1. "Probe" names the check of section 3 that tests
it.

| # | function or bound | what it must be | upper bound? | probe |
|---|---|---|---|---|
| 1 | `State.phi`: Φ(E) in ball arithmetic, `diagonal` H with bound 1, `times_u`, `add` | a polynomial of balls plus a norm of what is cut | yes: `cut` puts the dropped powers and harmonics into `.e`; `add`, `*`, `scale` carry `.e` with 1+10⁻¹² | `fields` (E_diff) |
| 2 | `State.__init__` `rigorous`: d = ‖Φ(E)−E‖ (`add(new, E, 1, -1).norm()`), q = 1.02(e₁ρ(‖P−2E‖ + ‖E‖eρ‖Z‖‖W‖/2) + eρ‖Z‖‖W‖/2), ε = d/(1−q) | ‖E*−E‖ ≤ ε | yes for a q taken at E; on the ball of radius ε q can be larger. The factor 1.02 covers it only while 2ε/‖P−2E‖ < 0.02. The `assert q < 0.9 and eps < 1e-3` makes a violation stop, and in every run ε/‖E‖ < 10⁻⁵ | `E` at 200 bits (ratio 0.61–0.99) |
| 3 | `c.e += dc`, `W.e`, `Z.e`, `P.e` after E's error | ‖c*−c‖ ≤ ‖c‖(e^{ρε/2}−1) and its images | yes: those are the bounds of section 1, with 1.01–1.02 | `fields` per field, `--mutate=eps` |
| 4 | `Fld.floats`: float64 midpoints and `up(Σ\|x − float(x)\|) + e` | the norm of what the floats miss | yes (arb sums, `up` rounds outward) | `fields` |
| 5 | `derivative_fields`: Y₁ = (1+e₁uE)Y, Z₁ = e u(1+e₁uE)Z, R₁ = e₁u(P−2E) | the three coefficients of d | yes, and equal to the ones derived in section 1; E's ε is inside through `.e` | `cols` (a wrong Z₁ or R₁ fails), `fields` |
| 6 | `Matrices`: S_Z = B(c·unit), S_Y = H·Y₁·unit, d iteration, V = A_e(G I d + c dZ), the ω column S_Z = (−iμ/(2j+2+iμω))Z and A_ω G | the box of dK for the unit columns j ≤ J+1, 0 < μ ≤ M₂ | it is a float64 *approximation*; the claim is that the rest of the bound covers its distance from the exact column | `cols` dist/slack, `omega`, mutants |
| 7 | `rem` = q/(1−q)·max column ℓ¹ of the last step, 1.001; `m_it ≤ 12` | ‖d* − d_last‖ for the box iteration | yes, if q (taken with `extra=True`) is the box iteration's contraction: it is, the box map is a restriction of the same operator. `rem·back` goes into `err` | `--mutate=rem` |
| 8 | rounding: `g4(k) = 4(k+4)u·1.01`, used as g4·(2 m_it+6)·Op, g4(n+2)·(\|X\|\|V\|) | float64 error of the products | plausible: each product's error is γ_k times a part of Op; the factor 2m_it+6 counts the products (3 per inner step, 5 at the end) with the contraction ≤ 1 between. Not proved here | not testable at 10⁻¹²; `dist` ≪ slack |
| 9 | `Norms`: float sum of \|f\|·weights, ×(1+10⁻⁹) | the weighted norm of the float field | yes | `sig`, `pw` |
| 10 | `Norms`: q, d₀, back, Op, opz | section 1 with the same weights | yes, identical to the derivation (opz = n_c + n_{Z₁}·back/(1−q)) | `cols`, `omega` |
| 11 | `moved(s)` = min_σ Op_σ e^{−σs}, `raised(k)` = min_x Op_x x^{−k} | mass at total shift ≥ s (resp. power ≥ N₁+1) | yes by the sum-of-shifts argument of section 1: it covers an output beyond the box and a middle harmonic beyond it with one factor (no factor 2). q_σ ≥ 1 gives ∞ | tight boxes `--dm=4 --d1=3`, `--mutate=cut` |
| 12 | `cut` = A_max·moved(L_m+1−μ) + \|X′A\|·moved(2L_m+2−μ−M) + a_N·raised(N₁+1−j) | everything the box matrices leave out, for every column j ≤ J+1, 0 < μ ≤ M₂ | yes. The second term is for paths that go beyond L_m and return into the block (shift ≥ (L_m+1−μ)+(L_m+1−M)), the first for all others; a power cannot come back | tight boxes |
| 13 | `err` = \|X′A\|(\|Op_extra − Op_float\| + Op(10⁻¹³ + 2δω/ω + g4(2m_it+6)) + rem·back) | K_exact − K_float in the unweighted norm | yes: Op is the majorant of K in the field norms, so the difference of two Op values bounds the change of K for a change of the fields | `fields`, `cols` |
| 14 | `A_max = 1/√(1+(0.999999ω)²) + e`, `\|X′A\|` = max(A_max, max wt·\|A\|) | sup of \|A_e\| and of the weight of X′ times it | yes: (1+et)/√(t²+μ²ω²) ≤ 1/√(1+ω²) + e for μ ≥ 1 | `cols` |
| 15 | `inverse`: fills columns for μ and −μ by (K[g], conj), averages X with its reflection | X′ commutes with the reflection, so the columns of −μ equal those of μ | yes, if the centre is real (it is made so in `real`) | `cols` (−μ ratio, symmetry diff 10⁻¹⁰) |
| 16 | `R` = Σ col·\|big\|·1.001 + out + AG.e·\|X′\| | \|X′F(x₀)\| | yes: col = column sums of \|X\|·(1+10⁻¹⁰), `out` collects everything outside the block and beyond the centre's box | — |
| 17 | `Zc` = Σ\|H\| + Σ\|V outside the block\| + g4·(col·\|Vin\|) + 10⁻¹⁴ + cut + err | column norm of 1−X′F′ | yes | `cols` |
| 18 | `high` = (1/(2J+3)+e)(n_c²/ρ + d₀·back/(J+3)) + err | columns j ≥ J+2 | yes: output powers ≥ J+1, so no X′. **It cannot be below e·n_c²/ρ**: e < ρ/n_c² is necessary | `high` ratio 0.82–0.94 (the bound is nearly the exact value) |
| 19 | `wide` = min_s[(1/(2a)+1/a²+e)(n_c²/ρ + d₀n_cn_W/2) + (1/a+e)d₀ρn_G/2 + A_max·moved(s) + \|X′A\|·moved(M₂+2−M)] + err, a = (M₂+2−s)ω | columns j ≤ J+1, \|μ\| > M₂ | yes. The term e is crude (it should be et/a); it makes `wide` ≥ e·Op, so M₂ must be large | `wide` ratio ≤ 0.04 |
| 20 | ω column `zw` = Zc[ω] + \|X′A\|opz·lost(Z)/ω + A_max·lost(G)/ω + min_σ[…]hz(σ)opz_σ + a_N min_x[…] + err terms | norm of (1−X′F′)e_ω | yes: the sources Z′, A_ωG are fields of modulus ≤ ‖·‖/ω, and the same shift and power arguments apply to them | `omega` (ratio 0.15–0.999), difference quotient |
| 21 | `sup(r2)`: majorant fixed point step(d) ≤ d with slope < 0.99, then \|X′A\|k²‖c′‖²y/ρ | sup of \|X′A c′B(c′Y′)\| on the complex ball | yes for r2 < ω. **No test r2 < ω**: for r2 > ω it still returns finite numbers (k² with k < 0) | `sup` (ratio ≤ 8×10⁻³), `sup_guard` |
| 22 | C = min_x 2 sup(x)/(x−r)², x > 2r, x ≤ 2.5; r = 2R/max(10⁻³, 1−Z) | the bound of \|X′F″\| on the ball of radius r | yes (Cauchy on the disc of radius x−r), as long as every x tried is < ω: ω ≥ 3.3 here | `second` |
| 23 | closing test left < 0 and Z + C r < 1; Δ = 2π/arb(w, r) | Lemma 2 | yes | nk_point's own `--mutate=shift`, `--mutate=inverse` |

## 3. Probes

`nk_point_probe.py` runs `nk_point.main()` with its locals handed back (the source is patched at the one `return`),
takes the bound used for each unit column, and computes the column independently: F from its definition (E by iteration
to its fixed point, c = exp(IE), Z = B(cY), F = Y − A_e(cZ)) in float64 with FFT products on a box of 30 powers and 30
harmonics more than the code's (N₂ = N₁+30, L₂ = L_m+30), and F′ along h by dual numbers, that is the product rule on
those definitions and not the formulas d, dZ, dK. It shares with the code nothing but numpy and the Fourier transform of
scipy (the code's fields are python-flint balls). Centres are not solutions: a state of `conv.py` (21 harmonics, 46
powers; D = 52, 502, ∞) cut to J = 14, M = 7, multiplied by 0.4, 0.6 or 0.5 and made real, with 5% noise on each
coefficient (`--plant=`); ρ = 41/1024, M₂ = 25, so 208 unit columns j ≤ 15, 0 < μ ≤ 25, each also at −μ.

* **cols**: ‖(1−X′F′)e‖ of the exact column against the bound Zc (the ratio in the table is over the columns whose bound
  is below 1; the columns next to the block have bounds of 10⁶ because ‖X′‖ is 10⁶ at this J, and there the ratio is
  0.99999 because the bound is the matrix sum). **dist/slack** is the more telling number: the ℓ¹ distance of the exact
  vector from the vector the code's matrices give, divided by what the code adds on top of the sum of its matrix entries
  (cut + err + rounding). The claim of rows 11–13 is dist ≤ slack.
* **omega**: the column of ω against `zw`; and F_ω from a difference quotient of F (E solved afresh at ω ± 10⁻⁴) against
  the dual numbers.
* **high, wide**: 40 unit columns j ∈ {J+2, J+3, J+4, J+6, J+10} × μ ∈ {1, 3, 5, 9, 15, 25, 41, M₂+2} against `high`
  (the maximum is always at j = J+2, μ = 1: with Y → 0 the exact value is (1/(2J+3)+e)/ρ·0.987), and 20 columns j ∈ {0,
  1, J, J+1} × μ from M₂+2 to L_m+20 against `wide`.
* **E**: State's E (polynomial of midpoints and ε) against the fixed point at 200 bits, over the first 45 powers (E at
  power j needs only the lower ones): ‖E − E_State‖/ε.
* **fields**: ‖float field − exact field‖ against the claimed error of the field (`mt.err`: the tail, the float
  rounding, E's ε carried through c, W, Z, P, G, Y₁, Z₁, R₁).
* **sup**: ‖X′A c′B(c′Y′)‖ at random points of the complex sphere |δY| + |δω| = x (x = 0.01 … 1; a few coordinates, all
  low ones, or ω alone; E solved afresh) against `sup(x)`.
* **second**: ‖X′F″(h, h)‖ by central differences (step 2·10⁻³, E solved at each point) for 16 unit h against C. Where
  the code's C is infinite (Z > 1), C is taken from its `sup` at r = 10⁻⁶ instead.
* **rounding**: the float64 box matrices against the same code in 80-bit long double, the largest column difference over
  the allowance g4·(2m_it+6)·Op.
* **residual**: F of the reference at the converged states of `conv.py` (a different solver of the same equations in
  their undivided form).

| centre | e | columns | exact/bound (bound < 1) | dist/slack | \|exact(-mu) - exact(mu)\| | omega column | omega quotient diff | high | wide | E | fields | sup | second | rounding |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D52 | 0.02 | 208 | 0.9872 | 0.00312 | 1.02e-10 | 0.1579 | 4.07e-09 | 0.9342 | 0.0000 | 0.9344 | 0.9017 | 0.000491 | 5.34e-07 | 7.74e-07 |
| D502 | 0.002 | 208 | 0.9995 | 0.000211 | 2.69e-10 | 0.9202 | 3.99e-09 | 0.8770 | 0.0000 | 0.9778 | 0.0714 | 0.00522 | 7.16e-05 | 2.37e-07 |
| Dinf | 0 | 208 | 1.0000 | 0.000843 | 1.46e-11 | 0.9998 | 4.09e-09 | 0.9036 | 0.0072 | 0.0000 | 0.8646 | 0.00773 | 0.000193 | 1.49e-06 |

Each ratio is the largest found. Every one is below 1. Two are close to 1 for a reason that is not a defect. E is within
2% of 1 at e = 1/500, because ε = d/(1−q) is d(1+q+…) and q is small, so any ε that bounds d bounds E; at q = 0.4 (e =
1/50, 0.4 times the solution cut at J = 14) the ratio is 0.61. The ω column at e = 0 is 0.9998 because its bound is the
matrix sum plus 10⁻⁵.

Two more planted runs, not in the table: ρ = 24/1024 and 60/1024 at D = 502 (J = 14, M = 7, 100 columns): exit 0, `high`
0.96 and 0.60; and a centre cut from the second solution of `conv.py` (ω = 4.1, 0.25 times it, D = 502, 208 columns):
exit 0, all ratios below 0.81.

**Controls** (the probe exits 1 when a ratio exceeds 1; the mutations are in the code under test, and each run uses D =
52, J = 14, M = 7):

| `--mutate=` | what is broken | exit | the ratio that fires |
|---|---|---|---|
| (none) | | 0 | all ≤ 1 |
| `Z1` | Z₁ set to 0 | 1 | cols 4.4×10³, dist/slack 2.2×10⁴ |
| `R1` | sign of R₁ in `derivative_fields` | 1 | cols 166, dist/slack 300 |
| `Ae` | `Matrices.a` without the e of A_e | 1 | cols 2.7×10⁶, omega 182 |
| `rem` | `rem` = 0 after one inner step | 1 | cols 8.3, dist/slack 14.3 |
| `eps` | E's ε not carried into c, W, Z, P | 1 | fields 1.3×10³ (cols and dist stay below 1: only `fields` sees it) |
| `sym` | columns of −μ without the conjugate and X not symmetrized | 1 | cols for −μ 4.5×10⁶ |
| `round` | V rounded to single precision before the rounding check | 1 | rounding 205 |
| `cut` | `cut` = 0, with tight boxes `--dm=4 --d1=3` | 1 | dist/slack 1.22; the same boxes unmutated give 0.0086 and exit 0 |
| `--residual=1 --mutate=eq` | e → 1.01e in the reference | 1 | residual 8×10⁻³ against 5×10⁻¹⁰ |
| `--residual=1 --mutate=B` | B without its 2(j+1) in the reference | 1 | residual 6 |

The residual check (exit 0 at D = ∞, 502 and 52, with 9×10⁻¹¹, 1.1×10⁻¹⁰ and 5×10⁻¹⁰ over j ≤ 43, |μ| ≤ 9) is the one
that ties the reduced map to the equations of `conv.py`: the two share no code, and `conv.py` solves the undivided
equations.

**A centre of the size the certificate uses.** D = 2000 (e = 1/1998), ρ = 41/1024, block J = 50, M = 27, centre J_c =
90, M_c = 51 (Newton to |F| = 8.7×10⁻²⁷ from the 21-harmonic state), M₂ = 105, d₁ = 16, run with the first state of the
centre iteration iterating E (finding 3). 1429 unknowns, 1976 unit columns, 10.5 minutes.

```
CLOSES: D 2000 J 50 M 27 rho 41/1024: one solution within 1.2e-10 of the centre; Delta = [1.649074314 +/- 3.09e-10]
Z 0.7635 (block 0.159, next to the block 0.7635, j > 51 0.632, |mu| > 105 0.531, w 3.3e-4), R 1.47e-11, C 6.55e8, r 1.24e-10, Z + C r = 0.845
```

The direct solve, 1.64907431374529, lies inside. The probe on this centre (120 random columns of the 1976, 240 on the
centre J_c 60, M_c 45 with M₂ 75 for E and `sup`):

| check | ratio | what it is |
|---|---|---|
| cols | 0.9955 | exact / bound, every column of the 120 has a bound below 1 |
| dist/slack | 9×10⁻⁴ | |
| ω column | 0.0032 | exact 1.05×10⁻⁶ against `zw` 3.3×10⁻⁴ |
| high | 0.818 | |
| wide | 0.060 | |
| fields | 0.134 | |
| second | 2.0×10⁻⁵ | ‖X′F″(h, h)‖ ≤ 1.32×10⁴ for 16 unit h, against C = 6.55×10⁸ |
| E (200 bits, first 45 powers) | 1.7×10⁻⁹ | \|E − E_State\| 1.6×10⁻²⁷ against ε = 9.3×10⁻¹⁹ |
| sup | 9.2×10⁻⁴ | 60 complex points, x from 0.01 to 1, against `sup(x)` of 6×10⁷ to 4×10⁸ |

`nk_point.py`'s own controls on the same configuration (`--mutate=shift`, ω moved by 10⁻⁶, and `--mutate=inverse`, X′
times 2.1): with none, exit 0 (the run above); `shift`, exit 1 (the block and Z are unchanged, R grows from 1.5×10⁻¹¹ to
1.7×10⁻³, r to 1.5×10⁻², and C r to 10⁷); `inverse`, exit 1 (Z = 1.26 from the block and the columns next to it; |X′|
doubles to 4.9×10⁶). Each run took 7 minutes.

## 4. What is wrong, or could be

Numbered for reference. None changes a number: `proof/A_all.md` quotes none at finite D, and the closing run of section
3 is mine.

1. **`sup(r2)` has no test r2 < ω** (latent, a bound that does not hold for ω < 2.5). The complex ball of Cauchy's
   estimate must stay inside |δω| < ω, where A_e(ω′) and B(ω′) have no pole at distance below ω (the poles are at ω′ =
   i(2j+1)/μ). For r2 ≥ ω `sup` returns finite numbers: at D = ∞ with ω = 3.56, `sup(0.9ω) = 2.4×10⁸`,
   `sup(1.1ω) = 3.4×10⁸` and `sup(2ω) = 2.2×10⁷`, not even monotone, where the true supremum is infinite. C takes the
   minimum over x ≤ 2.5, so this matters only if ω ≤ 2.5 (Δ ≥ 2.51, about D ≤ 10). At D = 52 ω is 3.33. A one-line guard
   closes it:
   ```diff
   -        y, k = nY + r2, 1 / (1 - r2 / w0); p = lambda y, z: ...
   +        if r2 >= 0.999 * w0: return np.inf
   +        y, k = nY + r2, 1 / (1 - r2 / w0); p = lambda y, z: ...
   ```
2. **The factor 1.02 in q** (State, `rigorous`) is the only cover for q on the ball of radius ε around E; section 1
   shows q moves by a relative 2ε/‖P−2E‖. Harmless where ε/‖E‖ < 10⁻² (the assert gives ε < 10⁻³; in every run ε/‖E‖ <
   10⁻⁴), but it is a slack and not a bound. The largest E ratio measured is 0.988 (e = 1/500, section 3), which says ε
   is close to d, not that q is close to 1.
3. **The first state of the centre iteration takes E = Y²/2** (`defect(None)` calls `State(..., its=0)` with no `Eh`).
   At finite D that is off by about e‖E‖: at D = 502 |F| starts at 6.7×10⁻² even from a saved centre that had |F| =
   5.5×10⁻⁷, the fixed X (taken at the start) no longer contracts, and the loop ends at 5×10⁻⁷ by its own stop rule
   (`it > 6 and size > last/1.3`). That happened in all three runs I made with the code as it is (from the 21-harmonic
   start at D = 502 twice, and from the centre it had saved). Then R = 4×10⁻³ and nothing closes. With the first state
   iterating E six times (`its=6 if Eh is None else (2 if rig else 0)`: one line, in a private copy) the centre goes to
   4.8×10⁻²⁷ in 12 steps at D = 2000 (J_c 60, M_c 45) and to 8.7×10⁻²⁷ in 17 at J_c 90, M_c 51, and a saved centre can
   be resumed.
4. **`min()` of an empty range** in `wide` when M₂ + 2 − M ≤ 4 (I passed M₂ = 25 with M = 27). Only a usage error; an
   `assert` would say so.
5. **Sharpness**, not soundness. `high` and `wide` cannot go below e·n_c²/ρ and e·Op: `wide` carries `+ e0` for A_e at
   every output power, where for a ≫ t it should be e·t′/a. At D = 502 with M₂ = 85 `wide` was 1.48, at D = 2000 with M₂
   = 105 it is 0.53, while the exact columns reach at most 0.06 of it in every probe. The second derivative is loose by
   5×10⁴: C = 6.6×10⁸ against ‖X′F″(h, h)‖ ≤ 1.3×10⁴ for the 16 unit h tried, and C r decides the closing (R = 3×10⁻¹⁰
   gave C r = 1.8 with Z = 0.76).
6. **Closing is evaluated in floats** (`left < 0 and Z_ + C*r < 1`, no margin). A case within 10⁻¹⁵ of the boundary
   could pass by rounding.

Notes: `proof/A_all.md` and `notes/CONVERGENT_SERIES.md` say nothing about finite D beyond the docstring of
`nk_point.py`, which agrees with section 1 in every formula (Y₁, Z₁, R₁, q, d₀, Op, A_e, B, H). I found nothing wrong in
them.

## 5. What I did not do

* No second implementation of the certificate: the probes check the bounds one column at a time at small J and M and on
  one centre of the size the author uses. A blind second certificate was written afterwards
  ([A_all_box_second.md](A_all_box_second.md), [A_all_second.md](A_all_second.md)).
* The rounding allowance g4·(2m_it+6) is tested (float64 against long double: 10⁻⁶ of the allowance), not derived.
* ω-complex, μ-complex points of the Cauchy estimate are sampled (a few hundred random points), not maximized.
