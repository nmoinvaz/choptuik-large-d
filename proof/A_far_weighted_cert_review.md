# Review of the certified constants of the weighted norm at D 100 (#89, P12)

Under review: [A_far_weighted_cert.md](A_far_weighted_cert.md),
[far_weighted_cert.py](../solver/inner_conv/far_weighted_cert.py) (sha256 b83f708c5cdf...) and its raw output (folder
I89-farcert-sprite) at c25bfdc09. My program is
[far_weighted_cert_review.py](../solver/inner_conv/far_weighted_cert_review.py). Status words as in
[AGENTS.md](../AGENTS.md). Every ratio below is mine over or under the author's number; no ± is quoted.

## Verdict

**Each constant is *certified* as the note says, for the trust base of its section 5, and no printed digit of its table
is wrong. I found no wrong bound.** I found a defect in rows outside the table (1), a looser parity K than the proof
gives (2), a gap in the parity argument (3, closed below), and weak controls: a planted error in the fields' remainder
or in D2's sums passes `check` and the float64 comparison (4).

| constant | *certified*? | trusted code beyond Python and python-flint | my value or ratio (author/mine) |
|---|---|---|---|
| K, all classes | yes, *proved* | numpy float64 sums of non-negative terms, margin 1e-9; arb ζ | sup 45.16634, 70.05014, 89.95810 (1.0000000) |
| K, parity classes | yes, for pure classes only (finding 3) | the same | sup 31.948, 49.539, 63.615; he proves 32.142, 49.709, 63.761 |
| fields (c, W, Z, P, E) | yes | fixed-point integers (exact); float64 norms with margin 1e-9 | p ≤ 100 (J 70): \|diff\| ≤ 1.3e-18, inside both radii |
| T, M_s | yes | numpy matrix products for the grid (error bound stated) | 1.000000000 (236 constants per center) |
| Lemma C far, near; D1 | yes | formulas in arb | 1.000000000 to 1.000000010 (his 9-digit round-up) |
| D2 √(CR) | yes | fixed-point integers, Banach for dE | 1.000009 to 1.000023 (8 values) |
| K Z̃₂ (K all) | yes | arb | 1.000000000 (4 values per center) |
| K Z̃₂ (K parity rows of the CSV) | **no**: 0.4 to 0.6 % low (finding 1) | | 0.9936, 0.9949, 0.9957 (author/mine) |

## Findings

| # | rank | where | what | size | digit of the table? |
|---|---|---|---|---|---|
| 1 | wrong | `bounds_main`, rows `Kpar_Z2_*` | scaled by K′/K; K enters g(S) through x_ω = S/(Kω), and the term of g″(0) in 1/K is K-free | 0.64 and 0.51 % low (J 70, J₀ 45, 70), 0.64 and 0.43 % (J 90) | no (table quotes K all); CSV rows |
| 2 | loose | `region_bound`, parity tail | the middle region (16 Σ c G) is not needed: counting m with \|m\|₁ ≤ \|n−m\|₁ and doubling gives a tail below the sup | parity K′ may be 31.948, 49.539, 63.615: −0.60, −0.34, −0.23 % | row "K (parity class)" only |
| 3 | gap | note sections 2, 5 | K/√2 holds for products of *pure* parity factors only (section "Parity" below) | mixed factors need K all | no |
| 4 | weak control | `check` 4, 5, 7, 8; `all` | 4 and 5 test a toy value, not the code; 7's margin is 2.9× (68.46 against 23.56), so half of ε_s passes; 8 sees only the total loss of `outside`; the cross terms of `fx_mul`, the remainders of shifts and B, and D2's κ′ sums have no control; `all` exits 1 by design, so a new failing row shows only in a diff | planted errors below | no |
| 5 | info | `lipschitz` | q 0.715 is 4.6× the measured norm of dG at the center, 0.157; L_z carries e^{3aε} where e^{aε} suffices (no effect) | σ ≤ 0.19 stems from the Ω-norm bound | no |
| 6 | wording | note section 4, 5 | "Lm" is ν₁ in the D1 rows; the note says no review has read it and the parity argument is unreviewed | | no |

## 1. K (section 2)

*K1 rederived.* For ν ≥ 0 (reflection μ → −μ, both G even in μ) the three ranges of μ give S = M + L(π_a) + L(π_b), with
M = Σ_j cnt(j) G(j)G(ℓ−j), cnt(j) the points (p, μ) of the trapezoid with p+μ = j, and L(π) = Σ_{p≤P} Σ_{d≥1, d≡π}
G(p+d)G(ℓ−p+d). The third range (μ = ν+d) maps to L(π_b) by p → P−p, and d ≡ π_b because n−m has that parity. Correct.

*K3 rederived, and a different tail.* The split R₁, R₂, rest is right at la = ℓ₀+1, for one class (counts s+1: μ = ±k
with k ≡ π, at most s+1 points of norm s) and for ν < 0 (symmetry). My argument: T(n) = Σ_m G(s)((J₀+ℓ)/(J₀+t))⁴ with s
= \|m\|₁, t = \|n−m\|₁ and t ≥ max(ℓ−s, s) on {s ≤ t}; the other half is the same sum by m → n−m. So T ≤ 2 Σ_s c(s) G(s)
((J₀+ℓ)/(J₀+max(ℓ−s, s)))⁴, with the same ζ tails.

| J₀ | my exact sup K (ℓ ≤ ℓ₀) | his | my tail K, all (ℓ > ℓ₀) | his | my tail K, parity | his |
|---|---|---|---|---|---|---|
| 45 | 45.166343 at (173, 118) | 45.166343 | 44.14 | 45.085 | 31.479 | 32.142 |
| 70 | 70.050137 at (270, 183) | 70.050136 | 68.80 | 69.930 | 48.911 | 49.709 |
| 90 | 89.958101 at (348, 235) | 89.958093 | 88.35 | 89.805 | 62.734 | 63.761 |

My sums count M by cnt(j) and L by direct d-sums (D 2500, integral-test rest): no subtraction anywhere. Against his
tables over every (ℓ ≤ 300, P) and class (J₀ 45): author/mine 0.9999999958 to 1.0000000315. Against arb sums from the
definition (25 points with ℓ ≤ 12 and 8 larger ones, all classes): mine above the ball, ratio 1.0000000000 to
1.000000017. His M with margins against my exact finite sums, every P, ℓ up to 1260 (J₀ 45), 1960 (70), 2520 (90) at 13
or 8 values of ℓ: ratio ≥ 1.000000001000. So the margin 1e-9 covers the difference of the cumulative sums: the absolute
term `merr` = 16(ℓ+10)(ℓ+1)·2⁻⁵³ΣP_w exceeds the standard bound of three double cumulative sums, about
(6ℓ²+11ℓ)·2⁻⁵³ΣP_w. My tail against my exact T on 5 % intervals inside the exact range: bound/exact ≥ 1.19 (J₀ 45), 1.32
(70), 1.39 (90).

## 2. The fields (section 3)

*Ball map rederived.* |FG|_Ω ≤ |F|_Ω|G|_Ω; u, I, B, H have norms τ, τ/2, 1/τ, 97/99, with I of norm τ/2 because 1/p ≤ 1.
c(E) = c(E₀) e^{I(E−E₀)} is exact, and e^a − e^b = (a−b)∫e^{b+t(a−b)}dt gives \|e^a − e^b\| ≤ \|a−b\|
e^{max(\|a\|,\|b\|)}. Then L_z = (\|c̄Y\|/2)e^{aε} (his e^{3aε} is larger), L_p = eτ Z_b L_z, and G(E₁)−G(E₂) =
H[(P₁−P₂) + e₁u((E₁−E₂)(P₁−E₁−E₂) + E₂(P₁−P₂))] gives his q. Self-map: qε + d ≤ ε iff ε ≥ d/(1−q). Correct. The
derivative of G at the center on single coefficients (an ℓ¹ operator norm is the largest image of a coefficient) is
0.157 against his q 0.715 (finding 5).

*Fields enclosed again.* Power by power in acb_poly (c from p c_p = Σ k a_k c_{p−k}, no Picard tail), with the error of
each power in Σ\|·\|e^{0.2\|μ\|} and the box cut tracked per product. No decay is assumed. J 70, box ±220: every
coefficient of c, W, Z, P, E for p ≤ 100 lies inside the sum of my radius and his remainder per coefficient; largest
\|diff\| 1.3e-18 (E), ratio to the radii ≤ 3.9e-5, my δ at p = 100 8.5e-32. J 90, p ≤ 90 (box ±260): overlap too,
largest \|diff\| 7.9e-21 (E), my δ at p = 90 6.4e-43. `--mutate=H` (H symbol × 1.000001) gives NO OVERLAP. My unpacking
of the state equals `conv.Conv.unpack` to 7e-60 (ball rounding). Beyond p = 100 the pickled Σ\|F\| is ≤ 2e-21 (Z).

## 3. M_s and the grid

(π/N_g)Σ(p+\|μ\|)\|F\| is right: a point of the torus is within π/N_g of a grid point in each angle, and \|∂_φ f\| ≤ Σ
p\|F\|, \|∂_θ f\| ≤ Σ\|μ\|\|F\|. κ is a supremum over every real (p, μ) ≥ 0 (a product of two sups, since 1 + a + b ≤
(1+a)(1+b)), not over the stored box; I got 4.19 on a 6000² box against his 6.97 at J₁ 45, σ 0.19. κ e ≤ 1.2e-11: no
digit depends on it. My FFT grid (Ng 4096) plus the same Lipschitz term gives his T and M_s for 6 fields × J₀ {45, 70} ×
σ {0, 0.1, 0.19} × j {0, J+1}: 72 values, ratio 1.000000000 (J 70); local ascent finds sups 0.56 % (Z) below the bound.
`--mutate=lip` makes my bound fall under the ascent.

## 4. Lemma C, D1, D2, Z2

I wrote Lemma C from the equations (dP = Yh + e u Z dZ, dE = 𝒟[(1+e₁uE)dP + e₁u(P−2E)dE], dc = c·½∫dE, dZ = B(dc Y + c
h), dΦ = A(dc Z + c dZ)), not from the code, and got his α (e + 1/(2J+3) far; μ = ±1 near), sg, rh = r sg/(2(jh+1)), k,
g, den, x_E, x_c, x_Z. D1 = √2 Op_σ e^{−σ(ν₁+1−M_b)}: √2 is Cauchy–Schwarz on the two signs of h, which are orthogonal
in ‖·‖_w; the strip of −σ has the same M_s by reality. Recomputed in mpmath from my M_s: 236 constants per center (M_s,
Lemma C far and near, D1 at M_b 13, 33 and five ν₁, K Z̃₂), author/mine 1.000000000 to 1.000000010 (J 70 and J 90).

*D2.* Φ^abs is monotone (non-negative coefficients). Domination checked on the real operator: inputs (p′, ν) ∈ {0, 30,
71} × {±92, 100, −120} (ν₁ 91), every output: excess of \|dΦ\| over Φ^abs ≤ 8e-16 of the peak, ratio 1.000000 at s = 0,
ν = ±92 (tight). `--mutate=mmin` (ν₁ + 12) gives 0.27. My Picard recursion in float64 (2D FFT, no fixed point):

| center, ν₁ | my √(CR) (J₀ 70 or 90) | his | largest column p′ | largest row p |
|---|---|---|---|---|
| J 70, 91 | 0.162075 | 0.162077 | 71 | 70 |
| J 70, 147 | 0.068630 | 0.068631 | 71 | 70 |
| J 90, 91 | 0.216819 | 0.216821 | 91 | 90 |
| J 90, 147 | 0.096907 | 0.096909 | 91 | 90 |

All 71 or 92 input powers, J₀ 45 as well. His excess, 1e-5 relative, is the remainder terms. Outside his box (p ≤ J+60,
\|s\| ≤ 70) is the remainder: my sums do not change with the box (130 to 150 powers, 70 to 130 shifts); cutting the
outputs at 100 powers lowers J 90's C by 0.5 %, which is his "0.4 %" of float64. κ′ = sup (1+t/J₁)^s e^{−ct} per factor
is valid.

## 5. Trust base (section 5), float64 steps

| step | bound | status |
|---|---|---|
| sums of non-negative terms (n ≤ 4e6): K, norms, weights | n·2⁻⁵³ < 5e-10 against margin 1e-9 | proved (standard bound) |
| `merr` for the subtraction in M | 16(ℓ+10)(ℓ+1)2⁻⁵³ΣP_w | stated; the standard bound is (6ℓ²+11ℓ)2⁻⁵³ΣP_w, below it; checked at the ℓ of section 1 |
| grid products: (n+6)2⁻⁵³Σ\|a\|\|F\|\|b\|, twiddles 1e-15 | allowance 1e-10 Σ\|F\|; true size ≈ 5e-14 Σ\|F\| | stated; margin 2000× |
| `np.exp`, `np.power` weights | inside the 1e-9 margin | stated |
| `lipschitz`, q and ε in floats | slack 1 % in ε (1.01 d/(1−q₀)) | proved by the slack |
| fixed-point products, shifts, B, exp | integers; floors in `rnd`; tail of exp 1e-45 | proved |

## Parity (K/√2): the argument

Lemma A restricted to m of class a and n−m of class b is the same two lines with the sums over those m, so ‖fg‖_w ≤ K_ab
‖f‖_w ‖g‖_w for f in H_a, g in H_b, with K_ab² = sup T_ab (the code's three classes; (1, 0) is (0, 1) with m ↔ n−m). Y
has odd μ and the unknown space is odd. By causal induction c, E, P are even and Z odd (every operator is diagonal in μ,
and Y², Z² are even). Every factor of every product in the table of A_far_weighted_lemmas.md section 1 is a field, a
difference of a field, or a v-dependent quantity of the same class, so ‖·‖_* = K′‖·‖_w with K′ = max K_ab is
submultiplicative on those elements. It is not on mixed elements: for f = f_e + f_o the bound is √2 times larger, which
is K all. Missing in the note: the oddness of the unknown space and this restriction. With it, *proved*.

## 6. Reruns and my controls

Author's `check` exits 0 (8 ok); `--mutate=tail|twos|lip|sqrt2|hash|diag|eps|outside` each exit 1 with one FAIL line,
that of its check ("smallest ratio 0.999996787641", "2.29911 ≥ 2.30000" for lip and so on; tail is the weakest, 3e-6).
`verify` exits 0 for both centers. `k` for J₀ 45, 70, 90 exits 0, JSON bit for bit his. Mine (exit 0; the mutation in
brackets exits 1): `k`, `kball` [noL], `cmpk` [noL], `cmpm` [cmpm], `tailcheck` [tail2], `cmpf` [H], `cmpms` [lip],
`bounds` [alpha, z2], `d2` [noPE], `dom` [mmin], `lip` [lipq], `unpack` [unpack]. Planted copies (outside the
repository): (a) `fx_mul` without the cross terms f.e·\|g\|, g.e·\|f\|, f.e·g.e: Z's remainder falls 40×; `check` exits
0, `all` exits 1 with the same 69 failures and 0 of 276 rows differ in 10 digits; my `boxref` (N 75, L 60 against his
big box) exits 1 (ratio 1.43). (b) D2 without κ′·e in its sums: `check` exits 0; PLANT2; my `d2box` (box 100 × 30) exits
1 (C 0.99999).
