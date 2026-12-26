# Review of the certified constants of the weighted norm at D 100 (#89, P12)

Under review: [A_far_weighted_cert.md](A_far_weighted_cert.md) and
[far_weighted_cert.py](../solver/inner_conv/far_weighted_cert.py) at c25bfdc09 (raw output: folder I89-farcert-sprite).
Mine: [far_weighted_cert_review.py](../solver/inner_conv/far_weighted_cert_review.py). Status words as in
[AGENTS.md](../AGENTS.md). Ratios are the author's number over mine; no ± is quoted.

## Verdict

**Each constant is *certified* as the note says, on the trust base of its section 5, and no printed digit of its table
is wrong. I found no wrong bound.** I found a defect in CSV rows outside the table (1), a parity K looser than its proof
(2), a gap in the parity argument (3, closed below) and weak controls (4): a planted error in the fields' remainder or
in D2's sums passes `check` and the float64 comparison.

| constant | *certified*? | trusted code beyond Python and python-flint | mine, or author/mine |
|---|---|---|---|
| K, all classes | yes, *proved* | numpy float64 sums of non-negative terms, margin 1e-9; arb ζ | sup 45.16634, 70.05014, 89.95810 (1.0000000) |
| K, parity classes | yes, for pure classes only (3) | the same | sup 31.948, 49.539, 63.615; he proves 32.142, 49.709, 63.761 |
| fields c, W, Z, P, E | yes | integer fixed point (exact); float64 norms, margin 1e-9 | p ≤ 100: \|diff\| ≤ 1.3e-18, inside both radii |
| T, M_s | yes | numpy matrix products on the grid (bound stated) | 1.000000000 (236 constants per center) |
| Lemma C far and near, D1, K Z̃₂ (K all) | yes | formulas in arb | 1.000000000 to 1.000000010 (his round-up) |
| D2 √(CR) | yes | integer fixed point, Banach for dE | 1.000009 to 1.000023 (8 values) |
| K Z̃₂, K parity (CSV rows) | **no**, 0.4 to 0.6 % low (1) | | 0.9936, 0.9949, 0.9957 |

## Findings

Findings 1 and 3 are fixed in the note and the code reviewed here. Finding 2 is left, since those values are proved
upper bounds as they stand, and the note names the gap of finding 4.

| # | rank | where | what | size | digit of the table? |
|---|---|---|---|---|---|
| 1 | wrong | rows `Kpar_Z2_*` | scaled by K′/K, but K enters g(S) by x_ω = S/(Kω) and g″(0) has a K-free part | 0.64, 0.51 % (J 70; J₀ 45, 70), 0.64, 0.43 % (J 90) | CSV only |
| 2 | loose | `region_bound` | counting m with \|m\|₁ ≤ \|n−m\|₁ and doubling needs no middle region (section 1) | parity K′ 31.948, 49.539, 63.615: −0.60, −0.34, −0.23 % | parity row only |
| 3 | gap | note sections 2, 5 | K/√2 holds for pure parity factors only (section 6); "no review has read it", "parity unreviewed" and "Lm" (= ν₁) are out of date | mixed factors need K all | no |
| 4 | weak control | `check` 4, 5, 7, 8; `all` | 4, 5 test a toy value, not the code; 7's margin is 2.9× (68.46 against 23.56), so half of ε_s passes; 8 is tight for `outside` but its inputs carry no remainder, so the cross terms of `fx_mul`, the remainders of shifts and B, and D2's κ′ sums have no control; `all` exits 1 by design | planted errors, section 7 | no |
| 5 | info | `lipschitz` | q 0.715 is 4.6× the norm of dG at the center, 0.157, so σ ≤ 0.19 stems from the Ω-norm bound | none | no |

## 1. K (section 2)

*K1.* For ν ≥ 0 (G is even in μ) S = M + L(π_a) + L(π_b), M = Σ_j cnt(j) G(j)G(ℓ−j) with cnt(j) the trapezoid count of
(p, μ), p+μ = j, and L(π) = Σ_{p≤P} Σ_{d≥1, d≡π} G(p+d)G(ℓ−p+d). The range μ = ν+d maps to L(π_b) by p → P−p, since n−m
has parity π_b. Correct.

*K3.* The split R₁, R₂, rest is right at la = ℓ₀+1, for one class (at most s+1 points of norm s) and for ν < 0
(symmetry). My tail: with s = \|m\|₁, t = \|n−m\|₁, T = Σ_m G(s)((J₀+ℓ)/(J₀+t))⁴, t ≥ max(ℓ−s, s) on {s ≤ t}, the other
half is the same sum by m → n−m. So T ≤ 2 Σ_s c(s)G(s)((J₀+ℓ)/(J₀+max(ℓ−s, s)))⁴, bounded on 5 % intervals with the same
ζ tails. It falls below the sup from ℓ = 1136, 1764, 2265 (25.2 J₀). Exact sums to ℓ ≤ 200 alone give sup 44.40 and K ≤
58.5: the sup sits at ℓ = 291.

| J₀ | my exact sup K, ℓ ≤ ℓ₀ | his | my tail K, all | his | my tail K, parity | his |
|---|---|---|---|---|---|---|
| 45 | 45.166343 at (173, 118) | 45.166343 | 44.14 | 45.085 | 31.479 | 32.142 |
| 70 | 70.050137 at (270, 183) | 70.050136 | 68.80 | 69.930 | 48.911 | 49.709 |
| 90 | 89.958101 at (348, 235) | 89.958093 | 88.35 | 89.805 | 62.734 | 63.761 |

My M is counted, not subtracted; my L is a direct d-sum (D 2500, integral-test rest). Against his tables, every (ℓ ≤
300, P) and class (J₀ 45): 0.9999999958 to 1.0000000315. Against arb sums from the definition (25 points ℓ ≤ 12, 8
larger, all classes): mine above the ball, ratio 1.000000000 to 1.000000017. His M with its margins over my exact finite
sums, every P, at 13 values of ℓ ≤ 1260 (J₀ 45) and 8 values ≤ 1960 (70), ≤ 2520 (90): ≥ 1.000000001. So the 1e-9 margin
covers the subtraction: `merr` = 16(ℓ+10)(ℓ+1)2⁻⁵³ΣP_w exceeds the standard bound of three double cumulative sums, about
(6ℓ²+11ℓ)2⁻⁵³ΣP_w. My tail over my exact T on the intervals inside the exact range: ≥ 1.19, 1.32, 1.39.

## 2. The fields (section 3)

*Ball map.* |FG|_Ω ≤ |F|_Ω|G|_Ω; u, I, B, H have norms τ, τ/2 (1/p ≤ 1), 1/τ, 97/99. c(E) = c(E₀)e^{I(E−E₀)} is exact
and \|e^a − e^b\| ≤ \|a−b\|e^{max(\|a\|,\|b\|)}, so L_z = (\|c̄Y\|/2)e^{aε} (his e^{3aε} is larger), L_p = eτ Z_b L_z,
and G(E₁)−G(E₂) = H[(P₁−P₂) + e₁u((E₁−E₂)(P₁−E₁−E₂) + E₂(P₁−P₂))] gives his q; qε + d ≤ ε iff ε ≥ d/(1−q). Correct.

*Fields again.* Power by power in acb_poly (c from p c_p = Σ k a_k c_{p−k}, no Picard tail), the error of each power in
Σ\|·\|e^{0.2\|μ\|}, the cut of every product tracked. No decay is assumed. J 70, box ±220, p ≤ 100: every coefficient of
c, W, Z, P, E lies inside my radius plus his remainder per coefficient; largest \|diff\| 1.3e-18 (E), my δ at p = 100
8.5e-32. J 90, p ≤ 90, box ±260: the same, \|diff\| ≤ 7.9e-21. My unpacking of the state equals `conv.Conv.unpack`.

## 3. M_s and the grid

(π/N_g)Σ(p+\|μ\|)\|F\| is right: a point of the torus is within π/N_g of a grid point in each angle, and \|∂_φ f\| ≤ Σ
p\|F\|, \|∂_θ f\| ≤ Σ\|μ\|\|F\|. κ is a sup over all real (p, μ) ≥ 0, not the stored box: 4.19 on a 6000² box against
his 6.97 (J₁ 45, σ 0.19); κe ≤ 1.2e-11 moves no digit. My FFT grid (4096²) with the same Lipschitz term gives his T and
M_s: 72 values (6 fields, J₀ 45, 70, σ 0, 0.1, 0.19, j 0, J+1), ratio 1.000000000; local ascent finds sups 0.56 % (Z)
below.

## 4. Lemma C, D1, D2, Z2

I wrote Lemma C from the equations (dP = Yh + e u Z dZ, dE = 𝒟[(1+e₁uE)dP + e₁u(P−2E)dE], dc = c·½∫dE, dZ = B(dc Y + c
h), dΦ = A(dc Z + c dZ)) and got his α (e + 1/(2J+3) far; μ = ±1 near), sg, rh = r sg/(2(jh+1)), k, g, den, x_E, x_c,
x_Z. D1 = √2 Op_σ e^{−σ(ν₁+1−M_b)}: √2 is Cauchy–Schwarz on the two signs of h (orthogonal in ‖·‖_w), and σ and −σ have
one M_s by reality. In mpmath from my M_s: 236 constants per center (M_s, Lemma C, D1 at M_b 13, 33 and five ν₁, K Z̃₂
at S → 0 and 0.01), 1.000000000 to 1.000000010.

*D2.* Φ^abs is monotone (non-negative coefficients). Domination on the real operator: inputs (p′, ν) ∈ {0, 30, 71} ×
{±92, 100, −120} (ν₁ 91), every output: \|dΦ\| exceeds Φ^abs by ≤ 8e-16 of its peak, and the ratio is 1.000000 at s = 0,
ν = ±92 (tight). My float64 recursion (2D FFT, no fixed point), all input powers, J₀ 45 and 70 or 90: √(CR) 0.162075 /
0.162077 (J 70, ν₁ 91), 0.068630 / 0.068631 (147), 0.216819 / 0.216821 (J 90, 91), 0.096907 / 0.096909 (147) (mine /
his); the largest column is p′ = J+1, the largest row p = J. His excess is the remainder terms. My sums do not change
with the box (130 to 150 powers, 70 to 130 shifts); cutting outputs at 100 powers lowers J 90's C by 0.5 %, his "0.4 %"
of float64. κ′ = sup (1+t/J₁)^s e^{−ct} per factor is valid.

## 5. Trust base (section 5), float64 steps

| step | bound | status |
|---|---|---|
| sums of non-negative terms (n ≤ 4e6): K, norms, weights | n·2⁻⁵³ < 5e-10 against margin 1e-9 | proved (standard) |
| `merr` for the subtraction in M | 16(ℓ+10)(ℓ+1)2⁻⁵³ΣP_w | stated; above the standard bound; checked (section 1) |
| grid products (n+6)2⁻⁵³Σ\|a\|\|F\|\|b\|, twiddles 1e-15 | allowance 1e-10 Σ\|F\|, true ≈ 5e-14 Σ\|F\| | stated; margin 2000× |
| `np.exp`, `np.power` weights; q, ε in floats; integer products, shifts, B, exp | margin 1e-9; slack 1 % in ε; floors in `rnd`; exp tail 1e-45 | stated; proved by the slack and the integers |

## 6. Parity (K/√2)

Lemma A with the sums over m of class a and n−m of class b gives ‖fg‖_w ≤ K_ab‖f‖_w‖g‖_w for f in H_a, g in H_b, K_ab² =
sup T_ab ((1, 0) is (0, 1) by m ↔ n−m). The unknown Y has odd μ. By causal induction c, E, P are even and Z odd (every
operator is diagonal in μ; Y² and Z² are even). Every factor of every product in A_far_weighted_lemmas.md section 1 is a
field or a v-dependent quantity of one class, so ‖·‖_* = K′‖·‖_w, K′ = max K_ab, is submultiplicative on those. On mixed
f = f_e + f_o the bound is √2 larger, which is K all. The note lacks the oddness of the unknown space and this
restriction; with them, *proved*.

## 7. Reruns, controls and planted errors

Author's `check` exits 0 (8 ok). Each of `--mutate=tail|twos|lip|sqrt2|hash|diag|eps|outside` exits 1 with one FAIL
line, that of its check ("0.999996787641" for tail, the weakest; "2.29911 ≥ 2.30000" for lip). `verify` exits 0 for both
centers; `k` for J₀ 45, 70, 90 exits 0 with the JSON bit for bit his. Mine exit 0, and each mutation in brackets exits
1: `kball` [noL], `cmpk` [noL], `cmpm` [cmpm], `tailcheck` [tail2], `cmpf` [H], `cmpms` [lip], `bounds` [alpha, z2],
`d2` [noPE], `dom` [mmin], `lip` [lipq], `unpack` [unpack].

Planted copies, outside the repository. (a) `fx_mul` without f.e·\|g\|, g.e·\|f\|, f.e·g.e: Z's remainder falls 40×, ε
16 %; `check` exits 0; `all` exits 1 with the same 69 failures and none of 276 rows differs in 10 digits; my `boxref` (N
75, L 60, his big box as reference) exits 1 (ratio 1.43). (b) D2 without κ′·e in its sums (ν₁ 91, J 70, 25 minutes):
`check` exits 0; `d2csv` exits 0 (C 0.1646929 against float64 0.1646927; √(CR) 0.16296557 for 0.16296715); my `d2box`
(box 100 × 30) exits 1 (C 0.99999). Neither moves a digit of the table: the remainders enter by κe ≤ 1e-11 (M_s) or 1e-5
(D2). They matter for rigor only.

I share with the author the equations (A_all_box_second.md section 1), the lemma statements as I read them,
python-flint, numpy and scipy, and the center files; not his code. Independent: K sums and tail, the fields, the grid,
D2. Not independent: his pickled arrays are my input for T, M_s, D2.
