# Smooth solutions without an echo at every large D

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md); notation of
[NEW_MATH.md](NEW_MATH.md): n = D − 2, r the rate of the scalar, Q = r²/n, N = n/(2(1 − Q)). Proof of 2026-12-25, **read by
nobody but its author so far**. Scripts: `no_echo_large_D.py`, `no_echo_late.py` in `solver/newmath/`.

## Result

**Theorem.** There is a number r₀ such that the following holds for every real D with D − 2 > r₀². Among the solutions
without an echo that are regular at the center and have r₀² ≤ r² < D − 2, those analytic at the light cone form one
sequence, with one member for every large whole number m, at

  N = (D − 2)/2 + m + 3/4 + θ,

and θ → 0 as r → ∞, uniformly in D. So there are infinitely many at each such D, and they pile up at r² = D − 2. At D = ∞
the same holds with r²/2 = m + 3/4 + θ.

*What it does not say.* No value of r₀ is given. Members with r < r₀ are not counted. The order 1/r of θ is numerical.

## Proof

**Step 0. Variables.** Put κ = Q/(1 − Q), λ = r² = nQ, L = N − n/2 = nκ/2 = λ(1 + κ)/2. So L ≥ λ/2 and n/2 ≥ λ/2. With w, ψ of
Theorem 1 let U = (1 + w)²/Q, F = (1 + w)(1 − ψ) = 1 + f, ζ = 1/(1 − U), z = ζ − 1, c = (ζ + κ)/(1 + κ). The plane system is

  (1)  [c(1 + 2ζf) + ζ²f²](2ζz f_ζ − 1 − f) = λz²f.

The center is ζ = 0, the cone ζ = −κ, and the solution lives on −κ < ζ < 0. There it exists and is real, and it is the
only one bounded at ζ = 0 (Theorem 1, step 1). The new variable is

  ω = N ln((ζ + κ)/(1 + κ)) − (n/2) ln ζ,  dω/dζ = Lz/(ζ(ζ + κ)),  arguments in [0, π].

By Schwarz and Christoffel ω maps the upper half plane one to one onto the strip −nπ/2 < Im ω < Lπ without the slit ω ≥ 0.
The tip ω = 0 is ζ = 1. The lower side of the slit is 0 < ζ < 1, the upper side ζ > 1, **the bottom line is −κ < ζ < 0, the
top line ζ < −κ**. The cone is Re ω → −∞, the center Re ω → +∞ below the slit. With

  a₁ = (ln z)_ω,  a₂ = (ln ζ)_ω,  a₃ = (ln(ζ + κ))_ω,  p = (a₁ − a₂)/2,  g = a₁(a₁ − a₃)/4,  f = ph

(1) becomes (checks A1 to A3; p = c/(λz²), 2ζp = a₁, ζ²p²/c = g)

  (2)  h_ω = h/(1 + a₁h + gh²) + 1 + ((5a₁ − a₂)/2 − a₃)h.

λ, κ and n enter only through a₁, a₂, a₃. All three are real on the four boundary lines.

**Step 1. The three functions are small.** *Lemma.* At each point ω ≠ 0 of the closed slit strip |a_i| ≤ 4/d with d = min(|ω|,
πλ/4), and also with d = min(|ω|, πN/2) where Re ω ≤ 0.
*Proof.* Let B be the open disc of radius d around ω. It does not contain the tip. Both channels beside the slit have height
≥ πλ/2 ≥ 2d, and the whole strip has height πN. A disc around a point with Re ω ≤ 0 and radius ≤ |ω| contains no point of the
slit. So B meets at most one of the four boundary lines. Reflect ζ(ω) across that line: ζ is real there, and the part of B
beyond the line is the mirror image of a part of B inside. So ζ(ω) extends to a one-to-one analytic function on B with
values in the two half planes and one of the intervals (−∞, −κ), (−κ, 0), (0, 1), (1, ∞). It omits 0, −κ and 1. By
Koebe's quarter theorem a one-to-one function G ≠ 0 on B has |G′/G| ≤ 4/d at the center. Use G = ζ − 1, ζ, ζ + κ. ∎
*The critical places.* Q near 0 or 1 is κ near 0 or ∞: the bound has no κ, and at κ = 0 only the bottom line is missing (n =
N = ∞). The critical point ζ = 1, where dω/dζ = 0, is the tip: below only |ω| ≥ R is used. The center is Re ω = +∞ in the
lower channel, covered by d ≥ min(|ω|, πλ/4).

**Step 2. Two solutions.** Let R ≥ 128 and λ ≥ 2R. In the slit strip let x = Re ω, y = Im ω and
  Ω_c = {y ≤ −R} ∪ {x + y ≤ −2R} ∪ {lower side, x ≥ R},  Ω_1 = {y ≥ R} ∪ {x − y ≤ −2R} ∪ {upper side strip 0 ≤ y, x ≥ R}.
Put h = −1 + e. Then e_ω = e + b(ω, e), and for |e| ≤ 1/2, d ≥ 128 the lemma gives |b| ≤ 34/d and |∂b/∂e| ≤ 30/d. Solve

  (3)  e(ω) = −∫ e^(ω−s) b(s, e(s)) ds

from ω to +∞: in Ω_1 in the direction 1 + i up to y = R if x < R and y < R, then horizontally; in Ω_c in the mirrored way.
The path stays in the region, d ≥ R on it, |e^(ω−s)| = e^(−t) with t = Re s − x, and |ds| ≤ √2 dt. So the right side is a
contraction on |e| ≤ 1/2 (34√2 < 64, 30√2 < 64). This gives analytic solutions h_c, h_1, that is f_c on Ω_c and f_1 on Ω_1,
with no singular point there. The horizontal paths on boundary lines are real, hence:
- f_c is real on the bottom line. It is bounded at Re ω → +∞, where ζ → 0. So **f_c is the center's solution.**
- f_1 is real on the top line and on the upper side of the slit.

For x ≤ −2R and |y| ≤ |x| also |e| ≤ C/d with d = min(|ω|, πN/2): on the first |x|/2 of the path |s| ≥ |ω|/3, and the rest has
the weight e^(−|x|/2). Here and below C is an absolute number.

**Step 3. What smooth means.** Let X = Lπ + 2R and ω_t = −X + iLπ, on the top line. *The center's solution is analytic at the
cone exactly if f_c(ω_t) is real.* Ω_c contains the whole part x ≤ −X of the strip, a half disc around ζ = −κ, and f_c is
bounded there. If f_c(ω_t) is real, then f_c is real on the top line for x ≤ −X, since (1) is real there. It is also real on
the bottom line. So the reflection f_c(conj ζ) = conj f_c(ζ) makes it single-valued around ζ = −κ, and a bounded
single-valued function is analytic. Conversely an analytic f that is real for ζ > −κ is real for ζ < −κ. Analytic in ζ is
analytic in w and in x (Theorem 1, step 1).

Since f_1 is real on the top line, **f_c(ω_t) is real exactly if δ = f_c − f_1 is real at ω_t.**

**Step 4. The difference along a path.** Go from ω_0 = −2R to −X on the negative axis, then up to ω_t. The path lies in both
regions. By (1) δ_ω = Mδ with (check A4)

  M = p + (1 − g h_c h_1)/(D_c D_1) = 1 + p + 2a₁ + E,  D = 1 + a₁h + gh²,  |E| ≤ C/d².

Here d = min(|ω|, πN/2), so ∫|E||dω| ≤ C/R: the part with |ω| < πN/2 gives C/R, and the rest has length ≤ C(N + R) and gives
C/N ≤ C/R (on the upright piece |ω| ≥ Lπ, so C/L if L < N/2). The main part is exact: ∫(1 + p + 2a₁)dω = [ω + ½ ln(z/ζ) + 2 ln z].
So if δ(ω_0) ≠ 0,

  (4)  arg δ(ω_t) = arg δ(ω_0) + πL + [½ arg(z/ζ) + 2 arg z] + O(1/R),  the bracket from ω_0 to ω_t.

**Step 5. The start.** Keep R fixed and let λ → ∞, κ > 0 being anything. From dω/dζ = (λ/2)z/((1 + z)(1 + z/(1 + κ))) one has
ω = (λ/4)z²(1 + O(z)), with a constant free of κ. So on bounded sets of ω z → 0, a₁ → 1/(2ω), a₂, a₃ → 0, uniformly in κ,
and (2) tends to the equation of

  (T)  f_ω = f/(1 + f)² + (1 + f)/(4ω),  f = h/(4ω).

The solutions e are bounded by 1/2. So a sequence λ → ∞ has a convergent subsequence, whose limit solves (3) for (T), and
that solution is unique. Hence f_c → f₋ and f_1 → f₊ near ω_0, uniformly in κ, with f± the solutions of (T) made as in step 2.
*Lemma.* f₋(ω_0) − f₊(ω_0) is imaginary and not 0.
1. (T) is real and Ω_c is the mirror image of Ω_1. So f₋(ω) = conj f₊(conj ω), and at ω_0 < 0 the difference is −2i Im f₊(ω_0).
2. With x = −1/(4ω), F = 1 + f, (T) is F = 1 + xF²(F + 4xF_x). The formal solution F = Σ c_k x^k has c_0 = 1 and c_k = Σ c_i c_j
   (4l + 1)c_l over i + j + l = k − 1. So c_k ≥ (4k − 3)c_(k−1) > 0, and the series diverges for every x ≠ 0.
3. If Im f₊(ω_0) = 0, then f₋ = f₊ at ω_0, so on the whole overlap. On ω > R both are real and equal to each other by 1. So
   they form one analytic function for |ω| > 3R that tends to 0. Its series in 1/ω converges and solves (T). By 2 that
   is impossible. ∎

So arg δ(ω_0) → ±π/2, with one sign for all R, since Im f₊ has no zero on the negative axis.

**Step 6. The count.** At ω_0 arg z → π/2 and arg ζ → 0; at ω_t both are π. So the bracket in (4) tends to 2π − 5π/4 = 3π/4, and

  arg δ(ω_t)/π = L + 3/4 ± 1/2 + (small) = L + 1/4 − θ mod 1,

with θ continuous in r and D and as small as we like: first take R large, then λ. So the solution is analytic at the cone
exactly if L = m + 3/4 + θ with m whole. At fixed D let r² grow to D − 2: L = nκ/2 grows to ∞ continuously, so L − 3/4 − θ
takes every large whole value. ∎ *(existence)*

**Step 7. Only one for each m.** Fix n and R, and let L be complex, |L′ − L| ≤ 1. Keep the variable ω of the real value L and
use only x ≥ −X. There |ζ + κ| ≥ κ/C, so the change of κ by 2(L′ − L)/n changes ζ + κ by a factor 1 + O(1/L). So (2) keeps its
form up to factors 1 + μ, μ = O(1/L) and analytic: h/(...) gets the factor 1 + μ = dω′/dω, g the factor 1 + O(1/L). Steps 2
to 5 go through with d⁻¹ + L⁻¹ for d⁻¹, and ∫|μ|/d |dω| ≤ C ln(L)/L. So ln δ − ω′ − ½ ln(z/ζ) − 2 ln z at the fixed point ζ(ω_t) is
analytic in L′ and within C/R + o(1) of a constant. By Cauchy's estimate its derivative is ≤ C/R + o(1), so |∂θ/∂L| < 1/2
for r ≥ r₀, and L − 3/4 − θ increases. ∎
