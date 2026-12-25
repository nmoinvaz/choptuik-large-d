# Smooth solutions without an echo at every large D

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md);
notation of [NEW_MATH.md](NEW_MATH.md): n = D − 2, r the rate of the scalar, Q = r²/n, N = n/(2(1 − Q)). Proofs of
2026-12-25; the coordinator session has read that of Theorem A. Scripts: `no_echo_large_D.py`, `no_echo_late.py` in
`solver/newmath/`.

## Results

**Theorem A (proved by hand below).** There is a number r₀ such that for every real D with D − 2 > r₀² the following
holds. Among the solutions without an echo that are regular at the center and have r₀² ≤ r² < D − 2, those analytic at
the light cone form one sequence, with exactly one member for every large whole number m, at **N = (D − 2)/2 + m + 3/4 +
θ**, and θ → 0 as r → ∞, uniformly in D. So there are infinitely many at each such D, and they pile up at r² = D − 2. At
D = ∞ the same holds with r²/2 = m + 3/4 + θ.

**Theorem B (proved by hand below).** There are infinitely many members at every real D > 3 outside a finite set of D.
The set lies among the zeros of the late constant S(n) of Theorem 2. Numerically it is empty.

*By hand:* both theorems and the second route, from Theorem 1 (steps 1 to 3), the Schwarz-Christoffel map, Koebe's
quarter theorem and the reflection principle (textbook results). The script checks the algebra. *Numerical only:* the
size of θ, about b(1 − Q/2)/r with b = 0.91026, the empty exceptional set of B, and the section Tests. Analytic and
smooth mean the same here: a solution that is not analytic at the cone has a term |distance|^N or distance^N ln there
(Theorem 1, steps 2 and 3).

*Gaps, the most serious first.* (1) Nobody outside the project has read this. Theorem B and the second route have had no
reader at all. (2) No value of r₀ is given, so A says nothing about any one D, and B leaves its finite set open. (3) In
A, members with r < r₀ are not counted. (4) Christodoulou's two papers were not read in the original, and no citation
index was searched.

## Proof of Theorem A

**Step 0. Variables.** Put κ = Q/(1 − Q), λ = r² = nQ, L = N − n/2 = nκ/2 = λ(1 + κ)/2. So L ≥ λ/2 and n/2 ≥ λ/2. With
w, ψ of Theorem 1 let U = (1 + w)²/Q, F = (1 + w)(1 − ψ) = 1 + f, ζ = 1/(1 − U), z = ζ − 1, c = (ζ + κ)/(1 + κ). The
plane system is **(1)  [c(1 + 2ζf) + ζ²f²](2ζz f_ζ − 1 − f) = λz²f.** The center is ζ = 0, the cone ζ = −κ, and the
solution lives on −κ < ζ < 0, where it exists and is real (Theorem 1, step 1). It is the only one bounded at ζ = 0: the
difference of two bounded ones grows like |ζ|^(−(n+1)/2). The new variable is **ω = N ln((ζ + κ)/(1 + κ)) − (n/2) ln ζ,
dω/dζ = Lz/(ζ(ζ + κ)),  arguments in [0, π].** It is a Schwarz-Christoffel map of the upper half plane, one to one onto
the strip −nπ/2 < Im ω < Lπ without the slit ω ≥ 0. The slit's tip ω = 0 is ζ = 1, its lower side 0 < ζ < 1, its upper
side ζ > 1. **The bottom line is −κ < ζ < 0, the top line ζ < −κ.** The cone is Re ω → −∞, the center is Re ω → +∞ below
the slit. With **a₁ = (ln z)_ω,  a₂ = (ln ζ)_ω,  a₃ = (ln(ζ + κ))_ω,  p = (a₁ − a₂)/2,  g = a₁(a₁ − a₃)/4,  f = ph** one
has p = c/(λz²), 2ζp = a₁, ζ²p²/c = g, and (1) becomes (checks A1 to A3) **(2)  h_ω = h/(1 + a₁h + gh²) + 1 + ((5a₁ −
a₂)/2 − a₃)h.** λ, κ and n enter only through a₁, a₂, a₃, which are real on the four boundary lines.

**Step 1. The three functions are small.** *Lemma 1.* At each point ω ≠ 0 of the closed slit strip |a_i| ≤ 4/d with d =
min(|ω|, πλ/4), and where Re ω ≤ 0 also with d = min(|ω|, πN/2). *Proof.* Let B be the open disc of radius d around ω.
It does not contain the tip. The channels above and below the slit have heights Lπ, nπ/2 ≥ πλ/2 ≥ 2d in the first case,
and the whole strip has height πN ≥ 2d in the second. A disc around a point with Re ω ≤ 0 and radius ≤ |ω| contains no
point of the slit. So B meets at most one of the four boundary lines. Reflect ζ(ω) across that line: ζ is real there,
and the part of B beyond the line is the mirror image of a part of B inside. So ζ(ω) extends to a one-to-one analytic
function on B, with values in the two half planes and in one of the intervals (−∞, −κ), (−κ, 0), (0, 1), (1, ∞). It
omits 0, −κ and 1. By Koebe's quarter theorem a one-to-one function G ≠ 0 on B has |G′/G| ≤ 4/d at the center. Use G = ζ
− 1, ζ, ζ + κ. ∎

*The critical places.* Q near 0 or 1 is κ near 0 or ∞: the bound has no κ, and at κ = 0 (D = ∞) only
the bottom line is missing. The critical point ζ = 1, where dω/dζ = 0, is the tip: only |ω| ≥ R is used below. The
center, far away as λ grows, is the right end of the lower channel, and the lemma covers it with the same d.

**Step 2. Two solutions.** Let R ≥ 128, λ ≥ 2R, x = Re ω, y = Im ω. Let Ω_1 be the part of the closed slit strip with y
≥ R, or x − y ≤ −2R, or 0 ≤ y ≤ R and x ≥ R (above the slit). Let Ω_c be the part with y ≤ −R, or x + y ≤ −2R, or −R ≤ y
≤ 0 and x ≥ R (below it). Put h = −1 + e. Then e_ω = e + b(ω, e), and for |e| ≤ 1/2, d ≥ 128 Lemma 1 gives |b| ≤ 34/d,
|∂b/∂e| ≤ 30/d. Solve **(3)  e(ω) = −∫ e^(ω−s) b(s, e(s)) ds** from ω to +∞, in Ω_1 in the direction 1 + i until y = R if y < R and x < R, then horizontally, and in Ω_c in the
mirrored way. The path stays in the region, d ≥ R on it, |e^(ω−s)| = e^(−t) with t = Re s − x, and |ds| ≤ √2 dt. So the
right side is a contraction of the ball |e| ≤ 1/2 (34√2 < 64, 30√2 < 64), and the integral does not depend on the path.
This gives analytic solutions f_c on Ω_c and f_1 on Ω_1 without any singular point. The horizontal paths on boundary
lines are real. Hence:
- f_c is real on the bottom line, and bounded for Re ω → +∞, that is ζ → 0. So **f_c is the center's solution.**
- f_1 is real on the top line and on the upper side of the slit.

If x ≤ −2R and |y| ≤ |x|, then |e| ≤ C/d with d = min(|ω|, πN/2): on the first |x|/2 of the path |s| ≥ |ω|/3 and Re s <
0, and the rest has the weight e^(−|x|/2). Here and below C is an absolute number.

**Step 3. What smooth means.** Let X = πL + 4R and ω_t = −X + iπL, on the top line. *The center's solution is analytic
at the cone exactly if f_c(ω_t) is real.* Proof: Ω_c contains the part x ≤ −X of the strip, a half disc around ζ = −κ,
and f_c is bounded there. If f_c(ω_t) is real, f_c is real on the top line for x ≤ −X, since (2) is real there. It is
also real on the bottom line. So the reflection f_c(conj ζ) = conj f_c(ζ) makes it single-valued around ζ = −κ, and a
bounded single-valued function is analytic. Conversely, an analytic f that is real for ζ > −κ is real for ζ < −κ.
Analytic in ζ means analytic in w and in x (Theorem 1, step 1).

Since f_1 is real on the top line: **the solution is analytic at the cone exactly if δ = f_c − f_1 is real at ω_t.**

**Step 4. The difference along a path.** Go from ω_0 = −2R to −X on the negative axis, then up to ω_t. The path lies in
Ω_c and in Ω_1. There δ_ω = Mδ with (check A4) **M = p + (1 − g h_c h_1)/(D_c D_1) = 1 + p + 2a₁ + E,  D = 1 + a₁h +
gh²,  |E| ≤ C/d²,  d = min(|ω|, πN/2).** ∫|E||dω| ≤ C/R: the horizontal part gives C/R from |ω| < πN/2 and CX/N² ≤ C/N
from the rest. On the upright part, of length πL, |ω| ≥ πL, so it gives C/N or C/L. And 1 + p + 2a₁ is the derivative of
ω + ½ ln(z/ζ) + 2 ln z. So if δ(ω_0) ≠ 0, **(4)  arg δ(ω_t) = arg δ(ω_0) + πL + [½ arg(z/ζ) + 2 arg z] + O(1/R),  the
bracket taken from ω_0 to ω_t.** **Step 5. The start.** Keep R fixed and let λ → ∞, with any κ > 0. From dω/dζ =
(λ/2)z/((1 + z)(1 + z/(1 + κ))) one has ω = (λ/4)z²(1 + O(z)), with a constant free of κ. So on bounded sets of ω, away
from 0, z → 0, a₁ → 1/(2ω) and a₂, a₃ → 0, uniformly in κ, and (2) tends to the equation **(T)  f_ω = f/(1 + f)² + (1 +
f)/(4ω),  f = h/(4ω).** The functions e are bounded by 1/2. So every sequence λ → ∞ has a convergent subsequence. Its
limit solves (3) for (T), and that solution is unique. Hence f_c → f₋ and f_1 → f₊ near ω_0, uniformly in κ, with f± the
solutions of (T) made as in step 2. *Lemma 2.* f₋(ω_0) − f₊(ω_0) is imaginary and not 0. *Proof.*
1. (T) is real, and its Ω_c is the mirror image of its Ω_1. So f₋(ω) = conj f₊(conj ω), and at ω_0 < 0 the difference is
   −2i Im f₊(ω_0).
2. With x = −1/(4ω), F = 1 + f, (T) is F = 1 + xF²(F + 4xF_x). Its formal solution F = Σ c_k x^k has c_0 = 1 and c_k = Σ
   c_i c_j (4l + 1)c_l over i + j + l = k − 1. So c_k ≥ (4k − 3)c_(k−1) > 0, and the series diverges for every x ≠ 0.
3. If Im f₊(ω_0) = 0, then f₋ = f₊ at ω_0, so on the whole overlap. For real ω > R both are real, hence equal by 1. So
   they form one analytic function for |ω| > 3R that tends to 0. Its series in 1/ω converges and solves (T), against 2.
   ∎

So arg δ(ω_0) → ±π/2 with one sign for all R, since Im f₊ has no zero on the negative axis.

**Step 6. The count.** At ω_0 arg z → π/2 and arg ζ → 0; at ω_t both are π. So the bracket in (4) tends to 2π − 5π/4 =
3π/4, and **arg δ(ω_t)/π = L + 3/4 ± 1/2 − θ = L + 1/4 − θ mod 1,** with θ continuous in r and D and as small as we
like: take R large first, then λ. So the solution is analytic at the cone exactly if L = m + 3/4 + θ with m whole. At
fixed D let r² grow to D − 2. Then L = nκ/2 grows to ∞ continuously, and L − 3/4 − θ takes every large whole value.

**Step 7. Only one for each m.** Two members with the same m have |L − L′| < 1. Fix n, R and a real L, and let L′ be
complex, |L′ − L| ≤ 1, κ′ = 2L′/n. Where x ≥ −X in the strip of L, |ζ + κ| ≥ κ/C. So at the same ζ the quotients (ζ +
κ′)/(ζ + κ), dω′/dω and a_i′/a_i are 1 + O(1/L). Equation (2) holds exactly in ω′ with the a_i′. So the images of the
old paths serve in (3), with (4 + C/L)/d in Lemma 1, and steps 2, 4 and 5 give at the fixed point ζ_t = ζ(ω_t) **ln δ =
ω′ + ½ ln(z/ζ) + 2 ln z + B,** with B analytic in L′ and within C/R + o(1) of a constant. By Cauchy's estimate |dB/dL′|
≤ C/R + o(1). For real L′ the point ζ_t is on the top line of L′. There ω′ differs from ω_t by at most C, so x′ ≤ −πL′ −
2R (this is why X has 4R), and step 3 applies at ζ_t. As Im ω′ = πL′, the defect θ taken at ζ_t changes only with Im B.
So |∂θ/∂L′| < 1/2, L′ − 3/4 − θ increases, and it takes the value m once. ∎

**D = ∞.** Put κ = 0, n = N = ∞, L = r²/2. The strip is Im ω < πL without the slit, and (1) is the system of NEW_MATH.md
with F = Ak/r (check A6). Its series g = Σ g_j ζ^j is the formal solution at ζ = 0, where ω = L(ln ζ + 1/ζ − 1) is
infinite. f_c is real for 0 < ζ < 1, below the slit, and is the only solution there that tends to 0 with ζ. So, as in
step 3, the series converges exactly if f_c is real on the top line ζ < 0. Steps 1 to 7 hold with the same constants. So
the entire function S(x) of NEW_MATH.md has infinitely many positive zeros, x = 2m + 3/2 + o(1).

## Proof of Theorem B

Fix n > 1 and let κ → ∞, so r² → n and L → ∞. The lower channel, of height nπ/2, is now narrow, so f_c is treated
otherwise.
1. *κ = ∞* is dω/dζ = (n/2)z/ζ with the strip y > −nπ/2. For all large κ ≤ ∞ step 2 gives f_1 on Ω_1, where Lemma 1
   holds with d = min(|ω|, πL/2). Ω_1 contains the bottom line for x ≤ −2R − nπ/2. f_1 is continuous in κ up to κ = ∞.
2. *f_c on the bottom line* exists for κ ≤ ∞ by step 1 of Theorem 1. At κ = ∞, (w + ψ)²ψ′ = n((1 + w)ψ − w), one has
   w/(1 + w) < ψ and ψ² ≤ 2w(1 − ψ) (S4, the limit of κ < ∞). The line ψ = (1 + ε)w is crossed only downward on the way
   in. If ψ stayed above it, ψψ′ ≥ c > 0 would give ψ² ≥ 2cw, so ψ/w → ∞, ψψ′ → n and ψ² ~ 2nw, against ψ² ≤ 2w. So ψ/w
   → 1. This gives ζf → 0, and then (2) gives h_c → −1 for x → −∞.
3. So there is an ω_b on the bottom line, x_b = −A, A ≥ 2R + nπ/2 + 256, with |e_c(ω_b)| ≤ 1/4 for all large κ ≤ ∞. From
   ω_b to the left (3) is e(ω) = e^(ω−ω_b)e(ω_b) + ∫ e^(ω−s)b ds, a contraction for |y + nπ/2| ≤ |x + A|. This region
   lies in Ω_1.
4. Let δ(ω_b) ≠ 0 at κ = ∞. Then it stays away from 0 for large κ. Go left and up to the top line as in step 4. There
   ∫|E||dω| ≤ C and the bracket is bounded, so arg δ(ω_t) = πL + O(1). It is continuous in κ, so it passes infinitely
   many multiples of π as κ → ∞. By step 3 of Theorem A each one is a member.
5. *The exceptions.* If δ(ω_b) = 0 at κ = ∞, then f_1 is real on the bottom line, so the cone's formal series converges:
   S(n) = 0. The value of f_1 at a fixed point is analytic in n. For 1 < n < 4 the recursion has a_j ≥ (4j/n − 1)a_(j−1)
   > 0 and diverges. So the zeros of S are isolated. For large n steps 1, 2 and 5 at κ = ∞, λ = n, give δ ≠ 0. So
   finitely many n are left. ∎

At the zeros n = 4, 6.109774, 8.167782, 10.205442 the difference is real, as it must be, and has 0.78 to 0.95 times the
size of its large-n form (check E). So the exceptional set is empty as far as computed.

## A second route for whole D: S(n) ≠ 0 gives one sign of R_k

This is Theorem 2's argument with no number in it. Its plan (a late constant that is not 0 forces a smooth solution
between two whole values of the exponent) is that of Merle, Raphaël, Rodnianski and Szeftel for fluids, below.

*1. S(n) ≠ 0 at every large whole n.* At κ = ∞, go from ω_0 to the
bottom line instead. There f_c is real, and (4) becomes arg δ = ±π/2 − πn/2 + 3π/4 + o(1). So Im f_1 vanishes there only
at n = 2m + 1/2 + o(1).

*2. Growth.* f_1 has the formal series ψ = Σ a_j w^j as asymptotic series for 0 ≤ arg w ≤ π
(insert a partial sum into step 2). On w > 0, 2i Im ψ is the difference of two solutions, so Im ψ = s w^(n/2−2)
e^(−n/(4w))(1 + O(w)) with s real, and s ≠ 0 by 1. Cauchy's formula on a circle cut along w > 0 gives a_j = (1/π)∫_0^ρ
Im ψ w^(−j−1) dw + O(ρ^(−j)) = (s/π)(4/n)^γ Γ(γ)(1 + O(1/j)), γ = j + 2 − n/2. So a_j/a_(j−1) = (4j/n)(1 + O(1/j)).

*3. The recursion with ε = 1/N,* q = 1/n: ρ_j = (1 − jε)a_j/a_(j−1) = 4qj + O(1) + (q − ε/2) rest_j/a_(j−1). Let ρ_i lie
in [3.5qi, 4.5qi] for I_0 < i < j. In a product a_p a_s a_u of rest_j let m be the largest index and i = j − 1 − m ≥ 1.
The factors 1 − lε cancel as in Theorem 2, step 3, and p! s! m!/(j − 1)! ≤ (i + 1)/B with B = binomial(j − 1, i) ≥ ((j −
1)/i)(3/2)^(i−1), since i < 2(j − 1)/3. So rest_j/a_(j−1) is at most C_n Σ_i (i + 1)³ (9/7)^i (2/3)^i in modulus, finite
and free of j and ε. So there is a J, free of ε, beyond which the band passes from i < j to j. Up to J it holds for
small ε by continuity. At j = N = k this gives R_k the sign of S(n) for all large k, and Theorem 1, step 3, gives a
member with k < N < k + 1. ∎

## Tests

- **Signs, forecast first** (15:50, outcome 15:53 UTC): S(n) = −(2s₀/π) sin(πn/2 − π/4)(1 + O(n^(−1/2))) in the units of
  `no_echo_late.py`, s₀ = 0.1328129. **All 181 signs, n = 20 to 200, are right**; S(n)/forecast − 1 is within 1.65/√n. A
  first run failed for the largest n: its extrapolation in j was of too low an order.
- **The criterion against other code.** "δ is real at ω_t" holds at every r. In double precision it gives all 40 members
  of `no_echo_rule.csv` with r² > 12 to 2e-12 (check D), and eight members with 8 < N < 16 at each of n = 4, 6.109774,
  8.167782, the zeros of S(n). The series code at 600 bits confirms all 24 (`no_echo_small_D.csv`,
  `no_echo_late.py --members=...`).
- **The limit** (check C): rθ falls to b(1 − Q/2) as r² grows from 50 to 3200, to 0.905 for 0.889 at Q = 0.048 and 0.691
  for 0.683 at Q = 0.5. Lemma 1 (check B): the largest |a_i|d at 60000 points, κ from 1e-4 to 1e4, is 2.5.
- Controls that must fail: `no_echo_large_D.py --mutate=ode`, `koebe`, `phase`; `no_echo_late.py --mutate=phase`,
  `sign`, and `phase` with `--members`.

## Prior work, read on 2026-12-25

Web search only, no citation index (INSPIRE does not answer here). It adds to the table in NEW_MATH.md.

| text | how read | contains | not found in it |
|---|---|---|---|
| Merle, Raphaël, Rodnianski, Szeftel, Annals 196, 567 (2022), arXiv:1912.10998 | Secs. 1.5 and 4.1, rest searched | **The nearest method.** Euler without gravity: "a discrete sequence" of profiles smooth at the sonic point that piles up at a critical speed, whenever S_∞(d, ℓ) ≠ 0. S_∞ is the limit of the Taylor coefficient at the critical order, and continuity between whole numbers gives the profile. That is the plan of our second route. "we do not know how to prove analytically that it is non zero"; its zeros are isolated by analyticity; "we do not know if it is also necessary" | gravity, a scalar field, the case S_∞ = 0, the places of the profiles. They call the problem "too large for a WKB type analysis" and expand at the sonic point instead |
| Guo, Hadžić, Jang, Ann. PDE 9, 4 (2023), arXiv:2112.10826 | introduction, Theorems 1.1, 1.2 | D 4, p = ερ: "For any sufficiently small 0 < ε ≪ 1 there exists a radially symmetric real-analytic self-similar solution", by shooting | more than one solution for each ε, the scalar field, other D |
| Clark, Pimentel, arXiv:2612.11914 | abstract, introduction, App. C; rest searched | D = ∞, fluid p = wρ: "Requiring the associated Stokes jump to vanish selects a discrete family of solutions". The spacing of the large roots tends to 2/(w(1 + w)) in their numbers: "We do not have an analytic understanding of this spacing" | a proof, w = 1, finite D. At w = 1 the formula gives 1, the step of r²/2 in Theorem A at D = ∞ |
| Clark, Pimentel, arXiv:2612.11918, 2504.10590 | abstracts, rest searched | growing modes at D = ∞ by the same condition; the scalar field at large D with k = 0, our r = 0 | members with r ≠ 0 |
| Christodoulou, Annals 140, 607 (1994) | **not read** (no open copy found). As restated in arXiv:2609.33168, Sec. 1.1, and arXiv:2605.16095, Sec. 1 | D 4: the family for 0 < k² < 1/3 (our Q) has a naked singularity and data "not smooth", C^(1, k²/(1 − k²)) at the cone, our (distance)^N | (in those) smooth members; our first at D 4 is N = 3/2, k² = 1/3 |
| Christodoulou, CPAM 46, 1131 (1993) | **not read.** As cited in Singh, arXiv:2210.11325, Sec. 1 | D 4, bounded variation; self-similar solutions with k = 0 | (there) k ≠ 0 |
| Cicortas, Kehle, arXiv:2412.09540 | abstract, rest searched | D 4: echoing exteriors smooth at the cone; a smooth interior is an "open problem" | solutions without an echo that are smooth at the cone |
