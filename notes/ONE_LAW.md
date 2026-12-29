# Do the echoing law and the echo-free law come from one equation? (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Script:
`solver/newmath/one_law.py` (`center`, `conditions`, `collapse`, `echo`, `solve`, `check`). n = D − 2, x = number/n.

**Verdict.** Half. Both disturbances obey one first-order equation, the eikonal of
[LIMIT_CURVE_SECOND.md](LIMIT_CURVE_SECOND.md) (*checked symbolically*), and the shared scaling is its pole structure.
The laws do not come from one center: the echo-free center is the straight line c² = 1 + r²u, the echoing one is
Halldórsson's curve. They differ in the harmonic (0 against 1), in the number of conditions (1 against 2), in the source
(a simple zero of c², fixed, against a zigzag with a free shape) and in turns per number (half against whole). At small
x both read rate² = (8/C²′(0)) · (turns per number) · n x, with 2.000 and 1.893. A winding solution cannot be placed by
the leading laws (section 4). On solved echoing solutions the scaling is only approached: the best power of n is 0.63 at
numbers 5 to 11 and 0.81 at 20 to 50, as the period law itself gives there (section 5).

## 1. The two families side by side

| | echo-free | echoing |
|---|---|---|
| rate, number | r (drift), j | ω = 2π/Δ, k |
| exponent of the disturbance | ω_ef = N ln(1 + qz) − (n/2) ln ζ, q = 1 − r²/n | −Λ′ = c²/(2u(u − c²/n)), u = ξ² = x²/n |
| center, c(0) = 1 | c² = 1 + r²u (*formal*; *checked*, 2) | Halldórsson's curve, C²′(0) = 4.2214 (*assumed*) |
| source of the disturbance | tip z = 0, C² = 1 + 2S = 0 at S = −½, fixed | zigzag S = −S₀, C² ∼ y ln²(1/y), S₀ free |
| harmonic, amplitude | 0, real | 1, complex |
| conditions | phase only: Φ ∈ πℤ (*proved*, Theorem A) | size and phase: S₁ = 0 (*assumed*) |
| unknowns | r | ω, S₀ |
| law (leading) | Q = r²/n = 2x/(1 + 2x) (*formal*) | ν = ω²/n = (2π/F(x))² (*formal*), x = k/n |
| small x | r² = 2j: 8/C²′(0) · ½, C²′ = 2 | ω² = 1.893 k (8/C²′(0), 1.89506 in LIMIT_CURVE_SECOND) |
| large x | Q → 1 | F → 16x + 4, ν → 0 |
| status of the numbers | Theorem A proved; β₁ numerical | F formal; a_k and b(ω) not derived |

![The field at the center, without and with an echo](../solver/newmath/two_centers.svg)

*Drawn by `solver/newmath/plot_two_centers.py` at D = ∞. Per number the turns J/2 grow by 0.41 to 0.50 without an echo,
and with one by 1.53 at the start and 1.08 at solution 100: the whole turn is the limit. The curve through the echoing
dots is a fit, not a derivation: k + 0.098 √k ln k + 0.976 √k − 0.066 is within 0.056 of solutions 1 to 100; fitted to 1
to 50 only, it is off by at most 0.145 up to 100. The curve without an echo is the formula of
[NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md); its short form k/2 − 5/8 + 0.4/√k is within 0.025 up to solution 11.*

## 2. The echo-free center and the phase law (item 2)

*Eikonal.* With q = 0 in s = 2up + ωq, the equation s² = −2c²p(1 − 2eup) gives p = −c²/(2u(u − ec²)), e = 1/n. With
u = −ζ/r² and c² = 1 + r²u this is dω_ef/du exactly (`center`, sympy E1 to E3, `--mutate=eikonal` exits 1). The center
is not put in by hand: ω_ef′ has two poles, ζ = 0 and the cone, and the form fixes c² uniquely.

*The center from its own equations* (*formal*). In `no_echo.center`, E_j has the factor 1/(2j + n − 1), so E is O(1/n).
Without E, (cO)_j = 0 for j ≥ 1 gives O = O₀/c, and j c_j = (O²c)_(j−1) gives c c′ = O₀² = Q/2 in w = x², so
**c² = 1 + Q w, w = x² = n u**, with the cone at w = 1/(1 − Q). Checked on the series (`center`): c² − 1 − Qw is
−0.1425/n at Q = 0.3, w = 0.2 of the cone, n = 100 to 6400, and the ratio per factor 4 of n is 3.98 to 4.00 at six
(Q, w); `--mutate=center` (slope 2.2) exits 1. So **in S = r²u/2: C² = 1 + 2S, ν = Q, S₀ = ½.**

*Phase.* Both poles passed above: −r² Im I = π r²/(2(1 − Q)) = πL, L = N − n/2 (residues −1/(4m), 1/(4m(1 − 2m)), m =
Q/2; polygon against residues to 3×10⁻⁶, sympy E4, E5). Solutions are at πj, so **r²/n = 2x/(1 + 2x) exactly at this
order.** Rederived: 1/R² = 1/r² − 1/n gives r² = nR²/(n + R²), Q = R²/(n + R²), and R² = 2j − 5/2 + g₁/r + …, g₁ =
β₁(1 + q), so Q/Q_law − 1 = q(R² − 2j)/(2j). Dropped: −5/2 (relative size 5q/(4j)), then g₁/r (j^(−3/2)), then t²/2
(j^(−2)). Solved points: mean (Q/Q_law − 1) j/q is −0.89, −1.11, −1.18, −1.22 for j in 6 to 19, 20 to 79, 80 to 319, 320
to 1280 (limit −1.25), and (R² − 2j + 5/2) r/(1 + q) is 1.07, 1.00, 0.965, 0.935 (β₁ = 0.9103). `--mutate=parity`
(whole turns) exits 1. The proof's constant (`constants`, exact): 2(L + ρ/2) = 4/t² + t²/2 − 2, a half turn of ½ ln(z/ζ)
is −1/4, reality gives +½ (`--mutate=constant` exits 1).

## 3. Why one condition here and two there (item 3)

- **Reality.** The echo-free disturbance is the difference of two real-ODE solutions, f_c = conj f_1 on conjugate
  points, so δ(ω₀) is imaginary (Theorem A, Lemma 2) and its size is free. Φ ∈ πℤ is one real condition. The echoing
  disturbance has e^(iϑ): tail and zigzag are different sources, S₁ is complex, size and phase both bind.
  This is the count of WINDING_MODES.md 1.4 (C₀ real, C_μ complex). *Proved* for the echo-free side.
- **No shape number.** C² = 1 + 2S has its zero at S = −½ whatever r is. Echoing has S₀(ν), fixed by the size condition.
  That is the second unknown, θ₀.
- **No tail.** C² grows, so Re I ∼ ln S/(2(1 − ν)) has no finite value: over [S, 2S] at S = 1000 and ν = 0.4 it is
  0.57797 against 0.57762 (`center`). No size condition can be written. The heat tail of LADDER_LAW step 3 needs C → C∞.
- **Turns.** Echo-free adds π per number, echoing 2π: 8/C²′(0) × (½ or 1) gives 2.000 and 1.893 (1.89506).

## 4. Both rates at once (item 4, *formal forecast*)

Unknowns ω, κ, S₀: three. Conditions: S₁ (two real) and C₀ (one): three. Square, as in WINDING_MODES.md 1.4
(2M + 1 against 2M + 1), so isolated (k, j) pairs at each D, no free κ. At the leading order the mean eikonal gives both
harmonics the same integral, −ω² Im I = 2πk, so C₀ reads "2k half turns": a multiple of π, with nothing to solve. What
separates the harmonics is O(ω): iω ln S and Γ(−iω), present for harmonic 1 only. That is b(ω), not derived
(LIMIT_CURVE_LEFT.md 2). So the leading laws allow every ν ≤ 0.1275 (the table's largest) and every Q < 1 and place
no winding solution. A branch from an echoing solution needs det L(D*) = 0 at isolated D*, which fits the null results
of F1200, F1202 and F1227. The mean slope of c² is probably the mean square of the scalar's τ-derivative, κ² plus the
harmonics' share (*conjecture*, not derived).

## 5. The tests (item 1)

Chord scatter: rms of ln(rate²/n^a) about the chord of its two neighbors in ln(number/n^b); no fit.
**Planted first** (noise 10⁻⁴, the same (n, number)): (0.7, 1.3) found at (0.7003, 1.3003), rms at (1, 1) 0.41;
(1.3, 0.8) at (1.3001, 0.8002), 0.28; (1, 1) at (0.9993, 1.0009). `--mutate=blind|shuffle` exit 1.

| set | points, n | best (a, b) | rms best | rms at (1, 1) |
|---|---|---|---|---|
| echo-free j ≥ 20 | 63, 25 to 38363 | (1.000, 0.987) | 0.0033 | 0.0074 |
| echo-free j ≥ 10 | 78 | (1.015, 0.999) | | |
| echoing k ≥ 8 | 141, 13 to 2666 | (0.679, 1.027) | 0.0018 | 0.0527 |
| echoing k ≥ 5 | 423, 4 to 99998 | (0.624, 1.007) | 0.0105 | 0.1280 |

Echo-free: 42 new numbers solved at fixed Q = 1/16 to 7/8, j 20 to 1280 (38 accepted, residual below 10⁻⁹); the valley
at 1.5 times its least is one grid point (step 0.05). Echoing: not a collapse at (1, 1). The best a rises with the
lowest number kept: 0.546, 0.598, 0.624, 0.642, 0.664, 0.679, 0.688 for k ≥ 3 to 9. Only k = 8 to 11 are in the k ≥ 8
set, so b is not constrained (rms 0.0525 to 0.0541 over b at a = 1). From k ≤ 11 alone a slow approach and an exponent
below 1 cannot be told apart.

**With the solutions up to number 50** (`far`, `one_law_far.csv`; `--mutate=far` exits 1). The period law of
`limit_next.py` tends to (1, 1) by construction. At the same points it has the same low exponents as the solves, so they
are what its slow approach gives, and they rise with the numbers:

| numbers | points | best (a, b), solves | best (a, b), period law |
|---|---|---|---|
| 5 to 11 | 328 | (0.631, 1.016) | (0.611, 1.074) |
| 8 to 11 | 122 | (0.679, 1.030) | (0.664, 1.072) |
| 15 to 50 | 34 | (0.788, 1.002) | (0.785, 1.000) |
| 20 to 50 | 21 | (0.811, 0.987) | (0.806, 0.981) |

b, the power of n beside the number, is 1 to 0.02 once the numbers span more than a factor 3. The approach to F(k/n) at
fixed x (`echo`, Δ√n/F − 1, miss; 1/ω):

| x | k = 5 | k = 8 | k = 11 | line (5, 11) at 1/ω = 0 | power of 1/ω |
|---|---|---|---|---|---|
| 0.05 | −0.363 (0.243) | −0.300 (0.211) | −0.261 (0.190) | +0.103 | 1.33 |
| 0.10 | −0.341 (0.290) | −0.278 (0.251) | −0.240 (0.226) | +0.115 | 1.40 |
| 0.30 | −0.302 (0.483) | −0.234 (0.419) | −0.196 (0.375) | +0.173 | 1.71 |

The miss falls but not as a straight line in 1/ω, and it does not reach 0 by the line through k = 5 and 11. ± here is
the spread of two extrapolations (+0.103 and +0.083 at x = 0.05), not an error bar.

## 6. What differs, what is derived (item 5)

*Derived (proved, Theorem A):* −5/2, from three exact pieces (section 2): the exponent at the cone, the half turn of
the amplitude ½ ln(z/ζ), the reality of δ. *Not derived:* β₁, the integral of φ₁ along y = iη through the tip layer.
The same steps say nothing of b(ω), **no, because** (a) arg τ, the tail's own factor, is √ω-sized and has no echo-free
counterpart (no tail, 3); (b) the −1/4 comes (*formal*) from the tip's local form, a simple zero of C² (arg z = π/2 at
the start), and the zigzag has C² ∼ y ln²y; (c) the quarter turn of arg 𝒦 is the one shared piece: reality fixes it
here (Lemma 2) and LIMIT_CURVE_LEFT.md 2 only argues it. The odd powers of 1/r come from (y, ε) → (−y, −ε); no echoing
analogue was examined.

## 7. Prior work

Read on 2026-12-28 (full list: LIT_REVIEW.md addendum proposed in the report). Searches: 6 web searches and 3 page
fetches. Depth in brackets. No sentence here claims priority.

| work | depth | has | does not have |
|---|---|---|---|
| Ecker, Ecker, Grumiller, arXiv:2611.07007 | abstract | Δ → 1.6439 + 10.37/D at large D | modes, numbers over D |
| Clark, Pimentel, arXiv:2504.10590 | abstract | CSS at D = ∞, matched asymptotics | a family, a spacing |
| Ecker et al., arXiv:2602.10185 | first 100 000 characters | Sec. 3.3 winding number n set to 0; one solution per D | Sec. 6 and 8.3, not reached |
| Trinh, Chapman, arXiv:1403.7182; Crew, Trinh, arXiv:2208.07290 | abstracts, snippets | coalescing singularities, exponential-over-power | a light cone, a selection by integers |
| Iwaki, arXiv:2512.17599 (Les Houches); Takei, RIMS 0931, 1090 | snippets | exact-WKB connection of Painlevé I | the reality argument of Lemma 2 |

The searches found rate²/n against number/n in none. Clark and Pimentel 2612.11914 are stored in NO_ECHO_LARGE_D.md.

## 8. Not done

Large k for echoing (needs solves, excluded). The echoing O(ω) phases. An inner-layer derivation of β₁ or b(ω).
