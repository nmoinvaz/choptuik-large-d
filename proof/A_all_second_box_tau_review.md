# Review of the raised cutoff N₀ in the second solution's box (#361)

Reviewed: `nk_box_tau.py` (75621f038) and the τ paragraph of [A_all.md](A_all.md) section 7, for the stored samples of
[A_all_second_box.md](A_all_second_box.md) frozen at N₀ = 300. Not reviewed: the rest of the certificate
([A_all_second_box.md](A_all_second_box.md) and the earlier review). My code is `solver/inner_conv/review_box_tau.py`
(`selftest` runs every check and every planted fault below); it imports `nk_box.py`, `nk_point.py` and `nk_fixed.py` as
they are on disk (the fields, the enclosures at weights and `grow`, which are not under review) and never
`nk_box_tau.py`. Numbers are from its logs and the stored files; each ± below is a bound, not a spread.

## 1. Verdict

**N₀ may be raised to any power at or above the window (J_c + dN = 210), and the numbers at N₀ = 300 are bounds.** With
the new numbers of the seven samples the join closes, with (1 − Z)² = 8.2×10⁻³ against 2CR = 6.1×10⁻⁴ (section 6).
Nothing else in the certificate depends on N₀ = 210: the samples' own bounds, `high`, `wide`, C and the polynomials hold
for the true H and never see the frozen one; only τ and B do (section 3). Findings:

| # | rank | where | what |
|---|---|---|---|
| 1 | gap in the argument | docstring of `nk_box_tau.py`, A_all.md §7 | "N₀ is a free choice" is true only for N₀ ≥ the window; the reason (E̊ stays in the same ball) is written nowhere (section 2a) |
| 2 | gap in the argument | `nk_box.py join` | it ignores the samples' `freeze`: samples frozen at 210 and 300 can be joined and pass (section 6) |
| 3 | wording | docstring of `nk_box_tau.py` | the factor "1 + that bound" holds the powers above the window because \|H̃′ − H\| ≤ 1 + g_H, not because of the window rows' η (2b) |
| 4 | wording | `nk_box_record.py`, `data/nk_box_solution2.json` | the record keeps dN = 80 and so reads as N₀ = 210; it has no field for N₀ |
| 5 | wording | the controls (--mutate=XA, power, freeze) | they compare only at N₀ = 210: a fault that acts only at N₀ ≠ 210 passes (section 7) |
| 6 | wording | A_all.md §7 τ | "first order" is not needed for N₀ ≥ window; the 1.01 factors are the only slack (2a) |

No finding changes a stored number. Diffs and text are in REPORT.md.

## 2. The argument

Write H_j = (1−e)/(1+(2j+1)e) (= 1/(1+e₁(2j+2))), H̃_j = H_min(j,N₀), Δ = H̃ − H, Φ₀ the argument of H in E = HΦ₀(E), and
N the window (powers 0 to N, a remainder beyond).

**(a) |H − H̃| and what it does.** At real e ≥ 0, H_j and H̃_j lie in (0, 1], so 0 ≤ Δ_j ≤ 1 and Δ_j = 0 for j ≤ N₀. For
N₀ ≥ N the window's powers see the same H, and `State` bounds the remainder with |H| ≤ 1, which holds for H̃ as well. So
Φ̃ = H̃Φ₀ maps the very ball of radius ε around E's iterate into itself, with the same Lipschitz constant q: the
enclosed Ẽ lies in the ball the stored weighted norms were taken over, and every weighted norm in `norms` bounds that of
the H̃ fields too. This is where N₀ ≥ N is needed: for N₀ < N the powers N₀+1 to N of the iterate's argument change by Δ and
no remainder bound covers them. Then ‖Ẽ − E‖ ≤ ‖ΔΦ₀(Ẽ)‖/(1−q) ≤ x^−(N₀+1)‖Φ₀‖ₓ/(1−q), as the tail of a series above N₀
is at most x^−(N₀+1) times its norm at the weight x (equality for one term at N₀+1: `review_box_tau.py exponent`). The
chain is δc = ‖c‖(e^{ρδE/2} − 1), δW = ‖Y‖δc, δZ = δW/ρ, δG, δP, δZ₁, δR₁ by the product rule, then the column of d,
d̃ − d = Δ(RHS) + H(RHS̃ − RHS), whose first term for a column of power j ≤ J+1 is at most x^−(N₀−J) times weighted norms
(the weight is x^(J+1) and B lowers a power), and for ω x^−(N₀+1); last K = A_e(G·Id + c·dZ), and X′F by A_e δG. I keep the
second-order terms; the author multiplies each of five steps by 1.01 and drops them. The two agree to 1.01⁵ (section 4).

**(b) Powers between the window and N₀.** At real e they are not changed (Δ = 0). On an ellipse, H̃′_j(e′) differs from
H_j(e_c) on every power j > N by at most 1 + g_H (|H_j(e_c)| ≤ 1, |H̃′_j| ≤ g_H), and it multiplies the argument's remainder d
(2.4×10⁻³¹ at weight 1, 1.7×10⁻⁸ at 1.3). That is the claim "the norm beyond the window times 1 + that bound". The extra
factor 1 + max η of `change`, from the window's rows only, is not needed; at m = 2N₀ + 2 = 602, η ≤ 1.05 against 1 + g_H ≥ 2.0 for all nine ellipses
(`review_box_tau.py`'s check of the η at 300), so it would be covered anyway.

**(c) The sample's own bounds.** `Matrices` forms h = 1/(1 + e₁(2j+2)) for the true H and `Exact`, `grow` and `bounds` never
freeze anything, so own, R, high, wide, zw and C hold for the true H at the node and need no change. τ is the only link
between the true function and the frozen one, and `join` adds it twice (at the nodes and on the box) as before.

**(d) The bound B.** |H̃′_j(e′)| = |1−e′|/|1+(2j+1)e′| ≤ (1+|e′|)/(1 − (2j+1)max(0, −Re e′)), since
|1+(2j+1)e′| ≥ 1 + (2j+1)Re e′; it is largest at j = N₀, and Re e′ ≥ e_c − h(R + 1/R)/2 on the filled ellipse, so
|H̃| ≤ g_H = (1+high)/last, last = 1 + min(low,0)(2N₀+1). The poles of H̃ are at −1/(2j+1), j ≤ N₀, the nearest at −1/(2N₀+1)
(−1/421 at 210, −1/601 at 300). An ellipse that reaches it holds a pole of f, so no B exists and B = ∞ is the only true
answer; `ellipse` also refuses `last` ≤ 0.05. `join` takes the least over the ellipses; if all were ∞ it would stop on an
`IndexError`, not close. At 300 the ellipse R = 35 is refused by `grow` (no ball, g_H = 1.99), not by the pole.

**(e) Analyticity.** Lemma 2 never sees H̃: it is applied to the true F at each real e. H̃ enters only the Chebyshev step.
There f(e′) is X′(e′)F̃′(x̄(e′), e′) with polynomial X′ and x̄, and F̃′ analytic for Re e′ > −1/(2N₀+1), |e′| < 1,
|ω(e′) − ω(e_c)| < ω(e_c): Ẽ is the fixed point of a map analytic in (E, e′) with Lipschitz constant gₕ(k Z₁W/2 + R₁) < 1 on
the ball `grow` encloses, and d solves a Neumann series. All of it is checked in `ellipse` (q ≥ 1 or no ball gives ∞).

## 3. The code against the derivation

| lines of `nk_box_tau.py` | what | copy of `nk_box.py` |
|---|---|---|
| 46–57 `tau` | the chain for the power N₀ = `N` | lines 134–142 verbatim, with p.N → N in three exponents, o["w0"] → mt.w0, the two asserts → `return inf` |
| 48 | `N -= mutate == "power"` | new |
| 40–43 `Frozen` | an `Exact` whose `.N` is N₀ | new; `ellipse` reads `ex.N` only in `last`, `change` never |
| 62–82 `main` up to `bound` | the fields again | lines 124–128 of `sample` without X′ |
| 78 `bound` | τ and B at N₀ | new; `ellipse` is `nk_box.py`'s, unchanged |
| 79–83 | the regression and `assert at >= p.N` | new; the assert is the condition of 2a |

The stored tag is not checked here (the files `X.npy` and the commit 1b30b671c are not in this checkout); `nk_box.py` of
this checkout has the sha256 the join wrapper names (a9d27153bcfc).

## 4. My numbers

My `tau` takes the weights of its own grid (1.05 to 1.45 where an enclosure exists, q_x < 1 recomputed) and runs the chain in
`arb`. X′'s rounding term is the stored tV at 300 divided by 2 + Op, which it recovers from the samples (no X′ is here); its
`ellipse` stage finds the X′ coefficient norms from the nine stored B at 210 and the rounding equation 2.3×10⁻¹⁶(‖X₀‖ + 11Σ‖X_k‖) =
2.2971×10⁻⁵ holds to 12 digits, so the formulas agree in absolute terms.

| sample | N₀ | author's tV, tF | mine, the author's weights | mine, my weights |
|---|---|---|---|---|
| 0 | 210 | 1.1615×10⁻², 9.605×10⁻¹⁵ | 1.1607×10⁻², 9.150×10⁻¹⁵ | the same (1.35 is the largest) |
| 0 | 300 | 1.1244×10⁻², 1.788×10⁻²⁶ | 1.1244×10⁻², 1.704×10⁻²⁶ | the same |
| 13 | 210 | 3.480×10⁻², 1.752×10⁻¹¹ | 3.434×10⁻², 1.669×10⁻¹¹ | 1.158×10⁻², 9.02×10⁻¹⁵ |
| 13 | 300 | 1.1247×10⁻², 9.739×10⁻²² | 1.1247×10⁻², 9.278×10⁻²² | 1.1247×10⁻², 1.68×10⁻²⁶ |
| 26 | 210 | 1.1506×10⁻², 8.766×10⁻¹⁵ | 1.1500×10⁻², 8.351×10⁻¹⁵ | the same |
| 26 | 300 | 1.1219×10⁻², 1.632×10⁻²⁶ | 1.1219×10⁻², 1.555×10⁻²⁶ | the same |

On the same weights mine is 0.953 of the author's tF (1/1.0496: the five 1.01 factors, 1.01⁵ = 1.0510) and 0.987 to 1.000 of tV.
So I find no factor above 2 there. The factor 1900 at sample 13, N₀ = 210 is the weight: the author's list `good[-1:-6:-2]`
takes 1.40, which has no enclosure, and then 1.30 and 1.20; my grid has 1.35, and (1.35/1.30)^211 = 3000. The ratio of tF from 210 to
300 is 1.30^−90 = 5.6×10⁻¹¹ for the author and 1.35^−90 = 1.86×10⁻¹² for me, the rate of the largest contracting weight.
tV is the X′ rounding term 1.12×10⁻² from N₀ = 250 on (first part 6×10⁻⁷); tF would be below 10⁻¹⁷ from N₀ = 265.
The author's program, run on a copy with the tag assertion removed and a stand-in `X.npy` that holds only the norms of
X′'s Chebyshev coefficients, gives for sample 26 "the same" at 210 and 1.12×10⁻², 1.63×10⁻²⁶ at 300 (482 s, 0.5 GB at the
end of its run), and for sample 13 SEE13.

## 5. The direct test

`review_box_tau.py direct`: a dense model of the equations of A_all.md section 6 (powers u^j scaled by ρ = 1/36, 96 angles, N = 100,
Y a polynomial of degree 85 with coefficients 1.3^−j, ω = 4.2), V's columns j ≤ 16 and ω's, and X′F, with H, with H frozen at
N₀ = 60, 68, 76, 84, and with H = 0 above N₀ (the case |Δ| = 1), at e = 5×10⁻⁴ and 4×10⁻³. The change of every stage (E, c, W, Z, G,
P, Y₁, Z₁, R₁, d, and ω's d), of the columns and of X′F is below my bound in all 16 cases. The first stage is within 20 times (5.7×10⁻⁷ against
1.1×10⁻⁵ for E at N₀ = 60); later stages lose the integral's 1/(j+1) and the columns lose about 10⁸. From N₀ = 60 to 84 the bound falls by 385 (e = 5×10⁻⁴) and 212
(4×10⁻³) with weights 1.29 and 1.27 (1.29²⁴ = 450), and the change by 1100 and 1300, as the weight's power or faster.

## 6. The join

My `join` takes max own, tV, tF, R over the seven samples (the others are unknown; the quantities are monotone in e over them),
B from sample 13, and the step of section 7 of A_all.md. C is `Point.curvature` of this checkout on each sample.

| | N₀ | Z | R | ellipse, degree (columns; X′F) | (1−Z)² | 2CR | closes |
|---|---|---|---|---|---|---|---|
| author's cosine | 210 | 0.964 | 5.4×10⁻¹¹ | 35, 12; 35, 18 | 1.3×10⁻³ | 2.3×10² | no |
| author's cosine | 300 | 0.9093 | 1.464×10⁻¹⁶ | 30, 12; 30, 22 | 8.2×10⁻³ | 6.1×10⁻⁴ | yes |
| Markov's rounding | 300 | 0.9093 | 1.464×10⁻¹⁶ | the same | 8.2×10⁻³ | 6.1×10⁻⁴ | yes |
| Lebesgue interpolant | 300 | 2.13 | 1.25×10⁻¹⁶ | 16, 26; 30, 26 | | | no |

C = 2.10×10¹², r = 3.2×10⁻¹⁵. My step: the truncated Chebyshev series of degree d misses at most 2BR^−d/(R−1) (the same as the author's), the
maximum of a polynomial of degree d is at most 1/cos(πd/2N) times that at the zeros of T_N (Ehlich and Zeller), and the
nodes' rounding to 2⁻³⁰ costs d²2⁻³¹ (Markov) in the cosine, below the author's dN2⁻³⁰. I test the factor itself:
a linear program over the polynomials gives the largest ratio 1.1115, 1.4224, 1.8110, 2.3619 at d = 8, 14, 20, 24 against 1/cos 1.119, 1.457,
2.525, 5.759. The Lebesgue route (constant 3.1) is too weak to close. The margin: Z could rise to 0.975 (own up to 0.72 at the unknown nodes) and R grow 13 times.
`join` of `nk_box.py` does not read `freeze`, so with one sample of f210 in the f300 folder it passes: my join stops.

## 7. Planted faults

In `review_box_tau.py` (exit 1 each, `selftest`): `exponent --mutate=highN0` (N₀ one too high in the tail), `ez --mutate=cosine`,
`tau --mutate=dropdelta` (δG ÷ 10³⁰), `--mutate=nocontract` (a weight with no enclosure), `--mutate=x0` (weight 1), `ellipse
--mutate=pole` (last = 1: R = 70 beyond the pole is not refused), `join --mutate=mixed`. In a copy of the author's program on the
stand-in (exit codes of the program itself):

| fault | where | result |
|---|---|---|
| Td one power too low (all N₀) | tau | exit 1 "NOT THE SAME" (tV 1.1606×10⁻² against 1.1506×10⁻²) |
| Tw one power too low | tau | exit 0, every number the same: Tw never exceeds Td, so no control can see it, and it is harmless |
| TE one power too high, only at N₀ ≠ 210 | tau | exit 0; tF at 300 is 1.21×10⁻²⁶ for 1.63×10⁻²⁶: too small by 1.35, unseen |
| a weight with no enclosure kept | tau | traceback (`Norms` has no `n`), not a control |
| pole read at 210 for the new B only | ellipse | SEE13P |

The three controls of the program compare only at N₀ = 210, so they see a fault that changes a number there and no fault in the
dependence on N₀; `--mutate=power` and `freeze` shift both calls. The dependence is covered by sections 4 and 5, not by them.
