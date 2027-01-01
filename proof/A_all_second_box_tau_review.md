# Review of the raised cutoff N₀ in the second solution's box (#361)

Reviewed: `nk_box_tau.py` (75621f038) and the τ paragraph of [A_all.md](A_all.md) section 7, for the stored samples of
[A_all_second_box.md](A_all_second_box.md) frozen at N₀ = 300. My code is `solver/inner_conv/review_box_tau.py`
(its selftest runs every check and planted fault below). It imports `nk_box.py`, `nk_point.py` and `nk_fixed.py`
(fields, enclosures at weights, `grow`), never `nk_box_tau.py`.

## 1. Verdict

**N₀ may be raised to any power at or above the window (J_c + dN = 210), and the numbers at 300 are bounds.** With them
the seven samples join to Z = 0.909 and (1−Z)² = 8.2×10⁻³ > 2CR = 6.1×10⁻⁴ (section 6). Nothing else depends on 210:
own, R, high, wide, zw, C and the polynomials hold for the true H (2c). N₀ enters `nk_*.py` in `nk_box.py` lines 138,
139 and 150 only (`nk_box_probe.py` copies them for a probe). The findings:

| # | rank | where | what |
|---|---|---|---|
| 1 | gap in the argument | docstring, A_all.md §7 | "N₀ is a free choice" holds only for N₀ ≥ the window; the reason is written nowhere (2a) |
| 2 | gap in the argument | `nk_box.py join` | it ignores the samples' `freeze`: samples of f210 and f300 mixed pass (6) |
| 3 | wording | docstring | powers above the window are held by \|H̃′ − H\| ≤ 1 + g_H, not by the rows' η (2b) |
| 4 | wording | `nk_box_record.py`, A_all_second_box.md | the record keeps dN = 80, so it reads as N₀ = 210; "H frozen above the power N" |
| 5 | wording | controls XA, power, freeze | they compare at N₀ = 210 only: a fault that acts at 300 only passes (7) |
| 6 | wording | `nk_box_tau.py` weights | `good[-1:-6:-2]` keeps 1.40, which has no enclosure: samples 6, 13, 23 use 1.30 (4) |

No finding changes a stored number. Findings 1 to 4 are applied: the docstring and A_all.md section 7 state the
condition, the join refuses mixed samples, and the record names N₀. Raw output, with the tables left out here
(`logs/REPORT.md`): folder `I361-box-tau-review-sprite4` of the second raw-data repository.

## 2. The argument

H_j = (1−e)/(1+(2j+1)e), H̃_j = H_min(j,N₀), Δ = H̃ − H, E = HΦ₀(E), N the window (powers 0 to N, then a remainder).

**(a) |H − H̃| and its effect.** At real e ≥ 0 both lie in (0, 1], so 0 ≤ Δ_j ≤ 1, and Δ_j = 0 for j ≤ N₀. If N₀ ≥ N the
window's powers see the same H, and the remainder is bounded with |H| ≤ 1, true of H̃ too. So Φ̃ = H̃Φ₀ maps the same
ball into itself with the same Lipschitz constant: Ẽ lies in the ball the weighted norms were enclosed over, and **every
stored norm bounds the H̃ fields too**. For N₀ < N the powers N₀+1 to N of the iterate change by Δ, and no remainder
covers them. Then ‖Ẽ − E‖ ≤ ‖ΔΦ₀(Ẽ)‖/(1−q) ≤ x^−(N₀+1)‖Φ₀‖ₓ/(1−q): a tail above N₀ is at most x^−(N₀+1) times the norm
at weight x (equal for one term at N₀+1: `exponent`). For d, d̃ − d = Δ(RHS) + H(RHS̃ − RHS); Δ(RHS) for a column of
power j ≤ J+1 is at most x^−(N₀−J) times weighted norms (the column weighs x^(J+1), B lowers a power), for ω x^−(N₀+1).
Last K = A_e(G·Id + c·dZ), and X′F by A_e δG. The author multiplies five steps by 1.01; I keep second orders.

**(b) Powers between the window and N₀.** At real e they do not change. On an ellipse H̃′_j(e′) differs from H_j(e_c) by
at most 1 + g_H on every power above N (|H_j(e_c)| ≤ 1, |H̃′_j| ≤ g_H), and it multiplies the argument's remainder
(2.4×10⁻³¹ at weight 1, 1.7×10⁻⁸ at 1.3): "the norm beyond the window times 1 + that bound". The factor 1 + max η from
the window's rows is not needed: at m = 602, η ≤ 0.78 against 1 + g_H ≥ 2.0 on the ellipses not refused (`ellipse`).

**(c) The sample's own bounds.** `Matrices` forms h = 1/(1+e₁(2j+2)), and `Exact`, `grow` and `bounds` freeze nothing,
so the node's bounds hold for the true H. τ is the only link to the frozen function, added at the nodes and on the box.

**(d) The ellipse bound.** |H̃′_j| = |1−e′|/|1+(2j+1)e′| ≤ (1+|e′|)/(1 − (2j+1)max(0, −Re e′)), as |1+(2j+1)e′| ≥ 1 +
(2j+1)Re e′. It is largest at j = N₀, and Re e′ ≥ e_c − h(R+1/R)/2 on the filled ellipse, so |H̃| ≤ g_H = (1+high)/last
with last = 1 + min(low,0)(2N₀+1). The poles are at −1/(2j+1), j ≤ N₀: the nearest −1/421 at 210, −1/601 at 300. An
ellipse that reaches it holds a pole of f, so no B exists and ∞ is the only true answer (`ellipse` also refuses last ≤
0.05). `join` takes the least B and stops on an `IndexError` if all are ∞. At 300 R = 35 is refused by `grow` (no ball),
not by the pole.

**(e) Analyticity.** Lemma 2 never sees H̃: it is applied to the true F at each real e. H̃ enters only the Chebyshev
step, where f(e′) = X′(e′)F̃′(x̄(e′), e′) has polynomial X′, x̄ and an F̃′ analytic for Re e′ > −1/(2N₀+1), |e′| < 1 and
|ω(e′) − ω(e_c)| < ω(e_c): Ẽ is a fixed point of a map analytic in (E, e′), with constant g_H(kZ₁W/2 + R₁) < 1 on the ball
`grow` encloses, and d is a Neumann series.

## 3. The code against the derivation

`tau` (lines 46–57) is lines 134–142 of `nk_box.py` verbatim with p.N → N in three exponents, o["w0"] → mt.w0 and the
asserts → `return inf`; the fields (62–77) are lines 124–128 of `sample`. New: `Frozen` (its `.N` is read only by `last`
in `ellipse`), `bound`, the regression and `assert at >= p.N`, the condition of 2a. A line table is in `logs/REPORT.md`.

## 4. My numbers

`tau` takes my own weights (1.05 to 1.45 where an enclosure exists, q_x < 1 recomputed) and runs the chain in `arb`. The
X′ rounding term is the stored tV at 300 over 2 + Op (no X′ is here).

| sample, N₀ | author's tV, tF | mine, the author's weights | mine, my weights |
|---|---|---|---|
| 0, 210 | 1.1615×10⁻², 9.605×10⁻¹⁵ | 1.1607×10⁻², 9.150×10⁻¹⁵ | the same |
| 0, 300 | 1.1244×10⁻², 1.788×10⁻²⁶ | 1.1244×10⁻², 1.704×10⁻²⁶ | the same |
| 13, 210 | 3.480×10⁻², 1.752×10⁻¹¹ | 3.434×10⁻², 1.669×10⁻¹¹ | 1.158×10⁻², 9.02×10⁻¹⁵ |
| 13, 300 | 1.1247×10⁻², 9.739×10⁻²² | 1.1247×10⁻², 9.278×10⁻²² | 1.1247×10⁻², 1.68×10⁻²⁶ |

Sample 26 is alike (`logs/REPORT.md`). On the same weights mine is 0.953 of the author's tF (1/1.0496: the five 1.01
factors) and 0.987 to 1.000 of tV: no factor above 2. The 1900 at sample 13 is the weight: (1.35/1.30)^211 = 3000. From
210 to 300 tF falls by 1.30^−90 = 5.6×10⁻¹¹ for the author and 1.35^−90 = 1.9×10⁻¹² for me, the power of the largest
contracting weight. tV is the X′ rounding floor 1.12×10⁻² from N₀ = 250, and tF is below 10⁻¹⁷ from 265. The author's
program on a copy (tag assertion removed, a stand-in `X.npy` of the ‖X_k‖) gives the stored sample 13 at 300 to 10⁻¹³
(467 s), and sample 26's tV, tF.

## 5. The direct test

`review_box_tau.py direct`: a dense model of section 6's equations (ρ = 1/36, N = 100, Y of degree 85, coefficients
1.3^−j, ω = 4.2), with H, with H frozen at N₀ = 60, 68, 76, 84 and with H = 0 above N₀ (|Δ| = 1), at e = 5×10⁻⁴ and
4×10⁻³. In all 16 cases the change of every stage (E, c, W, Z, G, P, Y₁, Z₁, R₁, both d), of V's columns j ≤ 16 and ω's,
and of X′F is below my bound. The first stage is within 20× (E at N₀ = 60: 5.7×10⁻⁷ for 1.1×10⁻⁵), the columns within
10⁸. From 60 to 84 the bound falls by 385 and 212 at weights 1.29, 1.27 (1.29²⁴ = 450); the change, by 1100, 1300.

## 6. The join

My `join` takes the largest own, tV, tF, R of the seven samples (the other 20 are unknown, the values monotone in e), B
of sample 13, and C from `Point.curvature` of this checkout (2.10×10¹², r = 3.2×10⁻¹⁵).

| step to the box | N₀ | Z | R | ellipse, degree (columns; X′F) | (1−Z)² vs 2CR | closes |
|---|---|---|---|---|---|---|
| author's cosine | 210 | 0.964 | 5.4×10⁻¹¹ | 35, 12; 35, 18 | 1.3×10⁻³ vs 2.3×10² | no |
| author's cosine | 300 | 0.9093 | 1.464×10⁻¹⁶ | 30, 12; 30, 22 | 8.2×10⁻³ vs 6.1×10⁻⁴ | yes |
| mine, Lebesgue interpolant (constant 3.1) | 300 | 2.13 | 1.25×10⁻¹⁶ | 16, 26; 30, 26 | | no |

The factor 1/cos(πd/2N) (Ehlich and Zeller) I test against linear programs over the polynomials: the largest ratio of
the maximum to that at the 27 nodes is 1.1115, 1.4224, 1.8110, 2.3619 at d = 8, 14, 20, 24, against 1/cos 1.119, 1.457,
2.525, 5.759. Markov's rounding d²2⁻³¹ for the author's dN2⁻³⁰ gives the author's rows to every digit.

## 7. Planted faults

In the selftest of `review_box_tau.py` each exits 1: `exponent --mutate=highN0`, `ez --mutate=cosine`, `tau` with
`dropdelta`, `nocontract` (a weight without an enclosure) and `x0` (weight 1), `ellipse --mutate=pole` (R = 70, beyond
the pole, not refused), `join --mutate=mixed`. In a copy of the author's program (its exit code):

| fault | result |
|---|---|
| Td one power too low, all N₀ | exit 1, "NOT THE SAME" (tV 1.1606×10⁻² for 1.1506×10⁻²) |
| Tw one power too low | exit 0, numbers the same: Tw never exceeds Td; harmless, no control can see it |
| TE one power too high at N₀ ≠ 210 | exit 0; tF at 300 is 1.21×10⁻²⁶ for 1.63×10⁻²⁶, too small by 1.35 |
| pole read at 210 for the new B only | exit 0; B(R = 35) is 5.1×10¹⁶ for ∞, B(30) 9.4×10¹⁵ for 1.5×10¹⁶ |

XA, power and freeze compare at 210 only; sections 4 and 5 cover the dependence on N₀.
