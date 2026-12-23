# B1_ustar_M_second: a second Groenwall bound for (M), J1's stated inputs, the lowest threshold (#366)

Written by Claude (Anthropic) for t5, under Nathan Moinvaziri's direction; not checked by a mathematician.
Status words as in [AGENTS.md](../AGENTS.md). Code `solver/proof/b1_ustar_M_second.py` (record `b1_ustar_M_second.json`,
double control `b1_ustar_M_second_numeric.py`), `j1_inputs.py` (`j1_inputs.json`); raw files `I366-Msecond-sprite/`.
python-flint 0.9.0. Part 1 was committed (5099a563) before `wip/i366-M-review` was opened; §2 to §4 come after.

## 0. Verdict

- **(M)'s crude bound holds a second time, at n = e^{L₀}, for A, B, C, D** (table of §1). *Certified*, given lemma S's
  series, B5(1)'s arc amplitudes and what B1_ustar_M.md §2 lists; shared with the first code: those two. No row of mine
  is missing from the review's code and no term of its is too low (§2).
- **J1's stated inputs hold for all four chains** (§3): |C|, |C⁻¹| ≤ 1.001 with at most 6×10⁻¹¹ used, the counts hold;
  |P|∞ ≤ A + 10⁻⁶ misses by 2×10⁻¹⁰ (J1_lemma.md 60's 2.5422 holds). No threshold moves.
- **The lowest threshold is e^{63.7}** (u\* = 0.01359556, §4), from e^{65}. B7 (the implicit function step) limits every
  chain, not B8. u\* stops at lemma S's real edge 0.013662, where B7 reaches about 63.6.

## 1. Part 1: the bound (blind route)

*Field.* F_ε of B5_inner.md 1.3 (Lemma 1) in the state (P, Φ, C, ϑ), each term times z² before it is formed (a ball for
z never enters as 1/z²), differentiated in 11 tangents in acb balls. It matches the primitive M-model of 1.1 (10⁻²⁶ to
10⁻³⁵, n = 10³ to 10¹²) and Y_in's series at ε = 0 (10⁻³⁴). dW/dρ = e^{iθ}[F_ε(Y_in + W) − F_ε(Y_in)] + e^{iθ}[F_ε(Y_in)
− F₀(Y_in)]: the first bracket by the mean value theorem over Y_in(z) + half the polydisc (P 0.1, Φ
|z|, C 0.005, ϑ 0.1) and ε ∈ [0, e^{−L₀}] (every nonlinear term and the ε-part in one Jacobian), the second is ε times
the ε-derivative (ϑ row: Ξ(Y_in)). The ϑ diagonal −(n + 1)ρ/2 is exact; a floor M_ϑ keeps that row out.

*Weights.* In t = 1/s₀ − 1/ρ the stiff term is the constant ½ cos θ (t_end = 40.7 at C). Maximum norm, w_j = s_j ρ^{a_j}
e^{σS}, S′ = ½ cos θ, a = (Φ 0, P 1, C 1, ϑ 1), σ = 1 where cos θ > 0.05; row j: Re(diagonal) + Σ|K_jk| w_k/w_j −
w_j′/w_j; 94 slabs of θ, 8 cells each, inside lemma S's D. With m_Φ = |z| and P, C, ϑ unweighted the Φ ← P, C couplings
are ρ⁻² and the same sums give G = 3.3×10³ (A), 6.8×10³ (C); equal weights 42, 90; P, C ∝ ρ: O(0.1) per unit t, G −
stiff = 1.98, 3.38, 2.50, 1.10 (the Φ block's growth plus couplings). A search over s_P, s_C, s_ϑ picks the best; any
choice is rigorous.

| chain | L₀ | G (mine; review) | stiff | ln n₁ (mine; review) | ln(bound/half ball) at e^{L₀} (mine; review) |
|---|---|---|---|---|---|
| A | 73 | 13.20; 14.97 | 11.22 | 27.28; 28.39 | −45.72; −44.61 |
| B | 67 | 20.49; 23.24 | 17.11 | 34.47; 36.66 | −32.53; −30.34 |
| C | 65 | 22.83; 27.93 | 20.33 | 38.52; 41.52 | −26.48; −23.48 |
| D | 78.5 | 6.10; 6.58 | 5.00 | 19.60; 19.99 | −58.90; −58.51 |

**Controls** (`--chains=C`, exit 1 each): `--mutate=stiff` (Φ diagonal sign: K_ΦΦ = ½ fails), `ball` (radii × 100: |C −
1| < ½ fails), `jac` (K_ΦP₋₁ / 100: the numerical derivative at random points of the ball leaves its enclosure by 0.16),
`ustar` (1.02 r_p²/√2: a cell leaves D), `fieldterm` (a field term dropped: primitive check 8×10⁻³), `stiffacc` with
`--numeric` (stiff growth counted as decay: observed 4×10⁻¹⁴ of the ball, bound 6×10⁻²³). `--numeric` integrates the
exact difference equation (my field, LSODA, arc data x_j m_j / n, random phases, n = e^{L₀}) at θ = 0, 1: observed /
bound 0.013 to 0.33.

## 2. Against the review (`b1_ustar_M_rev.py`, opened after the commit)

Its G − stiff is 3.75, 6.13, 7.60, 1.58 (mine 1.98, 3.38, 2.50, 1.10). Differences, all of them. (1) Weights: review (P
½ρ, Φ ρ, C 0.01ρ) in W; mine (4 to 32 ρ, 1, 0.1 to 1 ρ, ρ) with a stiff factor shared by all rows. (2) Jacobian: review
sup |∂(zG⁰)/∂Y| over the half ball (largest J_ΦP, J_ΦC, J_ΦΦ 15.86, 49.07, 4.41 in ρ units) plus ℓ_j (Schwarz in τ,
Cauchy on the full ball); mine the exact field's derivative over [0, e^{−L₀}] × half ball (20.3 to 21.5, 81 to 96, 3.1
to 3.2 as |K|/ρ, the last the real part of the diagonal), so its ℓ_ϑ (10⁻¹⁴) is my K_Φϑ ≤ 9×10⁻³, the dependence Lemma 2
cancels at ε = 0. (3) b-mode: review slaves it by the kernel ≤ 1 and Cauchy Lipschitz constants; mine keeps its row and
a floor. (4) Forcing: review Lemma 3's formula (R_Φ, R_C, T_F: 74 to 193, 3.35 to 3.40, 3.5 to 3.6 in the `b5_real`
records); mine the ε-derivative of the exact field (2.1×10³ to 3.6×10³, 3.58 to 3.66, 4.28 to 4.32: dependency in the
cancelling 1/z² terms). (5) Cells: review boxes that stick out of D (valid); mine inside D. (6) Domain: review Σ|C_ν −
δ| < ½; mine each < ½ and every inverse a finite ball. (7) Row sums: review adds per-entry suprema per class; mine per
row. Its entries are not below the truth: at ρ = 0.0086, θ = 0.3 its Φ₋₁ row sums over the P, C columns are 20.5 and
68.1, my enclosures 25.1 and 95.5, the largest of 400 corner states of the half ball over R_out 20.3 and 57.5. Its
planted flow (ln A ≤ 21.31) is below my G.

## 3. Part 2: J1_lemma §8's inputs (`j1_inputs.py`, exit 0; `--mutate=region`, `count`: exit 1, 1)

J1 uses them in H1 (J1_lemma.md 59 to 61; `j1_close.py` 90 to 98): b_S = EΛ⁻¹C⁺ψ_Φ(x₁), ψ_P = C⁺⁻¹(v_V + v_S − [v_c P⁻])
at x₁ = n^{0.3}, z₁ = n^{−0.4}, with ρ₁ = (1 + x₁)²/n. Enclosed: the square |Re z|, |Im z| ≤ ρ₁(n) (ρ₁ ≤ 5.1×10⁻¹² at
L₀; also ln n = 55, 40): C = lemma S's C + η + the ball x_C/n of B5(1). For A, B, C, D: max |C_ν − δ| = 9.5×10⁻¹³,
1.0×10⁻¹¹, 2.3×10⁻¹¹, 1.1×10⁻¹³; Σ|C_ν|, the norms of X ↦ [C X] and of its inverse exceed 1 by at most 1.6×10⁻¹²,
1.8×10⁻¹¹, 4.0×10⁻¹¹, 1.8×10⁻¹³ (Σ|C_ν|), 2.5×10⁻¹², 2.7×10⁻¹¹, 6.1×10⁻¹¹, 2.8×10⁻¹³ (inverse); at ln n = 40 still
1.4×10⁻⁶: 1.001 holds. Harmonic counts (largest number of pairs): odd set 2 (stated 2, the ℓ¹-to-sup factor), even set 3
(3), even × odd → odd 2 and odd × odd → even 2 (stated 3 in `3*P*vc`, `3*(P + 0.1)*cP`: valid, loose), even × even →
even 3 (3). **Fails:** |P⁻|∞ ≤ A_HAT + 10⁻⁶ (`j1_close.py` 95) ignores P − P(0) = O(z): over the real box A ± 10⁻⁶ the
supremum is A_HAT + 10⁻⁶ + 2.3×10⁻¹⁰ at C; moves c_P by 10⁻¹⁰ relative, against r_tot margins of 0.14 to 0.38.

## 4. Part 3: the lowest threshold

*Forecast* (`forecast.md`): B7 limits at 64.80, B8 at about 64; best chain u\* = 0.0134, L₀ = 64.2, ln n₀ = 64.2 ± 0.4.
Chain C, closing ln n of each hypothesis (C's records at L₀ = 65; probes of `b5_bounds.py`, `b8m_scan.py` at the ln n
named):

| hypothesis | closes from ln n |
|---|---|
| lemma S, path in D, path constants, L′, Lemma P, F′'s ball (20 max x ≤ XBALL) | n-free |
| B5(1) at the start edge 0.0020936; LC arc (record); (M) (this code; the review) | below 30 (fails at 20); 45; 38.5 (41.5) |
| (H8)(ii) of B8 at ρ_max 0.0089 / 0.0092 | below 50 / below 63 (lowest runs; closes at 50 to 64); forecast 64: wrong |
| B5(1) at Z = 0.0089 (J1's H2(a)) | 56.5 (fails at 56) |
| J1 r_tot < 1, G5 split (grid 0.5; as written 90.0); J1 H2 pad 10⁻⁹ (\|W\|/z = 4.0×10⁻¹¹ at 65) | 60.0; 61.8 |
| **B7** (`ift.json`) | **64.80** |

B7: ln n₀ = ln C_E + ln κ_V + ln‖l̃‖ − ln min_{∂X}|J_D| − ln(1 − κ_V ε_L) = 52.98 + 0.61 − 13.40 + 24.36 + 0.21 = 64.75
(grid 0.05: 64.80). Only ln C_E (F′'s flow) moves with u\*; 24.36 is Theorem A's box (h = 10⁻⁹), not an option. So
e^{65} was the records' L₀: C at L₀ = 64.8 closes (E3). Chains of `b1_ustar_chain.sh` (E4 to E6 without its controls,
which E1 to E3 ran), r_p 0.139, r1 0.00888, δ_ref (1, 1000, 10, 20), pad 10⁻⁹:

| chain | u\* (ξ²) | c | L₀ | ln C_E | B7 ln n₀ (forecast) | J1 split from | H2 need | F′ max x |
|---|---|---|---|---|---|---|---|---|
| E3 (= C) | 0.012996 | 0.2036 | 64.8 | 52.98 | 64.80 (64.80) | 60.0 | 4.0×10⁻¹¹ | 4.8×10⁵ |
| E2 | 0.01317904 | 0.2110 | 64.6 | 52.61 | 64.40 (64.4) | 60.5 | 8.9×10⁻¹¹ | 5.6×10⁵ |
| E1; E5 | 0.01350244 | 0.2240 | 64.2; 63.9 | 52.00 | 63.80 (64.0; 63.80) | 61.5 | 3.6; 4.9×10⁻¹⁰ | 7.2×10⁵ |
| E6 | 0.01354896 | 0.2258 | 63.7 | 51.92 | 63.75 (63.72) | 61.5 | 6.9×10⁻¹⁰ | 7.5×10⁵ |
| **E4** | 0.01359556 | 0.2277 | 63.7 | 51.84 | **63.65** (63.65) | 61.5 | 7.9×10⁻¹⁰ | 7.8×10⁵ |

E4 was run again from scratch with its controls (labels, flows, J1's split, B7, each caught): every number is the same.
A second reader finds that its hypotheses hold ([B1_ustar_E4_review.md](B1_ustar_E4_review.md)). Every hypothesis closes
in E1 to E5 at its L₀; E6's B7 (63.75) is above its L₀: e^{63.75}. **Best: E4, n₀ = e^{63.7}, C₇ = e^{42.34}**, all
records in `chains/e4`. Behind B7 in E4: H2's pad (7.9×10⁻¹⁰ of 10⁻⁹, closes to 63.46; 10⁻⁸ gains 2.3), J1's split
(r_tot 0.9985 at 61.5). **What stops it:** lemma S's real edge r_p²/√2 = 0.013662 (E4 is at 0.995 of it): B7 falls 1.6
per 0.001 there, to about 63.6. r_p = 0.140 (edge 0.01386) doubles R_Φ (440 at u\* = 0.0138, against 218), which costs
more in ln C_E than u\* gains. Next: L₀ = 63.65 (not run: about 80 of the 90 minutes are used). Status: *certified* on
the conditions of [B1_ustar.md](B1_ustar.md) §0, (M) now twice computed, J1's inputs enclosed except |P|∞; E4's records
have a second reader, those of E1 to E3, E5 and E6 have none.
