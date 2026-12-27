# A_all_q_ball: the 2% on E's contraction constant, q(r) < 0.95, and "7e-17 apart" (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. The lemma of section 2 was derived again by hand in a
second reading on 2026-12-27, which found it right; no expert has read it. Code
`solver/inner_conv/q_ball.py`; tables `data/q_ball_rows.csv`, `q_ball_arb_*.csv`, `q_ball_stored.csv`,
`q_ball_centers.csv`. Notation of [A_all.md](A_all.md) 1 and 7.

**Verdict.**
1. *The 2% of section 7:* **closed under a stated condition.** The acceptance tests (q < 0.9; ε < 10⁻⁹ in the node's own
   frame, ε < 10⁻² in a moved frame) cap ε only. They bound neither X = ‖P − 2E‖ from below nor θ = ‖W‖/‖Z‖ from above.
   X ≥ 7 is proved (section 3). The condition is θ ≤ 3.9; every field computed here has θ ≤ 0.15 (*numerical evidence*,
   on a grid). Then the rise is at most 1.0010 for every ε the program accepts: a factor 20 below 1.02.
2. *q(r) ≤ q(ρ) < 0.95:* **closed**, for every D ≥ 175 (boxes 1 to 5), section 6.
3. *"7e-17 apart":* **open as a quotation**: no stored file holds it. The two runs' centers are within 4.7×10⁻¹⁷ (box 1)
   and 6.0×10⁻¹⁷ (box 3) of each other, computed here (section 7).

## 1. How q is formed

`nk_point.py` (1b21213ef, line 41) has, with r = ρx, t = e₁r, a = er, and in the norm of the moved state (the sum of
|f_{j,μ}| x^j e^{σμ}):

```math
q_0 = tX + (1 + tE_m)\,\tfrac a2\, z m,\quad X = \|P - 2E\|,\ E_m = \|E\|,\ z = \|Z\|,\ m = \|W\|,\qquad q = 1.02\,q_0 .
```

With ε = ‖Φ(E) − E‖/(1 − q) it accepts when q < 0.9 and ε < `most`: 10⁻⁹ in `defect`, 10⁻² in `Exact`, whose moved
states that fail the assert are skipped. The lines are the same at 83eee7bdd^, 6efbc32e1 and 127a62bd8. `margin` uses 32
weights: (0, 1), (σ, 1) for σ = 0.05 … 0.85, (0, x) for x = 1.05 … 1.70.

## 2. The lemma

**Lemma.** Let ε > 0, g = e^{rε/2}, θ = m/z, φ = θεg/2. For ‖E′ − E‖ ≤ ε, the constant at E′ is
q(E′) = t‖P′ − 2E′‖ + (1 + t‖E′‖)(a/2)‖Z′‖‖W′‖. Then q(E′) ≤ Q(ε), where Q is `s.q1` of 127a62bd8 (z₁ = z + m(g − 1)/r):

```math
Q=t\big(X+2\varepsilon+\tfrac a2(z_1-z)(z_1+z)\big)+(1+t(E_m+\varepsilon))\tfrac a2 z_1 m g,\qquad
\frac{Q}{q_0}\le 1+\max\Big(\frac{2\varepsilon}{X},A\Big),\quad A=g(1+\varphi)-1+\frac{t\varepsilon g(2+1.5\varphi)}{1+tE_m}.
```

To first order A = ε((r + θ)/2 + 2t). *Proof.* Φ′(E′)h = H[(1 + e₁uE′)δP + e₁u(P′ − 2E′)h], δP = euZ′δZ, δZ = B(W′Ih).
With |H| ≤ 1, ‖u·‖ = r‖·‖, ‖B‖ ≤ 1/r, ‖I‖ ≤ r/2 its norm is at most q(E′)‖h‖. Next c′ = c·e^{I(E′−E)}, so ‖W′‖ ≤ mg, and
Z′ − Z = B(W(e^{I(E′−E)} − 1)) has norm at most m(g − 1)/r: ‖Z′‖ ≤ z₁ (the additive part). P′ − P = (e/2)u(Z′² − Z²) has
norm at most (a/2)(z₁ − z)(z₁ + z), and ‖E′‖ ≤ E_m + ε. That is Q. Put S = azm/2, u₁ = tX, u₂ = (1 + tE_m)S. As g − 1 ≤
(rε/2)g, z₁ ≤ z(1 + φ), and (a/2)z²φ(2 + φ) = Sεg(1 + φ/2). So Q − q₀ ≤ 2tε + u₂A, and (2tε + u₂A)/(u₁ + u₂) ≤
max(2tε/u₁, A). ∎

## 3. What the tests give

- **X from below (proved).** The u⁰ part of P − 2E is (1 − 2H₀)P₀ up to the residual d ≤ ε, with H₀ = 1/(1 + 2e₁) and P₀
  = Y₀²/2. In every weight the norm is at least the μ = 0 coefficient |Y₀,₁|², so X ≥ ((1 − 2e₁)/(1 + 2e₁))|Y(0,1)|² −
  2ε ≥ 7.1: |Y(0,1)| ≥ 2.7192 on all five boxes (`cone_range.csv`, Y01_lower). So 2ε/X ≤ 0.003 at ε = 10⁻².
- **θ from above (not given by a test).** From Y = A_e(cZ) up to the defect, θ ≤ ‖c‖² max|A_e| + ‖c‖‖F₁‖/z, and no test
  bounds ‖c‖ at a weight. A ratio of 1.02 at ε = 10⁻² needs (r + θ)/2 + 2t ≤ 2, that is θ ≤ 3.9.

## 4. The check

| source | points | largest bound, ε = 10⁻² | smallest ε for 1.02 | largest θ |
|---|---|---|---|---|
| program's stored norms, weight (0,1), boxes 1, 2, 3 (`stored`) | 111 nodes | 1.000953 | 0.208 | 0.150 |
| float64 fields, 32 weights, σ ≤ 0.25: box1 (D ≥ 2002) | 25 nodes, 24 middles, 2 ends | 1.000935 | 0.212 | 0.147 |
| box1p (second field file) | the same | 1.000935 | 0.212 | 0.147 |
| box2p (D 771 to 2002) | the same | 1.000940 | 0.211 | 0.148 |
| box3 (D 299.6 to 771) | 61 nodes, 60 middles, 2 ends | 1.000952 | 0.208 | 0.150 |
| python-flint fields, 32 weights, σ up to 0.85: boxes 1, 1p, 2p, 3 | 9 nodes | 1.000952 | 0.208 | 0.150 |

The float64 fields carry noise of 10⁻¹⁶ in each harmonic, which e^{σ·115} lifts to O(1) at σ = 0.3, so those rows stop
at σ = 0.25. The python-flint rows use `review_box4_fields.py` (200 bits, from the equations, none of nk_point.py).
Float64 and flint agree to 10⁻⁶ at the weights both have. The model matches the stored norms of box 1 node 0 to 1.5×10⁻⁵
(Y) … 9.4×10⁻⁴ (G) (`model`), and q at node 24 to the program's (σ = 0.40: 9.7×10⁻⁵ against 1.0×10⁻⁴). The program
itself at box 1 node 24 (D = 2.03×10⁶, `program`, stopped at 25 min) encloses E for σ ≤ 0.40 and x ≤ 1.20 and refuses σ
≥ 0.45: largest ε 2.3×10⁻⁴, rise 1.0000186; the lemma at that ε gives 1.0000192. The only stored radii besides: box 4,
at most 1.0×10⁻⁵ (raw I361-box4-win2). `check` (60 random centers and balls, the rise found by search on the sphere)
stays below the bound and reaches 0.37 of it; its controls `--mutate=noadd|zw|eps10` and `rows --mutate=eps100` exit 1.

`State` is not run between the nodes; the middles and ends differ from the nodes in the fourth digit. That is a grid,
not a proof for every e. The lemma holds up to the "smallest ε" column (0.208), twenty times what the program accepts.

## 5. The second field file's box (A_all_modes_box.md line 164)

The lemma covers it: the acceptance lines are the same in the code older than 83eee7bdd, and the `box1p` rows are in the
table (51 points by float64, node 24 by python-flint).

## 6. q(r) ≤ q(ρ) < 0.95 (A_all_modes_disc.md 4.3)

Each ‖f‖_s = Σ|f_{j,μ}|s^j rises with s, and q(s) = ½β‖Z₁‖_s‖W‖_s + ‖R₁‖_s is a sum of products of them, so q(r) ≤ q(ρ)
for r ≤ ρ. Next ‖Z₁‖ ≤ eρ(1 + e₁ρ‖E‖)‖Z‖, ‖W‖ ≤ ‖c‖‖Y‖, ‖R₁‖ ≤ e₁ρ(‖P‖ + 2‖E‖). So q(ρ) ≤ β q_p, β = 20/19 ≥ 1, with q_p
= (eρ n_Z n_c n_Y/2)(1 + e₁ρ n_E) + e₁ρ(n_P + 2n_E) and n_P = (n_Y² + eρ n_Z²)/2: that is `lipschitz` of
`cone_range.py`, on norms that hold for every solution in the ball (E's ball and the ball of Y, ω). `center_norms`
returns None for q_p ≥ 0.9 (line 275), and a row of `cone_range.csv` has ok = 1 only if all 32 intervals pass: all 15
rows, boxes 1 to 5, have ok = 1. So q(ρ) < 0.9 × 20/19 = 0.9474. The printed maxima of q_p are 0.0217, 0.0557, 0.1404,
0.2049 for boxes 1 to 4 (raw I89-cone-sprite `run_final2.log`): q(ρ) ≤ 0.216 for D ≥ 200. Box 5 (D 175 to 200) has no
printed maximum; its row passes the same test.

## 7. "7e-17 apart" (A_finite_D_cone_review.md 5)

No stored file, join log or CSV holds 7e-17. `nk_box_joins.csv` has 6.3e-19, 1.4e-17, 1.4e-17, 4e-25 between neighbors,
and `compare_centers.py` (raw I361-box4-mm5) 3.0e-17 for box 3 against a rebuild. `q_ball.py centers` (exit 0;
`--mutate=scale`, exit 1) bounds, for every s in [−1, 1], the distance of the certified center from the later run by Σ_k
(ℓ¹ of ΔY_k) + Σ_k |Δω_k|: 4.7×10⁻¹⁷ (box 1: raw I361-modebox-mm5 against I89-cone-sprite `box1p`) and 6.0×10⁻¹⁷ (box 3:
I361-box4-mm5 against `box3p`), in the norm of A(ρ). Box 2's earlier center is not stored.
