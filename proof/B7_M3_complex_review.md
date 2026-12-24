# B7(3) over complex p, second reader (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/b7_M3_complex_check.py`, raw
`I364-b7m3-cr-sprite/`. python-flint 0.9.0, FLINT 3.6.0, scipy 1.18.1. Status words as in [AGENTS.md](../AGENTS.md). §§1
and 2 were committed before `b7_M3_complex.py` and [B7_M3_complex.md](B7_M3_complex.md) were opened.

## Verdict
- **Quote** (*conditional*): *for n ≥ e^{102.5} on the chain with a path target at u\* = 0.00855, exactly one p_n in
  X(3) solves the outer selection condition at three harmonics, and |p_n − p\*|_∞ ≤ e^{77.7}/n* (J1 chain: e^{128.4},
  e^{103.6}/n). κ = 1.0000073 is a ratio of two arb bounds, not a sensitivity of the label to p. Krawczyk alone (§4)
  gives existence and uniqueness from ln n ≈ 100.9.
- **Hypotheses**, beyond B7_M3.md's (Theorem A(3), lemma 6a, A2 once, B8(3), LC(3), the J-arc (*numerical evidence*),
  Braaksma, H2 on the chain, lemma L(3) with its tail): (a) lemma S's tube over the *discs* |δ_j| ≤ 2×10⁻⁹ about x̂ (the
  author's `tube`; not proved at the squares' corners, 2.83×10⁻⁹, not needed: the hull is 1.783×10⁻⁹); (b) the author's
  complex records of H2, paths, peak, region, Ẽ, ℓ̃ (**one reader; not reproduced here**); (c) Y⁻(p) := conj Y⁺(p̄) and
  the rows −ν of ℓ̃, Ẽ by reflection (§1 row 4); (d) B8(3), LC(3), (H8)(ii), the J-arc at 1.5×10⁻⁹ about p̂ only, which
  covers the 1.0×10⁻⁹ the Cauchy discs need. **Dropped: the degree step** (A1, the k frame, σ_t); lemma 6a and A2 stay,
  they identify zeros of F with the outer condition.
- **Reproduced** by my own flow (§2) at 8 complex points of 2×10⁻⁹ and 8 of 5×10⁻⁷: R̃, (I+R̃)⁻¹, Σ, V, Λ below the
  polydisc records, V(I+R̃)V⁻¹ inside their balls, holomorphic in p to 2×10⁻¹³. The label moves ≤ 1.1×10⁻⁸ over the
  polydisc; κ − 1 is 360 to 490 × that: wrap of the balls. All four parameters were varied.
- **Found** (§3): five findings, none moves a number by 10⁻⁶ (largest: ℓ̃ over a real box, κ_Q 1.0000065 →
  1.0000069); the 1000 × control exits 1 for another reason than its name.

## 1. By hand, written blind: what from lemma S's tube to `close` uses that p is real
x = p̂ + Tξ, ξ ∈ B = Π[−w_j, w_j], w = (10⁻¹⁰, 10⁻¹⁰, 4×10⁻¹⁶, 4×10⁻¹⁶), T = [[I, 0], [C, I]], |C| = (0.142, 0.245;
0.0045, 0.0206). Cauchy at a real ξ in direction j reads Q on ξ + ζe_j, |ζ| = r_j: a **plus-shaped set**, not a
polydisc. In p: Re δp_i ≤ Σ_k|T_ik|w_k + |T_ij|r_j, Im δp_i ≤ |T_ij|r_j about p̂; the record's polydisc is about the
lemma S centre x̂, |x̂ − p̂| = 3.7×10⁻¹⁰, 1.4×10⁻¹⁰, 1.8×10⁻¹¹, 1.1×10⁻¹². So b ≥ max_{i,j}[Σ_k|T_ik|w_k + |T_ij|r_j] +
|x̂_i − p̂_i| (row A: w₀ + r₀ + 3.69×10⁻¹⁰). With r_j = 9w_j (X_ℂ = 10 X(3)): **b = 1.369×10⁻⁹** for squares and for
discs (T is real); if X_ℂ is the product of squares of half-width R_j and the label side a disc, √2R_j + 3.69×10⁻¹⁰ =
**1.783×10⁻⁹**. The record's 2×10⁻⁹ covers both (1.46, 1.12). Σ_j w_j/r_j = 4/9 is κ's weight.

| # | real-p use | replacement at Im p ≠ 0 | size at b = 2×10⁻⁹ |
|---|---|---|---|
| 1 | tube: "convex in δ, so a corner" (real sign vectors); bounds monotone in b (use the hull b) | \|c₀\| + bΣ\|∂ᵢc\|, ×√2 on a square: `--corners=0` | ρ_box ≈ 5×10⁶ to 7.7×10⁶ against 1.96×10⁶ (tube share of the flow ≲ 10⁻¹²) |
| 2 | P₋μ = conj P_μ, C₋ν = conj C_ν; pairs λ, λ̄ with equal Re; `sym=True` weights | P₋μ(p) = conj P_μ(p̄); V, Λ, μ over the ball with no pairing; weights from the max of L_{a,b}, L_{−a,−b} | Re λ shifts ≤ 3×10⁻⁸ (§2) |
| 3 | \|z^{iνω}\| = 1 on real z | z^{−ν Im ω}, Im ω = 3.88 Im(ω/ω_∞) ≤ 1.1×10⁻⁸: 1 ± 3 Im ω ln(1/z) ≤ 2.5×10⁻⁷ on [z₁, u\*]; on (0, z_s] unbounded as z → 0, the tail's ∫z^{δ−1} moves by ε/δ | ε_L ≲ 1.5×10⁻⁷ |
| 4 | Y⁻ = conj Y⁺; A1, A2; Re, Im J_ν | Y⁻(p) := conj Y⁺(p̄); F^ℂ = ((J_ν − J_{−ν})/2, (J_ν + J_{−ν})/2i) + Q alike: rows −ν needed, equal to rows ν at p̄ on a conj-closed polydisc | 0 |
| 5 | "every real p" in lemma C′, (M), `seg`, `region`, `peak`, H2 cells | pointwise in p; cells over the complex box (acb, Im radius); (S1)'s n₁ uniform in p (by hand) | wrap ∝ b: radius of I + R̃ 7.3×10⁻⁷ → 3.0×10⁻⁶ |
| 6 | corners of A(3)'s Krawczyk; the degree step (A1/A2) | untouched (real p); uniqueness uses neither except F^ℂ | 0 |
| 7 | J-arc, B8(3), LC(3) at real p | not seen run before §3; d_H1 = 1.8×10⁻¹³, d_start = 1.3×10⁻⁴ move ≲ 10⁻⁸ | status stays *numerical evidence* |

## 2. My numbers: point values at complex p (`run`, `analyze`; DOP853 rtol 10⁻¹², z₁ = 5.043×10⁻⁴, u\* = 0.00855, no tail)
**Shared**: python-flint, `fixed_point_M.setup_M` (Y_N at any acb x), `j1_labelflow_M3_rev.vector_field`/`assemble_Z`
(the model), the real record. **Not shared**: panels, balls, tube, Cauchy, the author's driver. At the centre V(I+R̃)V⁻¹
is within 1.3×10⁻¹³ of the real record's `raw_mid`; ‖R̃‖ 0.5779308 (bound 0.5779321), ‖(I+R̃)⁻¹‖ 1.1121790 (1.1121805),
Σ 1.5697063 (1.5765301); 51 s a point.

| set (points) | rise of ‖R̃‖ | of ‖(I+R̃)⁻¹‖ | of Σ | of μ_hi |
|---|---|---|---|---|
| \|δ_j\| = 2×10⁻⁹: 4 phases + 2 corners (6); first-order worst corners (2) | +2.9×10⁻⁹; +3.3×10⁻⁹ | +1.3×10⁻⁹; +2.3×10⁻⁹ | +3.1×10⁻⁹; +3.6×10⁻⁹ | +2.9×10⁻⁸ |
| 5×10⁻⁷: same (6) + worst (2) | +7.3×10⁻⁷; +8.3×10⁻⁷ | +3.3×10⁻⁷; +5.8×10⁻⁷ | +7.8×10⁻⁷; +9×10⁻⁷ | +7.2×10⁻⁶ |
| 2×10⁻⁶ (1000 ×): same (6) + worst (2) | +2.9×10⁻⁶; +3.3×10⁻⁶ | +1.3×10⁻⁶; +2.3×10⁻⁶ | +3.1×10⁻⁶; +3.6×10⁻⁶ | +2.9×10⁻⁵ |

Derivatives per unit (step 10⁻⁶, one real parameter; A, ω/ω_∞, B₃, C₃): ∂‖R̃‖ −0.093, +0.911, −0.150, +0.050;
∂‖(I+R̃)⁻¹‖ +0.142, +0.376, −0.014, +0.098; ‖∂(I+R̃)‖ 0.25, 2.96, 0.35, 0.16; ∂μ_hi 2.75, −0.02, 0.19, 0.01. The complex
points agree with the first-order series of these to 1.7×10⁻¹³ (5×10⁻⁷: 6×10⁻¹¹; 2×10⁻⁶: 5×10⁻¹⁰): I + R̃ is holomorphic
and moves ≤ Σ‖∂_j‖|δ_j| ≤ 1.05×10⁻⁸. From z₁ = 10⁻⁴ (‖R̃‖ 0.6158286) the same derivatives and rises (≤ 3.5×10⁻⁹): the
true tail is as insensitive. **κ − 1** (author, ‖R̃‖: 6.5×10⁻⁶ at 2×10⁻⁹, 2.2×10⁻³ at 5×10⁻⁷) is 360 × and 490 × my
first-order bound (1150 × and 1500 × the measured rise): the wrap, as J1_flow_M3 6 says. **Against the records**
(`compare`, `frame`; at 2×10⁻⁹ ‖R̃‖ ≤ 0.5779359, ‖(I+R̃)⁻¹‖ ≤ 1.1121849, Σ ≤ 1.5765334; at 5×10⁻⁷ 0.5792004, 1.1136743,
1.5776439): all 8 points of each are below, V(I+R̃)V⁻¹ lies in the ball (entry distance ≤ 1.1×10⁻³ of the radius), and
‖V‖, ‖V⁻¹‖, μ_hi, μ_lo, δ of 7 points at 2×10⁻⁹ are inside the record's frame (μ_hi 2.237008603 against 2.237008634).

## 3. The author's code and note, read line by line (after §§1 and 2)
1. `b7cx` never calls `patch_complex()`: `ell_bound_M3` builds `Inner(box = 2e-9)` over the real box, so ℓ̃, V, Λ,
   C(u\*) are real-box. With the patch (my `t6`, ln n = 102.5): κ_ℓ 1.0000018 → 1.0000022, κ_Q 1.0000065 → 1.0000069.
   The note says every step was re-run complex. *Since fixed* (t5): `b7cx` widens the box in the complex pass only (my
   `t6` widened the real pass too): κ_ℓ 1.0000026, κ_Q 1.0000073 on this chain, 1.0000081 on the J1 chain.
2. `close --jarc=b8m3_lcj_arc_M3_L82.json` and `start --h8=j1_close_M3_h8.json` read the real records; `b8/*_1.5e-9` is
   read by nothing. Equal anyway: θ = 0.0145573300 both, ‖Λ⁻¹‖ 5.69×10⁻¹⁵, δ_Φ 198.823, 185.693, 182.106, 181.415 (ln n
   66 to 100).
3. B8 (LC, (H8), J-arc) ran at 1.5×10⁻⁹ about p̂ only ("everything still passes at 5×10⁻⁷" is the label side and J1).
   The tube is a Taylor model in |δ_j| ≤ b (`Ctx.setup`); the flow's boxes are squares: "|Re|, |Im| ≤ b" is too wide.
4. "Label flow at 1.5×10⁻⁶ exits 1" is lemma S's ball-run gate (F + lip ρ ≥ ρ), not a label bound: my same-phase points
   at 2×10⁻⁶ still lie below the 2×10⁻⁹ record (its bounds hold to ≈ 1500 ×). "b7cx at 128.3, clean" tests the degree
   threshold. The raw `controls_cx.json` is an older 18-row run (`b7cx C_E ×10⁶` got 3); the 22 of 22 are in the
   repository's JSON. Not a fault: κ = polydisc bound ÷ real bound is what Krawczyk uses. B7_M3.md's Krawczyk 100.7 has
   the tail-free N_ℓ and ‖(I+R̃)⁻¹‖ = 1.1122; with the tail (6.91×10⁻⁶, 1.2365) it is 100.86.

## 4. Krawczyk by hand at ln n = 102.5, u\* chain, tail kept (ε_L = 0.1005; `krawczyk`)
E_n = e^{87.457−102.5} = 2.93×10⁻⁷; Q_ν = ℓ̃_ν ‖(I+R̃)⁻¹‖ E_n = 2.70×10⁻⁶ · 1.2365 · E_n = 9.8×10⁻¹³, 2.5×10⁻¹² (ν = 1,
3; ℓ̃ = ℓ̃₀(1 + 0.7366) + rest, B7_M3.md 4). Row i needs margin_i > Σ_k|Y_ik|Q_k/w_i · (1 + κ Σ_j w_j/r_j), Σ_j w_j/r_j
= 4/9, ‖Y_i‖₁/w_i = 5.3×10¹⁰, 4.8×10¹⁰, 2.5×10⁸, 2.5×10⁸:

| row | margin without Q | real term | Cauchy term (κ = 1) | left at κ = 1.0001 | κ that exhausts it |
|---|---|---|---|---|---|
| A, ω/ω_∞ | 0.9946, 0.9971 | 0.0673, 0.0561 | 0.0299, 0.0249 | +0.897, +0.916 | 31, 38 |
| B₃, C₃ | 0.7783, 0.7781 | 0.0006 | 0.0003 | +0.777 | 2800 |

**Only the Cauchy term carries κ**, in rows A and ω/ω_∞ (Y is large there); the real term and C₇ carry none. The
measured κ spends 2×10⁻⁷ of 0.9: room 4×10⁶ in κ. Smallest ln n of K(B) ⊂ int B (existence **and** uniqueness): 100.86
(b7_core's single N_ℓ; 100.18 componentwise) for κ ≤ 1.0025, 102.19 at κ = 10, 104.31 at 100; J1 chain 126.77. These lie
below the degree step's 101.65 and 127.55 (review 3): **the step is not needed**; 100.86 > 100 = the chains' ln n.

## 5. Controls (exit 1 = caught), not done
`run --mutate=conj` + `analyze` 1 (holomorphy residual 2.1×10⁻⁷ against 10⁻¹¹); `compare --mutate=rec1e-3` 1; `compare`
of the worst-phase points of 2×10⁻⁶ against the 2×10⁻⁹ record 1 (entry 1.12 to 1.135 radii; same-phase points: 0);
`frame --set=big` 1 (μ_hi 2.237037 > 2.237009), `--set=small` 1; `krawczyk --kappa=100` 1, `--mutate=E1e6` 1; clean runs
0. **Not done**: Ẽ, ℓ̃, H2, tube, J-arc, B8 over complex p by a second program; u\* = 0.0045, 0.0072; b > 5×10⁻⁷.
