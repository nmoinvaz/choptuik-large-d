# B7(3): the label side over complex p (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/proof/b7_M3_complex.py` (+ `.sh`, `_b8.sh`, `_controls.sh`), records `b7_M3_complex_*.json`, raw
`I364-b7m3-cx-sprite/`, `I364-b7m3-cr-sprite/` (`b7cx`). python-flint 0.9.0, FLINT 3.6.0. Second reader:
[B7_M3_complex_review.md](B7_M3_complex_review.md). A ratio below is a ratio of two arb upper
bounds, not a spread over fit choices.

## Verdict

- **κ = 1.0000081 over the polydisc that covers X_ℂ, so B7(3)'s uniqueness no longer waits for it.** Every step between
  lemma S(3)'s tube and `close` was re-run over the complex box Re, Im ∈ [−b, b] about x̂, at b = 1.5×10⁻⁹ and 2×10⁻⁹,
  then 5×10⁻⁷. κ = bound over the polydisc ÷ real bound, at b = 2×10⁻⁹ (1.5×10⁻⁹): ‖R̃‖ 1.0000065 (1.0000043),
  ‖(I+R̃)⁻¹‖ 1.0000040 (1.0000027), ρ_R 1.0000201 (1.0000133), Ẽ 1.0000015 (1.0000010), ℓ̃ 1.0000026 (1.0000017), the
  product in \|Q\| 1.0000081 (1.0000054); 1.0000081 is the J1 chain's and the chain to u\*'s is 1.0000073 at the same
  2×10⁻⁹ (`b7_M3_complex_summary.json`, box 2e-9, `b7_J1` and `b7_U`). With κ = 1.0001 in `b7_M3.py b7`: **J1 chain ln
  n₀ = 128.4 (Krawczyk 126.65), ln C₇ = 103.46; chain to u\*: ln n₀ = 102.5 (100.7), ln C₇ = 77.55**. The flow's tail
  (B7_M3_review.md 3) raises ln C₇ to 103.6 and 77.7; with it, `b7_M3_check.py b7 --rho=exact --kappa=1.0001` passes at
  101.6 on the chain to u\*. *Certified* (computer-assisted) for the label side; B7(3) still rests on what B7_M3.md
  assumed (Braaksma, lemma S(3), B8(3), the J-arc of [J_arc.md](J_arc.md)).
- **No operation lacks a replacement** (§1). Three real-p constructs were replaced: the real corners of the tube's
  first-degree part, the real box of its Lipschitz matrix, the integer tube factor. The J1 tube (×5781) does not cover
  complex p: lemma S's own ρ at complex points of 10⁻⁹ reaches 2.44×10⁶ against that tube's 1.96×10⁶.
- **Largest polydisc with everything passing: 5×10⁻⁷** (κ = 1.0027, ln n₀ 128.45 and 102.55, ρ = 0.1515 and 0.0050). At
  5.4×10⁻⁷ lemma S's plain complex box run fails (F + lip ρ ≥ ρ at lip 0.9986): the first failure is the ball radius of
  Y_N (§1 item 4), not the label.
- **Planted at M = 1** (complex boxes 1.01×10⁻⁶, 2×10⁻⁶): the same bounds (R_Φ 1.000006 of the record, R_C and T_F
  1.000000, lip 0.932646 for 0.932646; the label matrix overlaps the record's in every entry). Controls: §4, 22 of 22 as
  wanted.

## 1. Real-p uses between the tube and `close` (table committed 2026-12-23 23:38 UTC, before any run; results added)

"Majorant": only moduli are taken, so it holds for complex δ, \|δ\| ≤ b. ω = W₀x₂ with W₀ = 3.822, so \|Im ω\| ≤ W₀b.

| # | where | real-p use | over complex p | status |
|---|---|---|---|---|
| 1 | `lemma6_tube_box.corner_max` | max over the 2⁴ real sign vectors of Σ aₖ\|c + b g·s\|, "convex, so a corner" | triangle bound, `--corners=0` | replaced: ρ ×1.39 (2.7266×10⁶ against 1.9604×10⁶) |
| 2 | `box_tube`, `xs_of` of the Lipschitz matrix | `acb(arb(v, b))`, imaginary radius 0; `b7_M3_tube_complex.json` kept it | imaginary radius b too | rerun: lip 0.993566, ρ 4.08966×10⁶ at 1.5×10⁻⁹, as that record to 5 digits |
| 3 | Taylor models, `lower_ok` | none (acb coefficients, sums of moduli) | none | majorant |
| 4 | ball run of Y_N (`lemma_S_M`, its `ok`) | real box | complex box: radii double (ρ 6.72×10¹⁹ against 3.36×10¹⁹ at 1.5×10⁻⁹) | **limits b < 5.4×10⁻⁷** |
| 5 | `perron(sym=True)`, w_μ = min(w_μ, w_−μ) | a norm weight; lip recomputed with it; no conjugation | none | majorant |
| 6 | `run_M(diag)`, \|t/z\|^(3/2 − μ Im ω) ≤ 1 | lemma S runs without `diag` | none (Lemma P's `diag`: 3/2 − 3·5.7×10⁻⁹) | majorant |
| 7 | `lemma_S(tubefac)` | 5781 = ⌈ρ_box/339.11⌉ of the real tube | 8041 (10⁻⁹), 12060 (1.5×10⁻⁹), 16080 (2×10⁻⁹), 4023596 (5×10⁻⁷) | replaced |
| 8 | `state_from_S`, `ball(r)` = acb(±r, ±r) | a bound on \|η\| of a complex function | none | majorant |
| 9 | `label_frame`: Re λ for μ_lo, μ_hi, δ; `eigen_frame` | for real z, \|z^λ\| = z^(Re λ), exact | the frame of the complex ball G | majorant; growth below |
| 10 | `bridge`, `closing`, `slow_data`: t₀^(−δ) | real z, exponents of item 9 | same code | majorant |
| 11 | `Panel`, exp(mσ), `psi_blocks`; H2 kernels exp((h_j − h_i)/2), h = Re 1/z | Re of z, not of p; norms | none | majorant |
| 12 | `peak`, `region`, `start`, `cell_field`, `inputs`, `close` | cells in z about the state ball | none | majorant |
| 13 | B8(3): LC(3), (H8)(ii), J-arc | complex squares, at `uniq` (10⁻¹⁰); `b8m3_lcj` refuses other boxes | at 1.5×10⁻⁹: LC θ 0.0476, d₀ 2.38×10⁷ (≤ 2.43×10⁷); (H8)(ii) proved, δ_Φ 198.82, 185.69, 182.11, 181.41 at ln n 66, 73, 82, 100; J-arc θ 0.014557 with the guard widened by the driver | rerun |
| 14 | Y⁻ = conj Y⁺ (`adjoint_run`) | exact for real p; for complex p Y⁻(p) = conj Y⁺(p̄) | the union already there; the label side carries both signs of μ | majorant; `reflect` |
| 15 | antisymmetry of Ψ | a statement at the zero | not used by B7 | not needed |

**Growth of the label** (`growth`; mpmath eigenvalues of the midpoint G are the independent value). For real z,
\|z^(iμω)\| = z^(−μ Im ω). At Im ω = η = 5.7×10⁻⁹ the frame's z^(μ_lo) and z^(−μ_hi) move by 1 + 10⁻⁷ at z = 5.04×10⁻⁴,
1 + 9×10⁻⁷ at t₀ = e^(−49.2), 1 + 1.4×10⁻⁶ at ε₀ = e^(−82). At η = 10⁻²: 1.09, 1.77, 2.59 (z^(μ_lo)) and 1.27, 4.59,
12.7 (z^(−μ_hi)); the shifts of μ_lo, μ_hi are −1.16 η and +3.10 η. They sit in the ball's Re λ, so no new lemma is
needed. Cover (`cover`): the discs of X_ℂ need b = 1.369×10⁻⁹, its squares 1.783×10⁻⁹.

## 2. Forecast (committed 23:40 UTC) against the result

| quantity | forecast | got |
|---|---|---|
| κ_R̃ | 1.0001 (1.00003 to 1.001) | 1.0000027 to 1.0000133 at 1.5×10⁻⁹: **below the range** |
| κ_Ẽ, κ_ℓ̃ | 1.001 (1 to 1.1) | 1.0000010, 1.0000017: in range |
| largest b | 2×10⁻⁹ to 10⁻⁸ | 5×10⁻⁷ passes: **miss**, 50 times above |
| first failure | complex lip or Y_N radii | Y_N radii (item 4) |
| time | tube 5 to 15 min, paths 30 to 60 | tube 36 s, flow 11.6 min, 4 + 3 targets 5 min on 2 processes: **miss**, low |
| ln n₀ | 128.4 (+0.1 at most) | 128.4 |

## 3. Results (`summary` → `b7_M3_complex_summary.json`; real = J1_close_M3's records at ±10⁻⁹, ×5781, `--U_far=1900 --piece_far=0.05`)

| b (complex box) | 10⁻⁹ | 1.5×10⁻⁹ | 2×10⁻⁹ | 5×10⁻⁷ | 1.5×10⁻⁶ |
|---|---|---|---|---|---|
| ρ_box of the tube (K = 3); ρ_box ÷ largest ρ at 24 complex points | 2.7265×10⁶; 1.12 | 4.0897×10⁶; 1.12 | 5.4528×10⁶; 1.12 | 1.3645×10⁹; 1.12 | 4.1039×10⁹; 1.12 |
| ‖R̃‖, ‖(I+R̃)⁻¹‖ (real 0.577932, 1.112180) | | 0.577935, 1.112183 | 0.577936, 1.112185 | 0.579200, 1.113674 | flow refused |
| Σ; sup‖Ξ‖, sup‖w_P‖ in 10⁶ (real 1.576530; 6.6255, 3.8701) | | 1.576532; 6.6255, 3.8701 | 1.576533; 6.6256, 3.8701 | 1.577644; 6.6502, 3.8720 | |
| radius of I + R̃ (real 7.3×10⁻⁷) | | 2.2×10⁻⁶ | 3.0×10⁻⁶ | 7.5×10⁻⁴ | |
| ρ of `close` at ln n = 82, 100 (real 0.151, 0.0050); H1 to H5 | | 0.15096, 0.004982; ok | 0.15096, 0.004982; ok | 0.15152, 0.005002; ok | |

Both chains, paths, peak and `region` are as the real ones: stage need/pad 0.0105, 0.0158, 0.0227, 0.0022, 0.162 (J1
chain to u\*) and 0.873, 0.17, 0.135 (u\* chain), equal to 4 digits; ln of boundary ÷ half ball −63.4 (arc), −59.6 (γ′),
−22.3 (real). **Points.** `seg` at 6 complex points (\|δᵢ\| = 1.5×10⁻⁹, phases 0, π/2, ±π/4, alternating, mixed) and the
flow and the H2 paths (t = 0.0045, 0.00855) at 2: every value, 128 leaves of the paths, is inside the polydisc record
(shared with the box runs: series code, cells; not shared: the Taylor-model tube, the box balls). The label matrix moves
by 1.4×10⁻⁹ over the points against the record's radius 5×10⁻⁶: **the κ above is wrapping, not sensitivity**. The real
J1 records are exceeded by 2×10⁻⁹ (μ_hi, T_F, R_C).

## 4. Controls (exit code = wanted; `b7_M3_complex_controls.json`)

- **Polydisc 1000 times larger:** the tube alone at 1.5×10⁻⁶ holds (0); the label flow at 1.5×10⁻⁶ exits 1 (lemma S's
  plain run does not close); at M = 1 the flow at 2×10⁻³ exits 1. **Conjugation kept** (`reflect --mutate=conj`): 1
  (relative error 4.3 at a coefficient); clean 0 (10⁻⁷³).
- **Growth left out** (`growth --eta=1e-2 --mutate=nogrowth`): 1, bound ÷ direct 0.916, 0.564, 0.385 at z_s, t₀, ε₀;
  with it 0, η = 5.7×10⁻⁹ 0.
- Tube with real corners at complex points 1, `--tmut=jet` 1; `m1start --bar=0.999` 1 (clean 0); points, segment and
  paths, against the real records 1 (0 against the complex ones); flow at points with the record's radii ×10⁻⁴ 1 (0 at
  ×1); `b7cx` at ln n = 128.4 0, with C_E ×10⁶ 1, at 128.3 1; `close --mutate=pad` 1.

## 5. Found, not done, reproduce

- **Found.** (a) `j1_close_M3.py h2` does not forward `--box`/`--tubefac` to the bridge (it reads 10⁻⁹ and 5781 whatever
  is said); `h2cx` does. (b) `b7_M3.py ell` hard-codes `Inner(1e-9, 5781)` and `b7` reads `j1_close_M3_*.json` by name:
  `mkwork` + `b7cx` swap the folder. (c) B7_M3.md's evidence flow at 2×10⁻⁹ (Σ 1.5808, "κ near 1") lacked
  `--U_far=1900 --piece_far=0.05`: with them Σ = 1.576533, Ξ and w_P are the real ones. (d) `b8m3_lcj.py`'s `CERT_BOXES`
  guard refuses any box but `uniq` and `zero`. (e) My first flows had the (c) fault too: kept as `*_nofar`.
- **Not done.** A second program for Ẽ, ℓ̃, H2 and the tube over complex p; b between 5.2×10⁻⁷ and 5.4×10⁻⁷
  (the gate flips there, nothing run); u\* = 0.0045, 0.0072; the label flow past 5×10⁻⁷.
- **Reproduce** (solver/proof): `b7_M3_complex.py tube --box=1.5e-9`; `bash b7_M3_complex.sh $RAW 1.5e-9 12060`;
  `bash b7_M3_complex_b8.sh $RAW 1.5e-9`; `b7_M3_complex.py summary --raw=$RAW --boxes=1.5e-9,2e-9,5e-7 --out=s.json`;
  `bash b7_M3_complex_controls.sh $RAW c.json`; then
  `b7_M3.py b7 --M=3 --adj=b7_M3_adj_M3_0.00855.json --lnmin=100 --kappa=1.0001` (u\* chain: add
  `--chain=0.0033,0.0048,0.00855 --chain_lnn=100 --chain_anchor=0.0026 --paths=b7_M3_path_far.json`).
