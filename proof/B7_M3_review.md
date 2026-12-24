# B7(3), second reader (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/b7_M3_check.py`, raw
`I364-b7m3-rev-sprite/`. python-flint 0.9.0, FLINT 3.6.0. Status words as in [AGENTS.md](../AGENTS.md). §§1 and 2 were
committed before `b7_M3.py` and B7_M3.md §§3 to 4 were opened. Every number is from a file a script wrote.

## Verdict
- **Quote** (u\* = 0.00855): *for n ≥ e^{102.5} on the chain with a path target at u\* (n ≥ e^{128.4} on the J1 chain)
  some p_n ∈ X(3) solves the outer selection condition, and every solution in X(3) has |p_n − p\*|_∞ ≤ e^{77.7}/n
  (e^{103.6}/n).* It needs no label data over complex p. *Conditional* on: Theorem A(3), lemma 6a, lemma S(3)'s tube
  over the real box, B8(3), LC(3), the J-arc record (*numerical evidence*), Braaksma, H2 on the chain, lemma L(3) **with
  its tail**, antisymmetry of k and of L(Ψ_out) for real p, and the degree step of §1 (iii′), §3 (mine, one reader).
  B7_M3.md says e^{77.6}, e^{103.5}: **both are 0.16 too small** (tail, §3).
- **Do not quote "exactly one"** without κ (sup of the label side Q over the complex polydisc, over its real bound).
  Krawczyk's threshold at κ = 1, 10, 30, 100, 1000: 100.7, 102.05, 103.0, 104.15, 106.45 (their code, reproduced).
- **B7_M3.md's degree step does not hold as written.** Its R̃, ‖(I+R̃)⁻¹‖, ℓ̃ and ρ_R (0.578, 1.1122, 0.7586) are the
  label flow from z_s = 5.04×10⁻⁴ only. The Groenwall tail ε_L = 0.1005 on (0, z_s] is dropped; J1_flow_M3 4 and
  J1_close_M3 4 keep it (0.736, 1.236) and B7_M3 §1 cites that table. With it the row-sum test gives ρ₊ = 1.049 > 1.
  Repair: §1 (iii′), §3 (factor 0.618, was 0.241); the quoted n₀ then stand with 0.85 to spare (101.65, 127.55), the
  Krawczyk threshold moves up 0.2.
- ρ_R = 0.7586 is the abs row sum of the + rows of M = V R̃ V⁻¹. The verdict's "of I + V R̃ V⁻¹" is wrong (1.763).
- **What reproduces**: χ by my own forward solve (9.7×10⁻¹³ of the largest entry; the box rerun and adjoint give the
  stored χ bit for bit), every command and control of §5, the claimed thresholds from my assembly when fed their inputs,
  the planted M = 1.

## 1. The step in ℝ⁴, by hand (written blind)
Coordinates p = p̂ + T H ξ, ξ ∈ B = [−1,1]⁴ (A(3)'s parallelepiped), g = J_D = (Re, Im J₁, Re, Im J₃) ∈ ℝ⁴ with interval
Jacobian 𝒥 over B; polydisc 𝒫_r of radius r_j beyond B (Cauchy: |∂_j f| ≤ sup_𝒫 |f|/r). Lemma P: J_ν = χ_ν·ψ(√u\*).
Lemma L: ψ_Φ = e^{−1/2u\*} V u\*^Λ (I+R̃) S̃, S̃ = V⁻¹k, slow parts linear in S̃, so J_ν = ℓ̃_ν S̃ (ℓ̃: 2 × 4, L = max_ν
‖ℓ̃_ν‖₁). B5(2): V⁻¹L(Ψ_out) = (I+R̃)S̃ + Ẽ, |Ẽ|_∞ ≤ E_n = C_E/n; N = ‖(I+R̃)⁻¹‖_∞ < 1/(1−‖R̃‖) .
- **(i)** L(Ψ_out) = 0 ⇒ S̃ = −(I+R̃)⁻¹Ẽ ⇒ F := J_D + Q = 0, Q := ℓ̃(I+R̃)⁻¹Ẽ, |Q_ν| ≤ L N E_n =: Q_b on B (real p).
- **(ii) Krawczyk, uniqueness.** Q holomorphic on 𝒫_r (the κ-hypothesis) gives F′(B) ⊂ 𝒥 + [−D, D]𝟙𝟙ᵀ, D = κ Q_b/r (or
  the product rule). With Y ≈ mid(𝒥)⁻¹: for every row i, |(Y J_D(x̂))_i| + Q_b‖Y_i‖₁ + Σ_j(mag(I − Y𝒥)_ij + ‖Y_i‖₁D_j) <
  1 ⇒ K(B) ⊂ int B, one zero of F. **Proximity needs no Q′:** a solution p_n has J_D(p_n) = −Q, J_D(p\*) = 0, so |ξ_n −
  ξ\*|_∞ ≤ ‖Y‖Q_b/(1 − ‖I−Y𝒥‖).
- **(iii) Degree, existence.** k = VS̃, k₋ν = −conj k_ν (A1), M := VR̃V⁻¹, g_t := [(I+tM)k + tVẼ]₊ : B → ℂ² ≅ ℝ⁴. t = 0:
  k₊ = 0 ⇔ J_D = 0 (⇐ is lemma 6a, assumed), so one zero, simple (DJ_D = ℓ̃DS̃ at S̃ = 0; Dk₋ = −conj Dk₊), degree ±1.
  On ∂B,
  |k_j| ≤ |k₊|_∞ for all four j (A1), so |g_t|_∞ ≥ (1 − ρ₊)|k₊|_∞ − ‖V₊‖E_n, ρ₊ := max over + rows of Σ_j|M_νj| (all four
  columns, **M without I**: I + tM has lower bound 1 − tρ₊, the identity cannot move into the estimate); |k₊|_∞ ≥
  m_∂/(L‖V⁻¹‖), m_∂ = min_{∂B}|J_D|_∞ ≥ min_j(1 − |Y J_D|_j − Σ_k mag(Y𝒥−I)_jk)/‖Y_j‖₁. g₁ = [L(Ψ_out)]₊, and L(Ψ_out)₋
  = −conj L(Ψ_out)₊ (A2) gives L(Ψ_out) = 0. A1 is used four times, A2 once; (i), (ii) use neither. **The k-frame
  replacement is allowed** if it bounds ρ₊ of M; the old ‖V‖‖V⁻¹‖‖R̃‖ ≥ ρ₊ was a crude bound of it.
- **(iii′) Added after step 3.** The row sum is a worst case over phases. The exact constant is σ_t := 1/‖L_t⁻¹‖, L_t: x
  ↦ [(I+tM_f)k]₊ on antisymmetric k, x = Ag + B ḡ, ‖L_t⁻¹‖ = max_i Σ_j(|A_ij|+|B_ij|). With the tail as a separate
  factor, (I+R̃) = (I+R_f)(I+T̃) and ‖M_T‖ ≤ μ := ‖V‖ε_L‖V⁻¹‖: |g_t| ≥ (1 − tμ)σ_t|k₊|_∞ − ‖V₊‖E_n, and (1 − ρ₊) is
  replaced by (1−μ)min_t σ_t.

## 2. My program, before `b7_M3.py` (shares python-flint and stored records only)
Not shared: `validated_int`, `b7_adjoint`, `la`, `b7_M3`. One frame input: the column phases of
`j1_labelflow_M3_rev.eigen_frame` (`kframe_V_ref_M3.json`), the frame of the stored I + R̃ (my V agrees to 3×10⁻¹¹ after
the unit factors). Scalars are float64, A(3)'s intervals arb: numerical, not outward rounded.
- **χ(p̂), forward variational** (Picard-Taylor series in acb_series, 300 bits, own field and tangent field; y⁺(0.3)
  from A(3)'s box record, back to √0.00855, then Φ along y⁺): inside every ball, within 9.7×10⁻¹³ of the record's
  midpoints; error 1.3×10⁻¹⁵ between (N, tol) = (40, 10⁻⁶⁰) and (60, 10⁻⁷⁰), while (40, 10⁻⁴⁰) is off by 3×10⁻⁸ (the
  e^{56} growth makes a tolerance on y 10³² times larger in χ). M = 1, ξ_L = 0.114: within 1.8×10⁻¹¹ of
  `b1_ustar_C_b7_adjoint.json`.
- **Label frame from the profile alone**: G = Ct0 − (3/2 + iaω); eigenvalues 2.2370086 ± 11.2786466i, 2.2176421 ±
  3.8875611i (the record's), ‖V‖ = 1.3991, ‖V⁻¹‖ = 1.6602. M = VR̃_fV⁻¹ from the stored I + R̃_f: + rows 0.7586 (ν = 3),
  0.2956; reality symmetry M[−a,−b] = conj M[a,b] to 2×10⁻¹⁴.
- **A(3)**: my assembly reproduces the margins 0.9946, 0.9971, 0.7783, 0.7781 and m_∂ = 1.869×10⁻¹¹. **C_E** = 87.457
  for the u\* chain from the H2 path record (x_F(u\*) = 3.2017×10⁹) and 52.98 at M = 1. ℓ̃ main term from my C(ξ_L), V,
  Λ and the record's χ balls: 1.37×10⁻⁶, 4.34×10⁻⁶ (claimed with remainder 2.57×10⁻⁶, 6.55×10⁻⁶).
- **Planted at M = 1** (`b1_ustar_C_ift.json`): ℓ̃ = 1.51456×10⁻⁶ (1.51480), min over ∂X 2.6262×10⁻¹¹ (equal), ln n₀ =
  64.80 (64.8), ln C₇ = 43.466 (43.477; my Neumann ‖J⁻¹‖ is 1 % below their determinant form). **Controls**, exit 1: χ's
  row 3 := row 1 (relative difference 5.4); A's centre shifted 5×10⁻¹¹; Ẽ × 10⁶ at the threshold.

## 3. Against B7_M3.md and `b7_M3.py` (opened after §2)
My assembly with *their* inputs (flow-only R̃, ρ = 0.7586, their L, C_E) gives ln n₀ 102.50, 128.40 and ln C₇ 77.55,
103.46: theirs, to the last digit. In the code: `inv = flow["norm_IR_inv"]`,
`Rn = flow["norm_R"]`, `rho_Rk(flow)` read `j1_close_M3_flow_0.00855.json`, a flow from z_s; `j1_close_M3_eps.json`'s
ε_L is read only for s_P, s_C.
- **Tail.** With ε_L: R̃ ≤ 0.7366, N = 1.2365 (J1_close's `close` prints both at this u\*), ℓ̃: ν = 1, 3 → 2.70×10⁻⁶,
  6.91×10⁻⁶. My crude ρ₊ with the tail is 1.049. **It is not bookkeeping**: a label flow from z₁ = 10⁻⁴ (85 min, `p4`
  exit 0) moves ‖R̃_f‖ 0.578 → 0.616; the label changes by 0.0251 between the starts (Groenwall bound 0.0824). With it
  and ε_L = 0.0197 the row-sum test gives ρ₊ = 0.867 and ln n₀ = 103.15 (u\* chain), the exact one 101.4.
- **Repair** (§1 iii′): σ_min ≥ 0.806 in balls (float64 0.813; brute force over phases 0.815), μ = 0.2335, factor 0.618.
  Results, ln n₀ (Krawczyk; degree):

| chain | as claimed | with the tail, repaired | ln C₇ claimed → tail |
|---|---|---|---|
| u\* target, C_E = 87.46 | 102.5 (100.45; 102.5) | 101.65 (100.65; 101.65) | 77.55 → 77.71 |
| J1, C_E = 113.37 | 128.4 (126.35; 128.4) | 127.55 (126.55; 127.55) | 103.46 → 103.62 |

- **ℓ̃'s remainder** (homogeneous bridge, 2.7×10⁻³¹ per unit label) is 22 times my direct Lemma L estimate (1.2×10⁻³²):
  safe. Its start amplitude omits (1 + ε_L), immaterial against that slack. **Slow start** d = 1.3×10⁻⁴ (J1_flow_M3 4)
  is not in R̃: at most 3×10⁻⁴ in σ.
- **Bridge, J1 chain**: my homogeneous label-frame growth from t₀ to u\* (start majorant, forcing excluded) gives ln C_E
  ≥ 111.09, 106.20, 102.08, 98.35, 95.21, 92.34, 89.91, 87.80 at t₀ = 0.0058, 0.0062, …, 0.0082, 0.0085 against their
  113.4, 108.2, 103.8, 99.9, 96.6, 93.5, 91.0, 88.7: never above, slack 0.9 to 2.3. Their bound is not shown to be a
  majorant; it is not contradicted.
- **Weak controls**: `check` gates at 10⁻⁶ of max|χ| *beyond the balls* (6 to 20 % of the dominant entries): a 5 % error
  passes, the rowswap is O(1). `m1ift` accepts 0.5 in ln n₀ and 1 in ln C₇ (65.05, 43.460 against 64.80, 43.477).
  **Lemma P's balls** are 10⁶ times wider than the movement of χ over complex corners of the polydisc (≤ 3.7×10⁻⁸
  against 0.13, 0.059): ℓ̃₀ at midpoints is 1.7 to 1.9 times smaller.
- **κ** reproduced. `b7_core` takes κ times Q's real bound in Cauchy's estimate, milder than my product rule (κ² in one
  term): 100.7 → 106.45 against my 100.05 → 112.15 at κ = 1000. R̃ at 2×10⁻⁹ differs by 10⁻⁶ (κ_R ≈ 1); Ẽ is untested.

## 4. Step 4: the chain with a path target at u\* (ln n = 100, pad 10⁻¹², B5 anchor Z = 0.0026)
`j1_h2_second.py chain` (second program, blind to the first): targets 0.0033, 0.0048, 0.00855 at c = 0.005, 0.005,
0.2301 (first: 0.01, 0.01, 0.2339). E_vol 11.60, 12.70, 18.60 (first 11.65, 12.75, 18.65); Σx_Φ 6.68×10⁶, 1.96×10⁷,
7.30×10⁹ (first: 7.36×10⁶, 2.15×10⁷, 7.95×10⁹, so −9, −9, −8 %); max x_F at u\* 2.95×10⁹ (3.20×10⁹). Closes with 2
targets: the bridge from 0.0048 reaches u\* (first: 3 targets, the path at u\*). Their `region` (ratios 0.574, 0.835,
0.988) and `close` (ρ = 0.00498) rerun with ‖R̃‖ = 0.7366, N = 1.2365 (the tail is used there).

## 5. Reproduced (exit; solver/proof), and not done
`box --M=3` 0 (steps [955,552,72], 641 s), `adjoint` 0, `check` 0 (5.7×10⁻¹⁰), `E` 0 (ln C_E 113.368), `ell` 0, `b7`
both chains 0, `counts` 0 (`--mutate=counts` 1), `check` on rowswap 1, `m1ift` 0, `b7 --mutate=JD` 1, `--mutate=E1e6` at
128.4: 1, clean at 128.4: 0, at 128.3: 1. **Not done**: Ẽ, R̃, ℓ̃'s remainder over complex p; u\* = 0.0045, 0.0072; the
A1 symmetry of the tail map (the flow part has it to 10⁻¹⁴).
