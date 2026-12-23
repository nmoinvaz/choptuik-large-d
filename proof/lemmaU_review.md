# Independent review of Lemma U and the crude bounds L1 to L5 (#361)

Reviewed: notes/P6_route3.md 10.17.2 (L1 to L5, class `Crude` of `route3_super.py`) and 10.18.1 (Lemma U). Code of this
review: `solver/proof/lemmau_second.py` (python-flint balls for the closing step, float64 for the sums; nothing imported
from `route3_*`). Part 1 (`derivation.md`, report folder) was committed before I opened `route3_super.py`, but I had
read the condensed text of 10.17.2 and 10.18.1 first, so it is blind to the shape of the argument only, not to its
statements. All numbers below are printed by the commands of section 5.

## Verdict

**Lemma U and L1 to L5 hold as written, in the model of 10.10.4 and given 10.10.2's sups. No step fails.** Four
statements are imprecise and none changes a conclusion; the first makes the statement of Lemma U literally false at
ν = 5, not the proof.
- **The stated constants are rounded the wrong way.** The base maximum of X_m m²/4.2^m (m ≤ 149) is 0.27017024 at m = 5
  (Crude's X₅ = 14.1235526), above the stated x_h = 0.27017 by 8.9×10⁻⁷ relative. With the stated v_h = 0.1593 the
  step's F(y) ≤ y fails in v (F gives 0.159325). The proof uses arb upper ends; the table should read 0.270171, 0.15934,
  1.486.
- **"Fitted at ν = 1, 2, 3" is a proof, but the text does not say why:** every coefficient of N(j) has degree ≤ 2 in ν
  (P^ν is quadratic in ν, z is linear). sympy: the j³ and j⁴ coefficients vanish identically and n₂ has no ν² term.
  `Crude.psi_bound` only asserts that a ball for n₃ contains 0, which does not prove it for each ν.
- The kernel constants κ₁ to κ₄ and the loop of their gates start at j = 1. The j = 0 term is ≤ 1/|a^ν₀| ≤ 1.2×10⁻⁵ of
  γ_kX_m (ν ≥ 151) and is covered by any κ, but is never stated.
- Loose, not wrong: Ψ ≤ 18.10ν is 1.7× my closed form 10.88ν (true sup 7.32ν), κ is 0.5068 for a provable
  0.4243, and `vn` uses T₁ = 1.779 where T₂ = 0.4498 suffices. With my constants H(K) closes down to K = 4.033, with the
  note's down to 4.189.
- **Only numerical:** 10.10.2's sups beyond l, j ≈ 1500 (certified there by a grouped bound I did not redo); the tables;
  the identification of the model with the physical code (checked at ν = 3 to 9 in section 4).

## 1. The proof, step by step

| step | claim | what I did | verdict |
|---|---|---|---|
| L1 | u_l = r_l(u_{l+1} + β_l), δ_l = Σ_{j≥l}(ρ_j/ρ_l)ζ_j | Finite iteration to J, then J → ∞: δ_J → 0 and \|ρ_J/ρ_l\| ≤ 1 (\|a^κ_j\| increases with κ). No double sum is interchanged. Needs only Σ\|ζ_j\| < ∞, which L3 gives. | holds |
| L2 | \|β_j\| for j < j₀ from B8, B8s, B9 sums | Rewrote the head bound (my `MyCrude`); equals the CSV to 1.0×10⁻⁵ for all ν ≤ 151. The j = 0 term is γX/r₀. | holds |
| L3 | q part of ζ cancels to O(j⁻²) | Derived P_j = c_j(2j−1+iω)/a¹_{j−1} = 1 + (zj−iω)/((j+1)(2j+iω)); the O(1) terms are −z + z/2 + z/2. Closed form of the rest is linear in j, so ψ̃ = O(j⁻²). Σ_k g₁q_m = (z/2)q_ν: relative defect 10⁻¹⁷¹ to 10⁻¹⁶⁷ at ν = 5 to 13; ζ identity 10⁻¹⁷⁷. | holds |
| L3 N(j) | j³ coefficient 0, n₂ without ν² | sympy identity in (j, ν); degree ≤ 2 in ν. Ψ = \|n₂\| + \|n₁\|/j₀ + \|n₀\|/j₀² reproduces 83.41, 372.74, 1775.39 (note 83.4, 372.7, 1775). | holds (proved) |
| L3 split | S₁ uses m, not m − 1 | The note moves iω(m−1) out as iωm; ψ_t differs from my ψ̃ by a term it keeps in S₁. True sup j²\|ψ_t\| = 43.99, 220.06, 1078.7 ≤ Ψ. | holds, loose |
| L4 | C₂ = ΨQ + S̄₁c̄ωf + Σγ(ε(c̄(2+ω/2)f+1) + ς c̄ f) + Λ | Re-derived each term (\|a¹_{j−1}\| ≥ j − ½, \|a^ν_j\| ≥ j + ½, mω ≤ jω/2). Threshold of ε_m: l ≥ 2m + 3 vs j − 1 ≥ 2ν − 1: tight at m = ν − 2, holds. | holds |
| L5 | X_ν, ε_ν from L2 to L4 | j²\|ζ_j\|/C₂ ≤ 0.0325 (ν ≤ 61, j ≥ j₀), \|ζ_j\|/ZB_j ≤ 0.872 (j < j₀). Σ_{j≥j₀}j⁻² ≤ 1/(j₀−1). | holds |
| 10.18.1 base | m ≤ 149 from Crude's table | The table is arb (200 bits), upper ends; the only floats are print and a divergence test. Its inputs are 10.10.2's certified constants. My float64 base equals it to 1.0×10⁻⁵. | holds, ball-certified given 10.10.2 |
| item 1 | pair sums 4, 1.139, 1.779, 0.4498 | Parities checked in every use (γ: odd+odd; G·G: even+even; GX, γX: even+odd; γε, γς: (2,1); S₁: even+even at ν − 1). Identity ν²/(km)² = 1/k² + 1/m² + (2/ν)(1/k + 1/m) gives a closed bound that falls in ν. | holds |
| item 2 | γ_h, g_h, b_h | Closed forms by induction on k, not by a finite check: G₂ = τγ₂ ≤ g_hK²/4, then g_h = τγ_h + c_Sτγ_hP_ee g_h. γ_h = 0.036496, g_h = 0.26483, b_h = 0.0096536 at x_h = 0.2701703. | holds |
| item 3 | θ = 0.5228, geometric sum | Increasing in j: each factor (y + q)/(y + Ω²), y = (j + c)², q = ω²/4, Ω = νω/2, rises with y. Sup at j = 2ν − 1; over ν ≥ 151 by 400 x-cells: 0.522728, actual 0.522714 (ν = 5001). The sum runs over j < j₀ only; beyond it L5 uses C₂/j². | holds |
| item 4 | κ₁ to κ₄ = 0.5068, 0.0934, 0.5072, 0.0948 | E_j = \|c_j\|/\|a^ν_j\| = 1/(2√((j+½)² + Ω²)) exactly, so every j ≥ 1 and ν ≥ 151 gives 0.4243, 0.07786, 0.4159, 0.07114 (actual 0.299, 0.0779, 0.274, 0.0711). min_{m≥1} r_m = r₁ = 3.3602: r_m ≥ m + ½ is elementary. | holds, loose |
| item 5 | Ψ ≤ 18.10ν; F nondecreasing; step | 18.0954 from the exact coefficients. F has nonnegative coefficients in (x, v, e). My `F_map` with the note's constants reproduces its table (K = 6, 5, 4.5, 4.2 close; 4.15, 4, 3.5 do not). | holds |

## 2. Second implementation (Part 2)

**(a) Exact tables**, ν ≤ 61 (J = 1000, 2600 bits; tuning by the backward recursion from u_J = q_ν, error O(1/J),
carried by ρ_J/ρ_l). They equal the author's `route3_h1_exact.csv` to 1.6×10⁻⁶ (J = 2000: 5×10⁻⁷). Crude's X_ν(l) ≥
|u_ν(l)| for every l < 500: **smallest ratio 3.85 at ν = 3, l = 2**. Crude's X_ν over the peak: **18.08 at ν = 3**,
1.3×10³ at ν = 5, 8.1×10⁶⁶ at ν = 61. **Lemma U's bound over the peak: 20.80 at ν = 3**, 1.3×10³ at 5, 4.5×10⁷⁴ at 61.
Other gates: |g₁|/γ = 1 and |q|/Q = 1 (ν = 3),
|g_i|i/t_{i−1}/G ≤ 0.57, |Ss|/(ς t) ≤ 0.246, ε exact/bound ≤ 0.0025. The q formula is not checked by the tables
(a start 1% off in q moves l|δ| by only 3%); it is checked against the physical code in section 4.

**(b) Constants.** All ten sups of 10.10.2 agree (c_S, B_a, B_b, Θ_s, Θ_v, Θ_d, r₁, t₁ to 2×10⁻⁷); each peaks at j or l
≤ 10 and decays to its limit (t₁, t₁/2 + 1) in my sums to 1500. My `MyCrude` with the note's split equals the CSV's X,
ε, Q, C₂ for every odd ν ≤ 151 to 1.0×10⁻⁵ (my constants are rounded outward by 10⁻⁷). With the sharper Ψ and S₁ it lies
below the CSV by 1.07× (ν = 3) to 17.9× (ν = 151). To ν = 351 `MyCrude` gives log₁₀X = 115.61, 138.10, 161.55 at ν =
253, 301, 351, as 10.18.2.

**(c) Closing constants for every ν ≥ 151** (mine / note): P_g 4 (k = 2) / 4; P_ee 1.1389 (k = 8) / same; T₁ 1.7123 /
1.779; T₂ 0.4450 / 0.4498; T₂e 0.4405 / 0.4498. "For every ν" is reached by exact sums up to n = 1200 and then a closed
bound that falls in n ((1 + ln n)/n decreases); gate: exact sums at n ≤ 12001 stay under it (0.833, 2.48, 1.657, 0.417,
0.417). θ, κ, γ_h, g_h, b_h, Ψ are closed forms (section 1); no finite check is used for them except θ's 400 cells in x,
which cover a continuum.

**(d) Fixed point at K = 4.2:** note's constants (x_h, v_h, e_h) = (0.27017, 0.15933, 1.4858); mine (0.24296, 0.10775,
1.3890). x_h is the base maximum at m = 5, not a fixed point. **Smallest K: 4.189 (note), 4.033 (mine).**

**Controls**, each exits 1: K = 4.0 (both versions); θ = 1 (x_h → 10²⁸); P_ee and T₁ × 0.5 (bound 0.569 < exact 0.833);
κ × 0.5 (all four gates); G_kX_m dropped: (a) fails at the ς gate (1.296 at ν = 3, l = 0), (b) fails (CSV/mine = 10⁴⁹).
The final dominance in (a) survives it (ratio 1.33 pointwise, 2.02 at the peak): Λ is 10³ loose and the head is looser,
so the term is not needed for ν ≤ 61 but is needed for the ς bound; `--psi_identity` has no mutation of its own.

## 3. Part 3, the points asked about

L1: no interchange, see the table. N(j): identity of polynomials, proved (sympy `--psi_identity`). Weights: increasing
in j, proved by the factor form; r_m increasing for m ≥ 1 and r_m ≥ m + ½ for all m, elementary (also true to m =
2×10⁶). Item 3's geometric sum stops at j₀. Parity: right in every sum. Base: balls.

## 4. Part 4, what the model is

- The model: at the first tuned order (ν, ν) of harmonic ν only top-degree tables reach harmonic ν; no ψ term; the
  recursions of 10.10.1 (`pass_even`, `pass_odd` at top degree); real ω fixed at 2π/1.64389375; the tuned multipliers
  vanish exactly, R_j → 0 for every odd ν′ ≤ ν, with the exact f_ν (E = e^{−P}, q_ν = −ΣE q). That is the note's reading
  of the code, plus 10.10.4's claim.
- Against the physical `amp_flint.py` (full problem, K = 9, 800 bits, J = 600): 2|f_ν^{(ν)}| equals the author's model
  x_{ν,0} to 2×10⁻¹², 5×10⁻¹¹, 1×10⁻¹⁰, 3×10⁻⁶ at ν = 3, 5, 7, 9. At J = 300 the same are 2×10⁻¹⁰, 3×10⁻⁹, 3×10⁻⁸,
  4×10⁻⁵, so ν = 9 falls 12× when J doubles (the fit's error, not the model's). Not run for ν ≥ 11. My own tables agree
  to 5×10⁻⁸ (O(1/J)).
- 10.10.2's sups are stated for every l and j (grouped bound on dyadic ranges to 60·2¹⁴, then a tail interval in 1/j).
  The hand part needs r_m increasing, Lemma C and B1. I confirmed the values and the limits to 1500, not the grouped
  bound.
- **Missing between "every odd ν in the model" and |ω* − ω_M| ≤ bound:** (1) the model gives the leading ε^ν coefficient
  f_ν^{(ν)}; the physical f_ν(ε) sums every order k ≥ ν, with ψ terms and log j powers (10.9.6 item 3), and the ε-series
  must converge at the physical amplitude. (2) All constants are at one ω; ω* and ω_M differ, and no monotonicity in ω
  is proved. (3) |f_ν| ≤ ½X_ν(0) is certified to ν = 351; above, H1 and the template are conditional, and Lemma U's
  4.2^ν is not a decay. (4) Nothing turns the tails |f_ν|, ν > M, into a shift of the selection equation's root (a
  Lipschitz or inverse-function bound). (5) ω_M is a floating value.

## 5. Commands (from solver/proof, `nice -n 10`; exit codes in REPORT.md)

`lemmau_second.py --exact 61 1000 2600 OUT.csv`, `--gates OUT.npz 61`, `--consts`, `--closing 4.2`, `--psi_identity`,
`--physical amp_flint_K9_J600.json OUT.csv` (tolerance 1e-5; the J = 300 file fails at ν = 9); controls `--closing 4.0`,
`--mutate=theta1|pair_half|kappa_half|noGX`, `--mutate=phys_off`.
