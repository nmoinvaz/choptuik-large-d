# J-arc review (#364, #366): a second reader of `jarc_cert.py`, and its two open pieces

Claude (Anthropic) for Nathan Moinvaziri, 2026-12-24. Status words as in [AGENTS.md](../AGENTS.md). §1 was committed
(4c4e111c) before J_arc.md, `jarc_cert.py` or `jarc_check.py` were opened.

## Verdict
- **Quotable:** "Lemma J-arc(M) of [J_arc.md](J_arc.md) 1 is *certified* (computer-assisted) for M = 1, n ≥ e^45 (box
  2×10⁻⁶); M = 3, n ≥ e^73 (box `uniq`); M = 3, n ≥ e^82 (complex box 2×10⁻⁹)", under the hypotheses of §A. It states
  Γw ≤ 0.01w, ‖Λ⁻¹‖ and δ_C: in arb at n₀, and for n > n₀ by the monotone argument.
- **Not quotable as written:** "holds for every n ≥ n₀" without "by the monotone argument" (§4), and "Lemma F's zeros
  tested at 5 points" (now exact, §2).
- **Open pieces:** the structural zeros are exactly zero, by induction for every odd M and K, and enclosed in exact
  arithmetic at K = 4 (M = 1 all parameters symbolic; M = 3 ZEROS_M3). The band L is covered by a second implementation
  (§3): its entries are at most 0.21 of the certificate's. No defect found in `jarc_cert.py`.
- **Row ln n = 73 of J1_close_M3 (§5)** with the certified record: ρ = 0.330, 0.651, 0.915 (was 0.340, 0.673, 0.945).
- Controls (§6): CONTROLS_N of CONTROLS_N exit 1, each for the reason it names.

## A. Hypotheses of J-arc(M) that J_arc.md does not all state
1. (LC) at n₀: P(h) < h and θ_LC < 1, recomputed in arb. For n > n₀ the closure is the monotone argument; θ_LC(n) is
   compared at 2 to 3 larger n only (each ≤ 0.0477).
2. The box is invariant under conjugation (Y⁻ is LC for p̄ on the mirror sector, B_chain 13.1); J_arc.md cites B3_scope
   17.6, which is for real p. The squares |Re|, |Im| ≤ b about a real centre are invariant.
3. N(v) < ∞ and v → 0 at x = 1. It needs θ₀ < 1 (5.84×10⁻⁵ at M = 1, 2.0×10⁻⁴ at M = 3: in the records, not in J_arc.md)
   and N_L > (n−1)/4, so that the kernel's decay at 1 beats m ~ (x−1)^((n−1)/4): N_L = (n₀−1)(1 − c₁δ/2)/2 − η_L ≈ 0.47n.
4. 𝒦_h is convex (the secant of Y⁺, Y⁻ stays in it); x₁ ≥ x_F = 20; nothing is claimed on (x₁, x*].
5. Lemma F (§2); the code not read line by line: `build_dq`, `b8_alg`, `b8m_lc.evaluate`, `lipschitz`, `lo_mono`.

## 1. The move from x* to x₁ by hand (general odd M) against J_arc.md 1 and 2
Datum: the fast part C⁺ψ_Φ(x₁); the fast row runs back from x₁, the slow rows forward from 1 with zero data. Then
Γ_{S,j} = (1+h)/(½−h) sup ℓ_{G,j}s_j + e_j s_j(x₁), Γ_{V,S} = 2M|ω|n/(n−1), Γ_{c,j} = 2n/(n−1) sup ℓ_{Fc,j}s_j,
Γ_{b,j} = n/(n−1) sup ℓ_{ĝ,j}s_j/(n s_b), e_S = ℓ_G + ‖Λ⁻¹‖‖Ω‖, e_c = ℓ_G s_c + ‖Λ⁻¹‖(ℓ_{xc′P} + |Φ⁻|s_c): the matrix of J_arc.md 2
and of `jarc_cert.py`, term by term. J_arc.md also keeps κ ≠ 0 (v = T₀v + b, bounds (b), (c)); I had κ = 0. My
‖Λ⁻¹(x₁)‖ ≈ 1.7×10⁻⁸ at ln n = 45 used h of ln n = 73.89; with h_H = 1.7×10⁻⁷ it is 1.52×10⁻⁸, the certificate's.

## 2. The structural zeros (`jarc_zeros.py`)
**Induction, every odd M and K** (recursion of `b8m_formal`). V_k, S_k, β_k, c_k are even in x and Δ_k odd, since every
term is a product of such factors, x², xΩΔ, and ∫s^(m−1)ds keeps parity. S_k, β_k = O(x²): S_k is a sum of [c_iS_{k−i}],
[cS], x²Δ′, xΩΔ, [[cβ]S], x[cS′] with Δ = O(x); β_k of β − xβ′ (1 − m on x^m), [ββ], H with Δ² = O(x²). S₀ = β₀ = 0, c₀ = 1.
The residuals' low orders are the equations that define S_k, β_k, Δ_k, c_k: τ_D, τ_b vanish below ε^K, τ_v, ρ₄ below ε^(K+1), for
every p. τ_v's x¹ term is [c(0)Δ′(0)] − Y(0) = 0, since Δ_k′(0) = 0 (k ≥ 1) and V_k(0) = [c_k(0)2F]. Γ = (C² − I)/(x² − 1) divides
exactly (c_k(1) = 0, c even) and has no ε⁰ term, like det C − 1. No harmonic selection rule is needed.
**Exact arithmetic over Q** (symbols x, ε, F_μ, ω′ = iω). M = 1: 69 quantities, 163 880 terms, 0 dropped coefficients that
are not the zero polynomial. M = 3: ZEROS_M3. `--crosscheck` at a rational point: the exact series and `b8m_formal.formal`
agree to 3×10⁻⁷⁰ (M = 1), 1.7×10⁻⁶⁵ (M = 3). `--mutate=Omega_sign`, `--mutate=gauge`: exit 1.
**A dropped coefficient as large as at the five points** (1.8×10⁻⁶⁶ at M = 1, 2.2×10⁻⁶⁵ at M = 3) changes no Γ entry: the run stops.
`jarc_zeros_inject.py` restores each at 10³ times that: `unbounded term (1, 3), X^-6, on region N0`, and for the series atoms
`divide by x^2: not divisible`; exit 1. Were it accepted, a residual coefficient s at ε⁰ adds about s(n/4)⁵ to the closure
(10²⁹ at ln n = 45). The 10⁻⁵⁰ bar of `structural_zeros` protects nothing; the identity does.

## 3. The band L (`jarc_band_check.py`; shares `b8m_formal.formal`, the box constants and the shapes ρ)
From B_chain 13.3, 14 and B8_constants 1.2, 4, in mpmath at 120 digits: the field, D with the quotient Q of R_c as a variable
(δD/(x−1) bounded), G, ĝ, F_c, q, Jacobian blocks at U = 0 by central differences, at x = 1 + re^{iφ}, r = 10⁻⁶ to 0.025,
φ = 0, π/3, 2π/3, π, at the centre and 3 random box points (128 samples). The series meets my field to 3×10⁻⁶⁸ (M = 1), 2×10⁻⁹³
(M = 3). Five rows, exit 0 (M = 1: 45; M = 3: 73, 82, 100 `uniq`, 82 at 2×10⁻⁹). Mine ÷ the certificate's:

| entry | Γ_{b,V} | Γ_{b,S} | Γ_{b,c} | Γ_{V,S} | any other |
|---|---|---|---|---|---|
| M = 1, 45 | 0.21 | 0.15 | 0.21 | 1 − 3×10⁻⁶ | ≤ 10⁻¹³ |
| M = 3, 73 to 100 | 0.21 | 0.15 | 0.19 | 1 − 10⁻¹⁰ | ≤ 10⁻²² |

Γ_{b,S} on L (0.577) equals jarc_check's 0.154 × 3.750 on Na: the supremum is at the light-cone end and 3.75 is a box bound.
Sampled lower estimates, like jarc_check's. Controls: Γ ÷ 1000; the certificate's entries set to half of mine (five refused);
Ω with the wrong sign; q = 0 (Γ_{b,S} 8.9×10¹⁸): exit 1.

## 4. `jarc_cert.py` and what it calls, read in full
- **Midpoints, strings:** none is a bound. The weights are doubles; Γw ≤ θ_w w and θ are recomputed in arb for those doubles.
  `ub` rounds outward and asserts it; h is read as an exact decimal and P(h) < h is rechecked.
- **Sets:** ‖Λ⁻¹‖, |Φ⁻|, e_j over F ∋ x₁; the Γ sups over L, Na, Nb, F, complex sets that contain the real segment.
- **Records:** one per (M, ln n, box); `hL` uses a smaller n's h at a larger n on purpose.
- **Floats:** `kernel_lc` picks a cell's distance formula by `float(b) <= 1 − δ/2 + 1e-12` (the two agree there to 3×10⁻⁴, within
  the 1 % closure slack). `lipschitz` takes secants of two ball runs, error about 10⁻⁶³, under its 10⁻⁵⁰ floor. The check's bar
  `check ≤ cert + 10⁻⁴⁵` leaves entries below that unchecked: they enter Γw with weights ≤ 10⁶, margin 3×10⁻¹⁰.
- **Every n ≥ n₀:** shown for the sups `bsup_r` evaluates: `term_sup` refuses n^e with e > 0 and X^a with a + 2e > 0 on F and uses n₀^e,
  ρ_max, which fall with n (γ₀ < ½); so Γ(n) ≤ Γ(n₀) by construction, and 2 to 3 larger n agree. Only sampled: θ_LC(n), `lo_mono`.
- **Controls:** the 11 of `jarc_controls.sh` exit 1 for their reasons; Om1 and lowgamma only via the second implementation. New
  (`jarc_cert_mut.py`, M = 1, 45): `noF` (F dropped from the segment sups: Γ_{c,S} check 1.5×10⁻⁷ above 1.3×10⁻¹⁶) and `kbhalf`
  (½ of the weight forgotten: Γ_{S,V} check above certified): exit 1.

## 5. The uses, and the row ln n = 73 (`jarc_to_j1.py`; `j1_close_M3.py seg`, `inputs`, `close`, `scan`; pad 10⁻¹⁰)
J1_lemma 2.1, 2.2, 7 and J1_close_M3 5 quote at most what is certified; they under-claim (B7_M3: "J-arc not certified"; 2.2: "|C| ≤ 1.001
assumed", now δ_C ≤ 1.0×10⁻⁷ at M = 1, 1.6×10⁻¹² at M = 3, 73). The old row used the L₀ = 20 record (‖Λ⁻¹‖ 3.40×10⁻⁴; certified
2.08×10⁻¹³, 1.63×10⁹ less): valid but loose. The stored row reproduces first (0.340, 0.673, 0.945). With `jarc_M3_L73_uniq.json`:

| u* | d_H1 old → new | r_tot | ρ | Groenwall | H1 to H5 |
|---|---|---|---|---|---|
| 0.0045 | 5.2×10⁻³ → 3.2×10⁻¹² | 0.6830 → 0.6743 | 0.3399 → 0.3297 | 1.481 → 1.469 | ok |
| 0.0072 | 8.5×10⁻³ → 5.2×10⁻¹² | 1.1716 → 1.1535 | 0.6734 → 0.6514 | 3.033 → 3.000 | ok |
| 0.00855 | 1.0×10⁻² → 6.2×10⁻¹² | 1.5012 → 1.4762 | 0.9455 → 0.9146 | 4.136 → 4.084 | ok |

d is now the start term (1.1×10⁻⁴, 1.3×10⁻⁴, 1.3×10⁻⁴). Rows 82, 89, 100 are unchanged to every digit with the certified L82 record.

## 6. Reported, not fixed; not done
- J_arc.md: "only its author has read `jarc_cert.py`" (now two readers); §1 lacks θ₀ and N_L; "tested at 5 points", "tauv ≤ 92" (§2).
  J1_close_M3 5 and B7_M3 label the J-arc *numerical evidence*, below what is certified.
- Not done: `build_dq` and `b8_alg` line by line; M = 3's zeros with all five parameters symbolic; K ≠ 4; θ_LC(n) for every n.
- Controls: `jarc_review_controls.sh RECDIR OUT.json` (§2 to §5, CONTROLS_N commands). Commands: the scripts' docstrings.
