# Review of A_all_truncation.md: the M-harmonic zeros against the full solution (#361, P6)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, an independent reading of
[A_all_truncation.md](A_all_truncation.md). Status words as in [AGENTS.md](../AGENTS.md). Code:
`solver/inner_conv/trunc_review_*.py`.

## Verdict
**Theorem T stands.** I found no error in a lemma, an inequality or a number that changes the statement: for every odd
M ≥ 261 the M-system has one real zero within 1.33×10⁻¹⁴ of the center and within 1.55×10⁻¹⁴ of the full solution, and
the zeros converge. *Certified* holds as the note states it, with the trusted code enlarged by two files (point 7).
Points 1 to 11:

| # | point | verdict |
|---|---|---|
| 1 | M-system, Lemma 0, the model of A_lemmas_M.md | right; the open step is closed: *proved* (6 lines), *checked symbolically* at M = 3 |
| 2 | norms, (ψ1) to (ψ3), Lemma E | right |
| 3 | Lemma V, Θ | right; the γ = 20.7 beside Δ(m₀) in 7.2 is the center's, not the shifted point's |
| 4 | Lemmas R, N, Ω | right |
| 5 | Lemma D | right; its test is too slack (2000; 140 to 230 at the center), a sharp test is in point 5 |
| 6 | Lemma C, Theorem T | right; the zero is unique in a ball 1300 times larger than stated |
| 7 | numbers from the log | right but badly explained: `trunc_bound.py`, `trunc_norms.py` are trusted code, X′ is not stored |
| 8 | convergence (7.3) | right |
| 9 | `--cut` | right; one bound (the factor 1/(J + 3) in `high`) has no proof in the note; without `--cut` the output is unchanged |
| 10 | my check | passes; its mutations exit 1, except `noprop`, which no data reaches |
| 11 | 32 faulty copies | 5 of `trunc_bound.py` and 3 of the `--cut` code print the same numbers, 3 change only C; 7 of the `--cut` code are not caught |

Not errors: the constants are far from sharp (columns above harmonic 195 are 140 to 230 times below Lemma D's bound);
the majorant exponential for e^(ρ|E|/2) in Lemmas D and V gives M₀ = 195, and 137 with Θ also changed (point 5).

## 1. The M-system, Lemma 0, the model of A_lemmas_M.md
**Derivation.** A_all.md sections 1 and 2 at e = 0 with every product cut where it is formed give the note's section
2. `conv.py` (`Conv.res`, `order`): P_m = ΠΣ(ρ/2)D_l D_(m−1−l) is E_M, G_m = C_m/2m with C_m = ΠΣG_l P_(m−l) is c_M,
S_j = (2j + 1 + s)D_j − Σ_(l<j)Π(G_(j−l)S_l) is the first row Y = AΠ(cZ) solved for Z = S, and the residual (2j + 2 +
s)S_j − Σ2lΠ(D_l G_(j+1−l)) − ΣΠ(C_(j+1−l)D_l) is the second row. Lemma 0's proof is right. Missing: a zero of F_M has
Y = AΠ(…), so its harmonics are at most M; Re D_(0,1) = 0 equals Y_(0,1) + Y_(0,−1) = 0 only for real Y.

**The model of A_lemmas_M.md section 1** (D = ξP, S = zQ, V = Q − (1 + s)P, W = V + [(C − 1)Q], Ê = [P²/2]; `[CÊP]`
means [[CÊ]P], as in `inner_np.py`, `mul(cE, D)`, and `lemma6_usys_M.py`, `CEP = pr(CE, P)`). *Proved* for all orders
and M: the first model equation 2zP′ = V + [(C − 1)Q] says W = 2zP′ = 2TP and is `conv.py`'s first row. Multiply the
V′ equation by 2z²: V + [(C − 1)Q] = W, 2z²V′ = 2z²Q′ − (1 + s)zW, and what is left is (2T + s)(zQ) = [CW] + z[[CÊ]P]
with W = 2TP, which is `conv.py`'s second row term by term. *Checked symbolically*: `trunc_review_model.py 3` builds
both systems in sympy at M = 3 from the same free P_(j,μ) and w, and the V′ equation at z^(j−1) equals −½ times
`conv.py`'s residual_j exactly, j = 0, 1, 2, every harmonic (exit 0, 59 s). `--numeric=1` does the same with 60-digit
numbers at M = 3, 5, 7, 9 and j < 12 (ratio −½ to 10⁻⁴⁰). Three controls (the model's [CÊP] as one projection of the
triple product, conv's E not projected, no projection) give no constant ratio; each as `--mutate=` exits 1. The row
"not proved here; *numerical evidence*" can read *proved*. My own M-system (point 10) reproduces `conv.py`'s stored
zeros at M = 3, 5, 7 to 6×10⁻¹¹.

## 2. Norms and Lemma E
(ψ1) ψ(h + k) ≤ ψ(h) + |k| holds for every pair (T7: all h, k in −300 … 300, M = 1 … 61, none violates; slope 2
violates 26522 pairs and exits 1), so ‖fg‖_ψ ≤ ‖f‖_ψ‖g‖_σ; (ψ2), (ψ3) follow from ψ ≥ M + 1, ψ(h) ≥ 2M + 2 − |h|, ψ =
M + 1 ≤ |h| for |h| ≥ M + 1. Lemma E: the cut equation's series of moduli is coefficient-wise below the uncut majorant
ODE's solution (Π only removes terms), at most ½ρe^(ρε̂(ρ)/2)φ̂(ρ) at t = ρ. Right. T8 checks δc against it (5
settings: largest ratio 0.16; 300 random cases of M, Y, ρ, ω, column: 0.61; `--mutate=lemmaE`, bound × 10⁻², exits 1).
It is crude: ∫₀^ρε̂ = ρΣ|E_k|/(k + 1) is 0.576·2/ρ at the center, ρε̂(ρ) is 55.6·ρ.

## 3. Lemma V
Terms: a_c = ργ²ε (Lemma E (ψ, σ), two sources ≤ γε); a_W = a_c y + γy; Z − Z_M gives a_W/ρ; Φ − Φ_M = (c − c_M)Z +
c_M(Z − Z_M) + (1 − Π)(c_M Z_M) gives a_cγy/ρ + γa_W/ρ + γ²y/ρ = 2γ³εy + 2γ²y/ρ = Θ. Right. Recomputed (σ = 0.3, y_σ =
24.385, e_σ = 151.402): γ = 20.718, Θ = 6.62×10⁷ (Lemma R: V_M ≈ 10⁻²⁶, R_M = R). Lemma N at τ = 0.25: (24.635,
157.53), γ = 23.42, Θ = 1.004×10⁸, Θ/τ = 4.016×10⁸, Δ_M(193) = e^(−20.7)·4.016×10⁸ = 0.411 (the note's). T2: Θ against
the actual ‖Φ − Φ_M‖_ψ (the center's Y, 10 powers, 21 harmonics, M = 5, 9, 13): ratio ≤ 1.3×10⁻⁴ (≤ 8×10⁻³ at Y = 0.3,
0.1 times the center); `--mutate=bound` exits 1.

## 4. Lemmas R, N, Ω
R: rows outside the block weigh 1, block rows XA on Π_(M_b)(Φ − Φ_M), of norm ≤ e^(−σ(2M+2−M_b))Θ by (ψ2). N: ‖e‖_σ =
e^(σ|μ|) for a unit column (coefficients scaled by ρ^j); t ↦ (Φ − Φ_M)(Ȳ + te) is holomorphic into the ψ-normed space
(polynomial coefficients, entire majorants); on |t| = T = τe^(−σ|μ|) the point has ‖Y_t‖_σ ≤ y_σ + τ, ½‖Y_t²‖_σ ≤ e_σ
+ y_στ + τ²/2; Cauchy gives ‖w′(0)‖_ψ ≤ Θe^(σ|μ|)/τ. Ω: ∂_ω(AΦ) = A′Φ + AcB′W, |A′| = |μ|/|2j + 1 + iμω|² ≤ 1/(2ω),
|B′| ≤ 1/(2ρω); the difference has ψ-norm Θ/(2ω) + Θ/(2ω). All right. T3: five columns and the ω column (M = 5, 9, 13;
X′ = I), largest ratio 7×10⁻⁶ (ω); my tangent code agrees with central differences to 6×10⁻¹¹.

## 5. Lemma D
**My derivation, before the note's.** K_M e = N₁ + N₂ + N₃: N₁ = AΠ(c_M BΠ(c_M e)), N₂ = AΠ(c_M BΠ(δc Ȳ)), N₃ = AΠ(δc
Z_M), δE = Π(Ȳe), δc = ½∫Π(δc E_M + c_M δE). Replace each field by its series of moduli, harmonics counted from μ. In
N₁, N₂ only the harmonic at B and the output harmonic matter: if both are within s of μ, A and B act at harmonics of
size ≥ (m₁ − s)ω_low = a and give together at most 2(p + 1)/(|2p + 2 + ia′||2p′ + 1 + ia″|) ≤ (t + 1)/(t² + a²) ≤ g(a)
= 1/(2a) + 1/a², t = 2p + 1, because the output power p′ ≥ p (the outer c_M only raises it). In N₃ A acts alone: 1/a.
Any other chain has |Σ shifts| > s at B or at the output, so Σ|shifts| > s and it weighs at most e^(−σs) times the
product of σ-norms. A chain ending in a block row shifts by ≥ m₁ − M_b > s, so it is not near and carries XA; a near
chain ends at |μ_out| ≥ m₁ − s > M_b, outside the block, where X′ = 1 and A ≤ 1/a. With δc carrying its own propagator
a near chain is a path through the whole composite (δE, the products by E_M inside δc, then Ȳ, B, c_M, A); only the
two partial sums at B and at the output enter. ‖δc‖₀ ≤ (ρ/2)e^(ρ‖E_M‖₀/2)‖c_M‖₀‖δE‖₀ (Lemma E). This is the note's
bound term by term (N₁ 0.062, N₂ 0.628, N₃ 0.228, tail 0.004): **right**.

**Test.** `trunc_check.py`'s is 2000 times above its actual values; `noprop`, `notail` do not fire. T4: M = 261, the
center's Y in 14 powers, columns at harmonic 101 … 201, exact K_M e from my tangent code, norms of the 14-power
system, X′ = I (no block, no landing term). At the center the bound is 140 to 230 above (harmonic 195: 6.3×10⁻³
against 0.90). Slack: (i) g(a) peaks at p ≈ 240 but the fields' mass sits at p < 10, where the gain is (2p + 2)/a² ≲
10⁻⁴ (actual N₁, N₂, N₃ 2.8×10⁻⁴, 2.7×10⁻⁴, 6.1×10⁻³ against 0.057, 0.58, 0.21); (ii) ‖δc‖₀ is 0.10 to 0.18 against D₀
= 1.20. **Sharp case**, the gain at its peak: Y = 0.05 × the center (c ≈ 1), ω = 0.05, column at power 3, harmonic
195: |K_M e|₀ = 1.20 against 1.85 (σ = 0.3, s = 20), **ratio 0.65** (0.49 to 0.66 in seven more columns);
`--mutate=gain` (g/4) exits 1 (ratio 2.3). `noprop`, `notail` cannot fire: ‖δc‖₀ is at most 0.47 (0.68 in 300 random
cases) of even (ρ/2)‖c_M‖₀‖δE‖₀ (T8), so no column reaches D₀. The propagator is a sufficient device; I do not know
that it is needed.

**A sharper bound.** The majorant of c_M is below C(s) = exp(½∫₀^sê) and exp(½∫_s^ρê)C(s) = C(ρ), so ‖δc‖₀ ≤
(ρ/2)Ĉ(ρ)‖δE‖₀ with Ĉ(ρ) = exp((ρ/2)Σ|E_k|/(k + 1)) = 1.778, against ‖c‖₀e^(ρ‖E‖/2) = 4.68: D₀ = 0.459 for 1.21. The
same step in Lemma V (a_c ≤ Ĉρε₁, ε₁ = Σ|E_k|_σ/(k + 1), Θ̃ = 2Ĉ²y(ε₁ + 1/ρ); Ĉ_σ = 3.02 at σ = 0.3 where γ = 20.7,
5.2 at σ = 0.4 where γ = 650) lets σ rise. `trunc_review_majorant.py` (the search of `trunc_bound.py` with these
constants; exit 0 when its baseline gives 261): D₀ alone **M₀ = 195**, with Θ and D_σ **M₀ = 137**. *Numerical
evidence* of what the changed lemmas give; the changes are derived above and not otherwise checked.

## 6. Lemma C and Theorem T
C: ‖E(Y′)‖₀ ≤ ‖Ē‖₀ + ‖Ȳ‖₀r₂ + r₂²/2, ‖c_M‖₀ ≤ g₂, A and B change by k = (1 − r₂/ω̄)⁻¹, Cauchy on circles of radius (r₂
− ρ_b)/2: right. T5: six direction pairs at M = 9, second differences of AΦ_M ≤ 3.6 against C_M(X′ = I) = 3.5×10⁴.
**Closing**: r = 2R/(1 − Z) = 1.329×10⁻¹⁴ gives R + (Z − 1)r + Cr²/2 = −R + 2CR²/(1 − Z)² = −5.15×10⁻¹⁶ + 1.9×10⁻¹⁹; Z
+ Cr = 0.9225 + 2.9×10⁻⁵. **Uniqueness**: G_M contracts by κ = (1 + Z)/2 = 0.9612 on the ball of radius r_big = (1 −
Z)/2C = 1.79×10⁻¹¹ and maps it into itself (4RC = 4.5×10⁻⁶ ≤ (1 − Z)² = 6×10⁻³): the zero is unique there, 1300 times
r_M. **Reality**: Π, A, B, the phase row and X′ commute with (Y_(j,μ), ω) → (conj Y_(j,−μ), conj ω): right. **No term
grows with M**: M enters only through e^(−σ(M+1−m)), e^(−σ(M+1)), e^(−σ(2M+2−M_b−m)) and n_c, n_Z; with P = (0.3,
0.25, 193, 0.3, 70) fixed and m₀ ≤ M all fall; C_M and m₀ + 2 − s = 125 > M_b do not depend on M: right.

## 7. Which numbers of the certificate are used
The log (raw-data commit dbae48527, read by `git show`) prints R 5.14e-16, |X′A| 5.95e+04 (`.2e`), columns 0.0944,
0.5203, 0.5000, 0.4342 (`.4f`), w 1.1e-04 (`.1e`). Python rounds to nearest, so the true value is at most half a unit
of the last digit above the printed one, and `up()` adds a whole unit: 5.15e-16, 5.96e4, 0.0945, 0.5204, 0.5001,
0.4343, 1.2e-4 are upper bounds (the program uses them). The classes match the code: `inside` (j ≤ J, μ ≤ M_b) is the
block, the other matrix columns (j ≤ J + 1, 0 < μ ≤ 101) "next to it", `high` is j ≥ J + 2 for every μ, `wide` is j ≤
J + 1, |μ| > 101: the note's table is right. **Missing:**

1. the log was made by `nk_point.py` at 1b21213ef (hash 2e56cf44b967); the file changed since (93c1f3b11, 83eee7bdd,
   2cebcd19b). Without `--cut` the J 20, M 9 run at 149afb0c0 and at HEAD prints the same lines but the hash and the
   times (222 s each). The full rerun at HEAD is a fleet command below.
2. X′ is a float64 inverse made inside the run and not stored; another machine's differs in the last digits. The
   verdict has margin (Z_M = 0.9225, XA only in terms ≤ 10⁻¹⁰): say in 7.1 that it needs Z_*, R, XA no larger than
   logged.
3. `trunc_bound.py` and `trunc_norms.py` compute in float64 with factors 1 + 10⁻⁹, 1 + 10⁻¹⁰, not in ball arithmetic.
   Every inequality has margin ≥ 10³ (Z = 0.92 against 1; r_big = 1.8×10⁻¹¹ against 10⁻⁶), so *certified* stands, but
   the two belong in the trusted column.
4. `trunc_norms.json` is reproduced bit for bit by `trunc_norms.py`; T6 re-derives y_σ, e_σ from the center's
   coefficients by direct convolutions (all powers of Y², all harmonics): the file is never below mine and within 10⁻⁶
   above up to σ = 0.45.

## 8. Convergence (7.3)
x_M − x = G_M(x_M) − G_M(x) − X′(F_M − F)(x) gives |x_M − x| ≤ |X′(F_M − F)(x)|/(1 − κ). With Ŷ the harmonics ≤ K of
Y, K ≥ 71, x̂ is in the ball and the mean value inequality with |X′F_M′| ≤ 1 + κ = 1.9612 and |X′F′| ≤ 1 + 0.5204 +
2.43×10⁸ r_big = 1.5247 ≤ 1.55 gives the constant 3.5112 ≤ 3.52; the first term is Lemma R at x̂ with ‖Ŷ‖_σ ≤ y_σ +
e^(σK)r, which goes to 0 as M → ∞ at fixed K; limsup_M |x_M − x| ≤ 3.52ε_K/(1 − κ), and ε_K → 0 as K → ∞. Right (M
first, then K); no rate, as stated.

## 9. `--cut`
Read against the diff 149afb0c0..HEAD. **The projection is at every product**: E (`pi(Y*Y)`), the Picard step of c
(`pi(c*E)`), W, G in `State`; in `Matrices` δE = Π(Ȳe), `propagate`'s Π(c d) and δc E, BΠ(ce), BΠ(Ȳδc), Π(Zδc),
Π(cδZ); the ω column is linear in fields already cut. `propagate` is δc_m = (ρ/2m)(Σc_l d_(m−1−l) + Σδc_l E_(m−1−l)),
exact power by power. `leave` = 0 is right when the box reaches M + 1 (guard `Lm ≥ CUT + 1`). K_M e = 0 for odd |μ| ≥
2M + 3 (Π(c_M e) needs |μ − k| ≤ M, |k| ≤ M + 1; δE needs |μ − ν| ≤ M + 1, |ν| ≤ M_c ≤ M), so `wide` = 0 for M₂ ≥ 2M +
2 (made odd: 2M + 3) is right. **Not proved in the note**: `high` (j ≥ J + 2) keeps the factor 1/(J + 3) on d₀·back
with the propagator-enlarged W, G. It holds: δc has no power below j + 1 ≥ J + 3, so m v̂_m ≥ (J + 3)v̂_m and V(ρ) ≤
(ρ/(2(J + 3)))(Vε̂ + φ̂)(ρ), ‖δc‖₀ ≤ (ρ/(2(J + 3)))‖φ‖/(1 − ρ‖E‖/(2(J + 3))) ≤ (ρ/(2(J + 3)))e^(ρ‖E‖/2)‖φ‖. Add it to
section 9. `cut_exponential` was read, not re-derived. Minor: its `tail(K)` overflows a float for x ≳ 39
(OverflowError, not the assert `Exact` catches; checked: x = 38 runs, x = 40 fails): the run stops, nothing unsound.
`remV` is always 0. **Without `--cut`** the J 20, M 9 run prints identical lines (Z = 5.4×10⁵: it does not close, as
the note's small block). `trunc_cut_check.py` passes at HEAD; `--mutate=leibniz` and `full` exit 1.

## 10. My own check
`trunc_review_check.py` (exit 0, 4 minutes; imports no code from `conv.py`, `nk_*.py`, `trunc_*.py`; it shares only
data: the center's file and the stored zeros' digits): T1 the M-system's zero at M = 3, 5, 7, 9 against the stored
zeros (A, ω/ω₀ within 6×10⁻¹¹; M = 5: 2.7185791892, 0.9992284032) and |ω₉ − ω| = 2.14×10⁻⁶, the note's row; T2 Θ; T3
five columns and the ω column; T4 Lemma D; T5 Lemma C; T6 the center's norms; T7 (ψ1); T8 δc. Mutations, exit codes:
`bound` 1, `cut` (E cut at M − 1 in the M-map) 1 (T1 and the tangent test fail), `gain` 1, `weights` 1, `psi2` 1,
`lemmaE` 1, `noprop` 0 (cannot be reached, point 5).

## 11. Faulty copies
`trunc_review_faults.py` changes one line of a copy and compares what it prints: `trunc_bound.py` (M₀, P, the Z, R, C,
r, r_big rows), `nk_point.py` at the small block of `trunc_cut_check.py` with `--M2=21` and `15` (20 s each), and
`trunc_cut_check.py` on the copy. 16 + 16 faults:

- **Same numbers, `trunc_bound.py` (5)**: block rows' cost 2M + 2 − m without M_b; no block-row term in R and N; no
  landing term in D's tail; margin 8 above the block removed; n_c, n_Z without their e^(−σ(M+1)) terms. All are below
  10⁻¹⁰ at M₀: the program's output cannot see an error in them (the note says so for XA); they matter only if M₀
  falls (point 5).
- **Only C, r_big, κ change (3)**: k for k², Cauchy radius to the first power, g₂ for g₂² in Lemma C: C = 1.3×10⁹,
  2.3×10⁹, 4.7×10⁸ for 2.17×10⁹. M₀ stays 261; the closure does not constrain C within 10⁴.
- **Small change, M₀ the same (3)**: Θ without (1 − Π)(c_M Z_M) (Z_hi,wi 0.9112 → 0.9098), the gain without 1/a²
  (Z_direct 0.9225 → 0.9196), no unit added to the log's digits (Z_near 0.5203).
- **M₀ moves (5)**: a_c with γ for γ² (249), a = (m₁ + s)ω (189), no N₃ (231), D_σ with γ for γ² (249); the radius
  R/(1 − Z): no M ≤ 420 closes (exit 1).
- **`--cut`, caught by `trunc_cut_check.py` (6)**: projection one harmonic low, no δc E term, integral without ½, box
  two harmonics short, c from the uncut equation, δc = I(δE).
- **`--cut`, printed numbers change, not caught (7)**: Norms without the propagator (at M₂ = 21 it crashes in
  `tail(K)`, at M₂ = 15 Z 7.1×10⁶ for 1.28×10⁷), G's propagator bound dropped (Op 674 for 758, Z lower), `wide` = 0
  from M₂ = M + 2 (same at M₂ = 21, Z 5.4×10⁴ for 1.28×10⁷ at 15), W not projected, G not projected, E not projected
  (only the remainder grows), Picard series stopped at 10⁻³ (remainder). `trunc_cut_check.py` tests the matrices'
  columns, not `State`'s W, G or `Norms`, `high`, `wide`: the note says so. The two that lower Z (no propagator, G's
  bound) would make the certificate unsound, and nothing in the program or its tests flags them. Proposed test: Lemma
  D's bound as `Norms` forms it against my T4 columns (X′ = I).
- **`--cut`, same numbers (3)**: `leave` = 0 whatever the box; the block's harmonics not cut to M (no effect when M_b
  ≤ M); C with k for k² (the small block prints `|X′F″| ≤ inf`: the curvature branch runs only in the M = 31 pilot).

## Changes proposed to the note
1. Section 2, last paragraph and table row 2: "*proved* (conv.py's second row is the model's V′ equation after W =
   2TP; [CÊP] = [[CÊ]P]); *checked symbolically* by `trunc_review_model.py`". Lemma 0: add "a zero of F_M has Y =
   AΠ(…), so its harmonics are at most M".
2. Sections 5 and 13: add `trunc_bound.py`, `trunc_norms.py` to the trusted code ("float64, factors 1 + 10⁻⁹, margins
   ≥ 10³"); in 7.1: "X′ is the matrix of the logged run; the verdict needs Z_*, R, XA no larger than logged; the zero
   is unique in |x − x₀| ≤ r_big = 1.79×10⁻¹¹".
3. 7.2: "γ = 20.7" → "γ = 23.4 at the shifted point, 20.7 at the center". Section 6: replace "a slack of 2000 … not a
   tight one" by "`trunc_review_check.py` T4: ratio 0.65 in the sharp case (gain at its peak), `gain` fires; the
   propagator cannot be tested".
4. Section 9: add the proof of the factor 1/(J + 3) for the cut system (point 9) and the untested list of point 11
   (`State`'s W, G, `Norms`, `high`, `wide`).
5. Optional, sections 3 and 6: Lemma E with ∫₀^ρε̂ in place of ρε̂(ρ), D₀ = (ρ/2)Ĉ(ρ)‖Ȳ‖₀, Θ̃ (point 5): M₀ = 195 or
   137.

## For a fleet machine
- Full certificate at HEAD, no `--cut` (824 s, 3 threads): `nohup nice -n 10 python3 nk_point.py
  ../../../choptuik-large-d-raw/I361-modes/center/inf130.json inf 60 31 --Jc=130 --Mc=71 --M2=101 --goal=1e-20
  --rho=41/1024 > inf130_head.log`; compare R, |X′A| and the column maxima with the log (point 7).
- `trunc_review_check.py --center=…/inf130.json` on an arm64 or Windows machine (4 minutes, one process): the float64
  sums of T6 on another platform.
Not done: that rerun; a proof of `cut_exponential`'s remainder; `high` and `wide` of the cut system against actual
columns with X′; Lemma V at M ≥ 61 by my code (below my float64).
