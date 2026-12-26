# Review of A_all_modes_energy: the energy estimate for smooth modes (#361, P13)

Reviewed: [A_all_modes_energy.md](A_all_modes_energy.md) (commit 211dd0f78), with sections 1 and 2 of
[A_all_modes_smooth.md](A_all_modes_smooth.md) and `data/mode_energy.csv`. Program of this review:
`solver/inner_conv/mode_energy_review.py` (shares no code with `mode_energy_check.py`). Written by Claude (Anthropic)
under Nathan Moinvaziri's direction, 2026-12-26. Status words as in [AGENTS.md](../AGENTS.md). Part 2 (section 9) was
read once more before the merge; no further review.

## Verdict

**The claim stands: no step is wrong in a way that changes the conclusion.** The level-k rate
β_k = (n+1)/2 − (k+1) + (k+½)m_x is exact at top order (an identity in exact rationals, k = 1, 2, n = 5, 6, 20), the
non-local top-order term is smaller than the note says, and `number` reproduces m_x ≤ 0.1075 with a bound that is
sharper. Six items in the text need repair or rewording (table); none moves k1 by more than 1.

| # | rank | where | finding |
|---|---|---|---|
| 1 | wrong step (justification; the bound it gives is valid) | §4 | P_l(If) = ∫s^{1+l}(P_lf)(sx)ds is false for I f = e∫₀ˣyf. d(If) = e x f, so P_l(If) = P_{l−1}(e x f). The top-order coefficients of N_k are c e x Ψ_b and (−1)^k c e x Π_b, with no J term and no k a′ term; a₁, a₂ overcount. C_nl falls from 0.92 to 0.37 at D = 1113.11, k1 from 624 to 623. |
| 2 | gap | §5 | The induction "for each level i, d/dτ\|W\|_i² ≤ … ‖W‖_(i−1)" is not closed for i ≤ (n−3)/2: the non-local terms of level i need Lemma P with j > (n−3)/2. Repair: Gronwall once on ‖·‖_(k−1) and once on ‖·‖_(k) (§5 below). |
| 3 | gap | §5 | Nussbaum's formula is for the ball measure; the proof covers with diameters (Kuratowski). Say that the two are equivalent up to a factor 2, and state which essential spectrum is meant (§5 below). |
| 4 | gap | §7 | Theorem E for D in [1114, 2002) quotes Theorem A of smooth, which is stated for D ≥ 2002. Its inputs hold in box 2 (O4, section 9); smooth should say D ≥ 10018/9. |
| 5 | wording | §4 | "I is bounded only above level (n−3)/2" is true for ‖P_lIf‖ ≤ C‖P_lf‖. The only real obstruction is level 0 of g = I hE; P_lg (l ≥ 1) is level l−1 of hE. |
| 6 | wording | §3 | "the packets come within 0.2 of the bound (k ≤ 2)": mine come within 0.12 to 0.18 (k = 1) and 0.30 to 0.38 (k = 2). §6 sharpest bound is 4Aρ/(ρ−s)², the note's is 1.0003 times it. smooth §2: "r = 4em², R = 2.17" is R = 2m = 3.07. |

## 1. Forecast (forecast.md, scored)

Predicted: the N_k constants of §4 and the level induction of §5. Both hit (items 1, 2). Predicted a missing k a′
term on P_k(I hE): it is there on the note's route and is not top order on the right route (item 1). Predicted slack
0.1 to 1 below the bound: principal part 0.12 to 0.18 (k = 1), 0.30 to 0.38 (k = 2); the non-local bound 0.01 to 0.09.

## 2. The system (step 2)

`system` linearizes A_all.md §1 itself (the (Y, Z) equations in x = ξ√n with T = ½x∂ₓ, perturbing Y, Z, E and c =
exp(½∫E du)), and compares with the note term by term (sympy, n symbolic): Π_τ + xΠ_x + Π = x⁻ⁿ(xⁿ(cΨ + hcΨ_b))_x,
Ψ_τ + xΨ_x + Ψ = (cΠ + hcΠ_b)_x, (hc)_x = e x(hcE + c hE), and (1 + e₁(x∂ₓ+2))hE = S₁ + R₁hE with S₁, R₁ as in box
§1. All residuals 0. Mutations `--mutate=hc` and `sign`: exit 1. **Right.**
- Inner boundary: Π even and Ψ odd make x = 0 a reflection; c(0) = 1. The boundary terms at 0 vanish for the analytic
  W the identity is applied to; the estimate then extends by density. **Right.**
- `speeds`: sup|c| ≤ 1.53757 (box 1), 1.53590 (box 2) < 1.6, so X ± c ≥ 0.0624 > 0 at every phase. m is an ℓ¹ norm on
  |u| ≤ ρ, so it bounds c on real x and every real θ. `--mutate=smallX` (X = 1.5): exit 1. **Right.**
- `cone` (smooth's checker) on new states at D = 1114, 1500, 1999: contraction of the backward flow on [−X, X] 0.4409,
  0.4406, 0.4404 (numerical evidence). k0 = ⌊(n/2+0.1)/λ_g⌋ = 559 at D = 1114, and k1 = 623 or 624 is above it:
  the energy bound is weaker than the cone's sharp threshold, as it must be (1 − m_x ≤ λ_g).

## 3. The level-k estimate (step 3)

`level` (sympy, n symbolic, k ≤ 3) expands every term of the level-k equations, local and non-local, in the basis P_i:
P_k(−(xf_x+f)) = −(x∂ₓ+k+1)P_kf; the local coupling is −cP_{k+1}Ψ + (−1)^k(k+1)c′P_kΨ and
+cP_{k+1}Π + (−1)^k(k+1)c′P_kΠ; no pole at x = 0. **Right.** `energy` (exact Fractions) takes a planted
c = exp(½∫E du) (E = E₀ + E₁s, sup c ≈ 1.2 to 1.5 < X = 8/5), Π_b, Ψ_b, solves hE = (1 − HR₁)⁻¹HS₁ as a series
(N = 50 terms or more), and forms the full right side with hc = c·I hE. For 50 states each (43 random polynomials of
degree 3 to 6; 4 packets Π = (1−y²)⁶T_q(y), q = 8 to 24, Ψ ≈ ±Π, y = 1 at X; 3 narrow smooth bumps (1−y²)^{2M},
M = 4, 8, 12) at n = 5, 6, 20 and k = 1, 2:
- the principal rate equals (n+1)/2 − (k+1) times |Λ_k|², plus the boundary form, plus (−1)^k(2k+1)∫c_xΠ_kΨ_k xⁿ,
  exactly (difference 0; also with n and X symbolic on degree-2 data, k ≤ 3: `principal`). So the coefficient is
  2k+1, not 2k+3, and the flux term is ≤ 0 as claimed;
- principal rate ≤ β_k|Λ_k|², least slack over the states 0.146, 0.117, 0.175 (k = 1) and 0.328, 0.301, 0.376
  (k = 2) at n = 5, 6, 20;
- |⟨Λ_k, N_top⟩| ≤ C_nl|Λ_k|², N_top = (c e x Ψ_b P_khE, (−1)^k c e x Π_b P_khE): least slack 0.029, 0.091, 0.009
  (k = 1) and 0.022, 0.075, 0.008 (k = 2). The constant is nearly attained on non-oscillating states;
- the remainder (full rate − principal − N_top) is lower order: ‖rest‖/‖W‖_(k−1) does not grow with the degree (3 to 56;
  largest 8.1, and 7.5 at degree 40 against 8.1 at 56 for n = 20, k = 1). A missing top-order term would grow like
  the degree;
- total: rate ≤ (β_k + C_nl)|Λ_k|² + ‖rest‖|Λ_k|, least slack 0.29 to 0.68 over the six cases. The states reach
  rate/|Λ|² = 1.003 (n = 5, k = 1, bound 1.197 + 0.822) and 8.52 (n = 20, k = 1, bound 8.697 + 0.461).

Mutations: `--mutate=sign` (scaling term), `coef` (k+1 → k), `beta` (k+½ → k−2), `noflux`: exit 1. A sign flip of
N_top is not caught here (§4, last item); `level --mutate=top` catches it.

## 4. The constraints (step 4)

- *H bounded on every level.* **Proved** by the note, confirmed: P_kHf = (n−1)∫tⁿ⁺ᵏ(P_kf)(tx)dt on x^{2j} (sympy),
  ‖P_kHf‖ ≤ q_k‖P_kf‖ on 120 random polynomials (largest ratio to the bound 0.76).
- *I.* ‖If_ε‖/‖f_ε‖ → ∞ for f_ε = x^{−5/2} on [ε, X], n = 5, so I is unbounded on level 0. The identity of §4 is false
  (item 1): it holds for I′f = ∫₀¹sf(sx)ds, and I f = e x² I′f. Since d(If) = e x f, only g = I hE at level 0 needs a
  decay estimate (Lemma P with j = k−1 > (n−3)/2); all P_lg are level l−1 of hE.
- *Lemma P* (**proved**; I rederived its first step, the later steps integrate the same bound): V-type
  |g(x)|² ≤ x^{−(n−1)}‖d*g‖²/(n+1) (checked, ratio to the bound up to 1.0000, sharp for g = x), S-type
  |f(x) − f(X)|² ≤ x^{−(n−1)}‖df‖²/(n−1) (0.53). Each step up gains one power of x.
- *Nothing of order one in hc's derivative.* **Right**: the top coefficient is c e x Ψ_b = O(e·sup Ψ_b), by `level`.
- *C_nl independent of k.* **Right**, a fortiori: the top-order coefficients do not contain k, and q_k falls with k.
  Corrected values (same nodes' norms): C_nl = 0.37, k1 = 623 at D = 1113.11; 0.20 and 1060 at D = 2002.
- *(1 − HR₁)⁻¹.* The top-order bound 1/(1 − q_k sup|R₁|) is right. On F_k the inverse exists with all levels: O3.
- *Remark (sketch, not checked further).* a = c e x Ψ_b vanishes like x² at 0, and H_k is a Volterra operator that
  smooths away from 0, so a·H_k is compact on L²(xⁿdx): N_top would not enter the essential radius, and C_nl could be
  dropped from β_k there. This is why N_top is small on oscillating and on central states in `energy`.

## 5. The space and section 5 (step 5)

- F_k is a Hilbert space (closedness of the P_i in distributions). The inclusion F_k → F_{k−1} is compact for real
  n > 1: Rellich on [δ, X]; near 0 ‖g/x‖² ≤ ‖d*g‖²/n from ‖d*g‖² = ‖g′‖² + n‖g/x‖² + nX^{n−1}g(X)², an identity (exact,
  `lemmap`), and the Hardy inequality with weight xⁿ⁻² for f − f(X). **Right.**
- The induction (item 2). Level i ≤ (n−3)/2 has non-local terms P_ig, P_ihE that need ‖hE‖_(j), j > (n−3)/2. The
  fix: for k ≥ k1 use Lemma P with j = k−1 once. Then every level l ≤ k of the right side is bounded by ‖W‖_(k) (and
  levels ≤ k−1 by ‖W‖_(k−1)), so Gronwall on ‖·‖²_(k−1) gives ‖UW‖_(k−1) ≤ C‖W‖_(k−1), and on |W|_k gives the
  estimate with K‖W‖_(k−1), K finite (the fields are analytic for |u| < ρ, that is |x| < √(ρn), which exceeds X).
- Measure of noncompactness: covering by sets of F_k-diameter ≤ χ + δ, then F_{k−1}-diameter ≤ ε, gives χ(MB) ≤ aχ(B)
  for the Kuratowski measure. **Read** (only secondary descriptions; the 1970 and 1993 texts were not available):
  Nussbaum, Duke Math. J. 37 (1970) 473–478 gives r_ess(T) = lim γ(Tⁿ)^{1/n} for the ball measure γ; Mallet-Paret and
  Nussbaum (Proc. AMS 139 (2011), no. 3) say the results hold for measures equivalent to Kuratowski's; Hennion,
  Proc. AMS 118 (1993) 627–634, is cited by others for the same use. Since α ≤ 2γ and γ ≤ α, the limit is the same.
  What Lemma B needs is Nussbaum's essential spectrum (outside the disc of radius r_ess the spectrum is isolated
  eigenvalues of finite algebraic multiplicity); the note should quote it. **Gap (wording), item 3.**

## 6. Lemma B and section 7 (step 6)

Lemma B holds as proved (both directions of "P_E = 0 ⇔ P_F = 0" follow from j injective and jP_E = P_Fj).
Hypotheses: j: E → F_k is continuous (Cauchy), injective; dense range is O1; M_F is the extension of jM_Ej⁻¹ from a
dense set, bounded by the §5 estimate on E, and jM_E = M_Fj by construction. Domain of dependence: rays leave
through ±X, hE depends on [0, x], so restriction to [0, X] commutes with the flow. A C^∞ mode lies in every F_k (O2)
and solves the equation in F_k. The energy estimate holds for classical solutions, so applied to the difference with
Uw_m (w_m → v analytic) it gives M_Fv = v(T): an eigenvector of M_F, and by Lemma B it lies in E. For D in [1114,
2002) the count is box 2 of box.md and Theorem 2 of disc.md assumes only e ∈ (0, 1), a real zero with fields in
𝒜(ρ₁), q(s) < 1 and e‖c‖_s² < s, none of which names D. Theorem A needs R > X, with R = √(r/e) and r in (em², ρ].
**Conclusion follows** (item 4); `disc` on new states at D = 1114, 1500, 1999: e sup|c|²/r ≤ 0.25, min
Re(x̄(x+c))/R² ≥ 0.50, contraction ≤ 0.72 (numerical evidence, 3 radii each).

## 7. Section 6 (step 7)

Own route: h = g/(2A − g) maps |u| < ρ into the unit disc (Re g ≤ A = ln m, g(0) = 0);
Schwarz–Pick |h′| ≤ (1−|h|²)ρ/(ρ²−|u|²) and |1+h| ≥ 1−|h| give sup|g′| ≤ 2Aρ/(ρ−s)² and
sup|E| ≤ 4Aρ/(ρ−s)², attained by g = 2Au/(ρ+u), so it is sharp for the hypothesis.
Borel–Carathéodory (circle r′ = (s+ρ)/2, then Cauchy) gives 102 at D = 1113.11: weaker, same order.

| D | own sup\|E\| | own m_x | note's sup\|E\| | note's m_x |
|---|---|---|---|---|
| 10018/9 | 48.389 | 0.10714 | 48.550 | 0.10750 |
| 2002 | 45.866 | 0.05642 | 45.913 | 0.05648 |
| 10⁴ | 43.535 | 0.01071 | 43.537 | 0.01071 |

m = 1.5376 ≥ m_upper of boxes 1 (1.53757) and 2 (1.53590), and the boxes cover e ≤ 13/10000 (D ≥ 771.2). m_x is
increasing in e, so D = 10018/9 is the worst case. `number --mutate=bigm`: exit 1.

## 8. Planted faults (step 8)

`all` runs each part and the controls; exit 1, each: `system --mutate=hc`, `sign`; `speeds --mutate=smallX`;
`level --mutate=coef`, `top`; `hlevels --mutate=q`; `lemmap --mutate=const`; `principal --mutate=noflux`;
`energy --mutate=sign`, `coef`, `beta`, `noflux`; `number --mutate=bigm`.

Proposed diffs to the note (made in the version merged with this review):

    §4:  -a₁ = sup|c e x Ψ_b| + J(sup|c d*Ψ_b| + sup|c_xΨ_b|), a₂ the same with Π_b, dΠ_b, and J = …
         +a₁ = sup|c e x Ψ_b|, a₂ = sup|c e x Π_b|: P_k(I hE) = P_{k−1}(e x hE) is level k−1 of hE,
         +so it belongs to K‖W‖_(k−1)
    §4:  -The level-l term P_l(I f) = ∫ s^{1+l}(P_l f)(sx) ds is bounded by …
         +I is unbounded on level 0 (f ~ x^{−a}, 2 ≤ a < (n+1)/2). For l ≥ 1, P_l(I f) = P_{l−1}(e x f).
    §5:  -By induction on i, Gronwall gives ‖U(t, s)W‖_(i) ≤ C_i‖W‖_(i)
         +With j = k−1 in Lemma P, Gronwall on ‖·‖_(k−1), then on |W|_k, gives …
    §7:  +Theorem A of smooth holds for D ≥ 10018/9: its inputs are boxes 1 and 2 of data/cone_range.csv.

## 9. Part 2: my proofs

**O1** (density of even polynomials in F_k, n ≥ 3, real). Extend (Π, Ψ) across X in H^k(X/2, 2X) with compact support.
For n ≥ 3, L = d*d on type S is limit-point at 0 (x^{1−n} ∉ L²(xⁿ)), so it is essentially self-adjoint, and the
Hankel transform ℱ of order (n−1)/2 (of order (n+1)/2 for Ψ = xG) is unitary on L²(xⁿdx) with ℱLℱ⁻¹ = ξ²; P_{2m} = L^m,
‖P_{2m+1}f‖² = ⟨L^{2m+1}f, f⟩. So F_k(R₊) = {f: (1+ξ)^kℱf ∈ L²}. Cut ℱf at ξ ≤ Λ: f_Λ → f in F_k, and f_Λ is entire
in x² (Π) or x times such (Ψ). Its Taylor polynomials converge in C^K[0, X] for every K, and P_i is a differential
operator of order i in s = x² with polynomial coefficients, so they converge in F_k. ∎ (For n < 3, which the note
does not need, the Friedrichs extension is used.)

**O2** (C^k with parity ⊂ F_k, n > 0). P_if = Σ_j a_{ij}x^{j−i}f^{(j)}, a_{ij} constants in n. Take the Peano expansion
of f ∈ C^k even: f = Σ_{l ≤ k}f^{(l)}(0)xˡ/l! + r, r^{(j)} = o(x^{k−j}). P_i kills the monomials x^{2m} with 2m < i (the
chain d, d*, … reaches d(const) = 0; the coefficients d*x^a = −(a+n)x^{a−1} are nonzero otherwise), and P_ir = Σ_j
x^{j−i}o(x^{k−j}) = o(x^{k−i}) is bounded for i ≤ k. So P_if is bounded near 0 and in L²(xⁿdx). Same for odd f with
the V-type chain. ∎

**O3** (1 − HR₁ invertible on every F_j). On ⊕_{i≤j}L² the operator f ↦ (P_iHR₁f)_i is block lower triangular: P_i(HR₁f)
= H_i(R₁P_if + Σ_{l<i}a_{il}P_lf), H_i the kernel (n−1)tⁿ⁺ⁱ. Diagonal blocks H_iR₁ have norm ≤ q_i sup|R₁| ≤ 2 sup|R₁|
< 1 for all i ≥ 0 (q_i ≤ q₀ < 2; sup|R₁| ≤ q ≤ 0.205 certified in cone_range, 4×10⁻⁴ at the nodes). So 1 − (diagonal)
is invertible, and (1 − D − N)⁻¹ = (1 − D)⁻¹Σ_{m ≤ j}(N(1−D)⁻¹)^m is a finite sum. The Neumann partial sums of HR₁ lie
in F_j and are Cauchy in it, so (1 − HR₁)⁻¹ is bounded on F_j; it is Volterra (value at x uses [0, x]). ∎

**O4** (inputs of Theorem A of smooth and of disc 4.3, with the D certified). (a) A real zero with fields in 𝒜(ρ₁),
ρ₁ > ρ: A_all.md §7, D ≥ 200 (first program; the second from D = 240.095). (b) sup|c| ≤ m = 1.5376 < X and e m² < ρ:
`cone_range.csv` box 2 (D 771.2 to 2002) and box 1 (D ≥ 2002), python-flint, *certified*. (c) q(s) < 1 for s = r, ρ,
which gives ‖R₁‖ < 1 and the E-fixed point: same boxes (q ≤ 0.205 in the join, A_finite_D.md §6). (d) e‖c‖_r² < r with
r in (em², ρ] and R = √(r/e) > X: r = 4em² gives R = 2m = 3.07 and needs 4em² ≤ ρ, true for D ≥ 239. (e) the count of
box.md for 10018/9 ≤ D < 2002: box 2 (`mode_box2_*.csv`). None of (a) to (e) has D ≥ 2002 in it except the label.
Rerun (cheap, float64, *numerical evidence*): `conv.py zero` then `go` to D = 1114, 1500, 1999 (67 s, 7 s, 4 s), then
`mode_smooth_check.py disc` (9 checks) and `cone` (all ok), `transport` (residual 7×10⁻⁹ against terms of 25).

## 10. The range down to D = 10026/13

Written 2026-12-26 by a reader who wrote neither the note nor sections 1 to 9. Read: the note, smooth, disc,
[A_all_modes_box.md](A_all_modes_box.md) and the data below. Run: `solver/inner_conv/mode_energy_range.py` (new, shares
no code with `mode_energy_check.py`), and `mode_energy_check.py number` with its control.

**Theorem E holds for every real D ≥ 10026/13.** No step uses D ≥ 1113 or D ≥ 2002. Three sentences still quote numbers
of the old range (below). None is used at its old value.

**1. The inputs.** e = 1/(D − 2). Theorem E needs [0, 13/10000] without e = 0.

| input | used by | certified for e in | source |
|---|---|---|---|
| one real zero, continuous in e; ρ₁ > ρ by Lemma H′ of [A_all_spacetime_review.md](A_all_spacetime_review.md) | all three | [0, 1/2000], [1/2000, 13/10000] | `nk_box1.json`, `nk_box2.json`; the sharper join of box 2, radius 1.31×10⁻¹⁴ (raw2 I361-modebox2b-mm5, `center/join41.log`) |
| sup\|c\| ≤ 1.53757 and 1.53590, e m² ≤ 3.0537×10⁻³ < ρ | E, A, disc | the same two boxes, 32 intervals each | `cone_range.csv`, rows `all` of boxes 1 and 2, ok = 1 |
| q(ρ) < 1 in the ℓ¹ norm | disc | the same | `ok` of `cone_range.csv` gives q < 1 for the program's q. The values 0.0217 and 0.0557 are in its log (raw I89-cone-sprite, `run_final2.log`) |
| the counts 3 and 1 | E | [0, 1/2000], [1/2000, 9/10000], [9/10000, 11/10000], [11/10000, 13/10000] | `mode_box`, `box2`, `box3`, `box4`, `_left.csv` and `_right.csv` |

- *The boxes meet exactly* (Fractions, asserted by the program). The largest e is 13/10000 in every row.
- *The mode tables* do not state their box. For the last two I read it in all 155 raw records: the ends above, one
  program, one field file per box. In all eight tables the pieces run from Im λ = 0 to 3.83 without a gap, above ω ≤
  3.8222, and the largest column is 0.9680.
- *q of disc* has β = 20/19 on its first term, where the program has 1. So it is at most 20/19 of the program's, 0.0587.
- *Theorem A of smooth* says "D ≥ 2002". Its proof uses e‖c‖_r² < r, r ≤ ρ, R > X and ‖R₁‖ < 1, and none needs that
  label. *Theorem 2 of disc* names no D. Lemma B and O1 to O3 use n ≥ 3 and the bounds of item 2.

**2. The bounds for every e in the range** (*certified* from `cone_range.csv`; 260 intervals of e that cover [0,
13/10000], each a python-flint ball). The one input is sup|c| ≤ m on |u| ≤ ρ. With A = ln m, s = e X² and B(s) =
4Aρ/(ρ − s)²: |E| ≤ B(s) (section 7), and |E_u| ≤ B(s′)/(s′ − s) for s < s′ < ρ (Cauchy). The E equation of
[A_all.md](A_all.md) 1, solved for P, gives P = ((1 + 2e₁)E + 2e₁uE_u + e₁uE²)/(1 + e₁uE). So R₁ = e₁u(P − 2E) is
bounded by sup|c| alone, and no norm at a node is needed.

| quantity | claimed | found, largest over the range |
|---|---|---|
| max\|c_x\| | 0.1647 | 0.16291 |
| 2 sup\|R₁\| on the segment (O3) | 0.41 | 0.00133 |
| e m² | < ρ = 0.04004 | 0.003067 |
| r = 4e m² (O4) | ≤ ρ | 0.012267 |
| sup\|R₁\| on \|u\| ≤ r (Theorem A) | < 1 | 0.00429 |
| s = e X² | < ρ | 0.003328 |
| C_nl | finite | 0.653 |

Every bound is largest on the last interval, so the end e = 13/10000 is the worst case, as the note says. R = √(r/e) =
2m > X on both boxes. Controls, exit 1 each: `--mutate=wide` (e up to 1/198: 0.1647 fails from e = 0.00132 on),
`bigm` (m = 3), `smallX` (X = 1.5).

**3. k1(D).** It is finite for every D in the range: 1 − m_x ≥ 0.8353 and C_nl ≤ 0.653. The second number replaces the
nodes' values, so C_nl is now *certified* for every e in the range, and k1(10026/13) ≤ 461 with it. k1 grows like D/2,
so no k serves every D, and the theorem does not claim one. Nothing depends on k1 being below a stored number: the
theorem takes every k ≥ k1(D), a C^∞ mode lies in every F_k, and the papers' checks read only `one_minus_mx_low` of
`mode_energy.csv`. The proof does need k1 > (n + 3)/2. With the bound of section 6 as m_x, this follows from (n + 3)m_x
≥ X m B(0) > 100, more than the 4 it takes, for every e in the range. With a smaller m_x put into the formula, take k ≥
max(k1, (n + 3)/2).

**Sentences that keep the old range** (none changes a step):
- Note, section 3: "X² e ≤ 2.3×10⁻³" is the value at D = 1113.11. At D = 10026/13 it is 3.33×10⁻³, still below ρ.
- Note, section 4: "sup|R₁| ≤ 4×10⁻⁴ (nodes' norms)" is the value at D = 1113.11. `mode_energy.csv` has 8.4×10⁻⁴ at D =
  771.23. The bound of item 2 is 6.7×10⁻⁴ for every e. O3 above quotes the same 4×10⁻⁴.
- O3, O4(c) and the note's section 7 give q ≤ 0.205 as a number of boxes 1 and 2 of `cone_range.csv`. The table has no
  column q, and 0.205 is box 4's value (D 200 to 299.6). It holds on boxes 1 and 2, whose own values are above.
- O4(e) stops at D = 10018/9. The third and fourth boxes carry it to 10026/13.

**Only read, not rerun:** the certificates `nk_box`, `cone_range.py`, the discs of `mode_box.py`, and the hand proofs of
sections 1 to 9. Lemma H′'s hypotheses are taken from its text. The equations and `cone_range.csv` are shared with the
note, so a fault there stays hidden.

    mode_energy_range.py                                    # from solver/inner_conv, under 1 s; exit 0
    mode_energy_range.py --mutate=wide                      # and bigm, smallX: exit 1
