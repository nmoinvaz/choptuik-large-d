# Independent review of Lemma LC(3) and its place in Theorem B(3) (#364)

Reviewed: [B3_scope.md](B3_scope.md) 16 and [B_chain.md](B_chain.md) 13, against the claim "Lemma LC closes at M = 3 in
arc mode with d₀ = 2.43×10⁷ for every n ≥ e¹⁵". Script `solver/proof/lc3_review.py` (exit codes below). It shares with
`b8m3_lc.py`, `b8m_lc.py` and `b8_gain.py` only python-flint 0.9.0, the reduced system of B8_constants.md 1.2 and the
box of A(3)'s zero (A_M.md 6.2). Two checks read their record's h (*uses h*). The blind read and the forecast preceded
any of their code (`blind.md`, `forecast.md`).

## Verdict

**Holds, with gaps (G1 to G4).** My own series, exponents, N_L, r₄ and c₅ equal section 16's. d is 32.5 times below d₀
at ln n = 15, 20 and 45. The contraction holds at nine further ln n. Nothing fails; I built no closure of my own (G4).

| gap | what | status |
|---|---|---|
| G1 | "every n ≥ e¹⁵": contraction at 15 and 20 only; monotonicity of the secants was argued | closed later by [LC3_uniq.md](LC3_uniq.md): *certified* for ln n in [15, 201], *proved* beyond |
| G2 | double sector and σ-symmetry at M = 3 | not computed; σ holds in the series (4b) |
| G3 | (H8)(ii) with this d₀ first proves at ln n = 65.7, not 65.4 | 15.1's 65.4 is for d₀ = 0; 16.4's "from 66" is right |
| G4 | no second closure; the L band of β̂ is the tightest (0.73 of its bound on the real axis) | listed, not closed |

## 2. A second evaluation of what carries d₀ (`series`, `check`, `kernel`, `box`, `dcheck`)

The series solves the reduced system by a fixed-point iteration on polynomials in (1/n, x), in the gauge c(1) = 1 on
every harmonic (the division of C² − I by x² − 1 is exact, else it raises). `check` puts it into the original projected
(p, m, b, c) equations: residual slopes −5, −5, −5, −4 in log₁₀ n; `--mutate=beta` (sign of ββ) gives exit 1.

| quantity (ln n = 15, centre of the box) | mine | section 16 |
|---|---|---|
| exponents at x = 1 above (n−1)/2 | 3.2370 ± 11.2787i, 3.2176 ± 3.8876i | 3.237 ± 11.279i, 3.218 ± 3.888i |
| N_L = (n−1) min Re 1/(x(x+1)) − η_L on L | 1.575×10⁶ (ln n = 20: 2.337×10⁸) | 1.530×10⁶ (2.27×10⁸): their c₁ is cruder |
| η_L (sample on 126 points of L) | 14.12 | 15.215 (a bound, above my sample) |
| \|c₅(0)\|₁ | 7.464020×10⁵ (c₆: 1.967×10⁷, c₇: 4.61×10⁸) | 7.464×10⁵ |
| r₄ = Σ_m \|coef of ε⁵x^m in ρ₄\|/m | 4.71996×10⁵ | 4.72×10⁵ |

The box moves c₅, r₄ and the exponents by at most 3.7×10⁻¹² (`box`, vertices of the half widths, a sample, not an
enclosure). N_L is below the smallest Re ν (1.634×10⁶); doubled it is not (`kernel --mutate=nl`, exit 1). Non-resonance:
min |Im ν_i − Im ν_j| = 7.391 (their 7.39).

*uses h.* `dcheck` recomputes d₀ from the record's h (ρ₄ part, ∫[‖c^K‖(h_β + ‖q‖h_S)θρ⁵ + ‖β^K‖h_cρ⁵] ds/s over N0, Na
and L, with my q = ℓ((n−1)I + Λ)⁻¹): 2.4257×10⁷ against the recorded 2.4283×10⁷ at ln n = 15, and 2.384683×10⁷ against
2.384699×10⁷ at 20. Na's h_β term is 2.34×10⁷ of it, ρ₄ 4.7×10⁵. `--mutate=r4` and `--mutate=hb` (h_β,Na × 1.1): exit 1.

**Closure of my own: not built** (every band, the kernel gains and the 40 × 40 secants: a second implementation of
thousands of lines). Substitutes: (a) the d₀ functional above; (b) the true remainder inside the bands (3); (c) R is
10⁻²⁷ of Z, so terms quadratic in R are 25 orders below the linear ones (an estimate, not a bound on ‖L⁻¹‖). Their table
(not rerun) has the closure from ln n = 14.3. (H8)(ii) at δ_ref = 200, their `b8m3_h8.py` rerun by me with d₀ =
2.428×10⁷:

| ln n | 65.4 | 65.5 | 65.6 | 65.7 | 66 |
|---|---|---|---|---|---|
| δ_Φ | 201.045 | 200.656 | 200.275 | 199.901 | 198.823 |

So with this d₀ the first proved ln n is in (65.6, 65.7]. d₀ = 0 gives 65.4 (15.5), d₀ = 6.1×10⁷ gives 66 (G3).

## 3. The true size of d (`truth`; python-flint series at 256 bits, scipy Radau on the linearised equation)

R = Z − Z^K obeys xR′ = JR + ρ (J = ∂G/∂Z at Z^K, ρ = G(Z^K) − xZ^K′, both in 256 bits; 512 at ln n = 45). It is solved
on [10⁻³, 1 − η] for the inhomogeneous solution and five c(0)-unit solutions. The gauge R_c(1) = 0 is a 5 × 5 solve
(first order in η = 10⁻³ and 10⁻⁴; the two differ by 2.3×10⁻⁵ relative).

| ln n | \|d\|₁ n⁵ numeric | formal Σ_{k=5..7} c_k e^k n⁵ | numeric / d₀ (2.428×10⁷) | max \|R\|/(h w), real axis, *uses h* |
|---|---|---|---|---|
| 15 | 7.463969×10⁵ | 7.463971×10⁵ | 0.0307 | V 0.019, S 0.23, β̂ 0.705, c 0.30 |
| 20 | 7.464017×10⁵ | 7.464020×10⁵ | 0.0307 | V 0.019, S 0.23, β̂ 0.735, c 0.31 |
| 45 | 7.464017×10⁵ | 7.464020×10⁵ | 0.0307 | V 0.019, S 0.70, β̂ 0.735, c 0.31 |

All five harmonics of d agree with the formal values to 3.3×10⁻⁷ (the gauge extrapolation, the same at the three ln n).
The truth is below the bound by 32.5; the spread is the change between the two η, not an enclosure.
Every point of the band table is inside (x = 0.003 to 0.999; 0.98 to 0.999 is band L): the tightest are β̂ on L (0.705
to 0.735) and β̂ at x = 0.05 in N0 (0.40 to 0.64).
Controls: `--mutate=c5` (leading c₅ dropped from the prediction) relative error 1.2×10⁵, exit 1; `--mutate=hb` (h_β,L
halved) ratio 1.41, exit 1.

## 4a. "Every n ≥ e¹⁵"

Contraction (their `lip`, box `uniq`, run by me; floors as in 13.4), certified θ and float Perron root:

| ln n | 15 | 16 | 17.5 | 20 | 22.5 | 25 | 30 | 45 | 65.4 | 100 | 1000 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| θ | 0.670 | 0.470 | 0.317 | 0.1945 | 0.133 | 0.0991 | 0.0673 | 0.0486 | 0.0476 | 0.0476 | 0.0476 |
| Perron | 0.637 | 0.427 | 0.270 | 0.145 | 0.0838 | 0.0496 | 0.0179 | 0.0009 | 1.5×10⁻⁵ | 0 | 0 |

d₀ is 2.3845×10⁷ at 25, 45 and 65.4. Non-increasing, no bump. *Argument, not proof*: each entry of the secant matrix and
of P_n(h) is a sum of products of n^e (e ≤ 0), ρ_max(n) = (1 + n^γ)²/n (decreasing, γ < ½), 1/N_L, 1/N_F, K_F and
n/(n−1) (all decreasing). The one growing factor is (n−1)/n in the derivative constants (|Λ| ≈ (n−1)/|x²−1| against m =
n w): 3.1×10⁻⁷ at e¹⁵. So M_n ≤ (1 + 3.1×10⁻⁷)M_15 at fixed h. I took the terms from Lemmas R and K, not from
`b8m_bounds.py`. (The code takes n for n − 1 there, so it has no growing factor: LC3_uniq.md 1.)

## 4b. B_chain.md 13.2 and 13.3 at M = 3: every place M = 1 enters

(1) c^K(1) = δ on every harmonic (the gauge, divisibility of C² − I): holds for the five harmonics of c here. (2) |2F|₁
in T_V and d a vector on five harmonics, not three: |[d 2F]|₁ ≤ |d|₁|2F|₁. (3) ‖Ω‖ = 3|ω| in T_V. (4) η_L (6.17 at M =
1; 15.2 bound, 14.1 sample here) in N_L, and ‖(D̃^K)⁻¹A^K‖ in |xR_S′| through η(1). (5) ‖Γ‖ on L in D̃'s lower bound
1.975 (4.4×10⁻⁶ at ln n = 15; also an M-dependent number). (6) The atoms (4 × 4 det, adjugate): same formulas, second
implementation `b8m3_ref.py`. (7) For real p the σ-symmetry reads Z_{−μ}(x̄) = conj Z_μ(x): it holds in my series
(c_{−ν} = conj c_ν, d included) because F_{−3} = conj F₃. (8) The h table and n₀ are numbers, not logic. The scalar
kernel (c₁, N_L) depends on M only through η_L.

## 5. What Theorem B(3) still needs (status at M = 3; ln n threshold; arc mode = the fixed sector)

| item | status | where | ln n | arc mode needs it? |
|---|---|---|---|---|
| A(3), lemmas S, 6a, 6b₀, 6b₁, start values | certified (real box) | A_M.md, A_lemmas_M.md | none | yes |
| Lemma F, R, B8(3) | certified, K = 4, arc mode | B3_scope 15 | ≥ 15 | yes |
| Lemma LC(3): (H-G), gauge d₀ | holds (this note); trusted code theirs | B3_scope 16 | ≥ 15 | yes |
| (H8)(ii), δ_ref = 200 | certified, δ_ref is M = 1's (A4), A2 assumed | B3_scope 15 | ≥ 65.7 (d₀ 2.428×10⁷) | yes |
| double sector Σ ∪ Σ̄ near x = 1, (H-LC)(2) | open at M = 3 (mirror argued) | B_chain 13.4 | ≥ 15 | for (H-LC), (E); not for (H-G), B8, (H8) |
| σ-symmetry | open; holds in the series | B_chain 13.4 | none | only if B7(3) uses real structure |
| Lemma J(3) | open | B_chain 14 | full mode ≥ 180 | **yes**: x* lies outside the arc sector |
| lemma S(3) over complex 𝒦(3), Lemma L(3), Lemma P(3), B7(3) | open | B3_scope 2 | — | yes |
| B5(1)(3) | numerical evidence only (flow bound) | B3_scope 13 | closes 21 to 36 (flow) | yes |
| B5(2)(3), B5(3)'s box and δ_ref | open | B3_scope 2, 15 | ≥ 65.7 via (H8) | yes |

## Reproduce (from `solver/proof/`; commands, exit codes and logs in the report's `final.log`)

`python3 lc3_review.py series | check | kernel --lnn=15 | box`; `truth --lnn=15 --eta=1e-3,1e-4 --bands=<scan.jsonl>
--out=T.json` (10 min); `dcheck --rec=<scan.jsonl> --L0=15`; `python3 b8m3_lc.py lip 25 --box=uniq --lipout=l.json`;
`python3 b8m3_h8.py 65.4,65.7 --box=uniq --d0=2.428e7`, with `<scan.jsonl>` = `b8m3_lc_scan_K4_arc_uniq.jsonl`. Controls
(exit 1): `check --mutate=beta`, `kernel --mutate=nl`, `truth --from=T.json --mutate=c5`, `dcheck --mutate=r4|hb`.
