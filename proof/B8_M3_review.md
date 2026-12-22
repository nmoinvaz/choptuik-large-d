# Independent review of the M = 3 certificate for B8 and (H8)(ii) (#364)

Reviewed: [B3_scope.md](B3_scope.md) 15 and `solver/proof/b8m3_{ref,cert,h8,csv}.py` with the code they call. Scripts of
this review: `solver/proof/b8m3_review_{direct,ode,tphi,eta,kernel,ident,c5}.py`. Everything below was run on x86-64
Linux with python-flint 0.9.0, FLINT 3.6.0, mpmath 1.3.0, scipy. I did not read the author's report before writing this.

## Verdict

**Holds, with two gaps to name (findings 1, 2) and three corrections to the text (3 to 5).** I found no error in the
closure or in (H8)(ii) as the code states them. What 15 certifies is what the code proves: B8's bootstrap in arc mode at
M = 3, K = 4, over the box of A(3)'s zero, for every n ≥ e¹⁵ (d₀ = 0, also d₀ ≤ 10⁹); (H8)(ii) for n ≥ e⁶⁵·⁴ against
δ_ref = 200. Status words: the closure and (H8)(ii) are *certified* as 15 says (trusted code as listed in 15.4); the
assumptions are *conditional*.

## Findings, by severity

1. **A4 (not named in 15.4): δ_ref = (1, 200, 10, 20) is B5(1)'s, not B5(3)'s.** `b8m3_h8.py:174` and `b8m_h8.py:52`.
   B5(3)'s (H8)(ii) is not written. At ln n = 65.4 the slack to 200 is 0.268 of 199.73 (T_Φ 181.395, R_Φ 18.34, η
   10⁻¹⁴⁷, `data/b8m3_h8.csv`), so "65.4" is a property of the borrowed number. T_Φ alone exceeds 181 at every n, so
   δ_ref must be above 181.4 at M = 3. Fix: 15.1 should say "against M = 1's δ_ref" and give 400 and 1000 as the
   likelier targets.
2. **A3 (d₀) is sound but the margin is only a formal one.** The gauge offset d = Σₖ₌₅ εᵏcₖ(0) (c_k(1) = 0 order by
   order) has |c₅(0)|₁ = 7.46×10⁵ at M = 3 (`c5.log`; ratios 31, 26, 23 per order, M = 1 has about 12). That is 82 times
   below 6.1×10⁷. The closure survives d₀ = 3×10⁸ and 10⁹ at ln n = 15 and 20, and 10¹⁰ at ln n = 20 only
   (`d0_probe.log`). With the light-cone gauge for k > 4 the true remainder uses 0.29 of h_c at ln n = 15
   (`direct --ctl=gauge`, exit 0). Still *numerical evidence* until Lemma LC(3) exists: c(1) = 1 lies inside the
   excluded disc.
3. **Text, 15.4 A2: the factor 10⁶ and the stated reason are not needed, and the Φ conversion is algebraic.** Φ = V +
   [(C − 1)Q] and Q = V + (1 + s)P (`fixed_point_M.py` docstring): no derivative of η enters, so nothing is lost at the
   boundary arg z = 0 of D (the sector D only has arg z ≥ 0). The weights divide: |η_j| ≤ ρ_S|z|ᵏ/w_j
   (`fixed_point.py:312`, `wnorm`), so ρ_S/w_min is the right ball. With |z| = n⁻⁰·⁴, k = 20 the term is ρ_S n⁻⁶·⁶/1.5;
   `b8m3_review_eta.py` gives F_max = 4×10¹⁵¹ at ln n = 65.4. Fix: replace "a factor 10⁶ ... was not redone" by "the
   conversion is a product by constants below 10³ and η ≤ 10⁻¹⁴⁶ at ln n = 65.4; any factor below 10¹⁵⁰ keeps the
   proof". The domain: arg z ≤ 2α = 1.87 < 3π/4 − 0.4 = 1.956 and |z| ≤ 0.0039; D contains the whole arc.
4. **Text, 15.3 and §14.2.** 15.3 writes Neta with −det(Ω + I); `b8_gain.py:234-235` has −det(2Ω + I) and the commutator
   term t4, which equal it because C·adj C = det C (checked by hand: t3 + t4 = −detΩ − det I − CΩ adj + 𝔅 adj). §14.2's
   remark "4·absf·d₀ is 2|F|₁d₀ only at M = 1" is outdated: `atoms_M` sets absf = |F|₁/2 (`b8_gain.py:264`), so 4·absf =
   |2F|₁ at every M, which is the right R_V(0) = [d·2F] bound.
5. **Pedantic, `b8m3_h8.py:121`.** `H8.CT["L0"] = arb(L)` takes the float 65.4 = 65.4 + 5.7×10⁻¹⁵, `Geo` takes the
   decimal string. The series weights are then smaller by a relative 10⁻¹³. The margin is 10⁻³. Use `arb(repr(L))`.

## What I checked, and how

**Where M enters** (step 2; each derived by me, then read in the code).
- ‖Ω‖₁ = max|μω| = 3|ω|: diagonal, induced l¹ norm. `b8_gain.py:264` (`absw`), used at `b8m_bounds.py:135, 349`. ✓
- |2F|₁ and the d₀ terms: ‖[fg]‖₁ ≤ ‖f‖₁‖g‖₁ for any projection (a projection only drops terms), so |[d·2F]|₁ ≤
  |d|₁|2F|₁ (`b8m_bounds.py:356-358`, finding 4). ✓
- C, 𝔅, Γ, adj, det on the 4 × 4 space: the code uses C_μν = c_{μ−ν}, c_{±6} = 0 (c lives on |ν| ≤ 4). Neta = det·η̃
  with η̃ = (n−1)Γ + C𝔅/x² − Ω − I + 𝔅C⁻¹ − CΩC⁻¹, which I derived from A^K = (n−1)C² + C𝔅 − x²Ω − x²B and
  C² − I + Γ = x²Γ. Equal to `atoms_M`'s t1 to t4. The l¹ operator norms of matrices of polynomials are taken as column
  sums of coefficient tables, with the elementwise maximum over columns (`b8m_atoms.py:desc_max`): an upper bound. ✓
- Λ = (D^K)⁻¹A^K = (n−1)/(x²−1)·(I + H′), the same scalar on every harmonic, because D^K = (x²−1)(I−Γ) and
  A^K = (n−1)(I−Γ) + η. Lemma K.1, K.2 use only that. I checked it numerically (`kernel`): at the far end of the ray the
  certified bound hp is only 1.01 × the true ‖H′‖₁ at ln n = 20 (1.10 at 15), so the kernel input has no spare margin
  but is not violated. `--ctl=h1000` exits 1.
- s_*, N_F, K_F, γ_F, the cells: functions of ‖η‖, ‖Γ‖, ρ_max, n₀ only. ✓ Lemma R: `ident` at M = 3 for K = 3 and 4. ✓
- Nothing else is M = 1 in `b8m_bounds.py` or `b8_alg.py`: the numbers 2, 4 and ½ in `improve` are geometric or from
  x D′ = 2x² − 2C·xC′.

**Every n** (step 3). Proof, with the guard that enforces each step:
1. n enters a bound only as c·Xᵃθᵇnᵉ with e ≤ 0. `b8_alg.term_sup` returns None (→ ValueError) for e > 0 in every region
   and, in the far region, unless a ≤ 0 or a + 2e ≤ 0. So no positive power of n survives to a supremum.
2. Near regions N0, N1, R have X, θ boxes independent of n: Xᵃ ≤ X_hi (a > 0) and nᵉ ≤ n₀ᵉ.
3. Far region F: Xᵃnᵉ = X^{a+2e}ρ^{−e} ≤ X_lo^{a+2e}ρ_max(n)^{−e}, with ρ_max(n) = (1 + n^γ)²/n, derivative
   (1+n^γ)((2γ−1)n^γ−1)/n² < 0 for γ < ½. The domain F = {x_F ≤ |x| ≤ n^γ} grows, but only ρ ≤ ρ_max(n) ≤ ρ_max(n₀) is
   used.
4. Constants taken at n₀: n₀/(n₀−1), (n₀−1)⁻¹ + φ_δ, N_F = (1−1/n₀)/(ρ_max q_F) (valid since r² ≤ nρ_max), s_* (the
   bound of ‖H′‖ falls with n), K_F, γ_F, the cell sums of Lemma K (500 cells per segment; n₀^{−j} with j ≥ 0: minima 0,
   1, 1 for Neta, det−1, Γ, `b8m3_cert.py:205`). Each is monotone in the right direction. Lower bounds (1 − sup) are
   non-decreasing in n.
5. P_n(h) is a sum and product of non-negative, non-increasing terms, except P_V = |ω|(1/10+φ_δ)h_S (n-free). So
   P_n(h) ≤ P_{n₀}(h) < h; Lemma B8.b then runs at each n with this h.
Sampled, not proved: nothing in the proof. The checks at larger n (`monotone`, ln n up to 1015) confirm it. My own
direct test at ln n = 30, 50, 70 (53 points) gives the same four ratios, 0.129, 0.244, 0.253, 0.154, to 3 digits at 50
and 70.

**Direct test** (step 4). The remainder R = Z − Zᴷ of the centre-regular solution with c(0) = cᴷ(0): the series of the
original projected model to e⁹ (`b8m3_ref.py`'s Model, exact rationals, gauge c_k(0) = 0 for k > 4; not `b8m_formal`),
then mpmath at 50 digits, 13-digit centre inside the box. R̂_β = R_β − qR_S with q from Lemma R. Results are in
`data/b8m3_review_direct.csv`. Largest ratio |R|/bound, always at |x| = n^0.3, arg x = α:

| ln n | V | S | β̂ | c |
|---|---|---|---|---|
| 15 | 0.0072 | 0.0131 | 0.113 | 0.072 |
| 20 | 0.083 | 0.152 | 0.247 | 0.150 |
| 30, 50, 70 | 0.129 | 0.244 | 0.253 | 0.154 |

Series to e⁶ and e⁹ agree to 4 digits. Independent of the series, `ode` integrates the original (p, m, b, c) equations
(Radau, rtol 1e-9, start from Zᴷ at |x| = 0.01) at ln n = 15: at |x| = 90, arg 0.935, 0.6 and 0: ratios V 0.0072, S
0.0131, β̂ 0.113, c 0.072, equal to the series' and |ODE − series| = 1.2×10⁻¹⁰ against R_V = 1.4×10⁻⁷. Float64 cannot
resolve R for |x| < 30 (R below 10⁻¹¹), so only the far points count there. `--ctl=series` (S's e¹ coefficient × 1.01)
gives ratios 10¹⁵ and 10¹¹.

**The box** (step 5). `fixed_point_M.fh_from` has F_{±1} = ∓iA/2, F_{±3} = ∓iB/2 + C/2; times iᵐ this is A/2, A/2,
(−B−iC)/2, (−B+iC)/2, which is `b8m3_cert.box_params` (checked by `check` (2) to 10⁻⁶⁰). ω = ω∞·(ω/ω∞) with ω∞ =
2π/1.64389375 in both. The centre in `b8_gain.CENTRES[3]` equals `data/A_M_box_M3_1e-10.json` `p` to 17 digits; the four
`ZERO` intervals equal A_M.md 6.2's enclosure; `check` (1) shows them inside the radii. Signs and the factor 2: my
series from the original equations and `series_arb.py` (the chain of lemma S) have the same top-degree coefficients of P
and C, j ≤ 3, all harmonics, to 4×10⁻⁴⁵ (`tphi`): so the B8 model at the box centre is the inner model of A(3). The zero
itself is conditional on the start-value lemma and Braaksma's theorem (A_M.md 6.2).

**A1 to A3** (step 6). A1 holds as Lemma F; `ref` has no structural zero imposed and agrees to 10⁻⁶⁰ at a complex point.
A2: lemma S(3) is certified over x̂ ± 10⁻⁶, which contains the box (hull 10⁻¹⁰); finding 3. A3: finding 2. Unnamed: A4
(finding 1), and the arc-mode scope (B5 needs the domain to R′ₙ, closure at ln n ≥ 180, 15.6).

**T_Φ** (step 7). Φ = C⁻¹(xY′ − [xc′P]) as a series from my own solve of the original model: the ε¹z¹ = e²x²
coefficients have moduli 181.3951 (μ = ±3), 165.8787 (±1); no term of lower weight survives. Mutations `A1001` (182.03),
`xc` (210.08): exit 1.

**Controls of mine** (step 8; each exits 1): `direct --ctl=series|weight|hdiv`; `ode --ctl=slow`;
`tphi --mutate=A1001|xc` (T_Φ 182.03, 210.08); `eta --factor=1e200`; `kernel --ctl=h1000`; `ident --mutate=rho2old|q`.

## What I could not check

- The A(3) certificate itself (A_M.md 6.2): it assumes the start-value lemma and Braaksma's theorem; not rerun.
- Lemmas K, B8.a, B8.b by hand beyond reading them against the code; the cell sums of Lemma K and `P(h)` are not
  reimplemented. My tests bound the true remainder (ratio ≤ 0.25) and the kernel input, not each inequality of P.
- Lemma S(3)'s run (ρ_S = 2.628×10³⁵, w_min = 1.5, k = 20): read only through its JSON.
- (H8)(ii) in B5(3)'s wording, B5(2) and Lemma J(3): not written.
