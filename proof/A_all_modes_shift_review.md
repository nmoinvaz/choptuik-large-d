# A_all_modes_shift_review: an independent review of the shift by two and of the tensor rule at D = ∞ (#1330, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/inner_conv/mode_shift_review.py`, written without `mode_shift_check.py` or `mode_tensor.py`. It shares with them
only the Einstein-scalar equations and the layout of the background's series (read from `conv.py`'s `.npz`).

**Verdict.**

| claim | stands? |
|---|---|
| 1. proposition (δφ = D²u + aκ, δc/c = Da + σκf is a linearized solution, rate λ + 2) | **Yes** for the identity (exact modular arithmetic on random data by a second route, not symbolic). The rate statement needs test rate ≢ −1 (mod iω) (F5) |
| 2. converse (every spherical mode of rate ≢ 1, 2 arises) | **Formal series: yes.** For modes, i.e. convergent series: **not proved**; "proved" overreaches. A sketch closes Re λ > 0 (F2) |
| 3. tensor rate λ − 2 − l | **Yes at D = ∞ for tensor-type waves at fixed l.** Not for l of order D, and not "every gravitational wave" |

Findings, ranked. W = wrong statement, G = gap in the argument, T = wording.

| # | rank | finding |
|---|---|---|
| F1 | G | The converse has no spectral content for formal series: every λ has a formal solution (u₀(t) is free). The spectrum is decided by convergence in \|u\| < ρ, which §4 of the note leaves "not examined" |
| F2 | G | Convergence of the converse closes for Re λ > 0 by analytic Fredholm (§3). The forward direction (u to δφ) loses a derivative and is not closed |
| F3 | G | The tensor note's "each λ_t is a spherical rate minus 2" uses the forward direction (F2) and ignores multiplicity (F4) |
| F4 | G | The map (u, C) ↦ (δφ, g) has a kernel: the constant and the two translations (test rates 0, −1). Multiplicities agree only off the rates 1, 2 |
| F5 | G | The gauge integral a₀ = −σ∫κf dt has a pole at test rate −1: δφ gets a ln(−t) unless the zero harmonic of κf vanishes |
| F6 | W | "The two coordinates of the curve give the shift of t" is wrong as written: they map to zero up to the shift, which comes from the free constant of a |
| F7 | T | "This is proved below" (verdict); "every spherical mode arises" is about formal series |
| F8 | T | §3 "every gravitational wave decays": only tensor-type waves (l ≥ 2) were treated; vector (l ≥ 1) and scalar-type (l ≥ 2) perturbations are not |
| F9 | T | Footnote [^KI] of the tensor note says Kodama–Ishibashi's equation holds with matter and no tensor source. Eq. (5.3) of hep-th/0305147 is stated in vacuum. The scalar-field case rests on the brute-force Ricci check, extended here |

Replacement for the verdict's second sentence: *Every solution of the linearized spherical equations that is a formal
power series in s with coefficients (−t)^(−λ) times a log-periodic function (powers of ln(−t) allowed), with g = 0 at s
= 0 and λ ≢ 1, 2 (mod iω), is (Df + κa, Da + σκf) of a test field of rate λ − 2, and conversely for test rates ≢ −1, 0.
For convergent series this is shown for Re λ > 0 by a sketch and by the numbers of section 4.*

## 1. The equations (step 2)

`mode_shift_review.py limit` (exit 0; `--mutate=sigma`, `--mutate=w` exit 1). The metric is −c²dt² + (1 + w/n)dr² +
r²dΩ_n, r² = 2ns, with R_μν = k₀∂_μφ∂_νφ, φ = νP, n = D − 2 symbolic, e = 1/n, from the warped-product Ricci tensor.

- e⁰: w = 2sc_s/c (angular), c c_s = k₀ν²P_t², P_s = D²P (wave). So **c_s = σκ²c with σ = k₀ν²**, κ = DP; the wave
  equation has no σ. ts and ss follow from the other three at e⁰ (checked). No rescaling of φ with n is needed at fixed
  s and t. σ = ½ in `A_all.md` (c = exp(¼∫Y²), checked on the state to 1.1×10⁻¹⁴), σ = 1 in `NEW_MATH.md`. The finite-D
  system of `A_all.md` §1 was not re-derived.
- e¹, dropped: wave: e[2sP_ss + P_s − P_t w_t/(2c²)]; angular: e[sw_s + 2swc_s/c − w² − w]; tt, ts, ss: terms in w_tt,
  w_t², c_ss, ww_s (printed in the log). The only second s-derivative in the wave equation is 2sP_ss/n.
- A rate λ of order 1 does not change the count: each ∂_t gives λ/(−t), and 2sP_ss/P_s is j/n for the power u^j. The
  limit is **not uniform in j**: a singular perturbation at the light cone (u = O(1/n), so s = O(t²/n), which is s = 0
  at D = ∞). The spectra at finite D need not converge to the D = ∞ ones by this argument alone.
- Linearize first or limit first gives the same three linear equations term by term (checked): 1/n and ε are independent
  formal parameters. It says nothing about spectra, for the reason above.

## 2. The proposition and its gauge (step 3)

`mode_shift_review.py prop` (exit 0; `--mutate=sign|sigma|coef|gauge|shift` each exit 1). Own route: truncated series Σ
a_ij tⁱsʲ with random integer data, exact modulo 2⁶¹ − 1, the background from Φ_s = D²Φ and c_s = σκ²c (c = 1 at s = 0),
no jets along the curve. At orders tⁱ, i ≤ 8, and up to s³:

- the pair solves ∂_sδφ = Dδκ − gDκ and ∂_sg = 2σκδκ, δκ = Dδφ − gκ;
- the same holds for f, a continued by their own two equations from any start (f₀, a₀), f not a derivative and g(0) ≠ 0
  allowed: step 2 of the converse, taken literally;
- g(t, 0) = 0 when a₀′ = −σκ₀f₀. The free constant C of a₀ adds C(κc, Dc) = C(∂_tφ, ∂_tc/c), exactly the shift of t.

`selfsim` (exit 0; `--mutate=shift` exit 1), an exact self-similar background κ = 3/t + …: δφ and g have weight λ + 2,
and at test rate −1 the product κf has a t⁻¹ term, so a₀ has a logarithm (F5). On the echoing solution the zero harmonic
of κf for the eigenvector at −1 is 2×10⁻⁶ against a sum of terms of 4.3, so there it vanishes (`modes`).

## 3. The converse (step 4)

1. *Solve Df + κa = δφ, Da + σκf = g at s = 0.* Scaled: (λ − 1 + L)F = c(Δ − YA), (λ − 1 + L)A = c(G − σYF), L = ∂_τ +
   2u∂_u. At each fixed s the homogeneous solutions are a constant vector v(s) in the moving frame of that slice. They
   are periodic, so the Floquet multiplier is 1 (twice, no Jordan block) and the solution is unique for λ ≢ 1. A power
   of ln(−t) in the data gives the same power in the solution, so generalized eigenvectors are kept.
2. *Continue by the two equations.* An identity of formal series (§2). It needs no inversion at powers s^j, j ≥ 1.
3. *u = ∫f dt, continued by u_s = D²u.* Du = f follows from [∂_s, D] = −σκ²D. The integral exists and is unique unless
   the zero harmonic resonates, λ ≡ 2; there existence fails if that harmonic is not 0.

**F1.** Nothing in 1 to 3 uses convergence. The modes (the λ whose series converge in \|u\| < ρ) are not selected by it.

**F2, a sketch for Re λ > 0.** On the Banach algebra 𝒜 of `A_all.md` §2, (λ − 1 + L)⁻¹ has entries 1/(λ − 1 + 2j + iμω)
→ 0, so K = (λ − 1 + L)⁻¹cΛ(Y) is compact and I + K is Fredholm of index 0. A kernel element is a v(s)-frame, which lies
in 𝒜 only if λ − 1 + 2j + iμω = 0 for some j ≥ 0. Otherwise (δφ, g) ∈ 𝒜 gives (F, A) ∈ 𝒜 with the same ρ. Step 3 is a
diagonal inverse with entries 1/(λ − 2 + 2j + iμω). In this class the exceptions are λ ≡ 1 − 2j and 2 − 2j (mod iω), j ≥
0: **1, 2 for Re λ > 0**, and also −1, 0, −2, … left of it. The forward direction f = Du multiplies (j, μ) by λ + 2j +
iμω, unbounded in μ. For eigenfunctions f = Q of the test pair is in 𝒜, but δφ = u_s + κa needs ∂_uχ, a polynomial
factor in j and so a slightly smaller ρ. Not closed.

**F4.** In the kernel of (u, C) ↦ (δφ, g): f = 0 and a = Cc, the shift of t (rate 1). Otherwise (δφ, g) = 0 forces (f,
a) = (⟨v, N⟩, ⟨v, T⟩): u is a coordinate of the curve (test rate −1, two of them) or a constant (rate 0). The test
spectrum has 0 twice mod iω (φ in the odd class, the constant in the even class) and −1 twice, the spherical one 2 and 1
once. Off {1, 2} the map is injective and commutes with the dilation, so Jordan structures and multiplicities agree.

**F6.** The test eigenvector at −1 has image (C = 0) 0.78Y₀ + rest, |rest|/|image| = 9×10⁻⁷ (`modes`): the time shift
only.

## 4. Numbers (step 7), `modes`

Own Taylor × Fourier build (power j ≤ 46, odd harmonics, pair (U, Q): (λ + L)U = cQ, (λ + 1 + L)Q = 2cU_u, derived here
from u_s = D²u). Centers regenerated with `conv.py zero` (the stored states are not on the sprite): solution 2 at M =
21, J = 46, ρ = 0.0361; solution 1 at M = 17, J = 46, ρ = 0.05; solution 3 at M = 15, J = 64, ρ = 0.03 (coarse: power
tail 1×10⁻⁴, so wider limits). The pair of equations holds on each state to 1×10⁻¹⁴ (solution 3: 5×10⁻¹³).

| solution | spherical rate (`data/modes_by_solution.csv`) | distance of a test-field eigenvalue + 2 | limit |
|---|---|---|---|
| 2 | 2.2069764859 ∓ 1.1873818809i | 7.7×10⁻¹⁰ and 1.2×10⁻⁸ | 10⁻⁶ |
| 2 | 2, 1, 0 | 1.2×10⁻⁸, 3.7×10⁻⁷, 3.4×10⁻⁶ | 10⁻⁶, 10⁻⁴, 10⁻⁴ |
| 1 | 2, 1, 0 | 2.6×10⁻¹², 9.9×10⁻¹¹, 1.0×10⁻⁹ | 10⁻⁶, 10⁻⁴, 10⁻⁴ |
| 1 | −1.2700579911 ± 3.4158089775i, −1.3816654473 + 3.8221359050i | 7.7×10⁻⁶, 1.1×10⁻⁵, 9.0×10⁻⁶ | 10⁻⁴ |
| 3 | 2.7578042304 ± 2.2803649529i, 2.1670132976 ± 1.1495269235i, 2 | 1.4×10⁻⁵, 1.3×10⁻⁵; 1.1×10⁻⁵, 1.9×10⁻⁵; 6.1×10⁻⁶ | 10⁻⁴ |
| 3 | 1, 0 | 5.2×10⁻⁴, 4.3×10⁻³ | 10⁻² |

Each distance is to the nearest eigenvalue of the truncated matrix, not an error bar. Solution 2: the test field has the
eigenvalues 0.2069765 ± 1.1873819i, 0, −1.000002, −2.00001 with \|Im\| < 2.2 and no others right of −0.5; the shift
holds on the left too (solution 1's complex pairs). `--mutate=shift` (1 instead of 2) and `--mutate=res` exit 1. The odd
and even harmonic classes give the same set mod iω; the even class carries the extra copies of 0 and −1 of F4.

## 5. Exceptional rates 1, 2 and hidden modes (step 5)

The one physical growing mode of solution 1 is at the exceptional rate 2 (the shift of s, γ = ½), so the converse says
nothing about it. A second mode at 2, 1 or 0 (mod iω) is excluded for solutions 1 and 2 by the certified counts of modes
right of −0.1 (3 and 5, [A_all_modes.md](A_all_modes.md), [A_all_modes_cut.md](A_all_modes_cut.md), within the
convergent-series class), which count multiplicity. For solutions 3 to 5 only eigenvalue lists exist (*numerical
evidence*, `data/modes_by_solution.csv` at top precision): 7, 9, 11 modes right of −0.1, one entry at each of 0, 1, 2,
the real ones within 5.3×10⁻⁹ of 0, 1, 2 in the double-double rows (solution 2's top row is float64: 9.3×10⁻⁸). A double
eigenvalue or Jordan block would show as two entries at one value or a split pair; there is one entry.

## 6. The tensor rule (step 6)

`mode_shift_review.py tensor` (exit 0; `--mutate=angular|l` exit 1). First order in ε of Ric(g + εh), h_ij = r²ψT_ij,
with α(t, r), a(t, r), ψ free:

- δR_ij = r²T_ij(−W/2 + ψR^θ_θ), W = (αar^n)⁻¹[∂_r(αr^nψ_r/a) − ∂_t(ar^nψ_t/α)] − (k² + 2K)ψ/r², and the other
  components of δR vanish. Checked on tori (K = 0, T = (dx₁dx₂ + dx₂dx₁)cos kx₃) for n = 3, 4, 5, which fixes the
  n-dependence of the first-derivative term, and on S³ (K = 1, l = 2, T = σ₁² − σ₂², L = l(l + n − 1) = 8). With R^θ_θ =
  0 on the background (R_ij = 0 on the sphere, since ∂_iφ = 0) the equation is W = 0, source-free. This is the
  scalar-field case [^KI] does not state.
- Limit: with r² = 2ns the potential L/r² = l(1 + (l − 1)/n)/(2s) is O(1), **not** O(1/n). With ψ = r^lχ the limit is
  exactly χ_s = D²χ, the l = 0 test field, for every fixed l (checked). The rate of ψ (power of (−t) at fixed x =
  r/(−t)) is that of χ minus l, since r^l = x^l(−t)^l. With the shift: λ_tensor = λ_spherical − 2 − l.
- For l = l̃n the limit is (1 + 2l̃)χ_s = D²χ + l̃²σκ²χ: another operator on the same background. Neither the shift by
  −l nor the identification with the test field holds.
- Not covered: vector-type (l ≥ 1) and scalar-type (l ≥ 2, coupled to δφ) perturbations, and l = 1. Section 3 of the
  shift note should say "tensor-type".

## 7. Prior work (step 9)

No source I read states "the derivative along the curve of a heat solution solves the linearized flow". Closest read:
Colding and Minicozzi, *Generic mean curvature flow I*, arXiv:0908.3788, **Theorem 5.2** (proved as Lemma 5.5): for the
operator L of a self-shrinker, LH = H and L⟨v, n⟩ = ½⟨v, n⟩ for a constant vector v, so H and the normal part of a
translation are eigenfunctions of the linearized operator. Baldauf and Sun, arXiv:1808.03936, proof of **Theorem 5.5**:
"L̃k_θ = 0" and, for u = ∂k/∂E along the family of solutions of the curvature ODE (5.8), "L̃u = 0". Both read through a
page summarizer (ar5iv); the second half of Colding–Minicozzi was not read. Mantegazza's book: publisher page only. No
claim that anything here is new.

## 8. Commands (from `solver/inner_conv`; exit codes in the report) and forecast

    mode_shift_review.py limit | prop | selfsim | tensor | modes STATE.npz [--solution=1|2|3 --M= --tol=]     exit 0
    --mutate=sigma|w (limit), sign|sigma|coef|gauge|shift (prop), shift (selfsim, modes), angular|l (tensor), res (modes)    exit 1
    conv.py zero second 46 0.0361 5,7,9,11,13,15,17,19,21 --out=STATE.npz        (solution 1: first 46 0.05 3,7,13,17)

[^KI]: H. Kodama and A. Ishibashi, Prog. Theor. Phys. 110 (2003) 701, hep-th/0305147, Eq. (5.3): □H_T + (n/r)Dr·DH_T −
(k_T² + 2K)H_T/r² = 0, stated in vacuum (read through ar5iv).
