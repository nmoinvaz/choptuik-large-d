# Theorem T′: the M-harmonic zeros from M = 135 on (#361, problem P6)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).
Reviewed in [A_all_truncation2_review.md](A_all_truncation2_review.md): the theorem stands from 135 on, and the review's
corrections are in the text. It changes four lemmas of [A_all_truncation.md](A_all_truncation.md) (the note T below) and
cites it for all else: the system F_M (section 2), the norms and (ψ1) to (ψ3) (section 3), Lemmas 0, C and the proof of
convergence (7.3), the log's constants (sections 5 and 8). Theorem T and its section are not changed.

## Verdict

For every odd M ≥ M₀′ = 135 the system F_M with M harmonics at D = ∞ has exactly one zero within 1.08×10⁻¹⁴ of the
certificate's center (4.02×10⁻¹⁵ for M ≥ 137). It is real, and it lies within 1.30×10⁻¹⁴ of the full solution (6.2×10⁻¹⁵
for M ≥ 137). Theorem T had M₀ = 261. With the runs of section 9.2 of T (every odd M from 1 to 39), theorem T′ leaves
the odd M from 41 to 133 (41, 43, 47 to 59, 63 to 99, 103 to 133) without a certificate here.

| claim | status | trusted |
|---|---|---|
| Lemmas E′, V′, R′, N′, Ω′, D′ (sections 2 to 4) | *proved* by hand; *checked numerically* by `trunc_check2.py` (exit 0; five planted violations exit 1) | |
| the integral norms of the center (section 5) | *certified*: python-flint balls, the whole error of the fixed-point field counted | `trunc_norms2.py`, `nk_fixed.py`, python-flint |
| Theorem T′ (section 6) | *certified*: the lemmas, the log of the D = ∞ certificate, `data/trunc_norms2.json` | `trunc_bound2.py` (float64 search, then the verdict again in balls), the code of T |
| the zero lies in the ball of T′ at M = 199, 259 | *numerical evidence* (a necessary condition; section 8) | `trunc_cut_table.py` rows |

**Forecast scored.** `forecast.md` gave M₀′ = 137 (121 to 165), binding term the shift cost of Lemma N. The program
gives 135: 137 from the review's recipe, 2 less because the third class of columns is empty at m₀ = 101 (section 6).
The binding term is Lemma N′, as forecast; at m₀ = 101 it binds the first two rows at once.

## 1. What changes

Lemma E bounds the solution of v′ = ½vE by e^(ρ‖E‖/2), using ∫₀^ρ ε̂ ≤ ρ ε̂(ρ) for the series ε̂ of the norms of E. The
integral itself is ρ⟨E⟩ with

```math
\langle f\rangle_a := \sum_k \|f_k\|_a/(k+1),\qquad \hat C := \exp\big(\tfrac{\rho}{2}\langle E\rangle_\sigma\big)
```

(f_k the scaled power k, as in section 3 of T). The facts used: (I1) ⟨f⟩ ≤ ‖f‖. (I2) ⟨fg⟩_a ≤ ⟨f⟩_a‖g‖_b, since 1/(l +
m + 1) ≤ 1/(l + 1) for the powers l of f and m of g. (I3) ⟨·⟩ is subadditive. Changed: Lemma E (→ E′), V, R, N, Ω, and
D through D₀, D_σ, Ω_σ. Lemma C and the rest are those of T. Π is the cut at |μ| ≤ M + 1: it keeps or zeroes each
coefficient, so it does not raise any weighted modulus of a coefficient, for the weights σ and ψ alike. That is the one
property of Π used (in the recursion of E′ and in (ψ3)); no commutation with anything else is used.

## 2. Lemma E′

Let (a, b) be (σ, σ) or (ψ, σ), Q be Π or the identity, ε̂(t) = Σ‖E_k‖_σ t^k/ρ^k (so ε̂(ρ) = ‖E‖_σ), C(t) =
exp(½∫₀^t ε̂) and Ĉ = C(ρ) = e^(ρ⟨E⟩_σ/2). Let v = ½∫Q(vE + s) with v(0) = 0, and suppose the series φ̂(t) of the
a-norms of s is at most C(t)g(t) at every t in [0, ρ], g a series with nonnegative coefficients. Then

```math
\|v\|_a \le \tfrac12\hat C\int_0^\rho g(t)\,dt,\qquad\text{and}\qquad \hat c(t) \le C(t),\ \ \|c\|_b \le \hat C
```

for c = 1 + ½∫Q(cE), ĉ(t) the series of its b-norms. In particular g ≤ G (a constant) gives ‖v‖_a ≤ (ρ/2)ĈG.

*Proof.* With v̂ the series of the a-norms of v, m v̂_m ≤ ½Σ_(l<m) v̂_l ε̂_(m−1−l) + ½φ̂_(m−1) (Π does not raise a
modulus; the product of a field with E obeys ‖fE‖_a ≤ ‖f‖_a‖E‖_b by (ψ1)). By induction v̂ ≤ w coefficientwise, w′ =
½wε̂ + ½φ̂, w(0) = 0, whose solution is w(t) = ½∫₀^t exp(½∫_s^t ε̂)φ̂(s)ds. At t = ρ, exp(½∫_s^ρ ε̂) = Ĉ/C(s) as ε̂ has
nonnegative coefficients, and φ̂ ≤ Cg, so w(ρ) ≤ ½Ĉ∫₀^ρ g. For c take φ̂ = 0, v̂(0) = 1: ĉ ≤ exp(½∫₀^t ε̂) = C(t). ∎

T's Lemma E is the case g ≤ G with ∫₀^ρ ε̂ ≤ ρε̂(ρ), which loses a factor of about 2 in the exponent at the center
(⟨E⟩₀ = 28.75 against ‖E‖₀ = 55.6).

## 3. Lemmas V′, R′, N′, Ω′

**Lemma V′.** Let σ > 0, Y ∈ 𝒜₁ with ‖Y‖_σ ≤ y and ⟨½Y²⟩_σ ≤ ε₁, and Ĉ = e^(ρε₁/2). Then ‖c‖_σ, ‖c_M‖_σ ≤ Ĉ, ‖W‖,
‖W_M‖ ≤ Ĉy, ‖Z‖, ‖Z_M‖ ≤ Ĉy/ρ, and with a_c = ρĈε₁, a_W = a_cy + Ĉy

```math
\|c - c_M\|_\psi \le a_c,\qquad \|W - W_M\|_\psi \le a_W,\qquad \|\Phi - \Phi_M\|_\psi \le \Theta' := 2\hat C^2 y\,(\varepsilon_1 + 1/\rho).
```

*Proof.* The power series of the norms of E = ½Y² has ∫₀^ρ ε̂ = ρ⟨E⟩_σ ≤ ρε₁, and E_M = ½ΠY² is below it
coefficientwise. Lemma E′ with φ = 0 gives the bounds on c, c_M, and then those on W, Z (algebra property, ‖B f‖ ≤
‖f‖/ρ). As in T, c − c_M = ½∫[(c − c_M)E + c_M d_E + (1 − Π)(c_M E_M)], d_E = ½(1 − Π)Y². By (ψ1) and (ψ3) the ψ-series
of the two sources are below ĉ_M(t)Ê(t) each (Ê the series of ‖E_k‖_σ), hence below C(t)·2Ê(t). Lemma E′ with (ψ, σ) and
g = 2Ê: a_c ≤ ½Ĉ·2∫₀^ρ Ê = Ĉρ⟨E⟩_σ ≤ Ĉρε₁. One factor Ĉ, where T has γ·γ. The rest is T's chain: W − W_M = (c − c_M)Y +
(1 − Π)(c_M Y), Z − Z_M = B(W − W_M), Φ − Φ_M = (c − c_M)Z + c_M(Z − Z_M) + (1 − Π)(c_M Z_M), so ‖Φ − Φ_M‖_ψ ≤ a_cĈy/ρ +
Ĉa_W/ρ + Ĉ²y/ρ = 2Ĉ²εy + 2Ĉ²y/ρ (ε := ε₁). ∎

Consequences as in T: ‖Φ − Φ_M‖₀ ≤ e^(−σ(M+1))Θ′, ‖Π_L(Φ − Φ_M)‖₀ ≤ e^(−σ(2M+2−L))Θ′ (ψ2). **Lemma R′:** |X′(F_M −
F)(x₀)| ≤ V_M := [e^(−σ(M+1)) + XA·e^(−σ(2M+2−M_b))]Θ′(y_σ, e₁σ), as Lemma R. **Lemma Ω′:** the same with Θ′/ω_low: the
derivative in ω has ψ-norm Θ′/(2ω) + (a_cĈy + Ĉa_W + Ĉ²y)/(2ρω) = Θ′/ω, and the rest is T's Lemma Ω.

**Lemma N′.** For |μ| ≤ m < M + 1, e a unit column at harmonic μ and τ > 0,

```math
|X'(K_M - K)e| \le \Delta_M(m) := \big[e^{-\sigma(M+1-m)} + XA\,e^{-\sigma(2M+2-M_b-m)}\big]\,\Theta'\big(y_\sigma+\tau,\ e_{1\sigma} + y_{1\sigma}\tau + \tau^2/2\big)/\tau .
```

*Proof.* As in T (Cauchy on |t| = τe^(−σ|μ|) for t ↦ (Φ − Φ_M)(Ȳ + te), holomorphic into the ψ-normed space). At such a
point ‖Y_t‖_σ ≤ y_σ + τ, and by (I2), (I3) ⟨½Y_t²⟩_σ ≤ ⟨Ē⟩_σ + ⟨Ȳ⟩_σ‖te‖_σ + ½⟨te⟩‖te‖ ≤ e₁σ + y₁στ + τ²/2, since
‖te‖_σ ≤ τ. Lemma V′ at this point gives the bound on the circle, and Cauchy's estimate divides it by the radius. ∎

`trunc_check2.py` tests the claims on random instances (`phi` of `trunc_check.py`, M = 3, 5, 7, ρ = 0.05 and 0.4):
‖c_M‖_σ/Ĉ ≤ 0.998, the sharp scalar case of E′ (E = au⁴⁰) 0.969, a_c 0.21, Θ′ 0.021, N′ 0.021, Ω′ 0.002; at the real
center ‖Φ − Φ_M‖₀ against the least bound over σ is 1.6×10⁻¹¹ against 3.6×10⁻⁶ at M = 61 and 1.4×10⁻²⁴ against 1.4×10⁻¹⁶
at M = 121 (T: 0.55 and 8×10⁻⁹). Exit 0 in 5 s and 66 s. Planted: `--mutate=halfint` (ε₁ halved, the sharp case gives
1.19), `intk` (1/(k + 2)), `nosource`, `nopropD`, `colshift` exit 1 (`--center=… --mutate=tiny` too). The shift of N′ is
not caught by it (the column bound is 50 times above the actual column there); `trunc_bound2.py --mutate=noshift` is
caught by the ball verdict (section 6).

## 4. Lemma D′

Lemma D of T holds with three changes. With e₁₀ = ⟨Ē⟩₀, Ĉ₀ = e^(ρe₁₀/2) = 1.778, Ĉ_σ = e^(ρe₁σ/2):

```math
D_0 = \tfrac\rho2\,\hat C_0\,\|\bar Y\|_0,\qquad D_\sigma = \tfrac\rho2\,\hat C_\sigma\, y_\sigma,\qquad \Omega_\sigma = \hat C_\sigma^2/\rho + 2\hat C_\sigma D_\sigma y_\sigma/\rho,
```

and n_c, n_Z are those of T with a_c, a_W of Lemma V′ at (y_σ, e₁σ) (they enter damped by e^(−σ_d(M+1))). The formula of
the lemma is T's, with this D₀ (which no longer carries the factor n_c).

*Proof.* δc = ½∫Π(δcE_M + c_M δE) with ‖δE‖₀ ≤ ‖Ȳ‖₀ (columns counted from μ). The series of norms of the source is below
ĉ_M(t)·‖Ȳ‖₀ ≤ C₀(t)‖Ȳ‖₀ (δÊ(t) ≤ δÊ(ρ) for t ≤ ρ; ĉ_M ≤ C₀ by E′, because E_M is below E). Lemma E′ with g = ‖Ȳ‖₀: ‖δc‖₀
≤ (ρ/2)Ĉ₀‖Ȳ‖₀. T had (ρ/2)e^(ρ‖E‖₀/2)·n_c‖Ȳ‖₀ = 1.21, here D₀ = 0.459. The same with σ: ‖δc‖_σ ≤ D_σ for ‖δE‖_σ ≤ y_σ,
‖c_M‖_σ ≤ Ĉ_σ, ‖Z_M‖_σ ≤ Ĉ_σy_σ/ρ, so the three tails add up to e^(−σ_d s)Ω_σ. Nothing else of T's proof changes: the
chains, the gain g(a) and the landing terms do not use the exponential. ∎

`trunc_check2.py` compares ‖δc‖₀ with (ρ/2)Ĉ₀‖Y‖₀ and ‖δc‖_σ with D_σ on the same instances by central differences:
largest ratios 0.69 and 0.62; `--mutate=nopropD` (Ĉ₀ = 1) gives 3×10³ and exits 1. At the real center (`--center`) ‖δc‖₀
= 0.178 at three columns, against D₀ = 0.459 (ratio 0.39). At ρ = 0.4, where Ĉ₀ is large, the propagator is needed
there.

## 5. The enclosures

`trunc_norms2.py` (`data/trunc_norms2.json`, 10 s) writes for σ = 0 and 24 weights up to 0.6, from the center's
fixed-point fields Ȳ (powers ≤ 130, harmonics ≤ 71) and E = ½Ȳ² (powers ≤ 260, harmonics ≤ 142, no cut): upper bounds,
in python-flint balls at 128 bits, of y_σ, e_σ and of y₁σ = ⟨Ȳ⟩_σ, e₁σ = ⟨Ē⟩_σ. The error `e` of each field (3×10⁻³⁵ for
Y, 9×10⁻³⁴ for E: the rounding of the fixed point and of the products) counts at the largest weight, and at most once in
a mean (k + 1 ≥ 1). Nothing is beyond the box: Ȳ is a polynomial, and Ȳ² has its 261 powers. `trunc_norms.py` and its
output are unchanged. Self check (exit 1 on a miss): y, y₁ and, up to σ = 0.1, e, e₁ against a float64 sum over the
saved coefficients; y, e against `data/trunc_norms.json` to 1e-9 (above σ = 0.45 the old sums add a rounding term); e₁
between e/261 and e. `--mutate=unweighted|k0|noerr` exit 1.

| σ | y_σ | y₁σ | e_σ | e₁σ | Ĉ_σ at the center |
|---|---|---|---|---|---|
| 0 | 12.895 | 8.455 | 55.61 | 28.75 | 1.778 |
| 0.3 | 24.385 | 13.331 | 151.40 | 55.29 | 3.02 |
| 0.425 | 42.953 | 17.610 | 440.99 | 94.69 | 6.66 |

## 6. Theorem T′

**Theorem T′** (*certified*). Let M ≥ M₀′ = 135 be odd. Then F_M has exactly one zero x_M with |x_M − x₀| ≤ r_M, real,
with r₁₃₅ = 1.078×10⁻¹⁴ and r_M = 4.012×10⁻¹⁵ for M ≥ 137, and |x_M − x| ≤ r_M + 2.15×10⁻¹⁵ for the zero x of F of
A_all.md section 6 (norm ‖·‖₀ + |ω|). So |ω_M − ω| ≤ 1.30×10⁻¹⁴ at M = 135 and 6.2×10⁻¹⁵ from 137 on, |Δ_M − Δ| ≤ 0.43
of that, and ‖Y_M − Y‖₀ likewise.

*Proof.* P = (σ, τ, m₀, σ_d, s) = (0.425, 1, 101, 0.425, 35). The columns of 1 − X′F_M′(x₀):

| columns | bound | M = 135 | M ≥ 137 |
|---|---|---|---|
| j ≤ 61, \|μ\| ≤ 101 | Z_A + Δ_M(101) (N′) | 0.5204 + 0.3841 | 0.5204 + 0.1640 at 137 |
| j ≥ 62, \|μ\| ≤ 101 | Z_hi + Δ_M(101) | 0.5001 + 0.3841 | 0.5001 + 0.1640 at 137 |
| \|μ\| ≥ 103, any j | Lemma D′, m₁ = 103, σ_d, s | 0.7433 | 0.7433 |
| ω | Z_ω + V_M/ω_low | 1.2×10⁻⁴ | 1.2×10⁻⁴ |

The class j ≤ 61, 101 < |μ| ≤ m₀ of T is empty at m₀ = 101 (the certificate's matrix columns reach M₂ = 101), so T's
requirement m₀ ≥ M₂ + 2 is not needed; this is worth 2 in M₀′. Lemma D′ needs m₁ − s = 68 > M_b = 31. Then Z_M = 0.9045
at 135 and 0.7433 from 137 on, R_M = R + V_M = 5.15×10⁻¹⁶ (V_M = 3.6×10⁻²⁰), C_M = 2.17×10⁹ (Lemma C of T, unchanged),
r_M = 2R_M/(1 − Z_M), and R_M + (Z_M − 1)r_M + C_Mr_M²/2 < 0, Z_M + C_Mr_M = 0.9045 + 2.3×10⁻⁵ < 1 at 135. Lemma 2 of
A_all.md with X′ and x₀ unchanged gives the zero; it is real as in T. The zero is the only one within r_big = 2.2×10⁻¹¹
(5.9×10⁻¹¹ from 137). **Larger M.** With P fixed, M enters through e^(−σ(M+1−101)), e^(−σ(M+1)), e^(−σ(2M+2−M_b−101)),
each times a constant, and through e^(−σ_d(M+1)) multiplying a_c, a_W in n_c, n_Z. All fall. So each of the four rows,
Z_M, R_M, r_M do not grow and the verdict at 135 holds at every odd M′ ≥ 135. ∎ The convergence argument (7.3 of T) goes
through with Θ′ for Θ.

`data/trunc_bounds2.csv` has the rows at M = 135, 137, 155, 235, 271, 1001, 10⁴ + 1, 10⁶ + 1, ∞. `trunc_bound2.py` (0.4
s) searches P on a grid at each odd M from 103, finds 135 (the least M with some P, Z ≤ 0.99; the same at the cap 0.95),
then: (i) lists each row at every odd M in [135, 2001] with this P and checks it does not grow; (ii) recomputes the
verdict at M = 135, 137, 271, 10⁴ + 1, ∞ in python-flint balls with its own code (class `Ball`: the same formulas, every
operation an enclosure): Z agrees with the float64 one to 1e-9 (the float code carries the factor 1 + 10⁻⁹ per step) and
Lemma 2 closes. Run with T's constants (`--mutate=oldexp`) it gives 261 at the cap 0.95 (253 at 0.99), as T. The
review's float64 estimates are 195 for D₀ alone and 137 with Θ′, D_σ and N′ also changed; the extra 2 here is m₀ = 101.
**Controls** (each exits 1): `XA` (|X′A|×10⁹: no M up to 801), `nodouble` (M₀′ 161), `noprop`, `notail`, `halfint` (M₀′
129), `twoC` (a_c with Ĉ², M₀′ 141), `noshift` (N′ at the center, M₀′ 129), `ballfake` (ball Z × 1.05), `cutshift`.
Those that lower a constant or drop a term are caught because the ball verdict, which they do not touch, then disagrees
with the float64 one by more than 1e-6; those that raise one change M₀′. A lowering made in both codes would pass here;
the review's own program (`trunc_review2_check.py`) catches the four it tried.

Trusted besides the certificate's code: `trunc_norms2.py` (balls) and `trunc_bound2.py` (float64 with the factor 1 +
10⁻⁹ in the search; balls in the verdict). X′ is not stored: a rerun needs Z_*, R and XA no larger than the log's (as
T). The log's versions of `nk_point.py` and `nk_cert.py` are in no commit. The review's rerun with the program in the
repository gives the log's R and XA and no class of Z above the log's.

## 7. What binds, and how low it can go

At M₀′ − 2 = 133 the best P still has Z = 1.419 (rows 1 and 2, 1.399): Δ₁₃₃(101) = 0.8986, and the other rows are 0.7433
(Lemma D′) and 10⁻⁴. So Lemma N′ binds, in both of its rows at once, since both use Δ(101). Each step of 2 in M costs a
factor e^(−2σ) = 0.43 on Δ, so 133 needs Θ′/τ lower by 1.9. At M₀′ the pieces: Ĉ = 6.66 at the center, 9.57 at the
shifted point (τ = 1); Θ′/τ = 1.11×10⁶ = 2·91.5·43.95·137.8 (Ĉ², y + τ, ε₁ + 1/ρ at the shifted point, τ = 1); Lemma D′:
D₀ = 0.459, gain 1.94×10⁻³ at a = 260, terms N₁ 0.114, N₂ 0.440, N₃ 0.160, tail 0.029, landing 2.5×10⁻⁴ (T at M₀: 0.062,
0.628, 0.228, 0.004). Lemma D′ is flat in M and does not bind.

The same program with Θ′ divided by F (`--whatif=F`, an estimate, not a proof) gives M₀′:

| F | 1 | 4 | 10 | 100 | 10⁴ | 10⁶ |
|---|---|---|---|---|---|---|
| M₀′ | 135 | 133 | 129 | 125 | 111 | 103 |

103 is the floor of this method (M₂ + 2). Below 100 would need Θ′ lower by more than 10⁶ and a change of what the log's
columns cover. The changes that can be made are small: the center's own fields at σ = 0.425 have ‖c‖_σ = 3.46 against Ĉ
= 6.66, and ‖Z‖_σ = 668 against Ĉy/ρ = 7.1×10³ (`trunc_norms2.py --actual`), so with exact center fields Θ′ would fall
by about 10 to 30, and M₀′ to about 127; but Lemma N′ needs the fields at Ȳ + te, not at Ȳ. A second weight for the
tail, or a split of the wide columns (empty here), does not touch Δ(101). Counting the lost columns exactly up to some
harmonic is what `nk_point.py --cut=M` does for one M at a time (the runs of 9.2); a bound uniform in M from it needs a
lemma for the paths that reach M + 1, that is, Lemma V with the actual fields. I did not write it. So 135 is what
these lemmas give with m₀ = 101. By the review's float64 scan the same lemmas with a smaller m₀ reach 123 (Z 0.9386,
Lemma D′ binds), not proved.

## 8. Against the runs

`trunc_bound2.py --cut=data/trunc_cut.csv` (`--mutate=cutshift`, the ball moved by 10⁻¹³, exits 1). Each row of
`trunc_cut.csv` is one certified zero of F_M, with Δ_M and an enclosure.

| M | T′ applies | ball of T′ in Δ | the run's Δ_M | result |
|---|---|---|---|---|
| 199, 259 | yes | 1.643893745125356 ± 1.7×10⁻¹⁵ | 1.643893745125360 ± 4.0×10⁻¹⁵ | meet |
| 101 | no (< 135) | | within 6.5×10⁻¹⁵ of the center's Δ | |
| 45, 61 | no | | within 7.2×10⁻²⁰, 1.1×10⁻¹⁹ of the center's Δ | |

At M = 199 and 259 the runs print Δ to 15 digits with radius 4×10⁻¹⁵, wider than the ball (1.7×10⁻¹⁵ in Δ), so the test
is that the two enclosures of the one zero meet: necessary, not sufficient. At 45 and 61 the runs put the zero within
10⁻¹⁹ of the center in Δ: the ball of T′ is about 2×10⁴ times wider than the true displacement of ω, and T′ does not
cover them. For Y the runs give no distance. The constants are not sharp: at M = 61 the actual ‖Φ − Φ_M‖₀ is 1.6×10⁻¹¹
at the center against the bound 3.6×10⁻⁶, and the actual defect falls by e^(−0.5) per harmonic against e^(−0.40) in the
bound (4.6×10⁻⁶ to 1.1×10⁻⁸ of it at M = 61 to 121). The loss is in Θ′, 10⁵ to 10⁸.

## 9. What is not done, and what is wrong in the notes

- No rate (section 7.4 of T applies as written). The odd M from 41 to 133 are not covered (see the verdict).
- X′ is not stored, as in T; the verdict needs the logged Z_*, R and XA.
- Lemma C is T's (with ‖c_M‖₀ ≤ e^(ρ‖E‖/2)): it does not bind, since C_M enters only through Z + C_M r < 1.
- `trunc_review_majorant.py` computes 137 in float64 with `moments()` from the saved coefficients; its search starts at
  m₀ ≥ M₂ + 2.
- T's constants through this program's finer grid give 253 at the cap 0.99 (T: 255) and 261 at 0.95.

## 10. Reproduce

From `solver/inner_conv`, after `git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../../choptuik-large-d-raw`:

    R=../../../choptuik-large-d-raw/I361-modes
    python3 trunc_norms2.py $R/center/inf130.json data/trunc_norms2.json --old=data/trunc_norms.json --actual=0.3,0.425,0   15 s; --mutate=unweighted|k0|noerr exit 1
    python3 trunc_bound2.py $R/single_D/inf130.log data/trunc_norms.json data/trunc_norms2.json data/trunc_bounds2.csv --cut=data/trunc_cut.csv    0.4 s, M0' = 135; each --mutate exit 1
    python3 trunc_bound2.py $R/single_D/inf130.log data/trunc_norms.json data/trunc_norms2.json /tmp/x.csv --whatif=100       M0' = 125
    python3 trunc_check2.py                       5 s, exit 0; --mutate=halfint|intk|nosource|nopropD|colshift exit 1
    python3 trunc_check2.py --center=$R/center/inf130.json      66 s, exit 0; --mutate=tiny exit 1

The code needs no 80-bit `np.longdouble`. The log and the center are those of T (section 8), read at commit f062e23ac of
the raw-data repository.
