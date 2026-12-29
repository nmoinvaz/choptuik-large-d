# A_all_modes_vector: do vector-type perturbations of the echoing solution decay? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/inner_conv/mode_vector.py` (it imports `mode_tensor.py`),
table `solver/inner_conv/data/mode_vector.csv`. Tensor type: [A_all_modes_tensor.md](A_all_modes_tensor.md). Nothing
here is reviewed.

**Verdict.** No vector mode with l ≥ 2 grows, in the cases computed (*numerical evidence*). For the first solution the
rightmost rate is λ = 1 − l at D = ∞ (−1, −2, −3, −5, −9 for l = 2, 3, 4, 6, 10), and at D = 10000, 2002, 1114, 500, 200
it lies below that by 1.3×10⁻⁴, 6.7×10⁻⁴, 1.3×10⁻³, 3.1×10⁻³ and 1.0×10⁻² at l = 2 (up to 0.42 at l = 10, D = 200). For
the second solution at D = ∞ it is 0.207 + 1 − l (−0.793 at l = 2). At D = ∞ the vector rate is one above the tensor
rate at the same l, *proved* from the tensor pair (section 3): the equations again depend on λ and l only through λ + l,
and the vector pair is the tensor pair with (χ, Q) ↦ (Q, 2χ_u) and λ ↦ λ + 1. At l = 1 the equation is a conservation
law (section 1), not a wave. Not done: all l at finite D (section 6).

## 1. The equation (*checked symbolically*)
Background ds² = −α²dt² + a²dr² + r²dΩ_n, R_mn = κ∂_mφ∂_nφ, n = D − 2. A vector perturbation h_ai = r f_a V_i, h_ij =
2r²H_T V_(ij) has no scalar-field part: δφ is a scalar, and δ(∂_mφ ∂_nφ) = 0 in this sector. With F_a = f_a + (r/k_V)
D_a H_T, k_V² = l(l+n−1) − 1, D_a the covariant derivative of −α²dt² + a²dr², the equations are (E_a and E_T by the
check of section 2; Kodama and Ishibashi's [^KI] (5.10)–(5.12) give F_a, Ω and the Ω equation below)

```math
E_a = r^{-(n+1)} D^b\big(r^{n+2}[D_b(F_a/r) - D_a(F_b/r)]\big) - \frac{(l-1)(l+n)}{r^2}F_a = 0, \qquad E_T = r^{-n} D_a(r^{n-1}F^a) = 0 .
```

With r^{n−1}F^a = ε^{ab}D_bΩ, E_T = 0 holds identically and E_a = r^{−(n+1)} ε_ab D^b(r² M[Ω]) with

  M[Ω] = (αa)⁻¹[∂_r(αΩ_r/a) − ∂_t(aΩ_t/α)] − n Ω_r/(r a²) − (l−1)(l+n)Ω/r².

For regular data r²M is zero, so **M[Ω] = 0** (l ≥ 2), the test field with weight r^(−n) and potential (l−1)(l+n)/r².
Their (5.11) is the same equation, derived there for a static vacuum background. **What changes with time:** nothing in
the form, only that D_a is the derivative of a metric with α(t, r), a(t, r), so no Fourier transform in t. The
background's R_ab drops out: δR_ai = −½ r V_i E_a + r V_i R^θ_θ F_a, and R^θ_θ = 0 is the sphere equation. I did not
read KIS2000, their general-matter source τ_a; the brute-force check below is the authority. **l = 1** (V a Killing
field, k_V² = n − 1): the factor (l−1)(l+n) is zero and E_a = ± r^{−(n+1)} ε_ab D^b J with J = r^{n+2} ε^{cd}D_c(F_d/r).
So J is constant in t and r. Regular data have J = 0 and F_a is gauge: a rotation, with no wave. A nonzero J is the
angular momentum of a source at the center, f ∼ J r^{−n}.

## 2. Brute force (`mode_vector.py eqs`, 6 s, exit 0)
The metric is a warped product: S^n = dθ² + sin²θ dφ² + cos²θ dΩ_m with m = n − 2 symbolic, so the Ricci tensor of the
4-dimensional base (t, r, θ, φ) with warp r cos θ is exact in m (Ric_B − (m/w)Hess w, and S for the S_m block). α, a,
f_t, f_r are free functions of (t, r). V is axisymmetric for l = 1 and l = 3 (V = v(θ)dφ, v = sin²θ, sin²θ(1 −
(m+5)sin²θ/4)) and has m_φ = 1 for l = 2 (V_θ = cos θ sin φ, V_φ = sin θ (cos²θ − (m+1) sin²θ) cos φ). All three have
D^iV_i = 0 and Δ_L V_i = (l(l+n−1)+n−2)V_i, which the residuals test. For l = 1, 2, 3 the first order of g + εh gives
δR_{aφ} (and δR_{aθ} at l = 2) = −½ r V E_a + r V R^θ_θ F_a, δR_θφ = ½ r² E_T (D_θV_φ + D_φV_θ), and the S_m block −r²
E_T sin θ cos θ V_θ, all residuals 0. Parts 2–5 check M[Ω] against E_a, the covariant form against the self-similar form
(section 3) at one point, and the pair. Controls (exit 1): `eqs --mutate=angular` (Λ = l² for (l−1)(l+n)) and
`eqs --only=2,4 --mutate=coord`.

## 3. The pair and the D = ∞ rule (*checked symbolically*, part 5; *proved*, Proposition)
In the variables of `mode_tensor.py` (u = ex², e = 1/n, e₁ = 1/(n−1), T = u∂_u, background c, E) put Ω = e^{−nτ} x^{n+l}
χ, so that e^{λτ} is the rate of the dimensionless f_a. The indicial exponent of M[Ω] = 0 is n + l (the other is 1 − l).
With Q = (ω∂_θ + λ + 2T + l)χ/c,

```math
(\lambda + l + \omega\partial_\theta + 2T)\chi = cQ, \quad
(\lambda + l + 1 + \omega\partial_\theta + 2T)Q = \big(1 + e(2T + 2l + 1)\big)(2c\chi_u) + K\,cE\chi, \quad K = 1 + e_1 - l^2 e e_1 .
```

The tensor pair has K = −l² e e₁, so the vector pair adds (1 + e₁)cEχ (symbolic n and l, `eqs` part 5). At the flat
background (E = 0, c = 1) the two pairs are equal, so the flat rates are −l − k (checked in `flat` against the flat Ω
equation: b = 1/(n+2l+1) for the −l − 2 eigenvector).

**Proposition** (*proved*). At e = 0, K = 1 and cEχ = 2c_uχ, so the second equation reads D_{μ+1}Q = 2(cχ)_u with D_μ =
μ + ω∂_θ + 2T, μ = λ + l. If (χ, Q) solves the tensor pair at μ (D_μχ = cQ, D_{μ+1}Q = 2cχ_u), then (χ′, Q′) = (Q, 2χ_u)
solves the vector pair at μ + 1: D_{μ+1}χ′ = 2cχ_u = cQ′, and D_{μ+2}Q′ = 2∂_u(D_μχ) = 2(cQ)_u = 2(cχ′)_u, using ∂_uD_μ
= D_{μ+2}∂_u. Both pairs depend on l only through λ + l. So at D = ∞ every tensor rate λ_t(l) gives the vector rate
λ_t(l) + 1, except an eigenvector with Q = 0 and χ_u = 0 (the mode χ = 1, λ_t = −l). The mode that carries 1 − l is the
tensor mode made of the background field (odd harmonics, Q ∝ Y), so (χ′, Q′) is built from the field and its
u-derivative. The converse (that every vector rate comes from a tensor one) is not worked out; `shift` shows it
numerically at l = 0.

## 4. Controls that can fail (*numerical evidence*)
| check | what it shows | result | control, exit 1 |
|---|---|---|---|
| `flat` | c = 1, E = 0: ten rightmost real λ = −l − k, and b of the −l − 2 eigenvector against the flat Ω equation | l = 0, 2, 3 at D = ∞, 200: exact; b to 1e-8 | `--mutate=angular`, `--mutate=parity` |
| `shift` first solution | spectrum at l = 2, 3 is that of l = 0 minus l; each l = 0 vector eigenvalue with Re > 0.5 minus 1 is a tensor l = 0 eigenvalue; the map (Q, 2χ_u) | 8e-14 to 8e-9; 4.8e-11 (14 of 14); residual 2.2e-5 | `--mutate=angular` |
| `shift` second solution | the same | 2.7e-9 to 1.9e-5; 1.1e-4 (40 of 40); residual 1.1e-2 (state least converged) | |
| `resid` | an eigenvector put into M[Ω] = 0 with the background's own series of c, c_τ, c_x | l = 2 (λ = −1.0100) and l = 10 (−10.5547, not the rightmost) at D = 200, l = 3 (−2.0027) at D = 1114: 8.5e-11, 1.8e-11, 1.8e-12 | `--mutate=angular`: 2.5e-3 |
| `count` (J = 30, M = 13) | winding of det(1 − K_l) on Re λ = a .. 8, one period of Im | l = 2, D = ∞ (even), D = 200 (both classes): a = −1.5 gives +1 with 1 eigenvalue in the window; a = −0.5 gives 0 with none | `--want=1` at a = −0.5 |
| `eqs` | section 2 | 21 results, all ok | `--mutate=angular`, `--mutate=coord` |

So "the rightmost" is not only what the eigenvalue solver found: the winding number of det(1 − K_l) counts exactly one
eigenvalue right of −1.5 and none right of −0.5, at l = 2 for D = ∞ and D = 200. The l = 0 count at a = −0.1 (D = ∞) is
+2 with 3 eigenvalues and 1 pole in the window (not used). The D = 4 axial rates of Martin-Garcia and Gundlach
(gr-qc/9809059, Table 1) are not reached by our series states. [VECTOR_WAVES.md](../notes/VECTOR_WAVES.md) compares them
with a solver in time.

## 5. Table (*numerical evidence*, even class; the odd class differs by at most 3e-9)
J = 46, M = 17. The change of an entry under J − 8 and M − 4 is at most 2.9e-6 for the first solution and 4.3e-6 for the
second (the last change, not a bound).

| l | D inf | D 10000 | D 2002 | D 1114 | D 500 | D 200 |
|---|---|---|---|---|---|---|
| 2 | -1.000000 | -1.000129 | -1.000672 | -1.001259 | -1.003126 | -1.010006 |
| 3 | -2.000000 | -2.000259 | -2.001399 | -2.002700 | -2.007164 | -2.026007 |
| 4 | -3.000000 | -3.000393 | -3.002183 | -3.004324 | -3.012144 | -3.048858 |
| 6 | -5.000000 | -5.000666 | -5.003922 | -5.008133 | -5.025089 | -5.122414 |
| 10 | -9.000000 | -9.001238 | -9.008092 | -9.018081 | -9.064765 | -9.424781 |

Second solution, D = ∞: −0.793024 ± 3.0125i (l = 2), −1.793024 (l = 3), −2.793024 (l = 4). Both solutions have the real
families λ = 1 − l (Im ≡ ω) and λ = −l (Im ≡ 0) (first solution: the second is exact to 1e-8 at D = ∞ and within 7.1e-4
of −l at D = 200 for l ≤ 10). The −l entries of the second solution have a change of 0.099 under J − 8 and are not used.
Forecast (`forecast.md` of the raw folder): first solution 1 − l at D = ∞ with finite D within 1e-2, second 0.207 + 1 −
l, none right of 0 for l ≥ 2. Score: right, except l = 10 at D = 200 (shift 0.42).

## 6. Not proved, not done
(a) Any statement at finite D for all l; the table has l ≤ 10. The rates from D = 150 down to 45.05 are in
[A_all_modes_low.md](A_all_modes_low.md). (b) That the series exhaust the modes; the caveats of
[A_all_modes_tensor.md](A_all_modes_tensor.md) section 4(b) apply. (c) The converse of the Proposition. (d) l = 1: J = 0
follows from J being constant and F_a/r smooth at the center, which I did not prove for this background.

## 7. Commands (from `solver/inner_conv`; states as in the docstring of `mode_tensor.py`)

    mode_vector.py eqs | flat | shift STATE | resid L D --states=DIR --lam=-1 --parity=odd | count L D --states=DIR --a=-1.5 | table --states=DIR --csv=data/mode_vector.csv | md data/mode_vector.csv

float64 only, no 80-bit longdouble.

[^KI]: H. Kodama and A. Ishibashi, Prog. Theor. Phys. 110 (2003) 701, hep-th/0305147. Equations (5.7)–(5.12) read in the ar5iv text of the arXiv
paper, 2026-12-27; they are stated for a static vacuum background. The journal data are as in
[A_all_modes_tensor.md](A_all_modes_tensor.md).
