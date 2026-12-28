# A_all_modes_tensor: do tensor-type perturbations of the echoing solution decay? (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/inner_conv/mode_tensor.py`, table `solver/inner_conv/data/mode_tensor.csv`. The equation of section 1 and the D
= ∞ rule are reviewed in [A_all_modes_shift_review.md](A_all_modes_shift_review.md) (section 6); the table and the
finite-D runs are not.

**Verdict.** No tensor mode grows, in the cases computed. For the first solution the rightmost growth rate is λ = −l to
within 5×10⁻⁴ at D = ∞, 10000, 2002, 1114, 500 and 200, for l = 2, 3, 4, 6, 10, 20 (and l = 40, 100 where the truncation
converges; the largest shift is +4.98×10⁻⁴, l = 20, D = 10000); the largest value anywhere is −1.99955 (l = 2, D =
1114). For the second solution at D = ∞ it is −l + 0.207 (−1.793 at l = 2). Both are *numerical evidence*. At D = ∞ the
reason is exact and *proved* (section 4): the equations depend on λ and l only through λ + l, so the tensor spectrum is
the spectrum of a massless test field with l = 0 on the fixed background, shifted by −l, and r^l is an exact mode with λ
= −l. One count of the test field covers every l at D = ∞. At finite D only the table speaks; a proof for all l ≥ 2 is
not found (section 7). The flat case gives −l − k, so the "shift of order one" the task expected from the flat case is
zero at D = ∞ and below 5×10⁻⁴ for the first solution at D ≥ 200.

## 1. The equation (*checked symbolically*)
With R_μν = κ ∂_μφ ∂_νφ and the metric ds² = −α²dt² + a²dr² + r²dΩ_n, a perturbation h_ij = r²ψ(t, r) T_ij of the
sphere part, T_ij transverse and traceless with ∇²T = −(l(l + n − 1) − 2)T, has δR_ij = κ δ(∂_iφ ∂_jφ) = 0 and all other
components of δR vanish by orthogonality. On the background this gives (Kodama–Ishibashi's tensor equation, with no
source [^KI])

```math
\frac{1}{\alpha a r^n}\Big[\partial_r\Big(\frac{\alpha r^n}{a}\psi_r\Big) - \partial_t\Big(\frac{a r^n}{\alpha}\psi_t\Big)\Big] -
\frac{l(l+n-1)}{r^2}\psi = 0,
```

the equation of a massless test field of angular number l, which is the task's □₂ψ + (n/r)(Dr·Dψ) − l(l+n−1)ψ/r² = 0.
`mode_tensor.py eqs` (7 s, exit 0) checks it in three parts:

1. n = 3, l = 2 on S³ (T = σ₁² − σ₂², the left-invariant forms in Euler angles, a squashing of S³ like the wave of
   [^PVG], whose normalization was not checked) with α(t, r), a(t, r), ψ(t, r) free, first order in ε of the Ricci
   tensor of g + εh by brute force: every δR component off T vanishes, and δR_ij = r²T_ij (−W/2 + ψ R^θ_θ), W the left
   side above. R^θ_θ = 0 is the background's own equation (R_ij = 0 on the sphere), so δR_ij = −½ r² T_ij W. Only n = 3,
   l = 2 is checked; for general n and l the equation is Kodama–Ishibashi's, consistent with the Lichnerowicz eigenvalue
   Δ_L T = (l(l+n−1) + 2n − 2)T on S^n, and not rechecked here.
2. The covariant W against the self-similar form (T1 below) for explicit fields at one point, 40 digits.
3. T1 with ψ = x^l χ against the pair of section 2, for symbolic n and l, using c_ξ = cξE and b = 1 + e₁uE.

Controls, each exit 1: `eqs --mutate=angular` (L = l² makes parts 1 and 3 fail), `eqs --only=2 --mutate=coord`.

## 2. The pair
Put τ = −ln(−t), x = r/(−t), u = e x², e = 1/n, e₁ = 1/(n−1), T = u∂_u, θ = ωτ, and Π̂ = (∂_τ + x∂_x)ψ/c. The wave
equation is

  T1:  x⁻ⁿ∂_x(xⁿ c ψ_x) − (∂_τ + x∂_x + 1)Π̂ = c b L ψ/x²,  b = 1 + e₁uE, L = l(l+n−1),

with the background's c = exp(½∫E du) and E of [A_all.md](A_all.md) 1. Regular solutions are ψ = x^l χ(τ, u) with χ
even in x. With Q = Π̂/x^l the angular term and the term l χ/x² combine (b − 1 = e₁uE, 2Tc = c uE) and T1 becomes, for
e^{λτ} and ∂_τ → λ + iμω on the harmonic μ of θ (*checked symbolically*, part 3):

```math
(\lambda + l + \omega\partial_\theta + 2T)\chi = cQ, \qquad
(\lambda + l + 1 + \omega\partial_\theta + 2T)Q = \big(1 + e(2T + 2l + 1)\big)(2c\chi_u) - l^2 e e_1\,cE\chi .
```

No perturbed constraint appears. Eliminating χ gives h = K_l(λ)h on h = Q, with K_l = A_l c B_l c at e = 0: the A and B
of `mode_count.py` with the diagonals 2j + 1 + iμω and 2j + 2 + iμω shifted by l. With l = 0, e = 0 and Q = Y/2√n it is
the pair Y = A(cZ), Z = B(cY) of A_all.md 1. The angular term l n/r² of the task only shifts diagonals. *Reused:*
`conv.py` (`load`, `unpack`, and its states: `first` at M = 17, J = 46, ρ = 0.05 for D = ∞, 10000, 2002, 1114, 500, 200,
`second` at M = 21, ρ = 0.0361, made by the task's commands); `mode_count.py` served as the model of the contour. The
program forms Z, c, E from a state's Y by the recursions of A_all.md 1 in the power j (y = Σ D_j ξ^{2j+1}, scaled by
ρ^j), then λv = Mat v for v = (χ, Q) on j ≤ J and |μ| ≤ M with χ_{J+1} = 0, as conv.py does. Two classes of harmonics
are run: μ odd (the half-period shift θ → θ + π acts by −1) and μ even (by +1).

## 3. Controls that can fail (*numerical evidence*)
| check | what it shows | result | control, exit 1 |
|---|---|---|---|
| `flat` | c = 1, E = 0 (even class): the ten rightmost real λ are −l − k, and the eigenvector for −l − 2 has ψ = r^l(t² + b r²) with b = 1/(n + 2l + 1), the flat wave equation's value | l = 0, 2, 3, at D = ∞ and 200: found to 1e-7; b to 1e-8 | `--mutate=angular` (L = l², exponent s with s(s+n−1) = l²), `--mutate=parity` (odd class: no real λ) |
| `zero` | l = 0, odd class: λ = 0 and its eigenvector is the background's own field (v built from Y) | first solution, D = ∞ and 200: \|λ\| < 1e-10, 1 − cos < 1e-13. Second solution: \|λ\| = 4e-8, 1 − cos = 1e-10, so it needs `--tol=1e-6` (its state's power tail is 6e-5, the first's 3e-8) | `--mutate=parity` (v does not live on even μ) |
| `resid` | an eigenvector of the pair put into T1 with the background's own series of c, c_τ, c_x (not the pair's equations) | l = 2, 10 at D = 200 and l = 3 at D = 1114: 3e-11, 1.6e-10, 1.7e-12; the − family at l = 2, D = 200: 1.4e-7 | `--mutate=angular` (relative residual 1) |
| `count` (J = 30, M = 13) | winding of det(1 − K_l) on Re λ = −0.1 .. 8, Im over one period 2ω (shifted by 0.137ω so that real exponents are not on the contour), against the eigenvalues of the block minus the poles of K in it | l = 0, odd class, first solution, D = ∞ and 200: +1 (λ = 0); l = 2 at D = ∞, 200, 1114, l = 1 and 20 at D = 200, l = 3 on the second solution, both classes: 0 | `--want=2` for l = 0 |

The odd and even classes give the same rightmost λ to 2e-8 for l ≤ 20 and 8e-6 for l = 40, 100: harmonics shifted by one
map one class onto the other and λ onto λ + iω (*proved*, the equations depend on μ only through λ + iμω and c, E have
even harmonics only), so the odd class is a second computation of the even one with a different truncation. "Both signs
of the half period" are the real exponents with Im λ ≡ 0 (sign +) and Im λ ≡ ω (sign −) mod 2ω in the even class.
`count` does not test the parity: both classes count the same modes. The background state is solved with harmonics up to
17; its Z equation holds to 2e-6 at harmonics up to 9 and fails above 17 by construction. A background at M = 13 moves
the l = 2, D = 200 exponent by 3e-9.

## 4. What is proved
**Proposition 1** (*proved*, the equations of section 2). At e = 0 the pair depends on λ and l only through λ + l, so
for every l ≥ 0 the spectrum of the tensor problem is {λ_t − l : λ_t in the spectrum at l = 0 of the test field on the
same background}; in particular λ = −l is an exact eigenvalue (ψ = r^l, χ = 1, Q = 0) for every background. `modes`
gives λ + l = 0 to 1e-8 for every l at D = ∞ (the "D inf" columns of the table).

**Proposition 2** (*proved*). With c = 1, E = 0 and μ = 0 the equations give χ_{j+1} = (λ + l + 2j)(λ + l + 2j + 1)χ_j /
(2(j+1)(1 + e(2j+2l+1))) on χ = Σχ_j u^j. The series stops when λ = −l − k (k = 0, 1, 2, ...), the homogeneous
polynomials r^l(t^{2j} + ...) and t r^l(...) of the flat wave equation, for every e and l; at e = 0 all of them survive
in these variables. That there are no other regular exponents is the connection formula of 2F1(λ'/2, (λ'+1)/2; n/2 + l +
1/2; nu), λ' = λ + l, at its singular point u = 1/n (the flat light cone): not worked out for integer n/2 + l − λ'.

**Corollary** (*numerical evidence* through the count). A tensor mode with l ≥ 1 and Re λ > −0.1 at D = ∞ is a
test-field mode with Re λ_t > l − 0.1 ≥ 0.9. The test field's winding number is +1 for the first solution (λ_t = 0, the
field itself, at D = ∞ and 200), and `modes` finds no other exponent right of 0, so there is none for any l ≥ 1. For the
second solution the test field has a growing pair λ_t = 0.2070 ± 1.187i (and 0), so the tensor modes are at −l + 0.207
(l = 2: −1.793), still decaying for every l ≥ 1. The count for l = 0 on the second solution was run at J = 30, M = 13
only (8, with 9 eigenvalues of the block in the window, more than `modes` finds at M = 21) and is not used.

Later: at D = ∞ each λ_t is a spherical rate of the same solution minus 2, so the tensor rates follow from the
spherical ones ([A_all_modes_shift.md](A_all_modes_shift.md), *proved* there, with a table for solutions 1 to 10).

**Not proved.** (a) Any statement at finite D for all l: the table has l ≤ 20 (and 40, 100) and the program's truncation
does not converge for l ≳ n/2 (l = 100 at D = 200: changes of 1 with J − 8 and M − 4), so it says nothing there. (b)
That the modes found are all the modes: the operator is on the series that converge for |u| < ρ (ρ = 0.05 and 0.0361,
above the light cone at D ≥ 200: X²e ≤ 0.013 with X = 1.6); the analogue of Theorem E of
[A_all_modes_energy.md](A_all_modes_energy.md) (every C^∞ mode is among them) is not proved for tensor modes, and its
energy rate (n + 1)/2 − (k + 1) + ... at level k says it would need levels k > (n − 1)/2 again. (c) An energy or
comparison argument for all l ≥ 2 was looked for and not found. The l = 0 energy of A_all_modes_energy.md has the rate
β_k = (n+1)/2 − (k+1) + ..., positive at low levels, and the potential c b L ψ/x² (positive) was not worked into it. The
shift identity reduces D = ∞ to the test field, which grows on the second solution (+0.207), so an argument for all l
must use the profile, not only the sign of the potential. (d) The real exponent with sign − moves left with l and with
falling D (−0.13 at l = 6, D = 200; about −1.4 at l = 10, D = 200 and l = 20, D = 500): it is not the rightmost there.

## 5. Forecast and its score
Forecast (written after the first D = ∞ runs, `forecast.md` of raw folder `I361-tensor-sprite`): every rightmost λ
within 0.05 of −l, largest Re λ below −1.9, none right of 0. Score: right for the first solution (largest shift 5e-4),
wrong for the second (−1.793, shift 0.207). The task's own forecast, a shift of order one with l = 2 the case to watch,
was wrong: the shift is 0 at D = ∞ by Proposition 1 and below 5e-4 at D ≥ 200.

## 6. Table (*numerical evidence*)
The rightmost λ of the even class (the odd class gives the same real parts), J = 46, M = 17. The error of an entry is
its change under J − 8 and under M − 4, at most 6e-8 for l ≤ 20, 1.4e-5 for l = 40, 100 and 9e-5 for the second solution
(its state is the least converged; the change is the last change, not a bound). Empty cells: l = 100 at D = 200 does not
converge, and D = ∞ was not run for l = 40, 100. The second table is the real exponents of sign + and −.

| l | D inf | D 10000 | D 2002 | D 1114 | D 500 | D 200 |
|---|---|---|---|---|---|---|
| 2 | -2.000000 | -1.999907 | -1.999644 | -1.999549 | -2.000000 | -2.000000 |
| 3 | -3.000000 | -2.999865 | -2.999554 | -2.999612 | -3.000000 | -3.000001 |
| 4 | -4.000000 | -3.999824 | -3.999525 | -3.999869 | -4.000000 | -4.000001 |
| 6 | -6.000000 | -5.999751 | -5.999645 | -6.000000 | -6.000000 | -6.000003 |
| 10 | -10.000000 | -9.999632 | -10.000000 | -10.000000 | -10.000001 | -10.000010 |
| 20 | -20.000000 | -19.999502 | -20.000000 | -20.000001 | -20.000006 | -20.000044 |
| 40 |  | -39.999968 | -40.000001 | -40.000005 | -40.000032 | -40.000016 |
| 100 |  | -100.000000 | -100.000011 | -100.000040 | -99.999994 |  |

The shifts λ + l of the real exponents with sign + / sign − (even class):

| l | D inf | D 10000 | D 2002 | D 1114 | D 500 | D 200 |
|---|---|---|---|---|---|---|
| 2 | +0.0e+00 / +0.0e+00 | +3.0e-09 / +9.3e-05 | +1.0e-09 / +3.6e-04 | -1.0e-09 / +4.5e-04 | -1.8e-08 / -1.7e-04 | -2.7e-07 / -8.5e-03 |
| 3 | +0.0e+00 / +0.0e+00 | +2.0e-09 / +1.4e-04 | +1.0e-09 / +4.5e-04 | -3.0e-09 / +3.9e-04 | -4.3e-08 / -1.7e-03 | -6.3e-07 / -2.3e-02 |
| 4 | +0.0e+00 / +0.0e+00 | +2.0e-09 / +1.8e-04 | +1.0e-09 / +4.8e-04 | -8.0e-09 / +1.3e-04 | -9.4e-08 / -4.3e-03 | -1.2e-06 / -4.5e-02 |
| 6 | +0.0e+00 / +0.0e+00 | +2.0e-09 / +2.5e-04 | -3.0e-09 / +3.5e-04 | -2.2e-08 / -9.8e-04 | -2.4e-07 / -1.3e-02 | -3.0e-06 / -1.3e-01 |
| 10 | +0.0e+00 / +0.0e+00 | +3.0e-09 / +3.7e-04 | -1.6e-08 / -6.2e-04 | -9.1e-08 / -5.7e-03 | -9.2e-07 / -4.4e-02 | -1.0e-05 / -1.4e+00 |
| 20 | +0.0e+00 / +0.0e+00 | +0.0e+00 / +5.0e-04 | -1.0e-07 / -7.5e-03 | -6.3e-07 / -3.4e-02 | -6.0e-06 / -1.4e+00 | -4.4e-05 / -1.3e+00 |
| 40 |  | -1.0e-09 / +3.2e-05 | -8.2e-07 / -4.4e-02 | -4.5e-06 / -2.2e-01 | -3.2e-05 / -1.4e+00 | -1.6e-05 / -1.3e+00 |
| 100 |  | -8.6e-08 / -7.4e-03 | -1.1e-05 / -1.4e+00 | -4.0e-05 / -1.4e+00 | +6.2e-06 / -1.3e+00 |  |

The second solution at D = ∞ (even class; any is a complex pair, + and − the real exponents):

| l | any | + | - |
|---|---|---|---|
| 2 | -1.793023 ± 3.0125i | -2.000000 | -2.000000 |
| 3 | -2.793023 ± 3.0125i | -3.000000 | -3.000000 |

## 7. What would settle l ≥ 2 and the comparison at D = 5
A proof at finite D needs a certified exclusion of eigenvalues of K_l(λ) with Re λ > −l + 0.1, uniform in l. In
λ' = λ + l the parameters are e, a = 2le and g = l²ee₁ (section 2), so for l ≤ cn it is the l = 0 test field at e with
small a, g; the certificates of A_all_modes_box.md for l = 0 include the gravitational terms R₀, R₁ and would have to be
redone without them. For l ≳ n a high-frequency argument is needed.

The comparison with [^PVG] at D = 5 (n = 3, the squashing T = σ₁² − σ₂² of S³ is the l = 2 harmonic of section 1) needs:
the D = 5 critical solution (conv.py's harmonics run out below D = 45, [A_all_modes_low.md](A_all_modes_low.md); hp's
grid solution with the light-cone condition would), the pair solved by shooting in x from the center to the light cone
with harmonics in θ, and their stated decay rate, which was not read here (only the abstract; LIT_REVIEW.md L2122
records the source read in part).

## 8. Commands (from `solver/inner_conv`, exit codes in `REPORT.md` of raw folder `I361-tensor-sprite`)

    conv.py zero first 46 0.05 3,7,13,17 --out=first_inf.npz;  conv.py go first_inf.npz 17:46:0.05:D --out=st   (D = 10000, 2002, 1114, 500, 200)
    conv.py zero second 46 0.0361 5,7,9,11,13,15,17,19,21 --out=second_inf.npz
    mode_tensor.py eqs | flat | zero STATE | resid L D | count L D | modes L D | table --csv=data/mode_tensor.csv | md data/mode_tensor.csv

Controls: `eqs --mutate=angular`, `eqs --only=2 --mutate=coord`, `flat --mutate=angular`, `flat --mutate=parity`, `zero
--mutate=parity`, `resid --mutate=angular`, `count 0 inf --parity=odd --want=2`. float64 only, no 80-bit longdouble.

[^KI]: H. Kodama and A. Ishibashi, Prog. Theor. Phys. 110 (2003) 701, hep-th/0305147, "A master equation for gravitational
perturbations of maximally symmetric black holes in higher dimensions" (checked against INSPIRE, 2026-12-26). Their
Eq. (5.3) is stated in vacuum. That a scalar field adds no source is checked directly, in section 1 and by
`mode_shift_review.py tensor`.
[^PVG]: B. Porto Veronese and C. Gundlach, Phys. Rev. D 106, 104044 (2022), arXiv:2209.08404 (checked against INSPIRE and the
arXiv page, 2026-12-26; entry in [LIT_REVIEW.md](../notes/LIT_REVIEW.md)). Only its abstract was read for this note.
