# A_all_modes_shift: at D = ∞ a mode of the solution is a mode of a test field, two units up (#361, #1330)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/inner_conv/mode_shift_check.py`. The proposition is reviewed
([A_all_modes_shift_review.md](A_all_modes_shift_review.md)). The theorem's proof was written after that review, to
close its findings F1 and F2. A second review ([A_all_modes_shift_review2.md](A_all_modes_shift_review2.md)) found that
it stands, with seven gaps. They are closed here as it proposed.

**Verdict.** Let φ be an echoing solution at D = ∞. Take a second scalar field too weak to bend the spacetime, a test
field, and let one of its modes grow at the rate λ. Then the solution itself has a spherical mode that grows at the rate
λ + 2, and every spherical mode arises this way, apart from the shift of time and its copies. This is *proved* below,
for modes whose series in s converges.

Two things follow. The growing modes of a solution can be counted from a linear equation on a fixed background, with no
perturbed metric. And a tensor-type gravitational wave of angular number l changes at the rate λ − 2 − l, with λ a
spherical rate ([A_all_modes_tensor.md](A_all_modes_tensor.md), Proposition 1).

## 1. The statement

With s = r²/(2n) and D = (1/c)∂_t, a derivative along proper time at fixed radius, the equations at D = ∞ are

  φ_s = D²φ, c_s = σκ²c, κ = Dφ,

σ a constant fixed by the normalization of φ ([NEW_MATH.md](../notes/NEW_MATH.md), the moving curve). So [∂_s, D] =
−σκ²D. A test field u obeys the same first equation on the fixed background: u_s = D²u.

**Proposition.** Let u_s = D²u, f = Du, and let a(s, t) solve a_s = σ(κ²a + κDf − f Dκ). Then

  δφ = Df + κa, δc/c = Da + σκf

solves the linearized equations. If u scales like (−t)^(−λ) times a function of r/(−t) that repeats with the echo, then
δφ scales like (−t)^(−(λ+2)).

*Proof.* With g = δc/c, δκ = Dδφ − gκ, and the linearized equations are ∂_sδφ = Dδκ − gDκ and ∂_sg = 2σκδκ. The
commutator gives κ_s = D²κ − σκ³ and f_s = D²f − σκ²f. Insert the two formulas: both sides are polynomials in the
derivatives of κ, f and a along the curve, and they agree term by term (*checked symbolically*, `mode_shift_check.py`).
Each D raises the power of 1/(−t) by one, κ has the power 1 and s the power −2, so f and a have the power λ + 1 and δφ
has λ + 2. ∎

In the picture of a moving curve this is short. The tangent's rapidity φ obeys the heat equation along the curve. A
small normal displacement f obeys f_s = D²f − σκ²f, and that is the equation of the derivative of a heat solution.

**The gauge.** The time t is proper time at the center, so δc = 0 at s = 0, that is Da = −σκf there. For a mode this
fixes a up to a constant, a shift of t, which has the rate 1.

**Modes.** Let z = s/t² and let τ = ln(−t). The background's fields are powers of 1/(−t) times functions of (z, τ),
periodic in τ and analytic in z for |z| < R. There c has no zero, since c_s = σκ²c, so D = c⁻¹t⁻¹(∂_τ − 2z∂_z) keeps
such functions analytic. A mode of rate λ is (−t)^(−λ) times such functions, analytic in |z| < R and smooth in τ. As φ
does, u and δφ have odd harmonics in τ only, and a and g even ones. For a spherical mode (δφ, g), g = 0 at z = 0. A mode
with summable harmonics is of this kind on every smaller disc. The equations give two τ-derivatives of δφ for one in z,
and one of g for one in z, and Cauchy's estimate bounds the z-derivatives. The counts are made on one disc. That a mode
analytic on a smaller disc is analytic on the larger one is not shown.

**Theorem.** Let λ ≢ 1, 1 + iω and 2 + iω (mod 2iω). Then u ↦ (Df + κa, Da + σκf), with f = Du and Da = −σκf at s = 0,
is a one-to-one map of the test field's modes of rate λ − 2 onto the spherical modes of rate λ. The two rates have the
same multiplicity.

*Proof.* **From the test field to the spherical mode.** f = Du is analytic in |z| < R. At s = 0, Da = −σκf has exactly
one solution of the power λ − 1, since λ ≢ 1 (mod iω). At fixed t the equation of a is a linear ordinary differential
equation in z, and its coefficients are analytic in |z| < R. So a is analytic there too, and the proposition applies.

**One to one.** If the image is 0, then Df = −κa and Da = −σκf at s = 0. The solutions of this pair are the components
of a constant vector in the moving frame. They are functions of the echo's phase alone, of power 0, and f has the power
λ − 1 ≢ 0 (mod iω). So f = a = 0 at s = 0. With p = g = 0 the equations of step 2 below are f_s = −a Dκ, a_s = −σf Dκ,
so f = a = 0 for every s. Then u_s = Df = 0, and u is a constant. A constant has the power 0 and the harmonic 0, so
among fields with odd harmonics it has a rate λ − 2 ≡ iω (mod 2iω), which is excluded.

**Onto.** Let (p, g) be a spherical mode of rate λ, and δκ = Dp − gκ.

1. At s = 0 solve Df + κa = p, Da + σκf = g for (f, a) of the power λ − 1. The pair's values at one t form a plane.
   Going once around the echo gives a linear equation there, and by the last paragraph its homogeneous part has no
   solution but 0. So there is exactly one solution.
2. Continue f and a in s by

     f_s = δκ − a Dκ, a_s = σ(κp − f Dκ).

   No t-derivative of f or a stands here, so at fixed t this is a linear ordinary differential equation in z with
   coefficients and sources analytic in |z| < R. Hence f and a are analytic in the whole disc. The errors E₁ = Df + κa −
   p and E₂ = Da + σκf − g satisfy

     ∂_sE₁ = −σκ²E₁ − Dκ E₂, ∂_sE₂ = −σκ²E₂ − σDκ E₁

   (*checked symbolically*, `mode_shift_check.py converse`). They vanish at s = 0, so they vanish. With E₁ = E₂ = 0 the
   two equations above are f_s = D²f − σκ²f and the equation of a.
3. At s = 0 let u be the integral of f along proper time with the power λ − 2, unique since λ ≢ 2 + iω (mod 2iω).
   Continue it by u_s = Df, which is analytic in |z| < R. Then ∂_s(Du − f) = −σκ²(Du − f), so Du = f and u_s = D²u.

**Multiplicity.** The background does not change under S: (t, s) ↦ (e^Δ t, e^{2Δ}s) with Δ = 2π/ω, the change of scale
by one echo. The modes of a rate and their generalized modes, which carry powers of ln(−t), are the generalized
eigenspace of S. All steps allow such powers, and D(u∘S) = e^Δ (Du)∘S, so the map T satisfies T(u∘S) = e^{2Δ}(Tu)∘S. It
is one to one and onto, so it carries chains of generalized modes to chains of the same length. ∎

**The three known rates.** The field φ itself is a test field of rate 0 and gives λ = 2, the mode with γ = 1/2: a shift
of s. The theorem covers this rate. The two coordinates of the curve in its plane are test fields of rate −1. Their f
and a are the components of a constant vector, so they map to zero. The shift of t, λ = 1, comes from the free constant
in a. The shift of ln(−t) is λ = 0. So nothing is said about the multiplicity of the rate 1: that is read from the
counts.

## 2. The numbers

`mode_shift_check.py modes` compares the spherical modes of `data/modes_by_solution.csv` with the eigenvalues of
`mode_tensor.py`'s test-field operator (*numerical evidence*). The two programs share only the background's equations.

| solution | spherical mode | distance of a test-field eigenvalue from it, minus 2 |
|---|---|---|
| 1 | 2 | 1.5×10⁻¹¹ |
| 1 | −1.27005799 ± 3.41580898i | 4×10⁻⁵ |
| 2 | 2.20697649 ± 1.18738188i | 1.3×10⁻⁸ |

![Rates of a test field on solutions 1 to 11 and of the solutions themselves, 2 higher](../solver/inner_conv/data/shift_rule.svg)

The graph is made by `python3 solver/inner_conv/plot_shift_rule.py`. Its `check` compares the fields' rates in
`mode_field.csv` with the solutions' own in `modes_by_solution.csv` for solutions 1 to 5: all 25 pairs are 2 apart to
3×10⁻⁹ (*numerical evidence*).

## 3. Tensor-type gravitational waves on the higher solutions

A tensor mode of angular number l ≥ 2 has the rate λ − 2 − l. The spherical rates are those of
`solver/inner_conv/data/modes_by_solution.csv` and, for solutions 6 to 10, `mode_field.csv` beside it; the last column
is for l = 2, the slowest to decay.

| solution | fastest spherical rate | its test field | gravitational wave, l = 2 |
|---|---|---|---|
| 1 | 2 | 0 | −2 |
| 2 | 2.2070 | 0.2070 | −1.7930 |
| 3 | 2.7578 | 0.7578 | −1.2422 |
| 4 | 3.2904 | 1.2904 | −0.7096 |
| 5 | 3.8145 | 1.8145 | −0.1855 |
| 6 | 4.3319 | 2.3319 | 0.3319 |
| 7 | 4.8439 | 2.8439 | 0.8439 |
| 8 | 5.3518 | 3.3518 | 1.3518 |
| 9 | 5.8561 | 3.8561 | 1.8561 |
| 10 | 6.3576 | 4.3576 | 2.3576 |

- **Solution 1** (*certified*, from the count of its spherical modes in [A_all_modes.md](A_all_modes.md)).
  Those right of −0.1 are 0, 1 and 2, none right of 2. So at D = ∞ no wave of angular number l has a rate right of −l.
- **Solutions 1 to 5** (*numerical evidence*): every tensor-type wave with l ≥ 2 decays at D = ∞. Waves of vector type
  and of scalar type were not studied.
- **Solutions 6 to 10** (*numerical evidence*, [MODES_6_7.md](../notes/MODES_6_7.md); a second program meets the test
  field's rates of each, sharing the states and the shift theorem): a tensor-type wave with l = 2 grows. Solution n has
  2n − 1 growing spherical modes for n = 1 to 10 (F1167). The forecast for solution 6, written before its modes were
  computed, was a fastest rate near 4.33 and a wave growing at a rate near 0.33. The values are 4.3319 and 0.3319.

## 4. What is not shown

- Nothing here holds at finite D, where the equations for the metric carry terms in 1/n.
- The rule for tensor-type waves is for a fixed l. For l of order D the limit equation is another one (review, section
  6).
- The proposition is about modes on the series' own domain. That every smooth mode is among them is
  [A_all_modes_disc.md](A_all_modes_disc.md)'s result for the spherical modes of solution 1.
- Whether the count 1, 3, 5, …, 19 (n = 1 to 10) follows from the heat equation is open. It is now a question about one
  linear equation.

## 5. At finite D

The equations of a solution at e = 1/(D − 2) are, with E = c_s/c, ζ = φ_s and [∂_s, D] = −E D,
the wave equation Dκ = (1 + e)ζ + 2esζ_s + 2esEζ, the metric equation, and the momentum constraint
DE = κζ(1 − e + 2esE). A test field obeys τ(u) = D²u − (1 + e)u_s − 2esu_ss − 2esEu_s = 0.
The map of section 1 is kept, p = Df + κa and g = Da + κf/2 with f = Du, and a_s = (κ²a + κDf − fDκ)/2.
`solver/newmath/mode_reaction_check.py` expands the linearized wave equation ρ₁ and metric equation ρ₂ on it
(*checked symbolically*, sympy, to the fourth derivative):

```math
\rho_1 = D^2\tau + eR_1,\qquad \rho_2 = -\frac{\kappa D\tau}{2(1-e)} + eR_2 .
```

R₁ and R₂ are polynomials in the jets of κ, ζ, f, u_s, a and in E and s, with 54 and 62 terms. Their parts of order e⁰
in e vanish, which is the statement of section 1; the coefficients of e¹ are in `solver/newmath/mode_reaction_R.txt`. A
wrong sign, a wrong coefficient, a dropped term of a_s or a wrong constraint each makes the check exit 1.

The naive map is not an eigenproblem on u: ρ₂ = 0 fixes g by an equation in s with source Dτ, so g = Da + κf/2 + g̃ with
g̃ nonlocal in s, driven by τ. With g the exact solution of ρ₂ = 0 and g(0) = 0, one equation ρ₁(u) = 0 is left.

- *Proved* (by the identity): if u solves it, then (p, g) is a mode of the solution with the rate of u plus 2.
- *Proved* for formal series in s (below; Lean rows 166 to 170 of [FORMAL.md](FORMAL.md)): every mode comes from exactly
  one u, unless its rate is 2 − 2n or 1 − 2n (n ≥ 0) up to a multiple of the echo's frequency. The numbers of
  [MODE_REACTION.md](../notes/MODE_REACTION.md) agree with it (*numerical evidence*).
- At e = 0, ρ₁ = D²τ and g̃ = 0 only where τ = 0, so the two operators agree on solutions, not on arbitrary vectors.

### Every mode comes from exactly one u

Take series in s whose coefficients are functions of τ = ln(−t), with s = e^(2τ)X. Let T shift τ by half an echo h and
ℓ = eʰ, so that a function with T w = ν w has the rate λ with ν = ℓ^(−λ). Then D = (1/c)∂_t = α(∂_τ − 2X∂_X) with α₀ ≠
0. For a series u let a(u) solve a_s = (κ²a + κD²u − DuDκ)/2 with a(0) = 0, and put Φ(u) = D²u + κa(u).

**Proposition.** Let e be finite with D > 2, let ν ≠ ℓ^(2n) and ν ≠ ℓ^(2n+1) for every n ≥ 0, and let p be a series with
(ℓ²T − ν)ᵏp = 0. Then p = Φ(u) for exactly one series u with (T − ν)ᵏu = 0, and ρ₂(p, g) = 0 has exactly one solution g
with g(0) = 0. So u ↦ (Φ(u), g) is one to one from the solutions of ρ₁(Φ(u), g) = 0 onto the modes.

*Proof.* (i) The coefficient n + 1 of a depends on the coefficients of u up to n only. So if u starts at order n, then
Φ(u) starts there too, with the coefficient ξ_n(ξ_n u_n), ξ_n w = α₀(∂_τw − 2nw). (ii) ξ_n is onto, since ∂_τ is. On its
kernel w = Ce^(2nτ) the shift T acts as ℓ^(2n). It obeys ξ_nT = ℓTξ_n. Hence it maps ker(T − ν)ᵏ one to one onto ker(ℓT
− ν)ᵏ when ν ≠ ℓ^(2n), and ker(ℓT − ν)ᵏ onto ker(ℓ²T − ν)ᵏ when ν ≠ ℓ^(2n+1): a preimage x of y has (T − ν)ᵏx in the
kernel of ξ_n, where (T − ν)ᵏ is a nonzero number, so x can be corrected in exactly one way. (iii) Φ carries the class
of u to that of p, so the coefficients of u follow one after another. (iv) With g = Xg′ the coefficient n of ρ₂(0, Xg′)
is e^(−2τ)(n + 1)(1 + 2e₁(n + 1))g′_n plus terms in lower coefficients, e₁ = e/(1 − e). The factor is not zero for D >
2, so g′ is found in the same way. ∎

- For a growing mode only n = 0 matters: the rates 2 and 1. The rate 1 is the shift of the time of collapse.
- With a(0) = 0 the naive g = Da + κf/2 is not zero at s = 0. The equation on u is therefore ρ₁(Φ(u), g) = 0 with the
  exact g.
- *Not shown*: that the series converge and that they are regular at the center.

### The solution itself is a series in s with two free functions

**Proposition.** Let 0 < e < 1 (D > 3), and let φ₀, α₀ be functions of τ with Tφ₀ = εφ₀ (ε² = 1), ℓTα₀ = α₀ and α₀
invertible. Then there is exactly one pair of series φ, α with these values at s = 0 that solves the wave equation, the
metric equation and α_s = −Eα. It keeps the two shift laws, and it obeys the momentum constraint.

*Proof.* With ζ = φ_s and S = κ² + 2esζ², the coefficients n of the three equations read

- wave: (1 + e + 2en)e^(−2τ)(n + 1)φ_{n+1} = (D²φ − 2esEζ)_n,
- shift relation: e^(−2τ)(n + 1)α_{n+1} = −(Eα)_n,
- metric: (1 + 2e₁(n + 1))E_n = (S/2 + 2e₁sE(S/2 − E))_n.

Each right side holds only coefficients already found, and the factors on the left are positive. So the series exist
and are unique. (εTφ, ℓTα) solves the same equations with the same start, so it is the same pair. For the constraint
let M = DE − κζ(1 − e + 2esE). The other equations give

```math
2es\,\partial_s M=\big(-(1+e)+2es(es\zeta^2-3E+\kappa^2/2)\big)M .
```

Its coefficient n is (1 + e + 2en)M_n = terms in M_0, …, M_{n−1}, so M = 0. ∎

- So φ₀ and α₀ are the only free data at finite D, and the momentum constraint adds no condition on them.
- The series converge near s = 0 when φ₀ and e^τα₀ are bounded and analytic in a strip around the real τ axis
  ([A_series_convergence.md](A_series_convergence.md), *proved*), and the solution is smooth at the center.
- In Lean (rows 172 to 176) the data φ₀ = cos τ, α₀ = e^(−τ) at e = 1/2 give a background with matter, κ ≠ 0, on which
  the proposition above on the modes holds.
- *Not shown*: convergence, and which data give a solution that is regular at the center.

## 6. Checks (from `solver/inner_conv`)

    mode_shift_check.py                                 exit 0;  --mutate=sign | gauge | coef exit 1
    mode_shift_check.py converse                        exit 0;  --mutate=drift | metric exit 1
    mode_shift_check.py modes --states=DIR              exit 0;  --mutate=rate exit 1

    solver/newmath/mode_reaction_check.py               exit 0;  --mutate=sign | gauge | coef | mom exit 1
