# A_all_modes_shift: at D = ∞ a mode of the solution is a mode of a test field, two units up (#361, #1330)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/inner_conv/mode_shift_check.py`. Not reviewed.

**Verdict.** Let φ be an echoing solution at D = ∞. Take a second scalar field too weak to bend the spacetime, a test
field, and let one of its modes grow at the rate λ. Then the solution itself has a spherical mode that grows at the rate
λ + 2, and every spherical mode arises this way, apart from the rates 1 and 2 (mod iω). This is *proved* below.

Two things follow. The growing modes of a solution can be counted from a linear equation on a fixed background, with no
perturbed metric. And a gravitational wave of angular number l changes at the rate λ − 2 − l, with λ a spherical rate
([A_all_modes_tensor.md](A_all_modes_tensor.md), Proposition 1).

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

**The converse.** Let (δφ, g) be a mode of rate λ, a power series in s, with λ ≢ 1 and λ ≢ 2 (mod iω).

1. At s = 0 solve Df + κa = δφ, Da + σκf = g for (f, a) with the mode's scaling, the power λ − 1. The homogeneous
   solutions are the two components of a constant vector in the moving frame. They are functions of the echo's phase
   alone, of power 0, so for λ ≢ 1 there is exactly one solution.
2. Continue f and a in s by f_s = D²f − σκ²f and the equation of a. By the proposition's computation, which used only
   these two equations, Df + κa and Da + σκf solve the linearized equations. They equal (δφ, g) at s = 0. The
   linearized equations give every power of s from the one before, so they are equal.
3. At s = 0 let u be the integral of f along proper time with the power λ − 2. It is unique unless a constant has that
   power, which is λ ≡ 2. Continue it by u_s = D²u. Then Du obeys the equation of f with the same start, so Du = f. ∎

**The three known rates.** The field φ itself is a test field of rate 0 and gives λ = 2, the mode with γ = 1/2: a shift
of s. The two coordinates of the curve in its plane are test fields of rate −1 and give the shift of t, λ = 1. The shift
of ln(−t) is λ = 0.

## 2. The numbers

`mode_shift_check.py modes` compares the spherical modes of `data/modes_by_solution.csv` with the eigenvalues of
`mode_tensor.py`'s test-field operator (*numerical evidence*). The two programs share only the background's equations.

| solution | spherical mode | distance of a test-field eigenvalue from it, minus 2 |
|---|---|---|
| 1 | 2 | 1.5×10⁻¹¹ |
| 1 | −1.27005799 ± 3.41580898i | 4×10⁻⁵ |
| 2 | 2.20697649 ± 1.18738188i | 1.3×10⁻⁸ |

## 3. Gravitational waves on the higher solutions

A tensor mode of angular number l ≥ 2 has the rate λ − 2 − l. The spherical rates are those of
`data/modes_by_solution.csv`; the last column is for l = 2, the slowest to decay.

| solution | fastest spherical rate | its test field | gravitational wave, l = 2 |
|---|---|---|---|
| 1 | 2 | 0 | −2 |
| 2 | 2.2070 | 0.2070 | −1.7930 |
| 3 | 2.7578 | 0.7578 | −1.2422 |
| 4 | 3.2904 | 1.2904 | −0.7096 |
| 5 | 3.8145 | 1.8145 | −0.1855 |

- **Solution 1** (*certified*, from the count of its spherical modes in [A_all_modes.md](A_all_modes.md)).
  Those right of −0.1 are 0, 1 and 2, none right of 2. So at D = ∞ no wave of angular number l has a rate right of −l.
- **Solutions 1 to 5** (*numerical evidence*): every gravitational wave decays at D = ∞.
- **Forecast for solution 6**, written before its modes are known: the fastest rates rise by 0.551, 0.533 and 0.524, so
  solution 6 should have one near 4.33. The wave with l = 2 would then grow, at a rate near 0.33. A fastest rate below
  4 breaks the forecast.

## 4. What is not shown

- Nothing here holds at finite D, where the equations for the metric carry terms in 1/n.
- The converse is about power series in s. That the series of u converges where the mode's does is not examined.
- The proposition is about modes on the series' own domain. That every smooth mode is among them is
  [A_all_modes_disc.md](A_all_modes_disc.md)'s result for the spherical modes of solution 1.
- Whether the count 1, 3, 5, 7, 9 follows from the heat equation is open. It is now a question about one linear
  equation.

## 5. Checks (from `solver/inner_conv`)

    mode_shift_check.py                                 exit 0;  --mutate=sign | gauge | coef exit 1
    mode_shift_check.py modes --states=DIR              exit 0;  --mutate=rate exit 1
