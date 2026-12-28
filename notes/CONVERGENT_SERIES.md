# The echoing solution as a convergent series at the center (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in
[AGENTS.md](../AGENTS.md). Everything in sections 2 and 3 is *numerical evidence*, section 4 is an argument and not a
proof. Section 4 has been read against a second, blind implementation, which finds it sound with repairs
([series_second.md](../proof/series_second.md), section 6, itself not reviewed); the repairs are made below. The
all-harmonics certificate it asks for is [A_all.md](../proof/A_all.md). Code: `solver/inner_conv/conv.py`,
`conv_v.py`. Table: `solver/inner_conv/data/conv_solutions.csv`.

## 1. The idea

The certified theorems keep M harmonics and ask that the Stokes multipliers $`S_\nu`$ vanish. Every harmonic brings its
own multiplier, with a weight e^{π|ν|ω/2} that grows faster than the harmonics decay
([P6_scope.md](P6_scope.md), inequality (★)).

The same condition can be asked without any multiplier. At D = ∞ the solution has a formal power series at the center.
For a general F(θ) and ω its terms grow like factorials. When every multiplier vanishes nothing is left to make them
grow, and the series should converge. So **the unknowns are all the coefficients of the series together with ω, and the
condition is that the coefficients go to zero.**

**Equations.** With n = D − 2, x = √n ξ, y = p − m, p + m = σ/√n, η = (n−1)(b−1) and L = ξ∂_ξ + ω∂_θ, the equations at
the top of [LARGE_D.md](../LARGE_D.md) become, with no approximation,

```math
\xi L y = c\,\sigma + \tfrac{c}{n}\big(\xi\sigma_\xi + (\eta-1)\sigma\big), \qquad
\xi L \sigma = c\,\xi y_\xi + c\,(\eta-1)\,y, \qquad \xi c_\xi = c\,\eta,
```
```math
\eta + \tfrac{1}{n-1}\,\xi\eta_\xi = P + \tfrac{1}{n-1}\,\eta\,(P-\eta), \qquad P = \tfrac12\big(y^2 + \sigma^2/n\big).
```

At 1/n = 0 they are the inner problem of [PROOF.md](../PROOF.md). Put y = Σ D_j ξ^{2j+1}, σ = Σ S_j ξ^{2j+2},
c = Σ G_j ξ^{2j}, u = ξ². The gauge is c = 1 at the center, which does not change Δ.

**Read forward,** the equations give D_{j+1} from D_0, …, D_j: the formal series, which grows.

**Read backward,** they give D_j from D_{j+1}, with a factor that is small for high powers and for high harmonics alike:

```math
D_{j,\mu} = \frac{2(j+1)\,D_{j+1,\mu}}{(2j+1+i\mu\omega)(2j+2+i\mu\omega)} + \dots
```

So the truncated system is closed from above, D_{J+1} = 0, and solved by Newton's method for all D_{j,μ} (j ≤ J,
|μ| ≤ M) and ω at once. High harmonics help convergence here, where in (★) they hurt.

**Finite dimension.** The past light cone lies at u_h(θ) = x_h(θ)²/n, with x_h the periodic solution of ωx′ = x − c
(at D = 45 the mean of x_h is 1.084). A regular solution always has a series at the
center. The extra demand is that it converges beyond the light cone, up to a fixed u = ρ > 1/n, which is analyticity at
the light cone. The method therefore needs 1/n below the radius of convergence.

## 2. Checks against known values

All in float64, `python3 conv.py zero ...` and `conv.py go ...`, a few seconds each on one cloud machine.

| case | this method | known | difference |
|---|---|---|---|
| M = 1 zero, ω/ω∞ | 0.7769940136 | 0.7769940136 (*certified*) | 1×10⁻¹¹ |
| first solution, M = 7, A | 2.7192377412 | 2.7192377412 (multiprecision) | 4×10⁻¹¹ |
| second solution, M = 3, A | 3.7705945806 | 3.7705945805 (*certified*) | 6×10⁻¹¹ |
| second solution, M = 9, ω/ω∞ | 1.0989768109 | 1.0989768110 (multiprecision) | 6×10⁻¹¹ |
| third solution, M = 7, A (J = 64, not converged in J) | 4.3591215051 | 4.3591215184 | 1×10⁻⁸ |
| **Δ at D = ∞, M = 21** | **1.6438937451253** | 1.6438937451254 (20 full solves, D = 250 to 8000) | below 10⁻¹³ |

At D = ∞ the period settles as harmonics are added: 1.6438937448506 (M = 13), 1.6438937451384 (15), 1.6438937451250
(17), 1.6438937451253 (21).

At finite D with M = 13:

| D | Δ, this method | Δ, direct solve | difference |
|---|---|---|---|
| 100000 | 1.6439974948659 | 1.6439974951401 | −2.7×10⁻¹⁰ |
| 10000 | 1.6449309894807 | 1.6449309897503 | −2.7×10⁻¹⁰ |
| 1000 | 1.6542408539280 | 1.6542408541459 | −2.2×10⁻¹⁰ |
| 250 | 1.6849552059860 | 1.6849552059416 | 4×10⁻¹¹ |
| 100 | 1.7450264854007 | 1.7450264844328 | 1.0×10⁻⁹ |

The differences have the size of the harmonics left out at M = 13 (2.7×10⁻¹⁰ at D = ∞).

**Controls.** `conv.py check` passes in 4 s. Each of three planted errors makes it fail: a dropped quasilinear term
(`--mutate=quasi`), a dropped 1/n term (`--mutate=kinetic`) and a wrong entry of the Jacobian (`--mutate=jac`).

## 3. Where it stops

- **Low D, series in u.** The nearest singularities lie at |u| = 0.09 to 0.10, about 127° away from the positive axis
  (three-term fits of the coefficients, D = 100 to 28). The light cone moves out to u = 0.036 to 0.060 at D = 30, and
  the number of powers needed grows fast: at D = 30, M = 9, the period moves from 1.96536 (J = 70) to 1.96496 (J = 84).
  At D = 27 with J = 80 Newton ends at a small residual on a wrong period, and the residual does not show it. The
  failure at D = 27 is that of M = 9, not of the radius of convergence: with M = 15 at J = 80 the value is 2.0006 and
  the wall is at D about 26 (series_second.md 5.2).
- **Low D, series in v = u/(u + a).** This variable maps 0 ≤ u < ∞ onto 0 ≤ v < 1, and a ≤ −2 Re u_* keeps the
  singularities outside |v| = 1, so the light cone is always inside. `conv_v.py` solves the same equations in it (cut
  differently at a finite M: at D = ∞ and M = 9 Δ differs by 3×10⁻⁷), with the coefficients of both fields as unknowns.
  At D = 12 it gives 2.389188591 (M = 13, J = 80) against the stored 2.389188554, and at D = 10 2.521085 (M = 9, J =
  110) against 2.521079.
- **Higher solutions.** The radius in u falls as the amplitude A grows: 0.07 for the first solution, 0.049 for the
  second, 0.036 for the third. More powers J are needed, about 2/ρ.
- **Low D, higher solutions in v.** The same series in v, at M = 41, reaches D 8.8 for the third solution and D 12 for
  the fourth (`hp/data/points_series_low.csv` and `points_series_s4low.csv`, with
  [THIRD_SOLUTION_LOW.md](THIRD_SOLUTION_LOW.md) and [FOURTH_SOLUTION_LOW.md](FOURTH_SOLUTION_LOW.md)). The powers
  needed rise from 210 at D 22 to 940 at D 8.8 (third) and from 240 at D 30 to 600 at D 12 (fourth). The quoted error
  there is 1.6×10⁻⁸ and 8.9×10⁻⁷, the larger of the last change by M and by J: an estimate, not a bound.
- **Precision.** The scaled system has singular values near e^{−1/(2ρ)}, so ρ should be close to the radius.

## 4. What it could prove, and what is missing

**At D = ∞ (all harmonics).** Work in the space of coefficients with norm Σ |D_{j,μ}| ρ^j e^{s|μ|}. The backward map is
not compact there as written: the diagonal gains 1/|2j+1+iμω|, but the c-terms are bounded multiplications, and its
tail tends to the norm of the multiplier c⁻¹ − 1 (0.22, 0.54 and 1.18 at ρ = 0.02, 0.035 and 0.05, M = 7), not to 0
(series_second.md 6.1). What holds is that this tail is below 1/2 for ρ ≲ 0.03 and a block j ≥ j* (j* ≈ 100 at ρ =
0.02), and that the pair (a, s), with s kept and the weight (ρ(2j + 2))^(−1/2) on it, is compact with the bound
‖c‖_ρ/√(ρ(2j′ + 1)) (6.2). Either is enough for a Newton-Kantorovich argument with a finite block and explicit tail
bounds, which gives a solution with every harmonic, with no Stokes multiplier and without Braaksma's theorem: that
argument is carried out, with interval arithmetic, in A_all.md.

**At finite n.** The 1/n terms gain one power of j and the diagonal loses one, so they change the map by a bounded
amount of order 1/(nρ), with a constant of about 2.3 (2.3 ε/ρ, ε = 1/n, measured at M = 15, J = 46, ρ = 0.035:
series_second.md 6.3), although they look singular in the differential equation. The solution at D = ∞ would then
continue to every large n by the implicit function theorem, with |Δ(D) − Δ∞| ≤ C/n. The threshold would be set by ρ, not
by exponentials, and small steps in 1/n could carry it down to dimensions that are computed directly.

**Not shown yet.**

1. The bounds. They are no longer missing: [A_all.md](../proof/A_all.md) encloses them in ball arithmetic and certifies
   the solution at D = ∞ and at finite D (sections 5 to 7 there), with the tail in μ, which falls only like 1/(2ρωμ)
   times the norm of c, as part of the bounds.
2. That the solution found this way is the one the numerical family converges to. The table is evidence for it.
3. The converse and uniqueness: a solution whose radius shrinks to zero as n grows is not excluded.
4. An independent review of the equations in section 1 and a second implementation.
5. The closest prior work is Reiterer and Trubowitz's proof at D = 4, read in full and set against this note line by
   line in the addendum of 2026-12-24 in [LIT_REVIEW.md](LIT_REVIEW.md) (R1). Nothing here is claimed to be new.

## 5. A table from D = 1000 to where it stops

`solver/inner_conv/conv_table.py` solves each D in v = u/(u + a) over a ladder: M = 9 to 17 at J = 80 powers, then
J = 120 and 170 at M = 17. The quoted error is the larger of the last change by M and by J. It is an estimate from the
ladder, not an enclosure. Table: `solver/inner_conv/data/conv_table.csv`. All of it is *numerical evidence*.

| solution | D | quoted error at most | difference from the full solve at most |
|---|---|---|---|
| first | 1000 to 30 | 1×10⁻¹⁰ | 2.4×10⁻¹² |
| first | 24 to 10 | 4.3×10⁻¹⁰ | 9.2×10⁻¹² |
| first | 9 | 3.1×10⁻⁹ | 9.0×10⁻¹² |
| first | 8 | 5.8×10⁻⁷ | 2.6×10⁻⁹ |
| first | 7 | 2.7×10⁻⁴ | 6.0×10⁻⁷ |
| first | 6.5 | 2.1×10⁻³ | 6.2×10⁻⁵ |
| second | 100 to 36 | 7.0×10⁻⁷ | 5.7×10⁻⁸ |
| second | 30 to 12 | 1.5×10⁻⁵ | no full solve |

No difference is above 3 times its quoted error. M sets the error of the first solution down to D = 10, J from D = 9
down, and M that of the second everywhere. The second solution's full solves end at D = 36.

**Where it stops (first solution).** The powers J fail first. Below D = 6.5 a singularity comes close to |v| = 1: the
radius in v is 1.01 to 1.06 (column `radius`), and J = 200 is too few.

| D | a | M, J | difference from the full solve |
|---|---|---|---|
| 6.25 | 0.08 | 13, 200 | 5.5×10⁻⁵ |
| 6 | 0.08 | 13, 200 | −1.3×10⁻³ |
| 6 | 0.06 | 11, 200 | −4.0×10⁻⁵ |
| 5.75 | 0.06 | 11, 200 | −3.9×10⁻⁴ |
| 5.5 | 0.06 | 11, 200 | 1.7×10⁻² |

A smaller a gets further down, so the limit depends on a. At D = 5.5 no ladder settles and some points do not converge.

- Harmonics do not fail first: at D = 6.5 the change by M is 1.7×10⁻⁵, against 2.1×10⁻³ by J.
- Float64 does not: at D = 12 and 6.5, 300-bit solves (`conv_vmp.py`) differ by less than 5×10⁻¹⁴.
- Memory did not run out.
- `data/conv_solutions.csv` ends at D = 35: with M = 9 and the variable u, D = 30 is off by 4×10⁻⁴ and D = 27 and 24 end
  on a wrong period.

`conv_v.newton` returns once the step in ω is small, which can leave a large residual, so the table script repeats it.
`python3 conv_table.py check`, run in `solver/inner_conv`, recomputes three rows; with `--mutate=e` it must fail.

## 6. Solutions 6, 7 and 8 (#1326)

**Verdict.** At D = 74 the sixth, seventh and eighth solutions each solve the series equations, *numerical evidence*.
The rows, with their spreads, are in `data/conv_weak2.csv`; none is settled to 10⁻⁵ in M there. Solves with 41 to 57
harmonics have since settled all three, and the ninth, from D = 56 to infinity ([ECHO_LADDER.md](ECHO_LADDER.md) section
1.1, `data/nodes_seven.csv`, `nodes_eight.csv`, `nodes_nine.csv`). The eighth agrees over three map parameters once J is
large enough, and from a second start. A state has M, J and a map parameter a, with v = u/(u + a) and u = ξ².

**D = 50 and 46.** Each value was reached from the D = 56 node by solves at D = 53, 50, 48 and 46. It was then solved at
two M, two J and a second a. The polynomial through the 12 nodes, carried below its range, was the check of the branch.

| solution, D | Δ | M | J | step in M | step in J | step in a | the polynomial carried down |
|---|---|---|---|---|---|---|---|
| 8, 50 | 1.918980607575 | 57 | 340 | 6.4e-9 | 1.1e-17 | 5.3e-23 | 1.918980687 |
| 8, 46 | 1.997465128174 | 57 | 340 | 1.5e-8 | 1.2e-13 | 2.5e-18 | 1.997466524 |
| 9, 50 | 1.948220176121 | 65 | 340 | 1.2e-10 | 1.2e-11 | 1.1e-15 | 1.948220343 |
| 9, 46 | 2.033855911566 | 65 | 340 | 6.5e-10 | 2.5e-8 | 6.4e-12 | 2.033858644 |

A walk of solution 9 at M = 25, J = 210 gives 1.945063 at D = 50 and 2.160575 at D = 46. Its bend below D = 50 is from
too few powers. Do not use that walk below D = 56.

**First solves.** The sixth: deflated Newton (Farrell, Birkisson and Funke, SIAM J. Sci. Comput. 37 (2015) A2026) from a
blend of lower solutions. The seventh: the fields of a full solve, and again a blend of the third to sixth with no full
solve (Δ 1.69771752 against 1.69771749 at D 66, M 17, J 130). The eighth: a blend of the third to seventh at D 74.

**Two weak directions.** Two singular values of the column-scaled Jacobian are far below the rest, at M 17, J 130:
4×10⁻⁸ and 2×10⁻⁷ (sixth), 5×10⁻⁹ and 3×10⁻⁸ (seventh), 4×10⁻¹⁰ and 4×10⁻⁹ (eighth), with the next above 8×10⁻⁶.
Newton and least squares then stall at |R| 10⁻¹⁰ to 10⁻⁹ with Δ off by about 10⁻³. `weak2.py` reduces on the two
directions (Lyapunov and Schmidt, by bordering: H. B. Keller, TIFR Lectures 79, 1987, recorded in
[LIT_REVIEW.md](LIT_REVIEW.md)): solve R = U g with Vᵀ D (z − z₀) = t, then Newton in two numbers on g(t) = 0.
`python3 weak2.py check DIR` plants the sixth and seventh; with `--mutate=noouter` it must fail.

**|R| at the rounding floor is not enough.** Both of these have |R| below 10⁻¹³ and are not solutions:
- at a = 0.030, M 17, J 130 a second start of the eighth (a blend of the fifth to seventh) ends on Δ 1.65193312. At M 21
  the same start reaches the eighth, and at J = 150 that root leaves;
- at a = 0.025, J 130 the eighth continued in a ends on Δ 1.64594432 (M 17) and 1.64711017 (M 21).

`weak2.py jstep` takes one Newton step at J + 20 from the state padded with zeros and gives Δ's change, a linear
estimate of the cut in J. It gives −2.0×10⁻⁵ for the eighth at a = 0.030, J 130, which the J 150 solve confirms; −4×10⁻²
at a = 0.025, J 130; and below 10⁻⁷ for the sixth and seventh at a = 0.030.

**Tests of the eighth at D = 74:**

| test | a | M, J | Δ | jstep |
|---|---|---|---|---|
| first solve | 0.030 | 17, 130 | 1.63555820 | −2.0×10⁻⁵ |
| larger J | 0.030 | 17, 150 | 1.63553832 | +1.9×10⁻⁸ |
| smaller a, larger J | 0.025 | 17, 160 | 1.63553692 | +1.4×10⁻⁶ |
| larger a | 0.033 | 17, 130 | 1.63553815 | +1.9×10⁻⁷ |
| larger M | 0.030 | 21, 130 | 1.63557220 | |
| second start, never from a state of the eighth | 0.030 | 21, 130 | 1.63557220 | |
| larger M | 0.030 | 25, 130 | 1.63541282 | |
| larger M and J | 0.030 | 25, 150 | 1.63539217 | |

The eighth's center profile, at the same phase, is 4.6×10⁻² from the seventh's and 9.8×10⁻² from the sixth's, against at
most 3×10⁻⁴ between M 17 and 21.

**Spreads.** The largest step between consecutive M (17, 21, 25) is the largest of the three changes in each row at D
74: the sixth from M 17 to 21, the seventh and eighth from 21 to 25. These are spreads over sizes, not bounds.

**Other D.** `data/conv_ladder.csv` has the sixth at D 46 and 63 and the seventh at D 66, with changes under 10⁻⁵. Their
walks in D to D = ∞ at one size (M 17, J 130) are `data/conv_walk_sol6_M17_J130.csv` and `conv_walk_sol7_M17_J130.csv`:
there Δ = 1.16953 and 1.11937.

## 7. A ninth solution at D = 74 (#1326)

**Verdict.** At D = 74 a ninth echoing solution solves the series equations, *numerical evidence*: Δ = 1.640 and A =
6.341 at M = 25, J = 150, a = 0.030. It holds over J, over three map parameters and from a second start. Its period
moves far more with M than the eighth's: the steps from M 17 to 21 and from 21 to 25 are +5.5×10⁻³ and −5.6×10⁻⁴, so Δ
is quoted with a spread of 5.5×10⁻³.

**Forecast.** `ninth_forecast.py` puts A, ω and the center profile of solutions 3 to 8 in the laws of
`next_solution.py`, and was committed before any solve of the ninth (`data/conv_ninth_forecast.csv`). It gave A 6.33 to
6.34, Δ 1.639 to 1.645 and h3/A 0.184 to 0.185. The eighth, left out and predicted from the lower ones the same way, is
missed by up to 8×10⁻³ in A and 2×10⁻³ in Δ.

**How it was solved.** The start is the blend of solutions 4 to 8 in the law 1/(n + 1). Levenberg-Marquardt stalls on it
at |R| 3×10⁻⁶, and the reduction on two directions cannot solve its regular system there: the third singular direction
(3×10⁻⁶) is in the way. `ninth_start.py` borders three directions first (`weak2.py solve --k=3`), then two. At the root
the two smallest singular values are 4×10⁻¹¹ and 3×10⁻¹⁰. `conv_fast.py` is `conv_v.py`'s Jacobian about three times
faster; its `check` must pass and `--mutate=clip` must fail.

| test | a | M, J | Δ | A | jstep |
|---|---|---|---|---|---|
| first root | 0.030 | 17, 130 | 1.63901629 | 6.34409 | −4.3×10⁻³ |
| second start: solutions 5 to 8, law √n, no state of the ninth | 0.030 | 17, 130 | 1.63901629 | 6.34409 | |
| larger J | 0.030 | 17, 150 | 1.63485173 | 6.34817 | +5.0×10⁻⁶ |
| larger J | 0.030 | 17, 170 | 1.63485671 | 6.34817 | |
| smaller a, larger J | 0.028 | 17, 170 | 1.63485651 | 6.34817 | +2.1×10⁻⁷ |
| larger a | 0.033 | 17, 150 | 1.63485692 | 6.34817 | −2.1×10⁻⁷ |
| larger M | 0.030 | 21, 150 | 1.64037006 | 6.34105 | +5.4×10⁻⁶ |
| larger M | 0.030 | 25, 150 | 1.63980976 | 6.34132 | +5.6×10⁻⁶ |
J = 130, enough for the sixth and seventh, is short here by 4×10⁻³, which `jstep` had said; for the eighth the same
step is 2×10⁻⁵.

**Which solution it is.** `ninth_check.py` compares the center profile Y(0, θ) at the same phase with solutions 1 to
8 (`data/conv_ninth_check.csv`). The nearest is the eighth, at 0.26, against 4×10⁻⁴ for the ninth's own change from
M 21 to 25. Its first harmonic is the largest, so it is not a lower solution seen at a half or a third of its period.
The check fails with `--mutate=known` and `--mutate=parity`.

**What it does not have.** No second program and no full solve on a grid. It is solved at D = 74 and, at M = 17 only,
at D = 76 to 97, so those rows carry no error.

**What failed.**

- A second start from solutions 6 to 8 alone stalls at |R| 3×10⁻⁵ and the reduction refuses it.
- Padded with zeros to M = 21, the root leaves |R| at 25 and the reduction walks away from it. `ninth_lift.py` solves
  the new harmonics first.
- No solve of the ninth was tried at D = ∞ or at a D where the solutions lie farther apart.

**The eighth in D.** `ninth_walk.py` carries it from D = 74 by the same reduction to D = 76, 79, 83, 89, 97, 110 and
130, at M = 17 and then M = 21. The rows of both solutions are in `data/conv_ninth.csv`. `ninth_table.py` makes it from
the states of the raw-data folder `I1326-ninth-mm5`; the command with its state files is `scripts/table.sh` there.

## 8. Finite D by the recursion Newton (#1326)

Verdict: the recursion Newton, `solver/inner_conv/ladder`, solves conv_v.py's equations at any D and agrees with a full
grid solve to 1e-12 where both are converged. The numbers here are numerical evidence. They were made with the C++
programs that the crate replaced; the C++ files named in this section are those of 645e0ec79.

With n = D − 2, e = 1/n, e₁ = e/(1 − e), u = a v/(1 − v) and δ = u d/du, the terms that `ladder_newton.cpp` (D = ∞)
does not have are

```math
W = Z + e\,[(1+2\delta) Z + u E Z], \qquad Q = Y^2 + e\,u Z^2,
```

```math
E + 2 e_1 (1+\delta) E = Q/2 + e_1\, u E\,(Q/2 - E),
```

where W replaces Z on the right of the first equation. The linear system is still solved exactly by the recursion in the
power of v. E at power k holds Z below power k only, and Z at power k comes from the first equation divided by
1 + e (1 + 2k). `ladder_newton_n.cpp` uses fixed point and stops with exit 3 when a homogeneous part comes near its
integer bits; the `ladder_n.py` of that commit then takes a build with more (`-DIL=8`, `-DIL=12`).

| check | result |
|---|---|
| D = ∞ (solution 6), against `ladder_newton.cpp`, `-DIL=8` | the same file byte for byte |
| residual read by conv_v.py, 7 states (solutions 6 to 9, D 66 to 130, M 17 to 29) | at most 7.6e-14 |
| solution 7 at D 74 (M 25 J 130) and D 66 (M 29 J 130), against weak2.py | Δ differs by 1e-12 |
| solution 8 at D 74 (M 25 J 150), against weak2.py | Δ differs by 2.0e-10 |
| solution 1 at D 250, M 13 to 25, against the grid solve in `hp/data/delta_all.csv` | 1.684955205942, differs by less than 1e-12 |
| control: one 1/n term, −2e (k − 1) Z at power k − 1, with the wrong sign (`-DMUTATE`) | no solve at D 74 or 250 (residual 1.8e1 and 1.2e2, Δ 1.6944 at D 250); at D = 1e5 it solves, with residual 1.6e-2 |

The build does not stop at D = ∞ with the 384 integer bits of the default at every state: solution 6 needs `-DIL=8`
there, as `ladder_newton.cpp` does.

A solve takes a few Newton steps. One core of the Mac mini, loaded, needs 54 s at M 25 J 130, 76 s at M 25 J 150 and
93 s at M 29 J 130, two steps each.

The crate solves in fixed point of the same words and takes the next size (4 + 3, then 6 + 4) by itself. For the same
state and size it writes the bytes that the C++ wrote. One Newton step at D = ∞ (solution 6, M 49 J 210) on an empty M5
Pro at 4 threads, medians of 3 alternating runs (`acc_fx.sh` and `acc_fx.log` in the raw-data folder `I1336-mm5`):

| solver | wall time | against the C++ |
|---|---|---|
| the C++ of 645e0ec79 | 4.58 s | |
| the crate, fixed point (the default) | 5.02 s | +9.6 % |
| the crate, 320-bit floating point (`LADDER_NUM=big`) | 7.95 s | +73.6 % |

## 9. Points in D for solutions 5, 6 and 9 (#1326)

Verdict: `hp/data/points_series.csv` holds points made by the recursion Newton of section 8, each with a step in M and a
step in J. `ladder_series.py` makes them. These are numerical evidence.

A state is carried up in D from D = 74, and down from the D = ∞ state by a line in 1/n. For solutions 5 and 6 the two
walks give the same Δ to 1e-12 at D = 200 and 250.

**A state solved at too small a J looks solved.** Its equations hold to 1e-14 all the same. The walk of solution 9 down
from D = ∞ (map parameter a = 0.01516, J = 130) gave Δ = 1.253157 at D = 200, and the walk up from D = 74 (a = 0.03)
gave 1.256080. At J = 180 the first is 1.256080069746 too, so there is one state. At D = 250, J = 130 was off by 5.4e-6.
The sign is the size of the homogeneous part of the linear solve at the power J. At D = 74, M = 17, a part of 7e63 left
Δ off by 5e-6, 5e71 by 4e-9, and 5e75 by less than 1e-12. A row is written only after a second J, and only when the
growth there is at least 1e75.

**Convergence in M.**

| solution, D | M step | change of Δ |
|---|---|---|
| 5, 250 | 25 to 33 | −8.6e-8 |
| 5, 250 | 33 to 41 | +4.0e-11 |
| 9, 74 | 25 to 33 | +1.7e-4 |
| 9, 74 | 33 to 41 | −2.0e-5 |

**Extrapolation in M failed.** Wynn's epsilon algorithm on solution 9 at D = 74 (M = 17 to 33 in steps of 4,
`ladder_accel.py`) predicted 1.639990 with a spread of 1e-5 for M = 41. The value is 1.639969. No row is extrapolated.

**No tie for the high harmonics.** At fixed v ≤ 0.9 the harmonics fall by about 0.22 each. The coefficients of v^j at
j ≥ 40 do not: the ratios of neighbors run from 0.1 to 9.

**Solution 5 at D = 74 against the grid.** The series gives 1.643144249192 (M = 33, the same at J = 140 and 160). The
48-point grid state gives 1.643144088548, and its own step from M = 32 to 48 is 9.0e-8. The difference, 1.6e-7, is
outside that step. `series_to_grid.py compare` (branch `wip/i1326-series-to-grid`) finds the two apart at the center
(p1 by 9e-6 of 0.65) and together to 1e-8 toward the light cone. That grid state frees only the harmonics of p1 up to 5,
so the grid side is being solved again with more.

## 10. Solutions 8 and 9 as polynomials from D = 56 (#1326)

Verdict: solutions 8 and 9 each have one polynomial in 1/(D − 2) through 12 solves from D = 56 to ∞. The solves at the
held-out D = 60, 100 and 300 miss it by at most 7e-11 (solution 8) and 1.3e-10 (solution 9). One node shifted by 1e-6
shows as 1e-6 at a held-out D. These are numerical evidence. The rows are in `nodes_eight.csv` and `nodes_nine.csv`
under `solver/inner_conv/data`, and `hp/delta_nodes.py` reads them.

A step is the change of Δ from the next lower M or J, or to the second map parameter a + 0.002. Solution 8 has
a = 0.02957, and 0.0205 from D = 682 up. Solution 9 has a = 0.028.

**Solution 8.**

| D | Δ | M | J | step in M | step in J | step in a |
|---|---|---|---|---|---|---|
| 56 | 1.823763511309 | 49 | 300 | 4.9e-07 | 4.7e-16 | -1.1e-23 |
| 57.1163 | 1.808404739727 | 49 | 300 | 4.4e-07 | 1.0e-16 | -6.3e-25 |
| 60.6557 | 1.763676472064 | 49 | 300 | 3.0e-07 | 3.0e-19 | -3.4e-29 |
| 67.2623 | 1.693462211695 | 49 | 300 | 1.6e-07 | 1.7e-24 | +3.8e-35 |
| 78.3027 | 1.603732756780 | 49 | 250 | 6.4e-08 | 1.5e-22 | +2.3e-32 |
| 96.5449 | 1.501905562804 | 49 | 250 | 2.0e-08 | 2.3e-31 | +6.4e-44 |
| 127.92 | 1.396146337468 | 49 | 170 | 5.4e-09 | 2.0e-15 | +1.1e-28 |
| 186.746 | 1.294727381848 | 49 | 170 | 1.3e-09 | 3.7e-24 | +2.2e-40 |
| 314.917 | 1.205538857449 | 49 | 170 | 3.0e-10 | 3.4e-31 | -3.2e-54 |
| 682.33 | 1.135691845500 | 49 | 170 | 8.0e-11 | 9.7e-25 | -4.4e-47 |
| 2668.2 | 1.091075841296 | 49 | 170 | 3.1e-11 | 3.0e-28 | -4.6e-53 |
| ∞ | 1.075719255563 | 49 | 170 | 2.1e-11 | 1.5e-28 | -7.1e-55 |

**Solution 9.** The step in a was run at the four lowest nodes.

| D | Δ | M | J | step in M | step in J | step in a |
|---|---|---|---|---|---|---|
| 56 | 1.844514371073 | 57 | 300 | 7.2e-08 | 3.0e-10 | -1.9e-16 |
| 57.1163 | 1.827806161948 | 57 | 300 | 5.9e-08 | 2.6e-11 | -1.8e-17 |
| 60.6557 | 1.779180135260 | 57 | 300 | 3.3e-08 | 3.0e-13 | -5.6e-21 |
| 67.2623 | 1.702945408635 | 57 | 250 | 1.2e-08 | 7.1e-12 | -1.4e-17 |
| 78.3027 | 1.605701308900 | 57 | 250 | 3.1e-09 | 2.0e-16 | not run |
| 96.5449 | 1.495595535529 | 57 | 250 | 6.1e-10 | 5.3e-25 | not run |
| 127.92 | 1.381520586870 | 57 | 170 | 1.0e-10 | 1.3e-11 | not run |
| 186.746 | 1.272389299973 | 57 | 170 | 1.8e-11 | 3.4e-19 | not run |
| 314.917 | 1.176609753660 | 57 | 170 | 3.4e-12 | 7.8e-27 | not run |
| 682.33 | 1.101700624836 | 57 | 170 | 7.9e-13 | 1.6e-34 | not run |
| 2668.2 | 1.053881019648 | 57 | 170 | 2.7e-13 | 5.3e-39 | not run |
| ∞ | 1.037424503168 | 57 | 170 | 1.9e-13 | 3.8e-40 | not run |

**Two nodes of solution 9 were first solved on solution 10.** At D = 67.2623 and 78.3027 the first solves gave
Δ = 1.714629589 and 1.610103149. Their steps in M and J were small, so they solve the equations. The polynomial missed
its held-out D by up to 9e-4, and that was the only sign. The cause was the starting guess, made from states at M = 17,
J = 130, which are off between D = 66 and 100. The redone solves give 1.702945409 and 1.605701309.

The state at D = 78.3027, followed up in D at M = 25, J = 210, ends at D = ∞ on Δ = 1.003347. Solution 10 has
Δ = 1.00336 there. So the two states are solution 10. The count of sign changes of the center values does not tell
them apart: it is 1 for every state of solutions 8, 9 and 10 that was read.

`ladder_nodes.py` now refuses a solve that is off the walk's interpolation at its D by more than 2e-3 of the walk's
range of Δ. `--rows=FILE.csv` runs the same test on stored rows. It refuses the two states above (1.2e-2 and 4.5e-3
off) and takes all rows of solution 9 (at most 1.1e-3 off). At 1e-3 it would have refused the true node at D = 186.746.
