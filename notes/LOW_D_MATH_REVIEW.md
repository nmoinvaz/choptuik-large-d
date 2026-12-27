# LOW_D_MATH_REVIEW: an independent review of log_colloc.py and its rows (#1326)

Reviews [LOW_D_MATH.md](LOW_D_MATH.md), 2026-12-27. Script: `solver/inner_conv/review_log_colloc.py`. Tables:
`solver/inner_conv/data/review_log_colloc_resid.csv` and `solver/inner_conv/data/review_log_colloc_runs.csv`.
*Numerical evidence* throughout, except the symbolic checks of section 1 (*checked symbolically*).

**Verdict.** No fault was found that moves a period by more than its stated `error`. Wrong: nothing. Unproven: the D 7 error
and the two rows with no state here (D 10, and D 12 in its own map). Wording: six points, below.

| D | period | stated error | what I found | verdict |
|---|---|---|---|---|
| 12 | 3.881116805972 | 3.4e-10 | series 3.881116805639 (M 57, J 800) and the plain-map N 76 state 3.881116805629: row +3.3e-10 | right, with no margin |
| 10 | 4.588931518346 | 6.8e-10 | series -3.1e-10 (series error 8e-8); no state here | consistent, not reproduced |
| 8.5 | 5.447632836344 | 5.7e-9 | 6 solves in N, 5 in M: limit 5.44763283632 (±3e-11), row +2.7e-11 | right, bound 200 times too large |
| 8 | 5.843296296477 | 9.7e-9 | no solve; tail law (section 6): left over about 3e-10 | right |
| 7.5 | 6.321292761727 | 1.5e-8 | no solve; left over about 1e-9 (N: 5e-11, M: 6e-10 to 1.5e-9) | right |
| 7 | 6.908310122774 | 1.6e-7 | my (73,148): row -1.5e-7; N steps shrink by 0.1; (81,164) does not fit in 6 GB | unproven, consistent |

## 1. The equations (`eqs`, exit 0; 11 checks)

- **The four equations of the docstring equal those of proof/A_all.md section 1** for general n, in sympy: Y, Z (times u),
  E and c identically, with $`2Tc = cuE`$. $`E = F/(1 - e_1 u F)`$ turns the E equation into the linear one for F.
  `--mutate=e` (e doubled in one equation) exits 1.
- **The change of variables** $`u = U H(U,\theta)`$ gives $`\partial_u = (H + U H_U)^{-1}\partial_U`$ and
  $`\partial_\theta|_u = \partial_\theta - U H_\theta (H + U H_U)^{-1} \partial_U`$ for any H (tested on a function of u and θ).
  In the code's form $`\delta = \rho U \partial_U`$, $`\rho = H/(H + UH_U)`$, $`\partial_\theta|_u = \partial_\theta - \tau\delta`$,
  $`\tau = H_\theta/H`$, $`du/dU = H/\rho`$. The code's `Ht = h (a1 l1t + beta2 gt)` is $`H_\theta`$ for
  $`H = h_0 + \beta (h - h_0) + \beta_2 \gamma h`$. The shape functions of `n1` and `1` match sympy derivatives (1.5e-19).
  `--mutate=hprime` (no h' in $`\partial_\theta|_u`$) exits 1.
- **Which errors the steps in M and N cannot show.** Any error in the residual that the Jacobian shares: the
  $`\tau`$ term, ρ, γ', the 2 in $`2Y_u`$, the cone equation, the dimension. Each gives a smooth solution of another
  problem. The program's `check` compares the Jacobian with differences of its own residual (exit 0 here, 1 with
  `--mutate=jac`), so it cannot see them either. Section 3 sees them (8 planted faults).

## 2. My residual, off the grid (`resid`, exit 0 on all seven states)

The state is read as Chebyshev series in x = ln(1 + U/u0)/S and harmonics in θ, on Gauss-Legendre points (1.8 times the
points, different family) and angles off the program's lattice (2.2 times, shifted by a half step). E and c are solved
there by collocation with float64 LU refined in longdouble, c by the Legendre series. The program's own residual at the
stored states is 3.5e-24 (D 12) and 1.5e-21 (D 7.5): converged.

| state | in band r1 | in band r2 | cone, in band | E eq. | c eq. | out of band r2 | constraint K |
|---|---|---|---|---|---|---|---|
| D 12 s4, M 57 N 76 (map 1) | 9e-15 | 4e-12 | 1e-13 | 3e-13 | 1e-15 | 2e-8 | 4e-12 |
| D 10 s5, M 57 N 112 | 2e-13 | 2e-11 | 1.3e-10 | 1e-12 | 3e-15 | 1e-5 | 3e-9 |
| D 8.5 s4, M 65 N 116 | 2e-13 | 1e-11 | 8e-12 | 1e-12 | 3e-15 | 9e-7 | 2e-10 |
| D 8 s4, M 65 N 124 | 3e-13 | 4e-11 | 3.5e-11 | 1e-12 | 3e-15 | 4e-6 | 1e-9 |
| D 7.5 s4, M 73 N 132 and N 148 | 4e-13 | 5e-11 | 1.5e-11 | 2e-13 | 2e-15 | 2e-6 | 5e-10 |
| D 6 s3, M 57 N 124 | 1e-13 | 3e-11 | 3.4e-9 | 8e-13 | 3e-15 | 3e-4 | 1e-7 |

- **The equations in the code are the equations of the note**, to the digits the program solves them. In mpmath (40
  digits, `center`) my Z row at the center node is 1.46e-21 at D 7.5 and 7.3e-21 at D 8.5: the program's own value there.
  The longdouble value at that end is 1e-11 only, since the radial derivative of the series has weight N².
- **Out of band** (harmonics above M) is the truncation in θ: 2e-8 to 3e-4, by far the largest part, and not in the
  program's equations. It sets the step in M.
- **The cone equation has an in-band residual of 1e-11 to 3e-9 that is the same at N 132 and N 148.** It is the
  aliasing of the quadrature with G = 2M points for the exponential of ln h, not a radial error. Largest for solution 3 at D 6.
- **The residual does not bound the period.** The N 92 state at D 8.5 is 7.4e-8 off in period and its in-band residual is
  1e-11, as for N 116. So the period error is at least 7e3 times the residual here: it sits in the weak directions of the
  Jacobian. A planted period shift of 1e-7 gives a residual of 6e-7 (section 7), so the residual does fix the period when
  the fields are exact (to 2e-12). The bounds below come from the series in M and N, not from the residual.

## 3. The constraint the solver does not impose

The momentum constraint $`K = w\,\partial_\theta|_u b + 2\,\delta b - e\,b\,u\,c\,YZ`$, $`b = 1 + e_1 uE`$ (the defect of
`R_tr - 2n phi_t phi_r`, from einstein_check.py), is zero for solutions that are regular at the center, since
$`T(u^{(n-1)/2} c K/b) = 0`$. At the six stored states of solutions 3 to 5 it is 4e-12 (D 12) to 1e-7 (solution 3 at D 6)
against terms of 0.1 to 0.6, and equal to the digit at N 132 and N 148. So it measures the truncation in θ and has no
radial part, and no piece grows like $`u^{-(n-1)/2}`$ at the center.

## 4. The light cone

- **Counting.** Unknowns and equations are both 4K(N + 1) + 2K + 2 (K = (M + 1)/2): 8992, 14560, 19760, 22128, 13168,
  15512, 16568 for the seven states. Both equations at every point close the center (regular singular point) and the
  outer end (all characteristics leave); the cone has no condition and the polynomial's smoothness supplies it.
- **Exponent.** Near U = 1 the slow mode $`A = Y + \sqrt{eu}\,Z`$ obeys $`w A' + (p\,\rho U q_U + \nu) A = 0`$, with
  $`\nu = 1 - cn/2x - cxE/n`$ at the cone and q the slow speed. Periodicity gives p = -mean ν / mean ρ U q_U.
  It gives 12.33, 13.01, 9.88, 9.51, 9.12, 5.87 for D 12, 10 (s5), 8.5, 8, 7.5, 6 (s3), the note's 12.3, 13.0, 9.1, 5.9.
  For `n1` the rate ρ U q_U is the same at every angle to 1e-5, as the note says.
- **What stays excluded.** Nothing in the equations: a polynomial of degree 60 approximates $`(U-1)_+^{9}`$ to 1e-17.
  In 40 digits the Chebyshev coefficients of Y and Z fall geometrically to 1e-29 with no algebraic floor. A fit of
  $`\alpha (U-1)_+^p`$ to the last quarter gives α ≤ 2e-8 in the units of U - 1, that is at most 4e-13 at U = 1.3
  (D 8.5, 8, 7.5). A planted part of 1e-3 (`irregular`) is [to be filled].

## 5. The outer end (`ends`)

The speeds are $`dU/d\theta = \rho U (2(1 \mp c/x) - w\tau)/w`$ on the slow and fast characteristics. At U = 1.3 the slow
one is 0.052 to 0.074 and the fast one 1.18 to 1.26 at every angle for all six states with `n1`; at the cone the slow speed
is 1e-10 (2e-8 at D 6). The D 12 state stored here is the plain map: its slow speed is -0.047 at some angles, so data
enter there. The program's `leave` agrees with mine to 7e-6 (it takes the minimum on 130 angles, mine on 287).
`--mutate=flip` exits 1. The D 12 row is in map `n1`; [D 12 reproduction to be filled].

## 6. Independent values and error bars

- **Solution 3 at D 6:** 6.694770371217 here, RT table 6.694770372137 (error 1.7e-7): -9.2e-10. A different formulation.
- **Solution 4:** the series (conv_v) solves the same equations in another basis, so it tests the numerics and not the
  equations. D 12: -2.8e-8 (the stale series row; with J 800, +3.3e-10). D 10: -3.1e-10. D 8.5: +9.2e-10. D 8: +7.7e-9.
  These are inside the series' own errors (8e-8, 6.6e-8, 2e-6). D 7.5 and D 7 have no second method.
- **D 8.5, M 65, N = 92 to 132 (`runs`):** steps +6.5e-8, +7.5e-9, +8.2e-10, then ±3e-11 (Newton's tolerance).
  M 41 to 73 at N 132: steps +2.2e-5, +5.7e-8, -1.6e-9, -6.5e-11. Both fall geometrically, by 0.11 and 0.03 to 0.04 per +8.
  The row is 2.7e-11 from the limit; its error is 5.7e-9.
- **The N error follows the radial tail.** The 40-digit coefficient at k = N is 1e-22, 1.2e-24, 2e-26, 6e-28 for
  N 92 to 116, and the error is 7e3 times its square root (7.4e-8, 8.4e-9, 8.1e-10). The same law gives 2.9e-9 for the
  step N 132 to 148 at D 7.5 (tail 1.7e-25), seen 2.45e-9. It leaves 3e-10 at D 8 and 5e-11 at D 7.5.
- **The M error follows the harmonics.** The top harmonics fall by 0.06 to 0.07 (D 8.5) and 0.09 to 0.1 (D 7.5) per +8, and
  the step falls by 0.4 to 0.6 of that. The remainder is about 0.04 to 0.1 of the last M step.
- **D 12:** the row's N step (3.4e-10) is its whole error: the `n1` map at N 84 is farther from the series than the plain
  map at N 76. The bound is sharp. [D 12 reproduction to be filled]
- **D 7, uend 1.3:** M 65: N 132, 140, 148 = 6.9083033076, 6.9083111861, 6.9083104228 (steps +7.9e-6, -7.6e-7). N 148:
  M 57, 65, 73 = 6.9083172184, 6.9083104228, 6.9083102768 (steps -6.8e-6, -1.46e-7, ratio 0.02). The row is 1.5e-7 below
  my (73,148), as the N steps 148 to 164 would give (ratio 0.1 to 0.2 leaves 1e-8 to 4e-8). But the author's (73,148) at
  uend 1.2 is 2.0e-7 below mine at 1.3: the period depends on uend at this size, so the row's 1.6e-7 holds only if
  N 164 and M 81 have removed that. The (81,164) solve does not fit in 6 GB: unproven.

## 7. Planted faults (`faults`, exit 0; each mutated run exits 1)

On D 8.5 at tolerance 1e-9 (unmutated worst in-band residual 1e-11):

| fault | in-band residual |
|---|---|
| no $`\tau`$ term | 0.71 |
| h' = 0 (also in the cone equation) | 0.71 |
| ρ = 1 | 1.5 |
| D + 1e-6 | 3.1e-6 |
| one harmonic of Y + 1e-6 | 2.8e-5 |
| period + 1e-7 | 6.1e-7 |
| e₁ = 1/n | 2.8 |
| $`Y_u`$ without the 2 | 32 |

## Wording and what is not done

1. "Error" is the larger last step, not a bound: 200 times too large at D 8.5, equal to the error at D 12.
2. "All characteristics leave at uend" holds for `n1` only (section 5).
3. LOW_D_MATH.md prints D 7 as 6.908310122775; the CSV has ...774.
4. A row asks for a start 1e-5 off; the D 12 row's start is 1.7e-6 off (marked (*)).
5. "Radial error is the tail times N^p": the error is 7e3 times the square root of the tail (section 6).
6. (73,132) at D 7.25 stops with "too little precision" (8e-20 against a margin of 8e-20): D 7 sits at the edge of double-double.

Not done: solutions 1 and 2 (no start state here); the D 10 and D 7 rows (no state; (81,164) over 6 GB); a bound of the
period from the residual (section 2).
