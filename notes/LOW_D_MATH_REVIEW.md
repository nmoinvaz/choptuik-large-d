# LOW_D_MATH_REVIEW: an independent review of log_colloc.py and its rows (#1326)

Reviews [LOW_D_MATH.md](LOW_D_MATH.md), 2026-12-27. Script: `solver/inner_conv/review_log_colloc.py`. Tables:
`solver/inner_conv/data/review_log_colloc_resid.csv`, `solver/inner_conv/data/review_log_colloc_runs.csv` (48 solves).
*Numerical evidence* throughout, except section 1 (*checked symbolically*).

**Verdict.** No fault was found that moves a period by more than its stated `error`. **Wrong: nothing.** Unproven: the D
7 error. The stated error of D 12 is too small for the program's own scatter. Wording: seven points at the end.

| D | period | stated | what I found | verdict |
|---|---|---|---|---|
| 12 | 3.881116805972 | 3.4e-10 | series 3.881116805639: row +3.3e-10. My 11 solves of the program span 1.4e-9 | right, no margin |
| 10 | 4.588931518346 | 6.8e-10 | my walk, (65,108): 4.5889315182681, row +7.8e-11; series -3.1e-10 | right, 9 times slack |
| 8.5 | 5.447632836344 | 5.7e-9 | 6 solves in N and 5 in M: limit 5.44763283632 ± 3e-11, row +2.4e-11 | right, 200 times |
| 8 | 5.843296296477 | 9.7e-9 | M 73, N 124: 5.8432962961648, row +3.1e-10; N 132 is +4.4e-10 above the row | right, 20 times |
| 7.5 | 6.321292761727 | 1.5e-8 | M steps at N 148: +1.3e-4, +3.3e-7, -8.5e-9; left about 3e-10 | right, 50 times |
| 7 | 6.908310122774 | 1.6e-7 | my (73,148): row -1.5e-7; (81,164) needs 8 GB | unproven, consistent |

## 1. The equations (`eqs`, exit 0, 11 checks)

- **The four equations of the docstring equal proof/A_all.md section 1** for general n (sympy): Y, Z (times u), E
  and c, with $`2Tc = cuE`$. $`E = F/(1 - e_1 u F)`$ turns the E equation into the linear one for F.
  `--mutate=e` (e doubled in one equation) exits 1.
- **The change of variables** $`u = UH(U,\theta)`$ gives $`\partial_u = (H + UH_U)^{-1}\partial_U`$ and
  $`\partial_\theta|_u = \partial_\theta - UH_\theta (H + UH_U)^{-1}\partial_U`$ for any H. The code's
  $`\delta = \rho U\partial_U`$, $`\rho = H/(H + UH_U)`$, $`\partial_\theta|_u = \partial_\theta - \tau\delta`$,
  $`\tau = H_\theta/H`$ and $`du/dU = H/\rho`$ are the same. Its `Ht = h (a1 l1t + beta2 gt)` is $`H_\theta`$ of
  $`H = h_0 + \beta (h - h_0) + \beta_2\gamma h`$, and the shape functions of `n1` and `1` match sympy's (1.5e-19).
  `--mutate=hprime` exits 1.
- **Errors that the steps in M and N cannot show:** any that the Jacobian shares with the residual: the τ term, ρ, γ',
  the 2 in $`2Y_u`$, the cone equation, the dimension. Each gives a smooth solution of another problem. The program's
  `check` (Jacobian against differences of its own residual: exit 0; 1 with `--mutate=jac`) cannot see them either.

## 2. My residual, off the grid (`resid`, exit 0 on all states)

Y and Z are Chebyshev series in x = ln(1 + U/u0)/S and harmonics in θ, read on Gauss-Legendre points (1.8 times the
points) and angles off the program's lattice (2.2 times as many). E is solved there by collocation, c by Legendre
series. The program's own residual at the stored states is 3.5e-24 (D 12), 1.5e-21 (D 7.5).

| state | r1 in band | r2 in band | cone in band | E eq. | c eq. | r2 out of band | K |
|---|---|---|---|---|---|---|---|
| D 12 s4, M 57 N 76 (map 1) | 9e-15 | 4e-12 | 1e-19 | 3e-13 | 1e-15 | 2e-8 | 4e-12 |
| D 10 s5, M 57 N 112 | 2e-13 | 2e-11 | 5e-19 | 1e-12 | 3e-15 | 1e-5 | 3e-9 |
| D 8.5 s4, M 65 N 116 | 2e-13 | 1e-11 | 5e-19 | 1e-12 | 3e-15 | 9e-7 | 2e-10 |
| D 8 s4, M 65 N 124 | 3e-13 | 4e-11 | 1e-18 | 1e-12 | 3e-15 | 4e-6 | 1e-9 |
| D 7.5 s4, M 73, N 132 and N 148 | 4e-13 | 5e-11 | 1e-18 | 2e-13 | 2e-15 | 2e-6 | 5e-10 |
| D 6 s3, M 57 N 124 | 1e-13 | 3e-11 | 2e-18 | 8e-13 | 3e-15 | 3e-4 | 1e-7 |

- **The equations in the code are the equations of the note,** to the digits the program solves them. In mpmath (40
  digits, `center`) my Z row at the center node is 1.46e-21 at D 7.5, the program's own value. The longdouble value
  there is only 1e-11, since the radial derivative of the series weighs N²: that sets the r2 column, at the first points
  by the center.
- **Out of band** (harmonics above M) is the truncation in θ: 2e-8 to 3e-4, far the largest part, and not in the
  program's equations. The in-band cone row is exact to 1e-18: no aliasing from G = 2M points shows.
- **The off-grid residual does not bound the period.** The N 92 state at D 8.5 is 7.4e-8 off, with an in-band
  residual of 1e-11, as at N 116. The program's Jacobian applied to my rows (`translate`) gives nonsense (+-1e1 to 1e4):
  longdouble rows of 1e-13 are amplified by 1e12 to 1e15. A period shifted by 1e-7 gives 6e-7, so the residual fixes
  the period at 2e-12 when the fields are exact. The bounds come from the series in M and N (section 6).

## 3. The constraint the solver does not impose

The momentum constraint $`K = w\,\partial_\theta|_u b + 2\,\delta b - e\,b\,u\,c\,YZ`$, $`b = 1 + e_1 uE`$ (the defect
of `R_tr - 2n phi_t phi_r`, as in einstein_check.py), obeys $`T(u^{(n-1)/2} cK/b) = 0`$, so it is zero for regular
solutions. At the stored states it is 4e-12 (D 12) to 1e-7 (D 6 s3) against terms of 0.1 to 0.6, equal at N 132 and
N 148: the truncation in θ. No part grows like $`u^{-(n-1)/2}`$ at the center. At my D 7 state it is 3e-9.

## 4. The light cone

- **Counting.** Unknowns and rows are both 4K(N + 1) + 2K + 2, K = (M + 1)/2 (8992 to 22128 for the seven states). Both
  equations at every point close the center (a regular singular point) and the outer end (all characteristics leave);
  the cone needs no condition, the polynomial's smoothness supplies it.
- **Exponent.** Near U = 1 the slow mode $`A = Y + \sqrt{eu}\,Z`$ obeys $`wA' + (p\rho Uq_U + \nu)A = 0`$,
  $`\nu = 1 - cn/2x - cxE/n`$, q the slow speed, so p = -mean ν / mean ρUq_U. It gives 12.33, 10.96, 9.88, 9.51, 9.12,
  8.72 for solution 4 at D 12, 10, 8.5, 8, 7.5, 7, and 13.01 (s5, D 10), 5.87 (s3, D 6): the note's 12.3, 13.0, 9.1,
  8.7, 5.9. ρUq_U is the same at all angles to 1e-5 for `n1`.
- **Nothing in the equations excludes** $`\alpha (U-1)_+^p`$: a polynomial of degree 100 matches it to 3e-16. The
  40-digit Chebyshev coefficients of Y and Z fall geometrically to 1e-29 with no algebraic floor, and a fit of the last
  quarter gives α ≤ 1e-7 in the units of U - 1: at most 1.2e-12 at U = 1.3 (D 8.5, 8, 7.5). A plant of 1e-3
  (`irregular`) is removed by the program's Newton: period +1e-12, state 2e-11 (without Newton, exit 1). The solve is
  determinate there.

## 5. The outer end (`ends`)

The speeds $`dU/d\theta = \rho U (2(1 \mp c/x) - w\tau)/w`$ at U = 1.3: slow 0.056 to 0.074, fast 1.18 to 1.26, at every
angle, for all `n1` states, including my D 12, D 10 and D 7 ones. At the cone the slow speed is 5e-10 or less (2e-8 at D
6). The D 12 state stored here is the plain map, with slow speed -0.047 at some angles: data enter (exit 1). The
program's `leave` agrees to 7e-6 (D 8.5; it uses 130 angles, I 287). `--mutate=flip` exits 1.

## 6. Independent values and error bars

- **Solution 3, D 6:** 6.694770371217 here, RT table 6.694770372137 (error 1.7e-7): -9.2e-10. A different formulation.
- **Solution 4:** the series (conv_v) solves the same equations in another basis, so it tests the numerics, not the
  equations. Row minus series: D 12 +3.3e-10 (the J 800 value; the CSV row is stale), D 10 -3.1e-10, D 8.5 +9.2e-10, D 8
  +7.7e-9; the series' errors are 8e-8, 6.6e-8, 2e-6. D 7.5 and D 7 have no second method.
- **D 8.5, M 65, N 92 to 132:** steps +6.5e-8, +7.5e-9, +8.2e-10, then ±3e-11 (Newton's tolerance). **N 132, M 41 to
  73:** +2.2e-5, +5.7e-8, -1.6e-9, -6.5e-11. Both fall geometrically (0.11 and 0.03 to 0.04 per +8). D 8, M 65: +9.3e-8,
  +5.5e-10, +4.4e-10 (a floor of 4e-10); N 124, M 49 to 73: +2.0e-6, -2.4e-8, -3.3e-10.
- **The N error follows the radial tail.** The 40-digit coefficient at k = N is 1e-22, 1.2e-24, 2e-26, 6e-28 for N 92 to
  116 at D 8.5; the error is 7e3 times its square root (7.4e-8, 8.4e-9, 8.1e-10). The same factor predicts 2.9e-9 for N
  132 to 148 at D 7.5 (tail 1.7e-25); seen 2.45e-9. It leaves 5e-11 at D 7.5 and 3e-10 at D 8.
- **The M error follows the harmonics:** the top harmonics fall by 0.06 to 0.07 (D 8.5) and 0.09 to 0.1 (D 7.5) per +8,
  and the steps by 0.4 to 0.6 of that (D 7.5 at N 148: +1.26e-4, +3.3e-7, -8.5e-9). The remainder is 0.03 of the last
  step.
- **D 12 is path dependent.** Newton at (57,96) in `n1` never converges: eight fresh factorings give Delta between
  3.8811168050 and 3.8811168091. Two runs of the same (57,84,u0 0.0787) from different starts differ by 3.4e-10, the
  stated error. Eleven solves span 1.4e-9 (u0 moves Delta by 5e-11). The author's N 72 and 76 values (3.8811168056349,
  ...56291) are within 1e-10 of the series; the row (N 84) is 3.3e-10 above it, my runs 3.3e-10 below.
- **D 7, uend 1.3.** M 65: N 132, 140, 148 = 6.9083033076, 6.9083111861, 6.9083104228 (steps +7.9e-6, -7.6e-7). N 148: M
  57, 65, 73 = 6.9083172184, 6.9083104228, 6.9083102768 (-6.8e-6, -1.46e-7: ratio 0.02). The row is 1.5e-7 below my
  (73,148), as steps 148 to 164 of ratio 0.1 to 0.2 would give. But the author's (73,148) at uend 1.2 is 2.0e-7 below
  mine at 1.3, so the period depends on uend at this size; the row holds to 1.6e-7 only if N 164 and M 81 removed that.

## 7. Planted faults (`faults`, exit 0; each mutated `resid` exits 1)

On D 8.5 at tolerance 1e-9, in-band residual 9.7e-12 unmutated: no τ term 0.71; h' = 0 0.71; ρ = 1 1.5; D + 1e-6 3.1e-6;
one harmonic of Y + 1e-6 2.8e-5; Delta + 1e-7 6.1e-7; $`e_1 = 1/n`$ 2.8; $`Y_u`$ without the 2 32.

## Wording, and what is not done

1. "Error" is the larger last step, not a bound: 200 times too large at D 8.5, 20 at D 8, the whole error at D 12.
2. "All characteristics leave at uend" holds for `n1`, not for the plain map (section 5).
3. LOW_D_MATH.md prints D 7 as 6.908310122775, the CSV ...774. D 12's start is 1.7e-6 off, below the 1e-5 asked.
4. "Radial error is about the tail times N^p": the error is 7e3 times the square root of the tail (section 6).
5. Newton stops at a step below 1e-9; AGENTS.md asks for a floor test. At D 12 that accepts values that wander by 1e-9.
6. The D 12 row is the N 84 solve; the author's N 72 value (...56349) is nearer the series.
7. (73,132) at D 7.25 stops with "too little precision" (8e-20, margin 8e-20): D 7 is at the double-double edge.

Not done: solutions 1 and 2 (no start state); D 10 s4 and D 7 rows from their own states (none given; D 7 needs 8 GB);
a period bound from the residual.
