# COMPLEX_D_TANGENTS: how the horizon factors' dependence on a_h and Delta enters the tangent lanes (#1236)

Design note for P2 and stage 3. The port of the series to the doubled system is in
[COMPLEX_D_PORT.md](COMPLEX_D_PORT.md); this note covers one point of it: the horizon factors are formed at values, and
the tangents still see a_h and Delta.

## 1. What the factors hold

`horizon_lus_c` (`hp/src/model_c.rs`) forms, for each order kk, the 2M x 2M doubled matrix

```math
A_{kk} = \begin{pmatrix} \omega_r D + \kappa_r & -(\omega_i D + \kappa_i) \\ \omega_i D + \kappa_i & \omega_r D + \kappa_r \end{pmatrix}
```

at the double-double values of a_h (re, im), n and Delta, with omega = 2 pi / Delta and kappa_kk = (c1 + 1) kk + c1 + 1
- n / 2, c1 = (n - 1)(1 - a_h^2). The factors are of the value matrix only. They carry no derivative of a_h or Delta.

## 2. Where the dependence on a_h and Delta goes

The solve of a tangent lane is the differentiated system (multishoot `PeriodicLuC::solve_dd`, per tangent k):

```math
A_{kk} f_d = r_d - (\omega_d D f_v + \kappa_d f_v)
```

with the coupled complex products

```math
\begin{aligned}
rr &= r_{d,r} - (D f_{v,r}) \omega_{d,r} + (D f_{v,i}) \omega_{d,i} - \kappa_{d,r} f_{v,r} + \kappa_{d,i} f_{v,i} \\
ri &= r_{d,i} - (D f_{v,r}) \omega_{d,i} - (D f_{v,i}) \omega_{d,r} - \kappa_{d,i} f_{v,r} - \kappa_{d,r} f_{v,i}
\end{aligned}
```

so the derivative of A enters only through the arguments `omega` and `kappa` of the call, as their tangent parts. The
same factors serve the value and every tangent. The dependence of the LU on a_h and Delta is therefore not in the
factors, and a caller that passes `omega` and `kappa` without their tangents gets the tangent of the right-hand side
alone (multishoot's control `PeriodicCoupling` does this on purpose).

| input     | enters through | tangent part                                             |
|-----------|----------------|----------------------------------------------------------|
| Delta     | `omega`        | omega_d = -(2 pi / Delta^2) Delta_d, both parts          |
| a_h       | `kappa`        | kappa_d = -2 a_h (n - 1)(kk + 1) a_{h,d}, both parts     |
| n (D)     | `kappa`        | kappa_d = ((1 - a_h^2)(kk + 1) - 1/2) n_d                |

In the series loop (`horizon_series`) the lane `kappa` is formed from the series' own `c1 = cc[1] / sigma`, not from
`c1_of(a_h)`, which only the factors use. The two are the same quantity, and P2's value lane checks that they agree. The
tangent of `cc[1]` is the derivative that the lane has, so the solve sees it and the factors need no second copy.

## 3. The four real seeds at complex Delta and a_h

A tangent lane holds a pair of real tangents. The seeds of the Jacobian's columns, along the four real directions, are

| lane k      | direction        | omega_d (re, im)               | kappa_d (re, im)                  |
|-------------|------------------|--------------------------------|-----------------------------------|
| Re Delta    | Delta_d = 1      | (w'_r, w'_i)                   | 0                                 |
| Im Delta    | Delta_d = i      | (-w'_i, w'_r)                  | 0                                 |
| Re a_h      | a_{h,d} = 1      | 0                              | (k'_r, k'_i)                      |
| Im a_h      | a_{h,d} = i      | 0                              | (-k'_i, k'_r)                     |

with w' = -2 pi / Delta^2 and k' = -2 a_h (n - 1)(kk + 1). The Im rows are i times the Re rows. This is the
Cauchy-Riemann relation that P2 tests: the response along Im Delta must equal i times the response along Re Delta, and
the control that conjugates n in one coupling term breaks it.

## 4. Consequences for P2

* A tangent costs one extra refinement (`Refine` plus one), not a refactor. A column in a_h or Delta never re-factors.
* The factors are valid only at the values they were formed at. A Newton step moves a_h and Delta, so the factors are
  rebuilt per evaluation (`HPrep`), as in the real code, and a tangent is taken at that evaluation's values.
* A wrong sign on w'_i or k'_i, the imaginary parts of the derivatives, is invisible at real D, where they are zero. It
  shows at complex Delta only, so P2 carries the check at Im Delta != 0 (control `ComplexKappaImag` in multishoot,
  `CX_MUT_OMEGA_IM` in hp).
* The solve is at rate zero. A mode-matrix evaluation at complex rate is a separate port, not part of this stage.

## 5. The port on main, the double-double solve, and what M 256 costs (S16 step 2, #1236)

Verdict: the complex-D port runs on today's hp, and its double-double (dd) staircase factor solves at M 32 and at M
80. A Newton solve at complex D passes at M 32 only. At M 80 and M 96 (D 3.5) it does not reach 1e-26: the interval
integrator's Taylor series is not finite for the lifted real state at Im D = 1/16 and floors at 1.5e-18 at 1/32 in
three legs. Two P1 bars (`cr`, `newton`) fail as they did in December, and the real solver misses the Newton bar by
the same factor.

| check (M 32, D 4)                          | value                        | bar    | result | control (exit code)          |
|--------------------------------------------|------------------------------|--------|--------|------------------------------|
| P1 `real` (real direction = real solver)   | 0.0 (bit for bit)            | 1e-25  | pass   | 1.0, 1.7e-3 fire             |
| P1 `cr` at k = 5                           | 6.7e-21                      | 1e-25  | FAIL   | 1.03, 1.1e4 fire             |
| P1 `newton` last \|dz\|/\|z\|              | 4.96e-28                     | 1e-28  | FAIL   | PeriodicCoupling fires       |
| S: R, A, B, C, DB, KD2                     | 0.0, 1.1e-9, ≤ 5, 5.9e-31, 0.0, 1.0e-27 | by test | pass | KD2 `--gdefect=1`, `--lo=1` exit 1 |
| S: D (step returns -e), D2                 | \|dz\|/\|z\| 7.1e-28, \|dz\|/\|e\| 1.000000 | 1e-25 | pass | `--dmut=1.05` exit 1, 1.050000 |
| ND, D 4 + i/16                             | \|F\| 2.2e-30, Δ 3.44624 − 0.0096 i | 1e-26 | pass | `--mutate=1,2,3` exit 1 |
| ND, M 80, D 3.5 + i/32, three legs         | \|F\| 1.5e-18                | 1e-26  | FAIL   | η = 0 returns the stored Δ   |
| ND, M 96 or M 80, D 3.5 + i/16             | NaN pivot                    | 1e-26  | FAIL   |                              |

P1 at M 96 was not run (its dense dd LU is about 5 h by n³ from the 183 s of `real` at M 32). KS, KD, KG and K were not
rerun, and the old branch's scaled solve is not ported.

### `cr` and the Newton floor: a control on main's real solver

`diag_real.py` and `diag_blocks3.py` (raw folder `I1236-dh610`):

* The real solver's Newton from the converged M 32 state moved by 1e-6 floors at |dz|/|z| 2.9e-28 .. 4.7e-28. The
  doubled system at Im D = 0 prints the same numbers to every digit. The bar 1e-28 is missed by the same factor, so
  `newton` is the dd solve's forward error (cond J about 1e8), not the port.
* The real solver's series against the series of another valid dd LU of the same matrix differs by 2.9e-28, 5.6e-27,
  1.2e-25, 2.7e-24 and 1.2e-22 at k = 1..5. `cr` is 160× (k = 1) to 50× (k = 5) larger: it is not only that spread.
* The doubled Jacobian at Im D = 0 has Jri = Jir = 0 and Jrr = Jii in every high word. The low words of Jii differ from
  Jrr in 142177 of 1.64 million entries, up to 2.7e-28, mostly in the last interval's rows by the 64 horizon unknowns. A
  solve with Jii instead of Jrr moves by 1.9e-27, where entries moved by 1e-30 of themselves move it by 1.7e-29.
* Against the octo-double Jacobian of the real solver, Jrr (the real solver's own J) is off by 3.0e-28 and Jii by
  2.8e-28, with the same pattern: 3e-28 in the horizon block, 1e-29 or less elsewhere. So the Im quadrant is as
  accurate as the real solver's J, and `cr` is the dd rounding of the horizon block times cond J. It is a measurement,
  not a gate. A stricter bar needs a higher-precision horizon block (the octo-double kernel exists at M 32 only).

### Complex D at M 80 and above

The residual of the lifted real state blows up with Im D (2.35e135 at M 96, Im D 1/16). Raising the horizon terms `ks`
(4..32) or the centre terms `kc` (60..160) does not change it. The interval Taylor terms `kt` do (36: 2.35e135, 42:
7.2e12, 48: 1.3e75; kt 24 and 30 give NaN at Im D 0.03). It is the finding of December's M 256 run: the lift is finite
for small Im D only (6 of 22 segments non-finite at 0.01). `diag_jac.py` shows J is the derivative of F (the
finite-difference error falls as ε², 2.6e-11 at Im D 0 and 3.8e-8 at 1/32 with ε = 2^-45; the control factor of Im D 0
on the 1/32 system gives 3.1e6), so the floor is F's nonlinearity (1400× at 1/32), not a wrong J. Legs of 1/128, 1/64,
1/32 reach 4e-28, 1e-29 and 1.5e-18.

### What M 256 at D 3.1 costs now

The dense checks (DB, `real`) cannot run at M 256, and its lift is finite only for Im D up to about 1e-4.

| item                             | measured                                                 | source                              |
|----------------------------------|----------------------------------------------------------|-------------------------------------|
| dd columns of one factor (22 blocks, n = 45058) | 38268 s at 8 threads, 2.7 GB; peak RSS 3.64 GB (K clean, 4 h 34 min); 1.57 GB at M 80 | December M 256 run; `nd80c` |
| M 96 factor, loaded machine, 4 threads | 1864 s; M 80: 344 s idle, 967-1047 s at load 25-30 | `nd96.log`, `nd80c.log`          |
| ND, about 9 factors              | about 4 days at 8 threads                                 | 9 × 38268 s                         |
| disk                             | 294 KB for a stored state; no dense matrix (16 GiB dd, about 36 GB with copies) | state file; n² × 16 B |

## 6. Delta(D) off the real axis against the formulas (S16 step 3, #1236)

Verdict: the continuation to complex D is right to the truncation of M, and the formulas cannot be told apart from it in
the range reached. The solves are `hp/complexd_delta.py`; its CSVs (columns of the task, plus the README's Chebyshev
series `ref57` and the Newton steps and seconds) are in the raw folder `I1236-dh610`. Each |F| is the lifted residual at
the stored state, at most 7.4e-30 (the bar is 1e-26).

Three formulas are compared. `f57` is `hp/data/delta_formula.json` (57 coefficients, n_s = -10, cut [-8, 3]). `rat` is
the README's rational formula in 1/(D - 2) (`solver/data/formula_coefficients.json`). `ref57` is its Chebyshev series
(cut [-16.2, 3]). All three are continued from real D > 3 with the root ζ = u - √(u-1)√(u+1), |ζ| < 1. At D 4 + iy and
5 + iy, y = 1/16 .. 1, the three differ by at most 1.5e-5 (f57 against rat, D 4, y = 1) and 2.0e-7 (D 5); ref57 and f57
differ by at most 4.2e-9. The real truncation of the solver (Δ_M minus the stored M 192 at D 4, M 128 at D 5) is:

| M  | D 4     | D 5     |
|----|---------|---------|
| 32 | +3.849e-5 | +1.669e-7 |
| 40 | +1.18e-6  | +2.008e-9 |

So M 32 cannot separate any two formulas at y ≤ 1/8 (their differences are below the truncation), and M 40 only at
D 4 with y ≥ 1/2, which the legs did not reach.

### Points

Each point is reached by legs in Im D from the real solution, with the series in Im D (8 terms) as the predictor and
Newton with the double-double staircase factor as the corrector (`leg()`). The miss is Δ minus f57; its size is the
truncation, as the table of M 32 and M 40 shows.

| D     | M  | y     | Δ (re, im)                           | \|F\|    | miss from f57 (re, im)  |
|-------|----|-------|--------------------------------------|----------|-------------------------|
| 4     | 32 | 1/64  | 3.4455380 - 0.0023856 i              | 4.2e-31  | +3.83e-5, -5.0e-6       |
| 4     | 32 | 1/32  | 3.4456791 - 0.0047767 i              | 1.8e-30  | +3.77e-5, -1.0e-5       |
| 4     | 32 | 1/16  | 3.4462414 - 0.0095963 i              | 1.9e-30  | +3.52e-5, -2.02e-5      |
| 4     | 32 | 1/8   | 3.4484548 - 0.0195326 i              | 5.9e-30  | +2.38e-5, -4.09e-5      |
| 5     | 32 | 1/32  | 3.2216854 - 0.0073251 i              | 3.6e-31  | +1.65e-7, -3.0e-8       |
| 5     | 32 | 1/16  | 3.2216351 - 0.0146522 i              | 3.1e-31  | +1.58e-7, -6.0e-8       |
| 5     | 32 | 3/32  | 3.2215509 - 0.0219830 i              | 1.8e-31  | +1.47e-7, -8.9e-8       |
| 5     | 32 | 1/8   | 3.2214323 - 0.0293196 i              | 6.7e-31  | +1.32e-7, -1.17e-7      |
| 5     | 32 | 1/4   | 3.2205983 - 0.0587582 i              | 6.3e-31  | +2.1e-8, -2.06e-7       |
| 5     | 32 | 1/2   | 3.2169146 - 0.1183737 i              | 7.4e-30  | -3.52e-7, -3.6e-8       |
| 5     | 40 | 1/16  | 3.2216349 - 0.0146521 i              | 2.1e-31  | +2.09e-9, -2.7e-10      |
| 5     | 40 | 1/8   | 3.2214322 - 0.0293195 i              | 3.4e-31  | +2.31e-9, -6.9e-10      |
| 5     | 40 | 1/4   | 3.2205983 - 0.0587580 i              | 9.0e-29  | +2.66e-9, -2.59e-9      |

The real miss at M 40 is the real truncation 2.008e-9 to within 0.7e-9. At M 32 it falls from 1.67e-7 to -3.5e-7 at y =
1/2: the miss is an analytic function of D, and its imaginary part at small y is y times its slope. At M 40 and D 5 the
solver's slope minus the slope of f57 (and of ref57) is -4.06e-9, which predicts an imaginary miss of -2.5e-10 at y =
1/16 against the -2.7e-10 found. For rat the slope difference is -2.58e-8 (`formula_slopes.py`, raw folder). That is
the same statement as on the real axis, and not a test of the continuation.

### Reach

| D | M  | last y | what stopped it                                                                                 |
|---|----|--------|-------------------------------------------------------------------------------------------------|
| 4 | 32 | 1/8    | legs of 1/16 at y ≥ 0.1 stall at \|F\| 1.5e-13 or give NaN; legs of 1/32 take 250-590 s each     |
| 5 | 32 | 1/2    | from 1/2 the legs halve to 1/64 (656-820 s each) before they pass; ended by hand at 20:20 UTC  |
| 5 | 40 | 1/4    | ended by hand for the derivative check; 320 s a leg                                            |

Taylor terms `kt = 36` are the tuned trade-off: at the y = 1/8 solution of D 4, kt = 42, 48 and 60 give residual floors
of 2e-24, 1.4e-24 and 3.7e-21, so a larger kt does not reach 1e-26. A chord iteration on the base factor diverges
(about 8e3 per step at a = 0.002, since its contraction is a times cond J, about 1e8). `newton_dd_c` stops on |dz|/|z|
falling by less than 10×, which ends a leg at |F| 4.4e-24: |dz|/|z| stays near 7e-11 along a near-null direction of J
after |F| is 9e-18. `leg()` stops on |F| ≤ 1e-27 and fails when |F| does not fall 10× per step.

### Checks and controls

Exit codes of the controls are of `complexd_delta.py report`; each must be 1, and the run without a mutation is 0.

| check                                                    | value                         | bar    | control (exit 1)              |
|----------------------------------------------------------|-------------------------------|--------|-------------------------------|
| every \|F\| of the CSVs                                  | ≤ 7.4e-30 (9.0e-29 at M 40)   | 1e-26  | |
| \|Δ - f57\| ≤ 3 × real truncation                       | passes at every point         | by test | `--mutate=1` (formula at conj D) |
| Δ(conj D) = conj Δ(D), D 4 and D 5, y = 1/16, M 32       | 0.0 and 1.2e-30               | 1e-24  | `--mutate=3` (compared with Δ itself): 1.9e-2 and 2.9e-2, exit 1 |
| Cauchy-Riemann, D 4, M 32 (y ≤ 1/16, 3 points)          | d1 -0.152624042, 2.6e-9 from the real solver's slope | 1e-8 | `--mutate=2` (sign flipped): 3.1e-1, exit 1 |
| Cauchy-Riemann, D 5, M 32 (y ≤ 1/8, 4 points)           | d1 -0.234393392, 6.9e-11      | 1e-8   | `--mutate=2`: 4.7e-1, exit 1  |
| Cauchy-Riemann, D 5, M 40 (y ≤ 1/4, 3 points)           | d1 -0.234392431, 3.7e-9       | 1e-8   | `--mutate=2`: 4.7e-1, exit 1  |

The slope is the cubic fit Im Δ = y d1 + y³ d3 + ... against the central derivative of the real solver (Richardson of
h = 1/128 and 1/64), so it compares the doubled system with main's real solver, not with a formula. The formula's own
slope at D 4 (-0.15230342) differs from the M 32 solver's by 3.2e-4, the truncation's derivative. The conjugate solve
starts from the conjugate of the leg's prediction (`cd.conj`) and runs Newton at -y.

### What is not shown

* The three formulas are not separated at any point: the largest difference between them over the points solved is
  3.2e-7 (f57 against rat, D 4, y ≤ 1/8) against M 32's truncation of 3.8e-5, and 2.7e-9 .. 8.6e-9 (D 5) against M 40's
  2.0e-9.
* A discriminating run needs M 48 or more at D 4 with y up to 1, and the D 4 legs there do not converge at M 32 beyond
  y = 1/8, so a larger M will not reach further without a better corrector. M 48 from the real seed at D 4 did not
  converge in 12 Newton steps (|F| 1.7e-5); M 40 does.
* The real Δ at M 40 is not an enclosure and the truncation figures are a spread over M, not a bound.
