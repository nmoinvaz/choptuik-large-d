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
