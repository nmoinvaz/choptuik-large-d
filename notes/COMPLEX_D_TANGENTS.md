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
* An imaginary-part seed with a wrong sign in omega_d or kappa_d is invisible at real D (the imaginary parts are zero
  there). It shows at complex Delta only, so P2 carries the check at Im Delta != 0 (control `ComplexKappaImag` in
  multishoot, `CX_MUT_OMEGA_IM` in hp).
* The solve is at rate zero. A mode-matrix evaluation at complex rate is a separate port, not part of this stage.
