# A third program for the periods at D = 4, in polar slices (#1326)

![periods, drifts and the Newton step](../solver/newmath/polar_period/polar_period.svg)

**Verdict.** A program in polar slices and double-double, which shares no code with the flow program and the program in
Reiterer and Trubowitz's coordinates, finds the same periods of solutions 1 and 2 as the flow program, to 2×10⁻¹⁶ and
7×10⁻¹⁴ on the finest of four grids, and again from converged states moved by ±0.1 %. The flow program's own errors
there are 6×10⁻¹⁴ and 2×10⁻¹². Solution 3 is not established: its Newton step, with the matrix applied in double-double,
helps only up to a fraction 10⁻¹² of itself (section 5). Solutions 4 and 5 were not run.

## 1. Equations

The action is Einstein gravity with a massless scalar field, so G_ab = 2(φ_a φ_b − g_ab (∂φ)²/2) and □φ = 0. The
metric is ds² = −α²dt² + a²dr² + r²dΩ², with r the areal radius. The past light cone of the accumulation point is
r = −t. With τ = −ln(−t), z = r/(−t) and y = z², the fields are

```
φ_r = e^τ z v(τ, y)        a φ_t / α = e^τ U(τ, y)        g = α a        b = α / a
```

The program solves, on 0 ≤ y ≤ 1,

```
σ_y = (U² + y v²) / 2      g ∝ e^σ        (z b)_z = g,  b = 1 at y = 1
U_τ = 3bv + 2y (bv)_y − 2y U_y − U
v_τ = 2 (bU)_y − 2v − 2y v_y
state(τ + Δ/2) = −state(τ)
```

[eqs_check.py](../solver/newmath/polar_period/eqs_check.py) derives the field equations of the action and checks each
line against them (sympy). Each of its six mutations makes it exit 1. One field equation is not solved:
λ_τ + 2y λ_y − y b v U = 0 with λ = ln a. Its residual measures the error of a solution.

Both ends are regular points of the equations, so there is no boundary condition. At y = 1 one characteristic stands
on the cone and the other leaves the domain.

## 2. Method

- **Radius.** U and v are polynomials in q on [0, 1], with y = Bq/(1 + B − q), held at the Chebyshev points including
  both ends. Only functions that are smooth on the cone exist. The map packs points toward the center.
- **Time.** Radau IIA with five stages[^radau], in S pieces of the half period.
- **Period.** Newton's method for the states at the piece starts and for Δ/2 at once, with the exact derivative of the
  discrete time steps. A phase condition fixes the shift in τ.
- **Newton matrix.** It is applied in double-double, as the exact Jacobian-vector product of the discrete time steps.
  Its factors in double, by a block QR that multiplies no transfer matrices together, precondition GMRES
  (multisolver[^ms]). So the step is the step of the double-double matrix, without forming or factoring it.
- **Near-singular systems** (solution 3). The factors scale each unknown and equation by the size of the field at that
  radius or farther out.
- **Arithmetic.** States, residuals and Jacobian-vector products in double-double (multidouble[^dd]), the factors in
  double.
- **Cost** on an M5 Pro with Apple's LAPACK. A run of solution 1 (M 64 to 128) takes 11 to 39 s on one thread, with 2 or
  3 matrix products per linear solve. A run of solution 2 (M 192 to 288) takes 6 to 14 min on three threads beside
  another run, with 4 or 5. For solution 3 (M 320, S 48) the factors take 3 min and each linear solve 2 to 5 min, with 6
  to 12 products, on two or three threads and 1.1 GB.

## 3. Periods

| solution | flow program | M | S | Δ here | minus the flow program's | momentum residual |
|---|---|---|---|---|---|---|
| 1 | 3.445452402227821 | 64 | 32 | 3.445452323847466 | −8×10⁻⁸ | 8×10⁻⁹ |
| 1 | | 80 | 32 | 3.445452401968487 | −3×10⁻¹⁰ | 3×10⁻¹¹ |
| 1 | | 96 | 32 | 3.445452402228332 | +5×10⁻¹³ | 2×10⁻¹³ |
| 1 | | 128 | 32 | 3.445452402227821 | +2×10⁻¹⁶ | 1×10⁻¹⁷ |
| 2 | 7.69630852251416 | 192 | 32 | 7.696309534404805 | +1×10⁻⁶ | 6×10⁻¹⁴ |
| 2 | | 224 | 32 | 7.696308581971931 | +6×10⁻⁸ | 2×10⁻¹⁶ |
| 2 | | 256 | 32 | 7.696308522535686 | +2×10⁻¹¹ | 9×10⁻²⁰ |
| 2 | | 288 | 32 | 7.696308522514229 | +7×10⁻¹⁴ | 1×10⁻²⁰ |
| 3 | 11.324972345442 | | | not established | | |

| solution | M | start moved by | Δ here | minus the unmoved run's |
|---|---|---|---|---|
| 1 | 96 | +0.1 % | 3.445452402228332 | +3×10⁻²¹ |
| 1 | 96 | −0.1 % | 3.445452402228332 | −3×10⁻²¹ |
| 2 | 224 | +0.1 % | 7.696308581971612 | −3×10⁻¹³ |
| 2 | 224 | −0.1 % | 7.696308581972250 | +3×10⁻¹³ |

Every run is in [polar_period.csv](../solver/newmath/polar_period/polar_period.csv), from
[runs.py](../solver/newmath/polar_period/runs.py) and [table.py](../solver/newmath/polar_period/table.py); the logs and
states are in folder I1326-polar2-mm5 of the second raw-data repository. The errors of solution 1 fall 300 and 500 times
per 16 points. Those of solution 2 fall 17, 2700 and 750 times per 32 points, which is no clean rate.

The first start of each solution comes from the fields and the period of a flow_period solution file, moved to polar
slices by [start.py](../solver/newmath/polar_period/start.py). The other grids start from the first grid's solution. A
moved start is a converged state with its period and fields both moved by ±0.1 %. Moved before it has converged, a start
does not return: Newton's method wanders. So the moved runs test that the period is not free near the solution. The
first grid starts at the flow program's period and leaves it: solution 2 ends 1×10⁻⁶ away at M 192 and comes back as M
rises. So the period is set by the discrete equations and not held by the start.

`runs.py --confirm` runs multisolver's `confirm`[^ms] on solution 1: it solves again from the period moved by ±0.1 % and
on a finer grid, and accepts if all agree to 10⁻⁶. M 96 and 128: accepted, the starts differ by 6×10⁻²¹ and the grids by
5×10⁻¹³. With `--mutate coarse`, M 48 in place of M 128, it rejects (the grids differ by 1×10⁻⁵) and exits 1.
On solution 2, M 224 and 256: accepted, the starts differ by 6×10⁻¹³ and the grids by 6×10⁻⁸.

`table.py check --solutions 1,2` exits 0, and exits 1 with each of `--mutate grid`, `moved`, `other` and `shift`.
`table.py check` on all three solutions exits 1, for solution 3.

## 4. Controls

Solution 1 at M 96, S 32, B 0.1, from [controls.py](../solver/newmath/polar_period/controls.py). The unchanged program
gives Δ = 3.4454524022283 with a momentum residual of 2.0e-13.

| control | what changes | period | momentum residual | fired |
|---|---|---|---|---|
| coefficient | one coefficient of the U equation, by 1e-4 | 3.4456332977669 | 6.2e-05 | yes |
| coefficient | one coefficient of the v equation, by 1e-4 | 3.4458837213194 | 5.4e-05 | yes |
| kink | an extra function (1 − y)^N, N = 1.5, 1.629 or 1.70 | within 2.2e-9 | 2.2e-13 | **no** |
| kink | a second piece on 1 ≤ y ≤ 1.2 that shares only its value at the cone | within 1.8e-13 | 2.0e-13 | **no** |

`--mutate same` runs the coefficient control with nothing changed, and it exits 1.

The kink control did not do what was asked of it. Each widened function space gave the smooth solution's period again,
from starts moved by +0.1 %, −0.1 % and +2 %. N = 1.629 is the exponent that notes/CENTER_FLIP.md gives the
non-smooth solution of solution 1. A likely reason (*conjecture*): each extra function comes with one extra equation, so
the system stays square and its roots stay apart. So the claim that only smooth functions enter rests on how the
program is built, not on a control.

## 5. Where it stops

The program solves solutions 1 and 2. It does not settle solution 3.

**The residual stops fixing the period.** `runs.py --drift` takes the row of J⁻¹ that gives Δ/2, for the matrix J of
the whole linear system, and checks it with one solve; `--mutate adjoint` spoils the row, and the run exits 1. The row
says how far Δ moves per unit of residual. Times a state's own residual, it says how far one more full Newton step would
move Δ, to first order. The rows come from the factors in double.

| solution | M | Δ per unit of residual, at worst | by the state's own residual |
|---|---|---|---|
| 1 | 128 | 1.6×10⁵ | 3×10⁻²⁷ or less |
| 2 | 288 | 8.3×10¹¹ | 2×10⁻¹⁸ |
| 3 | 320 | 3.2×10¹³ | 0.17 |

The state of solution 3 is at Δ = 11.3249790, 7×10⁻⁶ above the flow program's. It comes from a solve with the matrix
factored in double, from the flow program's fields and period, with a damping that holds the weak directions near the
start (folder I1326-polar-mm5). So it is not an independent number. The residual there is 9.8×10⁻⁹.

**Newton's step is right and does not help.** `POLAR_PROBE=1` takes the step dz of the refined solve at the start and
prints max|r(z + e dz) − (1 − e) r|, the part of the residual that the linear system does not predict. For the exact
step it falls as e². It does, over 12 decades, and with the step stretched by 10⁻³ (`--mutate step`) it falls as e and
the run exits 1. So the step is the step of the double-double matrix. The matrix is not what stops solution 3.

| | solution 1 | solution 3 |
|---|---|---|
| state | first start, M 96 | Δ = 11.3249790, M 320 |
| max\|r\| | 1.3×10⁻⁴ | 9.8×10⁻⁹ |
| Newton step, largest field | 5.4×10⁻⁵ | 3.1×10⁴ |
| nonlinear part at e = 1 | 8.3×10⁻¹¹ | 3.5×10³ |
| largest e with the nonlinear part below e max\|r\| | 1 | 10⁻¹² |

The values are in [polar_probe.csv](../solver/newmath/polar_period/polar_probe.csv). The step of solution 3 is 3×10¹²
times the residual's size, and along it the second derivative is large. No damping of this step lowers the residual by
more than about 10⁻¹² of itself.

Newton's method was also tried from other places. None converged.

| start | M | result |
|---|---|---|
| the state at 11.3249790 | 320 | first step moves Δ by −0.13 and is refused |
| that state, period and fields moved by −0.1 % | 320 | refused |
| that state, period and fields moved by +0.1 % | 320 | one damped step takes Δ from 11.33630 to 11.34026, then refused |
| the flow program's fields, brought from M 448 | 320 | 7 steps, max\|r\| 0.5 to 0.1, Δ still moving, stopped by hand |
| the flow program's fields | 128, 192 | first step refused (max\|r\| 1.6×10⁴ and 330 at the start) |
| the flow program's fields | 256 | two small steps, then refused |

The three smallest singular values of solution 3 at M 320 are 2×10⁻¹⁸, 9×10⁻¹⁸ and 9×10⁻¹⁷ (from the factors in
double, so their order of magnitude only). A *conjecture* for the cause: almost-solutions that are not smooth on the
cone exist at every period, and the discrete system comes close to them.

**The fields need more radial points.** [resolution.py](../solver/newmath/polar_period/resolution.py) reads the
starting fields and gives the Chebyshev degree from which every coefficient stays small, at the best map
([polar_resolution.csv](../solver/newmath/polar_period/polar_resolution.csv)):

| solution | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| degree for 1e-3 of the field | 12 | 12 | 23 | 85 | 323 |
| degree for 1e-5 of the field | 21 | 23 | 40 | 184 | 1024 or more |

The solve needs many times this: errors of the discrete equations are amplified, solution 2 was run at M 192 to 288, and
solution 3 was tried up to M 448. Memory rises as M² S and the factors take M³ S. At M 1024 and S 96, solution 5
would take about 22 GB and 3 hours for the factors of one step on three threads (*estimates*, from M 320, S 48), with no
sign that this M would be enough.

## 6. What is shared with the other programs

| | this program | flow_period |
|---|---|---|
| variables | φ_r and a φ_t/α | one function H = ∂_r(rφ) |
| gauge | polar slices, areal radius | outgoing light rays (Bondi) |
| radius | one polynomial in a mapped y, collocation | Chebyshev domains and a Taylor series at the cone |
| time | Radau IIA, implicit | explicit steps |
| arithmetic and solver | multidouble 10.11.0, multisolver 0.12.1 | multidouble 10.9.0, multishoot 16.0.0 with multisolver 0.12.0 |

Shared: the arithmetic and the solver library (other releases), the areal radius, multiple shooting over a half period
with Newton's method, and the starting fields. The start's converter reads the file's node layout and evolves the Bondi
equations between its clocks, in double precision. It only feeds Newton's method.

A program in C++ with its own double-double and its own solvers (logs in folder I1326-polar-mm5)
gives the periods of solution 1 on M 96 and 128 to 1×10⁻²¹, and those of solution 2 on its four grids within 3×10⁻¹²,
with larger residuals.

The stored half period of solution 5 appeared once on screen, when the header of its start file was printed. No run of
this program used it.

[^ms]: multisolver 0.12.1, github.com/nmoinvaz/multisolver. Refinement of a double factorization by GMRES in the
    higher precision: E. Carson and N. J. Higham, SIAM J. Sci. Comput. 39 (2017) A2834, doi:10.1137/17M1122918.
[^radau]: E. Hairer and G. Wanner, Solving Ordinary Differential Equations II, 2nd ed., Springer 1996.
[^dd]: multidouble 10.11.0, github.com/nmoinvaz/multidouble. T. J. Dekker, Numer. Math. 18 (1971) 224. Y. Hida, X. S. Li and D. H. Bailey, Proc. 15th IEEE Symposium on
    Computer Arithmetic (2001) 155.
