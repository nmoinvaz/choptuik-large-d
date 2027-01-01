# A second program for the periods at D = 4, in polar slices (#1326)

**Verdict** (*numerical evidence*). RESULTS-PENDING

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
- **Arithmetic.** States and residuals in double-double[^dd], the Newton matrix in double.
- **Cost.** One piece holds a dense matrix of size 5n × 5n, n = 2(M + 1). At M 448 and 5 threads one Newton step takes
  COST-PENDING and 1.6 GB.

## 3. Periods

PERIODS-PENDING

The first start of each solution comes from the fields of a flow_period solution file, moved to polar slices by
[start.py](../solver/newmath/polar_period/start.py). The other runs start from that start with its period and fields
moved by ±0.1 %, or from another grid's solution.

## 4. Controls

CONTROLS-PENDING

## 5. Where it stops

LIMIT-PENDING

## 6. What is shared with the other programs

| | this program | flow_period |
|---|---|---|
| variables | φ_r and a φ_t/α | one function H = ∂_r(rφ) |
| gauge | polar slices, areal radius | outgoing light rays (Bondi) |
| radius | one polynomial in a mapped y, collocation | Chebyshev domains and a Taylor series at the cone |
| time | Radau IIA, implicit | explicit steps |
| arithmetic | its own double-double, written out in `polar.cpp` | multidouble |

Shared: the areal radius, multiple shooting over a half period with Newton's method, and the starting fields. The
start's converter reads the file's node layout and evolves the Bondi equations between its clocks, in double
precision. It only feeds Newton's method.

The stored half period of solution 5 appeared once on screen, when the header of its start file was printed. No run of
this program used it.

[^radau]: E. Hairer and G. Wanner, Solving Ordinary Differential Equations II, 2nd ed., Springer 1996.
[^dd]: T. J. Dekker, Numer. Math. 18 (1971) 224. Y. Hida, X. S. Li and D. H. Bailey, Proc. 15th IEEE Symposium on
    Computer Arithmetic (2001) 155.
