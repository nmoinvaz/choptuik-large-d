# The echoing solutions from their past light cone to their future one (the Cauchy horizon)

Issue #1332. Written by Claude (Anthropic) under Nathan Moinvaziri's direction.

Our solvers stop at the past light cone of the singular point. This note carries solutions 1 to 11 on from there to the
future light cone, the Cauchy horizon, for 3.075 ≤ D ≤ 150. Status of every number below: *numerical evidence*. A second
program agrees on seven of the states ([CAUCHY_HORIZON_REVIEW.md](CAUCHY_HORIZON_REVIEW.md)).

## 1. Result

- Near the horizon the scalar field is a smooth part plus a part of size $`y^{1+\varepsilon}`$, where y is the distance
  to the horizon, and

```math
1+\varepsilon=\frac{D-2}{2\,(1-x)} .
```

- Here x is the mean of 2p² over one echo in ln r on the horizon, and p is the slope r dφ/dr of the field along it. In
  flat space x = 0. For solution 1 x is below 1.6×10⁻⁶ in every D, so ε is (D − 4)/2 almost exactly. The largest x is
  0.0107 (solution 3, D 3.2).
- **ε is the formula at the computed x.** Only the second program has read an exponent from the field itself: 1.4999 ±
  0.0074 at D 5, where the formula gives 1.5000016, and 0.8053 ± 0.0067 at D 3.6, where it gives 0.8000007.
- **D ≥ 4: the field's slope stays finite at the horizon**, and the field is smoother there the higher D is. At D = 4
  this rests on x alone: ε = 1.47104399(1)×10⁻⁶, where the last digit is the difference of two stored states.
  Martín-García and Gundlach [1] found 1.4710439(8)×10⁻⁶.
- **D < 4: the slope across the horizon grows without bound**, like $`y^{\varepsilon}`$ with −1/2 < ε < 0, and the
  curvature scalar with it. The change of sign is at D = 4 − 2x, so within 3×10⁻⁶ of D = 4 for solution 1. The field
  itself and the mass stay finite, since the square of the slope is still integrable for D > 3.
- The wave that runs along the horizon is a nearly pure tone in ln r: its third harmonic is below 0.3% of the first. Its
  size is √x. At low D it is the larger the higher the solution, because its echo is longer: above Δ = 2.5 the size is
  0.437 exp(−2π²/Δ) for every solution, −23% to +15%, over 107 dimensions (solution 1 below D 4 left out). The factor is
  the median, a fit; the exponential is not that of the free wave. With the mass set to 0 the wave on the horizon has a
  closed form that is 0 at every even D, where the wave of the table is not ([HORIZON_WAVE.md](HORIZON_WAVE.md) 2).
- Two things leave that curve. Solution 1 falls below it toward D = 3 (at D 3.075 to 0.21 of it). For echoes shorter
  than about 2.4 the size of solutions 2 to 5 nearly vanishes between D 26 and 31 (1.2×10⁻⁵ to 2.1×10⁻⁵ at the lowest
  dimension solved) and then levels off.
- **The dip is a near change of sign.** Take the wave as a complex number, its angle measured from the wave on the past
  light cone (`horizon_phase.py`, 12 cases, each on two grids that agree in all seven stored digits; both grids start
  from one stored solution, and solution 1 at D 20.04 gives the same from another one,
  `run 20.043653:32:1 --points=48`). For solution 3 the angle falls from 53° to 39° between D 20.1 and 24.5, is 170° at
  D 27.9 and falls to 133° at D 39.1. For solution 1 it stays between 53° and −23° from D 16.8 to 60.3, and there is no
  dip. The wave is the sum of two parts that the linear equations give separately: A from the first harmonic of the
  slope on the past light cone and B from its other harmonics ([HORIZON_WAVE.md](HORIZON_WAVE.md) 4). At the dips of
  solutions 3, 4, 5 and 7 (D 27.9 to 34) A and B are within a factor 1.7 of each other and 159° to 180° apart, so they
  nearly cancel. In solution 1 they are 105° to 127° apart at D 20 to 100, and there is no dip. A follows exp(−πω) only
  to about D 28 and then stays between 2×10⁻⁵ and 9×10⁻⁵. The step of solution 3's angle is 131°, not 180°, so the wave
  need not be zero at any real D.

![The exponent at the Cauchy horizon, and the size of the wave that runs along it](../solver/cauchy/data/cauchy_horizon.svg)

| solution | D | dimensions | two runs agree | smallest wave, at D | largest wave, at D |
|---|---|---|---|---|---|
| 1 | 3.075 to 150 | 29 | 26 | 2.24e-05, 60.3063 | 0.00123, 4.25 |
| 2 | 3.1975 to 120 | 27 | 27 | 2.08e-05, 26 | 0.0406, 3.38125 |
| 3 | 3.2 to 100 | 36 | 36 | 1.3e-05, 27.8642 | 0.104, 3.2 |
| 4 | 8.5 to 74 | 25 | 25 | 1.16e-05, 28 | 0.0103, 8.5 |
| 5 | 11 to 79.0366 | 17 | 17 | 1.91e-05, 30.5 | 0.0057, 11 |
| 6 | 13 to 97.9211 | 15 | 15 | 3.25e-05, 31 | 0.00418, 13 |
| 7 | 14.25 to 96.5449 | 17 | 17 | 3.6e-05, 34 | 0.00392, 14.25 |
| 8 | 17.6 to 96.5449 | 14 | 14 | 4.49e-05, 34 | 0.00226, 17.6 |
| 9 | 19 to 96.5449 | 13 | 13 | 7.16e-05, 40 | 0.00211, 19 |
| 10 | 21 to 96.5449 | 13 | 13 | 5.1e-05, 38 | 0.00177, 21 |
| 11 | 25 to 96.5449 | 12 | 12 | 5.85e-05, 38 | 0.00108, 25 |

Above D = 50 a dimension of solutions 4 to 11 is in the table and the graph only when starts with two numbers of
harmonics agree (section 3). At 32 dimensions, D 54 to 98, they do: x differs by 6×10⁻⁴ of itself at most, for solution
11 at D 96.5, and by less than 10⁻⁵ for solutions 4 to 10. The first runs there, from one start each, gave waves up to
1000 times too large.

Two runs agree when their values of x differ by less than 2×10⁻³ of x, so their waves by less than 10⁻³. They are two
grids in τ from one stored solution, or above D = 50 two starts.

## 2. Equations

Outgoing cones u = const, s = ln(r/(−u)), τ = −ln(−u), n = D − 2, b = a², g = (n − 1)(b − 1). p and m are r dφ along the
outgoing and the ingoing ray, and K = r/(u ∂r/∂u) is 1 on the past light cone and infinite on the future one.

```math
b_s=b(2p^2-g),\quad m_s=m-gm-\tfrac n2(p+m),\quad K_s=K(1-g),\quad (1-K)\,p_s=K\,p_\tau+p-gp-\tfrac n2(p+m)
```

One equation is left over, (1 − K) b_s − K b_τ = b(2m² − g). It serves as a check at every step.
[`equations.py`](../solver/cauchy/equations.py) derives all five from the Ricci tensor (*checked symbolically*: the
tensor for n = 2, 3, 4 and the reduction for every n).

**The exponent.** As K → ∞ the fourth equation gives p = P(τ − s), a function of r alone. The second has a periodic
solution forced by P and a free part that falls like $`e^{-(n/2-1+\bar g)s}`$, and K grows like $`e^{(1-\bar g)s}`$. On
the horizon the mean of g is x, by the mean of the first equation over a period. Before the horizon the two means
differ, by up to 5×10⁻³ of x at the end of a run (solution 3, D 3.2), and the table's x is the mean of 2p². So the free
part of m goes like $`K^{-\varepsilon}`$ with ε = (n/2 − 1 + x)/(1 − x), and the distance to the horizon goes like 1/K.
At n = 2 this is Eq. (42) of [1], and the argument is theirs. At ε = 0 the free part is periodic too, and a periodic
forcing could make m grow like ln K. It does not here: p changes sign after half an echo and the free part does not, so
the two halves of the forcing cancel. The step from these equations to the field is *proved in Lean* for ε < 1, with the
approach to the limit and a free part that is not 0 as hypotheses ([FORMAL.md](../proof/FORMAL.md), rows 109 to 117).
For D < 4 it needs the free part to be there. It is: from K ≈ 10¹¹ to 10¹⁷ the largest |m| grows like K^0.3500 at D 3.3
and like K^0.2000 at D 3.6.

**Curvature.** The curvature scalar is proportional to p m/(r² b). p and b tend to finite periodic functions, so it
grows like m.

## 3. Method

[`outer_patch.py`](../solver/cauchy/outer_patch.py) starts from m and Δ on the past light cone, as the stored solves
give them (`data/cone_data.csv`). On that cone p is the solution that is smooth across it, from its power series in s.
Taylor steps in s then lead to s = 36 or 40, where 1/K is below 10⁻¹⁵.

- **Digits.** On M points in τ the equations also have solutions that are not smooth at the past cone. They grow like
  s^a, where a goes up to about (n/2)/min(1 − g), with the smallest value of 1 − g on that cone. From s = 0.12 to 1 this
  loses about 0.92 a digits: 35 for solution 4 at D 23, 107 for solution 11 at D 31, 833 for solution 6 at D 8.5. So a
  run needs 160 to 720 bits, and 64-bit arithmetic fails for solution 1 from about D 70 on.
- **Points.** The number of points that a run needs grows like Δ (D − 2). For x to 10⁻⁵ of its value that is about 0.7
  to 1.2 Δ (D − 2) for solutions 4 to 11, a fit to 14 pairs of runs: 110 for solution 10 at D 47. On 96 points that run
  gives x = 8.00×10⁻⁹, on 112, 128 and 144 points 9.9954×10⁻⁹.
- **The equation left out cannot show too few points.** On the 96 points above it holds to 4×10⁻²¹ although x is 20%
  off, since it holds for any data on the cone, right or wrong. Only a second grid shows it. So a point counts as
  confirmed when two grids agree, and a run of solutions 4 to 11 below the rule's number of points is left out unless
  another grid agrees.
- **Harmonics of the start.** The outward run magnifies an error in a high harmonic of the data on the cone. For
  solution 8 at D 78.3 an error e in harmonic 5 of m changes the wave by 0.03 e, and one in harmonic 15 by 10³ e. A
  stored solution with 41 to 57 harmonics therefore gave wrong waves for solutions 7 to 11 at D 67 and
  above, and three grids from the same start agreed on the wrong value. The reruns solve the stored solution again with
  65 to 129 harmonics, the table's column `harmonics`. At D 96.5, 97 and 113 harmonics give the same x within 3×10⁻¹⁰
  for solution 8, 3×10⁻⁸ for 9, 8×10⁻⁶ for 10 and 7×10⁻⁴ for 11. At D 56 solution 7 with 41 and with 65 agrees.
- **Data on the cone.** `data/cone_data.csv` holds m at M points over half an echo, one row per solution, D, M and k:
  the point is τ = kΔ/(2M), k = 0, …, M − 1, and τ grows toward the singular point. Over the other half m changes sign.
  m is dφ/d ln r along the cone, with the field in the normalization R_ab = 2n ∂_aφ ∂_bφ.

**Checks.**
- `outer_patch.py check` (10 s): D 4 against [1], and D 10 from two starting points of the Taylor steps. The equation
  left out must hold. It passes, and each of `--mutate=delta`, `half` and `sign` makes it fail.
- States of 64 and 192 points at D 4 give the same ε to 1×10⁻⁸ of its value, and two other solves at D 5 and
  D 20.04 agree with their partners in every digit shown.
- [`horizon_check.py`](../solver/cauchy/horizon_check.py) is a second program with other coordinates, another form of
  the equations and another expansion at the cone. It agrees on x to 2×10⁻⁴ for solution 1 at D 3.6, 4, 5, 6 and 10,
  solution 2 at D 6.23125 and solution 3 at D 3.3. It works in 64-bit arithmetic, so it stops near D 10.
- What all checks share: the field on the past light cone, from our own solvers.

**The fast loop.** `outer_patch.py run ... --fast [--threads=N]` runs the cone series, the Taylor steps and the check in
the Rust program [`outer_fast`](../solver/cauchy/outer_fast) (`cargo build --release --locked` there). Its numbers are
multidouble's `Big<N>`, with N the bits rounded up to a multiple of 64, from 2 to 15 limbs (960 bits). The Python loop
stays the reference.
- **Same results.** `outer_patch.py compare D:M:SOLUTION [options]` runs both loops with the same options, at whole
  limbs, and compares the step sizes, x, mean g, ε, b, m, K, p, the harmonics and the equation left out. x, mean g and ε
  must agree to 10 digits less than tol (1e-78 at tol 1e-88). `check --fast` passes and `delta`, `half` and `sign` fail
  it. `--mutate=fast` moves one coefficient of one product by 1e-40, and `compare` catches it (the bar is 1e-50 at tol
  1e-60).
- **Step sizes.** With more bits than the job's, both loops take the same steps bit for bit (case 12:64:4 at 640 and 704
  bits). At the job's own 576 bits the step sizes are at their noise floor: the Python loop at 576 and at 640 bits
  differs from itself by 6.5e-11 of a step, and the fast loop from the wider Python run by 1.3e-10. `compare --noise`
  therefore judges the step sizes against the Python loop 64 bits wider (within 3 times its own difference, or x inside
  the bar) and prints both.
- **Speed.** On 64 and 128 points at 572 to 576 bits the loop takes 21% of the Python time on one thread (−79%), 15% on
  2 threads on 128 points and 8% on 4. The gain falls with the width, since `Big<N>` multiplies in N² limb products:
  −45% at 960 bits, −45% at 1152, −20% at 1536 and about 0 at 1792, the last three on a scratch build of `Big<N>` for N
  up to 32. Above 960 bits `--fast` stops with a message, and the Python loop is the one to use. Times, the forecast for
  D 200 to 500 and the width table are in the raw folder `I1332-fast-dh370`.
- **LU and matrix product.** Both come from multidouble 10.9.0. On solution 10 at D = 78.3027 (152 points, 768 bits) a
  run prints the same digits as with the crate's own versions and takes 17% and 29% less time in two pairs of runs (raw
  folder `I1332-outerfast-mm5`).
- `compare` reads the cone data from `OUTER_CONE` (a file) when it is set, and `--fast` runs `OUTER_FAST` when it is
  set.

## 4. Open

- The approach to D = 3 (solution 1 at D 3.05 did not finish in 4 hours on 480 points), and solutions 4 and up near
  their lowest D, where the runs lose more than 150 digits.
- What sets the sizes of the two parts of the wave on the horizon ([HORIZON_WAVE.md](HORIZON_WAVE.md) 3 to 5). The mean
  mass outside the cone gives the wave to 2% at D 4 and 5 and misses from D 10.
- Whether the wave tends to a constant at large D, and to which. It changes by 3% to 9% over D 55 to 150.
- What lies past the horizon. The solution is not unique there [1].

## 5. Commands

From the root, with python-flint's or any other environment that has numpy, gmpy2 and sympy:

```
python solver/cauchy/equations.py
python solver/cauchy/outer_patch.py check
python solver/cauchy/outer_patch.py check --fast
python solver/cauchy/outer_patch.py compare 4:64 --bits=483 --J=53 --Jc=240 --tol=1e-60 --s0=0.12 --send=12 --fast
python solver/cauchy/outer_patch.py run 10:48 --s0=0.1
python solver/cauchy/horizon_phase.py check
python3 solver/cauchy/plot_cauchy.py
```

Raw output: folder I1332-horizon of the second raw-data repository, with the options of every run. The runs above D = 50
with two starts are in I1332-horizon-harmonics and I1332-horizon-reruns. It also holds the stored solutions of the 27
dimensions whose data on the cone are not in `data/cone_data.csv`.

[1] J. M. Martín-García and C. Gundlach, *Global structure of Choptuik's critical solution in scalar field collapse*,
Phys. Rev. D 68, 024011 (2003), arXiv:gr-qc/0304070, Eqs. (36), (42) and (63). Christian Ecker, Florian Ecker, Daniel
Grumiller and Tobias Jechtl, arXiv:2602.10185, Sec. 8.3, pose the question for every D.
