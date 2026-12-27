# Solution 1 from its past light cone to its future one (the Cauchy horizon)

Issue #1332. Written by Claude (Anthropic) under Nathan Moinvaziri's direction.

Our solvers stop at the past light cone of the singular point. This note carries solution 1 on from there to the future
light cone, the Cauchy horizon, for 3.3 ≤ D ≤ DTOP. Status of every number below: *numerical evidence*.

## 1. Result

- Near the horizon the scalar field is a smooth part plus a part of size $`y^{1+\varepsilon}`$, where y is the distance to
  the horizon, and

```math
1+\varepsilon=\frac{D-2}{2\,(1-x)} .
```

- Here x is the mean of 2p² on the horizon, and p is the slope r dφ/dr of the field along it. In flat space x = 0. In every
  D computed x is below 1.6×10⁻⁶, so ε is (D − 4)/2 almost exactly. The table gives what is left over.
- **D ≥ 4: the field's slope stays finite at the horizon**, and the field is smoother there the higher D is. At D = 4 this
  rests on x alone: ε = 1.471043997×10⁻⁶. Martín-García and Gundlach [1] found 1.4710439(8)×10⁻⁶.
- **D < 4: the slope across the horizon grows without bound**, like $`y^{\varepsilon}`$ with −1/2 < ε < 0, and the
  curvature scalar with it. The change of sign is at x = (4 − D)/2, so within 2×10⁻⁶ of D = 4. The field itself and the
  mass stay finite, since the square of the slope is still integrable for D > 3.
- The wave that runs along the horizon is a nearly pure tone in ln r. Its size √x is largest near D 4.25, falls 55-fold
  to D 60 and then stays level.

![The exponent at the Cauchy horizon, and the size of the wave that runs along it](../solver/cauchy/data/cauchy_horizon.svg)

TABLE

The column "left out" is the largest error of the one field equation that the program does not use (section 3).

## 2. Equations

Outgoing cones u = const, s = ln(r/(−u)), τ = −ln(−u), n = D − 2, b = a², g = (n − 1)(b − 1). p and m are r dφ along the
outgoing and the ingoing ray, and K = r/(u ∂r/∂u) is 1 on the past light cone and infinite on the future one.

```math
b_s=b(2p^2-g),\quad m_s=m-gm-\tfrac n2(p+m),\quad K_s=K(1-g),\quad (1-K)\,p_s=K\,p_\tau+p-gp-\tfrac n2(p+m)
```

One equation is left over, (1 − K) b_s − K b_τ = b(2m² − g). It serves as a check at every step.
[`equations.py`](../solver/cauchy/equations.py) derives all five from the Ricci tensor (*checked symbolically*: the tensor
for n = 2, 3, 4 and the reduction for every n).

**The exponent.** As K → ∞ the fourth equation gives p = P(τ − s), a function of r alone. The second has a periodic solution
forced by P and a free part that falls like $`e^{-(n/2-1+\bar g)s}`$, and K grows like $`e^{(1-\bar g)s}`$. On the horizon the
mean of g is x, by the mean of the first equation over a period. So the free part of m goes like $`K^{-\varepsilon}`$ with
ε = (n/2 − 1 + x)/(1 − x), and the distance to the horizon goes like 1/K. At n = 2 this is Eq. (42) of [1], and the argument
is theirs. For D < 4 it needs the free part to be there. It is: from K ≈ 10¹¹ to 10¹⁷
the largest |m| grows like K^0.3500 at D 3.3 and like K^0.2000 at D 3.6.

**Curvature.** The curvature scalar is proportional to p m/(r² b). p and b tend to finite periodic functions, so it grows
like m.

## 3. Method

[`outer_patch.py`](../solver/cauchy/outer_patch.py) starts from m and Δ on the past light cone, as the stored solves give
them (`data/cone_data.csv`). On that cone p is the solution that is smooth across it, from its power series in s. Taylor
steps in s then lead to s = 36 or 40, where 1/K is below 10⁻¹⁵.

- A part of p that is not smooth at the past cone grows by a factor of about 10³⁶ at D 73. So the arithmetic needs 160 to
  720 bits, and in 64-bit arithmetic the run fails from about D 70 on.
- The pulse gets steeper in τ as D grows. From D 150 on the 48 points of the stored states are too few: the equation left
  out fails by 10⁻⁴ and more. The data on the cone are smooth, so they are carried on more points there (`--points`).

**Checks.**
- `outer_patch.py check` (10 s): D 4 against [1], and D 10 from two starting points of the Taylor steps. The equation left
  out must hold. It passes, and each of `--mutate=delta`, `half` and `sign` makes it fail.
- States of 64 and 192 points at D 4 give the same ε to 1×10⁻⁸ of its value, and two other solves at D 5 and
  D 20.04 agree with their partners in every digit shown.
- What these checks share: one program, one set of equations, and states from our own solvers. No second program has
  repeated the values for D ≠ 4.

## 4. Open

- Solutions 2 and up, and the approach to D = 3.
- What sets the size of the wave on the horizon. It is not exp(−2π²/Δ), the factor a free wave of the echo's frequency
  picks up around a light cone (BEYOND_LIGHT_CONE.md 7): the ratio drifts from 0.2 at D 3.3 to 1.5 at D 74.
- What lies past the horizon. The solution is not unique there [1].

## 5. Commands

From the root, with python-flint's or any other environment that has numpy, gmpy2 and sympy:

```
python solver/cauchy/equations.py
python solver/cauchy/outer_patch.py check
python solver/cauchy/outer_patch.py run 10:48 --s0=0.1
python3 solver/cauchy/plot_cauchy.py
```

Raw output: `I1332-mm5` in the second raw-data repository, with the options of every run in `jobs3.txt`.

[1] J. M. Martín-García and C. Gundlach, *Global structure of Choptuik's critical solution in scalar field collapse*,
Phys. Rev. D 68, 024011 (2003), arXiv:gr-qc/0304070, Eqs. (36), (42) and (63). Christian Ecker, Florian Ecker, Daniel
Grumiller and Tobias Jechtl, arXiv:2602.10185, Sec. 8.3, pose the question for every D.
