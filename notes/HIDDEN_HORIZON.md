# The horizon at complex distance, and what ends the light rings (#1335)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). n = D − 2, Δ is the
echoing period. Light rings are the closed null geodesics of [RING_MAP.md](RING_MAP.md); the last pair of a solution is
the one that ends at the largest D. r is the areal radius, W = |∇r|² = 1 − 2m/r^(n−1), and W = 0 is an apparent horizon.
φ is the scalar field with R_ab = 2n ∂_aφ ∂_bφ, and ψ = √2 φ. Code
[hidden_horizon.py](../solver/newmath/hidden_horizon.py), tables `solver/newmath/hidden_horizon_*.csv`.

**Verdict.**

- **The end of the light rings follows from the curvature of a two-dimensional metric, without following any light**
  (section 3). One number ω per state must be at most 0 for a light ring to exist (*derived*). It gives an upper bound
  for the D where the last pair ends: 3.4639, 3.7590, 3.9475 and 4.0935 for solutions 1 to 4. The next order gives an
  estimate: 3.46269, 3.7422, 3.8812 and 3.9346, against ends at 3.46268, 3.7412, 3.87042 and 3.92747 (*numerical
  evidence*).
- **On a light ring the angle average of W is close to (n − 1)/n, not to (n − 1)/(n + 1)** as around a static black hole
  (section 2). Three exact identities say what makes the difference (*derived*).
- **The horizon at complex distance ends in the singular time of the center** (section 5). It leaves it with
  r = (D − 1) times the proper time from the singularity (*derived* for a homogeneous singularity, *numerical evidence*
  for solutions 1 to 4).
- **It has no part in the end of the rings.** There it is 1.3 to 2.0 radians of the light's own angle away from them.
- **r/T = 0.55 is no law** (section 4). The number depends on the slice and on the solution.

![Where the light rings end, and where the horizon at complex distance ends](../solver/newmath/hidden_horizon.svg)

## 1. Quantities that need no coordinates

The metric is r² (h + dΩ_n), with h two-dimensional. A null geodesic is a timelike geodesic of h, and its proper length
is the angle it turns through ([RING_STATIC.md](RING_STATIC.md), section 1). h is the same after half a period, so it
lives on a cylinder, and a light ring is a closed timelike geodesic on it. Everything below is a length, a curvature or
an average on that cylinder.

A prime is the derivative along the ray with respect to the angle, ρ = ln r, and s is the unit normal of the ray in h.
Then every light ray obeys (*checked symbolically*, `derive`)

```math
\rho''=\rho'^2+\tfrac12\left[(n+1)W-(n-1)-\psi'^2-(s\psi)^2\right],\qquad K=n-1+n\left(\rho'^2-\psi'^2-\rho''\right),\qquad (s\rho)'=\rho'\,(s\rho)-\psi'\,(s\psi).
```

K is the curvature of h: a neighboring ray at the distance J obeys J″ = K J. The first equation is the evolution of the
area along a photon surface (Claudel, Virbhadra and Ellis), with the field equations put in. By the second one, the
stability of a light ray depends only on how r and φ change along it.

The same rings in two gauges (`gauge`; polar gauge from the states of `I1231-macm3`):

| D, ring | | polar | double-null |
|---|---|---|---|
| 3.45, inner | average of W over the angle | 0.390413 | 0.390413 |
| | average of W over the time of the slices | 0.3521 | 0.3914 |
| 3.45, outer | average of W over the angle | 0.354056 | 0.354056 |
| | average of W over the time of the slices | 0.3296 | 0.3581 |
| 3.5, complex | average of W over the angle | 0.390546 + 0.029903i | 0.390546 + 0.029903i |

So 0.352 and 0.330, read earlier for D = 3.45, belong to the polar slices. The turns, the trace and the averages of ρ′²
agree in the two gauges to 5×10⁻⁶ as well.

## 2. What stands in place of W = (n − 1)/(n + 1)

On a closed ray the average ⟨ρ″⟩ over the angle is 0. With K from section 1,

```math
\langle W\rangle=\frac{n-1}{n}-\frac{1}{n+1}\left[\frac{\langle K\rangle}{n}+\langle\rho'^2\rangle-\langle(s\psi)^2\rangle\right],\qquad \langle K\rangle=n-1+n\left(\langle\rho'^2\rangle-\langle\psi'^2\rangle\right).
```

Both hold on real and on complex rings (*derived*). In static vacuum ψ = 0, ρ′ = 0 and K = n − 1, which gives (n − 1)/(n
+ 1). In the static scale-invariant solution K = 0, which gives (n − 1)/n: there light circles at every radius
([RING_STATIC.md](RING_STATIC.md)). The rings of the DSS solutions are near this second case, and nearer the higher the
solution.

Where the last pair ends (`hidden_horizon_rings.csv`, mean of the pair, interpolated in D):

| solution, D | turns | (n − 1)/(n + 1) | (n − 1)/n | ⟨W⟩ | ⟨ρ′²⟩ | ⟨ψ′²⟩ | ⟨(sψ)²⟩ | ⟨K⟩ |
|---|---|---|---|---|---|---|---|---|
| 1, 3.4627 | 0.983 | 0.188 | 0.316 | 0.377 | 0.116 | 0.432 | 0.266 | 0.0003 |
| 2, 3.7412 | 1.511 | 0.270 | 0.426 | 0.450 | 0.284 | 0.706 | 0.355 | 0.0073 |
| 3, 3.8704 | 2.026 | 0.303 | 0.465 | 0.477 | 0.335 | 0.785 | 0.382 | 0.0275 |
| 4, 3.9275 | 2.603 | 0.317 | 0.481 | 0.485 | 0.351 | 0.810 | 0.386 | 0.0433 |

At the end K averages nearly to 0. That is what the end means: two merging rings are neighbors with J″ = K J and J > 0,
so ⟨K⟩ = ⟨(J′/J)²⟩, which is small when K changes little along the ring. In words: a pair ends where the field changes
along the ray at the rate

```math
n\,\langle\psi'^2\rangle\approx n-1+n\,\langle\rho'^2\rangle .
```

On the outer ring of each pair the field is slower and ⟨K⟩ is positive, at every D of the table.

## 3. The end of the rings from the curvature

**The number ω.** Carry a direction once around a closed curve on the cylinder, by parallel transport in h. It comes
back boosted by ω. A light ring carries its own tangent, so ω = 0 on every light ring. Between two closed curves,

```math
\omega(C_2)-\omega(C_1)=\int K\,dA\quad\text{over the strip from }C_1\text{ out to }C_2
```

(Gauss–Bonnet). The curvature between two light rings therefore adds up to 0. ω itself is the closed integral of a
1-form made of W and ψ only (*checked symbolically*):

```math
\omega=\oint\frac{1}{\sqrt W}\left\{\tfrac12\left[(n+1)W-(n-1)-\psi_0^2-\psi_1^2\right]U-\psi_0\psi_1\,N\right\},
```

with N the unit vector along ∇r, U the one across it, and ψ_0, ψ_1 the derivatives of ψ along U and N.

**The bound (*derived*).** At the center K = −1 and ω is infinite. Going out, ω falls while K < 0 and rises where K > 0.
So the least ω belongs to the curve C₀ where K first turns positive, up to a small correction where K is negative again
further out. The program adds up K in every column of constant t and takes the least sum, so its number bounds ω of
every closed timelike curve inside ξ = 0.8 from below. If it is positive, no light ray closes there, after any number of
half periods. It is positive at every stored state above the bound, up to D = 6 for solutions 2 to 4 and to D = 10 for
solution 1.

**The estimate (second order).** Let a be the outward acceleration of C₀, L its length and K_y the outward slope of K. A
ray at the small distance y from C₀ obeys y″ = −a + K_y y²/2. With v″ = −(a − ⟨a⟩), closed solutions exist when

```math
\omega(C_0)+L\left[\tfrac12\langle K_y v^2\rangle-\frac{\langle K_y v\rangle^2}{2\langle K_y\rangle}\right]\le 0 .
```

| solution | rings end at D | bound | estimate | estimate − end |
|---|---|---|---|---|
| 1 | 3.46268 | 3.4639 | 3.46269 | +0.00001 |
| 2 | 3.7412 | 3.7590 | 3.7422 | +0.0010 |
| 3 | 3.87042 | 3.9475 | 3.8812 | +0.0108 |
| 4 | 3.92747 | 4.0935 | 3.9346 | +0.0071 |

Nothing is fitted in the bound and the estimate. Their values are *numerical evidence*. The end of solution 4 was known
only as "near 3.93" when both were computed. It was then found by following its pair from D = 3.6: two real rings at D =
3.927, a complex pair at 3.929 (states interpolated in D; leaving out an outer state moves the end by at most 6×10⁻⁵).
The ends of solutions 1 to 3 are those of [RING_MAP.md](RING_MAP.md) and [RING_END.md](RING_END.md).

Solution 4 solved with 96 harmonics in place of 128 (D = 3.9) and 192 (D = 4) gives the same ω and estimate to 10⁻⁶. A
second sampling of the fields, on a smaller range of ξ with fewer points and half the times, moves the estimate by at
most 4×10⁻⁶ for solutions 1 to 3 and by 4×10⁻⁴ for solution 4 at D = 3.9. That is 2×10⁻⁴ in D.

The estimate is best for solution 1, where a is small. For solutions 3 and 4 the largest v is 0.7 to 1.1, so terms of
higher order count. For comparison, light followed in the background averaged over the half period ends its last pairs
at 3.4604, 3.7376 and 3.8984 for solutions 1 to 3 ([RING_RESONANCES.md](RING_RESONANCES.md), section 2).

**Far out.** At ξ = 0.8, near the past light cone, ω is 2 arcoth √(D − 1) within 0.3 % for solutions 3 and 4 at every D
from 3.35 to 5. At D = 6 it is 1 to 3 % above. That is the boost of one exact reversal
([REVERSAL_FORMULA.md](REVERSAL_FORMULA.md)). So the curvature between a light ring and the outer region adds up to that
boost.

**The horizon.** The 1-form of ω has a simple pole at W = 0, with the period iπ. The horizon at complex distance is a
branch line of ω. It carries no condition for the end of the rings.

**Why the rings of higher solutions last longer.** At one D the least ω falls by nearly equal steps from one solution to
the next as the period grows: 0.852, 0.532, 0.135 and −0.270 at D = 4, for the half periods 1.72, 3.85, 5.66 and 7.51.
[CORE_RINGS.md](CORE_RINGS.md) takes this apart into what one reversal adds and what the time between two reversals
takes away.

## 4. r/T at the reversal

T is the proper time left at the center. "The ring at the reversal of the center" needs a choice of slice. For the last
pair, just above its end (real part of r/T):

| solution, D | polar slice | radar time | ray leaves at the reversal |
|---|---|---|---|
| 1, 3.4645 | 0.580 | 0.569 | 0.498 |
| 2, 3.746 | 0.734 | 0.710 | 0.636 |
| 3, 3.876 | 0.761 | 0.733 | 0.690 |
| 4, 3.929 | 0.789 | 0.755 | 0.726 |

The radar time is the mean of the center's times at which a radial ray leaves for the ring and returns from it.

For solution 1 the value just above the end is 0.58 on the polar slice. 0.55 had been read where the center's clock runs
fastest, not at the reversal. It hardly moves with D, for a simple reason. The real part of a complex pair is the mean
of the two rings carried on, a smooth function of D, and for solution 1 this mean changes little: 0.584, 0.583, 0.580,
0.578, 0.562, 0.550 at D = 3.3, 3.4, 3.46, 3.5, 3.725 and 3.9 (polar slice). The other solutions have other values, so
0.55 or 0.58 is chance.

## 5. The horizon ends in the singular time of the center

**Where it can end (*proved*).** At a regular point of the center W = 1. So the horizon W = 0, continued to complex
time, can reach the center only at a singular time.

**How it leaves it (*derived*).** Near its nearest singular time t* the center is a homogeneous collapse with the scale
factor η^(1/n), η the conformal time from the singularity. Its field has the strength √(n + 1)/n in η, or 1/√(D − 1) in
ln T ([CENTER_POLE.md](CENTER_POLE.md), which also finds the cut that makes the fits of the strength below up to 1.4 %
high). There r_v = 0 lies at the conformal distance −nη and r_u = 0 at +nη. Both have

```math
r=(D-1)\,|T-T_*| .
```

**The states.** r_v is known at real ξ and complex t by a rational fit in e^(it), and its zero in ξ by a second one. The
table follows it from the reversal, at a real time, on the straight way to t* (`pole`). "Ratio" is ξ over the derived
−nμ(t − t*), which must go to 1. The last two columns use a cubic through the track at 0.7 to 0.95 of the way, and no
value of t* but for the unit.

| solution, D | strength at t* over the derived one | r/T of the horizon at the reversal | ratio at the reversal | half way | at 0.9 | track meets the center at | slope there over the derived one |
|---|---|---|---|---|---|---|---|
| 1, 4 | 1.0006 | 0.269 | 0.688 | 0.804 | 0.952 | 0.9999 | 1.001 |
| 2, 4 | 1.0016 | 0.236 | 0.695 | 0.813 | 0.958 | 0.9998 | 1.004 |
| 3, 4 | 1.0011 | 0.213 | 0.694 | 0.811 | 0.958 | 0.9997 | 1.006 |
| 4, 4 | 1.0135 | 0.201 | 0.693 | 0.809 | 0.949 | 0.9968 | 1.033 |
| 1, 3.475 | 1.0013 | 0.161 | 0.809 | 0.890 | 0.977 | 0.9999 | 1.002 |
| 2, 3.53125 | 1.0113 | 0.148 | 0.798 | 0.884 | 0.965 | 0.9984 | 1.004 |
| 3, 3.5 | 1.0062 | 0.121 | 0.809 | 0.892 | 0.973 | 0.9989 | 1.007 |
| 4, 3.8 | 1.0046 | 0.166 | 0.733 | 0.840 | 0.952 | 0.9978 | 1.009 |
| 1, 6 | 1.0012 | 0.507 | 0.469 | 0.613 | 0.866 | 1.0008 | 0.968 |

At the reversal itself the ratio is nearly the same for all solutions at one D: 0.688, 0.695, 0.694, 0.693 for solutions
1 to 4 at D = 4. We did not derive that number.

**The distance to the light ring.** A ring's angle can be continued to complex values along the ring. W vanishes there
at some complex angles. The part of the nearest one across the ring's own period is a distance that needs no
coordinates. At the ends of the pairs it is 1.98, 1.41, 1.34 and 1.33 rad for solutions 1 to 4. It changes smoothly
through the end and has no zero.

## 6. Predictions and outcomes

Written down before each run.

| prediction | outcome |
|---|---|
| the identities hold on every ring, in both gauges | held |
| ⟨W⟩ at D = 3.45 is 0.35 to 0.37 and 0.32 to 0.34 | **missed**: 0.390 and 0.354 |
| ω = 0 on every ring | held, to 6×10⁻⁴ at the worst of 126 rings (1.5×10⁻⁷ at the median one) |
| the bound lies above the end by at most 0.0008 (solution 1) and 0.005 (2, 3) | above it: held; the sizes **missed**: 0.0012, 0.018, 0.077 |
| the bound for solution 4 is 4.05 to 4.10 | held: 4.0935 |
| the estimate misses the ends of solutions 1 to 3 by at most 0.0005, 0.005, 0.02 | held |
| solution 4 ends at 3.885 to 3.915, the estimate corrected by the trend of its misses | **missed**: 3.9275; the plain estimate was nearer |
| r/T = 0.55 is chance | held |
| the horizon arrives within 1 % of the way from t*, with the derived slope | held at 13 states: 0.4 % and 4 % at worst |
| ξ is within 2 % of the derived line at 0.95 of the way | **missed** by 0.2 to 1.3 % |
| the distance to the horizon stays finite and smooth through the end | held |

## 7. Checks

| command | a plain run | mutation, exit 1 |
|---|---|---|
| `derive` | the equations of sections 1, 3 and 5, sympy | `sign`, `slope` |
| `planted` | a zero, a horizon that ends in a singular time, a merger, all with known answers | `zero`, `time`, `pair` |
| `rings --solution=k` | identities, ω = 0, the trace from K alone, the end | |
| `omega --solution=k` | K < 0 inside C₀, bound above the estimate | |
| `pole` | residue at t*, slope | `zero` |
| `gauge` | averages in two gauges agree, time means do not | |
| `check` | the statements above, from the tables | `matter`, `end`, `bound`, `pole`, `shift` |
| `plot_hidden_horizon.py --check` | one dot per table point | `drop` |

From the repository root, with the two data repositories cloned beside it:

```bash
python3 solver/newmath/hidden_horizon.py sample --raw2=../choptuik-large-d-raw2 --out=/tmp/hidden
python3 solver/newmath/hidden_horizon.py omega --bg=/tmp/hidden --solution=1
python3 solver/newmath/hidden_horizon.py rings --bg=/tmp/hidden --solution=1
python3 solver/newmath/hidden_horizon.py pole --bg=/tmp/hidden
python3 solver/newmath/hidden_horizon.py gauge --bg=/tmp/hidden --raw=../choptuik-large-d-raw --out=/tmp/hidden/polar
python3 solver/newmath/hidden_horizon.py check
python3 solver/newmath/plot_hidden_horizon.py --check
```

The rings agree with those of RING_MAP.md, which come from another program on the same states. The trace of the return
map and that of J″ = K J are two computations.

**Not readable.** The horizon near t* at solution 1, D = 3.2, and solution 4, D = 3.5 and 3.6: the strength at t* comes
out 1.7 to 18 % off, so those states carry errors that grow on the way. Solution 5 at D = 6: the fit jumps between two
zeros. Above D of about 4.2 the curve K = 0 no longer closes. There only the least ω is given, not the estimate.

**Not done.** The lower pairs of rings, which end far below the bound ([RING_RESONANCES.md](RING_RESONANCES.md)). The
third order of the estimate. An enclosure of ω, which would make the bound a computer-assisted proof. Solutions 5 and
up. The ratio of section 5 at the reversal.

## 8. Prior work

Read as abstracts and search summaries, not in full.

- C.-M. Claudel, K. S. Virbhadra and G. F. R. Ellis, J. Math. Phys. 42, 818 (2001), gr-qc/0005050: photon surfaces, and
  a second-order equation for the area of one in a nonstatic spherical spacetime.
- C.-K. Qiao and M. Li, Phys. Rev. D 106, L021501, arXiv:2204.07297: circular photon orbits of black holes by a
  geometric method in place of the effective potential.
- C.-K. Qiao, Eur. Phys. J. C 85, 191 (2025), arXiv:2407.14035: photon spheres near spherical black holes from the
  intrinsic curvatures of the optical geometry; stable and unstable ones alternate.
- D. Díaz-Guerra, Á. Rincón and D. Rubiera-Garcia, arXiv:2606.01916: photon spheres in dynamical spherical spacetimes
  from the gradient of the areal radius.
- Two searches found no light rings of a self-similar scalar field treated this way. This is not a claim that none
  exist.
