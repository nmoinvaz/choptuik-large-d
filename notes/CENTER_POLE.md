# The pole of the field at the center beside each reversal (#1326)

Written by Claude under Nathan Moinvaziri's direction.

At the center, T is the proper time left, $`F = \sqrt2\,d\phi/d\ln T`$ is the rate of the field, h is half the echoing
period, $`n = D - 2`$ and $`s = \sqrt{D-1}`$, as in [REVERSAL_CORE.md](REVERSAL_CORE.md). F is real for real T. Beside
each reversal of the field it has a pole at $`\ln T = u_0 \pm i\delta`$. The *strength* is the size of the residue.

**Verdict.**

1. **The strength of the pole is 1/√(D − 1)** (derived by hand, *checked symbolically*). At the pole the center is a
   homogeneous collapse of a massless field. At D = 4 the value and the terms left out are Belinskii and Khalatnikov's
   of 1973[^bk].
2. **The solutions meet it** (*numerical evidence*). At 250 states of solutions 1 to 5, D from 3.000006 to 11, the
   median difference is 5×10⁻⁵.
3. **A cut starts at the pole.** Next to 1/x stands $`x^{(D-3)/(D-1)}(A + B\ln x)`$, x the distance from the pole in
   ln T. The power is derived. A reading that leaves the cut out finds the strength up to 2 % too high.
4. **The two largest rates beside a reversal give δ to better than 1 %** (*numerical evidence*):
   $`K = \delta\sqrt{F_+F_-}`$ is nearly the same for solutions 2 to 5 at one D up to 10. It is not exactly the same.
5. **K is derived in one limit, D = ∞ and a high solution number** (by hand, *formal*):
   $`K s = a\,\mathbf K(\sqrt{1-a^2}) = 1.5493`$, with a = 0.97285 from the matching condition of the scaling law of the
   periods and no fitted number. The computed solutions at D = ∞ rise toward it, from 1.363 for Choptuik's to 1.537 for
   solution 125.
6. **At finite D, K is not derived.** Near D = 3 the equations at the center leave it open. A pole pair alone gives
   K s = 1.

![Top: the field's rate at the center over one echo and its poles at complex time. Bottom: the strength of the pole against the dimension](../solver/newmath/center_pole_poles.svg)

## 1. The strength

The scalar has $`R_{ab} = 2n\,\partial_a\phi\,\partial_b\phi`$. Let t be the proper time at the center, counted from the
singular point. For a homogeneous and isotropic collapse, $`ds^2 = -dt^2 + a(t)^2\,dX^2`$, the constraint is
$`(n+1)H^2 = 2\dot\phi^2`$ with $`H = \dot a/a`$, and the wave equation gives $`\dot\phi \propto a^{-(n+1)}`$. So

```math
a \propto t^{1/(n+1)},\qquad \sqrt2\,\dot\phi = \pm\frac{1}{\sqrt{n+1}\;t} .
```

With $`T = T_s + t`$ this is $`F = \pm\frac1s\,\frac{T}{T-T_s}`$, a simple pole in ln T with the residue ±1/s.

A singular point of the equations at the center need not be of this kind. It is one if the singular set is smooth and
spacelike there, continued to complex time. Damour, Henneaux, Rendall and Weaver[^dhrw] prove that analytic solutions
with such leading terms exist with all the free functions of the general solution, at any D ≥ 3 (their Theorem 10.2). At
a regular center all space directions are equivalent, so all their exponents are 1/(D − 1) there. That the DSS solutions
have such a point is what section 3 tests.

At D = 4 Belinskii and Khalatnikov[^bk] have the exponents $`p_1+p_2+p_3 = 1`$, $`p_1^2+p_2^2+p_3^2 = 1-q^2`$ and
$`|q| \le \sqrt{2/3}`$ (their (2.8) and (2.9)). The largest |q| belongs to three equal exponents. In the units here it
is 1/√3.

## 2. The cut

At a regular center, with $`\phi = \phi_0(t) + \phi_2(t)\,r^2/2`$, the field equations give

```math
(n+1)\,\frac{\ddot a}{a} = -2n\,\dot\phi_0^2,\qquad \ddot\phi_0 + (n+1)\,\frac{\dot a}{a}\,\dot\phi_0 = (n+1)\,\frac{\phi_2}{a^2} .
```

Small departures from section 1 go like $`t^\lambda`$ with $`\lambda = -1`$, a shift of t, or
$`\lambda = p = 2(D-2)/(D-1)`$, the curvature of space. The term with $`\phi_2`$ has the same power p, which makes a
logarithm:

```math
\sqrt2\,\dot\phi_0 = \pm\frac{1}{s\,t}\Big[1 + (A + B\ln t)\,t^{\,p} + O(t^{2p}\ln^2 t)\Big] .
```

B is fixed by $`\phi_2`$, and A is free. All of this is *checked symbolically* for general n, and the two equations from
the Ricci tensor at n = 2 and 3 (`exact`). At D = 4 the exponent p = 4/3 is the step between the orders of the
quasi-isotropic solution of a stiff fluid[^kks], and the terms that Belinskii and Khalatnikov leave out are "of order
$`t^{-2p_\alpha}\ln t`$".

So beside the pole F has a cut $`x^{p-1} = x^{(D-3)/(D-1)}`$, times a logarithm. The exponent is 0 at D = 3, 1/3 at
D = 4 and 1/2 at D = 5.

**In the Fourier coefficients** of F in ln T, with $`K = \pi k/h`$ for the odd k,

```math
|c_k|\,\frac{h}{2\pi}\,e^{K\delta} = \frac1s\,\Big|1 + \frac{(-iK)^{-p}}{\Gamma(1-p)}\big[A + B(\psi(1-p) - \ln(-iK))\big] + \dots\Big| .
```

The strength read at a finite Kδ is therefore off by about $`(K\delta)^{-p}`$. For 64-bit data Kδ ends near 25.

## 3. The states against it

Two readings of the pole, which share only F(ln T):

- **harmonics:** a least-squares fit of the formula above to the Fourier coefficients, with strength, δ, u₀, A and B
  free. The coefficients come from the trapezoid rule in the state's own time.
- **fraction:** a rational fit of F on the real axis (AAA[^aaa]). It uses nothing of sections 1 and 2.

| D | states | difference of strength × s from 1, median | largest |
|---|---|---|---|
| 3.000006 to 3.03 | 138 | 2.2×10⁻⁵ | 1.3×10⁻² |
| 3.03 to 3.9 | 36 | 1.1×10⁻³ | 2.9×10⁻² |
| 3.9 to 6 | 55 | 1.6×10⁻⁴ | 1.2×10⁻³ |
| 6 to 11 | 21 | 4.1×10⁻⁵ | 8.8×10⁻⁴ |

- **The strength** differs from 1/s by 5.2×10⁻⁵ (median) at the 250 of 296 states whose harmonics are clean to
  Kδ = 14. 96 % are within the larger of 3×10⁻⁴, twice the error of the fit, and the difference between two
  files of the state. The largest difference, 2.9×10⁻², is at a state below D = 3.9 on a coarse grid.
- **The error of δ** is the change with the order of the fit, or the noise, whichever is larger: 10⁻⁶ to 10⁻⁵ at a clean
  state. The two readings of δ agree within 2×10⁻⁵ (median) and 3×10⁻³ (all).
- **Another program.** Choptuik's solution at D = 4 from this repository's polar-slice program, with another form of the
  equations, other coordinates and another grid, gives the same δ = 0.2177424 to 10⁻⁷ and the strength 0.99983
  (`program`).
  T is a proper time, so δ does not depend on the coordinates.
- **The fraction** gives a strength 0.1 % too high (median) and 1.3 % at most, less for a finer fit. It puts its further
  poles along the cut (small dots in the graph).
- **The exponent.** With one power, no logarithm and Kδ > 12, the strength is 1/s for the power 1.30 to 1.32 at D = 4
  and 1.67 at D = 8.5, where 1.333 and 1.733 are derived. Over 26 states the difference is −0.02 to −0.14, and the slope
  against the derived value is 0.99. With the logarithm in the fit the exponent is not fixed by the data.
- **Next to D = 3 the test of the exponent is blind.** There A and B make the correction imaginary, and it shifts only
  the phase.
- **A test of a state.** The strength needs the state's harmonics to about 10⁻¹⁰. States with larger errors read 0.9 to
  1.1, while their δ is still good to 10⁻⁴.

*Prior work on singular points of these solutions:* Reiterer and Trubowitz[^rt] choose their domain in ξ to avoid
"singularities (e.g. poles) that the complex analytic extension of the Choptuik spacetime may have" (p. 6). They give no
place.

## 4. The two peaks

$`F_-`$ and $`F_+`$ are the largest rates in the half echo before and after a reversal.

![Top: the rate through a reversal, with its two largest values. Bottom: delta times the root of their product against the dimension](../solver/newmath/center_pole_peaks.svg)

| D | K s, solution 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| 3.02 | 1.0077 | 1.0066 | 1.0030 |  |  |
| 3.05 |  | 1.0132 | 1.0108 |  |  |
| 3.2 | 1.0578 |  | 1.0432 | 1.0433 |  |
| 3.5 | 1.1104 |  | 1.0915 | 1.0920 |  |
| 4 | 1.1741 | 1.1484 | 1.1471 | 1.1477 |  |
| 5 |  |  | 1.2136 | 1.2135 |  |
| 6 |  |  | 1.2550 | 1.2535 | 1.2543 |
| 7 |  |  | 1.2855 |  | 1.2815 |
| 10 |  |  | 1.3459 | 1.3391 |  |

- Against solution 3 at the same D, solution 2 differs by +0.11 to +0.61 %, solution 4 by −0.51 to +0.05 % and
  solution 5 by −0.40 to −0.06 %. δ is good to 10⁻⁴ or better, so these differences are real.
- Choptuik's solution lies 1.6 % higher at D = 3.4 and 2.3 % at D = 4.
- The largest rate alone does not do it: $`\delta F_+ s`$ differs by up to 3 % between the solutions.

**Why one curve, nearly** (by hand). In units of δ, with $`z = (\ln T - u_0)/\delta`$ up to sign, write
$`s\,\delta F = 2z/(1+z^2) + b(z)`$: a pole pair and the rest. For small b the peaks are $`1 + b(1)`$ and $`1 - b(-1)`$
to first order. A constant b, which is what a slow change of the field from outside adds, drops out of the product. What
is left is $`K s \approx 1 + b_1 - b_0^2/2`$, with $`b_0 = b(0)`$ and $`b_1 = b'(0)`$. So the part that differs most
between the solutions enters K only at second order. The ratio $`F_+/F_-`$ shows that part: 1.08 to 1.15 near D = 5 and
1.18 to 1.30 at D = 4 for solutions 2 to 4.

**Why K is not derived at finite D.** At D = 3 the radius can be taken as a coordinate, and the field solves the flat
wave equation in 2 + 1 dimensions (*checked symbolically*). Any regular function of time is then allowed at the center
beside the pole pair, so b is not fixed there. The solutions show it: for D − 3 below 0.01, K s runs from 0.989 to
1.003. At D > 3 it would take A, B and all later terms, which hold the field's derivatives in space at the pole.

- *What is known in closed form* is one case at D = 3: $`\phi = \mathrm{Re}\ln(w + \sqrt{w^2-r^2})`$, $`w = t + id`$,
  gives $`\sqrt2\,\dot\phi = \sqrt2\,t/(t^2+d^2)`$ at the center: a pole pair of strength 1/√2 and nothing else, so
  K s = 1.
- *A sum* (by hand, conditional on F being analytic away from the imaginary axis). A reversal that is symmetric in time
  and has a self-similar core of rate s before and after it has $`\sqrt2\,\dot\phi \to -s/t`$ far away. The pole pair
  gives 2/s of that s. The cuts hold the rest, $`(D-3)/\sqrt{D-1}`$. They vanish at D = 3. If they have one sign, they
  raise K s above 1 for D > 3.

## 5. The limit of high dimension

At D = ∞ and for a high solution number, the center follows an exact solution of mean curvature flow in the Minkowski
plane, the curve $`\sin y = a\sin x`$ of Halldorsson[^hall]. The field is the direction of the curve and the proper time
its length. That is the argument behind the scaling law of the periods (*formal*: orders of magnitude, no error bounds;
the family paper, appendix on the law). With the length $`\ell = a'v`$, $`a' = \sqrt{1-a^2}`$, one finds
$`x = \mathrm{am}(v,a)`$ and

```math
\frac{d(\text{direction})}{d\ell} = -\frac{a}{a'}\,\mathrm{sn}(v, a) .
```

- **The pole.** sn has its poles at $`v = i\,\mathbf K(a')`$, with the residue 1/a. So the direction's rate has the
  residue 1: the strength 1/s of section 1, from another exact solution. There is no cut at this order.
- **K.** The largest value is a/a′ and the distance $`a'\,\mathbf K(a')`$, so $`K s = a\,\mathbf K(a')`$, **K** the
  complete elliptic integral of the first kind. It would be 0 at a = 0 and π/2 at a = 1.
- **a** follows from the law's first matching condition, which at D = ∞ says that the finite part of
  $`\int C^2\,dS/S^2`$ vanishes. It gives a = 0.972852. The same solution gives 1.89506 for the step of ω² per solution,
  the family paper's number.

![K s of the solutions at D = infinity against the solution number, with the derived limit](../solver/newmath/center_pole_limit.svg)

| solution | 1 | 2 | 4 | 10 | 20 | 50 | 100 | 125 | limit |
|---|---|---|---|---|---|---|---|---|---|
| K s | 1.3631 | 1.4315 | 1.4710 | 1.5006 | 1.5149 | 1.5282 | 1.5351 | 1.5368 | 1.5493 |
| δ/h | 0.4548 | 0.3971 | 0.3557 | 0.3207 | 0.3045 | 0.2917 | 0.2860 | 0.2847 | 0.2769 |

- **The strength** differs from 1/s by at most 1.3×10⁻⁵ for solutions 4 to 125, and the two peaks are equal to 4 digits
  (*numerical evidence*).
- **The limit.** Six fits in the solution number to solutions 20 to 125 put K s at 1.546 to 1.553 and δ/h at 0.273 to
  0.288 for infinite number. The closed values lie inside. The fits say no more than that.
- So K depends on the solution at large D. Only at low D is it nearly one curve.

## 6. Checks

| Check | Result |
|---|---|
| `exact` | the equations of sections 1 and 2 by sympy; the Fourier formula against a numerical integral, 3×10⁻¹⁶ |
| `planted` | six functions with a known pole and cut, on an uneven clock: strength to 5×10⁻⁵, δ to 10⁻⁶; with noise of 10⁻⁹, 6×10⁻³ and 2×10⁻⁵ |
| `program` | δ and the strength at D = 4 from the polar-slice program |
| `strength`, `exponent`, `peaks` | the statements of sections 3 and 4 from `center_pole.csv` |
| `limit` | the closed form of section 5 against `center_pole_infinity.csv` |

These negative controls exit 1: `exact --mutate=sqrtn` (strength 1/√(D − 2)), `source` and `gamma`;
`planted --mutate=strength` (1 % too strong), `noise` (10⁻³) and `cut` (left out of the fit); `program --mutate=clock`
(the slices' time in place of T); `strength --mutate=sqrtn`, `weak` (1 %) and `raw` (the fraction's strength taken as
exact); `exponent --mutate=flat` (1.5 at every D) and `third`; `peaks --mutate=one` (the larger peak alone);
`limit --mutate=shape` (the factor a left out), `sum` (the finite part taken wrongly) and `field` (1 % off).

## 7. Reproduce

`exact`, `planted`, `strength`, `exponent`, `peaks`, `limit` and `plot --check` need only this repository. `read`,
`program` and `shape` need the states. From this repository's root:

```bash
git clone git@github.com:nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
git clone git@github.com:nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
mkdir -p ../core-states
git -C ../choptuik-large-d-raw2 archive 704dd028 I1326-quiet-mm5 I1326-low4-mm5 I1326-s4low-win2 I1326-low5-mm5 | tar -x -C ../core-states
git -C ../choptuik-large-d-raw archive c88f06e8e I1326-lowd-mm5 | tar -x -C ../core-states
git -C ../choptuik-large-d-raw2 archive 272feae3 I1335-hidring-macm3/states/pairs/rts I1335-waves2-surface/in/s2rt I1335-lightpage/states I1328-rt-low-grids | tar -x -C ../core-states
for f in ../core-states/I1328-rt-low-grids/*/states*.tar.xz; do mkdir -p "${f%.tar.xz}" && tar -xf "$f" -C "${f%.tar.xz}"; done
python3 solver/newmath/center_pole.py read ../core-states
git -C ../choptuik-large-d-raw archive c88f06e8e T45-win/hp/data/lowD_states/d4hm15_D4.0000_M192.npz | tar -x -C ../core-states
python3 solver/newmath/center_pole.py program ../core-states/T45-win/hp/data/lowD_states/d4hm15_D4.0000_M192.npz
python3 solver/newmath/center_pole.py shape ../core-states
git -C ../choptuik-large-d-raw2 archive 272feae3 I1326-tones-dh170/states I1326-dseries-dh610/states/n1.txt I1326-k500-mm5/floor I1326-k500-mm5/s110 I1326-k500-mm5/s125 | tar -x -C ../core-states
python3 solver/newmath/center_pole.py limit ../core-states
python3 solver/newmath/center_pole.py plot
```

[^bk]: V. A. Belinskii and I. M. Khalatnikov, *Effect of scalar and vector fields on the nature of the cosmological
    singularity*, Sov. Phys. JETP 36, 591 (1973).
[^dhrw]: T. Damour, M. Henneaux, A. D. Rendall and M. Weaver, *Kasner-like behaviour for subcritical Einstein-matter
    systems*, Ann. Henri Poincaré 3, 1049 (2002), gr-qc/0202069. For D = 4: L. Andersson and A. D. Rendall, *Quiescent
    cosmological singularities*, Commun. Math. Phys. 218, 479 (2001), gr-qc/0001047 (abstract read).
[^kks]: I. M. Khalatnikov, A. Yu. Kamenshchik and A. A. Starobinsky, *Comment about quasi-isotropic solution of Einstein
    equations near cosmological singularity*, Class. Quantum Grav. 19, 3845 (2002), gr-qc/0204045, Eqs. (5), (35), (41).
[^aaa]: Y. Nakatsukasa, O. Sète and L. N. Trefethen, *The AAA algorithm for rational approximation*, SIAM J. Sci. Comput.
    40, A1494 (2018), arXiv:1612.00337.
[^hall]: H. P. Halldorsson, *Self-similar solutions to the mean curvature flow in the Minkowski plane* R^{1,1}, J. reine
    angew. Math. 704, 209 (2015), arXiv:1212.0276.
[^rt]: M. Reiterer and E. Trubowitz, *Choptuik's critical spacetime exists*, Commun. Math. Phys. 368, 143 (2019),
    arXiv:1203.3766.
