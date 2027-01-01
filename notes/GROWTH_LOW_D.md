# The growing modes of solutions 2 to 5 at low D come half a turn of a wave apart (#1326)

Written by Claude under Nathan Moinvaziri's direction.

Notation as in [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md): $`n = D - 2`$, $`s = \sqrt{D-1}`$,
$`w_0 = 2\,\mathrm{arcoth}\,s`$, $`m^2 = 2 - n/4`$, h is half the period, a *rest* is the time between two reversals of
the field, F is the rate $`\sqrt2\,d\phi/d\ln T`$ at the center. Growth rates λ are per unit of −ln T, as in
`solver/rt/data/rt_modes.csv`.

**Verdict.**

@@VERDICT@@

![Left: growth rates of the modes of solutions 2 to 5 against D, with the half-turn rule. Right: the same modes as half turns of the wave, on one straight line](../solver/newmath/growth_low_d.svg)

## 1. All rates of a solution at once

Inside the past light cone the spherical field equations are a flow of one function $`H = \phi + \frac2n r\phi_r`$ on
outgoing cones, in Christodoulou's variables, with $`X = r/R`$, R the radius of the light cone and −ln R the time. A DSS
solution comes back as −H after half a period. The eigenvalues of the linearized map over half a period are
$`e^{\lambda h}`$, for all spherical perturbations and both symmetries at once. H and h come from the stored states. One
least-squares step joins the 12 to 20 pieces of the half period to about $`10^{-10}`$. It leaves h where the state has
it, so **nothing here is a check of a period**.

Three numbers in each list are no modes: twice the rate 0 (the time's origin, and a constant added to φ), and the rate at
which light rays next to the light cone leave it (the free choice of the ray X = 1). The last one is read off the
solution as an average along the light cone and equals $`4\pi\mu/\Delta`$ of [MODE_COUNT.md](MODE_COUNT.md).

**A mode** is a real positive rate that two grids give within 0.2 %. The grids differ in the number of pieces, of points
in every domain, of coefficients kept at the light cone and in the step control.

- *Flat space* has the rates 0, −1, −2, −3, … at every D. They come out to $`10^{-7}`$ at D = 4, 5 and 6 (`selftest`).
- *Another program.* The @@NRT@@ rates of `rt_modes.csv` at these states, found with other unknowns by a search in λ, are
  met within @@RTMISS@@ (`table`).
- *The period.* With h held 0.001 above the stored value for solution 4, @@SHIFT@@

## 2. The table

@@TABLE@@

## 3. Numbers that are no modes

The first version of this tool gave extra multipliers of size about 10 for solution 4 at D = 4, and an earlier search in λ
ended at four complex rates for solution 5 at D = 6. Both are artifacts.

- **Rounding.** The largest multiplier is $`10^{10}`$ times the wanted ones and the matrix is far from normal. If the
  matrices of the pieces are multiplied out, the eigenvalue routine's rounding makes a ring of false numbers. The product
  is therefore never formed: a subspace is carried around and its small matrix is solved with 50 digits. For solution 4
  at D = 4 this alone removes the ring. More points at the light cone had made it larger.
- **The light cone.** A perturbation that behaves like $`(1-X)^p`$ there grows at the rate
  $`\frac n2 - \lambda_g(1+p)`$, $`\lambda_g`$ being the light cone's own rate. For p above 0 it is continuous, but it is
  no regular perturbation. To tell a mode of rate λ from these the map must be right in the first
  $`p = (\frac n2-\lambda)/\lambda_g - 1`$ derivatives at the light cone. For the slowest mode p is 1.7 for solution 4 at
  D = 4 and 7.5 for solution 5 at D = 6, and each derivative costs about two digits.
- **The inside.** On the static solution light rays stand still in X. So false numbers can also sit at the joints of the
  inner domains, and move when these are changed.
- @@LONG@@

## 4. The rule against the table

The rule was found on 31 December at D = 4 with the stored rates of solutions 3 and 4. During a rest a perturbation of
rate λ is a wave $`e^{-\nu\eta} J_{-\nu}(m\rho)`$ in the distance ρ and the boost angle η from the point O of
PERIOD_CLOSURE.md, regular at the light cone, with

```math
\nu = \mu - \frac{\lambda h}{w_0},\qquad \mu = \frac{nh}{2w_0},\qquad \Phi(\nu) = \arg H^{(1)}_\nu(mb) + \pi\nu .
```

The rule says that mode j, the slowest first, lags behind the solution's own wave by

```math
\frac{\Phi(\mu) - \Phi(\nu_j)}{\pi} = j + 0.726\ (j\ \text{odd}),\qquad j + 0.639\ (j\ \text{even}),
```

with b the distance that follows from the size at the center. The two constants are *fitted* to seven modes at D = 4. The
fastest mode j = 2k − 1 needs 0.32 (λ − 2.455) more, also fitted there, to three modes. The forecasts for @@NSTATES@@
states are in `growth_low_d_forecast.csv`, which was committed before the runs.

@@SCORE@@

## 5. Where the half turn comes from

**One condition at the core.** A perturbation has no fixed sign. A linear condition at the core therefore fixes the phase
of its wave modulo π, half a turn, and each further mode adds one. The solution itself has a fixed sign, so its own phase
is fixed modulo 2π. That is why a further solution adds two modes (*formal*: it takes the core for a wall at a fixed
distance ρ and the wave for one with a single index).

**The core is such a wall** (*numerical evidence*, `path`). During a rest the center keeps a constant distance
$`\rho_0`$ from O: @@SPREAD@@ over the middle half of the rest. On such a path the center's rate is

```math
F = \coth\eta ,
```

which is met within @@COTH@@. The distance b of section 4 is another number, 5 % to 25 % larger.

**No free choice is left.** The solution's own wave has a steady size on the wall at one angle only, and there the wave
of a perturbation grows at exactly the rate λ (*by hand*):

```math
\sinh\eta_* = \frac{\sqrt n\,h}{w_0\,\rho_0},\qquad F_* = \coth\eta_* .
```

**The core's phase** (*numerical evidence*, `core`). Take the self-similar solution of the constant rate $`F_*`$ with a
regular center. Its own field and a perturbation $`e^{\lambda\tau}`$ of it leave the core as
$`\mathrm{Re}\,A\,(r/T)^{\gamma(0)}`$ and $`\mathrm{Re}\,B(\lambda)\,(r/T)^{\gamma(\lambda)}`$, with γ from the quadratic
equation of PERIOD_CLOSURE.md section 4. Then the lag of mode j should be

```math
\frac{\Phi_0(\mu) - \Phi_0(\nu_j)}\pi = j + \frac{\arg B(\lambda_j) - \arg A}\pi ,\qquad \Phi_0 \text{ at } m\rho_0 ,
```

with no constant. The shift is nearly flat: 0.73 to 0.74 for λ from 0.5 to 1.6 at D = 4, 0.66 at 2.44. That is why one
number per mode works at all, and why the rates hardly depend on D or on the solution.

@@CORESCORE@@

**The solution's own wave.** At $`\eta_*`$ the same condition reads $`\Phi_0(\mu) + \arg A = 2\pi(k + g)`$. The leftover g
is @@GAP@@. It is near −1/4 everywhere, and *not* shown to be −1/4: at D = 3.5 it moves away from it with the solution
number. Read at the distance b, as in PERIOD_CLOSURE.md, the constant needs 0.25 to 0.58 instead. This is one relation
between h and $`\rho_0`$. It gives no period.

**The upper end** (*by hand*). The tail oscillates only for $`|\lambda - \frac n2| < m\sqrt{n(F_*^2-1)}`$, and with
F = coth η this is $`|\nu| < m\rho_0`$ at every η, the turning point of the wave. So a growing mode of this kind is slower
than $`\frac n2 + m\sqrt{n(F_*^2-1)}`$, 3.85 at D = 4, 4.05 at D = 5 and 4.28 at D = 6. The fastest solved ones are 3.21,
3.18 and 3.34. That there are 2k − 1 modes and not one more is counted, not derived.

## 6. What is not derived

- **The alternation.** Odd and even modes differ by 0.09 of a half turn at D = 4. The core's shift is a smooth function
  of the rate and cannot do that. For solution 4 at D = 4 the lags are 0.640 and 0.707 (rates 0.83 and 1.20), the shift is
  0.734 at both. The phase of the transmission factor of a reversal (PERIOD_CLOSURE.md section 3) at the modes' own
  frequencies does not alternate either (−0.60 to −0.66 of a half turn for modes 1 to 7). The part that a reversal
  reflects has the size 0.23 to 0.30 there. That is enough, but whether it is the cause is open.
- **The leftover −1/4.** The same transmission factor at the solution's own frequency has the phase −0.29 to −0.33 of a
  turn at D 3.5 to 6. Sign and size are right, but it misses by 0.03 to 0.10.
- **The fastest modes** turn 0.05 to 0.26 of a half turn further than the core's shift allows. They do not live in the
  core: for solution 4 at D = 5 a share of 0.14 of the field lies within 1.6 core radii, against 0.03 to 0.07 for the
  others.
- **At D = 6 and above** the rests are short, and the core's shift misses by up to 0.18 of a half turn.

## 7. Forecasts that failed

@@FAILED@@

## 8. Reproduce

The states are in choptuik-large-d-raw2 at 272feae3, in the folders I1326-quiet-mm5, I1326-lowd-mm5, I1326-low4-mm5,
I1326-low5-mm5, I1326-s4low-win2, I1326-whole-d-dh170 and I1335-waves2-surface. One state takes 1 to 10 minutes per grid.

```sh
python3 solver/newmath/growth_low_d.py selftest
python3 solver/newmath/growth_low_d.py rates ../core-states/I1326-low4-mm5/s4walk/M128/5.rts 4 --grid=c
python3 solver/newmath/growth_low_d.py path ../core-states/I1326-low4-mm5/s4walk/M128/5.rts 4
for c in table rule core "plot --check"; do python3 solver/newmath/growth_low_d.py $c; done
```

@@CONTROLS@@
