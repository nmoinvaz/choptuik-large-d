# A kink at the past light cone grows at the rate n/2 − a s, and the counts 2k − 1 hold among smoother perturbations (#1326)

Status words are those of the README. The formula of section 1 is *checked symbolically* (sympy) and derived by hand;
sections 2 and 4 are *numerical evidence*.

A referee points out that a perturbation $`|1-y|^s`$ of the field near the past light cone $`y = 1`$, with s not an
integer, has to leading order the real rate $`\lambda = \frac n2 - a s`$, where a is the rate at which light rays leave
the cone. The counts 1, 3, 5, 7, 9, 11 of growing modes of solutions 1 to 6 (GROWTH_LOW_D.md) would then hold only among
perturbations smoother than $`s = n/(2a)`$, and the complex rates that move with the grid might be this continuum.

Notation as in [GROWTH_LOW_D.md](GROWTH_LOW_D.md): $`n = D - 2`$, $`X = r/R`$ on the outgoing cones, R the radius of the
past light cone, clock $`\sigma = -\ln R`$, $`H = \phi + \frac2n X\phi_X`$, half period h, $`\kappa`$ the exponent a ray
next to the cone collects in h ($`w`$ of R012), $`a = \lambda_g = \kappa/h`$ (`Flow.cone`). s is the exponent of the
field: $`\delta\phi \sim y^s`$, $`y = 1 - X`$, so $`\delta H \sim y^{s-1}`$, and the flow's exponent is $`q = s - 1`$.

## Result

| item | result |
| :-- | :-- |
| 1 | $`\lambda = n/2 - a s`$ for $`\delta\phi = A(u)\vert v - v_0\vert^s`$, $`s > 1`$ not an integer. Two derivations agree (double null, flow equation), the sign and the $`n/2`$ included. |
| 2 | Planted $`\vert 1-y\vert^s`$ on solutions 1 and 2 (s = 1.2, 1.6, 2.5, 3.5) evolves at the formula's rate: ln of measured over formula is at most 0.019 through one half period (384 points in the last domain), 0.0017 or less through two for s = 2.5 on solution 1. Kinks with s below the edge grow (multiplier 1.57 for s = 1.2 on solution 1), those above decay. The same rate holds on the outer side when the domain passes the cone. |
| 3 | K is 50 to 64 (flow_period, growth_flow), 12 to 24 per domain (growth_low_d), 80 (rt/shoot) against $`n/(2a)`$ = 1.63 to 8.50. No program holds a non-integer power at the cone. |
| 4 | The complex pairs of solutions 5 and 6 at one grid share one $`s_{\rm eff} = (n/2 - {\rm Re})/a`$: 6.528 and 6.531 (growth_flow G2), 7.140 and 7.141 (G3). Two held-out grids of growth_low_d (e, a) give the forecast Re within 0.03 but the $`s_{\rm eff}`$ of the two solutions only to 0.033 and 0.081, so the bar of 0.01 is missed; grid a misses 0.05 too (section 4). |
| 5 | The counts 1, 3, 5, 7, 9, 11 are counts of discrete modes among perturbations smoother than $`s = n/(2a)`$ (section 5). |

At D = 4 the edge of growth, $`s = n/(2a) = 1/a`$:

| solution | 1 | 2 | 3 | 4 | 5 | 6 |
| :-- | :-- | :-- | :-- | :-- | :-- | :-- |
| a | 0.61385 | 0.33899 | 0.23232 | 0.17549 | 0.14094 | 0.11763 |
| $`1/a`$ | 1.629 | 2.950 | 4.304 | 5.698 | 7.095 | 8.501 |

The referee's 8.3 for solution 6 is from a = 0.12. The stored rate is 0.117628, so the edge is 8.50. The edge of
solution 5 is 7.09. These are the same numbers as the exponents $`p + 1 = 1/a`$ of λ = 0 in GROWTH_LOW_D.md §3 and the N
of R087: the formula contains both.

## 1. The formula

**By hand.** Take ds² = −2 e^{2σ} du dv + r² dΩ_n, with the past light cone at $`v = v_0`$. The wave operator is
$`\Box\phi = -e^{-2\sigma}[2\phi_{uv} + \frac nr (r_u\phi_v + r_v\phi_u)]`$. Let $`\delta\phi = A(u)\,|v - v_0|^s`$ with
s not an integer. The terms of order $`|v-v_0|^{s-1}`$ are the ones with a $`v`$ derivative of $`\delta\phi`$:
$`s\,[\,2A' + n (r_0'/r_0) A\,]\,|v-v_0|^{s-1}`$, where $`r_0(u) = r(u, v_0)`$. The term $`r_v\phi_u`$ is of order
$`|v-v_0|^s`$, and the metric responds one order higher: the constraint $`R_{vv}`$ gives $`\delta r \sim |v-v_0|^{s+1}`$
and $`\delta\sigma \sim |v-v_0|^s`$, so no term of order $`s - 2`$ or $`s - 1`$ comes from the metric. So

```math
A(u) \propto r_0(u)^{-n/2}.
```

The amplitude is the spherical spreading $`r^{-n/2}`$ of a wave along the cone, and it grows as
$`R^{-n/2} = e^{n\sigma/2}`$ because $`r_0 \propto R`$. The "1" of $`\lambda = 1 - a s`$ at D 4 is this $`n/2`$. In the
variable $`y = 1 - X`$ the width of the kink is stretched: a ray at fixed $`v - v_0 = \varepsilon`$ leaves the cone,
$`y = \varepsilon e^{a\sigma}`$, so $`\varepsilon^s = y^s e^{-as\sigma}`$. Hence the coefficient of $`y^s`$ changes as
$`e^{(n/2 - a s)\sigma}`$.

**From the flow equation.** With $`\delta H = c(\sigma)\,y^q`$ in
$`\partial_\sigma H = \frac{2}{g_1}[\,p\,b/n + a_X H_X]`$ (the right side of `growth_low_d.Flow.rhs`, with
$`a_X(X) \approx -a_1 y`$ near the cone, $`a_1`$ from $`g_X(1) = (n-1)(G_1 - g_1)`$), the coefficient of $`y^q`$ gives
$`c'/c = n/2 - \lambda_g (1 + q)`$, and $`\lambda_g = -2a_X'(1)/g(1) = n - (n-1)G_1/g_1`$ is `Flow.cone`. With
$`q = s - 1`$ this is $`n/2 - a s`$. It is GROWTH_LOW_D.md §3 ($`\frac n2 - \lambda_g(1+p)`$, p the exponent of H).

Two consequences:

- **Growth** for $`s < n/(2a)`$. Over a half period the multiplier is $`\pm e^{(n/2) h - \kappa s}`$, so $`s = 1`$ gives
  $`e^{n\Delta/4 - w}`$ (R202) and $`s = n/(2a)`$ gives 1, the N of R087.
- **The kink is closed under the flow.** The characteristics near the cone move away from it on both sides (inward for X
  < 1 where a > 0, outward for X > 1). The coefficient c of the singular part is carried along by a one-dimensional
  ordinary equation and nothing feeds it from the smooth part, so the kink is a separate invariant of the linear flow:
  for every real λ below the edge $`\frac n2 - a s_{\min}`$ there is a function with that growth, and the spectrum below
  the edge is a continuum (each λ with a power $`s = (n/2 - \lambda)/a`$). The regular modes are isolated points of the
  spectrum of the analytic functions. The counts of GROWTH_LOW_D.md are counts of those, among functions with
  $`s > n/(2a)`$, for which no kink grows.

`solver/newmath/kinkrate/kink_formula.py`:

| command | exit | decisive line |
| :-- | :-- | :-- |
| `all` | 0 | passed (wave, ricci, orders, flow, files) |
| `wave --mutate=coef` | 1 | FAIL n = 3 (D = 5): box phi |
| `ricci --mutate=factor` | 1 | FAIL n = 2: R_vv |
| `orders --mutate=sign` / `order` | 1 each | fails |
| `flow --mutate=sign` / `drop` / `shift` | 1 each | fails (plus sign, n/2 dropped, s − 1 for s) |
| `files --mutate=a` / `shift` | 1 each | a scaled 2%, shifted exponent |

The full log is in the raw folder (`ev/controls.txt`). What the code does not show: the double-null coefficients assume
smooth background functions at the cone (r, σ analytic in v), and the check "alpha does not enter" in `orders` is a
structural test of the sympy solution. The order count of the constraint is checked, and the ρ determination is weaker
than the rest.

**Prior work.** Ori and Piran (1988) found this instability at the sonic point of a self-similar isothermal collapse in
Newton's gravity. Their Eq. (22) gives the N-th derivative of the velocity, in a perturbation that vanishes inside, the
rate (N + 1)V′ − N, with V′ the slope of the velocity at the sonic point. Sound leaves that point at the rate a = 1 −
V′, and the velocity is the gradient of a potential, so the potential has the kink $`|x|^s`$ with s = N + 1. Then their
rate is $`1 - a s`$, the formula above at D = 4 (`kink_formula.py gas`, *checked symbolically*). Harada and Maeda (2004)
have it at s = 2 for CSS solutions of the scalar field. Ori and Piran add two cautions that hold here too. A growing
derivative of order two or more does not show that the perturbation itself grows without bound, and smooth growing modes
may dominate.

## 2. The planted kink in an evolution

`solver/newmath/kinkrate/kink_evolve.py run`. A kink $`\delta\phi = y^s e^{-(y/0.2)^2}`$ is planted as $`\delta H`$ on
the state of a solution and evolved with the linearized flow of `growth_low_d.Flow` (the background H and $`\delta H`$
together, Dormand and Prince of order 8, steps of the background), for two half periods. At every h/8 the coefficient c
of $`y^{s-1}`$ in $`\delta H`$ is read by a QR least-squares fit of $`y^j`$ ($`j \le 6`$) and $`y^{s-1+j}`$
($`j \le 2`$) to $`\delta H`$ on the last 0.06 of the domain, 120 points, with the grid's points packed in the last
domain of ln X (`--outer`). The formula gives $`c(t)/c(0) = \exp(\frac n2 t - s\kappa(t))`$, with $`\kappa(t)`$ the
integral of `Flow.cone` along the background: one number per half period is $`e^{(n/2)h - s\kappa}`$. The reference
$`c(0)`$ is the planted one, $`2s/n`$ (`--ref=exact`); the fit's own $`c(0)`$ is off from it by 0.06% (s = 2.5), 0.19%
(s = 1.2), 0.46% (s = 1.6) and 1.5% (s = 3.5) at 384 points, and the table moves by that constant.

Measured against the formula, ln of the ratio (measured over formula), outer 384 points in the last domain, at 0.5, 1,
1.5 and 2 half periods, inside the cone (X ≤ 1, the domain ends at the cone):

| solution | s | formula multiplier over h | 0.5 h | 1 h | 1.5 h | 2 h |
| :-- | :-- | :-- | :-- | :-- | :-- | :-- |
| 1 | 1.2 | 1.574 | +0.0010 | +0.0039 | −0.0001 | −0.0226 |
| 1 | 1.6 | 1.031 | +0.0012 | +0.0121 | +0.0292 | +0.0578 |
| 1 | 2.5 | 0.398 | +0.0001 | +0.0001 | +0.0005 | +0.0017 |
| 1 | 3.5 | 0.138 | +0.0020 | +0.0001 | −0.0007 | +0.0345 |
| 2 | 1.2 | 9.804 | +0.0010 | +0.0023 | −0.0065 | −0.0917 |
| 2 | 1.6 | 5.818 | +0.0012 | +0.0188 | +0.0405 | +0.0817 |
| 2 | 2.5 | 1.799 | +0.0003 | +0.0002 | +0.0021 | +0.0537 |
| 2 | 3.5 | 0.488 | +0.0018 | +0.0004 | −0.5031 | +3.2839 |

(`ev2/summary_o384.csv` of the raw folder). Multipliers above 1 for s = 1.2 and 1.6 (growth) and below 1 for s = 2.5 and
3.5 (decay) are all met, with the sign of the exponent: the kink grows where $`s < n/(2a)`$ = 1.63 (solution 1) and 2.95
(solution 2) and decays above. Every row up to one half period is within 0.02 of the formula in the logarithm. The later
rows lose the coefficient to the smooth part of δH, which grows with the background's own growing modes (max |δH| at 2 h
for s = 2.5: 54.9 for solution 1, 1.1e6 for solution 2; the kink of solution 2 at s = 3.5 is 0.49 of its start at 1 h
and buried at 1.5 h). These errors are those of the read-out, not of the formula: they move with `--outer` and with the
smooth growth.

**Resolution.** A grid holds $`y^{s-1}`$ only through its last domain. Solution 1, s = 2.5, one half period, ln
difference against the formula:

| points in the last domain | 96 | 192 | 384 |
| :-- | :-- | :-- | :-- |
| ln difference at 1 h | +0.0537 | +0.0028 | +0.0001 |

and at s = 1.2 it is −0.0649 (192) and +0.0039 (384), at s = 1.6 +0.0729 and +0.0121. The smaller s is, the more points
the last domain needs, which is the item of section 4: a grid holds a kink only down to a least smooth exponent
$`s_{\rm eff}`$.

**A domain that passes the cone.** `--through=0.3` adds a domain in ln X from X = 1 to 1.3 (`Through`, a copy of
`Flow`'s `__init__`, `rhs` and `cone` with one more domain), plants the same $`|1 - X|^s`$ on both sides and reads the
coefficient in $`w = X - 1`$ outside as well. The inside is unchanged to the last digit (the operators march outward
from the origin, so X ≤ 1 cannot see X > 1; `through_check` gives 6e-14 in the right sides). The outside follows the
same law:

| solution 1, s = 2.5, outer 192 | 0.5 h | 1 h | 1.5 h | 2 h |
| :-- | :-- | :-- | :-- | :-- |
| inside, ln difference | +0.0011 | +0.0028 | +0.0094 | +0.0350 |
| outside, ln difference | +0.0005 | +0.0011 | +0.0034 | +0.0117 |

so the rate is the same on both sides of the cone, as expected, since the cone is a characteristic of the flow and the
kink coefficient rides along it.

| command | exit | decisive line |
| :-- | :-- | :-- |
| `kink_evolve.py fit` | 0 | planted −1.7, recovered −1.69672 to −1.70045 at q = 0.2, 0.6, 1.5, 2.5 |
| same, `--mut=basis` / `window` / `shift` | 1 each | a miss in the recovered c |
| `through_check s1_4.txt` | 0 | largest difference of the right sides 6.08e-14 |
| same, `--mut=offset` | 1 | largest difference of the right sides 2.25e-3 |
| `summary summary_o384.csv k_s*_o384.csv thr_... --ref=exact --bar=0.03 --upto=1.0` | 0 | 0 of 40 rows up to 1 h off by more than 0.03 |
| same, `--mut=plus` / `drop` / `shift` | 1 each | 16 of 32 rows off: the law with a plus sign, without n/2, with s − 1 |
| same on the outer-192 files | 1 | 6 rows off: outer 192 is too few for s ≤ 1.6 |
| `table k_s1_s2.5_o384.csv --ref=exact --bar=0.01` | 0 | passed |
| `table adv_s1_s2.5_o192.csv --ref=exact --bar=0.01`, run with `--mut=advect` | 1 | −3.08e-2 at 1 h |

The `advect` run drops the advective term of the flow at the cone, which changes the answer by only 3%, so that control
needs the bar at 0.01. The forecast (raw folder, `forecast.md`) said agreement to 1e-3 for s ≥ 1.6 and 1e-2 for s = 1.2:
it held for s = 2.5 (1e-4 to 2e-3 to 1.5 h at 384 points) and missed for s = 1.6 (1.2e-2 to 1.9e-2 at 1 h, 384 points)
and for the fit's own c(0) at s = 3.5 (1.5%, hence `--ref=exact`). The formula itself was not wrong anywhere.

## 3. Which functions the programs hold

| program | series at the cone | order K | non-integer power |
| :-- | :-- | :-- | :-- |
| `flow_period`, `growth_flow.py` | polynomial in ln X in the last domain, joined to Chebyshev domains by value | 50, 60, 64 (grids G1, G2, G3) | no |
| `growth_low_d.py` | Chebyshev in ln X, a domain ending at X = 1 | 12 to 24 per domain | no |
| `solver/rt/shoot` (program 2) | power series in $`y = 1 - \xi`$ | kc = ks = 80 (runs 90 to 506 use 320), kt = 40 | no |

All three need K above $`1/a`$ = 8.5 (for solution 6), and have it. But each holds an analytic function at the cone, so
the functions with $`s < n/(2a)`$ cannot be in them except as the grid's error. The exponents $`p`$ of GROWTH_LOW_D.md
§3 to §8 are the same statement: a rate λ is a regular mode only if the map is right in the first
$`(n/2 - \lambda)/a - 1`$ derivatives.

## 4. The complex rates that move with the grid

`solver/newmath/kinkrate/grid_rates.py`. If a grid holds analytic functions only up to an exponent $`s_{\rm eff}`$, its
cut of the continuum should give complex pairs at $`\lambda = n/2 - a s_{\rm eff} + i\omega`$ with the same
$`s_{\rm eff}`$ for every solution on that grid, whatever a is. The complex pairs (phase between 0.05 and 3.1) of
`growth_flow.csv` (D = 4, solutions 4 to 6) and of `growth_low_d.csv`, inverted by
$`s_{\rm eff} = (n/2 - \mathrm{Re}\,\lambda)/a`$:

| grid | solution 5 | solution 6 |
| :-- | :-- | :-- |
| growth_flow G2 | 6.5283 | 6.5308 |
| growth_flow G3 | 7.1404 | 7.1406 |

(a is the flow's own cone rate of each state: 0.140944 and 0.117628.) The two pairs of each grid agree to 0.0026 (G2)
and 0.0002 (G3), and 0 of 76 pairs across different grids of one program fall within 0.01 (the control). The solution-6
pair at G2 with s_eff 8.7633 has no partner (unexplained).

Held out (the forecast was written before these runs): `growth_low_d.py rates STATE 6 --grid=e --out=FILE.csv` (and
`--grid=a`), solution 6 at D = 4, period 22.39173, 2574 s (e) and 3550 s (a). Solution 5 on these grids was already in
`growth_low_d.csv`.

| grid | pair of solution 5: Re, s_eff | pair of solution 6: Re, s_eff | forecast Re for solution 6 |
| :-- | :-- | :-- | :-- |
| e | +0.1440, 6.0652 | +0.2874, 6.0323 | 0.285 |
| e | +0.1077, 6.3226 | +0.2628, 6.2412 | 0.255 |
| a | +0.1171, 6.2641 | +0.2554, 6.3337 | 0.263 |
| a | +0.0858, 6.4859 (and +0.0854, 6.4884) | +0.2488, 6.3899 or +0.2245, 6.5966 | 0.237 |

The forecasts of Re are met within the bar of 0.03 (0.0024 and 0.0078 on grid e, 0.0076 and 0.0118 on grid a). That bar
is weak: a change of 0.03 in Re is 0.25 in s_eff. The test is the agreement of s_eff, and there the held-out grids
**miss** the bar of 0.01 set at G2 and G3: the two solutions differ by 0.033 and 0.081 on grid e, and by 0.070 and 0.096
on grid a (0.5% to 1.5%). The check (`grid_rates.py check` with both grids, in `ev/controls.txt` of the raw folder)
fails at 0.01 and at 0.05 (6 of 21 pairs matched, control 4 of 148); it passes only at 0.1 (13 of 21, control 10 of
148), a bar chosen after the fact, so it is not a pass. An earlier run with grid e alone passed at 0.05 (6 of 12,
control 2 of 76): that tolerance was chosen after seeing grid e. Solution 6 has further pairs without a partner in
solution 5: on grid e at Re +0.1403 (7.28), +0.0097 (8.38) and −0.0010 (8.47), on grid a at +0.3123 (5.85), +0.1883
(6.90) and +0.0633 (7.97). The two pairs of grid e at Re near 0 sit at s_eff near 1/a = 8.50: noticed, no claim.
`growth_low_d` takes the cone rate from each grid (0.141132 and 0.118124 on e, 0.140953 and 0.117566 on a, against κ/h
0.14094 and 0.11763), which is up to 0.4% of s_eff (about 0.03) away from the value of κ/h: not investigated further.
Grid d of solution 6 failed with a Cholesky error (`potrf`, info 3510) and gives no test.

So what is *numerical evidence* is this: in growth_flow the complex pairs of solutions 5 and 6 sit at one s_eff per
grid, to 0.0026 and 0.0002, with a control of 0 of 76 across grids. In growth_low_d the pairs of the two solutions lie
near each other in s_eff (within about 1.5%), not at the same number, and the three pairs without a partner are not
explained. The states are solved with a polynomial of order K in the last domain, and the growth_flow pair sits at
$`s_{\rm eff}`$ = 6.5 at G2 (K 60) and 7.1 at G3 (K 64); it is the same number for two solutions whose a differ by 20%.
It is not shown that the pair *is* a kink, only that its rate obeys the kink law with an s_eff that the grid fixes in
growth_flow, and nearly so in growth_low_d. The G1 grid of solution 6 was not run: the `rates` command that wrote those
rows is in the raw folder I1326-growthdd (`program/`) and not in the source of `flow_period`.

## 5. The class of the counts

**The counts 1, 3, 5, 7, 9, 11 of growing modes of solutions 1 to 6 are counts of the discrete modes among perturbations
smoother than $`s = n/(2a)`$ at the light cone (φ in $`C^s`$ with s above 1.63, 2.95, 4.30, 5.70, 7.09, 8.50 at D = 4);
below that, a kink $`|1-X|^s`$ grows at $`n/2 - a s`$ for every s, so the perturbations that are not that smooth have a
continuum of growing rates and no count, and the grid-dependent complex rates of `growth_flow.py` sit where that
continuum would be cut by the grid (one s_eff per grid for solutions 5 and 6; growth_low_d only to about 1.5%).**
Status: the formula is *checked symbolically*; the evolution is *numerical evidence*; the grid statement is *conjecture*
supported by growth_flow and not confirmed by growth_low_d.

## 6. The limit from the period alone

The limit is $`S = n/(2a)`$, n = D − 2. In a solution whose half period h holds one exact reversal, light rays leave the
cone by the factor $`e^{w}`$ in a half period, $`w = 2\,\mathrm{arcoth}\sqrt{D-1}`$
([REVERSAL_FORMULA.md](REVERSAL_FORMULA.md), section 3). So a h = w and

```math
S = \frac{(D-2)\,\Delta}{8\,\mathrm{arcoth}\sqrt{D-1}} .
```

Against the computed a (`solver/newmath/kink_limit.py`) it holds within 0.14 % for solutions 3 and up from D = 4 to 5.5,
misses solution 2 by 1 % and solution 1 by 25 % at D = 4, and is 1 to 2.4 % too high at D = 7.

**Two per solution.** From D = 6 up the step of the period between neighbors tends to 8w/n
([PERIOD_CLOSURE.md](PERIOD_CLOSURE.md), not proved). Then S grows by exactly 2 from each solution to the next. At D = 6
the computed steps are 1.992 and 1.998 (solutions 4 to 6), at D = 6.35 to 7.5 they are 2.009 to 2.027. Below D = 6 they
are smaller: 1.81 at D = 5 and 1.40 at D = 4, while the number of growing modes still rises by 2. So neither follows
from the other.

## Reproduce

```sh
python3 solver/newmath/kink_limit.py --check    # the limit from the period; --mutate=area, step, ray must fail
cd solver/newmath/kinkrate
python3 kink_formula.py all
python3 kink_evolve.py fit
python3 kink_evolve.py through_check ../flow_period/STATE.txt
python3 kink_evolve.py run ../flow_period/s1_4.txt --s=2.5 --turns=2 --outer=384 --out=/tmp/k.csv    # 15 min, one core
python3 kink_evolve.py table /tmp/k.csv --ref=exact --bar=0.01
python3 kink_evolve.py summary /tmp/summary.csv /tmp/k.csv --ref=exact --bar=0.03
python3 grid_rates.py check
python3 grid_rates.py check --extra=../../../../choptuik-large-d-raw2/I1326-kinkrate-dh370/gl/s6_4_G3_e.csv \
    --extra=../../../../choptuik-large-d-raw2/I1326-kinkrate-dh370/gl/s6_4_G3_a.csv --tol=0.05     # fails: the held-out grids
```

The states and the runs are in choptuik-large-d-raw2, folder I1326-kinkrate-dh370, commit 45307c86, cloned beside the
checkout with `git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2`
(`in/`, `ev2/`, `gl/`,
`ev/controls.txt` with every exit code, `forecast.md`). The state files are those of I1326-growthdd/states.
