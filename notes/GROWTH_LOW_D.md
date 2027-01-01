# The growing modes of solutions 2 to 5 at low D come half a turn of a wave apart (#1326)

Written by Claude under Nathan Moinvaziri's direction.

Notation as in [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md): $`n = D - 2`$, $`s = \sqrt{D-1}`$,
$`w_0 = 2\,\mathrm{arcoth}\,s`$, $`m^2 = 2 - n/4`$, h is half the period, a *rest* is the time between two reversals of
the field, F is the rate $`\sqrt2\,d\phi/d\ln T`$ at the center. Growth rates λ are per unit of −ln T, as in
`solver/rt/data/rt_modes.csv`.

**Verdict.**

1. **All growth rates of a solution come out at once,** and 43 of 53 states from D 3.3 to 7 have exactly 2k − 1 growing
   modes, all real (*numerical evidence*). No state shows more, and no pair meets and turns complex between D 3.3 and 7.
   All nine modes of solution 5 at D = 4 are settled. The slowest modes of solution 5 from D = 5 up, of solution 4 from
   D = 6 up and of solution 6 at D = 6 and 7 do not all settle (sections 3 and 8). **Solution 6 has eleven real modes**
   at D = 5, 6 and 7 (section 8, *numerical evidence*): the other program (double-double, about 32 digits) gives them,
   and this one settles the seven fastest at D = 6 and 7, the same rates within 1×10⁻⁴.
2. **The complex rates that an earlier search gave for solution 5 at D = 6 are no modes.** Seven of its nine modes are
   settled and real. The eighth is probably near 0.71, the ninth is not seen.
3. **The half-turn rule holds.** With two constants fitted at D = 4 it gives every mode but the fastest within 3 % from
   D 3.4 to 5. The written forecast, 2 % up to D 6.5, was missed.
4. **The half turn has an explanation, and the size of the constants too** (*numerical evidence* with a *formal*
   argument). During a rest the center stays at a constant distance from a fixed point, like a wall, and its field
   answers a perturbation with a phase that can be calculated. Without any constant this gives the rates within 5 % from
   D 3.4 to 5.4.
5. **At D = 4 solutions 1 to 6 have 1, 3, 5, 7, 9 and 11 growing modes,** counted in double-double (section 9). The
   eleven rates of solution 6 there were forecast before it was solved, and the forecast holds within 0.4 %.
6. **Not derived:** the difference between odd and even modes, a leftover of about a quarter turn in the solution's own
   wave, and the fastest mode of each solution.

![Left: growth rates of the modes of solutions 2 to 5 against D, with the half-turn rule. Right: the same modes as half turns of the wave, on one straight line](../solver/newmath/growth_low_d.svg)

## 1. All rates of a solution at once

Inside the past light cone the spherical field equations are a flow of one function $`H = \phi + \frac2n r\phi_r`$ on
outgoing cones, in Christodoulou's variables, with $`X = r/R`$, R the radius of the light cone and −ln R the time. A DSS
solution comes back as −H after half a period. The eigenvalues of the linearized map over half a period are
$`e^{\lambda h}`$, for all spherical perturbations and both symmetries at once. H and h come from the stored states. One
least-squares step joins the 12 to 20 pieces of the half period to $`10^{-9}`$ (median; at worst $`10^{-6}`$, solution 3
at D = 3.3). It leaves h where the state has it, so **nothing here is a check of a period**.

Three numbers in each list are no modes: twice the rate 0 (the time's origin, and a constant added to φ), and the rate
at which light rays next to the light cone leave it (the free choice of the ray X = 1). The last one is read off the
solution as an average along the light cone and equals $`4\pi\mu/\Delta`$ of [MODE_COUNT.md](MODE_COUNT.md).

**A mode** is a real positive rate that two grids give within 0.2 % (relative above 1; `--bar=` sets it, and at 0.1 %
the count of the table falls from 43 to 42 of 53: solution 5 at D = 4.5 leaves it, and solution 5 at D = 5.45 and 7
and solution 6 at D = 7 lose one mode each). The grids differ in the number
of pieces, of points in every domain, of coefficients kept at the light cone and in the step control.

- *Flat space* has the rates 0, −1, −2, −3, … at every D. They come out to $`10^{-7}`$ at D = 4, 5 and 6 (`selftest`).
- *Another program.* The 23 rows of `rt_modes.csv` for solution 2 at D = 4.13 and solutions 3 and 4 at D = 4, found with
  other unknowns by a search in λ, are met within 5×10⁻⁷ (`table`).
- *The period.* With h held 0.001 above the stored value for solution 4, no rate moves by more than 0.0002 at D = 4 (the
  pieces then join to 4×10⁻⁹, so this family of orbits hardly feels h).

## 2. The table

Rates of some states. All 53 are in `growth_low_d.csv`, with every number of each run, true or false, and are printed by
`table`. An ellipsis stands for slow modes that two grids do not give alike.

| solution | D | modes found of 2k − 1 | growth rates |
|---|---|---|---|
| 2 | 3.334 | 3 of 3 | 1.1710 1.8502 3.3144 |
| 2 | 3.531 | 3 of 3 | 1.1425 1.8144 3.0930 |
| 2 | 4 | 3 of 3 | 1.1130 1.7614 2.8774 |
| 2 | 4.931 | 3 of 3 | 1.1083 1.7564 2.8144 |
| 2 | 6 | 3 of 3 | 1.1374 1.8163 2.8512 |
| 2 | 7 | 3 of 3 | 1.1742 1.8727 2.8761 |
| 3 | 3.3 | 5 of 5 | 0.7165 1.1407 1.7060 2.1927 3.4004 |
| 3 | 3.5 | 5 of 5 | 0.7112 1.1307 1.6892 2.1877 3.2376 |
| 3 | 4 | 5 of 5 | 0.7126 1.1275 1.6793 2.1906 3.0925 |
| 3 | 5 | 5 of 5 | 0.7265 1.1385 1.6844 2.2060 3.0429 |
| 3 | 6 | 5 of 5 | 0.7540 1.1796 1.7236 2.2743 3.1003 |
| 3 | 7 | 5 of 5 | 0.8002 1.2467 1.7874 2.3613 3.1665 |
| 4 | 3.5 | 7 of 7 | 0.5203 0.8219 1.1983 1.5498 2.0075 2.4254 3.3268 |
| 4 | 4 | 7 of 7 | 0.5279 0.8279 1.2037 1.5582 2.0138 2.4421 3.2127 |
| 4 | 5 | 7 of 7 | 0.5399 0.8386 1.2143 1.5730 2.0273 2.4685 3.1783 |
| 4 | 5.5 | 7 of 7 | 0.5471 0.8488 1.2241 1.5885 2.0437 2.4969 3.2020 |
| 4 | 6 | 6 of 7 | … 0.8684 1.2433 1.6164 2.0727 2.5419 3.2445 |
| 4 | 7 | 5 of 7 | … 1.3090 1.6973 2.1531 2.6474 3.3358 |
| 5 | 4 | 9 of 9 | 0.4177 0.6524 0.9391 1.2075 1.5311 1.8397 2.2355 2.6084 3.2879 |
| 5 | 4.5 | 9 of 9 | 0.4250 0.6592 0.9464 1.2162 1.5405 1.8530 2.2480 2.6265 3.2658 |
| 5 | 5 | 8 of 9 | … 0.6633 0.9499 1.2212 1.5464 1.8625 2.2577 2.6426 3.2663 |
| 5 | 5.45 | 8 of 9 | … 0.6664 0.9548 1.2293 1.5553 1.8770 2.2734 2.6680 3.2873 |
| 5 | 6 | 7 of 9 | … 0.9694 1.2505 1.5774 1.9090 2.3078 2.7192 3.3371 |
| 5 | 6.25 | 6 of 9 | … 1.2655 1.5929 1.9292 2.3290 2.7484 3.3652 |
| 5 | 6.5 | 6 of 9 | … 1.2835 1.6114 1.9521 2.3527 2.7795 3.3943 |
| 5 | 7 | 6 of 9 | … 1.3267 1.6552 2.0025 2.4035 2.8418 3.4496 |
| 6 | 6 | 7 of 11 | … 1.2721 1.5287 1.8219 2.1209 2.4779 2.8460 3.4015 |
| 6 | 7 | 7 of 11 | … 1.3442 1.6124 1.9084 2.2237 2.5848 2.9804 3.5283 |

- **The count.** 43 of the 53 states show 2k − 1 real growing modes, and no state shows more. The ten others are
  solution 4 at D = 6 and 7, solution 5 at D = 5, 5.45, 6, 6.25, 6.5 and 7, and solution 6 at D = 6 and 7.
- **No meeting of two modes.** Over the whole range the modes stay apart, by 0.23 at least. The complex pairs of these
  solutions at D = ∞ belong to larger D ([DOTS_MOVE.md](DOTS_MOVE.md)).
- **The rates hardly depend on D.** From D 3.5 to 5 the modes below the fastest change by less than 4 %. Toward D = 3
  the fastest one rises.

**Solution 5 from D = 4 to 5.45.** These four were computed on solutions of
[flow_period](../solver/newmath/flow_period/README.md), solved in double-double, and not on stored states. Their periods
are 18.688166, 15.994277, 13.819781 and 12.159675 at D = 4, 4.5, 5 and 5.45. The rates do not check them (section 1).
Solution 4 at D = 4 read in the same way gives its seven rates again, to all four digits above. At D = 4 the nine rates
of solution 5 are 0.417735, 0.652394, 0.939053, 1.207469, 1.531106, 1.839706, 2.235456, 2.608410 and 3.287906. Grid a on
one solution and grid e on another, solved with fewer points, agree within 1×10⁻⁶, at the slowest mode within 7×10⁻⁶.
None is complex, and the next number in either list is below 0.15. Both forecasts were written before the runs:

| mode | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|
| solved, D = 4 | 0.4177 | 0.6524 | 0.9391 | 1.2075 | 1.5311 | 1.8397 | 2.2355 | 2.6084 | 3.2879 |
| half-turn rule (section 4) | 0.4172 | 0.6518 | 0.9459 | 1.2075 | 1.5397 | 1.8405 | 2.2330 | 2.6038 | 3.2798 |
| miss | −0.1 % | −0.1 % | +0.7 % | 0.0 % | +0.6 % | 0.0 % | −0.1 % | −0.2 % | −0.2 % |
| no constant (section 5) | 0.4116 | 0.6694 | 0.9405 | 1.2273 | 1.5328 | 1.8618 | 2.2219 | 2.6279 | 3.1202 |
| miss | −1.5 % | +2.6 % | +0.2 % | +1.6 % | +0.1 % | +1.2 % | −0.6 % | +0.7 % | −5.1 % |

At D = 4.5 all nine settle, the slowest within 0.0011. At D = 5 and 5.45 eight do, and the slowest sinks among false
numbers: 0.459 and 0.446 at D = 5, where the rule has 0.420. Grid d has ten pieces. At D = 4 that is too few, since the
core shrinks out of its own grid within a piece, and its slowest mode is 0.438.

## 3. Numbers that are no modes

The first version of this tool gave extra multipliers of size about 10 for solution 4 at D = 4, and an earlier search in
λ ended at four complex rates for solution 5 at D = 6. Both are artifacts.

- **Rounding.** The largest multiplier is $`10^{10}`$ times the wanted ones and the matrix is far from normal. If the
  matrices of the pieces are multiplied out, the eigenvalue routine's rounding makes a ring of false numbers. The
  product is therefore never formed: a subspace is carried around and its small matrix is solved with 50 digits. For
  solution 4 at D = 4 this alone removes the ring. More points at the light cone had made it larger.
- **The light cone.** A perturbation that behaves like $`(1-X)^p`$ there grows at the rate
  $`\frac n2 - \lambda_g(1+p)`$, $`\lambda_g`$ being the light cone's own rate. For p above 0 it is continuous, but it
  is no regular perturbation. To tell a mode of rate λ from these the map must be right in the first
  $`p = (\frac n2-\lambda)/\lambda_g - 1`$ derivatives at the light cone. For the slowest mode p is 1.7 for solution 4
  at D = 4 and 7.5 for solution 5 at D = 6, and each derivative costs about two digits.
- **The inside.** On the static solution light rays stand still in X. So false numbers can also sit at the joints of the
  inner domains, and move when these are changed.
- **The derivatives at the light cone** set where the slow modes are lost (section 8).
- **Solution 5 at D = 6.** Six rates stand on every setting tried. The seventh is 0.969 on grids a and b, 0.969 to 0.970
  with 19 digits (`--real=long`) and 0.970 with an outer domain 2.5 to 3.5 times as wide, and it wanders in poorer cuts.
  For the two slowest modes none of these helped, nor did matching derivatives at the joints (`--kinks=2`). A real
  number at 0.70 to 0.71 stands in the cleanest cuts, next to false ones.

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

with b the distance that follows from the size at the center. The two constants are *fitted* to seven modes at D = 4.
The fastest mode j = 2k − 1 needs 0.32 (λ − 2.455) more, also fitted there, to three modes. The forecasts for 50 states
are in `growth_low_d_forecast.csv`, which was committed before the runs. The rates of four of them were known (solution
3 at D = 4, 4 at D = 4 and 5, 5 at D = 6), and parts of two more. Those of solution 5 from D = 4 to 5.45 were added
later, also before their runs.

| | D 3.3 | D 3.4 to 5.4 | D 5.45 to 7 |
|---|---|---|---|
| modes below the fastest: median miss | 2.2 % | 0.5 % | 1.7 % |
| largest miss | +4.0 % | −3.7 % | −21 % (solution 2, D = 7) |
| fastest mode: median miss | 2.7 % | 0.4 % | 2.7 % |
| largest miss | −4.8 % | −2.4 % | −20 % (solution 2, D = 7) |

From D 3.4 to 5 the largest of 137 misses is 2.7 %. Three states were dropped before a result because their runs took
too long: solution 3 at D = 3.4 and solution 4 at D = 3.25 and 3.35. With m² = 2 in place of 2 − n/4 the largest miss
from D 3.4 to 5 is 5 %, with √(D − 3/2) in place of √(D − 1) 25 %, and with a whole turn per mode nothing fits. Above D
5.5 the rests are short and the rule fails.

## 5. Where the half turn comes from

**One condition at the core.** A perturbation has no fixed sign. A linear condition at the core therefore fixes the
phase of its wave modulo π, half a turn, and each further mode adds one. The solution itself has a fixed sign, so its
own phase is fixed modulo 2π. That is why a further solution adds two modes (*formal*: it takes the core for a wall at a
fixed distance ρ and the wave for one with a single index).

**The core is such a wall** (*numerical evidence*, `path`). During a rest the center keeps a constant distance
$`\rho_0`$ from O: within 0.5 % to 2.6 % for solutions 3 to 5 and 3.9 % to 5.5 % for solution 2, over the middle half of
the rest. On such a path the center's rate is

```math
F = \coth\eta ,
```

and at the angle $`\eta_*`$ below the solved rate is within 10 % of that. The distance b of section 4 is another number,
8 % to 29 % larger.

**No free choice is left.** The solution's own wave has a steady size on the wall at one angle only, and there the wave
of a perturbation grows at exactly the rate λ (*by hand*):

```math
\sinh\eta_* = \frac{\sqrt n\,h}{w_0\,\rho_0},\qquad F_* = \coth\eta_* .
```

**The core's phase** (*numerical evidence*, `core`). Take the self-similar solution of the constant rate $`F_*`$ with a
regular center. Its own field and a perturbation $`e^{\lambda\tau}`$ of it leave the core as
$`\mathrm{Re}\,A\,(r/T)^{\gamma(0)}`$ and $`\mathrm{Re}\,B(\lambda)\,(r/T)^{\gamma(\lambda)}`$, with γ from the
quadratic equation of PERIOD_CLOSURE.md section 4. Then the lag of mode j should be

```math
\frac{\Phi_0(\mu) - \Phi_0(\nu_j)}\pi = j + \frac{\arg B(\lambda_j) - \arg A}\pi ,\qquad \Phi_0 \text{ at } m\rho_0 ,
```

with no constant. The shift is nearly flat: 0.73 to 0.74 for λ from 0.5 to 1.6 at D = 4, 0.66 at 2.44. That is why one
number per mode works at all, and why the rates hardly depend on D or on the solution.

| D | modes below the fastest | median miss | largest miss |
|---|---|---|---|
| 3.3 | 4 | 2.3 % | +2.7 % |
| 3.4 to 5.4 | 149 | 1.6 % | +5.1 % |
| 5.45 to 7 | 39 | 2.6 % | +5.6 % |

This is no blind test. The place $`\rho_0`$ and the angle were chosen after the phase had been read at the distance b,
where it fails above D 4, and after about a third of the table was known. They were not chosen for these rates: seven
states had been compared with the formula before the others.

The fastest modes miss by 4.8 % (median) and up to 14 %. The formula gives 2k − 1 modes at 25 of the 48 states and one
too many at 23.

*How much hangs on the choice of F.* Between the least and the mean rate of solution 4 at D = 4 (1.42 to 2.05) the shift
moves by 0.06 of a half turn, but arg A by 0.14 of a turn. So the modes hardly feel the choice and the solution's own
wave does.

**The solution's own wave.** At $`\eta_*`$ the same condition reads $`\Phi_0(\mu) + \arg A = 2\pi(k + g)`$. The leftover
g is −0.21 to −0.285 of a turn at the 42 states from D 3.4 to 6, −0.319 for solution 4 at D = 3.25 and −0.18 for
solution 3 at D = 6.4. It is close to −1/4, and *not* shown to be −1/4: at D = 3.5 it moves away from it from solution 3
to solution 4, at D = 4 and 6 toward it. Read at the distance b, as in PERIOD_CLOSURE.md, the constant needs 0.25 to
0.58 instead. This is one relation between h and $`\rho_0`$. It gives no period.

**The upper end** (*by hand*). The tail oscillates only for $`|\lambda - \frac n2| < m\sqrt{n(F_*^2-1)}`$, and with F =
coth η this is $`|\nu| < m\rho_0`$ at every η, the turning point of the wave. So a growing mode of this kind is slower
than $`\frac n2 + m\sqrt{n(F_*^2-1)}`$, 3.85 at D = 4, 4.05 at D = 5 and 4.28 at D = 6. The fastest solved ones are
3.29, 3.27 and 3.34, all of solution 5. That there are 2k − 1 modes and not one more is counted, not derived.

## 6. What is not derived

- **The alternation.** Odd and even modes differ by 0.09 of a half turn at D = 4. The core's shift is a smooth function
  of the rate and cannot do that. For solution 4 at D = 4 the lags are 0.640 and 0.707 (rates 0.83 and 1.20), the shift
  is 0.734 at both. The phase of the transmission factor of a reversal (PERIOD_CLOSURE.md section 3) at the modes' own
  frequencies does not alternate either (`passage`: −0.60 to −0.66 of a half turn for modes 1 to 7). The part that a
  reversal reflects has the size 0.23 to 0.30 for modes 1 to 6. That is enough, but whether it is the cause is open.
- **The leftover near −1/4.** The same transmission factor at the solution's own frequency has the phase −0.29 to −0.33
  of a turn at D 3.5 to 6. Sign and size are right, but it misses by 0.03 to 0.10.
- **Both come from the reversals, it seems** (`wall`, a lead). Take the waves of [REST_WAVE.md](REST_WAVE.md) section 1
  between the light cone and a hard wall at $`\rho_0`$, for solution 4 at D = 4. Without the reversals' potential their
  phases are 0.5, 1.5, 2.5, … half turns. With it they are 1.040, 1.886, 3.055, 3.930, 5.052, 5.936: moved by half a
  half turn on average and alternating, with the same modes ahead as in the table. With the core's own condition at the
  wall the potential takes the gap of solutions 3 and 4 at D 3.5 and 4 from −0.25…−0.285 to +0.02…+0.08 of a turn. But
  it leaves +0.13 for solution 2. At D = 5 two ways to set the condition no longer agree, and the alternation changes
  its size and sign with that condition. So this is no derivation.
- **The fastest modes** turn 0.05 to 0.26 of a half turn further than the core's shift allows. They do not live in
  the core: most of their field, as that of the others, lies between core and light cone (looked at for solution 4 at
  D = 5, without a script here).
- **At D = 6 and above** the rests are short, and the core's shift misses by up to 0.18 of a half turn.

## 7. Forecasts that failed

- The rule within 2 % at every mode below the fastest from D 3.4 to 6.5: 173 of 195 are.
- More points at the light cone make the false numbers smaller: they make them larger. Shorter time steps: no effect.
- 19 digits settle the slowest modes of solution 5 at D = 6: no, twice.
- The constant of PERIOD_CLOSURE.md is −arg A/2π at the distance b: 0.216, 0.287, 0.453 and 0.651 at D 3.5, 4, 5 and 6
  against 0.25, 0.31, 0.43 and 0.52 to 0.58.
- The gap of the solution's own wave stays between −0.20 and −0.29 at all states: three are outside.
- The quarter turn is the phase of the transmission factor: off by 0.03 to 0.10 of a turn.
- The reversals take the gap away at every state (section 6): only near D 3.5 and 4.
- The alternation is proportional to the reflected part: the ratio changes by a factor of two over six states.
- The fastest mode lives in the core: no.
- Solution 6 at D = 6 and 7: eight and six modes settle, the rule within 3 % of every mode. Seven and six (0.1 %)
  settle, and the rule misses the slow modes at D = 7 by up to 15 %.
- The shift of h by 10⁻⁴ moves the slowest mode of solution 5 at D = 4 by −3.1×10⁻⁴: −2.4×10⁻⁴.
- The slow modes are lost in the rounding of the largest multiplier: no, its size is 2.5×10⁻⁹ (section 8). Nor is the
  noise of the joints times the norm the size of the loss at solution 5, D = 6.25.

## 8. Solution 6, and the other program (#1326)

Solution 6 should have eleven growing modes. Both programs read the same states (the files `s6_7.txt`, `s6_7_G2.txt`,
`s6_6.txt`, `s6_6_G2.txt` of two solved copies). The other program is multishoot's `ClosedOrbit::multipliers` in
double-double, about 32 digits, one to five minutes a state. A rate counts there when its phase is 0 and both files give
it. The lowest positive rate it gives is the light cone's rate, no mode.

**The count.** At D = 5, 6 and 7 the other program gives eleven real modes each, and nine for solution 5 at D = 4. Its
two files agree to 3×10⁻⁹ or better. This program settles seven at D = 6 and 7 (grid a on the first file, grid b on the
second, the pieces and points differ). `versus` sets them against each other; *a difference* below is the largest
distance from a settled rate to the nearest rate of the other program, not an error bar of either.

| state | modes of the other program | settled here | largest difference | rule's rates: median, largest miss |
|---|---|---|---|---|
| solution 5, D 4 | 9 | 9 | 1.5×10⁻⁶ | 0.1 %, +0.7 % |
| solution 6, D 7 | 11 | 7 | 1.0×10⁻⁴ | 4.3 %, −15.2 % |
| solution 6, D 6 | 11 | 7 | 2.5×10⁻⁶ | 1.5 %, −4.0 % |

| mode | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D 7, other program | 0.405784 | 0.618700 | 0.851223 | 1.087412 | 1.344078 | 1.612413 | 1.908366 | 2.223692 | 2.584772 | 2.980439 | 3.528331 |
| D 7, settled here | | | | | 1.3442 | 1.6124 | 1.9084 | 2.2237 | 2.5848 | 2.9804 | 3.5283 |
| D 7, rule | 0.3441 | 0.5399 | 0.7872 | 1.0076 | 1.2866 | 1.5361 | 1.8541 | 2.1417 | 2.5144 | 2.8604 | 3.4898 |
| D 6, other program | 0.367924 | 0.564379 | 0.792421 | 1.017224 | 1.272083 | 1.528734 | 1.821878 | 2.120922 | 2.477911 | 2.845985 | 3.401503 |
| D 6, settled here | | | | | 1.2721 | 1.5287 | 1.8219 | 2.1209 | 2.4779 | 2.8460 | 3.4015 |
| D 6, rule | 0.3531 | 0.5522 | 0.8014 | 1.0218 | 1.2991 | 1.5463 | 1.8605 | 2.1447 | 2.5141 | 2.8598 | 3.5083 |

At D = 7 the fifth mode, 1.3441, comes out as 1.3442 on grid a with the first file and 1.3423 on grid b with the second,
so it is in the table by the 0.2 % bar. On five grids it wanders over 1.3292 to 1.3594, and two grids within 0.1 % do
not give it. At D = 6 the slowest settled rate is 1.2721; the mode 1.0172 came out as 1.0044 to 1.0241 and once as
0.806. No complex pair came out on two grids for either state. The rule, fitted at D = 4, misses the slow modes at D = 7
by up to 15 % and is within 4 % at D = 6, in line with section 4: above D 5.5 it fails. The forecast written before the
runs was six settled at D = 7 and eight at D = 6. With every grid within 0.1 % it is six (held) and seven (one short).

**The shift of h.** `--shift=δ` holds h at the state's value plus δ. For solution 5 at D = 4 all rates but the slowest
move by 1.6×10⁻⁴ or less at δ = 10⁻³ and 2×10⁻⁵ at δ = 10⁻⁴. The slowest moves by −3.05×10⁻³ and −2.44×10⁻⁴, a slope of
−3.05 and −2.44 per unit of h. The two slopes agree to 25 % only, so the error of the slowest mode from the error of h
(10⁻¹²) is 3×10⁻¹², an order of magnitude and not a digit. A bar of 10⁻³ on the shift of 10⁻³ assumed a slope of about 1
and is not the check: `slope` gives the largest slope times the error of h, 3.1×10⁻¹², against a bar of 10⁻⁹. The
forecast of the shift 10⁻⁴ (slowest −3.1×10⁻⁴) was missed by 20 %.

**Why the slow modes are lost here.** The first explanation was written down before it was checked, the second after the
norms were in. Neither holds.

- *Rounding of the largest multiplier:* the noise would be the double-double's 1.1×10⁻¹⁶ times the largest multiplier,
  2.5×10⁻⁹ at D = 7, and a mode of rate 0.4 has a multiplier of 7. Refuted by the norms that `sink` reads. The forecast
  put the norm of the half-period map at 10⁸ to 10¹² times the largest multiplier; it is 10¹·³ to 10²·⁹ times. Also 19
  digits (`--real=long`) did not settle the slowest modes of solution 5 at D = 6 (section 7).
- *The joints' error times the norm:* the noise N = joints after closing × the largest singular value σ₁ of the map
  moves a rate by N / (e^{λh} h). It puts the sink at 1.3 (D 7) and 0.6 (D 6), which is met (this was made after seeing
  the norms, so it is weak), and at 0.13 for solution 5 at D = 6.25, where the other program has a mode of rate 0.452827
  and this program gives 0.4890 on grid b, 0.4413 and 0.5493 on grid d and 0.5646 on grid a: errors of 2.5 % to 25 %
  against a noise estimate of 2×10⁻⁴ to 2×10⁻³ (`sink`). Its forecast of the sink, 0.67 to 1.14, used a σ₁ one to two
  orders too high. The σ₁ itself depends on the grid, 10⁸·⁵ on grids b and d and 10¹⁰·⁰ on a. Not explained.

What fits is section 3's light cone. A mode of rate λ needs the map right in the first
$`p = (\frac n2-\lambda)/\lambda_g - 1`$ derivatives there, each costing about two digits. The p of the slowest settled
and the fastest lost modes:

| state | slowest settled | p | fastest lost | p |
|---|---|---|---|---|
| solution 5, D 4 | 0.4177 | 3.1 | none | |
| solution 6, D 6 | 1.2721 | 3.7 | 1.0172 | 5.3 |
| solution 6, D 7 | 1.3441 | 5.4 | 1.0874 | 6.8 |
| solution 5, D 6.25 | 0.981 (grids a, b, d within 0.12 %) | 5.0 | 0.4528 | 7.7 |

The edge lies near p = 5. *That is read off the table after the fact, not forecast*, and it rests on three states. The
runs' tolerance is 10⁻¹² and a derivative costs about two digits, so p of 5 to 6 uses it up. That reading fits the edge.
It was not tested by tightening the tolerance.

## 9. All rates in double-double, and a forecast for solution 6

The other program of section 8 has since been run on the states of
[flow_period](../solver/newmath/flow_period/README.md) (`growth_flow.py`, table `growth_flow.csv`, raw I1326-growthdd).
It solves the same equations on the same grids as the states were made with. What differs from `growth_low_d.py` is the
arithmetic, about 32 digits, and the way to the rates.

**The count** (*numerical evidence*). At all 25 states, 18 pairs of solution and D, exactly 2k − 1 settled real rates
lie above the light cone's: 1, 3, 5, 7, 9 and 11 for solutions 1 to 6. At D = 4 all six are counted. Seven pairs have
two grids, and no rate differs between them by more than 3×10⁻⁷. Three checks are built in (`check`):

- the rate 0 comes out twice, for the shift of the clock and for a constant added to φ;
- the next real rate below the modes is that of the light cone, κ/h, as the background alone gives it;
- the complex rates in the lists are never the same on two grids. They are multipliers of the discretized map, with
  residuals as small as those of the modes, so only a second grid rules them out.

**What the half-turn rule leaves over depends on the rate alone.** Mode j lags the solution's own wave by j half turns
and a part c. At D = 4 and 5 this part is one curve of the growth rate for odd j and one for even j, the same for
solutions 3 to 6 within 0.015 of a half turn. At D = 6 it is not: solution 3 lies 0.13 away. The curves are not derived
([PHASE_CURVES.md](PHASE_CURVES.md)).

**A forecast.** With the two curves of solutions 3 to 5 at D = 4, and the period and size of solution 6 extrapolated
from higher D (22.3911 and 11.2377, solved 22.391725 and 11.236), the eleven rates of solution 6 at D = 4 were written
down before the solution was solved there (`forecast`).

| mode | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| forecast | 0.3466 | 0.5378 | 0.7723 | 0.9837 | 1.2415 | 1.4775 | 1.7713 | 2.0404 | 2.3980 | 2.7221 | 3.3405 |
| solved | 0.3456 | 0.5380 | 0.7694 | 0.9851 | 1.2382 | 1.4788 | 1.7668 | 2.0406 | 2.3942 | 2.7260 | 3.3374 |
| miss | +0.30 % | −0.05 % | +0.37 % | −0.15 % | +0.26 % | −0.09 % | +0.26 % | −0.01 % | +0.16 % | −0.14 % | +0.09 % |

**A third program.** `family_referee.py modes` carries perturbations through its own evolution in double precision. For
solution 6 at D = 4 it gives ten of the eleven rates within 3×10⁻⁴ on two grids. The slowest, 0.3456, is not settled
there (0.3665 and 0.3513). The fastest mode grows by 2×10¹⁶ in half a period, so entries of rounding size below the
diagonal have to be set to zero first (`--split=1e-4`).

![Growing modes of solutions 1 to 6 at D = 4, with the forecast for solution 6](../solver/newmath/growth_flow.svg)

## 10. Reproduce

The states are in choptuik-large-d-raw2 at 272feae3, in the folders I1326-quiet-mm5, I1326-lowd-mm5, I1326-low4-mm5,
I1326-low5-mm5, I1326-s4low-win2, I1326-whole-d-dh170 and I1335-waves2-surface. One state takes 1 to 10 minutes per
grid, and solution 5 at D = 4 up to 50. The runs of section 8 are in the folder I1326-growth6-dh170 of the same
repository. A solution file of flow_period (.txt) is read in the place of a state.

```sh
python3 solver/newmath/growth_low_d.py selftest
python3 solver/newmath/growth_low_d.py rates ../core-states/I1326-low4-mm5/s4walk/M128/5.rts 4 --grid=c
python3 solver/newmath/growth_low_d.py rates ../core-states/I1326-quiet-mm5/s4_D4_M192.rts 4 --grid=c --shift=1e-3
python3 solver/newmath/growth_low_d.py rates ../choptuik-large-d-raw2/I1326-growth6-dh170/in/s6_7.txt 6 --grid=a --norm=1 --out=/tmp/s6_7_a.csv
python3 solver/newmath/growth_low_d.py slope ../choptuik-large-d-raw2/I1326-growth6-dh170/r1/s5_4_a.csv 1e-3 ../choptuik-large-d-raw2/I1326-growth6-dh170/r1/s5_4_a_shift.csv 1e-4 ../choptuik-large-d-raw2/I1326-growth6-dh170/r1/s5_4_a_shift1e-4.csv
python3 solver/newmath/growth_low_d.py versus ../choptuik-large-d-raw2/I1326-growth6-dh170/multi/0cb39af
python3 solver/newmath/growth_low_d.py sink ../choptuik-large-d-raw2/I1326-growth6-dh170/r3/s6_7_a.log ../choptuik-large-d-raw2/I1326-growth6-dh170/r3/s5_6.25_b.log --lam=0.452826566
python3 solver/newmath/growth_low_d.py path ../core-states/I1326-low4-mm5/s4walk/M128/5.rts 4
for c in table rule core "plot --check"; do python3 solver/newmath/growth_low_d.py $c; done
```

`table` needs the CSV only. `core` takes about two minutes and `wall` six, with python-flint. Controls that exit 1:
`selftest --mutate=source` and `sign`, `table --mutate=grid`, `rule --mutate=mass`, `turn` and `boost`,
`core --mutate=mass`, `wall --mutate=static`, `slope --mutate=rate`, `versus --mutate=other` and `sink --mutate=joint`.

## 11. Solution 7 from solutions 4 to 6

The method that gave solution 6 at D = 4 (section 9), unchanged: the lag of each mode is its number plus a small part,
read off at the same D as a function of the rate, one curve for odd modes, one for even ones, one line for the fastest
(`solver/newmath/growth_next.py`, `growth_next.csv`). The forecasts were written before the rates of solution 7
([FLOW_SEVEN.md](FLOW_SEVEN.md)) were read, apart from the three fastest at D = 5, which had been seen.

| D | control: solution 6 from 4 and 5 | bar | the thirteen rates of solution 7, from 4 to 6 |
| --: | --: | --: | --: |
| 5 | 0.32 % | 0.5 % | within 0.40 % |
| 6 | 3.2 % | 1.5 % | within 1.49 % |

At D = 6 only the six fastest rates of solutions 4 and 5 are settled on two grids, and only those are used. The curves
are read off, not derived.

## 12. From D = 8 up: solutions 2 to 5

The count 2k − 1 was made at D = 8 and above with the flow's own rates (`solver/newmath/midcount_count.py`, states
walked up in D by `midcount_walk.py`). A rate counts when three grids have it. Solution 1 gives 1/γ to 10⁻¹⁰ at D = 6,
8 and 10.

| solution | D counted | growing modes | not reached |
| --: | --- | --: | --- |
| 2 | 8 to 18.895 | 3, all real | 19 is not settled, 20 |
| 3 | 10 to 16 | 5, one complex pair from 14 | 9 and above 16.32 |
| 4 | 8 to 11 | 7, all real | above 11 |
| 5 | 8 to 9.375 | 9, all real | above 9.4 |

The walks stop at these D. Why is open: the solutions go on to D = ∞ in other programs. The square of the gap between
the two real rates of solution 2 near 2.4 is linear in D and reaches zero at D = 19.229, where the count from D = ∞ has
its pair (19.2290).

![growing rates of solutions 2 to 5 from D = 8 up](../solver/newmath/midcount_rates.svg)

Data: `midcount_rates.csv`, `midcount_rates_all.csv`. Controls that exit 1: `midcount_count.py check` with
`--mutate=drop`, `shift`, `cone`, `phase` and `solved`.
