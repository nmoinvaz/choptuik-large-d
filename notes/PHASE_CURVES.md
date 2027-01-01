# The two curves of the half-turn rule: not derived

Mode $`j`$ of a solution lags $`j`$ half turns plus a part $`c`$ behind the solution's own wave
([GROWTH_LOW_D.md](GROWTH_LOW_D.md), section 4). At D = 4 and 5, $`c`$ lies on one curve for the odd modes and on
another for the even modes. The question was whether both curves follow from the linear wave in a rest with nothing
fitted (#1326). **They do not, yet.** Everything here is *numerical evidence* or a hand estimate.

![c against the growth rate: solved modes, the wave with a wall at the core, and the estimate by hand](../solver/newmath/phase_curves.svg)

| part of the question | verdict | what comes out |
|---|---|---|
| mean of the two curves, by hand | D 4 yes, D 5 no | within 0.035 at D 4; high by 0.060 to 0.096 at D 5 |
| odd less even, by hand | size only | $`2\lvert R\rvert/\pi`$ is 1.1 to 2.4 times the table's; the sign is not fixed |
| odd less even, linear wave with a wall at the core | sign yes, size no | right sign at all 16 pairs of D 4; 0.8 to 6.0 times the table's; no wave at D 5 and 6 |
| what the alternation needs | reflection at the reversals | without it the zigzag is at most 0.043, with it at least 0.242 |
| the split between solutions at D 6 | no | table 0.12 to 0.15 between solutions 3 and 5, by hand 0.02 to 0.03 |
| the fastest mode | no | above the estimate's band at D 4 and 5; the wave has none |
| D 7 | not tested | the core's tail no longer oscillates, so its phase is not defined |
| the metric's answer to the perturbation | needed for every mode | with the metric held fixed no mode is left |

The step that fails is the core. The result depends strongly on where the core is put and on how its phase is put in,
while a reversal's line is crossing it.

## 1. Which modes are odd (by hand)

All $`2k-1`$ growing modes of solution $`k`$ keep their sign over half a period, as the solution's own wave changes
with it. So odd and even are not the two multipliers $`+1`$ and $`-1`$. They are the parity of the count of half turns:
mode $`j`$ has $`j`$ fewer than the solution's own.

Section 5 of GROWTH_LOW_D.md puts the core's phase $`B`$ into the condition. A reflected part adds $`r_j`$:

```math
\frac{\Phi_0(\mu)-\Phi_0(\nu_j)}{\pi} = j + \frac{\arg B(\lambda_j)-\arg A}{\pi} + r_j .
```

A weak reflection $`R`$ from a place where the standing wave has the phase $`\chi`$ gives
$`r_j \approx (\lvert R\rvert/\pi)\,\sin(2\chi + \arg R)`$.

- From the core, $`2\chi`$ changes by $`2\pi`$ from one mode to the next. Nothing alternates.
- From half way in phase, it changes by $`\pi`$. Neighbors then differ by up to $`2\lvert R\rvert/\pi`$.

A reversal is not a reflector at a place. Its potential sits on a spacelike line that crosses every radius once. So the
argument gives a size and no sign.

## 2. The estimate by hand against the table

The mean is the core's shift of GROWTH_LOW_D.md section 5, which is not new here. The difference is
$`2\lvert R\rvert/\pi`$, with $`R`$ of [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md) section 3 where the reversal's line meets
$`\rho_0`$. The table had been seen in outline before the numbers were written down; the code that makes them reads no
table.

| D | rate | mean, by hand | mean, table | odd less even, by hand | table |
|---|---|---|---|---|---|
| 4 | 0.5 | 0.703 | 0.683 † | 0.148 | 0.083 † |
| 4 | 1.0 | 0.705 | 0.670 | 0.146 | 0.061 |
| 4 | 1.5 | 0.703 | 0.669 | 0.151 | 0.061 |
| 4 | 2.0 | 0.699 | 0.680 | 0.168 | 0.082 |
| 4 | 2.5 | 0.695 | 0.690 † | 0.211 | 0.085 † |
| 5 | 0.5 | 0.769 | 0.709 † | 0.119 | 0.093 † |
| 5 | 1.0 | 0.766 | 0.680 | 0.104 | 0.057 |
| 5 | 1.5 | 0.765 | 0.669 | 0.101 | 0.052 |
| 5 | 2.0 | 0.766 | 0.680 | 0.107 | 0.067 |
| 5 | 2.5 | 0.769 | 0.692 † | 0.127 | 0.063 † |

The table's columns are solution 5's modes, interpolated. † marks a rate past the last mode of one of the two curves,
where that curve's end value is used.

## 3. The linear wave with the reversals in it

The equation of [REST_WAVE.md](REST_WAVE.md) section 1 is solved exactly on the flat wedge, with every reversal's
potential added and a wave that is smooth at the light cone. The core is a wall, put where the core's own wave, with
the phase $`B`$ at $`\rho_0`$, has its next zero inward. Each mode has its own wall. The search starts at the solved
rate. No constant is fitted.

| D 4, solution | table, odd less even | wave with a wall | mean miss in $`c`$ |
|---|---|---|---|
| 2 | 0.126 | 0.762 | 0.318 |
| 3 | 0.094 to 0.101 | 0.381 to 0.415 | 0.150 |
| 4 | 0.068 to 0.091 | 0.251 to 0.295 | 0.094 |
| 5 | 0.060 to 0.096 | 0.071 to 0.246 | 0.055 |

The shapes are right at solution 4: the odd modes dip and rise, the even ones are flat. The size is not. It falls from
solution 2 to solution 5, much faster than the table's. At D 5 and 6 the wave has no solution for any mode. The
fastest mode has none at any D.

Two things show that the core is the failing factor.

- **The same phase as a log slope** at $`\rho_0`$ gives the opposite sign at all 5 pairs of solution 4:
  $`c`$ = 0.583, 1.030, 0.461, 0.923, 0.624, 0.834 against 0.729, 0.640, 0.707, 0.640, 0.731, 0.642. The two forms
  differ because the potential is not zero at $`\rho_0`$ while a reversal crosses it.
- **Where the wall stands** sets the size. With a hard wall at $`f\rho_0`$ neighbors differ by 0.315 to 0.379 at
  $`f = 0.9`$, by 0.12 to 0.17 at $`f = 1`$, and by at most 0.012 from $`f = 1.3`$ on (modes from 3).

## 4. Controls

- **No reflection.** With $`-6/\cosh^2\chi`$, which reflects nothing, in place of $`V`$, the zigzag of D 4 is at most
  0.043, against at least 0.242 with $`V`$.
- **Reflection of the other sign.** It cannot be made for $`V`$ alone, whose reflected and passing parts are fixed
  together. The nearest pair is $`-l(l+1)/\cosh^2\chi`$ at $`l = 0.75`$ and 1.25: equal $`\lvert R\rvert`$, opposite
  sign. It does **not** give mirrored alternations (at most 0.018 against 0.16 to 0.47). The passing part differs too,
  so this control decides nothing about the sign.
- **Odd and even exchanged** in the table: the wave then has the right sign at 0 of 16 pairs, and the check fails.

## 5. The metric's answer

The flow was linearized about stored states twice: as it is, and with the three metric terms of the perturbation set to
zero. The first gives the table's rates within 2×10⁻⁴. A mode has a real multiplier with the solution's own sign.

| D, solution | modes | with the metric held fixed: real rates of that sign above 0.01 | growing complex pairs |
|---|---|---|---|
| 4, 3 | 5 | none | 1 |
| 4, 4 | 7 | none | 2 |
| 4, 5 | 9 | none | 4 |
| 5, 4 | 7 | none | 4 |

So the modes need the metric's answer. With the metric held fixed the flow still grows, but not through these modes.

This holds the metric fixed in the flow's own coordinates, which is a choice of gauge. REST_WAVE.md section 1 has
$`1/(4\cosh^2\chi)`$ for a test field and $`-2(\ln u)''`$ as the part the metric adds. That part is already in $`V`$, so
the metric's answer does not explain what section 3 misses.

## 6. D 6, the fastest mode, D 7

At D 6 the table's odd modes of solutions 3, 5 and 6 are at 0.814, 0.695 and 0.660 at rate 1. By hand they are 0.822,
0.811 and 0.802: the order is right, the split is not. The wave with a wall has no solution.

The fastest modes have $`c`$ = 0.87 to 1.00 at D 4 and 0.91 to 0.94 at D 5. The estimate's upper edge stops short of
each. At D 6 it is on either side. The "upper end" of GROWTH_LOW_D.md section 5 is not derived here either.

At D 7 solved rates exist, but `growth_low_d.py path` stops on the state of solution 5: the core's tail of a static
perturbation does not oscillate there, so $`\arg A`$ is not defined.

## 7. Open

The core while a reversal's line crosses it. Neither a wall nor a slope at $`\rho_0`$ stands for it. The next step is to
solve the linear wave inside $`\rho_0`$ over the whole reversal and join it to the outside, with no single radius.

## Reproducing

The table of lags and the flow states are in choptuik-large-d-raw2, folder `I1326-phasecurve-m3/in` (commit bd6f8c98).
From the repository's root, with python-flint, at most three processes of one thread:

```
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
IN=../choptuik-large-d-raw2/I1326-phasecurve-m3/in
python3 solver/newmath/phase_curves.py forecast
python3 solver/newmath/phase_curves.py run $IN/round45.csv $IN/st
python3 solver/newmath/phase_curves.py compare
python3 solver/newmath/phase_curves.py plot --check
python3 solver/newmath/growth_low_d.py path $IN/st/s5_7_G3.txt 5
```

`run` takes about 20 minutes. Each of these must exit 1: `compare --mutate=` noR, swap, lead0, low, split, pt, wave,
unfrozen, form or near, and `plot --check --mutate=stale`. The last command stops on D 7, as section 6 says.
