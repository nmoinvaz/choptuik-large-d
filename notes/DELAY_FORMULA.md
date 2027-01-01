# The delay of the strongest gravity in the core: three leads, none closes it (#1326)

Status words are those of the README. Every number comes from `solver/newmath/delay_core.py` (rows in
`solver/newmath/delay_core.csv`, its `score` prints the tables below) and from `flow_shell_states.csv`.

Notation as in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) and [CENTER_FLIP.md](CENTER_FLIP.md): $`n = D-2`$,
$`s = \sqrt{D-1}`$, $`w = 2\,\mathrm{arcoth}\,s`$, $`C = 2m/r^{n-1}`$, the clock is $`-\ln R`$ and $`X = r/R`$ on the
past light cone. The *lag* is the clock of the largest C in the core minus the clock at which the exact shell of the
reversal is at the core's radius $`X_{\rm core}`$ (relation R238, `flow_shell.py`).

**Verdict.**

1. **No lead gives the lag** (*numerical evidence*). Against the mean lag of solutions 3 to 6, with nothing fitted, no
   lead is within 0.05 at D 3.5, 4, 5 and 6 (section 1).
2. **The lag depends on D only** (*numerical evidence*). At one D the lag of solutions 3 to 6 agrees within 1.0 % (D 4)
   to 1.4 % (D 5) and C at the peak within 0.3 %, while the half period h differs by 23 to 66 % and the rate F of the
   center at its maximum by 5 to 15 %. So the delay is set by the equations at that D and not by the solution's timing
   (section 2).
3. **What the lag means in space** (*derived*, from the definition): the exact shell is at
   $`r_{\rm shell}/r_{\rm core} = e^{-{\rm lag}\,e^{w}}`$ at the peak, far inside. It is 1/312, 1/121, 1/40 and 1/27 of
   the core radius at D 3.5, 4, 5 and 6. So the strongest gravity does not come when the shell reaches the core's
   radius, but after the shell has gone far in. lag $`e^w`$ is not constant, lag is.

## 1. The leads

The lag is the mean of the solutions 3 to 6 at that D.

| D | lag | lead 1: F max − arrival | lead 2: isolated bounce, L = 1.15 / 1.5 / 2 | lead 3: ray to the center | w | 1/n |
| :-- | :-- | :-- | :-- | :-- | :-- | :-- |
| 3.5 | 1.2929 | 1.35 (one state) | 1.99 / 1.48 / 0.97 | 0.62 (unreliable, X_core at the floor) | 1.491 | 0.667 |
| 4 | 1.2840 | 1.43 / 1.41 / 1.30 / 1.40 | 1.09 / 1.03 / 0.91 | 3.81 / 3.82 / 3.82 | 1.317 | 0.500 |
| 5 | 1.2318 | 1.48 / 1.49 / 1.49 | 1.16 / 1.06 / 1.00 | 4.28 / 4.28 / 4.26 | 1.099 | 0.333 |
| 6 | 1.2553 | 1.59 / 1.58 / 1.57 | 1.56 / 1.26 / 1.18 | 4.95 / 5.10 / 5.32 | 0.962 | 0.250 |

**Lead 1, the center's rate turns round** (R096). At each moment the core is the regular self-similar solution of the
rate F = T/r_c that the center has then, and F is read from the flat core, $`C \approx (r/(s\,r_c))^2`$. F agrees with
the `max_after` of `reversal_core.csv` within 1.8 % (`check`, control `--mutate=scale` fails). It gives the core's C
only as the family value $`C_{\max}(F)`$, which is 0.0018 to 0.009 below the measured C at the peak (about 1 %). The
family's largest C over all rates (rate 80: 0.7328, 0.5436, 0.3479, 0.2544 at D 3.5, 4, 5, 6) is below the measured C at
the peak at D 3.5 (0.7397 to 0.7403) and D 4 (0.5468 to 0.5483), so there the self-similar core alone cannot reach the
peak. At D 5 (0.3462) and D 6 (0.2518 to 0.2521) it is above it, so no such statement holds there. The time from the
shell's arrival to F's maximum is 1.30 to 1.59, not the lag, and it varies by 9 % between solutions at D 4 where the lag
varies by 1 %. F has no closed equation here, so this lead is at best a reduction of the lag to another measured time,
and it is the wrong one (the peak comes 0.01 to 0.33 before F's maximum, the miss growing with D). It misses the bar at
D 3.5 (+0.06), 4 (+0.10), 5 (+0.26) and 6 (+0.33).

**Lead 2, the center's own bounce** ([CENTER_FLIP.md](CENTER_FLIP.md)). An isolated core of rate s meets the exact
reversal at the distance L, and the lag is read in the same way. It has a free parameter and its lag falls with L: at D
4, 1.40, 1.09, 1.03, 0.91 for L = 0.8, 1.15, 1.5, 2. At D 5 and 6 the L = 0.8 run leaves the grid. No L gives the four
lags with one value of the distance, so the bounce does not fix the lag. It fails.

**Lead 3, a ray from the shell to the center and back.** The ingoing ray from the shell's place at arrival to the center
takes 3.81, 4.28 and 4.95 (s4) at D 4, 5, 6 in clock, 3.0 to 4.1 times the lag, and it grows with D while the lag is
flat. The way back along the cone takes no clock (constant s slices are the outgoing cones), so the round trip is the
same number. D 7 does not converge, and the D 3.5 ray starts at a radius 2.8×10⁻³ that is at the table's floor 2.5×10⁻³.
It fails by a factor 3 to 4.

**Lead 4, constants of the exact reversal.** w is within 0.05 only at D 4 (+0.033), at D 3.5 (+0.198), 5 (−0.133) and 6
(−0.293) it is not, and it is monotone where the lag is not (minimum near D 5.4). 1/n and ln 2/n miss by 0.6 to 1.1. The
clock $`\sigma = s\,w/(2n) - \ln\cosh(w/2)/n`$ of the exact shell at its parameter d = w (`flip_shell.curve`), taken
twice, misses by 0.06, 0.35, 0.60 and 0.77 (D 3.5 to 6). It fails.

## 2. What the delay depends on

| D | solutions | lag spread | C peak spread | F max spread | h spread |
| :-- | :-- | :-- | :-- | :-- | :-- |
| 3.5 | 2 | 0.6 % | 0.1 % | | 22.7 % |
| 4 | 4 | 1.0 % | 0.3 % | 15.4 % | 65.7 % |
| 5 | 3 | 1.4 % | 0.0 % | 5.4 % | 38.4 % |
| 6 | 3 | 0.3 % | 0.1 % | 4.9 % | 36.3 % |

The spread is the range over solutions divided by the mean, a spread over solutions and not an error bar. What is left
is a function of D that the notes do not derive: the C at the peak and the lag, both the same for all solutions at a D,
with the lag not monotone in D (1.29, 1.22, 1.25 at D 3.5, 5.4, 6).

## 3. What is not done

- The equation that fixes the lag. A derivation would take the core at the peak, which is not the regular self-similar
  family, so it needs the core's deviation from it near the peak. It is not attempted here.
- The D 3.5 ray and the D 7 rays (below the table's floor, and no convergence).
- Other lags than those of R238's solutions 3 to 6.

## 4. Reproduce

```
python3 solver/newmath/delay_core.py check --tab=DIR
python3 solver/newmath/delay_core.py family
python3 solver/newmath/delay_core.py events --tab=DIR
python3 solver/newmath/delay_core.py ray --tab=DIR
python3 solver/newmath/delay_core.py iso
python3 solver/newmath/delay_core.py score
```

DIR holds the metric tables, rebuilt from the solutions with `tables.sh` of the raw-data folder `I1326-shellD-dh370`
(about 12 min per state on one thread). The controls `check --mutate=n`, `--mutate=sign` and
`--tab=DIR --mutate=scale` each exit 1.
