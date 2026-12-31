# The fourth echoing solution below D 5 (#1326)

**Verdict.** Solution 4 is followed from D 6 down to D 3.15 in Reiterer and Trubowitz's coordinates. Every requested D
from 3.8 to 3.2 is solved and passes the counting rules, and so does D 3.15. Δ(3.2) = 19.906982977 and
Δ(3.15) = 20.268843785. The period falls behind even spacing from D 3.72 down, by 0.24 (1.2%) at D 3.15. It is still
rising at D 3.15, so no largest value is reached. It rises fastest between D 3.25 and 3.2. *Numerical evidence.*

## 0. Forecast for D 3.8 to 3.2, written before the walk below D 3.9

At fixed D the period grows by nearly the same step from one solution to the next. "Even" is 2 Δ₃ − Δ₂ from the stored
periods of solutions 2 and 3. "Shifted" adds the amount by which solution 4 misses it, carried on from D 4 and 3.9.
The numbers are in `hp/data/spacing_s4_forecast.csv`, written by `solver/rt/rt_s4_spacing.py forecast`. *Conjecture.*
Section 7 sets them against the solved periods. Summed over the solves of each point, on 2 to 4 threads each, the time
was 0.3 to 3.7 h.

| D | even | shifted | hours forecast, on 6 threads |
|---|---|---|---|
| 3.8 | 15.992 | 16.028 | 0.5 |
| 3.7 | 16.573 | 16.598 | 1.2 |
| 3.6 | 17.200 | 17.213 | 1.2 |
| 3.5 | 17.871 | 17.873 | 2.0 |
| 3.4 | 18.587 | 18.578 | 2.2 |
| 3.3 | 19.343 | 19.323 | 3.0 |
| 3.2 | 20.123 | 20.092 | 3.5 |

## 1. The starts

The log-grid states of solution 4 (D 5 to 6, 117 to 189 harmonics) are mapped to the shooting solver's state by
`solver/rt/log_to_rt.py`, on 96 points and the nodes 0.06, 0.17, 0.28, 0.385, 0.49, 0.595, 0.7, 0.8, 0.9. It keeps the
state's own time label: Reiterer and Trubowitz's null coordinates do not depend on it, and the form A that
`rt_shoot_map.py` goes through needs hundreds of harmonics for these states. The residual and constraint of each start
(`rtshoot resid START --kc=192 --ks=320`):

| D | max \|F\| | constraint |
|---|---|---|
| 6 | 5.9×10⁻⁹ | 3.9×10⁻⁹ |
| 5.5 | 2.4×10⁻⁸ | 8.0×10⁻⁹ |
| 5.39 | 1.5×10⁻⁸ | 6.9×10⁻⁹ |
| 5.28 | 3.1×10⁻⁸ | 1.2×10⁻⁸ |
| 5.18 | 4.2×10⁻⁶ | 1.8×10⁻⁶ |
| 5.08 | 6.4×10⁻⁷ | 2.9×10⁻⁷ |
| 5 | 5.1×10⁻⁶ | 2.2×10⁻⁶ |

The map was first checked on solution 3 at D 10. RT's formula on the mapped state differs from the log-grid state's
period by 1.3×10⁻¹¹, and the shooting solver ends SOLVED from it at Δ = 3.911370253241 on 48 points.
The converter's four mutations each end with a FAIL line and exit 1: the light cone moved, λ scaled by 1 + 10⁻⁵,
n in place of n − 1 in the constraint, and a derivative dropped from the light rays. Unmutated it exits 0.

## 2. Against the log-grid periods

Each start solved on 96 points, against `hp/data/points_log_s4.csv`. *Numerical evidence.*

| D | Δ (shooting) | minus the stored period |
|---|---|---|
| 6 | 8.570119159013 | −3.7×10⁻⁹ |
| 5.5 | 9.740780942710 | +3.6×10⁻¹⁰ |
| 5.39 | 10.032947816365 | −1.4×10⁻⁹ |
| 5.28 | 10.337513621530 | −1.4×10⁻⁸ |
| 5.18 | 10.625173928475 | −4.1×10⁻⁸ |
| 5.08 | 10.923286291790 | +4.0×10⁻⁸ |
| 5 | 11.169551950887 | +4.9×10⁻⁷ |
| 5, on 128 points | 11.169551460687 | −3.5×10⁻¹² |

## 3. The walk below D 5

`solver/rt/rt_low.py` takes each step in four solves.

1. The start is predicted with order 6 from the nearest solved states, with the highest harmonics tapered, and solved
   on 96 points. Down to D 4.5 this solve used f64 factors only. Below, it goes through the noise levels 10⁻¹²,
   10⁻¹⁶ and 10⁻¹⁹, the last with exact factors.
2. That state is solved again on 128 points with exact factors. It is then handed to the predictor.
3. The second values come from 96 points, and from 96 points on the other nodes 0.05, 0.14, …, 0.92. At D 4 and below
   the other nodes are on 128 points, since a state on 96 no longer holds the constraint (4×10⁻⁶).
4. A table rebuilds the points from the records and refuses the ones that fail a rule.

The points are in `hp/data/points_rt_fourth.csv`. "Rows" is the largest of the solve's error and the change when the
equations are solved without the step's prior. *Numerical evidence.*

| D | Δ | points M | this minus 96 | this minus other nodes | rows | constraint |
|---|---|---|---|---|---|---|
| 5.3 | 10.281216740213 | 96 | | −5.8×10⁻¹⁰ | 5.5×10⁻⁹ | 1.1×10⁻¹⁰ |
| 4.9 | 11.487585864713 | 128 | −7.1×10⁻⁸ | +3.7×10⁻⁹ | 3.6×10⁻⁹ | 3.2×10⁻¹³ |
| 4.8 | 11.817664242517 | 128 | −2.2×10⁻⁷ | +1.5×10⁻⁹ | 2.4×10⁻⁹ | 5.6×10⁻¹³ |
| 4.7 | 12.160678045778 | 128 | −4.9×10⁻⁸ | | 4.4×10⁻⁹ | 1.7×10⁻¹² |
| 4.6 | 12.517596592331 | 128 | −3.9×10⁻⁹ | −3.6×10⁻¹⁰ | 3.4×10⁻⁸ | 7.9×10⁻¹² |
| 4.5 | 12.889412937849 | 128 | −6.1×10⁻¹⁰ | −3.0×10⁻¹⁰ | 2.7×10⁻⁸ | 2.8×10⁻¹¹ |
| 4.4 | 13.277126554206 | 128 | −3.8×10⁻⁸ | −1.1×10⁻⁹ | 4.6×10⁻⁸ | 8.4×10⁻¹¹ |
| 4.3 | 13.681786260352 | 128 | +9.9×10⁻⁸ | | 5.5×10⁻⁹ | 2.8×10⁻¹⁰ |
| 4.2 | 14.104606566946 | 128 | +2.4×10⁻⁷ | +3.0×10⁻⁹ | 2.6×10⁻⁹ | 9.1×10⁻¹⁰ |
| 4.1 | 14.547147685966 | 128 | −3.2×10⁻⁷ | | 1.2×10⁻¹⁰ | 3.8×10⁻⁹ |
| 4 | 15.011519051861 | 128 | +7.8×10⁻⁷ | −1.5×10⁻¹¹ | 3.3×10⁻¹⁰ | 2.0×10⁻⁸ |
| 3.9 | 15.500544719397 | 128 | −3.4×10⁻⁷ | +3.1×10⁻¹¹ | 5.9×10⁻¹⁰ | 7.2×10⁻⁸ |

On 128 points D 3.8 was not counted: its 96-point value differs by 1.2×10⁻⁶, above the 10⁻⁶ of the rules. It counts on
160 points (section 6).

The harmonics set how far this goes. The size of the highest ones on 128 points roughly doubles at each step of 0.1,
from 2.4×10⁻¹⁰ at D 4.6 to 6.7×10⁻⁸ at D 3.8. The constraint of the 96-point solves is 4×10⁻⁶ at D 4 and 3×10⁻⁵ at
D 3.8. A solve on 128 points peaks at 4.4 GB.

**A check that shares no code.** `solver/rt/review/rt_indep.py` integrated its own form of the equations through both D
4 states of 128 points, the one of the table and the one with other matching points. From the center to the first
matching point, and from each to the next, it meets the stored fields to 1.8×10⁻⁹ and 1.6×10⁻⁹. The constraints hold to
4.2×10⁻⁹ and 1.8×10⁻⁹ at every matching point. With μ off by 10⁻⁶ they miss by up to 3×10⁻⁶.

The step from the light cone to the last matching point is worse, and it depends on the setting and not on the solution:

| D | last matching point | largest difference |
|---|---|---|
| 4 | 0.91 | 6.3×10⁻⁶ |
| 4, other nodes | 0.92 | 3.7×10⁻⁸ |
| 4.2 | 0.91 | 4.6×10⁻⁶ |
| 4.4 | 0.91 | 3.5×10⁻⁷ |
| 4.6 | 0.91 | 2.4×10⁻⁷ |

The two states at D 4 have the same period to 1.5×10⁻¹¹. Solution 3 at D 4 on 96 points gives 2.0×10⁻⁸ in this step. Why
the first setting is worse was not found.

**The same check below D 3.9.** On the D 3.8 state of 160 harmonics (`--dps=45 --kc=300 --ks=300 --kt=160`), from the
center to the first matching point and from each to the next it meets the stored fields to 6.6×10⁻¹¹, and the
constraints hold to 2.1×10⁻¹⁰ at every matching point. With `--mutate=mu` (μ off by 10⁻⁶) they miss by up to 4.8×10⁻⁶
and 3.7×10⁻⁶. The step from the light cone to the last matching point is off by up to 1.0×10⁻⁶.

The same check on states of 192 harmonics, with `--kt=192`:

| D | center and between matching points | constraints | light cone to the last matching point |
|---|---|---|---|
| 3.4 | 2.0×10⁻¹⁰ | 8.5×10⁻¹⁰ | 2.4×10⁻⁷ |
| 3.25 | 1.5×10⁻⁸ | 5.2×10⁻⁸ | 8.5×10⁻⁷ |
| 3.2 | 1.2×10⁻⁷ | 4.1×10⁻⁷ | 1.8×10⁻⁷ |

The first two columns grow as D falls with the constraint of the solve itself, which is 2.9×10⁻⁷ at D 3.2. The period
from the light cone's data agrees with the solver's to 3×10⁻¹⁵ at D 3.2.

**Growing modes.** At D 4 a count gives exactly seven at rates 0.25 to 6, all real. Rates 0.02 to 0.25 are not settled
([SECOND_SOLUTION.md](SECOND_SOLUTION.md) section 7).

## 4. Controls

`solver/rt/rt_control.py` says what counts as a point. A state with a constraint above 10⁻⁶ is refused: the D 5
start, at 2.2×10⁻⁶, gives exit 1, and with `--mutate=nobar` it counts and the check exits 0. The solved D 5.5 state, at
1.3×10⁻¹¹, counts.

The other control multiplies every field of the solved D 5.5 state by a factor and solves again.

| factor | result | exit |
|---|---|---|
| 1.05 | not counted: the solve does not end SOLVED | 1 |
| 1.000001 | not counted: Δ is 6.3×10⁻⁶ from the unscaled value | 1 |
| 1.00000001 | counted: Δ is 5.1×10⁻⁸ from the unscaled value | 0 |
| 1.00000001, `--mutate=ref` | not counted against a reference moved by 10⁻⁵ | 1 |

So the solver returns only from very near a solution. The weak directions are held near the start, and a start that is
off by 10⁻⁶ of itself stays off.

Before the walk below D 3.9, the controls were run again on an x86-64 Windows machine with the same program, built
there:

| control | result | exit |
|---|---|---|
| D 4 predicted from the 128 states at D 4.1 to 4.6 and solved on 128 | 15.0115190524, 6×10⁻¹⁰ from the table | 0 |
| D 5.5 state scaled by 1.05 | not counted: the solve diverges | 1 |
| D 5.5 state scaled by 1.00000001 | counted, +5.1×10⁻⁸ | 0 |
| the same, `--mutate=ref` | not counted | 1 |
| the 96-point D 3.8 state, constraint 1.8×10⁻⁶ | refused | 1 |
| the same, `--mutate=nobar` | counted | 0 |

## 5. What fails

- **Long steps.** From D 4.7 to 4.5 in one step the start has max |F| = 8×10⁻³ and the solve is refused. The order 6
  start's |F| from the points above is 4×10⁻⁴ at D 4.8, 10⁻³ at 4.6 and 8×10⁻³ at 4.5. The variables 1/D,
  √(D − 3) and ln(D − 3) do about equally.
- **Unpolished states.** A solve with f64 factors alone leaves noise in the highest harmonics (2×10⁻⁶ against 10⁻¹⁰
  after the exact solve). The predictor amplifies it, and the next step is refused even at half the length. So each
  point is solved again on 128 points before the next step.
- **Two noise levels are too few.** With 10⁻¹² and 10⁻¹⁹ the solver asks the first stage for a step of 10⁻⁶ before it
  goes on. From a predicted start at D 4.4 the steps stalled at 3×10⁻⁵ and the solve was refused. With 10⁻¹⁶ in
  between, the first stage ends at 10⁻⁴ and the solve goes through.
- **D 4.65 is not solved.** The first solve on 128 points ended SOLVED at Δ = 12.337337 with 6.5×10⁻⁷ by the rows,
  above the 3×10⁻⁷ of the rules. It is 1.4×10⁻⁵ from what the points above give. From another start, the exact last
  stage wandered between 12.33733 and 12.33736 on 96 and on 128 points. No value at D 4.65 is quoted.
- **End nodes.** On 128 points and below D 5 the usual first and last nodes, 0.06 and 0.9, are too far in for the end
  series. The nodes 0.048 to 0.91 are used instead.
- **A start too far.** Below D 3.5 a solve diverges when its predicted start is too far off. D 3.4 on 160 from D 3.5 and
  above, a step of 0.1, diverged; from D 3.45 and above it solved. D 3.25 on 192 from D 3.3 and above diverged too: the
  first step in the weak directions was 2.4×10⁻², and the next step in the others was 9. With a first stage at noise
  10⁻¹⁰, which damps the weak directions more (`--noise`), it solved on 160.
- **D 3.2.** With a first stage of 10⁻¹¹ the first weak step is 4.6. With 10⁻¹⁰ the stage takes more than 20 Jacobians,
  the step shrinking by about 0.9 each, and the 160 solve used all of its 30. Its state, close to solved, was the start
  of the solves on 192.
- **D 3.15.** On 160 the first stage stalls: the step shrinks by about 0.97 a Jacobian. With the stages before the last
  ending at a step of 10⁻³ (`--pass=1e-3`) the solve goes through.

## 6. Below D 3.9

The walk goes on from the states above with `solver/rt/rt_s4_low.py`, which runs `rt_low.py`'s solve with its own
node sets and orders for 160 and 192 harmonics. Each new harmonic count was compiled into the solver
(`solver/rt/shoot`). The states and logs are in folder `I1326-s4low-win2` of the second raw-data repository.

| D | Δ | points M | this minus the lower M | this minus other nodes | rows | constraint |
|---|---|---|---|---|---|---|
| 3.8 | 16.017825618732 | 160 | +3.1×10⁻¹¹ (128) | +2.6×10⁻¹² (128) | 9.1×10⁻¹¹ | 1.3×10⁻⁹ |
| 3.7 | 16.567638548537 | 160 | −8.6×10⁻¹¹ (128) | 0 (160) | 9.6×10⁻¹¹ | 1.9×10⁻⁹ |
| 3.6 | 17.154602918957 | 160 | −7.9×10⁻¹² (128) | −1.4×10⁻¹⁴ (160) | 8.7×10⁻¹¹ | 1.3×10⁻⁸ |
| 3.5 | 17.782983624937 | 160 | +3.1×10⁻⁹ (128) | −2.2×10⁻¹² (160) | 8.5×10⁻¹¹ | 1.2×10⁻⁷ |
| 3.45 | 18.113619062153 | 160 | | +1.1×10⁻¹¹ (160) | 8×10⁻¹¹ | 2.1×10⁻⁷ |
| 3.4 | 18.455268750360 | 192 | −8.5×10⁻¹¹ (160) | −8.6×10⁻¹³ (160) | 7×10⁻¹¹ | 5.2×10⁻⁹ |
| 3.35 | 18.807442681075 | 160 | | −7.3×10⁻¹¹ (160) | 8×10⁻¹¹ | 4.1×10⁻⁷ |
| 3.3 | 19.168891059937 | 192 | +2.7×10⁻¹⁰ (160) | +8.6×10⁻¹³ (192) | 7×10⁻¹¹ | 3.3×10⁻⁸ |
| 3.25 | 19.537056305914 | 192 | −7.2×10⁻⁹ (160) | −6×10⁻¹³ (192) | 7×10⁻¹¹ | 7.3×10⁻⁸ |
| 3.2 | 19.906982977102 | 192 | | −1.5×10⁻¹¹ (192) | 7×10⁻¹¹ | 2.9×10⁻⁷ |
| 3.15 | 20.268843784699 | 224 | +9.3×10⁻⁸ (160) | −8×10⁻¹⁴ (224) | 6×10⁻¹¹ | 1.6×10⁻⁸ |

What it took:

- **More harmonics.** 160 and 224 were added to the sizes of the program. The constraint of the 160-point solves grows
  as D falls and passes 10⁻⁶ at D 3.3. From D 3.3 down the point is solved on 192, which keeps it below 10⁻⁶ to D 3.2.
  D 3.15 is solved on 224.

| D | constraint on 160 | constraint on 192 | constraint on 224 |
|---|---|---|---|
| 3.5 | 1.2×10⁻⁷ | | |
| 3.4 | 1.6×10⁻⁷ | 5.2×10⁻⁹ | |
| 3.3 | 1.7×10⁻⁶ | 3.3×10⁻⁸ | |
| 3.25 | 3.1×10⁻⁶ | 7.3×10⁻⁸ | |
| 3.2 | | 2.9×10⁻⁷ | |
| 3.15 | 1.7×10⁻⁵ | | 1.6×10⁻⁸ |

- **The start.** Down to D 3.5 each point has a solve on 128 and one on 160. From D 3.7 down the 128 solve starts on the
  polynomial in 1/D through the solved states, of order 6, or 8 at D 3.5, and the 160 solve starts from it. At D 3.4 the
  solve on 128 shrank its step by only about 0.9 a Jacobian and was stopped. From D 3.45 down the start is predicted on
  160 with order 8.
- **The predictor's variable.** Against the solved states at D 3.5 and 3.3, the start in 1/D is nearer than the start
  in √(D − 3) at every order from 6 to 10 but one (order 6 at D 3.3). 1/D is used throughout.
- **A start of its own.** Down to D 3.5 the 160 solves start from the 128 solution, so their agreement could be the
  solver keeping near its start. It is not: D 3.6 on 160 from a start predicted through D 3.7 and above gives
  17.154602918960, 3×10⁻¹² from the value in the table.

## 7. Against even spacing

"Even" is 2 Δ₃ − Δ₂ at the same D. The numbers are in `hp/data/spacing_s4.csv`, written by
`solver/rt/rt_s4_spacing.py score`. *Numerical evidence.*

| D | even | Δ₄ | Δ₄ − even |
|---|---|---|---|
| 4 | 14.954 | 15.012 | +0.058 |
| 3.9 | 15.454 | 15.501 | +0.047 |
| 3.8 | 15.992 | 16.018 | +0.025 |
| 3.7 | 16.573 | 16.568 | −0.006 |
| 3.6 | 17.200 | 17.155 | −0.045 |
| 3.5 | 17.871 | 17.783 | −0.088 |
| 3.4 | 18.587 | 18.455 | −0.132 |
| 3.3 | 19.343 | 19.169 | −0.174 |
| 3.25 | 19.732 | 19.537 | −0.195 |
| 3.2 | 20.123 | 19.907 | −0.216 |
| 3.15 | 20.508 | 20.269 | −0.239 |

Solution 4 does not keep to even spacing. It crosses it between D 3.8 and 3.7 and then falls further below it, by about
0.04 per 0.1 in D from D 3.6 down. The forecast "shifted", which carried the miss of D 4 and 3.9 on, was too high at
every D.

**The largest period.** Δ₄ rises at every step down to D 3.15. The rise per step of 0.05 from D 3.4 down is 0.352,
0.361, 0.368, 0.370 and 0.362, so it is largest between D 3.25 and 3.2 and is falling below. Solutions 2 and 3 have
their largest periods at D 3.20 and 3.07 (`hp/data/solutions_all_D.csv`). Even spacing has its own at D 3.025. That of
solution 4 is below D 3.15 and is not reached. D 3.1 was not tried.
