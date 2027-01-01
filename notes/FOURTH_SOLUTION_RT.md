# The fourth echoing solution below D 5 (#1326)

**Verdict.** Solution 4 is followed from D 6 down to D 3.9 in Reiterer and Trubowitz's coordinates. Δ is still
rising there: Δ(4) = 15.0115190519 and Δ(3.9) = 15.5005447194. At both, two node settings on 128 points agree to
4×10⁻¹¹, and 96 and 128 points to 8×10⁻⁷. D 3.8 is solved too, at 16.017825619, but is not counted: there 96 and
128 points differ by 1.2×10⁻⁶. *Numerical evidence.*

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

D 3.8 is solved on 128 points, Δ = 16.017825619, but it is not counted. Its 96-point value differs by 1.2×10⁻⁶, above
the 10⁻⁶ of the rules. Its two node settings on 128 points agree to 3×10⁻¹¹. The next number of harmonics the program
has is 192, which would peak near 10 GB.

Δ is still rising at D 3.8, by 0.52 from D 3.9. No largest value is seen.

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

## 6. Filling D 5.5 to 9 (#1326)

`rtshoot newton` (96 harmonics, the settings of section 3, built with `-C target-cpu=native`) solved solution 4 at D
5.39 (the known case, 2.7e-11 from the stored period), 5.6, 5.7, 5.8, 5.9, 6.1, 6.65, 6.8 and 7.4. Five of them count in
[rest_wave_states.csv](../solver/newmath/rest_wave_states.csv) (D 5.39 to 5.9), written by the command below. D 6.65,
6.8 and 7.4 are solved (constraint below 2e-11) but their periods are 1.3e-5, 6.5e-6 and 1.1e-5 from the polynomial
through their six nearest neighbors, which lie 0.1 to 0.6 apart: the rule of 2e-6 cannot hold there until the gap is
dense, so they stay out of the table. A start is held: the period stays within about 1e-6 of the start's, and starts
with max\|F\| above about 5e-7 mostly failed (D 6.1 did at 9.3e-7). Runs at D 6.5, 6.8 and 7.4 stalled in the noise
1e-19 stage with a constraint near 1e-11 and ended NOT SOLVED at the 16-Jacobian budget; resuming from the last iterate
with `--accept=2e-6 --iter=6` solved D 6.8 and 7.4.

```
python3 solver/newmath/rest_wave_states.py --write=solver/newmath/rest_wave_states.csv \
    --drop=4:6.1,4:6.65,4:6.8,4:7.4 <raw folder>
```
