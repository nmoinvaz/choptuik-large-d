# Where do the light rings of low dimensions go? (#1335)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). A
ring is a light ray that repeats every half echo, T = Δ/2: a fixed point of the return map of
[LIGHT_RAYS.md](LIGHT_RAYS.md), whose n = D − 2, τ, x = r/(−t) and y = xπ are used here. Turns are the angle the ray
advances in T, over 2π. The trace is that of the return map. A ring with a real trace between −2 and 2 is stable.
Positions x are at τ = 0. Code [ring_map.py](../solver/newmath/ring_map.py) (its docstring has the commands), tables
`solver/newmath/ring_map_*.csv`, logs and forecasts in the raw folder `I1335-hidring-macm3/` of choptuik-large-d-raw2.

**Verdict** (*numerical evidence*).

- Solution 1 has its two real rings at every D we could read from 3.04375 to 3.46. They meet at D = 3.46268.
- Above that D the pair goes on at complex x, with complex turns and trace. We followed it to D = 10.
- All six pairs of solutions 1, 2 and 3 end the same way: two rings meet at trace 2 and leave the real axis.
- The complex ring of solution 1 predicts solved wave rates, with a miss that falls about like one over the number of
  lobes.
- Nothing singular happens to the ring at D = 3.55. A center series used past its limit made it look so.
- Just above D = 3, solutions 2 and 3 each have one more pair close to the center.

![Turns of every ring against D](../solver/newmath/ring_map.svg)

## 1. Real rings of solution 1 below D = 3.2

| D | stable ring: x, turns, trace | unstable ring: x, turns, trace |
|---|---|---|
| 3.2 | 0.02972, 1.3174, −0.223 | 0.06579, 1.6800, 34.89 |
| 3.175 | 0.02691, 1.3671, −0.004 | 0.06060, 1.8374, 41.76 |
| 3.15 | 0.02435, 1.4263, 0.103 | 0.05513, 2.0378, 50.98 |
| 3.125 | 0.02195, 1.5003, 0.108 | 0.04940, 2.3030, 63.99 |
| 3.1125 | 0.02077, 1.5456, 0.082 | 0.04643, 2.4713, 72.72 |
| 3.1 | 0.01959, 1.5989, 0.040 | 0.04339, 2.6736, 83.68 |
| 3.0475 | 0.01419, 2.0198, −0.237 | 0.02958, 4.3662, 192.86 |
| 3.045 | 0.01389, 2.0572, −0.253 | 0.02886, 4.5222, 204.31 |
| 3.04375 | 0.01374, 2.0771, −0.261 | 0.02849, 4.6056, 210.51 |

Each state was sampled twice, with 300 and with 400 nodes on two different inner regions, and the second sampling was
also run with twice the integration steps (`ring_map_low.csv`). All agree to the digits shown, except in the last
digit of some traces. x agrees to 6×10⁻⁹. The trace agrees to 7×10⁻⁵ for the stable ring and to 2×10⁻⁶ of its value
for the unstable one. Down to D = 3.1 the slicing equation is missed by at most 1.7×10⁻⁶ on the path, and below that by
at most 9.2×10⁻⁶. |det − 1| is at most 4×10⁻⁷.

x/(D − 3) does not settle. It is 0.149 and 0.329 at D = 3.2, 0.196 and 0.434 at 3.1, and 0.314 and 0.651 at 3.04375.

The miss of 0.05 at D = 3.1 reported in LIGHT_RAYS.md, section 3a, is one of resolution: 401 nodes spread over a wide
range of x are too coarse near the center, and nodes on an inner region resolve it. States nearer D = 3 than 3.04375
were not readable.

## 2. Above the merger: the ring at complex x

The two real rings meet at D = 3.46268, at x = 0.0890, 0.983 turns and trace 2.0000 (`ring_map_merger.csv`). Above it
the ray equations have a closed solution at complex x, with real τ. Its complex conjugate is the second one. The
values up to D = 3.55 are from a series on a window of x, and from D = 3.6 from a rational continuation of it.

| D | x | turns | trace |
|---|---|---|---|
| 3.475 | 0.0909 − 0.0079i | 0.9700 + 0.0007i | 1.73 − 2.52i |
| 3.5 | 0.0946 − 0.0142i | 0.9444 + 0.0037i | 1.24 − 4.39i |
| 3.55 | 0.1019 − 0.0234i | 0.8980 + 0.0118i | 0.54 − 6.75i |
| 3.6 | 0.1091 − 0.0313i | 0.8570 + 0.0210i | 0.15 − 8.50i |
| 3.7 (second gauge) | | | 0.09 − 11.21i |
| 3.8 | 0.1361 − 0.0604i | 0.7304 + 0.0562i | 0.73 − 13.24i |
| 4 | 0.1607 − 0.0885i | 0.6407 + 0.0842i | 3.16 − 15.70i |

At D = 6 the trace is about 16.5 − 5.0i and at D = 10 about 11.1 + 4.3i, where two cuts of the radial series still
differ by 0.04 and 0.1. Up to D = 4 the second gauge agrees between cuts to 0.004.

What was varied (`ring_map_complex.csv`, `ring_map_beyond.csv`, `ring_map_nodes.csv`):

| change | difference in the trace |
|---|---|
| radial series cut at 90 or 60 terms, 192 or 256 harmonics | ≤ 3×10⁻⁴ up to D = 3.51, ≤ 0.007 up to 3.53, 0.048 at 3.54, 0.004 at 3.55 |
| 200 or 400 integration steps, D = 3.475 | 1×10⁻⁷ |
| 160 or 240 nodes | 3×10⁻⁵ at D = 3.5, 0.006 at 3.55 |
| 400 or 800 steps on 240 nodes, D = 3.55 | 0.002 |
| second gauge (α = c a, c = 1) at D = 3.5 | 1.2433 − 4.3935i in both; turns agree to 10⁻⁵ |
| starting phase τ = half of T, D = 3.5 | same turns and trace |

Three starts must fail, and do. A background late by a quarter echo on part of the path moves the trace by 5.4. The
state of D = 3.55 used at 3.5 moves it by 2.5. A real start above the merger finds no ring
(`ring_map.py check --mutate=phase|neighbor|real`).

## 3. What happens at D = 3.55

Three ways to represent the same stored state on the path, and the largest entry of the slope of the ray equations on
the ring (`ring_map_slope.csv`):

| D | series on a window | rational continuation | series from the center |
|---|---|---|---|
| 3.475 | 67 | 67 | 68 |
| 3.5 | 64 | 64 | 1350 |
| 3.55 | 69 | 59 | no ring closes |

A large slope near x = 0.07 − 0.02i belongs to the series from the center, used past its limit. It is not in the other
two.

The continuation does have singular points in complex x (*numerical evidence*, from the poles that two rational fits
share). At τ = 0.4 T, the one nearest the real axis sits at:

| D | 3.475 | 3.5 | 3.55 |
|---|---|---|---|
| singular point | 0.0635 − 0.0246i | 0.0660 − 0.0264i | 0.0711 − 0.0301i |

It keeps its place to 10⁻⁴ with 192 or 256 harmonics, 160 or 240 nodes and two windows (`ring_map_point.csv`). It moves
smoothly with D. The ring's path does not reach it: from D = 3.475 to 4 the path stays at least 0.024 away in x from
every such point (`ring_map_branch.csv`).

Bending the time path into complex τ by ±0.03 T, both ways, changes the trace by at most 6×10⁻⁵ at D = 3.5 and 3.55.
At ±0.05 T, 7 of 10 runs at D = 3.5 and 8 of 10 at 3.55 agree to 0.025, and the rest scatter or fail with the number of
harmonics. At ±0.08 T the runs are mostly noise (`ring_map_bend.csv`). We see no singular point crossed within ±0.03 T.

## 4. Waves on the complex ring

For waves with l lobes the ring predicts the leading rate

```math
\lambda=\frac{D-2}{2}-\frac{L\,|\mathrm{Im}\,\varphi|+|\mathrm{Im}\,w|/2}{T},\qquad L=l+\frac{D-3}{2},\quad
2\cos w=\text{trace},
```

with φ the advance angle. Against the rates solved on the full wave equation (`ring_map_rates.csv`, from the tables of
[RING_WAVES.md](RING_WAVES.md) and its companions):

| D | l where the ring's wave leads | L × (ring − solved) | miss of the turning speed, lowest to highest l |
|---|---|---|---|
| 3.475 | 2 to 128 | 0.52 to 1.07 | 0.30 to 0.026 |
| 3.5 | 2 to 128 | 0.36 to 0.51 | 0.23 to 0.010 |
| 3.55 | 2 to 16 | 0.26 to 0.34 | 0.17 to 0.025 |
| 3.6 | 2 to 16 | 0.20 to 0.23 | 0.14 to 0.027 |
| 3.65 | 2 to 8 | 0.19 to 0.20 | 0.13 to 0.014 |
| 3.7 | 2 to 4 | 0.18 to 0.20 | at most 0.085 |
| 3.8 | 2 and 3 | 0.17 and 0.19 | 0.10 and 0.08 |
| 4 | 2 | 0.18 | 0.09 |

Above these l another wave leads, and at D = 5 even l = 2 is not the ring's. The turning speed is compared folded, as
a solved wave gives it. Below the merger the stable ring has a real trace, so it predicts λ = D/2 − 1, which
RING_WAVES.md, section 6, already compares with the solved rates.

The D where the rate of one l crosses zero (`ring_map_growth.csv`):

| l | 2 | 4 | 8 | 16 | 32 | 64 | 128 | 256 |
|---|---|---|---|---|---|---|---|---|
| ring | 3.60041 | 3.55767 | 3.52771 | 3.50681 | 3.49240 | 3.48256 | 3.47589 | 3.47141 |
| ring − solved | 0.0493 | 0.0180 | 0.0066 | 0.0025 | 0.0009 | 0.0004 | 0.0001 | |

## 5. Solutions 2 and 3

The real rings come in pairs. Each pair ends where its two rings meet at trace 2 (`ring_map_whole.csv`,
`ring_map_merger.csv`). Positions of solutions 2 and 3 are in the second gauge.

| solution, pair | real rings from D | they meet at D | turns there | complex ring followed to D |
|---|---|---|---|---|
| 1 | 3.0438 | 3.46268 | 0.983 | 10 |
| 2, first | 3.05 | 3.74047 | 1.512 | 4.131 |
| 2, second | 3.05 | 3.33829 | 2.121 | 3.431 |
| 3, first | 3.05 | 3.87042 | 2.026 | 3.95 |
| 3, second | 3.05 | 3.50520 | 2.623 | 3.6 |
| 3, third | 3.05 | 3.25372 | 3.298 | 3.3 |

The merger D is a fit of the mean x and of the squared half distance, both linear in D. A second fit, from the states
below the merger alone, differs by 3×10⁻³ for the first pair of solution 2 and by at most 9×10⁻⁵ for the others.

The state of solution 2 at D = 3.43125 that these tables first used is not a solution
([RT_SHOOT_REVIEW.md](RT_SHOOT_REVIEW.md), `second_b`). It was solved again from its neighbors (Δ = 8.853566, raw folder
`I1335-waves2-surface`, `s2D343/`), and the rows at that D were computed again. The two rings turn 2.0870 and 2.3093
times there, not 2.1395 and 2.3426. No merger used that state, and all of them came back unchanged. Near the mergers
there are few stored states. The samples there are interpolated in D, quadratically through the three nearest states of
solutions 2 and 3 and by a cubic through four of solution 1. The D of a merger rests on that. For the last pair of
solution 3 the stored states alone show two real rings at D = 3.85 and a complex one at 3.9. That the two meet in
between is seen on the interpolated samples, at 3.86 to 3.87.

Just below the last merger of solution 3 the real traces are −8.6 and 18.7 at D = 3.85, then 0.22 and 3.9 at 3.87.
The lower ring is unstable lower down, passes −2 and is stable in a short range before it meets the other. So this end
is of the same kind as the others.

[RING_END.md](RING_END.md), a separate study of the real rings written at the same time, finds these ends at D = 3.4627
for solution 1 and at 3.7412 and 3.3383 for solution 2. The first and third agree with ours to 3×10⁻⁵. For the second it
walked new states closer to the end than any we had, and its value is 7×10⁻⁴ above ours. Trust its value there. It
leaves the end of solution 3 open, for lack of states between D = 3.85 and 3.9.

The complex rings above these mergers are in `ring_map_above.csv` and `ring_map_above_lower.csv` (second gauge, two
cuts of the series). The cuts agree in the trace to 2×10⁻⁴, except 0.14 at D = 4.131 and 0.003 on the third pair of
solution 3. Each has one harmonic count and 160 nodes.

**Solution 4.** Its last pair ends at D = 3.92746 ([RING_END_SIXTH.md](RING_END_SIXTH.md), section 7). Stored states
that are interpolated in D give 3.9272 (`ring_map_fourth.py`, `ring_map_fourth_ends.csv`), and two states solved at D =
3.92 and 3.94 give 3.92746 to 3.92749. The estimate from the averaged background in
[RING_RESONANCES.md](RING_RESONANCES.md) was 3.9275. Above the end the ring goes on at complex x, 0.1708 − 0.0258i at D
= 4 and 0.1728 − 0.0424i at D = 4.1.

| solution | its last pair ends at D | step | turns there |
|---|---|---|---|
| 1 | 3.46268 | | 0.983 |
| 2 | 3.74047 | 0.2778 | 1.512 |
| 3 | 3.87042 | 0.1300 | 2.026 |
| 4 | 3.92746 | 0.0570 | 2.603 |

Each solution adds 0.51 to 0.58 of a turn. Six rules of one or two constants were tried on the ends
(`ring_map_fourth_rules.csv`). None gives the fourth from the first three within 0.009 in D, and their limits for high
solutions lie between 3.92 and 4.41. So whether the ends stay below D = 4 is open.

## 6. How many pairs

| D | rays of solution 2 | rays of solution 3 |
|---|---|---|
| 3.05 | 4 | 6 |
| 3.2 | 4 | 6 |
| 3.3375 | 4 | 4 |
| 3.4 to 3.5 | 2 | 4 |
| 3.55 and 3.6 | 2 | 2 |

So at D = 3.05 solution k has k pairs (`ring_map_pairs.csv`). Below 3.05 a list is a lower bound, since the search
misses very unstable rays.

That count fails closer to D = 3. There solutions 2 and 3 each have one more pair near the center
(`ring_map_small.csv`, `ring_map_small_ends.csv`):

| solution | pair found at D | it ends at D | turns there |
|---|---|---|---|
| 2 | 3.005 to 3.0475 | 3.0482; lower end not found | 2.98 |
| 3 | 3.006 to 3.0185 | 3.0060 and 3.0188 | 4.75 and 4.45 |

For solution 1 a search down to x = 0.005 at D = 3.0475 finds only its two rings.

**Why earlier scans saw one ray of a pair.** `light_rays.py rings` drops a start whose full Newton step does not
improve. The basin of a ray shrinks about like one over its trace, and every missing partner at D = 3.35 to 3.5 has a
trace above 100 in size. The same coarse net with a shortened step finds all four rays of solution 3 at D = 3.35, 3.4,
3.45 and 3.5.

## 7. What this changes elsewhere

These are not edited here.

- [LIGHT_RAYS.md](LIGHT_RAYS.md), section 3a: the rings do go on to D = 3.1 and below (section 1 here).
- [LIGHT_RAYS_HIGHER.md](LIGHT_RAYS_HIGHER.md): solution 3 at D = 3.55 has two rays, not a hole.
- [RING_END.md](RING_END.md), section 5: on interpolated samples the last pair of solution 3 ends at D = 3.87042, in a
  merger like the others.
- [RING_WAVES.md](RING_WAVES.md), "D = 3.5 has no ring": no real ring. There is a complex one, and it gives the rates
  of the waves that grow there.

## 8. Checks and what is not done

| command | a plain run | mutation, exit 1 |
|---|---|---|
| `ring_map.py check` | ring, second gauge, determinant, solved wave at l = 128 | `phase`, `neighbor`, `real` |
| `ring_map.py merger` | mean trace 2 within 0.05 at every merger | `pair` |
| `ring_map.py map` | each pair has a trace below 2 and one above | `order` |
| `ring_map.py lower` | the lower pairs, inside their window | `window` |
| `ring_map.py small` | the extra pair and its ends | `drop` |
| `plot_ring_map.py --check` | one dot per table point in the figure | `drop` |

From the repository root, after `git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw`
(the stored states):

```bash
python3 solver/newmath/ring_map.py check --raw=../choptuik-large-d-raw --out=/tmp/ringmap --waves=solver/newmath/wave_lobes_rates.csv
python3 solver/newmath/ring_map.py merger --csv=/tmp/ringmap/merger.csv
python3 solver/newmath/ring_map.py map --csv=/tmp/ringmap/whole.csv --branches=/tmp/ringmap/branches.csv
python3 solver/newmath/ring_map.py small --csv=/tmp/ringmap/small.csv
python3 solver/newmath/plot_ring_map.py --check
```

The other commands are in the docstring of `ring_map.py`. They refuse to overwrite a table that exists. `complex`,
`above` and `lower` read states of the second gauge: give them `--rt=` the folder `I1335-hidring-macm3/states/rt` of
choptuik-large-d-raw2. `low` also reads one sample state at D = 3.1: give it `--extra=` the folder `states/in`
beside it.

**Not done.** Real rings nearer D = 3 than 3.04375. The lower end of the extra pair of solution 2. Complex rings past
the last D in the table of section 5. Why the real rings end where they do ([RING_END.md](RING_END.md) looks at that). A
proof of any of this.

## 9. Solution 5 below D = 4 (#1326, #1335)

*Numerical evidence*; every rule is a fit, not a proof.

**Verdict.** The last pair of solution 5 ends at D = 3.94036 ± 0.00006, with 3.249 turns of light in half a period. That
is below D = 4 and 0.013 above the end of solution 4, so the ends of solutions 1 to 5 are still below 4. Solution 5 has
a second pair that ends between D = 3.74 and 3.745. Its period rises as D falls, from 18.69 at D = 4 to 22.33 at D =
3.5 (the value at 3.5 is not accepted, see the period paragraph), with no peak in that range.

**The reader.** `flow_rings.py` gets the metric of a flow solution (`flow_period metric`) and follows light rays in its
Bondi gauge, with the half-echo map of the solution's own clock. A ring is a fixed point of that map, and its turns and
the trace of its return map do not depend on the gauge; its X does. Against the rings of the stored states of solution 4
at D = 3.8 and 3.9 the reader gives turns to 3×10⁻⁸ and traces to 2×10⁻⁶ of their size (`flow_rings.py validate`). The
net of starts finds one ray of a pair, not both, when the trace is above about 300, as in section 6;
`flow_rings.py ring --guess=X,P` finds the other from a guess close enough.

**Solution 5's last pair.** The two rays move together as D rises and merge; no closed ray is found at D = 3.9405 or
above (`flow_rings.csv`, first grid).

| D | X of the rays | turns | trace |
|---|---|---|---|
| 3.9 | 0.032964, 0.034086 | 3.37302, 3.37626 | −151.7, 206.8 |
| 3.93 | 0.035359, 0.036020 | 3.28028, 3.28068 | −69.17, 84.46 |
| 3.9375 | 0.036076, 0.036434 | 3.25770, 3.25776 | −34.99, 41.95 |
| 3.94 | 0.036385, 0.036503 | 3.25021, 3.25022 | −10.22, 14.53 |

Near the merger the squared distance of the two rays is linear in D. A line and a parabola through the last three pairs
reach zero at D = 3.94036 ± 0.00006 (`flow_ends.py fit`, `flow_ends.csv`; the ± is half the difference of the two, a
spread over the degree of the fit, not an error bar). The pair is there at D = 3.94 and gone at 3.9405. The grid is the
first one. The end lies below the forecast 3.952 ± 0.005 made before the run, and the turns above the forecast 3.10 to
3.18.

| solution | its last pair ends at D | step | turns there | step |
|---|---|---|---|---|
| 1 | 3.46268 | | 0.983 | |
| 2 | 3.74047 | 0.2778 | 1.512 | 0.529 |
| 3 | 3.87042 | 0.1300 | 2.026 | 0.514 |
| 4 | 3.92746 | 0.0570 | 2.603 | 0.577 |
| 5 | 3.94036 | 0.0129 | 3.249 | 0.646 |

![The D where the last pair of solutions 1 to 5 ends, and the turns there](../solver/newmath/flow_ends.svg)

The end of solution 2 is that of section 5, 3.74047. [RING_END.md](RING_END.md) and `core_rings_ends.csv` have 3.7412, a
different fit of the same rings. The section 5 line "each solution adds 0.51 to 0.58 of a turn" holds to solution 4 and
not to 5, which adds 0.646. The step in D falls by a factor of 2.1, 2.3 and 4.3.

The six rules of section 5, fitted to the ends of solutions 1 to 4, predict the end of solution 5
(`flow_ends_rules.csv`):

| rule | predicted end | miss | limit when fitted to all five |
|---|---|---|---|
| k/n linear in k | 3.9718 | +0.0315 | 4.1219 |
| D_inf − c/k | 3.9473 | +0.0070 | 4.0669 |
| D_inf − c/√k | 3.9844 | +0.0440 | 4.3672 |
| D_inf − c/k² | 3.8968 | −0.0436 | 3.9290 |
| steps s/k | 4.0163 | +0.0759 | no limit |
| steps s/k² | 3.8820 | −0.0584 | 3.9467 |

None is within 0.007 and the limits still run from 3.93 to 4.37, so the rules do not settle whether the ends stay below
D = 4. Only the end of solution 5 is below 4 so far.

**A second pair.** Solution 5 has another pair at X near 0.005, found at D = 3.74 to 3.69, with one ray of it at 3.66
and 3.63 (`flow_rings.csv`). Its rays merge near D = 3.743: no closed ray of that kind is found at D = 3.745, 3.75 or
above, and the line and the parabola through D = 3.72, 3.73, 3.74 reach zero at 3.7451 ± 0.0015, turns 3.56. The mean of
its two traces is 2.49 at D = 3.74 and 3.97 at 3.73, which reaches 2 at D = 3.743. At D = 3.7 the second grid gives the
same rays to 10⁻⁸ in X, so the pair is not an artifact of the grid. By section 6, solution 5 has five pairs at D = 3.05;
these are the last two.

**Period.** The periods are in `flow_period.csv` and `flow_period_solves.csv`.

Accepted by the rule of the note (two grids, starts moved 0.01 in the period to both sides, cfl 2.5):

| D | period | ± (spread over the solves) |
|---|---|---|
| 3.95 | 19.0014426213556 | 5.3×10⁻¹⁰ |
| 3.9 | 19.3247305664971 | 3.7×10⁻¹⁰ |
| 3.7 | 20.7282925357268 | 4.1×10⁻¹¹ |

D = 3.5 is not accepted. Its five solves give 22.3346762 (walk), 22.3346835 (both moved starts, equal to 10⁻¹⁵),
22.3346771 (second grid, and the same at cfl 2.5), a spread of 7.3×10⁻⁶, and the pole strength of the center check is
1.0307, 3.07 % from the expected value where the bar is 3 %, so `flow_period.py check` fails on it and the row is not in
`flow_period.csv`. The period of the walk and of the solves there are in `flow_period_solves.csv`, and the period at
D = 3.5 is 22.3347 to about 10⁻⁵.

The walk steps of 0.03 or less from D = 3.99 to 3.5, one grid each, give a period that rises by 3.58 in that range and
is monotone in D (`flow_period_solves.csv`, `G1_walk` rows); at D = 3.5 it rises by 8.5 for each unit D falls. The
stored periods of solution 4 (`hp/data/solutions_all_D.csv`) rise as D falls to 3.15, where the table ends, at 20.27. So
neither solution 4 nor solution 5 has turned over by D = 3.15 and D = 3.5; the peaks of solutions 1 to 3 are at D =
3.7557, 3.1924 and 3.0675. Solution 5's period at D = 3.5, 22.33, is within the forecast 22.1 ± 0.3.

**Not done.**
- The omega = 0 bracket of the end, as for solution 4: it needs states of `solver/rt`, and the flow has none.
- The partner ray of the rings at X above 0.01 at D = 3.84, 3.81, 3.66, 3.63 and 3.6, and the whole inner pair below
  D = 3.63: the net finds one ray and a guess from the neighbor D did not find the other.
- Rings below D = 3.567, and the other three pairs of solution 5.
- The end of the second pair to better than 0.005, and the grids of the ring tables other than the first.
- Acceptance by the rule of `flow_period.py` at D between the accepted ones: their periods are walk solutions on one
  grid.

| command | a plain run | mutation, exit 1 |
|---|---|---|
| `flow_rings.py selftest` | rays on Minkowski space against straight lines | `clock`, `angle` |
| `flow_rings.py validate met/s4_3.9_G1.npz` | rings of solution 4 against the stored ones | `angle` |
| `flow_ends.py fit` | ends of solutions 1 to 5 against `core_rings_ends.csv`, the bracket of each end, rules | `pair`, `power` |
| `flow_ends.py plot --check` | one marker per solution in the figure | `drop` |

The ring tables come from `flow_rings.py table` on the solutions of the raw folder `I1326-five_low-dh370` of
choptuik-large-d-raw2 (`met/`), and `flow_rings.csv` from `flow_rings.py ring` over them, as its docstring says.
