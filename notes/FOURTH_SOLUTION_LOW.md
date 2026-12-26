# The fourth echoing solution below D 46 (#1326, #1328)

**Verdict.** The fourth echoing solution goes on below D 45, where it had never been solved. In Gundlach's form,
Δ(40) = 1.9678606038 on 48 points. Below D 30 the grid rows are off (section 8), and a solver with every harmonic free
gives Δ(30) = 2.2019596321 and Δ(20) = 2.702078779. *Numerical evidence*, no bound.

`hp/data/fourth_solution_low.csv` has every point, written by `hp/fourth_solution_low.py` from the raw-data folder
`I1326-fourth-macm3`. Its column `grade` marks a row on 48 points or more as a value and a row on 32 as a start, and
from D 30 down as "tied tail" (section 8). Its column `tail` is the largest of the solved fields' harmonics from 3M/4 up
over the largest.

## 1. The solves

The solver is `hp/ladder_reduce.py`: a few weak directions are held and solved outside a Newton solve of the rest. p1's
harmonics up to 13 are free, and those from 15 to 23 follow from fixed quotients of neighboring ratios. The center
series has 330 terms, the horizon series 500, and the first node is at x = 0.15 or 0.2.

`hp/fourth_low_walk.py` walks down in D. Each guess is the degree-4 polynomial in 1/(D − 2) through the five nearest
points, all solved the same way. It stops when a solve misses the guess by more than 3×10⁻⁹.

## 2. The grid and the cut

The walk runs on 32 points in τ. At selected D the point is solved again on 48:

| D | Δ on 48 points | 48 minus 32 points | p1's harmonic 23 over the first |
|---|---|---|---|
| 46 | 1.878499468789 | +3.0×10⁻⁸ | |
| 42.75 | 1.923650635125 | +3.6×10⁻⁸ | 7.2×10⁻⁶ |
| 40 | 1.967860603801 | −1.3×10⁻⁸ | |
| 35 | 2.067100952579 | −2.8×10⁻⁷ | 2.2×10⁻⁵ |
| 32 | 2.142579711768 | −5.4×10⁻⁸ | 3.6×10⁻⁵ |
| 30 | 2.201959631564 | +8.1×10⁻⁷ | 5.2×10⁻⁵ |

The 32-point values are good to these differences only. They serve as starting states.

Holding p1 to harmonic 33 instead of 23 moves Δ on 48 points by −7.8×10⁻¹¹ at D 42.75, +1.9×10⁻¹⁰ at D 35 and +1.3×10⁻⁹
at D 30.

The last node, where the steps from the center meet the horizon series, sets the grid error. At D 30:

| points | last node x | Δ | minus the 64-point value |
|---|---|---|---|
| 48 | 0.7 | 2.201959632881 | −9.3×10⁻⁹ |
| 48 | 0.8 | 2.201959642202 | −3.1×10⁻¹² |
| 64 | 0.8 | 2.201959642205 | |

Every other row on 48 points so far has its last node at 0.7. Its error in the table is D 30's 9.3×10⁻⁹, which `table`
takes to the D above because `tail` grows down D.

On 64 points with the last node at 0.7 the residual stays at 10⁻¹⁷. The horizon series is not converged at 500 terms
there: its rows move by 4×10⁻¹⁶ from 500 to 650 terms. `hp/horizon_ks_check.py STATE.npz --points=64` exits 1 on such a
state, and `hp/fourth_low_walk.py --kscheck` runs it before each point. On 48 points they move at neither node.

Three smaller changes: 400 center and 700 horizon terms give the same Δ to 1.4×10⁻²⁵; its own quotients, not those of
the point above, move D 39 by −8×10⁻¹¹; a second solve on its own quotients moves D 42.75 by 2×10⁻¹³ (48 points).

## 3. The RT form

The 48-point states map to the Reiterer–Trubowitz form (`solver/rt/rt_shoot_map.py`), matching to 2×10⁻⁹. `rtshoot`'s
Newton leaves out the directions of singular values below 10⁻², which keep the seed's values: 93 to 96 of them at D 30
to 35. From mapped seeds its Δ is the Gundlach value of the seed to 9×10⁻¹² at D 30, 32 and 35, with a constraint of
5×10⁻¹¹ to 1.6×10⁻⁹. So there it checks the equations and is no second value of Δ. The D 32 solve stopped at a
residual of 9×10⁻¹⁰ and is not in the table.

A walk that predicts each seed from RT's own states at D 35, 32 and 30 does not give one either:

| step from D 30 to | residual at the start | outcome |
|---|---|---|
| 28 | 0.26 | no convergence |
| 29 | 0.78 | no convergence |
| 29.75 | 0.041 | converges at Δ = 2.2099799, 1.1×10⁻⁵ below the polynomial of the Gundlach points |

At 29.75 the top quarter of harmonics is 1.2×10⁻⁶, against 5×10⁻⁹ at D 30.

## 4. What fails

- Full solves with `form_s.py jump`, with 13, 23 or all harmonics free, do not return D 46 from a nearby guess.
- `form_s.py jump --kfreeze 13` sets p1's harmonics above 13 to zero, which moves Δ(46) by +3×10⁻⁷.
- A guess from one state does not reach the solution: at D 45.75 the held approach ends at 1.88840, against 1.88174.
- The stored states at D 45 to 47 sit 5×10⁻¹⁰ to 9×10⁻¹⁰ above the same solver on its own quotients. Mixed with the
  walk's own points they made the miss at D 42.75 −1.9×10⁻⁸: degree 3 gave −1.1×10⁻⁸ of it and the mix −8.6×10⁻⁹.

## 5. `hp/sixth_grid.py` fails at D 28

It takes one Jacobian and holds its factors. Three runs on 48 points, from one guess through D 30, 32, 35 and 40
(`runs/top47s`, `runs/top23`, `runs/ctl47` in the raw folder):

| p1 held to | outer steps | weak residual s | last Δ | minus the 64-point Δ | end |
|---|---|---|---|---|---|
| 47 | 200 | 1.3×10⁻²⁰ | 2.270647669921 | +5.7×10⁻⁵ | not solved, 1397 s |
| 23 | 46 | 1.3×10⁻²⁰ | 2.270647678476 | +5.7×10⁻⁵ | stopped by hand |
| 47, `--mutate=ties` | 127 | 1.2×10⁻²⁰ | 2.270647916515 | +5.7×10⁻⁵ | stopped by hand |

s stays put while the held coordinates t move by up to 9×10⁻⁸, so the frozen factors' ds/dt is not the true one. The
likely cause, not tested: the weakest gains reach 2×10²⁵ here, more than double-double factors resolve, and
`ladder_reduce.py` refines ds/dt against quad-double products for that. The control's Δ is 2.5×10⁻⁷ off the first
run's, but neither converged, so it shows nothing. The walk below D 28 uses `hp/fourth_low_walk.py`.

## 6. The center series below D 28

The series from the center converges only below a radius that falls with D (`hp/form_s.py regrid`). The first node of
these states was at x = 0.15, and `hp/horizon_ks_check.py` looked only at the horizon series. With `--kc2` it now also
compares the center rows at 330 and 420 terms, and `hp/fourth_low_walk.py --kscheck` does that before each point:

| state | points | center rows move |
|---|---|---|
| D 30 | 64 | 1.7×10⁻³⁵ |
| D 28 | 64 | 9.2×10⁻¹⁸ |
| D 26 | 48 | 1.2×10⁻²⁸ |
| D 24 | 48 | 1.2×10⁻¹⁸ |
| D 22 | 48 | 4.2×10⁻⁷ |

The D 22 and D 24 solves with the node at 0.15, and D 28 on 64 points, have unconverged center series and are not in
the table. What this does to Δ is not measured: at D 24 the node at 0.1 gives 2.446049367607 against 2.446049438792,
but the two solves also took their quotients from different states, and the quotients alone move Δ by that much
(section 8). `--mutate=kc` puts the walk's first node at 0.25, where the rows move by 8×10⁷⁶, and the walk exits 4.
`hp/fourth_low_node.py` moves the first node of a state to 0.1, with the values of the series there.

## 7. Below D 28

The walk runs on 48 points with the last node at 0.8, p1 held to harmonic 47, step 2 in D, and a cubic guess in
1/(D − 2). No tight miss limit is used here: each point is solved to its own floor.

| D | first node | Δ | tail | p1's harmonic 13 over the first |
|---|---|---|---|---|
| 26 | 0.15 | 2.350857552645 | 7.7×10⁻⁷ | 4.0×10⁻³ |
| 24 | 0.1 | 2.446049367607 | 1.7×10⁻⁶ | 5.0×10⁻³ |
| 22 | 0.1 | 2.560835516622 | 3.8×10⁻⁶ | 6.4×10⁻³ |
| 20 | 0.1 | 2.702075788549 | 9.6×10⁻⁶ | 8.2×10⁻³ |

## 8. The held harmonics below D 30

The grid solves hold p1's harmonics above 13 by a law: fixed quotients of neighboring ratios, taken from another solve,
continued to harmonic 47 or 63. `solver/inner_conv/series_low.py` (branch wip/i1326-s4-low) has every harmonic free. Its
values are in `hp/data/points_series_s4low.csv`, each moved by less than 2×10⁻⁸ from 33 to 41 harmonics. The grid rows
miss them:

| D | points | grid Δ | series Δ | grid minus series |
|---|---|---|---|---|
| 30 | 48 | 2.201959642202 | 2.201959632089 | +1.0×10⁻⁸ |
| 30 | 64 | 2.201959642205 | 2.201959632089 | +1.0×10⁻⁸ |
| 26 | 48 | 2.350857552645 | 2.350857513354 | +3.9×10⁻⁸ |
| 24 | 48 | 2.446049283488 | 2.446049431903 | −1.5×10⁻⁷ |
| 24 | 64 | 2.446049283484 | 2.446049431903 | −1.5×10⁻⁷ |
| 22 | 48 | 2.560835516622 | 2.560836118329 | −6.0×10⁻⁷ |
| 20 | 48 | 2.702075788549 | 2.702078779315 | −3.0×10⁻⁶ |

At D 24 the grid is not the cause. 48 points held to 47 and 64 points held to 63, on the quotients of one solve, give
2.446049283487 and 2.446049283484. The quotients are. From the first D 24 solve (first node 0.15) they give
2.446049367607, 6.4×10⁻⁸ low. Solving again on that solve's own quotients gives 2.446049283487, 1.5×10⁻⁷ low. So the law
itself is off, not only the solve its quotients come from.

Each row above has the grade "tied tail", and its error is this miss. Above D 30 no series value was compared, and the
error column there, a change under refinement, does not see the law. At D 30 the miss is 1.0×10⁻⁸.
