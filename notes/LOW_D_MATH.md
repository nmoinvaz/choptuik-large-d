# A cheaper method for solutions 4 to 11 at low D (#1326)

*Numerical evidence* throughout. Tools: [`log_colloc.py`](../solver/inner_conv/log_colloc.py), one dense matrix, and
[`log_chain.py`](../solver/inner_conv/log_chain.py), the radius in pieces. Solved rows: [`points_log_s4.csv`](../hp/data/points_log_s4.csv). Every solve
quoted: [`log_colloc_solves.csv`](../hp/data/log_colloc_solves.csv) and [`log_chain_solves.csv`](../hp/data/log_chain_solves.csv).
Laws and forecast: `python3 solver/inner_conv/log_colloc_forecast.py laws --leave` and `... pieces`.

## Verdict

**1. Collocation in ln(1 + U/u0) replaces the power series in u at low D.** The power series pays for the distance from the center to the light cone: its
number of powers J grows like that distance, which explodes toward D 3. In a logarithmic radius the distance costs only its logarithm.

| solution 4, D | series, s | this method, s | change | period here | minus the series |
|---|---|---|---|---|---|
| 8 | 5734 | 57 | -99.0% | 5.843296296477 | -1.7e-10 |
| 7.5 | 8329 | 92 | -98.9% | 6.321292761727 | +3.3e-07 (series at M 49 only) |

The times are of the last solve, 6 threads on a Mac mini. A finished point takes three to five solves.

**2. The radius in pieces removes the memory wall.** One dense matrix needs memory like N^2 and ends near D 5.5 for solution 4 at 31 GB. In pieces,
eliminated from the center to the light cone, it goes like N. At D 7, M 73 to 81: 2.2 GB in place of 8.1. Forecast for solution 4: 24 GB at D 4, about
190 GB at D 3.1, or 160 GB on disk and 19 GB of memory.

## For the runners: a walk in pieces

    python3 solver/inner_conv/log_chain.py walk st/p4 5.5,5.1,4.75,4.45,4.2,4 STATE.npz,STATE.npz,... --fine --show

- **States:** the best state of each of the nearest four to six solved D, from this program or from `log_colloc.py`. **Steps** of at most 0.2 in
  ln(D - 3). A failed start goes back halfway by itself.
- **Sizes are set by the program:** M = 9.5 periods (`--harm`), pieces of 24 to 28 points inside, one piece from U = 0.7 to 1.2 at the light cone.
  Solutions 5 and 6: add `--fill=1.4` (a guess; the layout step judges it).
- **`--fine` always.** It forms the residual in quad-double. Without it solution 5 stalls at D 10 and solution 6 does not converge at all.
- **Checks, all four:** (1) `M_step` and `N_step` of the POINT line below 1e-6. The second is a second layout: more points and other cuts. (2) `leave` in
  `st/p4.jsonl` holds only positive numbers. (3) "the last of n sweeps changed the step by" below 1e-2; the program stops above 0.1. (4) The start was off by at least
  1e-5 and came back.
- **1/condition of each piece** is printed. A piece below 1e-12 gets a random shift, and the small system that takes the shifts out has its condition
  printed with its bound. Both bounds stop the solve by themselves.
- **Too little memory:** `--dir=FOLDER` keeps the factors and columns in files. Tested at M 9 only.

| solution 4, D | M | points | GB, all in memory | hours a point, 6 threads of the Mac mini |
|---|---|---|---|---|
| 5.5 | 92 | 272 | 4.5 | 0.2 |
| 5 | 106 | 354 | 7.4 | 0.4 |
| 4.5 | 122 | 479 | 13 | 0.8 |
| 4 | 142 | 698 | 24 | 1.9 |

These are estimates. At D 7 the memory law gives 1.66 GB and 2.19 GB was measured, so allow 1.5 times. The hours come from one solve at D 7.

## Method

The equations are those of `conv_v.py`. Four things differ.

1. **Radius.** U is the squared radius, scaled so that the light cone is at U = 1 at every angle. The unknowns sit at the Chebyshev points of
   s = ln(1 + U/u0), 0 <= U <= uend, with uend a little past the cone. No condition is set at uend: all characteristics leave there.
2. **The map past the cone** (shape `n1`, the default) makes the slower characteristics leave the cone at the same rate at every angle. With the
   plain map (`1`) that rate is negative at some angles at the outer end. At D 7.5 the period then stopped improving near 6e-7.
3. **Double-double with float64 factors.** At D 12, M 41 the matrix has 46, 48 and 50 singular values below 1e-6 with 48, 56 and 72 points. A random
   shift of rank 2K + 30, K = (M + 1)/2, is factored in float64 and removed by a small double-double system.
4. **Starts** are extrapolated from solved states in ln(D - 3). On solution 3 that is 7 to 10 times closer than in 1/(D - 2).

## Solved points

A row needs a real step in M and one in the radial points, each below 1e-6, and a return from a start at least 1e-5 off in the period.

| D | period | M | points | M step | step in points | start off by | s, last solve | peak, GB |
|---|---|---|---|---|---|---|---|---|
| 12 | 3.881116805972 | 57 | 84 | -3.8e-12 | +3.4e-10 | -1.7e-06 (*) | 17 | 1.9 |
| 10 | 4.588931518346 | 57 | 96 | -6.8e-10 | +2.3e-12 | -1.2e-05 | 19 | 2.5 |
| 8.5 | 5.447632836344 | 65 | 116 | -4.5e-09 | +5.7e-09 | +2.2e-05 | 47 | 3.4 |
| 8 | 5.843296296477 | 65 | 124 | -2.4e-09 | +9.7e-09 | +3.8e-04 | 57 | 4.2 |
| 7.5 | 6.321292761727 | 73 | 148 | -1.5e-08 | +2.4e-09 | +9.3e-04 | 92 | 5.5 |
| 7 | 6.908310122775 | 81 | 164 | +4.1e-09 | -1.6e-07 | +7.3e-04 | 174 | 8.1 |

(*) An earlier start at D 12, off by 9.8e-5, came back too.

The stored D 12 row, 3.881116833604, is 2.8e-8 too high. It should be 3.881116805972. A series solve at M 57, J 800 gives 3.881116805639.

Solution 3 agrees with its independent table (RT solver) to 4e-11 at D 12, 1.2e-9 at D 7.6, 1.7e-9 at D 6.7 and 9e-10 at D 6.

## Recipe for a new solution

1. **Seed.** One converged state of `ladder_newton_n` at the solution's lowest solved D, any J. First solve at that same D.
2. **First solve**, at the seed's own M, never lower: `log_colloc.py solve SEED.txt D M:N:1.3:auto --show --out=st/sX` with N = 96 to 112. `auto` sets
   u0 to 0.054 of the light cone's mean radius; 0.054 to 0.08 is good.
3. **Outer end:** uend 1.3. From states of this program made with another map take 1.2 first (see "The failed starts").
4. **Exit rate:** the field `leave` of the record in `st/sX.jsonl` must hold only positive numbers. A negative one means that data enter at uend.
5. **Compare** with the stored period, then raise N by 12 to 16. The setup is accepted when both differences are below 1e-6.
6. **Walk:** `log_colloc.py walk st/sX D1,D2,... STATE.npz,... M N --uend=1.3 --aim=1e-7`. It takes both steps, goes back halfway in ln(D - 3) when a
   start fails, and appends to `st/sX_points.jsonl`. `log_colloc.py rows OUT.csv X:machine:st/sX_points.jsonl` makes the table.
7. **Sizes:** M = 8.5 periods. N = 2.9 (solution 3), 3.8 (4) or 5.3 (5) times the period times ln(1 + uend/u0). Raise N with M: at fixed N a higher M
   raises the radial error.
8. **Controls that must fail:** `check SEED --mutate=jac` (exit 1), `solve ... --mutate=kinetic` (does not converge), `solve ... --rank=5` (stops with a
   message).

| solution | state of the recipe |
|---|---|
| 4 | works, D 12 to 7 |
| 5 | works at D 10 in pieces with `--fine`: 5.2630231347 at M 65, M step +1.2e-7, step in layout 4e-12, -1.3e-9 from the series |
| 6 | converges at D 11 in pieces with `--fine`: 5.3168001390 at M 73, +6.1e-8 from the series. No M step or second layout yet |
| 7, 8, 9 | not tried |

**Why it gets harder with the number.** Past the cone the equations have irregular solutions |U - 1|^p, with the real part of p equal to
(D/2 - 2 + g)/(1 - g) and g the mean over the cone of gamma u E (formula from the run on solution 6, which gives back the three values here). The
radial error is about the tail of the Chebyshev series times N^p.

| solution | p at D |
|---|---|
| 3 | 5.9 at 6, 5.3 at 5.4 |
| 4 | 12.3 at 12, 9.1 at 7.5, 8.7 at 7 |
| 5 | 13.0 at 10 |
| 6 | 21.5 at 20, 16.4 at 12, 15.8 at 11 (from the run on solution 6) |

**Rounding at the cone.** An error e in the residual gives a step of about C e / h^p, with h the spacing of the points at the cone. Measured with noise of
1e-32 on every residual, the size of double-double's own rounding:

| solution, D | p | h | step |
|---|---|---|---|
| 5, 10 | 13.0 | 0.022 | 1e-7 |
| 5, 10 | 13.0 | 0.029 | 4e-9 |
| 5, 10 | 13.0 | 0.042 | 7e-11 |
| 5, 10 | 13.0 | 0.054 | 1e-12 |
| 4, 7.5 | 9.1 | 0.029 | 6e-14 |

**The cure: the residual in quad-double, the factors unchanged** (`--fine`). Newton's steps for solution 5 at D 10, M 57:

| layout | h | steps with `--fine` | without |
|---|---|---|---|
| 3x28+52, uend 1.3 | 0.029 | 9.4e-7, 2.3e-9, 3.4e-14 | stall at 3e-9 |
| 3x28+60, uend 1.3 | 0.026 | 9.4e-7, 2.3e-9, 3.3e-14 | stall at 1e-8 |
| 3x28+44, cut 0.7, uend 1.2 | 0.018 | 9.4e-7, 2.1e-9, 5.2e-13 | not run |

It works while the factors can resolve the smallest singular value, 1.7e-28 of the matrix for solution 6 at D 12 (from the run on solution 6). For the same
reason a solve is swept until a sweep changes the step by less than 1e-4: a residual of 1e-12 of the right side is not enough along that direction.

**Without extra digits** the direction could be removed: write the fields as their first m Taylor terms at the cone plus (U - 1)^m times new unknowns, which
lowers p by m. That costs m more angular systems of 2M unknowns and new code. The quad-double residual costs no memory, so it is the cheaper one as long
as the smallest singular value stays above about 1e-30.

## The radius in pieces

Pieces inside, of equal length in s, and one that holds the light cone, from U = `cut` to uend.

**What crosses a cut.** Outward: Y and Z at the shared point (2M numbers), and F (E's own first-order equation) and ln c, both integrated from the
center (2M lines of the angle each). Inward: only the characteristic that travels inward, 2M equations. The light cone ln h and w are M + 3 columns seen
by every piece. So one elimination runs from the center to the cone, with one dense block of 2M k unknowns for each piece.

**The rule at a cut.** Two equations hold at the shared point. The one for the characteristic that comes from the cone uses the derivatives of the
outer piece alone, the other those of the inner piece alone. A first version mixed both and failed: a residual at the cone changes the period 1e15 to
1e19 times itself, one inside at most 1e9 times, so the inner piece's error must not reach the cone's equations.

**Nearly singular pieces.** A piece whose 1/condition is below 1e-12 gets a random shift of rank 8, doubled until it passes. The bound is chosen: float64
then leaves at most 1e-4 in each pass of the refinement. The piece at the cone always gets M + 31. All shifts come out in one small double-double
system, refused when its condition times the refinement's error passes 1e-6. The step is judged by the residual of the full system without shifts.

| check, `log_chain.py` | result |
|---|---|
| `check`: the tangent against central differences, M 9 | 1.9e-13; `--mutate=lnc` (ln c dropped at the cuts) 1.6, fails |
| `compare`: the step against one dense matrix of the same equations, D 7.5, M 57, 3x24+44 | 2.4e-12 |
| `compare --plant=1+2`: two neighboring pieces made singular, M 9 | 1.0e-23; without shifts (`--mutate=noshift`) it stops, as it must |
| `compare --mutate=lnc`, M 9 | 1.0, fails, as it must |

**Layouts at D 7.5, M 57** against one piece of 160 points, 6.3212924413130. 3x24+44 means three pieces of 24 and one of 44 at the cone.

| pieces | cut, uend | points | off by |
|---|---|---|---|
| 3x24+44 | 0.4, 1.3 | 116 | +6.3e-07 |
| 3x32+44 | 0.4, 1.3 | 140 | +6.2e-07 |
| 3x24+52 | 0.4, 1.3 | 124 | +2.1e-09 |
| 3x28+52 | 0.4, 1.3 | 136 | -2.8e-10 |
| 4x28+40 | 0.6, 1.3 | 152 | +2.6e-10 |
| 4x28+32 | 0.7, 1.2 | 144 | -4.5e-10 |

- **Pieces of 16 points are too short.** At M 41, 6x16+48 is 1.5e-6 off and 3x16+56 2.1e-4. An earlier table here for 8 and 16 points is withdrawn.
- **The piece at the cone** needs about 17 + 4.8 points for each period and unit of ln U. It may shrink toward the cone, so its size grows slowly.
- **Solution 3** agrees with its table: +6e-11 from one piece at D 6 (M 57, 4x24+52), +3.6e-9 from the RT solver at D 5.4 (M 73, 4x28+64). At D 5.4
  M 57 is 1.4e-5 off with the two finest layouts: too few harmonics there, 7.4 periods.
- **Solution 4 at D 7** by the walk: 6.908310119031 at M 73, M step +1.3e-7, step in layout -5.1e-10, 154 s for all four solves, 2.2 GB. The row
  above, at M 81, is 3.7e-9 higher.

## Forecast to D 3

1. **Distance.** L = ln(radius of the light cone / 0.054) = 12.39/sqrt(D - 3) - 1.95 for solution 3 (D 12 to 5.4, largest miss 0.02) and
   14.35/sqrt(D - 3) - 2.24 for solution 4 (D 12 to 7, largest miss below 0.01). Fitted without the lowest two D, the misses there are at most 0.01.
2. **Harmonics.** The fall of the amplitudes per harmonic, times the period, stays at 1.6 to 1.8 for both solutions from D 12 to 5.4. So M is
   proportional to the period.
3. **Points** in one piece for 1e-6 are 2.8 to 3.5 (solution 3), 3.8 (solution 4) or 5.3 (solution 5) times the period times ln(1 + uend/u0).

Solution 4's period below D 7 is taken as twice solution 3's minus solution 2's, within 2.3e-3 (relative) from D 12 to 7.5. The same spacing is assumed
for solutions 5 and 6, and 6.5 for the points of solution 6. So those rows are weaker. GB for the walk above:

| solution | D | M | points | one piece | factors | all in memory | on disk, then in memory | hours a point |
|---|---|---|---|---|---|---|---|---|
| 4 | 4 | 142 | 698 | 359 | 14 | 24 | 17, 6 | 1.9 |
| 4 | 3.55 | 167 | 1135 | 1335 | 32 | 51 | 37, 10 | 5.1 |
| 4 | 3.1 | 198 | 3331 | 16715 | 130 | 190 | 160, 19 | 32 |
| 5 | 5 | 131 | 666 | 275 | 12 | 23 | 14, 8 | 1.4 |
| 5 | 3.55 | 209 | 2209 | 8083 | 100 | 170 | 120, 39 | 21 |
| 6 | 5 | 156 | 1065 | 1020 | 29 | 55 | 34, 19 | 3.9 |
| 6 | 3.55 | 251 | 3601 | 31255 | 250 | 420 | 290, 110 | 65 |

**What could break near D 3.** The period turns over near D 3.07 for solution 3. A walk in D passes that, but its steps in ln(D - 3) must shrink if the
state changes faster than the period. The field at the cone, u E, stays below 1 (0.9818 at D 6, 0.9846 at D 5.4), so no sonic point closes there so far.

## The failed starts at D 7 and D 5.4

The step in D was not the cause. The new map's first solves reached U = 1.3, outside the region that the older states cover, so their fields there were
extrapolated. The first step was the bad one: 10.8 at D 7. With uend 1.2, inside the old region, the first step is 1.7e-3 at D 7 and 4.2e-2 at D 5.4,
and both converge. From the new states uend 1.3 then works.

**The rule:** keep the first uend at or below that of the states, then raise it by at most 0.1. In ln(D - 3) a step of 0.223 (D 6 to 5.4) works, with
the start off by 9.7e-4 in the period. A step of 0.26 (D 5.4 to 4.85) does not: Newton's steps are 0.63, 1.2, 3.3, 3.6. Take steps of at most 0.2.

## What sets J in the power series

On solution 4 at D 18, 12, 10 and 8 the J used satisfies J ln(1 + a/u_c) = 58, 45, 50, 55, with u_c the largest u of the light cone. The forecast for
states that had no part in it was 38 to 70. Solution 5 at D 10 gives 57.9. **Three miss:** solution 6 at D 11 gives 74.4, solutions 10 and 11 at D 47
give 137.2 and 151.0. So it is a rule for solutions 4 and 5 at low D only.
