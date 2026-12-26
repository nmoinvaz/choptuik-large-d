# A cheaper method for solutions 4 to 11 at low D (#1326)

*Numerical evidence* throughout. Tool: [`log_colloc.py`](../solver/inner_conv/log_colloc.py). Solved rows:
[`points_log_s4.csv`](../hp/data/points_log_s4.csv). Every solve quoted: [`log_colloc_solves.csv`](../hp/data/log_colloc_solves.csv).
Laws and forecast: `python3 solver/inner_conv/log_colloc_forecast.py table` (or `laws --leave`, `memory`).

## Verdict

**Collocation in ln(1 + U/u0) replaces the power series in u at low D.** The power series pays for the distance from the center to the light cone: its
number of powers J grows like that distance, which explodes toward D 3. In a logarithmic radius the distance costs only its logarithm.

| solution 4, D | series, s | this method, s | change | period here | minus the series |
|---|---|---|---|---|---|
| 8 | 5734 | 57 | -99.0% | 5.843296296477 | -1.7e-10 |
| 7.5 | 8329 | 92 | -98.9% | 6.321292761727 | +3.3e-07 (series at M 49 only) |

The times are of the last solve, 6 threads on a Mac mini. A finished point takes three to five solves: 228 s at D 7.5.

**It does not reach D 3 as it stands.** The matrix is dense. At 31 GB it ends near D 4.5 for solution 3 and near D 5.5 for solution 4 (forecast
below). Going on needs the radius cut in pieces that are eliminated one after the other.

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
| 5 | works at D 10: M 57 gives 5.2629766 at N 96 and 5.2630232918 at N 112, +1.6e-7 from the series. Newton's steps stay at 6e-9 |
| 6 | **not solved** at D 11 with M 65, N 88: Newton takes steps of order 1. Too few points by rule 7 is the first suspect |
| 7, 8, 9 | not tried |

**Why it gets harder with the number.** Past the cone the equations have irregular solutions |U - 1|^p, and the radial error is about the tail of the
Chebyshev series times N^p. For solution 3, p is 5.9 at D 6 and 5.3 at D 5.4. For solution 4 it is 12.3 at D 12, 9.1 at D 7.5 and 8.7 at D 7. For
solution 5 at D 10 it is 13.0, which with N = 112 uses up double-double. So p falls toward D 3, which helps, and grows with the number and with D.

## Memory

The assembly in place (commit 0c23ec11d) changes no digit of the 13 printed.

| size | before, GB | now, GB | change |
|---|---|---|---|
| D 10, M 49, N 88 | 3.8 | 1.1 | -71% |
| D 7.5, M 57, N 116 | 9.7 | 2.3 | -76% |
| M 73, N 148 (D 7 before, D 7.5 now) | 21.8 | 5.5 | -75% |

Expected peak of one solve to 1e-6 in GB, with M and N. This is an estimate: periods from equal spacing (below), the factor of N for solutions 6 and 7
guessed at 6.5 and 7.7.

| D | solution 4 | solution 5 | solution 6 | solution 7 |
|---|---|---|---|---|
| 7 | 3 (59, 136) | 15 (70, 254) | 50 (82, 402) | 141 (93, 595) |
| 6 | 10 (73, 205) | 54 (88, 389) | 192 (104, 622) | 565 (120, 930) |
| 5 | 50 (95, 347) | 281 (117, 669) | 1036 (139, 1082) | 3159 (162, 1630) |
| 4 | 365 (127, 704) | 2125 (158, 1368) | 7996 (189, 2223) | 24737 (220, 3363) |

## Forecast to D 3

Three laws, fitted on the solves above:

1. **Distance.** L = ln(radius of the light cone / 0.054) = 12.39/sqrt(D - 3) - 1.95 for solution 3 (D 12 to 5.4, largest miss 0.02) and
   14.35/sqrt(D - 3) - 2.24 for solution 4 (D 12 to 7, largest miss below 0.01). Fitted without the lowest two D, the misses there are at most 0.01.
2. **Harmonics.** The fall of the amplitudes per harmonic, times the period, stays at 1.6 to 1.8 for both solutions from D 12 to 5.4. So M is
   proportional to the period.
3. **Points** for 1e-6 are 2.8 to 3.5 (solution 3) or 3.8 (solution 4) times the period times ln(1 + uend/u0).

Solution 4's period below D 7 is taken as twice solution 3's minus solution 2's. That is within 2.3e-3 (relative) from D 12 to 7.5. Nothing tests it
below. The rows with (e) rest on it.

| solution | D | period | M | N | unknowns | peak, GB, dense | hours per solve |
|---|---|---|---|---|---|---|---|
| 3 | 5.4 | 7.70 | 65 | 168 | 22492 | 6 | 0.03 |
| 3 | 4.5 | 9.79 | 83 | 286 | 48277 | 26 | 0.13 |
| 3 | 4.16 | 10.79 | 92 | 367 | 68191 | 52 | 0.27 |
| 3 | 3.55 | 13.08 | 111 | 680 | 152723 | 261 | 1.6 |
| 3 | 3.037 | 14.92 | 127 | 3237 | 827897 | 7677 | 98 |
| 4 | 6 | 8.54 (e) | 73 | 204 | 30123 | 10 | 0.05 |
| 4 | 5.5 | 9.71 (e) | 83 | 261 | 43718 | 21 | 0.11 |
| 4 | 5 | 11.16 (e) | 95 | 345 | 66288 | 49 | 0.26 |
| 4 | 4 | 14.96 (e) | 127 | 699 | 179542 | 361 | 2.3 |
| 4 | 3.1 | 20.87 (e) | 177 | 3422 | 1221488 | 16711 | 279 |

- **Memory is the limit**, not time. It is 1.4 times 8 (2 (M + 1)(N + 1))^2 bytes. Both factors grow, N the most.
- **M 57 is enough** for 1e-6 at D 7.5 (3.2e-7 off the M 73 value) and at D 6 for solution 3 (2.3e-8 from M 65).
- **Below the dense limit:** with pieces of k points the memory goes like N k instead of N^2. Pieces also ease the loss N^p, since only the points of the
  piece at the cone count in it. The first test at D 7.5 (72 + 28 points, cut at U = 0.6) was worse than one piece of 100: 3.1e-5 against 1.3e-6 off
  the value at 132 points. It gave the piece at the cone too few points; the next test gives it more.
- **What could break near D 3.** The period turns over near D 3.07 for solution 3. A walk in D passes that, but its steps in ln(D - 3) must shrink
  if the state changes faster than the period. The field at the cone, u E, stays below 1 (0.9818 at D 6, 0.9846 at D 5.4), so no sonic point
  closes there so far.

## The radius in pieces: what couples, memory and time

**Status:** a design with its cost. The elimination is not written yet.

The radius is cut in pieces of k points, N/k of them, and one longer piece of about 72 points holds the light cone. M is the top harmonic. Each point has
2M unknowns, Y and Z on M odd harmonic parts each. Counts below keep the leading power of M.

**What crosses a cut**, from the center outward:

| what | numbers | why |
|---|---|---|
| Y and Z at the shared point | 2M | the two characteristics; the inner one takes the equation of the inner piece, the outer one that of the next piece |
| E's own first-order equation | 2M | it is integrated from the center, one value on each of 2M lines of the angle |
| ln c | 2M | the same, an integral from the center |
| the shift's running sum | M | the M + 31 weak directions have their equations at the cone and their unknowns inside it |

Against the direction, from the next piece, comes only the characteristic that travels inward: 2M equations at the shared point. The light cone ln h and w
are M + 3 unknowns. They are seen by every piece as known columns, and their own equations use the cone's piece only.

**So the elimination runs from the center to the cone.** Each piece has one dense block of 2Mk unknowns, 7M columns to the left, 2M rows to the right
and M border columns. Per piece that is 4 M^2 k (k + 5) numbers.

- **Factors:** 32 M^2 N (k + 5) bytes, against 32 M^2 N^2 for one piece.
- **The rest:** 128 M^2 N bytes for the solutions of the shift in double-double, 128 M N k for the tangent.
- **Time:** M^3 N (5.3 k^2 + 24 k + 42) operations for the factors. The refinement in double-double, about 100 M^3 N operations, takes longer.

GB per solve to 1e-6 with 20 % more points than one piece needs, from `log_colloc_forecast.py pieces`. M, N and the caveats are those of the forecast
above; solutions 5 to 7 rest on it more weakly.

| D | solution | M | N | one piece | factors, k = 8 | factors, k = 16 | the rest | hours |
|---|---|---|---|---|---|---|---|---|
| 5 | 4 | 95 | 416 | 48 | 2.9 | 3.7 | 2.1 | 0.05 |
| 5 | 5 | 117 | 803 | 275 | 6.6 | 9.2 | 3.9 | 0.2 |
| 5 | 6 | 139 | 1298 | 1020 | 13 | 20 | 6.9 | 0.4 |
| 5 | 7 | 162 | 1956 | 3117 | 25 | 38 | 12 | 1 |
| 3.55 | 3 | 111 | 825 | 262 | 6.1 | 8.5 | 3.6 | 0.2 |
| 3.55 | 4 | 149 | 1390 | 1335 | 16 | 24 | 8.1 | 0.6 |
| 3.55 | 5 | 187 | 2727 | 8083 | 45 | 69 | 19 | 2 |
| 3.55 | 6 | 225 | 4458 | 31255 | 101 | 158 | 39 | 6 |
| 3.55 | 7 | 263 | 6776 | 98566 | 205 | 323 | 75 | 13 |
| 3.1 | 3 | 127 | 2353 | 2779 | 18 | 28 | 8.2 | 0.6 |
| 3.1 | 4 | 177 | 4132 | 16715 | 59 | 91 | 24 | 3 |
| 3.1 | 5 | 228 | 8307 | 111401 | 187 | 296 | 68 | 11 |
| 3.1 | 6 | 278 | 13801 | 458547 | 456 | 728 | 158 | 32 |
| 3.1 | 7 | 329 | 21212 | 1511244 | 969 | 1550 | 325 | 78 |

- **Solution 4 fits at D 3.1:** 82 GB in memory with k = 8. The factors are read only in order, so they can lie on the disk: then it is 24 GB of memory
  and 91 GB of disk with k = 16.
- **Solutions 6 and 7 do not fit at D 3.1**, even so. For them the harmonics are the next target: memory goes like M^2, and M grows with the period.
- **Not counted, and in favor:** the points inside need only about 1e-9 of accuracy, not the 1e-20 that the loss N^p asks of the piece at the cone. They
  may be fewer than here.
- **The risk:** a block of the elimination may be nearly singular by itself. The choice of side at each cut was made against that.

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
