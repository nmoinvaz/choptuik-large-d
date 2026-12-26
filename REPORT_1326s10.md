# Solutions 10 and 11 from D = 56 to infinity (#1326)

## Verdict

Solutions 10 and 11 each have Δ at every D from 56 to infinity, as a polynomial in x = 1/(D - 2) through 12 solves
of the
center series. Numerical evidence. Both checks exit 0 and every mutation exits 1. Below D 56 nothing was done.

| | solution 10 | solution 11 |
|---|---|---|
| held-out miss at D 60, 74, 100, 300, largest | 3.7×10⁻¹⁰ (D 74) | 5.7×10⁻⁹ (D 74) |
| leave-one-out miss: inner nodes, and infinity | 1.6×10⁻⁸, 3.2×10⁻⁸ | 3.2×10⁻⁸, 6.3×10⁻⁸ |
| M, J of the rows | 57, 250 (D ≥ 67), 300 below | 57, 250 (D ≥ 78), 65, 350 below |
| next M step at D 56 | -8.5×10⁻¹⁰ (57 to 65) | +2.2×10⁻⁹ (65 to 73) |

The misses are distances between the polynomial and a solve, not error bounds. The leave-one-out column is one test: at
these nodes every inner node gives the same number.

Known states of 10: D 67.2623 gives 1.71462958903583 against 1.714629589, and D 78.3027 gives 1.61010314901742 against
1.610103149.

## Neighbors (the walks, M 25 J 210; solution 9 from conv_ninth.csv on wip/i1326-ninth, graded preliminary)

| D | Δ, A of 9 | Δ, A of 10 | Δ, A of 11 |
|---|---|---|---|
| 100 | no row | 1.474679, 6.7652 (held-out solve) | 1.472181, 6.9886 (held-out solve) |
| ~97 | 1.491396, 6.5074 (D 97) | 1.492006, 6.7437 (node, D 96.5449) | 1.490622, 6.9640 (node, D 96.5449) |
| ~78 | 1.596639, 6.3896 (D 79) | 1.612343, 6.5973 (D 78) | 1.619078, 6.7970 (D 78, M 41) |
| 65 | no row below D 74 | 1.740356, 6.4479 | 1.755959, 6.6280 (M 41) |

The three are within a few 10⁻³ of each other in Δ near D 100, and 3 to 4% apart in A. A tells them apart, and no walk
slipped onto a neighbor.

## The double-double build

Built on Windows with clang and `-DDDNUM` from ae7351cab. `ddcheck.py` exit 0: D 96.5449, M 49, J 210, a 0.028 from a
neighbor's state gives 1.492006303846943 in 65 s; the stored fixed-point solve gives 1.492006303846943 in 895 s;
difference -8×10⁻²⁵. All later solves use it.

## Commands, exit codes, decisive lines

From `solver/inner_conv`. Logs are in `I1326-s10-win2/logs/` of the raw-data repository.

| command or log | exit | line |
|---|---|---|
| n10 at D = inf, M 41, J 104 (`ctl_n10_53.log`) | 0 | A 7.364050391990135, omega 6.262158075953089, the table's |
| the same, FL 6 / IL 4 against FL 5 / IL 3 (`controls_cmp.log`) | 0 | largest difference 5.9×10⁻⁸⁰ over 8821 numbers |
| one word fewer (FL 4 / IL 3, and FL 5 / IL 2) | 0 | agrees, to 1.0×10⁻⁵² and 9.5×10⁻⁷² |
| n10 at D = inf, M 33, J 170 | 0 | omega 6.262155908394666, Δ within 10⁻⁵ of 1.0033578 |
| `check data/nodes_ten.csv --walk=...` (`check10.log`) | 0 | largest held-out miss 3.66e-10 at D 74 |
| the same, `--mutate=node`, `swap`, `walk` | 1, 1, 1 | 9.70e-07, 7.29e-04, walk distance 5.19e-03 |
| `check data/nodes_eleven.csv --walk=...` (`check11.log`) | 0 | largest held-out miss 5.72e-09 at D 74 |
| the same, `--mutate=node`, `swap`, `walk` | 1, 1, 1 | 9.69e-07, 7.29e-04, walk distance 5.55e-03 |
| `residual` on the 32 final states (`residual_all.log`) | 0 | largest 1.0e-12 by conv_v.py, limit 1e-10 |
| `residual ... --mutate=y` (`residual10_mutant.log`) | 1 | 1.6e-04 |
| `wrap_prose.py --since origin/wip/i1326-series-low` | 0 | 0 of 262 files gained long lines |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` | 0, 0, 0 | 2303 links, 0 broken |
| `solver/proof/check_la_sites.py` | 0 | 0 left |
| `check_csv_makers.py` | 1 | `hp/data/all_D_msteps.csv` named by no script (from the base, not mine) |

The table commands are in `ladder_ten.py`'s docstring. The walks, with S = the `start/` folder:

```
walk 10 RUN/walk10 S/n10.txt --dx=0.0001
walk 10 RUN/walk10b <walk10 states at D 193.509, 133.551> <D 91.9904 at a 0.0216398>
     --a=130:0.0171022,92:0.0216398,56:0.029 --stops=78,65,56
walk 11 RUN/walk11 S/n11.txt --a=190:0.015801688,112:0.022,90:0.026,78:0.028 --stops=100,78,65
walk 11 RUN/walk11b <walk11 states at D 91.1371, 84.5855, 78, 65> --J=300 --a=56:0.028 --stops=60 --to=56
```

## Precision at infinity and at D 56 (step 3)

| solution, D | M 25 → 33 | 33 → 41 | 41 → 49 | J 210 → 250 |
|---|---|---|---|---|
| 10, inf | +1.1×10⁻⁵ | -3.5×10⁻⁷ | +1.2×10⁻⁹ | 4×10⁻⁴⁷ |
| 11, inf | +3.1×10⁻⁵ | -8.6×10⁻⁸ | -5.0×10⁻⁹ | 2×10⁻²⁷ |

At D 56 (a 0.028): 10 moves -8.5×10⁻¹⁰ (M 57 to 65) and -3×10⁻¹² (J 300 to 350). 11 moves -1.35×10⁻⁵ (M 49 to 57),
+6.9×10⁻⁸ (57 to 65), +2.2×10⁻⁹ (65 to 73) and -2.8×10⁻⁹ (J 300 to 350).

Cost: a walk point at M 25 took 150 to 320 s in fixed point and 20 to 70 s in double-double; a node's four solves took
2 to 32 min in double-double. Started 03:19 UTC, finished 10:06, against a cap of 17:19.

## Caveats

- **Not every row shows its next step.** `M_step` and `J_step` are the changes on the way to the row's M and J. The next
  step was solved at D 56 (both solutions) and at D 96.5449 for 11 (M 57 to 65, -1.4×10⁻⁹) only.
- **The second a is at the smaller cut** (M 49 or 33, J 210 or 250), so `CSV_a.csv` shows that cut's error, not the
  row's.
- **Three nodes of 11 were first refused** by the walk test: the walk at M 25 is 6×10⁻³ off at D 56, the limit
  1.8×10⁻³. I did not change the limit. I solved the walk again at M 41 at D 56, 60, 62.48, 65 and 78, and made the
  test take the largest cuts at each D. A first try at D 56, 60, 65 alone gave a mixed-precision cubic off by 3×10⁻³.
  The last change to the test came after seeing it refuse, so it wants a reviewer's eye.
- **`walk10/walk.csv` holds three bad rows** (D 108, 92, 85: J too small at a 0.0171; states in `walk10/jshort/`).
- **The D 96.5449 row of 10** is the fixed-point solve, with its a step at M 33.

## Not done

- D below 56. The walk of 10 missed by 5×10⁻² at D 50 with a held at 0.029.
- No second implementation of the nodes. The double-double build met fixed point at one point; the residual check shares
  no code with the solver but is float64.

## Wrong or out of date in the brief and notes

1. `FL >= IL + 2` is not needed: the static assert allows FL ≥ IL.
2. "Walk at M 25, J 210 below D 100" fails for 10 at a = 0.0171: D 92 is 3.2×10⁻⁴ off in J. For 11 the M 25 walk is
   6×10⁻³ off at D 56.
3. Solution 9's settings do not carry to 11: M 57 is short at D 56 (+6.9×10⁻⁸ to M 65), and a = 0.030 converges faster
   in J than 0.028 there.
4. The task names two bases, `wip/i1326-ninth` and `wip/i1326-series-low`. I used ninth.
5. `make_doc_index.py write` writes CRLF on Windows; I converted the two files back to LF.

## Commits (wip/i1326-s10, on cd6ffac38)

```
e52b781a4 notes: give solutions 10 and 11 as polynomials in 1/(D - 2)
85e232a90 data: add all twelve nodes and four held-out D of solution 11
db3bf197b series: test a node against the walk's largest cuts at each D
85fa4f04a data: solution 10 at M 57 on all nodes, and more nodes of 11
53af47053 data: add the nodes of solution 10 and the first of solution 11
70467c6be series: read the walk's states of any J for the node test
1fec5c088 series: take a double-double build with --solver
a9739d95d series: cheaper chain for the low-D nodes, and reuse stored states
2a80ead19 data: add the nodes of solution 10 from D = 128 up
ed9902605 series: test each node of solution 10 against the walk
41600d1fa data: add the first nodes of solution 10
2c7670c91 series: take the node's a step at the lower M
a5827ff55 series: re-expand only the low powers at a new a, and move a slowly
ad3cf9f9e series: let the walk raise a as D falls and land on given D
fe535a98f series: add a driver for solutions 10 and 11
```

Raw data: `I1326-s10-win2/`, at a303a2859 or later (about 310 MB).

## Proposed findings row

> Solutions 10 and 11 of the center series at every D from 56 to infinity: Δ is the degree-11 polynomial in 1/(D - 2)
> through 12 solves; four held-out D are met to 3.7×10⁻¹⁰ (10) and 5.7×10⁻⁹ (11). Numerical evidence
> (notes/TEN_ALL_D.md).

## Proposed issue comment

> Solutions 10 and 11 now have Δ at every D from 56 to infinity (branch wip/i1326-s10, notes/TEN_ALL_D.md). Numerical
> evidence. Below D 56 is open.
>
> | check | 10 | 11 |
> |---|---|---|
> | held-out miss at D 60, 74, 100, 300 | ≤ 3.7×10⁻¹⁰ | ≤ 5.7×10⁻⁹ |
> | largest leave-one-out miss | 3.2×10⁻⁸ | 6.3×10⁻⁸ |
> | M, J of the rows | 57, 250 to 300 | 57 to 65, 250 to 350 |
