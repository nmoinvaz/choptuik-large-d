# NONSPHERICAL_SECOND: which nonspherical perturbations grow on the second solution near four dimensions? (#1335)

![Growth rates of the nonspherical modes found on solution 2 against D](../solver/newmath/nonspherical_second.svg)

**Verdict** (*numerical evidence*). Nonspherical modes grow on solution 2 at D = 4 and on both sides of it. At D = 4
there are two growing scalar-type modes at l = 2, 3, 4 and 6 and one at l = 8, and one growing vector-type mode and one
test-field mode at each l from 2 to 7. The vector type and the test field have none at l = 8, 10 and 12, and the scalar
type has none at l = 9 and 10 (section 8). So growth stops between l = 7 and 8 for the vector type and the test field,
and between l = 8 and 9 for the scalar type among the l run. The scalar type was not run at l = 5, 7 or above 10. The
set at D = 4 rests on an assumption: it is what the time map's leading eigenvalues show with 14 and with 28 vectors, and
no winding count was made. The second discretization tried does not converge on this background and confirms only part
of the vector and test rows.

At D = 4.13125 every type and every l tried (l = 2, 3, 4) has growing modes: two scalar-type modes at each l, one
test-field mode and one vector-type mode at each l. At D = 3.93125 the scalar type has two growing modes at l = 4 and
one at l = 3 that pass the constraint bar, and three more growing modes at l = 2 and 3 that miss it by a factor of 1 to
3 (section 4). The scalar-type modes stop growing one l after another as D rises. At l = 4 none is left at D = 4.53, at
l = 3 none at D = 4.73, and the second l = 2 mode is at +0.008 at D = 4.73 and gone at D = 4.93. One scalar-type l = 2
mode is still growing at D = 5.93125, the highest state of the set, with Re λ falling from +0.55 at D = 4.13 to +0.125.
A straight line through its last three rates reaches zero near D = 7; that is a line through three points and no result.

The test field and the vector type stop earlier: the test field ends at D = 4.607 (l = 2) and 4.190 (l = 4), as stored
([WAVES_HIGHER.md](WAVES_HIGHER.md)); the vector type has +0.096 at D = 4.53 (l = 2) and no converged mode above.
Rows of these two types at D ≥ 4.73 do not converge on this grid (section 5), so "none found" there is not a proof that
nothing grows.

Not done: D = 3.73125. Its sampled background misses the bar of 10⁻⁵ on the background equations (8×10⁻⁵ at best, on 512
and 1024 steps of τ and on 400 and 800 nodes), and the filter below needs the background to solve them to that bar. The
state at D = 3.93125 passes only with 800 nodes (tt 1.9×10⁻⁷). The vector type and the test field were not run at
D = 3.93125. Nothing is said below D = 3.93.

All numbers are *numerical evidence* from float64 runs. Rates are eigenvalues λ of the half-echo map of the linearized
equations, with Im λ folded into [0, π/T]; "Re λ > 0" means growth.

## 1. The question

Choptuik's solution (solution 1) stops being critical below D = 3.973, where a scalar-type l = 2 perturbation starts to
grow ([SCALAR_WAVES.md](SCALAR_WAVES.md)). Solution 2 has three growing spherical modes near D = 4. Whether it also has
growing nonspherical ones near D = 4 was not known. At D = 10⁴ one scalar-type l = 2 mode grows on solution 2 (F1205),
and at infinite D tensor-type modes grow from solution 6 on ([MODES_6_7.md](MODES_6_7.md)).

## 2. The road: why the time domain

The frequency-domain program of [OUT_OF_ROUND_EDGES.md](OUT_OF_ROUND_EDGES.md) (`round_edges.py`, `cone_match.py`) needs
c − x > 0 at every x. On solution 2 at D = 4.13125 it is not: c − x changes sign over x ≈ 0.04 to 0.17, to −0.0063
at its lowest. So `scalar_waves.py rates` (time domain, subspace iteration on the half-echo map, 14 vectors) and
`vector_waves.py rates --type=vector|test` are used. Both work for c < x.

The background comes from the .rts state through `nonspherical_second.py sample`, which reads p and m from RT's frame
quantities (p = ω₄⁺ / (√2 (μ/ξ − ω₂⁺)), m likewise) at each x of the node set. `scalar_waves.py bg` then checks that it
solves the four background equations to 10⁻⁵. XCONE is set to 0 (`sw`): the default takes p_x from the field equation up
to x = 0.9, which divides by x − c.

| check | result | exit |
|---|---|---|
| solution 1, D = 3.5, l = 2, stored rates +0.442718+1.177796i and −0.008571+0.358018i, time domain | both kept, miss 0 | 0 |
| solution 1, D = 3.5, l = 3, stored rates +0.350406+1.299820i and +0.071315+0.333829i, time domain | both kept, miss at most 10⁻⁶ | 0 |
| the l = 2 row with the background scaled by 1.01 (`shiftbg`) | no row kept | 1 |
| the same, coupling to the metric dropped (`--mutate=coupling`) | no row kept | 1 |
| the same, l + 1 in the constraint check (`--wrongl=1`) | E_tr and G_tt about 0.3, no row kept | 1 |
| frequency domain (`road`) on the .rts state, l = 2 | +0.442720+1.178028i, miss 2.3×10⁻⁴ (bar 10⁻³) | 0 |
| the same with `--mutate=shift` | +0.447820+0.975730i, miss 0.20 | 1 |
| the same with `--mutate=coupling` | −0.787108+1.073944i, miss 1.2 | 1 |
| sampler with p and m swapped (`--mutate=p`) | `bg` tt 8.9×10⁻² | 1 |
| sampler with p and m scaled by 1.01 (`--mutate=norm`) | `bg` tt 5.2×10⁻⁵ | 1 |
| planted modes on solution 2, D = 5.03125, l = 2 (`sw plant`) | PASS: the leading mode is kept (M_t 7.0×10⁻⁶), the same with 10⁻² added to K is dropped (M_t 2.1×10⁻³) | 0 |
| the same with `--eps=0` | FAIL: the same with 0 added to K is kept | 1 |

The two sets of stored rates are from `scalar_waves_rates.csv`. The frequency-domain road on the same state gives
+0.44272+1.17803i (l = 2) and +0.35047+1.30019i (l = 3); the two routes differ by 2.3×10⁻⁴ at l = 2. The commands and
logs are in the raw folder I1335-sph2-dh170 of choptuik-large-d-raw2 (`r2/road_*`, `r2/ctl_*`, `r2/final/`; `r2/pl/` is
an earlier run of the planted check with M_t 2.4×10⁻⁴ for the same mode and the same verdicts).

## 3. The filter, and what x_min does to it

The rule of [SCALAR_WAVES.md](SCALAR_WAVES.md) section 2 keeps a mode when its constraint violations M_t and M_r are at
most 10⁻³. Neither carries the factor l (l + n − 1), so a mode with the wrong l passes it. `nonspherical_second.py` also
requires E_tr and G_tt to be at most 10⁻² (the table's `kept` column for a scalar row), and the wrong-l control above
fires on them.

On solution 2 the constraint violation depends strongly on the inner edge x_min. At D = 4.13125, l = 2 the mode at
+0.5522 reads M_t = 0.65, 1.6×10⁻² and 1.2×10⁻⁴ at x_min = 0.01, 0.004 and 0.0016, with the rate moving by 3×10⁻⁴
(`nonspherical_second_ladder.csv`). So the same rule that gives "none kept" at 0.01 keeps both modes at 0.0016. The
modes that are dropped at 0.0016 have M_t between 0.6 and 0.9 at every x_min tried: they do not fall, and they form a
family (+1.355, +1.242 and +1.130 at l = 2, 3, 4). They are read as modes of the evolved equations that break the
constraints, not as growth. That is a reading: the filter and its planted controls decide it, no independent method
confirms it for solution 2.

The refinement of `scalar_waves.py rates` (x_min × 0.6 twice, only for modes that nearly pass) would stop at about
0.0036, which keeps nothing here. All runs here use `--refine=0` and set x_min by hand: 0.0016 at D = 4.13125, 0.004 at
4.53125, 0.005 at 4.73125 and 4.93125, 0.01 from 5.03125 on. At D = 3.93125 the runs are at 0.0016, 0.0008 and 0.0004.
At D ≥ 4.53125 the kept modes have M_t of 10⁻⁵ to 2×10⁻⁴ and the dropped ones 0.55 to 0.8, so the two groups are far
apart there.

The cost is the stiffness: the time step follows (1 + max c/x) at x_min, so x_min = 0.0016 takes 33 600 steps per half
echo at D = 4.13125 and about 150 s per iteration.

## 4. Scalar type

Rates with Re λ > 0 that pass the filter, per D and l (`nonspherical_second_verdict.csv`, from
`nonspherical_second_rows.csv`). "found" is the number of such rates; a growing rate needs a residual below 10⁻⁴.

| D | l | found | Re λ + Im λ i |
|---|---|---|---|
| 3.93125 | 2 | 0 | · |
| 3.93125 | 3 | 1 | +0.33368+0.4740i |
| 3.93125 | 4 | 2 | +0.46106+0.3308i; +0.31351+0.5693i |
| 4.13125 | 2 | 2 | +0.55222+0.2914i; +0.19720+0.8278i |
| 4.13125 | 3 | 2 | +0.37538+0.6080i; +0.14416+0.4395i |
| 4.13125 | 4 | 2 | +0.22934+0.8388i; +0.05522+0.1432i |
| 4.53125 | 2 | 2 | +0.40287+0.5471i; +0.04818+0.0891i |
| 4.53125 | 3 | 1 | +0.09568+0.6769i |
| 4.53125 | 4 | 0 | · |
| 4.73125 | 2 | 2 | +0.33984+0.9078i; +0.00810+0.4661i |
| 4.73125 | 3 | 0 | · |
| 4.73125 | 4 | 0 | · |
| 4.93125 | 2 | 1 | +0.28481+0.8465i |
| 4.93125 | 3 | 0 | · |
| 4.93125 | 4 | 0 | · |
| 5.03125 | 2 | 1 | +0.26038+0.7365i |
| 5.03125 | 3 | 0 | · |
| 5.03125 | 4 | 0 | · |
| 5.43125 | 2 | 1 | +0.18348+0.3358i |
| 5.73125 | 2 | 1 | +0.14477+0.0695i |
| 5.93125 | 2 | 1 | +0.12530+0.0893i |
| 5.93125 | 3 | 0 | · |
| 5.93125 | 4 | 0 | · |

Checks on each growing row: the rate moves by at most 3×10⁻⁴ when the spacing is × 0.75, the time step × 0.5 or x_min ×
0.5 (`dre_max` in `nonspherical_second_rows.csv`, the largest of `dre_grid`, `dre_dt` and `dre_xmin`; bar 10⁻²). The
largest is 2.5×10⁻⁴ at D = 5.93125; the others are below 4×10⁻⁵. Every growing row has these checks (`converged` = 1).
Rows with no kept mode were run with `--checks=0`. At D = 4.13125, l = 2 the rate of the +0.5522 mode moves by 2.8×10⁻⁴
from x_min = 0.01 to 0.0016 and by 5×10⁻⁶ from 0.004 to 0.0016.

**D = 3.93125.** Four growing rates per l are found at l = 2, 3 and 4, but the constraint bar (10⁻³ on M_t and M_r, 10⁻²
on E_tr and G_tt) separates them differently from D = 4.13125.

| l | rate | M_t at x_min 0.0016 / 0.0008 / 0.0004 | reading |
|---|---|---|---|
| 2 | +0.63479+0.7957i | 4.9×10⁻³ / 3.1×10⁻³ / 3.1×10⁻³ | marginal |
| 2 | +0.31453+0.1971i | 5.0×10⁻³ / 2.0×10⁻³ / 2.0×10⁻³ | marginal |
| 3 | +0.53472+0.1952i | 1.1×10⁻³ at all three | marginal |
| 3 | +0.33368+0.4740i | 5.2×10⁻⁴ / 5.0×10⁻⁴ / 5.0×10⁻⁴ | kept |
| 4 | +0.46106+0.3308i | 6.0×10⁻⁴ at 0.0016 | kept |
| 4 | +0.31351+0.5693i | 2.2×10⁻⁴ at 0.0016 | kept |

The other growing rows (+1.60267, +0.54326 at l = 2; +1.55682, +0.56852 at l = 3; +1.50991, +0.56369 at l = 4) have M_t
between 0.6 and 0.9 at every x_min, as at D = 4.13125, and are dropped. The marginal modes miss the bar by a factor of 1
to 5, but unlike the ones at D = 4.13125 their M_t stops falling at x_min = 0.0008, and it is the same at spacing 0.014
and 0.02 (l = 2 and 3, x_min 0.0016). Their rates move by less than 10⁻⁶ across all those runs. The cause of the floor
is not found: the sampled background solves the equations to 7×10⁻⁷, which is inside the bar of 10⁻⁵ but is not shown to
be small enough for a constraint of 10⁻³. They are therefore counted as not kept, in the table, and listed here as
probably growing. The kept l = 3 and l = 4 modes have checks (`dre_max` 1×10⁻⁶ at most, with x_min and spacing). The l =
2 rows were run with `--checks=0`; their rates agree across the three x_min to 10⁻⁶.

The growing l = 2 mode that survives to the end, by D (the Im part is folded, so the line from one D to the next is a
reading, not a tracked branch):

| D | Re λ | Im λ |
|---|---|---|
| 4.13125 | +0.552 | 0.291 |
| 4.53125 | +0.403 | 0.547 |
| 4.73125 | +0.340 | 0.908 |
| 4.93125 | +0.285 | 0.846 |
| 5.03125 | +0.260 | 0.737 |
| 5.43125 | +0.183 | 0.336 |
| 5.73125 | +0.145 | 0.070 |
| 5.93125 | +0.125 | 0.089 |

Re λ falls smoothly (−0.37 per unit D at the start, −0.10 at the end), which supports one branch. The second l = 2
mode (+0.197 at D = 4.13125, +0.048 at 4.53125, +0.008 at 4.73125) is not among the kept rows at 4.93125, so it stops
growing between D = 4.73 and 4.93. Whether the first mode stops at all is not known: the states of this set end at
D = 5.93125.

Solutions 1 and 2 compared: on solution 1 the scalar type with l = 2 ends at D = 3.973 and the test field at 3.55; on
solution 2 the test field ends at 4.607 and the scalar type with l = 2 is still growing above D = 5.93. So the coupling
to the metric lifts the end by more than 1.3 on solution 2 (against 0.42 on solution 1).

## 5. Vector type and test field

`vector_waves.py rates --type=vector|test`, the same way. A row counts as growing only if it converged (`converged` = 1:
the rate moves by less than 10⁻² under the three checks).

At D = 4.13125 all six rows converge (the test field at l = 2 and 4 agrees with `waves_higher_rates.csv`, +0.270985 and
+0.073133 there; l = 3 is not in that table). At D = 4.53125 the test field at l = 2 (+0.04453) agrees with the stored
table (+0.0426, end 4.607) and the vector type at l = 2 has +0.09595; l = 3 and 4 do not grow.

Above D = 4.7 no leading row converges. At D = 5.93125 the leading vector and test rows (+0.151, +0.043 and +0.106) have
their |W| peak at x = 1, the outer edge, and their rate moves with the spacing (test l = 2: +0.1056 at spacing 0.02 and
+0.2032 at 0.01 in `t1/`, neither converged)). They are boundary artifacts of this grid and are counted as not found. At
D = 4.73125 the vector type at l = 2 has +0.024 with a spacing change of 1.6×10⁻², so it is not converged either, and
its end lies between D = 4.53 and 4.73 or just above.

## 6. Forecast and score, D ≠ 4

Written before the first run on solution 2 (`forecast.md` in the raw folder). Counts of growing modes:

| type | l | D 4.13 | D 5 | D 5.93 |
|---|---|---|---|---|
| scalar | 2 | 2 / 2 | 1 / 1 | 0 / 1 |
| scalar | 3 | 2 / 2 | 0 / 0 | 0 / 0 |
| scalar | 4 | 1 / 2 | 0 / 0 | 0 / 0 |
| test | 2, 3, 4 | 1 / 1 | 0 / not converged | 0 / not converged |
| vector | 2 | 1 / 1 | 0 / not converged | 0 / not converged |
| vector | 3 | 1 / 1 | 0 / not converged | 0 / not converged |
| vector | 4 | 0 / 1 | 0 / not converged | 0 / not converged |

Each cell is forecast / found. Of the 15 cells with a converged answer, 12 match. The misses are the second scalar mode
at l = 4 (D 4.13), the l = 2 scalar mode at D 5.93, and the vector type at l = 4. The runs at D = 3.93125 came after the
forecast and were forecast separately (`forecast.md`): l = 4 two kept, hit; l = 2 and l = 3 were forecast to have 3 or
more and 2 to 3 kept, and have none and one, with three marginal modes. The forecast said the scalar l = 2 end would be
near D = 5; it is above 5.93.

## 7. What is not done, and what to read with care

- D = 3.73125 and anything below: the background fails `bg`, see the verdict. D = 3.93125 has the scalar type only.
- The floor of M_t at D = 3.93125 (three marginal modes) is not explained.
- Winding counts: none, at any D. "Found" means the subspace iteration returned the mode with a residual below 10⁻⁴ and
  it passed the filter and the checks of section 4; a growing mode that the iteration misses would not be in the table.
  Section 8 adds the comparison of 14 and 28 vectors at D = 4.
- At D other than 4, l ≥ 5, and l = 3 and 4 at D = 5.43125 and 5.73125, are not run. At D = 4 the scalar type at l = 5,
  7 and above 10 is not run, so "no scalar mode grows at high l" is read from the fall of the rates with l and is not
  shown.
- The vector type and test field above D = 4.7 need a finer grid at the outer edge or another outer condition.
- The extrapolation of the l = 2 mode to D ≈ 7 is a line through three rates.
- The error bars here are checks, not enclosures: each "±" is the change of a rate under a refinement.
- Discrepancies with the stored text: none in rates. `scalar_waves.py rates` stops its automatic refinement at x_min ≈
  0.0036, which on solution 2 keeps nothing at D = 4.13125; this is a limit of that program, not changed here.

## 8. At D = 4

The background is the state `at/s2_D4_M96.rts` of the folder I1326-whole-d-dh170 of choptuik-large-d-raw, sampled with
`--nt=512 --Nq=800` (Δ = 7.696308522514). It solves the four equations to tt 5.9×10⁻⁸, rr 2.8×10⁻⁷ and W 9.6×10⁻⁸. With
400 nodes it misses the bar of 10⁻⁵ (tt 5.0×10⁻⁵).


**Known case first.** Solution 1 at D = 4, where every nonspherical mode decays. The run returns the stored rates
−0.017388+0.537402i and −0.746778+1.708102i (l = 2) and −0.481049+0.702303i (l = 3), miss 0.

**Controls** at D = 4. The first five are on solution 1, the sampler controls on solution 2.

| check | result | exit |
|---|---|---|
| the l = 2 rows with the background scaled by 1.01 (`shiftbg`) | no row kept | 1 |
| the same, coupling to the metric dropped (`--mutate=coupling`) | no row kept | 1 |
| the same, l + 1 in the constraint check (`--wrongl=1`) | E_tr 0.15 on the stored rate, no row kept | 1 |
| frequency domain (`road`) on the .rts state, l = 2 | −0.017386+0.537403i, miss 1.7×10⁻⁶ | 0 |
| the same with `--mutate=shift` | −0.040083+0.480470i, miss 5.7×10⁻² | 1 |
| the same with `--mutate=coupling` | −0.683144+0.516113i, miss 0.67 | 1 |
| sampler with p and m swapped (`--mutate=p`) | `bg` tt 0.12 | 1 |
| sampler with p and m scaled by 1.01 (`--mutate=norm`) | `bg` tt 2.2×10⁻⁴ | 1 |
| planted modes on solution 2, l = 2 and 3 (`sw plant`), 10⁻² added to K | the defect is **kept**: M_t 9.3×10⁻⁴ and 4.7×10⁻⁴ | 1 |
| the same with 3×10⁻² added | dropped: M_t 2.1×10⁻³ and 1.3×10⁻³ | 0 |
| the same with `--eps=0` | the mode with nothing added is kept, as it must be | 1 |

One control fails at its stated size. At D = 5.03125 the filter drops a mode with 10⁻² added to K (section 2). At D = 4
it does not, and drops it from 3×10⁻². So at D = 4 a kept mode is not shown to be free of a 1% error in K.

**Rates with Re λ > 0 that pass the filter.**

| l | scalar type | vector type | test field |
|---|---|---|---|
| 2 | +0.606+0.620i, +0.271+0.438i | +0.315+0.448i | +0.358+0.399i |
| 3 | +0.479+0.517i, +0.266+0.143i | +0.278+0.139i | +0.305+0.717i |
| 4 | +0.381+0.093i, +0.222+0.606i | +0.227+0.604i | +0.247+0.588i |
| 5 | not run | +0.170+0.612i | +0.185+0.254i |
| 6 | +0.213+0.678i, +0.108+0.217i | +0.110+0.218i | +0.122+0.083i |
| 7 | not run | +0.047+0.161i | +0.058+0.422i |
| 8 | +0.062+0.224i | none (−0.016) | none (−0.007) |
| 9 | none (−0.011, misses the bar) | not run | not run |
| 10 | none (−0.083, misses the bar) | none (−0.148) | none (−0.139) |
| 12 | not run | none (−0.271) | none (−0.267) |

The rates are rounded from `nonspherical_second_rows.csv`. "none" has no rate above zero that passes the filter; the
value in parentheses is the leading rate below zero that belongs to the same family as the rows above it. A pair ±i is
one row. Where a rate is below zero its sign does not rest on the filter. The scalar rows at l = 9 and 10 miss the bar
(M_t 1.2×10⁻² and 1.6×10⁻²) at spacing 0.014; a finer spacing was not run.

**The count** (`nonspherical_second.py count`). For each type and l it compares 14 and 28 vectors. The rows with
Re λ > 0 are the same (rates within 10⁻⁶, residual below 10⁻⁴), they move by at most 5×10⁻⁴ on a second grid or time
step, and the first row below zero with 28 vectors is resolved (residual below 10⁻⁴).

| type | l | rows with Re λ > 0 | of them passing the filter | next row, Re λ |
|---|---|---|---|---|
| scalar | 2, 3, 4 | 4 | 2 | −0.57, −0.60, −0.56 |
| scalar | 6 | 4 | 2 (the larger one from spacing 0.014 on) | −0.51 |
| scalar | 8 | 3 | 1 | −0.017 |
| scalar | 9, 10 | 2 | 0 | −0.011, −0.083 |
| vector, test | 2 to 7 | 1 | 1 | −0.42 to −0.49 |
| vector, test | 8, 10, 12 | 0 | 0 | −0.007 to −0.27 |

This is a count under an assumption: that no growing mode lies outside the subspace the iteration found with either
block size. No winding count was made. The resolved row below zero is often one that breaks the constraints, so it is
judged by its residual alone. `--mutate=drop` (a leading row left out) and `--mutate=longer` (the same for the longer l
= 6 run) fail, exit 1.

**Resolution decides two of the scalar modes.** At l = 2 the inner edge matters: at x_min = 0.0016 both kept modes read
M_t = 1.0×10⁻³, on the bar, and at 0.0012 they read 6.2×10⁻⁴ and 4.2×10⁻⁴. At l = 6 the spacing matters and x_min does
not.

| l = 6, x_min = 0.004 | rate | M_t | G_tt | M_t of +0.108+0.217i |
|---|---|---|---|---|
| spacing 0.02 | +0.21323+0.6778i | 4.7×10⁻³ | 3.1×10⁻³ | 4.7×10⁻⁴ |
| spacing 0.014 | +0.21324+0.6778i | 5.7×10⁻⁴ | 3.8×10⁻⁴ | 1.5×10⁻⁴ |
| spacing 0.01 | +0.21324+0.6778i | 6.8×10⁻⁵ | 4.0×10⁻⁵ | 8.9×10⁻⁵ |

M_t of the +0.213 mode falls about as the sixth power of the spacing, the order of the stencils.

The rate moves by 10⁻⁵. So a mode that misses the bar by a factor of 5 here is under-resolved. The modes read as
constraint-breaking stay at M_t between 0.6 and 0.9 on every grid.

**Other checks.** On the test field, `waves_higher.py`'s own sample (1600 nodes) run at x_min = 0.001 and c.f.l. 0.2
gives +0.35782+0.3995i (l = 2), +0.24678+0.5873i (l = 4) and −0.00662+0.7619i (l = 8), within 5×10⁻⁴ of the rows above.
It shares the sampler's code for the metric and the evolution code, so it checks resolution, not the method.

**Forecast and score** (`forecast.md`, written before the first run at D = 4, linear in D from the lines at 3.93 and
4.13):

| type | l | forecast: count, Re λ | found |
|---|---|---|---|
| scalar | 2 | 2: 0.61, 0.27 | 2: 0.606, 0.271 |
| scalar | 3 | 2: 0.48, 0.27 | 2: 0.479, 0.266 |
| scalar | 4 | 2: 0.38, 0.22 | 2: 0.381, 0.222 |
| scalar | 6 | 0 to 2, below 0.2 | 2: 0.213, 0.108 (one above 0.2) |
| scalar | 8 | 0 | 1: 0.062 (miss) |
| vector | 2, 3, 4 | 1: 0.36, 0.28, 0.19 | 1: 0.315, 0.278, 0.227 |
| test | 2, 3, 4 | 1: 0.358, 0.29, 0.25 | 1: 0.358, 0.305, 0.247 |

The forecast that every scalar mode would pass at x_min 0.0016 or 0.0008 (50 % confidence) missed: l = 2 needed 0.0012
and l = 6 needed a finer spacing.

**A second discretization** (`nonspherical_second.py spectrum`: Chebyshev nodes in x and all eigenvalues of the
half-echo map) confirms only part of the vector and test rows. It was chosen to give a count and does not give one.

| grids (points, δ = 0.04 and 0.04 or 0.1) | cases with modes above 0 where it finds the same ones within 0.01 | cases with none |
|---|---|---|
| 100, 120 | 6 of 12: test l = 2, 4, 5, 6; vector l = 6, 7 | 4 of 4 agree |
| 200, 240 | 0 of 12 | 4 of 4 agree |

The finer grids do worse, so this method does not converge on this background. The two grids of the first row were
chosen after a scan at l = 2. Both controls on passing cases fail as they must (`--mutate=drop`, `--mutate=notwist`).

