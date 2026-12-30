# NEAR_SECOND_NULL: does data near solution 2 end on solution 1? Outgoing null cones at D = 12 (#1331)

**Verdict (numerical evidence): the test is not passed, and the cause is not found.** The first rule of this note, "does
a black hole ever form", did not find a threshold: its edges are edges of a later collapse. A rule by the first
departure of the central swings does find the threshold of solution 1 in the scale family on three grids. Near solution
2, with one smooth bump, it finds edges, but no tuned run follows solution 2 with periods of solution 1.

- **First departure rule** (section 3): per swing of the central field the peak of max(1 − g); the first swing that
  leaves the plateau by more than 5 % decides, higher is the collapse side and lower the fade side. It was revised four
  times, once after seeing a result (the gate, after the first fixed-bump scan; the level condition, after the N = 640
  series at q = −5×10⁻⁴). Planted series test it, and each of the seven mutations exits 1.
- **Solution 1, scale family** (section 6): the edge is at p = −4.0487×10⁻⁵, −9.9095×10⁻⁶ and −2.6354×10⁻⁶ at N = 320,
  640 and 1280, with 2, 3 and 3 periods within 0.5 % of 2.38919. The edges fall by 4.1 and 3.8 per doubling and
  extrapolate to 0 within 3×10⁻⁷. N = 320 misses the bar of |p| < 10⁻⁵. **Every edge of this rule moves with the factor
  F**: at N = 320 it is −3×10⁻⁵ (F = 1.03), −4.05×10⁻⁵ (1.05), −7×10⁻⁵ (1.10) and absent at 1.25. It is where a peak
  ratio crosses 1/F on the way to a black hole, not a zero of a mode's amplitude, so its distance from p = 0 is a
  property of F and N.
- **Controls with a fixed bump** (section 7): bump a at solution 1 has its edge at q = 2.27345×10⁻⁴ (N = 320) and
  2.57916×10⁻⁴ (N = 640), 12.6 % apart (the first task: 35 %). N = 640 holds two periods in a row within 0.5 % of
  2.38919 after the bump's own first period, N = 320 only one. The one-parameter bump b at solution 1 has its edge at
  2.1406×10⁻⁵ (N = 320) and 5.250119×10⁻⁶ (N = 640), a ratio of 4.08 (N⁻²: 4); at N = 640 the first three periods are
  2.3890, 2.3884 and 2.3863, within 0.01 %, 0.03 % and 0.12 % of 2.38919.
- **Solution 2** (section 8): with continuation 0 there are two edges of bump a on each grid (A near −0.041, B at
  −3.9×10⁻³ and −4.6×10⁻⁴) and one of bump b (9.1×10⁻⁷ at N = 320). All move with the departure factor, none is a zero
  of a mode, and at each the periods are 2.90 (solution 2) and then 2.9 to 3.2: **no run has a period of solution 1
  after solution 2**. Continuations 1 and 2 have no decided run.
- **The echo ends early whatever the bracket** (section 9): the swing at which a run departs is the same, 3 to 5, for
  runs at a relative distance 10⁻¹⁰ and 1 from the edge. A growing mode would give one more swing per factor 13.3. The
  cause is not found (section 9 lists what it is not).

Every number below is printed by `solver/matter/near_null_edge.py` or `solver/matter/near_null.py` from the raw folders
`I1331-nullcone-dh370` (first task) and `I1331-nulledge-dh370` (this one, rounds r1 to r6, at dfb64041), both of the
raw-data repositories. The table of edges under three gates is `solver/matter/data/near_null_edges.csv`
(`python3 solver/matter/near_null_edge.py table data/near_null_edges.csv RAWDIR/*.jsonl`, made by `r6/mktable.sh`). The
first task's table of runs is `solver/matter/data/near_null.csv` and its picture `near_null.svg`; they are kept as they
were.

## 1. What was asked

The echoing solution 2 at D = 12 has three growing modes (rates 1.3643, 2.0489, 2.8109; growth about 52, 380 and 3500
per echo). The polar-areal runs of NEAR_SECOND.md section 10 did not decide whether data near it, tuned in one
parameter, end on solution 1. A characteristic evolution has no outer boundary and no moving cut, which removes the
error that stopped those runs. The first task built one, validated it, and added a small bump of strength p to solution
2's data. Its pass rule was that a black hole forms on one side and not on the other. This task replaces the rule
(section 3), checks it on solution 1 (sections 6 and 7), and repeats the test on solution 2 (section 8).

## 2. The program

Metric on outgoing null cones $`u`$ = const, D = n + 2 (Garfinkle[^1] after Goldwirth and Piran[^2]; the critical
exponent and period in higher dimension were computed by Sorkin and Oren[^3] and, in double null coordinates, by Bland
et al.[^4]):

```math
ds^2 = -g e^{-2\delta} du^2 - 2 e^{-\delta} du\, dr + r^2 d\Omega_n^2,\qquad \delta(u,0) = 0,\ g(u,0) = 1.
```

With $`w = g e^{-\delta}/2`$ and $`\dot\phi = \phi_u - w \phi_r`$ the equations are

```math
\delta_r = -2 r \phi_r^2,\qquad g_r = \frac{(n-1)(1-g)}{r} - 2 r g \phi_r^2,\qquad
2\dot\phi_r + \frac{n}{r}\dot\phi = \frac{n w}{r}\phi_r,\qquad g_u = 4 r e^{\delta}(\dot\phi^2 - w^2\phi_r^2).
```

On a cone the first three are ordinary differential equations in r from the center, so the inner part of the cone does
not depend on the data outside the ingoing ray that leaves r = R at u = 0. A continuation outside R1 therefore changes
nothing inside it (section 9 checks that), but the continuations 0, 1 and 2 are different data sets inside R1 at the
level of the base cone's accuracy, 10⁻⁷ of S (section 9).

- **Equations checked symbolically against the covariant ones** (sympy): `python3 solver/matter/near_null.py eqs`.
  Mutations `--mutate=ricci|dr|gr|wave` must each exit 1 (exit codes in section 11).
- **Rust crate** `solver/matter/null_collapse/` (float64): nodes follow the ingoing rays (Lagrangian), a center node,
  RK4 in u, a 5-point $`\phi_r`$, Gauss–Legendre quadratures of the radial equations, sixth-order Kreiss–Oliger
  dissipation, an adaptive geometric grid (N nodes per e-fold of the scale, regridded by interpolation when half the
  points are gone), and a cut that drops the nodes beyond the ingoing ray. Time step: Courant number 0.5. Not changed
  here.
- **Data:** the cone of solution s ∈ {1, 2} at D = 12 from a stored state (`prof_s1.npz`, `prof_s2.npz`), tuned by
  $`\phi = \phi_s + S p\, h(r/R_1)`$. Bump a: $`h = e^{-(x/0.3)^2}`$; bump b: an even bump of width 0.2 at 0.6 (`BUMPS`
  in `near_null.py`). R1 = 0.460856 and S = 0.3613 for solution 1; R1 = 0.443410 and S = 0.4070 for solution 2. The
  scale family c is $`\phi = (1 + p)\phi_s`$. Continuation 0 ends the data at R1; continuations 1 and 2 extend the field
  to 1.2 R1 and 1.4 R1 with a smooth window. `FIXED:BASE:P0` is $`(1 + q)(\phi_s + S p_0 h)`$, the scale tuned on a
  fixed bump. The base cones have 4000 nodes (`base_s*_c*_K4000.npz`).

## 3. The rule by the first departure

The first task's outcome rules, kept for its tables and for the validation tunes of section 4:

| outcome | rule |
|---|---|
| black hole | max(1 − g) ≥ 0.9; a state that is not finite, or whose edge is lost after 1 − g rose to 0.5, is a black hole |
| dispersed | $`M(u) = \max_r r\lvert\phi_r\rvert`$ below a fraction of its running maximum |
| neither | `undecided_nan` (not finite with no rise), `undecided_scale` (scale below the grid), `zeros` (p = −1, zero field) |

Δ of a solution is $`2\ln(\text{interval}_k/\text{interval}_{k+1})`$ for consecutive intervals between zeros of
$`\phi_r(0)`$. A pair is labeled solution 2 or 1 when Δ is within 0.5 % of 2.90256 or 2.38919 (`label_periods`).

**The dispersal fraction was 0.1 in every scan and tune.** The check `near_null.py dispcheck` reruns a strength at
another fraction. At 0.001, several runs that were dispersed at 0.1 are black holes that form later (for example the
scale family on solution 2 at p = −0.65, N = 640, u = 0.859; on solution 1 at p = −6×10⁻⁴). So the tunes at p* =
−5.126×10⁻⁴ (scale family, solution 1, N = 640), 0.19112 (bump a, solution 1, N = 640) and −0.60739 (scale family,
solution 2, N = 640) had found the edge of a lull, not of an outcome. From then on the fraction is 0.001, every run
dispersed at 0.1 was redone (54 scan runs), and the tunes were redone. The old tunes are kept in the raw folder
(`tunes_r0/`). The table and the picture use, for each (family, grid, p), the run at 0.001 when it exists; a dispersal
at 0.1 that was not redone is left out. A black hole at 0.1 is one at 0.001 too, so the scans of solution 2's bump
families, which hold no dispersed run, are unaffected.

Its pass rule, that a black hole forms on one side and not on the other, did not find the threshold. On the scale family
at solution 1 the second period is 2.389 at p = 0, 2.353 at −5.1×10⁻⁴ and 2.319 at −10⁻³, on N = 320 and 640 alike, so
the departure from solution 1 is linear in p and vanishes at p = 0. The thresholds that task reported (−9.5×10⁻⁴ and
−6.2×10⁻⁴, 35 % apart) hold one period only. They are edges of a second, later collapse. The reason it gave for the
failed control (small overlap of the bump with the growing mode) is not supported: the same bump a has an edge at q =
2×10⁻⁴ here (section 7).

**The rule of this task** (`near_null_edge.py`, constants `NMIN = 4`, `FACTOR = 1.05`, gate ln F, `LEVEL = 0.5`):

1. A swing is the stretch of the central field $`\phi_r(0)`$ between two consecutive zeros. Its peak is the maximum over
   it of max(1 − g) (the program's `omg_max`). On an echoing solution all peaks are equal. The stretch before the first
   zero is dropped (arbitrary phase). The stretch after the last zero counts only when the run ended in a black hole.
2. Fewer than 4 peaks: no decision (`too_few`).
3. The plateau is the first swing k whose ratio to the one before has $`|\ln(P_k/P_{k-1})| \le \ln F`$, F = 1.05, and
   whose peak is at least half of the largest earlier peak (the level condition). No plateau: no decision
   (`no_plateau`).
4. The first later swing j with $`|\ln(P_j/P_{j-1})| > \ln F`$ is the departure. A higher peak is the **collapse side**,
   a lower one the **fade side**. A series with no departure is no decision and the run is redone with a larger cap of
   zeros (12, 20, 32, 48) until it decides or a black hole ends it.
5. An **edge** is a neighbor pair in p of different sides. The decision uses only swings up to the departure.

An edge of this kind is a change of the departure swing when the peaks cross the threshold F, or a zero of the growing
mode's amplitude. Only the second is a property of the data; the first moves with F. Every edge below is tested at F =
1.03, 1.05, 1.1 and 1.25 (`near_null_edge.py factors`).

**Planted series** (`near_null_edge.py selftest`, exit 0): T1 one growing mode (13.3 per swing) of either sign, edge
found to 10⁻⁹; T2 the same with a decaying transient and noise, to 10⁻⁶; T3 three modes (a real one, a turning pair, a
slower real one): at least two edges, each flipping the side the planted increment gives; T4 a series cut after the
departure gives the same side; T5 too few swings, no plateau and a flat series give no side; T6 a steady drift of 4.5,
5.5 and 50 % per swing, up and down, gives no side (it must not count as an echo); T7 a fall to a flat bottom, the
series of N = 640, q = −5×10⁻⁴ (0.0541 0.0495 0.0391 0.012 0.0115 0.0211 0.0211 0.0005), gives no side, and the same
fall after an echo gives a fade. Mutations `sign`, `factor`, `noplateau`, `last`, `nodrop`, `wide` (gate 6 %: calls a
5.5 % drift a collapse) and `nolevel` each exit 1 (section 11).

**Revisions, in order, and why.** All are commits of this branch; none was made without a stored result in view.

| revision | commit | change | reason |
|---|---|---|---|
| 1 | 6e6c4156a | plateau: two ratios in a row within 1 %, F = 1.1 | decided nothing outside \|p\| < 5×10⁻⁶ |
| 1b | 574e45cb0 | gate 2 %, F = 1.05 | too few runs decided |
| 2 | b90e91b47 | gate 6 % | **made after the first fixed-bump scan at N = 320 left an undecided band**; a gate wider than F lets a steady drift of 5 to 6 % per swing pass as an echo and then as a departure |
| 2b | 375939b18 | gate = ln F, planted drift T6 | the flaw of revision 2 |
| 3 | a1995af58 | level condition (peak at least 0.5 of the largest earlier) | **made after seeing the N = 640 series at q = −5×10⁻⁴**, a fall to a flat bottom that revision 2b called a collapse at swing 6 |

F and the gate are fixed from revision 2b on. Commit e7838fac9 has a 76-character title; it was pushed and is not
amended.

**What each gate does to every quoted edge.** `near_null_edges.csv` has, for each (spec, N), the runs, the runs left
undecided and every edge under the gates 2 %, ln F (4.88 %) and 6 %.

| set | N | runs | undecided at 2 % / 4.88 % / 6 % | neighbor pairs of different sides at 2 % / 4.88 % / 6 % |
|---|---|---|---|---|
| fixed bump a, solution 1 (`FIXED:s1:a:1:0.1`) | 320 | 117 | 78 / 72 / 71 | 1 / 1 / 1 |
| fixed bump a, solution 1 (`FIXED:s1:a:1:0.1`) | 640 | 53 | 15 / 12 / 11 | 7 / 7 / 7 |
| bump b, solution 1 (`s1:b:1`) | 320 | 66 | 3 / 0 / 0 | 7 / 7 / 7 |
| bump b, solution 1 (`s1:b:1`) | 640 | 44 | 1 / 0 / 0 | 13 / 13 / 13 |
| scale family, solution 1 (`s1:c:1`) | 320 | 82 | 0 / 0 / 0 | 5 / 5 / 5 |
| scale family, solution 1 (`s1:c:1`) | 640 | 84 | 0 / 0 / 0 | 7 / 7 / 7 |
| scale family, solution 1 (`s1:c:1`) | 1280 | 34 | 0 / 0 / 0 | 3 / 3 / 3 |
| bump a, solution 2, cont 0 (`s2:a:0`) | 320 | 105 | 54 / 7 / 7 | 10 / 18 / 18 |
| bump a, solution 2, cont 0 (`s2:a:0`) | 640 | 109 | 52 / 6 / 6 | 8 / 10 / 10 |
| bump a, solution 2, cont 1 (`s2:a:1`) | 320 | 37 | 37 / 37 / 37 | 0 / 0 / 0 |
| bump a, solution 2, cont 1 (`s2:a:1`) | 640 | 26 | 26 / 26 / 26 | 0 / 0 / 0 |
| bump b, solution 2, cont 0 (`s2:b:0`) | 320 | 150 | 85 / 85 / 85 | 5 / 5 / 5 |
| bump b, solution 2, cont 0 (`s2:b:0`) | 640 | 44 | 0 / 0 / 0 | 3 / 3 / 3 |
| bump b, solution 2, cont 1 (`s2:b:1`) | 320 | 37 | 37 / 37 / 37 | 0 / 0 / 0 |

The edges column of the CSV lists neighbor pairs of opposite sides, so a tune that is not monotone at its last digits
gives several pairs for one physical edge (the scale family at N = 640: 7 pairs, one edge). The 2 % gate leaves 54 and
52 runs of bump a at solution 2 undecided and loses edge A at both grids (only a coarse pair between −0.041 and −0.018
remains); with 4.88 % and 6 % it keeps 7 and 6 undecided and the same edge A. The gate was widened from 2 % to 6 % after
the first fixed-bump scan at N = 320 left a band undecided, and then set to ln F; every quoted edge is the same under
4.88 % and 6 %. For solution 2 the cut at 2 % is the only gate that changes an edge.

The level condition changes 44 stored labels (`near_null_edge.py relabel`, from the stored peaks, no new runs; the
output is `r5/relabel.txt` of the raw folder). All 44 are in the fixed-bump scans; the scale family has none. Each
changed label, with its q, from fade (or collapse) to undecided:

- **Fixed bump a, N = 320, 35 labels, all fade → undecided** (the undecided runs go from 37 to 72): q = −0.4, −0.375,
  −0.35, −0.325, −0.3, −0.275, −0.25, −0.225, −0.2, −0.175, −0.15, −0.125, −0.1, −0.075, −0.05, −0.03, −0.0275, −0.025
  (two runs), −0.0225, −0.02, −0.0175, −0.015, −0.0125, −0.01, −0.0075, −0.005, −0.0025 (two runs), −0.00225, −0.002,
  −0.00175, −0.0015, −0.00125, −0.001.
- **Fixed bump a, N = 640, 9 labels** (undecided 3 to 12): fade → undecided at q = −0.4, −0.375, −0.35, −0.325, −0.3,
  −0.275, −0.25, −0.225, and collapse → undecided at q = −0.0005 (the series 0.05406, 0.04946, 0.03914, 0.01203,
  0.01154, 0.02107, 0.02108, 0.00048 that revision 2b called a collapse at swing 6).

**No quoted edge moves.** The edge of every tune, the scale family on three grids and the fixed bump at N = 320 and 640,
is the same with and without the condition. At N = 640 of the fixed bump two coarse pairs of the scan, −0.225 .. −0.0005
and −0.0005 .. −5×10⁻⁵, vanish because their end runs become undecided; neither was quoted. The condition was added
after seeing the series at q = −0.0005. The plateau peaks of the decided runs and the echo of solution 1 from the base
cone at p = 0 (no bump):

| set | plateau peaks of the decided runs | echo of solution 1, p = 0 |
|---|---|---|
| scale family N = 320 | 0.0538 to 0.0553 | 0.0545, 0.0545, 0.0554, then the black hole |
| scale family N = 640 | 0.0538 to 0.0553 | 0.0545, 0.0545, 0.0545, 0.074, then the black hole |
| scale family N = 1280 | 0.0544 to 0.0545 | |
| fixed bump a, N = 320 | 0.0320 to 0.0563 | |
| fixed bump a, N = 640 | 0.0523 to 0.0567 | |

At N = 320 of the fixed bump some plateaus lie below 0.0545, so the level condition accepts a fade that stops at 0.6 of
the echo's level. That is a gap of the rule; the edge of the tune has peaks 0.0545, 0.0542, 0.0516 (section 7).

## 4. Validation

Forecasts were written before each run (`forecast.md` in the raw folder) and scored there.

| check | result | command or file |
|---|---|---|
| (a) smooth data at D = 4, one parameter tuned, period 3.4455, γ = 0.374 | N = 160: p* = 1.1908283176707, Δ 3.4523, 3.4447, 3.4436, γ = 0.3782; N = 320: p* = 1.1908283119, Δ 3.4511, 3.4528, γ = 0.3797 | `near_null.py val g2_N160.jsonl`, `g2_N320.jsonl` |
| (b) the same at D = 12, period 2.3892 | N = 320: p* = 0.84045093, Δ 2.3797, 2.3929; N = 640: p* = 0.84045102, Δ 2.3789, 2.3929; γ not measurable (the black hole forms inside one step, so its mass is not finite) | `near_null.py val g10_N320.jsonl`, `g10_N640.jsonl` |
| (c) constraint residual at the program's order | orders 3.24, 3.61, 2.23 for N 40 to 320 (bar: 2) | `near_null.py cres` |
| (d) solution 1 free, 2 echoes at 0.5 % | N = 320: 4 zeros, fails (forecast); N = 640: 5 zeros, Δ 2.3892, 2.3891, 2.3954 (ok); N = 1280 ok | `near_null.py score` |
| (e) solution 2 free, 1 echo at 0.5 % | N = 320, 640 ok (2.9026, 2.9047; 2.9023, 2.9080); N = 1280 fails: leaves after one echo | `near_null.py score` |

The D = 4 and D = 12 tunes of (a) and (b) used the dispersal fraction 0.1, and their periods agree with the known ones
and the p* agree between grids to 10⁻⁷ and 10⁻⁸, so they are not lulls. Not rechecked at 0.001. **The first-departure
rule at N = 320 on the D = 12 Gaussian**: the scans over the wide range gave fades with no plateau (46 to 47 peaks, 8
min a run through the four stages), so the narrow range was run: 0.84045083 and 0.84045093 are fades, 0.84045103 and
0.84045123 collapses. The tune ends at 4.6×10⁻¹¹: the edge is p = 0.8404509398 (fade 5, collapse 6), the plateau peaks
are 0.0544, 0.0546, 0.0545 on both sides, and the periods are 2.2838 (the bump's own), 2.3800, 2.3964 and 2.3834 on the
fade side, 2.3800, 2.3967 and 2.3870 on the collapse side: three in a row within 0.5 % of 2.38919 (−0.38 %, +0.30 %,
−0.24 %). N = 640 was not run under the final rule (a run takes four times as long as at N = 320), so the agreement of
the grids is not tested here; the old rule's tunes had p* = 0.84045093 (N = 320) and 0.84045102 (N = 640), 1.1×10⁻⁷
apart (relative).

The mutations: `selftest --mutate=period|order|count|gamma`, `score --mutate=shift` and `cres --mutate=same` each exit
1.

## 5. Planted truth

`near_null.py selftest` runs the labels, the outcome counts and the γ fit on planted data with a known answer before any
real run, and `near_null_edge.py selftest` the rule of section 3 (T1 to T7).

## 6. Solution 1, scale family

$`\phi = (1 + p)\phi_s`$ is the direction of the data, so it excites the one growing mode directly. The edge by the rule
at F = 1.05, from the scans, fines and tunes of r1 and r2 (the runs: 79, 81 and 34, of which 25, 26 and 0 are
`no_plateau`, at large |p|):

| N | edge p (tune) | pair width | departure j | periods at the edge | ratio to the grid before |
|---|---|---|---|---|---|
| 320 | −4.04867242×10⁻⁵ | 5×10⁻¹³ | fade 3, collapse 4 | 2.3889, 2.3865 | |
| 640 | −9.90946×10⁻⁶ | 1.4×10⁻¹¹ | fade 4, collapse 5 | 2.3891, 2.3886, 2.3854 to 2.3858 | 4.09 |
| 1280 | −2.6354×10⁻⁶ | 9.5×10⁻¹⁰ | fade 4, collapse 5 | 2.3876, 2.3877, 2.3798 and 2.3927, 2.3836, 2.3925 | 3.76 |

- **Periods:** at least two in a row within 0.5 % of 2.38919 on every grid (at N = 320 the second is −0.11 %).
- **The edge goes to 0 as N⁻².** A fit of $`p^* = p_\infty + c N^{-2}`$ to two grids gives $`p_\infty`$ = +2.8×10⁻⁷
  (320, 640) and −2.1×10⁻⁷ (640, 1280), the two differing by 5×10⁻⁷, so the limit is 0 within that. Step 1 asked for |p|
  < 10⁻⁵: met at N = 640 and 1280, **not met at N = 320** (4.05×10⁻⁵). The ± is the difference between two
  extrapolations, not an enclosure.
- **The edge moves with F** (`near_null_edge.py factors`, gate 5 %, one-swing plateau):

| N | F = 1.03 | F = 1.05 | F = 1.10 | F = 1.25 |
|---|---|---|---|---|
| 320 | −3.3×10⁻⁵ .. −2.5×10⁻⁵ | −4.0487×10⁻⁵ | −7.5×10⁻⁵ .. −6.25×10⁻⁵ | none |
| 640 | −9.47×10⁻⁶ .. −8.64×10⁻⁶ | −9.9095×10⁻⁶ | −1.25×10⁻⁵ .. −1.11×10⁻⁵ | −5×10⁻⁵ .. −3.75×10⁻⁵ |
| 1280 | −2.16×10⁻⁶ .. −1.56×10⁻⁶ | −2.6354×10⁻⁶ | −6.9×10⁻⁶ .. −3.9×10⁻⁶ | none |

  So the edge is the p at which a peak ratio crosses 1/F on the way to the black hole. It is not the zero of an
  amplitude, which would not move with F. It stays below 10⁻⁴ for F ≤ 1.10 and falls with N, so the rule locates
  solution 1 to that offset.
- **Not monotone near the edge.** The tunes alternate between sides in pairs below the widths of the table.
- **Not the threshold of the first task:** its edges (−9.5×10⁻⁴ at N = 320, −6.2×10⁻⁴ at N = 640) hold one period of
  solution 1 and then deviate; they are edges of a later collapse and are kept in `near_null.csv` as that.

## 7. Controls on solution 1 with a fixed bump

The task: solution 1 plus a fixed bump, the overall scale tuned.

| bump | N | edge q | pair width | departure | periods | peaks at the edge |
|---|---|---|---|---|---|---|
| a, p₀ = 0.1 | 320 | 2.2734486×10⁻⁴ | 1.5×10⁻¹² | fade 3, collapse 4 | 2.502, 2.385 | 0.0545, 0.0542, 0.0516 |
| a, p₀ = 0.1 | 640 | 2.57915890×10⁻⁴ | 1.2×10⁻⁹ | fade 4, collapse 5 | 2.503, 2.387, 2.386 to 2.387 | 0.0545, 0.0544, 0.0535, 0.0508 to 0.0511 |
| b, p₀ = 0.1 | 320 | none: 41 of 41 black holes after one swing in q = ±0.02 | | | | too strong |
| b, one parameter (`s1:b:1`) | 320 | 2.1406×10⁻⁵ | 1×10⁻¹³ (not monotone below) | fade 3, collapse 4 | 2.3888, 2.3863 | 0.0545, 0.0542, 0.0516 |
| b, one parameter | 640 | 5.2501188×10⁻⁶ | 6×10⁻¹⁵ (tune alternates below 5×10⁻¹³) | fade 4, collapse 5 | 2.3890, 2.3884, 2.3863 | 0.0545, 0.0544, 0.0535, 0.051 |

- **Periods in a row within 0.5 % of 2.38919, after the bump's own first period of 2.50:** bump a at N = 640 two (−0.09
  % and −0.12 % to −0.09 %), at N = 320 one (−0.17 %). Bump b: two at N = 320 (−0.01 %, −0.11 %).
- **The edges of bump a on the two grids differ by 12.6 %** of their mean (the first task: 35 %). The N⁻² extrapolation
  gives q∞ = 2.68×10⁻⁴; an estimate from the departure swing gives 2.60×10⁻⁴ (not tested at N = 1280).
- **The N = 320 edges are crossings of 1/F:** at both, P₃/P₂ = 0.952 and 1/1.05 = 0.9524, and the peak of the swing
  after is the black hole's. At N = 640 the pair has P₄/P₃ = 0.950 on the fade side and 0.953 on the collapse side.
  Their F dependence, bump a: N = 320 at F = 1.03, 1.05, 1.10, 1.25: 2.28 to 2.5×10⁻⁴, 2.2734×10⁻⁴, 1.83 to 2.06×10⁻⁴,
  −7.5×10⁻⁴ to 0; N = 640: 2.580 to 2.586×10⁻⁴, 2.5792×10⁻⁴, 2.556 to 2.574×10⁻⁴, 1 to 2.5×10⁻⁴.
- **Periods against the bracket** (the task asked that one swing be added per factor 13.3 of the bracket): **not met**
  (section 9).
- The D = 12 Gaussian control passes the periods at N = 320 and is not run at N = 640 (section 4).

## 8. Solution 2: bump a and bump b

One parameter, p in units of S. Outcomes of the scans (`near_null_edges.csv` has all runs, with the tunes):

| spec | N | scan runs | fade | collapse | too few swings | no plateau |
|---|---|---|---|---|---|---|
| s2:a:0 | 320 | 29 | 19 | 3 | 7 | 0 |
| s2:a:0 | 640 | 29 | 20 | 3 | 6 | 0 |
| s2:a:1 | 320 | 37 | 0 | 0 | 37 | 0 |
| s2:a:1 | 640 | 26 | 0 | 0 | 26 | 0 |
| s2:b:1 | 320 | 37 | 0 | 0 | 37 | 0 |
| s2:b:0 | 320 | 41 | 0 | 1 | 40 | 0 |

Every run of `s2:a:1` has 3 peaks (two swings at 0.0775 and 0.0759, then a black hole with peak 0.89), so none can be
decided. Continuation 2 gave the same counts in the first task. Continuation 0 has the runs below.

| edge | N | p | pair width | departure | periods at the edge |
|---|---|---|---|---|---|
| A (bump a) | 320 | −0.040901779 | 1.5×10⁻¹¹ | fade 3, collapse 4 | 2.9069, 3.1943 |
| A | 640 | −0.040953817 | 1.5×10⁻¹¹ | fade 3, collapse 4 | 2.907, 3.19 to 3.198 |
| B (bump a) | 320 | −0.003928611007 | 1.7×10⁻¹² | fade 3, collapse 4 | 2.9027, 2.9263 |
| B | 640 | −0.000461511244 | 1.9×10⁻¹³ | fade 3, collapse 4 | 2.902, 2.90 to 2.906 |
| b | 320 | 9.11294010×10⁻⁷ | 4×10⁻¹⁹ | fade 3, collapse 4 | 2.9028, 2.8925 |
| b | 640 | 9.9908429×10⁻⁸ | 9×10⁻¹⁶ (not monotone below) | fade 3, collapse 4 | 2.9024, 2.8985 to 2.9040 |

- **The pass condition is not met.** Solution 2's period (2.90256, within 0.35 %) appears as the first period at every
  edge. The next is 3.19 at A and 2.89 to 2.93 at B and b, never 2.38919. No run has the sequence solution 2, solution
  1, solution 1 (`sequence_ok`).
- **Every edge moves with F and with the grid.** At A, N = 640: −0.04104 to −0.04096 (F = 1.03), −0.040954 (1.05),
  −0.0409 to −0.0407 (1.10), −0.04 to −0.038 (1.25). At B, N = 640: −4.4×10⁻⁴ to −2.2×10⁻⁴, −4.6×10⁻⁴, −1.3×10⁻³ to
  −6.7×10⁻⁴, −8×10⁻³ to −4×10⁻³. B moved by a factor 8.5 between N = 320 and 640, b by a factor 9.1. At A, P₃/P₂
  straddles 1/F. So the edges are crossings of the factor, as in section 7.
- **Every edge of bump a in the scans is in the table**, A and B on both grids. The scan of bump b at N = 320 has black
  holes with 1 to 3 peaks everywhere in
  |p| ≥ 10⁻⁵ except p = 0 (4 peaks), and the edge was found on the log-spaced runs `s2b0_N*_tiny*` between 10⁻⁷ and 10⁻⁶. Bump b at N = 640 has the same.
- **Why one parameter may not be enough** (*untested*): solution 2 has three growing modes, and a bump has one tunable
  amplitude, so an edge cancels one amplitude while the others grow by 52 and 380 per swing from their own offset. A
  pair of bumps with two tuned strengths would test it; it was not run.

## 9. Why the echo ends early

The tuned runs of solution 1 depart at swing 3 to 5, and those of solution 2 at 3 to 4, however close p is to the edge.

**The departure swing does not grow with the bracket.** For the scale family at solution 1 (F = 1.05), the mean
departure swing j of the stored runs by their relative distance |p − p*|/|p*| to the edge (`r6/facts.py`; the runs with
a side):

| log₁₀ relative distance | −9.5 to −8 | −8 to −6 | −6 to −4 | −4 to −2 | −2 to −0.5 | −0.5 to 0.5 |
|---|---|---|---|---|---|---|
| N = 320 | 3.00 (1 run) | 3.42 (19) | 3.00 (8) | 3.33 (9) | 3.83 (6) | 3.60 (10) |
| N = 640 | | 4.58 (19) | 4.56 (9) | 4.50 (8) | 4.50 (6) | 3.90 (10) |
| N = 1280 | | | 4.17 (6) | 4.08 (12) | 4.44 (9) | 4.29 (7) |

A growing mode of 13.3 per swing would add one swing per factor 13.3 (1.1 decades), eight swings over the 8 decades
covered at N = 640. It adds none. So the swing at which the rule decides is not set by the mode that the tuning cancels.

**What it is not** (same p unless noted; peaks within 2 %):

| test | result |
|---|---|
| base cone of 4000 nodes against 16000 (solution 1, N = 640) | 5 swings in both |
| initial node spacing k = 1, 2, 4 and 4001, 8001 nodes | 5 swings in all four |
| program variants: trig 1.1, ε = 0.1, 0.3, cfl 0.25, θ = 0.1, dp = 8 | 5 swings in all eight |
| base cone of 16000 nodes, solution 2, p = −0.04 and −0.001, N = 640 | continuation 0 still 4 peaks (fade at swing 3), continuation 1 still 3 peaks |
| solution 2, continuation 1 data cut at X R1, X = 1.0, 1.1, 1.2 and 1.5 (N = 640, p = −0.04) | 3 peaks (0.0775, 0.0759, 0.890) at all four; X ≥ 1.1 bit-identical, black hole at u = 0.58309; X = 1.0 at u = 0.5921; X = 0.85 and 0.7 (inside the ingoing ray) fade early |

- **The data outside R1 do not matter** (the cut test), **but the continuations are not the same data inside R1.** The
  base cones of continuations 0 and 1 differ there by about 10⁻⁷ of S at 4000 nodes. Three growing modes of 52, 380 and
  3500 per echo turn that into order 1 within three swings, which agrees with the runs of continuation 1 having 3 peaks.
  The statement of the first version of this note, that the continuation is moot, holds for the data outside R1 only.
- **Not found:** the cause of the end at swing 3 to 5 on solution 1. Float64 round-off (the tunes are not monotone at
  relative 10⁻⁹ to 10⁻¹¹) and the regridding by interpolation were not separated; a long-double kernel and a regrid-free
  run were not made (section 12).

## 10. The first task's scans of solution 2

The scans of the first task, under its outcome rules (section 3), are kept as they were. They are not edges of the rule
of this task: under the first-departure rule the scans of continuations 1 and 2 have no decided run (section 8), and
those of continuation 0 were not in its table.

One parameter, p in units of S. Scans at two grids and two continuations; the black-hole side near p = 0 was refined
with N = 640 runs.

| solution | bump | continuation | N | runs | black holes | dispersed | neither | changes of outcome |
|---|---|---|---|---|---|---|---|---|
| 2 | a | 1 | 320 | 57 | 57 | 0 | 0 | 0 |
| 2 | a | 1 | 640 | 21 | 21 | 0 | 0 | 0 |
| 2 | a | 2 | 320 | 45 | 45 | 0 | 0 | 0 |
| 2 | a | 2 | 640 | 21 | 21 | 0 | 0 | 0 |
| 2 | b | 1 | 320 | 61 | 51 | 0 | 10 | 0 |
| 2 | b | 1 | 640 | 21 | 21 | 0 | 0 | 0 |
| 2 | b | 2 | 320 | 61 | 51 | 0 | 10 | 0 |
| 2 | b | 2 | 640 | 21 | 21 | 0 | 0 | 0 |

Runs count the scan and the refining runs. A change is a neighbor pair of different outcomes among the runs ordered by
p.

- **No scan has a dispersed run.** Bump a on [−2, 2] (N = 320), [−0.2, 0.2], [−0.06, 0.06] and, at N = 640, [−0.06,
  0.02]: all black holes. Bump b on [−3, 3] (N = 320) and [−0.2, 0.2], N = 640 on [−0.1, 0.1]: black holes, apart from
  10 runs of the wide scan that end non-finite or at zero scale (neither outcome).
- **No sequence of periods.** The runs that ended as black holes near p = 0 have zeros that begin like solution 2's, but
  their periods do not follow with solution 1's; `summary` finds no run with the sequence 2, 1, 1 (`sequence_ok`) in
  any scan.
- **The black hole time varies smoothly.** At bump a, N = 640, the central time of the black hole rises from u = 0.581
  at p = −0.06 to 0.587 at p = 0.02, with no jump. The N = 320 scans include a pilot of 13 runs made before the cut rule
  (all black holes).


## 11. Commands and exit codes

Runs of this branch (dates in the raw folder's `forecast.md`). A mutation must exit 1.

| command | exit |
|---|---|
| `near_null_edge.py selftest` | 0 |
| `near_null_edge.py selftest --mutate=sign` | 1 |
| `near_null_edge.py selftest --mutate=factor` | 1 |
| `near_null_edge.py selftest --mutate=noplateau` | 1 |
| `near_null_edge.py selftest --mutate=last` | 1 |
| `near_null_edge.py selftest --mutate=nodrop` | 1 |
| `near_null_edge.py selftest --mutate=wide` | 1 |
| `near_null_edge.py selftest --mutate=nolevel` | 1 |
| `near_null_edge.py table near_null_edges.csv OUT.jsonl...` (`r6/mktable.sh`) | 0 |
| `near_null.py eqs` | 0 |
| `near_null.py eqs --mutate=ricci` | 1 |
| `near_null.py eqs --mutate=dr` | 1 |
| `near_null.py eqs --mutate=gr` | 1 |
| `near_null.py eqs --mutate=wave` | 1 |
| `near_null.py selftest` | 0 |
| `near_null.py selftest --mutate=period` | 1 |
| `near_null.py selftest --mutate=order` | 1 |
| `near_null.py selftest --mutate=count` | 1 |
| `near_null.py selftest --mutate=gamma` | 1 |
| `plot_near_null.py --check` | 0 |
| `plot_near_null.py --check --mutate=drop` | 1 |
| `plot_near_null.py --check --mutate=swap` | 1 |
| `check_csv_makers.py` | 0 |

No plot was added: `plot_near_null.py` and `near_null.csv` are not touched, and `near_null_edges.csv` is made by
`near_null_edge.py table`.

## 12. Not done

- The pass condition of solution 2: a period of solution 2 followed by two of solution 1 on both grids and both bumps.
- A pair of bumps with two tuned strengths on solution 2, to test whether a one-parameter family can reach solution 1
  through three growing modes (section 8).
- A long-double kernel, or a run without regridding, to separate round-off from interpolation (section 9). Rust code is
  not changed here.
- The D = 12 Gaussian under the final rule at N = 640 (section 4); N = 1280 for the fixed bump, where the estimate
  puts the edge near 2.60×10⁻⁴.
- The bump b fixed-bump control with a bump that does not collapse at once (the fixed p₀ = 0.1 collapses after one
  swing).
- The picture of the new edges, and the first task's `plot_near_null.py` was not touched.
- γ at D = 12: the program cannot measure the mass of a black hole that forms inside one step.

## 13. Discrepancies with earlier text

- The first version of this note said that continuations 1 and 2 give identical counts and that the continuation is
  moot. That is true of the data outside R1. Continuation 0 and continuation 1 differ inside R1 and give different
  outcomes at the same p (section 9); the first task left continuation 0 out of its table and its picture.
- Its thresholds for solution 1 (−9.5×10⁻⁴ and −6.2×10⁻⁴) are edges of a later collapse, not the threshold (section 3).
  Its reason for the failed control (little overlap of bump a with the mode) is not supported: bump a has an edge with
  solution-1 periods at q = 2.6×10⁻⁴ (section 7).
- Its section 6 says no scan of solution 2 changes outcome, which holds for its outcome rule. Under the first-departure
  rule continuation 0 has the edges A, B and b (section 8).
- The two coarse N = 640 pairs −0.225 .. −0.0005 and −0.0005 .. −5×10⁻⁵ of the fixed-bump scan vanish under the level
  condition (section 3); neither was quoted.
- Commit e7838fac9 has a 76-character title (the limit is 72); it was pushed and is not amended.
- The message that reported the two N = 640 pairs that vanish under the level condition was not confirmed as delivered
  (the send returned `started: false`); this section and section 3 are the record.

[^1]: D. Garfinkle, *Choptuik scaling in null coordinates*, Phys. Rev. D 51, 5558 (1995), gr-qc/9412008.
[^2]: D. S. Goldwirth and T. Piran, *Gravitational collapse of massless scalar field and cosmic censorship*, Phys. Rev. D
    36, 3575 (1987).
[^3]: E. Sorkin and Y. Oren, *On Choptuik's scaling in higher dimensions*, hep-th/0502034.
[^4]: J. Bland, B. Preston, M. Becker, G. Kunstatter and V. Husain, *Dimension-dependence of the critical exponent in
    spherically symmetric gravitational collapse*, gr-qc/0507088.
