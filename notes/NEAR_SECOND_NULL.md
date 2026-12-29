# NEAR_SECOND_NULL: does data near solution 2 end on solution 1? Outgoing null cones at D = 12 (#1331)

**Verdict (numerical evidence): not decided, and the family of data tried cannot decide it.** With one smooth bump added
to solution 2's data, every run on every grid collapses to a black hole, so there is no change of outcome to tune and no
sequence of periods to read. The same bumps added to solution 1 do not pass their control either. The pass condition of
the task (one change of outcome on both grids and for both bumps, then periods of solution 2, then two of solution 1
within 0.5 %) is **not met**.

- **Solution 2, bump a and bump b, two continuations, N = 320 and 640** (section 6): 0 changes of outcome in the 8 sets
  (bump × continuation × grid, 308 runs). Black holes everywhere; at N = 320 the wide scan of bump b also holds 10 runs
  that end non-finite or at zero scale (neither outcome).
- **Control on solution 1** (section 7): bump a has one change of outcome on each grid, but at different strengths (N =
  320 in (0.3, 0.4), N = 640 in (0.19, 0.25)), and the tuned runs on both sides do not hold two periods of solution 1.
  Bump b has no change in [−1.5, 1.5] on either grid.
- **An extra family, the whole cone scaled by 1 + p** (section 8), has one change of outcome near solution 1 on both
  grids, at strengths that differ between the grids (p* = −9.5e-4 at N = 320, −6.2e-4 at N = 640). Near solution 2 it
  has one change at N = 320 and one at N = 640, between −0.2 and −0.15 and between −0.9 and −0.85; the periods at both
  are not those of solution 2 or 1. This family was not in the task.
- **The program holds the periods of both solutions with no added data** (section 4): solution 1 for 3 echoes at
  N = 640, solution 2 for 1 echo at N = 320 and 640; solution 2 at N = 1280 leaves after one echo, cause not found.
- **A rule of mine was wrong and was changed** (section 3): a run that stops at the first lull of the field (the rule
  "dispersed") may collapse later. The dispersal fraction was lowered from 0.1 to 0.001 after the scans, and every
  dispersed run was redone. No result of solution 2's bump scans changes, since they contain no dispersed run.

Every number below is printed by `solver/matter/near_null.py` or `solver/matter/plot_near_null.py` from the raw folder
`I1331-nullcone-dh370` of the raw-data repository (commit 4634df1) (jsonl records, logs, the forecasts and the run
scripts). The table of runs is `solver/matter/data/near_null.csv`
(`python3 solver/matter/near_null.py table data/near_null.csv ...`, the command is in the script's header), the picture
`solver/matter/data/near_null.svg` (`python3 solver/matter/plot_near_null.py`).

## 1. What was asked

The echoing solution 2 at D = 12 has three growing modes (rates 1.3643, 2.0489, 2.8109; growth about 52, 380 and 3500
per echo). The polar-areal runs of NEAR_SECOND.md section 10 did not decide whether data near it, tuned in one
parameter, end on solution 1. A characteristic evolution has no outer boundary and no moving cut, which removes the
error that stopped those runs. The task: build one, validate it, run solution 1 and solution 2 on the first cone with no
added data, then add a small bump of strength p to solution 2's data and tune p.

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
not depend on the data outside the ingoing ray that leaves r = R at u = 0. A continuation outside R1 is physically moot
for the inner solution, and the runs agree: scans with continuation 1 and 2 give identical counts (section 6).

- **Equations checked symbolically against the covariant ones** (sympy): `python3 solver/matter/near_null.py eqs`.
  Mutations `--mutate=ricci|dr|gr|wave` must each exit 1 (exit codes in section 9).
- **Rust crate** `solver/matter/null_collapse/` (float64): nodes follow the ingoing rays (Lagrangian), a center node,
  RK4 in u, a 5-point $`\phi_r`$, Gauss–Legendre quadratures of the radial equations, sixth-order Kreiss–Oliger
  dissipation, an adaptive geometric grid (N nodes per e-fold of the scale, regridded by interpolation when half the
  points are gone), and a cut that drops the nodes beyond the ingoing ray. Time step: Courant number 0.5.
- **Data:** the cone of solution s ∈ {1, 2} at D = 12 from a stored state (`prof_s1.npz`, `prof_s2.npz`), tuned by
  $`\phi = \phi_s + S p\, h(r/R_1)`$. Bump a: $`h = e^{-(x/0.3)^2}`$; bump b: an even bump of width 0.2 at 0.6 (`BUMPS`
  in `near_null.py`). R1 = 0.460856 and S = 0.3613 for solution 1; R1 = 0.443410 and S = 0.4070 for solution 2. The
  scale family c is $`\phi = (1 + p)\phi_s`$. Continuations 1 and 2 extend the field to 1.2 R1 and 1.4 R1 with a smooth
  window.

## 3. Rules written before the first tuned run, and the one that changed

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

## 4. Validation

Forecasts were written before each run (`forecast.md` in the raw folder) and scored there.

| check | result | command or file |
|---|---|---|
| (a) smooth data at D = 4, one parameter tuned, period 3.4455, γ = 0.374 | N = 160: p* = 1.1908283176707, Δ 3.4523, 3.4447, 3.4436, γ = 0.3782; N = 320: p* = 1.1908283119, Δ 3.4511, 3.4528, γ = 0.3797 | `near_null.py val g2_N160.jsonl`, `g2_N320.jsonl` |
| (b) the same at D = 12, period 2.3892 | N = 320: p* = 0.84045093, Δ 2.3797, 2.3929; N = 640: p* = 0.84045102, Δ 2.3789, 2.3929; γ not measurable (the black hole forms inside one step, so its mass is not finite) | `near_null.py val g10_N320.jsonl`, `g10_N640.jsonl` |
| (c) constraint residual at the program's order | orders 3.24, 3.61, 2.23 for N 40 to 320 (bar: 2) | `near_null.py cres` |
| (d) solution 1 free, 2 echoes at 0.5 % | N = 320: 4 zeros, fails (forecast); N = 640: 5 zeros, Δ 2.3892, 2.3891, 2.3954 (ok); N = 1280 ok | `near_null.py score` |
| (e) solution 2 free, 1 echo at 0.5 % | N = 320, 640 ok (2.9026, 2.9047; 2.9023, 2.9080); N = 1280 fails: leaves after one echo | `near_null.py score` |

The D = 4 and D = 12 tunes of (a) and (b) used the dispersal fraction 0.1; their periods agree with the known ones and
the p* agree between grids to 1e-7, so they are not lulls. Not rechecked at 0.001.

The mutations: `selftest --mutate=period|order|count|gamma`, `score --mutate=shift` and `cres --mutate=same` each exit 1
(section 9). N = 1280 at solution 2 is a defect of the program or of its data at that resolution (the stored cone has
4000 nodes); the cause was not found and the larger scans stop at N = 640.

## 5. Planted truth

`near_null.py selftest` runs the labels, the outcome counts and the γ fit on planted data with a known answer before any
real run.

## 6. Solution 2: bump a and bump b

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

With these bumps the strength that would split collapse from dispersal lies beyond the ranges scanned, or does not exist
for the family. The overlap of a bump with the three growing modes is small (section 7).

## 7. Control on solution 1

Same bumps, same continuations. Solution 1 has one growing mode, so one parameter tuned should reach a threshold, with
the periods of solution 1 on the black-hole side.

| solution | bump | continuation | N | runs | black holes | dispersed | neither | changes of outcome |
|---|---|---|---|---|---|---|---|---|
| 1 | a | 1 | 320 | 31 | 19 | 12 | 0 | 1 |
| 1 | a | 1 | 640 | 70 | 46 | 24 | 0 | 1 |
| 1 | a | 2 | 320 | 19 | 19 | 0 | 0 | 0 |
| 1 | b | 1 | 320 | 31 | 31 | 0 | 0 | 0 |
| 1 | b | 1 | 640 | 16 | 16 | 0 | 0 | 0 |
| 1 | b | 2 | 320 | 31 | 31 | 0 | 0 | 0 |

- **Bump b:** all black holes in [−1.5, 1.5] on both grids (forecast: one change; missed).
- **Bump a:** the change of outcome is in (0.3, 0.4) at N = 320 and at p* = 0.2316 at N = 640 (the scan gave (0.19,
  0.25); the first tune, at 0.1, had stopped at 0.19112 on a lull). The tune at 0.001 on N = 640: black hole at p =
  0.2315988377, dispersed at 0.2316024317 (stopped at width 3.6e-6). The periods on both sides are 2.593, 2.342, 1.850,
  3.856 (black hole) and 2.593, 2.343, 1.848, 3.860 (dispersed): none within 0.5 % of solution 1's 2.3892.
- **Why it fails.** Bump a overlaps the growing mode little (*assumed*, not measured here), so the threshold sits at a
  large p, a 23 to 35 % change of the data that also excites the decaying modes, and the two grids put it at different
  p. A change that depends on the grid by that much is not resolved: the threshold is not a property of the data.

The control is not passed, so a negative result for solution 2 with the same bumps says little about solution 2.

## 8. Scale family (extra, not in the task)

$`\phi = (1 + p)\phi_s`$ is exactly the direction of the data, so near solution 1 it excites the growing mode strongly.

| solution | bump | continuation | N | runs | black holes | dispersed | neither | changes of outcome |
|---|---|---|---|---|---|---|---|---|
| 1 | c | 1 | 320 | 63 | 46 | 17 | 0 | 1 |
| 1 | c | 1 | 640 | 36 | 21 | 15 | 0 | 5 |
| 1 | c | 1 | 1280 | 1 | 1 | 0 | 0 | 0 |
| 2 | c | 1 | 320 | 37 | 19 | 16 | 2 | 1 |
| 2 | c | 1 | 640 | 40 | 37 | 3 | 0 | 1 |

- **Solution 1:** one change on both grids. N = 320: p* = −9.49668e-4, bracket 3.6e-13, the dispersed side at 0.001 too;
  periods on the black-hole side 2.382 (solution 1), 2.32, 1.63: one period within 0.5 %. N = 640 (at 0.001): p* =
  −6.1564e-4 to −6.1572e-4, stopped at width 8.5e-8, and the outcome alternates with p inside that width (5 changes of
  outcome in 2e-6 of p: round-off of the run, not a threshold structure); periods 2.385 (solution 1), 2.346 (1.8 % off),
  1.84, 3.80. The same tail 1.85, 3.86 follows the second period of bump a, so it belongs to the grid and not to the
  family. The same data at p = 0 hold 2.389, 2.389, 2.394 at N = 640. The thresholds of the two grids differ by 35 %.
  Bar (two periods of solution 1 within 0.5 %): not met.
- **Solution 2:** one change at N = 320 between p = −0.2 and −0.15 and one at N = 640 between −0.9 and −0.85, a factor 5
  apart; the black-hole side near p = −0.15 (N = 320) has zeros 0.12062, 0.562, 0.757, 0.7645 (periods 1.634, 6.5: not
  echoes), and at N = 640 the lull-edge tune gave 0.12073, 0.680, 0.8417, 0.8466, 0.8528 (periods 2.485, 7.0: not
  echoes). The scale 1 + p of 0.35 to 0.4 is not near solution 2, so these are not the experiment asked for.

## 9. Commands and exit codes

Runs of 2026-12-29 23:30 UTC on the final data (`run_checks.sh` in the raw folder). A mutation must exit 1.

| command | exit |
|---|---|
| `near_null.py eqs` | 0 |
| `near_null.py eqs --mutate=ricci` | 1 |
| `near_null.py eqs --mutate=dr` | 1 |
| `near_null.py eqs --mutate=gr` | 1 |
| `near_null.py eqs --mutate=wave` | 1 |
| `near_null.py score free_s1_N640.jsonl free_s2_N640.jsonl` | 0 |
| `near_null.py score --mutate=shift free_s1_N640.jsonl free_s2_N640.jsonl` | 1 |
| `near_null.py selftest` | 0 |
| `near_null.py selftest --mutate=period` | 1 |
| `near_null.py selftest --mutate=order` | 1 |
| `near_null.py selftest --mutate=count` | 1 |
| `near_null.py selftest --mutate=gamma` | 1 |
| `near_null.py cres DIR 40 80 160 320` | 0 |
| `near_null.py cres --mutate=same DIR 40 80 160 320` | 1 |
| `plot_near_null.py --check` | 0 |
| `plot_near_null.py --check --mutate=drop` | 1 |
| `plot_near_null.py --check --mutate=swap` | 1 |

`eqs` also compares the equations of section 2 with the covariant ones term by term; the mutations flip one sign: a term
of the Ricci formula behind R_ur (`ricci`), δ_r (`dr`), the $`\phi_r^2`$ term of $`g_r`$ (`gr`) or the wave operator
(`wave`).

## 10. Not done

- A threshold near solution 2 with a family whose data excite the growing modes (the three modes added one at a time, as
  in NEAR_SECOND.md section 9, rather than a bump).
- A finer grid for the control (N = 1280 at the scale family stopped at the old rule; the cone at N = 1280 for solution
  2 leaves after one echo).
- γ at D = 12: the program cannot measure the mass of a black hole that forms inside one step.
- The effect of the dispersal fraction on the D = 4 and D = 12 validation tunes.

## 11. Discrepancies with earlier notes

NEAR_SECOND.md section 10 reads that data near solution 2 hold one echo of theirs and then echo with solution 1's period
at the two smaller steps. The null-cone runs here do not show that: no bump scan has a run whose periods follow
solution 2 with solution 1. The earlier runs used a moving cut whose error that note says it did not control.

[^1]: D. Garfinkle, *Choptuik scaling in null coordinates*, Phys. Rev. D 51, 5558 (1995), gr-qc/9412008.
[^2]: D. S. Goldwirth and T. Piran, *Gravitational collapse of massless scalar field and cosmic censorship*, Phys. Rev. D
    36, 3575 (1987).
[^3]: E. Sorkin and Y. Oren, *On Choptuik's scaling in higher dimensions*, hep-th/0502034.
[^4]: J. Bland, B. Preston, M. Becker, G. Kunstatter and V. Husain, *Dimension-dependence of the critical exponent in
    spherically symmetric gravitational collapse*, gr-qc/0507088.
