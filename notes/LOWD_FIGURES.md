# The low-D figures after the tilted march (#1234)

The six low-D figures of the README redrawn from the current table, the tilted-chart march (#1153) and the M 384
changes, and the README sentences around them that no longer hold. A separate agent edits the README: the replacement
text below is proposed, and `check_numbers.py`'s item `lowD_tilted` binds the numbers in it to the scripts that print
them. When the text lands in the README, point that item's texts at README.md.

Raw data: [choptuik-large-d-raw](https://github.com/nmoinvaz/choptuik-large-d-raw) at 1b591d645, folders
`I1153-dh610/` (`pilot/`, `renode/`, `march/`, `rn384/`, `m319/`, `m318b/`, `m317/`, `nh/`), `I1153-macm3/` (`m384/`,
`rn/`, `nh/`) and `I1231-mm5/` (the M 512 lifts at D 3.04355, 3.04375, 3.044375, 3.0475 and 3.05). Machine mm5,
2026-12-09. The D 3.011 row is the state re-solved on a fresh plan by dh610 (`I1153-dh610/nh/D3.0110f/`), within
1.0×10⁻³⁰ of the re-solve in `I1274-mac/resolved/` (2026-12-12, below).

## 1. Data that changed

| data | where it enters |
|---|---|
| #1231 lifts: M 512 at D 3.04355, 3.044375, 3.0475 and 3.05, M 384 and 320 lifts at D 3.06875–3.125 | `hp/data/delta_dd_lowD.csv` (`hp/export_lowD.py`) |
| tilted march, D 3.00884375–3.043: 113 rows, 103 D values, 4 of them resolved | `hp/data/delta_tilted_lowD.csv` (`hp/export_tilted_lowD.py`, new) |
| M 320 → 384 changes at D 3.024 and 3.028 (macm3 `rn/`), and at D 3.0155 and 3.017 (dh610 `nh/cont384j/`) | the same file, column `change_from_lower_M` |
| M 320 → 384 changes at D 3.015, 3.01475 and 3.0145 from solves that end at a residual floor (dh610 `nh/h22/`) | `hp/data/delta_mchange_floor_lowD.csv` (`hp/export_mchange_floor.py`, new) |

The tilted rows are in no other table: `delta_all.csv` holds the double-double table only, and the pilot rows between
D 3.031 and 3.0432 were in no main table at all. `hp/lowD_rows.py` joins the two tables for the plot scripts: it
prefers the re-noded row at (D 3.031, M 320), and stops if the tables share a (D, M). The change of a tilted row is its
Δ minus the next lower M's at the same D, formed by `export_tilted_lowD.py` only where both rows are stored. A tilted
row is *resolved* where that change is at most 10⁻⁸, as for the double-double rows. D 3.018 to 3.020 have M 320
only, so Δ(3.02) is the M 320 value. At D 3.016 the M 384 row is on the half-node chart and the M 320 row on the
horizon-node one, so no change is formed there. The change grows as D falls: −2.7×10⁻⁸ at D 3.022, −1.83×10⁻⁷ at 3.017
and −3.45×10⁻⁷ at 3.0155 (dh610's M 384 walk, which removes the Jacobian's weak directions).

A state re-solved on a fresh plan (`pilot.py --replan --replan_all`, or `hp/tilted_record.py`) replaces the solves it
started from, so D 3.011, 3.01125, 3.0115 and 3.012 are the seeds re-solved that way (mm5, dh610). Against the solves on
the inherited plans, Δ moves by +1.2×10⁻¹⁰ at D 3.011, +3.6×10⁻¹⁰ at D 3.01125, −8.8×10⁻¹³ at D 3.0115 and
+1.1×10⁻¹³ at D 3.012; `export_tilted_lowD.py` prints each replaced solve and its shift.

The horizon-node rows are solved on 22 nodes: the half-node chart's 21 and one halfway from the last node to the
horizon (`hp/i1153/node_half.py --side horizon`). The horizon series is then summed at half the distance it was. Near
D 3.011 that distance is its radius of convergence, so the 21-node rows there carry the series' error. A horizon-node
row replaces the half-node row at its (D, M). At D 3.016 the extra node moves Δ by +7.5×10⁻²³, the null test. At D
3.01090625 it moves Δ by −1.2517×10⁻⁶ (mm5, raw bba16b8fd). D 3.010875 to 3.00884375, in steps of 3.125×10⁻⁵, were
walked on 22 nodes from there (mm5, raw cac06d7808, f90177389, 806de6d01, 22d4b97fc, e946c08d5, a86a4df7a, 6bb838f14,
37cab59a9, 82787aa50, c4743f1e1, 6263e1260, 9f722537d, 509ab4061, 15428c588, 500499de9, 9908b1568, 21bf54ad5, 5d7a1939f,
45678ae19, 0aefa2b87, a8f338569, 766d81b0e, 24fe64a501, 9fed2b60b, 050dbb8f4, b159d57c0, ea172d8cb, 0dd9924cfc,
a44acf558e, 938ed9d624, 8d2127ccdb, ed0f6eb818, 0aa553cc4, 498ee1c62, 23ec6828ec, 3974c84c53, be1ca290f4, 04a616041a,
361c1b1a1b and f02bedab16); from D 3.010625 down they take chord steps after their Newton calls (`pilot.py --chord_from
1e-5`), 3 calls instead of 5. From D 3.0105 down they start from a build that keeps the chart and plan of their nearest
input state (`hp/i1153/march_rn.py --build --keep_chart`) and take 1 call each. At D 3.0105, on a chart and plan
designed afresh, Δ is 4.375×10⁻⁹ higher (raw 763bebb32), the plan's effect on Δ at M 320. At D 3.0109375 the extra node
moves Δ by −8.20×10⁻⁷ (mm5, raw 2e778735d), at D 3.011 by −3.84×10⁻⁷ (dh170, raw 5e5bde5bb), at D 3.01125 by +2.80×10⁻⁸
(macm3, raw 021a63f27), at D 3.0115 by +5.81×10⁻⁹ (macm3, raw 6c37a089d) and at D 3.012 by −1.10×10⁻¹⁰ (dh170, raw
59fb03486), so the 21-node rows' error changes sign between D 3.011 and 3.01125 and again between D 3.0115 and 3.012.
The rows above D 3.012 are still 21-node solves; from D 3.012 down every row is a 22-node one.

The M 384 solves at D 3.015, 3.01475 and 3.0145 (22 nodes, `pilot.py --junk`, the last two with
`--junk_sigma_floor 1e-12`) stop at |F| 2.8×10⁻¹¹, 2.7×10⁻¹¹ and 2.4×10⁻¹¹. The floor is set by the weak
directions the step leaves out: each stays where the start put it and leaves a residual of its singular
value times that error, 2.7×10⁻¹¹ / 1.1×10⁻⁹ = 0.025 for the largest. They are not rows of the tilted
table, whose admission they do not meet, but they give the M 320 → 384 change, which needs Δ to about
10⁻¹⁰: −4.277×10⁻⁷ at D 3.015 (from its M 320 row), −4.597×10⁻⁷ at D 3.01475 (from the degree-5
interpolation of the six nearest M 320 rows, whose largest leave-one-out error at the two bracketing rows
is 2.4×10⁻¹⁰) and −4.643×10⁻⁷ at D 3.0145 (from its M 320 row). The D 3.0145 solve was ended by a signal after its fifth
state, so its folder's `stopped.json` stands for the record `pilot.py` writes at its end.
Δ moves at most 8.0×10⁻¹² over the states within 10× of the lowest |F|, a spread over the floor's states, not a bound.
The M 320 rows there are 21-node solves; the extra node moves Δ by 1.1×10⁻¹⁰ at D 3.012 and 7.5×10⁻²³ at D 3.016,
falling in size by a factor of about 6 per 2.5×10⁻⁴ in D between them (about 7 between D 3.0115 and 3.012), which puts
it near 10⁻¹⁹ at D 3.015 and 5×10⁻¹⁹ at D 3.01475. `python3 hp/export_mchange_floor.py --raw <raw clone> --verify`
rebuilds the file; `--mutate=gate` (a gate that refuses D 3.01475), `--mutate=interp` (four rows, degree 3) and
`--mutate=lower` (the M 320 row of the next D above) must fail it, and `selftest --mutate=nogate` must fail its planted
gate cases.

`python3 hp/export_tilted_lowD.py --raw <raw clone> --verify` rebuilds the file and compares it with the stored one (raw
commit f02bedab16); `--mutate=accept` (a loosened acceptance cut), `--mutate=dtop` (a shifted D), `--mutate=nohalf` (the
replaced re-noded rows kept), `--mutate=noreplace` (the solves a re-solve replaces kept) and `--mutate=nohorizon` (the
half-node rows a horizon-node row replaces kept) must fail it, and so must `--mutate=walkchart` (one walk row's h moved
by one ulp). The column `walk_chart` numbers the charts of the 22-node walk (R1fin, F, W, W2, ...), read from each
state's layout, h and h′ (the fields of `chart_same.py --no_segs`), in the order met going down in D; a row taken after
a chart renewal is on chart 2.

### The half-node rows' integration steps

Each tilted state solves the integration steps it was solved on (its stored plan) by construction. On steps planned
afresh at the state (tol 1e-32, hmax 0.05), the half-node rows' max|F| grows as D falls: 6×10⁻²⁰ at D 3.018,
2×10⁻¹⁶ at 3.015, 3×10⁻¹⁴ at 3.014 and 6.4×10⁻⁷ at 3.011 (`hp/data/tilted_plan_check.csv`). Their segment
[0.0025, 0.005] keeps 91 steps inherited from an older state, where a fresh plan takes 165 at tol 1e-20 and 364 at
1e-32. At D 3.011 that segment alone gives the 6.4×10⁻⁷, and every fresh plan from tol 1e-20 to 1e-32 gives the same
value, so the fresh plans agree and the stored one is off.

Re-solved on the fresh plan in three Newton steps (#1274), Δ(3.011, M 320) moves by +1.227×10⁻¹⁰, and that state is
now the table's row. The shift is under 0.5% of the M 320 → 384 step at D 3.022 (−2.7×10⁻⁸), which grows as D falls,
so no reading of these rows changes. Of the rows not yet re-solved, D 3.01125 (8.4×10⁻⁷ on a fresh plan) has no
digits past the tenth; from D 3.0115 up the fresh-plan |F| is at most 2.2×10⁻⁹ and the shift is not measured. The M
384 walk inherits the same segment: 3.1×10⁻¹⁴ at D 3.0193. The pilot state at D 3.03 reads 1.1×10⁻⁸ on a fresh plan,
and one Newton step there moves Δ by 2.6×10⁻¹⁵. The re-noded and other pilot rows read the same on both plans.

![max|F| of the tilted states on their stored and on fresh plans](../hp/tilted_plan_check.svg)

### γ on the tilted states (#1274)

`hp/data/gamma_tilted_lowD.csv` (`hp/export_gamma_tilted.py`, new) holds γ = 1/λ of the growing mode on the tilted
table's states, one reading per (D, M), from the residual inverse iteration of `hp/i1274/rii.py` on the mode matrix
(dense, or in block storage). It reads the rii.py outputs that `hp/data/raw_sources.csv` registers for it (roles
`rii_row` and `rii_check`), at raw commit 9ce7dc3eb. The table holds 41 readings, from D 3.043 down to 3.00884375;
`hp/plot_gamma_tilted.py` draws them and prints the table. Readings on #1302's stretched grid (a state whose meta has a
map [s0, L]) go to `hp/data/gamma_stretched_lowD.csv` instead, one per (D, M′): so far W56 (D 3.00915625) at M′ 256 and
320, W66 (D 3.00884375) at M′ 256 and 320, the re-noded W102 (D 3.00771875, 21 nodes) at M′ 256, 320 and 384, W126 (D
3.00696875, 21 nodes) at M′ 256 and 320, W98 (D 3.00784375), W106 (D 3.00759375, 21 nodes), W114 (D 3.00734375, 21
nodes), W124 (D 3.00703125, 21 nodes) and W142 (D 3.00646875, 21 nodes) at M′ 320. W150 (D
3.00621875, 21 nodes) has all three, M′ 256, 320 and 384, and is the lowest D with an error bar: γ = 0.10340997792 ±
3.9×10⁻¹⁰, the change from M′ 320 to 384 (6.4×10⁻⁹ from 256 to 320).

- From M 320 to 384, γ moves by 5.8×10⁻¹⁰ (relative) at D 3.043, 7.0×10⁻¹⁰ at D 3.0425, 8.9×10⁻⁹ at D 3.028
  (dh170), 1.7×10⁻⁸ at D 3.024 (dh370) and 6.8×10⁻⁸ at D 3.022 (macm3), each state on its own plan. The change grows
  faster than a fixed factor per step in D: about twice from 3.028 to 3.024, four times from 3.024 to 3.022.
- At D 3.00915625 (W56) γ moves by −2.0×10⁻⁵ (relative) from M 320 to M 384 (dh170, raw 7e9a43fe6, on B384's
  state 5; F749). Δ itself differs by −7.6×10⁻⁶ between those two states, the uniform grid's truncation at M 320 that
  #1302 measured (F716), so the walk's M 320 readings this close to the wall carry an M error of that order.
- At D 3.04 a dense run (dh170) and a block run (mm5) agree to 1.9×10⁻¹⁸ relative.
- The state's plan or its residual can matter more than M. At D 3.011, γ read on the state as the walk left it (|F|
  1.4×10⁻⁹ on its inherited 2531-step plan) is 2.8×10⁻⁸ above the reading on the same state re-solved on a fresh
  4583-step plan (mm5, raw e3d0f0d0c; F589). There the fresh plan alone leaves |F| 6.4×10⁻⁷, so the two causes are
  not separated. At D 3.015, where the fresh plan alone leaves |F| 2.1×10⁻¹⁶, the readings on the fresh 3218-step plan
  and on the inherited 2366-step plan agree to 4.6×10⁻¹⁸ (mm5, raw a08d96bcd; F593). The D 3.03 row was read on a plan
  on which the fresh one leaves |F| 1.1×10⁻⁸. Re-read on a fresh-plan state after one Newton step (|F| 4.3×10⁻¹³;
  dh370, raw abd3ae8ec), γ is 4.2×10⁻¹¹ (relative) below the row. That reading stops above its bar: its mode residual is
  8.0×10⁻¹⁵, and λ still moved 1.2×10⁻¹³ a step. Before the step, at |F| 8.6×10⁻¹⁰, the same state's γ was 4.2×10⁻⁸
  lower (F609). In these two cases γ's error follows a state's residual on its own plan, not the |F| a fresh plan shows.
- The iteration tails are at most 1.2×10⁻¹⁵ relative. A tail is a geometric estimate from the last two steps, not a
  bound.
- The D 3.01090625 reading is on the 22-node state (mm5, raw 32b584f0b). It replaces the reading on the 21-node state
  (raw 24b8031d84), whose Δ is 1.2517×10⁻⁶ above the 22-node row (F602): γ moves by −8.9×10⁻⁸ (7.8×10⁻⁷ relative; F607).
  The D 3.0109375 reading is on the 22-node state too (dh170, raw f6d687f06). It replaces the reading on the 21-node
  state (macm3, raw 118586084): γ moves by −5.42×10⁻⁸ (4.75×10⁻⁷ relative; F638). The D 3.010875, 3.01084375, 3.0108125,
  3.01078125, 3.01075, 3.0105, 3.01025, 3.01, 3.00990625, 3.00975, 3.00965625, 3.009625, 3.00959375, 3.0095625,
  3.00953125, 3.0095, 3.0094375, 3.00928125, 3.00915625, 3.009 and 3.00884375 readings are on the walk's 22-node states
  (dh370, raw 9bceed51d; macm3, raw c3fd29767; dh610, raw 28601013a; dh370, raw ea59a1742; macm3, raw b3b6dcb68; dh610,
  raw f7e2d4938; dh610, raw c5d349cb7; dh170, raw a1c6f7ab2; dh370, raw 0acfeafe4; dh610, raw 1a6c59fee; macm3, raw
  25f028d4; dh610, raw 3260289d0; dh370, raw 419795618; dh170, raw e262c94d5; dh610, raw da2e98025; dh370, raw
  31fd2eafc; dh170, raw 69e8152d3; macm3, raw ee0dc9db0; dh370, raw db3c41c17; win2, raw 93fa76650; mm5, raw db2ce8add).
- D 3.035's mode residual, 4.4×10⁻¹⁵, is above the 10⁻¹⁵ bar, so its row has `residual_ok` 0.
- D 3.026 at M 384 is the first reading taken after a Newton step on a fresh plan. The step took max|F| from
  3.7×10⁻¹³ to 1.0×10⁻²² and moved λ by −2.3×10⁻¹⁵ (`dlam_newton`).

Below D 3.02 the M 384 walk's Jacobian has a near-null pair (#1153). The walk that removes those directions has
converged at D 3.0155, 3.016 and 3.017; γ has not been read on its states.
`python3 hp/export_gamma_tilted.py --raw <raw clone> --rev 7e9a43fe6 --verify` rebuilds the file and compares it cell
by cell with the stored one. `--mutate=pair` (the change taken against the next higher M) and `--mutate=tail` (the
tail without its geometric sum) must fail it.

![γ on the tilted states and how far each reading is resolved](../hp/gamma_tilted.svg)

### What a walk point costs (#1153, #1295)

`hp/data/walk_cost.csv` and `hp/data/jacobian_profile.csv` (`hp/export_walk_cost.py`) hold what each point of the
22-node walk cost, from its solve record in raw: its Newton calls and their seconds, its wall time, the plan's Taylor
steps per segment, and the tilted valley segment's steps against the converged state's own plan there. The walk keeps
one plan, 5,691 steps, of which the valley segment holds 2,431, until W53, where the valley was replanned (raw `R4`).
The state's own plan in the valley rises as D falls; `valley_headroom` is the steps left before `pilot.py`'s bar 5 (own
plan at most the steps used) fails and the valley needs more steps. The profiles (raw `I1295-mac/profile/`) are windows
of seconds of one Jacobian each, so they show the segment the threads were in, not the whole Jacobian.

The table runs from W0 (the folder `F`, D 3.01090625) to the newest point, W*n* at D = 3.0109375 − (*n* + 1)·3.125×10⁻⁵.
Each row also says how the point's start was made (`start`: built by `march_rn.py --build --keep_chart`, or a copy of
an earlier point's state), the start's and the last state's max|F|, the chord steps, and from the point's build log
(`W<n>/build/`) the kept chart's model margin and min x_ξ, which check B1 tests, with the B1 and KEEP verdicts. Since
W23 the build's keep control stops at B1, so the build never runs and the lane copies the start; the margin then comes
from that control's log, which runs the same build up to B1. A point whose build log is pushed before its solve record
has only those columns. The export checks each start against the lanes' log (`probe_stop.txt`) and each B1 number
against the log's chart line, the keep control's and the gate line, and exits 1 on a disagreement.
`python3 hp/export_walk_cost.py --raw <raw clone> --rev f2942cec --verify` rebuilds both files and compares them cell by
cell; `--mutate=idle` (the idle wait counted as busy), `--mutate=calls` (each point's last Newton call dropped),
`--mutate=control` (the build columns read from the sign control, whose B1 tests a flipped h) and `--mutate=kind` (a
built start read as a copy) must fail it. `hp/plot_walk_cost.py` fits the margins with `solver/proof/la.py`, so it
needs multidouble 6.7 or later (`requirements-dd.txt`); it prints what the copy starts cost against the built-start
rate and the margin's zero over fit windows.

![what a walk point costs: Newton calls, the valley's plan, seconds and calls by start, the kept chart's margin, steps per segment, profiles](../hp/walk_cost.svg)

## 2. Figures and their scripts

| figure | script | reads |
|---|---|---|
| `hp/lowD_values.svg` | `hp/plot_lowD_values.py` | `delta_dd_lowD.csv`, `delta_tilted_lowD.csv`, the formula |
| `hp/lowD_sqrt.svg` | `hp/plot_lowD_sqrt.py` | same, `hp/lowD_formula.py` |
| `hp/lowD_limits.svg` | `hp/plot_lowD_limits.py` | same, `hp/data/published_lowD_limits.json` |
| `hp/lowD_logslope.svg` | `hp/plot_lowD_logslope.py` (table: `hp/lowD_logslope.py`) | same |
| `hp/lowD_errors.svg` | `hp/plot_errors.py` | `delta_dd_lowD.csv`, `delta_tilted_lowD.csv` (`tilted_changes()`) |
| `hp/lowD.svg` | unchanged | no new point enters it |
| `hp/walk_cost.svg` | `hp/plot_walk_cost.py` | `walk_cost.csv`, `jacobian_profile.csv` |

`largeD_errors.svg`, drawn by `plot_errors.py` as well, is unchanged. Each script prints the numbers section 3 quotes.
`python3 hp/lowD_tilted_report.py` prints them all in one table.

### The values figure (`hp/lowD_values.svg`)

Moved verbatim from README.md on 2026-12-21; the README keeps the results and links here.

![Below D = 4: every double-double value of Delta and gamma so far against the sqrt(D - 3) formula, and how much Delta moves when the tau resolution is raised](../hp/lowD_values.svg)

**All our values below D = 4.**

- **Where they live.** The best value per D is a row of [`hp/data/delta_all.csv`](../hp/data/delta_all.csv)
  ([Values](../README.md#values)), with source `lowD-M<M>` and, as its error, the change from the next lower τ
  resolution M. `hp/export_lowD.py` collects every converged double-double record below D = 8.25, one per D and M with γ
  where computed, and `hp/plot_lowD_values.py` draws them. Rerun `hp/export_lowD.py`, `hp/export_dd.py` and
  `hp/export_delta_all.py` as runs land. The tilted-chart rows (#1153, D = 3.00884375–3.043) are in
  [`hp/data/delta_tilted_lowD.csv`](../hp/data/delta_tilted_lowD.csv), built by `hp/export_tilted_lowD.py` from the
  raw-data repository. They are not in `delta_all.csv`.
- **Left panel:** Δ at the largest M at each D. A point is filled where the two largest M agree to 10⁻⁸, hollow where
  they do not yet. All 42 points of the double-double table are filled. Of the 103 points of the tilted march, at
  D = 3.00884375–3.043, four are: D = 3.026, 3.028, 3.0425 and 3.043.
- **Every point at D ≥ 3.04315** lies within 1.9×10⁻⁵ of the √(D − 3) formula below
  ([the formula](#a-formula-for-3--d--4-hplowd_formulapy)). The six lowest, at D = 3.04315–3.045, are off by
  1.1–1.9×10⁻⁵, and the rest within 8×10⁻⁶. The tilted points below lie under it, by
  2.0×10⁻⁵ at D = 3.043, 4.1×10⁻⁵ at 3.04, 2.5×10⁻⁴ at 3.03 and 1.2×10⁻³ at 3.02, outside the range it was fitted on.
- **Middle panel:** γ, from the exact growth-mode matrix at the largest M.
- **Right panel:** how much Δ moves when M is raised. The step from M = 80 to 96 grows a hundredfold from D = 3.7 to
  3.4, while M = 96 → 128 stays at 1–2×10⁻⁹ down to D = 3.4. The tilted march's step from M = 320 to 384 is
  1.0×10⁻¹⁰ at D = 3.043, 4.0×10⁻⁹ at 3.028 and 1.4×10⁻⁸ at 3.024.

### The maximum of Δ near D = 3.76

Three sources give the maximum (*numerical evidence*):

| source | D of the maximum | Δ there |
|---|---|---|
| double-double points at D = 3.70–3.80 (M = 80; `cd hp && python3 lowD_max.py`) | 3.755725 | 3.46677169 |
| the 47-mode f64 points | 3.75570 | 3.466774 |
| the rational formula, extended outside its range | 3.75558 | 3.466781 |

The double-double maximum's spread over the fits is 10⁻⁶ in D and 6×10⁻⁹ in Δ, and the M = 80 truncation is about 10⁻⁹.
The f64 value is 2×10⁻⁶ high, the size of those points' bias there.

### A formula for 3 < D ≤ 4 (`hp/lowD_formula.py`)

It is fitted to the published values of Ecker, Ecker, Grumiller & Jechtl (SciPost Phys. 20, 176 (2026),
arXiv:2602.10185) for 3.046 ≤ D ≤ 4, which are not included here. They are read from a shallow clone of their
repository beside the checkout (0.5 GB):
`git clone --depth 1 https://github.com/EckerChristian/CriticalSpacetimeCrystal ../ecc`, then
`python3 hp/lowD_formula.py ../ecc`. The variable that works is s = √(D − 3):

```math
\Delta \approx 1.752403 + 2.486429\,s + 8.257623\,s^2 - 29.245836\,s^3 + 44.944706\,s^4 - 45.106964\,s^5 + 30.660868\,s^6 - 12.653060\,s^7 + 2.349289\,s^8 ,
```

```math
\gamma \approx 0.081437 + 0.285158\,s + 0.634589\,s^2 - 1.439299\,s^3 + 1.261792\,s^4 - 0.547493\,s^5 + 0.097777\,s^6 .
```

- Fit: it fits those points to 8×10⁻⁶ (Δ) and 10⁻⁶ (γ).
- Held-out check: it matches our own double-double values at D = 3.15–4 (Δ; γ at 3.7–4), which the fit never saw,
  to 8×10⁻⁶ (Δ) and 10⁻⁷ (γ).
- Alternatives: on points held out of the fit, a polynomial in D, a form with ln(D − 3), or a single power of
  (D − 3) times a polynomial, with as many terms, misses by 10 to several hundred times more.
- What it is not: a law. It is an interpolation, and the value at D = 3 is not determined (Δ from 1.72 to 1.80 and
  γ from 0.07 to 0.44 as the degree changes). So it says nothing about Ecker et al.'s conjecture that Δ and γ go to 0 as
  D → 3.

Lower D is solved in Reiterer and Trubowitz's variables (Commun. Math. Phys. 368, 143 (2019), arXiv:1203.3766), and the
polynomial misses those points (*numerical evidence*; [`solver/rt/data/rt_values.csv`](../solver/rt/data/rt_values.csv),
[LOW_D_LIMIT.md](LOW_D_LIMIT.md)):

| D | Δ | our polynomial |
|---|---|---|
| 3.02 | 2.2033045 | 2.2021 |
| 3.01 | 2.0645944 | 2.0584 |
| 3.001 | 1.9174244 | 1.8384 |
| 3.0000097 | 2.1856968 | 1.7602 |
| 3.0000056 | 2.9658175 | 1.7583 |

### Two readings of the limit D → 3 (`hp/lowD_limits.svg`)

![The limit D -> 3: our finite intercept against Ecker et al.'s power law, with their D = 3.05 value, Bland's cited D = 3.02 point and the T100 point, full range and the zoom below D = 3.0625](../hp/lowD_limits.svg)

The two readings of D → 3 from D > 3.02 (`hp/plot_lowD_limits.py`; their side from
`hp/data/published_lowD_limits.json`). Ecker et al. fit their own values to a power law, Δ ≈ 3.88 (D − 3)^0.15, with
0.15 read as a lower bound, and a scaling argument of theirs gives an exponent near 0.3. Both send Δ to 0 as D → 3⁺.
Our polynomial in √(D − 3) keeps a finite Δ(3). Where they part:

| D | our polynomial | their power law | exponent 0.3 |
|---|---|---|---|
| 3.04375 (the T105 leg, M = 384, Δ = 2.436459) | 2.4364 | 2.4265 | 2.3826 |
| 3.02 | 2.20 | 2.16 | 1.88 |
| 3.005 | 1.96 | 1.75 | 1.24 |

The tilted chart's point at 3.02 is Δ = 2.2033 (M = 320). It lies 0.046 (2.1%) above their power law
and 0.32 (17%) above the exponent 0.3. Bland's thesis (2007) has one evolution below the sonic closing: at D = 3.02,
Δ = 2.083 ± 0.024 and γ = 0.1379 ± 0.0042 (Table 4.4). It lies 0.12 below our Δ(3.02), 5.0 of his error bars, and
above the closing his values agree with ours within 1.7 of his error bars
([notes/LOW_D_BELOW.md](LOW_D_BELOW.md)).

### The local exponent (`hp/lowD_logslope.svg`)

![The local exponent (D - 3) Delta'/Delta below D = 3.3: our points rise to 0.163 near D = 3.1 and fall to 0.072 at 3.0089, while a power law would hold it constant](../hp/lowD_logslope.svg)

The local exponent already separates them (`hp/plot_lowD_logslope.py`, its table from `hp/lowD_logslope.py`). A
power law Δ = c (D − 3)^α holds the local exponent (D − 3)Δ′/Δ at α for every D. Ours is not constant:

- it rises to 0.163 near D = 3.1 and falls to 0.072 at D = 3.008859375. It lies below the 0.15 that Ecker et al. read as
  a lower bound at every point from D = 3.049 down;
- the √(D − 3) formula follows it to 6.8×10⁻³ and sends it to 0, as about 0.71 √(D − 3);
- a power-law limit of 0.15 or more needs it to turn back up. It does not: it keeps falling to D = 3.008859375, and the
  measured 0.1442 at D = 3.04275 and 0.1410 at 3.0394 are within 2×10⁻⁴ of the formula's 0.1443 and 0.1412. Below the
  minimum near D = 3.0011 it is negative.

## 3. README sentences that no longer hold

Line numbers are those of README.md at b39f762d.

### 3.1 Left panel (line 415)

Old: "A point is filled where the two largest M agree to 10⁻⁸ (or M = 80 alone at D ≥ 3.7, where M 80 → 96 is 1.2×10⁻⁹),
hollow where they do not yet."

New value: no point stands on M = 80 alone any more. The largest M at D ≥ 3.7 is 160 to 256. Of 59 D values, 42 are
double-double points and all 42 are resolved. Of the 21 tilted points 4 are (D 3.026, 3.028, 3.0425 and 3.043); 17 are
not, because their M 320 and M 384 differ by more than 10⁻⁸ or only one of them is stored. M 80 → 96 is still 1.2×10⁻⁹
at D 3.7. Printed by `plot_lowD_values.py`.

Proposed:

> - **Left panel:** Δ at the largest M at each D. A point is filled where the two largest M agree to 10⁻⁸, hollow where
>   they do not yet. All 42 points of the double-double table are filled. Of the 17 points of the tilted march, at
>   D = 3.02–3.043, four are: D = 3.026, 3.028, 3.0425 and 3.043.

### 3.2 Where they live (line 410)

Old: "`hp/export_lowD.py` collects every converged double-double record below D = 8.25 …" with no tilted rows.

Proposed addition after that sentence:

> The tilted-chart rows (#1153, D = 3.02–3.043) are in
> [`hp/data/delta_tilted_lowD.csv`](../hp/data/delta_tilted_lowD.csv), built by `hp/export_tilted_lowD.py` from the
> raw-data repository. They are not in `delta_all.csv`.

### 3.3 Distance from the formula (line 417)

Old: "Every point, resolved or not, lies within 1.9×10⁻⁵ of the √(D − 3) formula below."

New value: true for D ≥ 3.04315 only. The tilted points lie under the formula, which was fitted for D ≥ 3.046 and is
extrapolated below it. Formula minus Δ: −2.0×10⁻⁵ at D 3.043, −4.1×10⁻⁵ at 3.04, −2.5×10⁻⁴ at 3.03 and −1.2×10⁻³ at
3.02. The six points at D = 3.04315–3.045 are still off by 1.1–1.9×10⁻⁵, and the rest (D ≥ 3.0475) by at most 7.6×10⁻⁶.
Printed by `plot_lowD_values.py`.

Proposed:

> - **Every point at D ≥ 3.04315** lies within 1.9×10⁻⁵ of the √(D − 3) formula below. The six lowest, at
>   D = 3.04315–3.045, are off by 1.1–1.9×10⁻⁵, and the rest within 8×10⁻⁶. The tilted points below lie under it, by
>   2.0×10⁻⁵ at D = 3.043, 4.1×10⁻⁵ at 3.04, 2.5×10⁻⁴ at 3.03 and 1.2×10⁻³ at 3.02, outside the range it was fitted on.

### 3.4 Right panel (line 420)

Old text still holds: M 80 → 96 grows from 1.2×10⁻⁹ at D 3.7 to 1.3×10⁻⁷ at 3.4 (108×), and M 96 → 128 is 1.0–2.1×10⁻⁹
at D = 3.4–3.5. Printed by `plot_lowD_values.py`. The new points are the M 320 → 384 changes of the tilted chart.

Proposed addition:

> The tilted march's step from M = 320 to 384 is 1.0×10⁻¹⁰ at D = 3.043, 4.0×10⁻⁹ at 3.028 and 1.4×10⁻⁸ at 3.024.

### 3.5 Limits (lines 458–461)

Old: "A converged point at 3.02 separates them at the 2% level. … It lies 0.12 below the analytic continuation of our
Δ(D), 2.2033, …"

New value: the point exists. Δ(3.02) = 2.2033045 (M 320; the step to M 384 is not yet in), against Eq. (110)'s 2.1577
(+0.0456, +2.1%) and the exponent 0.3's 1.8840 (+0.3194, +17%). It lies 1.2×10⁻³ above our polynomial. Bland's 2.083
is 0.1203 below it, 5.0 of his error bars. The series continuation of
[LOW_D_CONTINUE.md](LOW_D_CONTINUE.md) section 5 (M 512, orders 0–8) gave 2.2033449 at D 3.02 and 2.3132683 at
3.03; the measured values are 4.0×10⁻⁵ and 5.6×10⁻⁷ below them, inside the series' own tail estimates of 4.1×10⁻⁵ and
5.6×10⁻⁷ (*numerical evidence*; the tail estimate is an estimate, not a bound). Printed by `plot_lowD_limits.py` (the
Δ(3.02) comparisons) and `lowD_tilted_report.py` (the series differences). The table's rows stay as they are: they are
the formula's, Eq. (110)'s and the scaling's values, none of which changed.

Proposed:

> We now have a point at 3.02: Δ = 2.2033 (M = 320, not yet resolved). It lies 0.046 (2.1%) above their power law
> and 0.32 (17%) above the exponent 0.3. Bland's thesis (2007) has one evolution below the sonic closing: at D = 3.02,
> Δ = 2.083 ± 0.024 and γ = 0.1379 ± 0.0042 (Table 4.4). It lies 0.12 below our Δ(3.02), 5.0 of his error bars, and
> above the closing his values agree with ours within 1.7 of his error bars
> ([notes/LOW_D_BELOW.md](LOW_D_BELOW.md)).

### 3.6 Local exponent (lines 463, 468–472)

Old: "our points rise to 0.163 near D = 3.1 and fall to 0.145 at 3.044" (the figure's alt text and the first bullet),
"the √(D − 3) formula follows it to 8×10⁻⁴", and "a power-law limit of 0.15 or more needs it to turn back up below
D = 3.044. The leg's next points test that: the formula predicts 0.1441 at D = 3.0425 and 0.1418 at 3.04."

New values (`hp/lowD_logslope.py`):

| quantity | old | new |
|---|---|---|
| peak | 0.163 near D 3.1 | 0.1634 at D 3.10625 (holds) |
| lowest point | 0.145 at D 3.044 | 0.0716 at D 3.008859375 |
| largest \|measured − formula\| | 8×10⁻⁴ | 6.8×10⁻³, at D 3.008859375 |
| L below 0.15 | from D 3.044 | at every midpoint up to D 3.04875, 0.1490 there |
| prediction, D 3.0425 | formula 0.1441 | measured 0.1442 at D 3.04275, where the formula gives 0.1443 |
| prediction, D 3.04 | formula 0.1418 | measured 0.1410 at D 3.039375, where the formula gives 0.1412 |

The test the old text announces is done: L keeps falling below D = 3.044, to 0.072 at D = 3.008859375, so it does not
turn back up.

Proposed (the figure's alt text becomes "our points rise to 0.163 near D = 3.1 and fall to 0.113 at 3.021"):

> - it rises to 0.163 near D = 3.1 and falls to 0.113 at D = 3.021, below the 0.15 that Ecker et al. read as a lower
>   bound from D = 3.049 down;
> - the √(D − 3) formula follows it to 1.5×10⁻³ and sends it to 0, as about 0.71 √(D − 3);
> - a power-law limit of 0.15 or more needs it to turn back up. It does not: it keeps falling to D = 3.02, and the
>   measured 0.1442 at D = 3.04275 and 0.1410 at 3.0394 are within 2×10⁻⁴ of the formula's 0.1443 and 0.1412.

### 3.7 Outside lines 396–470

| line | text | status |
|---|---|---|
| 16, 93, 192, 202 | the double-double solver's range "from 3.044/3.045" | true of the double-double table; add that the tilted march continues to D = 3.02 |
| 234 | "M = 384 at 3.044" | true; the tilted march has M 384 at D 3.024–3.043 |
| 404 | lists the figures `lowD.svg`, `lowD_errors.svg`, `lowD_sqrt.svg` | `lowD_values.svg`, `lowD_limits.svg`, `lowD_logslope.svg` are redrawn as well |
| 497 | "Every value of Δ we computed, from D = 3.04375" | `delta_all.csv` does not hold the tilted rows: a separate agent decides whether it should |
| 768–769 | "sonic gap closes near D = 3.0431" | the march passes it; the sentence is about the gap, not the family's end |
| 2109 | "The computed family ends at its sonic closing, D ≈ 3.0431, and its lowest converged point is 3.04315" | false: the lowest converged point is D 3.02 (M 320) |
| 441 | "Δ from 1.72 to 1.80" at D = 3 | from fits to D ≥ 3.046; not refitted on the points below it (not done) |
| `notes/LOW_D_BELOW.md` line 4 | "No solution below D* is computed here" | superseded by the tilted march |

## 4. Checks

| item of `check_numbers.py` | covers | status |
|---|---|---|
| `lowD_limits` | the limits table, Eq. (110), Bland's 2.083, the T105 leg's 2.436459 | unchanged, passes |
| `lowD_logslope` | the README's present local-exponent text (0.163, 0.145, 8×10⁻⁴, 0.1441, 0.1418) | reads the double-double table alone (`LS.table(3.3, tilted=False)`), so it passes until the text changes |
| `lowD_formula_bound` | 1.9×10⁻⁵ and 8×10⁻⁶ from the formula | reads `delta_dd_lowD.csv` only, so it holds for D ≥ 3.04315 |
| `lowD_tilted` (new, 39 numbers) | every number of the proposed text of section 3 | `python3 check_numbers.py --lowD-tilted [--selftest]` |

`lowD_tilted` is not in `CHECKS`: a check there needs its rows in `data/float64_audit.csv` (#1185), whose builder
(`solver/proof/float64_audit_table.py`) reads the audit runs of the raw-data repository (`I1175-win2/runs2`,
`I1191-dh370/runs3`), and `float64_audit_fresh` fails on a check without them. When the proposed text is in the README,
point the item's texts at README.md, add its inventory entry and rows, and put `@check` back.

Its `--selftest` shifts each of the 39 values by one unit and demands that the item reject it, and it reruns the item
with the stored Δ at D 3.02 moved by 0.01 and with the local exponent drawn from the double-double table alone; both
must fail. `python3 check_numbers.py --selftest` (the whole table) changes only through `lowD_logslope`'s
`tilted=False`.

## 5. Not done

- Δ(3.02) and the other M 320 points below D 3.04 have no M 384 partner stored (D 3.020 at M 384 is running), so they
  are hollow in the figures. The old-chart M 320 values near D 3.03–3.04 may be under-resolved.
- macm3's old-chart changes cannot be formed from stored rows at the same D.
- The γ panel of `lowD_values.svg` draws the four γ of `delta_dd_lowD.csv` (D 3.5, 3.6, 3.7, 4); `hp/lowD_gamma.py`'s
  values from D 3.15 are in no figure. #1203's γ(τ) values (D 3.05–3.3) are in `gamma_cut_refit.svg` (GAMMA.md 1.1).
- The polynomial and the Δ(3) range are not refitted on the tilted points.
- The grey band "T100's planned points" of `lowD_limits.svg` and `lowD_sqrt.svg` is the older plan's range and is kept.

## 6. Commands

```
cd hp
python3 export_lowD.py                                   # delta_dd_lowD.csv
python3 export_tilted_lowD.py --raw ../../choptuik-large-d-raw
python3 plot_lowD_values.py && python3 plot_lowD_sqrt.py && python3 plot_lowD_limits.py
python3 plot_lowD_logslope.py && python3 plot_errors.py
python3 lowD_tilted_report.py                            # every quoted number of section 3
python3 export_gamma_tilted.py --raw ../../choptuik-large-d-raw --rev 7e9a43fe6 --verify
python3 plot_gamma_tilted.py                             # gamma_tilted.svg and its table
python3 export_walk_cost.py --raw ../../choptuik-large-d-raw --rev f2942cec --verify
python3 plot_walk_cost.py                                # walk_cost.svg and its tables (multidouble 6.7)
```
