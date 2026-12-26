# #1326: solution 6 at every D from 46 to infinity, one polynomial

## Verdict

Solution 6's period is one polynomial in 1/(D - 2) for every D from 46 to infinity. It goes through 20 solves of the
center series; the largest step of a node in M or J is 3.1e-10 and the held-out D are met to 3.7e-14 (both from
`six_poly.py --check`; numerical evidence, not a bound). Below D 46 there are series solves down to D 11, which are
not part of the polynomial; their steps in M and J stay below 1e-6.

Branch `wip/i1326-six`, base `b68b7cefe` (wip/i1326-series-low). Raw output: folder `I1326-six-macm3` of the raw-data
repository, at `655821f92`. t5 took the rows down to D 11 during the run.

## Rows below D 46

From `nodes_six.csv`; "none" means no second M.

| D | Delta | M | J | a | M step | J step |
|---|---|---|---|---|---|---|
| 42 | 2.00763971252651 | 41 | 290 | 0.03 | none | 6.0e-14 |
| 40 | 2.05211713552063 | 49 | 290 | 0.03 | 4.0e-09 | 8.0e-13 |
| 38 | 2.10168773530784 | 41 | 290 | 0.03 | none | 1.2e-10 |
| 34 | 2.22010749434609 | 49 | 250 | 0.052 | 1.6e-08 | 1.4e-15 |
| 31 | 2.33130597743963 | 49 | 250 | 0.052 | 3.9e-08 | 5.0e-11 |
| 28 | 2.46952226049656 | 41 | 290 | 0.054 | none | 3.9e-12 |
| 26 | 2.58201791394725 | 49 | 290 | 0.056 | 2.2e-07 | 1.9e-10 |
| 24 | 2.71636152933670 | 49 | 330 | 0.058 | none | 3.5e-11 |
| 22 | 2.87964652199343 | 57 | 370 | 0.06 | 1.9e-09 | 5.3e-10 |
| 20 | 3.08239958287757 | 57 | 450 | 0.062 | 8.1e-09 | 2.4e-10 |
| 19 | 3.20334532082207 | 57 | 490 | 0.063 | 1.8e-08 | 6.5e-10 |
| 18 | 3.34092498474880 | 57 | 570 | 0.064 | 4.0e-08 | 1.5e-10 |
| 17 | 3.49881489455197 | 57 | 610 | 0.065 | 9.4e-08 | 7.4e-10 |
| 16 | 3.68184967474529 | 57 | 730 | 0.066 | 2.3e-07 | 3.3e-10 |
| 15 | 3.89651143808260 | 65 | 890 | 0.067 | 6.1e-11 | 6.0e-11 |
| 14 | 4.15168611617737 | 65 | 1090 | 0.069 | 3.5e-10 | 2.7e-10 |
| 13 | 4.45987134973088 | 65 | 1490 | 0.075 | 9.1e-09 | 2.9e-09 |
| 12 | 4.83917884165900 | 65 | 2090 | 0.075 | 1.2e-07 | 1.6e-09 |
| 11 | 5.31680007799426 | 73 | 2930 | 0.075 | 2.1e-08 | 4.1e-08 |

## Commits

```
95e000078 series: add one solve of solution 6 by ladder_newton_n
208713e9c series: walk solution 6 down to D 45 at M 17
da643b527 series: solve solution 6 at its nodes with an M step and a J step
f7362cb9a series: check the polynomial of solution 6 through its nodes
8934474d7 series: solve solution 6 at its 20 nodes and 3 held-out D
a0f082b08 series: complete solution 6's nodes and check three table D
a390b2304 notes: record solution 6's polynomial from D 46 up
a4bd419cc series: add solution 6 at D 40
0ec6c0b71 series: move the low D run to M 49 when the M step passes 1e-7
e8c93a5b0 series: add solution 6 at D 42
620e2fbf1 series: add solution 6 at D 38 and 34
ad9cb14b4 series: start each low D from the three nearest states
96a06d1f2 series: add solution 6 at D 34
78a18a9a0 series: add solution 6 at D 31 28
c7da85a1a series: compare two a at each low D of solution 6
92f6d36b1 series: add solution 6 at D 34 31, two a at each D
2b411c04e series: add solution 6 at D 34 31, two a at each D
8943863ae series: add solution 6 at D 28 26, two a at each D
949b2501a series: add solution 6 at D 24
5922f6081 series: add solution 6 at D 22
a8ab18544 series: add the step in M of solution 6 at D 31
9c2afe10f series: take the step in M from the row's own state
744b0040e series: hold each low D of solution 6 to the six points above it
1262ef5d2 series: predict a low D of solution 6 from states at their own a
90d8f90d4 series: add solution 6 at D 20
c482cbe3e series: solve solution 6 in double-doubles below D 20
80db4585f series: add solution 6 at D 19
d28e6fb19 series: add solution 6 at D 18
0f464d025 series: add solution 6 at D 17
746840198 series: add solution 6 at D 16
c58286c6e series: keep the M pair of the lowest low row
d5ee0bd03 series: add solution 6 at D 15
2bf65fde8 series: start J from its rise between the two lowest low rows
9c1af029a series: add solution 6 at D 14
1f4d561e5 series: add a fixed-a mode and a leave-one-out check of the low rows
a34fe798a series: solve with the double-double build that refuses blown-up states
a92bce100 series: print the coefficient sizes of each solve of a low row
58098410f series: stop Newton at the first step below 1e-6
0c9d4c595 series: reuse a stopped rise's solves and run its last two together
8d64911d6 series: add solution 6 at D 13
a8600ef1a series: re-expand a state by a two-term recurrence in short integers
1d480e41a series: add solution 6 at D 12
d27348031 notes: give the series rows of solution 6 below D 46
334615482 series: add solution 6 at D 11
871fec898 notes: add D 11 to the series rows of solution 6
dcf7943c7 notes: say why D 10 is not a series row of solution 6
```

## Commands

Rows from D 13 down: `sh run11.sh D a J [M,M]`, which runs `six_nodes.py rise`, then commits
and pushes; D 13, 12 and 11 exit 0.
Rows above: `six_nodes.py nodes`, `direct` and `low`, as written in the file's docstring.

Final checks (`sh final_checks.sh`):

```
exit 0 | python solver/inner_conv/six_nodes.py lowcheck solver/inner_conv/data/nodes_six.csv | 19 low points, 0 misses above the bounds
exit 1 | python solver/inner_conv/six_nodes.py lowcheck solver/inner_conv/data/nodes_six.csv --mutate=point | 19 low points, 4 misses above the bounds
exit 1 | python solver/inner_conv/six_nodes.py lowcheck solver/inner_conv/data/nodes_six.csv --mutate=inside | 19 low points, 8 misses above the bounds
exit 0 | python solver/inner_conv/six_poly.py --check --only=held,direct | solution 6: 20 nodes, D >= 46, largest M or J step of a node 3.1e-10
exit 1 | python solver/inner_conv/six_poly.py --check --only=held,direct --mutate=node | solution 6: 20 nodes, D >= 46, largest M or J step of a node 3.1e-10
exit 0 | python wrap_prose.py --since origin/main | 0 of 263 files gained prose lines over 120 since origin/main
exit 0 | python proof_status_lint.py | proof_status_lint: 0 lines listed, 53 results in the reference
exit 0 | python check_links.py | 2303 links checked, 0 broken (40 in quoted proposal text, also resolved from the root); 0 split table rows
exit 0 | python make_doc_index.py check | check: pass
exit 0 | python check_csv_makers.py | 497 tracked CSVs: 429 named by a script, 93 covered by the registry (26 by both), 72 registry rows
exit 0 | python check_la_sites.py | check_la_sites: 393 files (365 under solver/proof, 28 outside it), 3081 sites, 3081 exempt (132 in the 30 files of the claim of #1159, 2949 outside it), 0 left, 0 stale exemptions, 0 false premises
exit 0 | python revar_check.py states/s6_D22_M57_J370_a0.06.txt 0.058 0.062 | a 0.06 to 0.062, J 370: same bits, max difference 0.0e+00; new 1.8 s, direct 5.9 s
exit 1 | python revar_check.py states/s6_D22_M57_J370_a0.06.txt 0.058 0.062 --mutate=weight | a 0.06 to 0.062, J 370: DIFFER, max difference 7.5e-05; new 4.1 s, direct 6.1 s
```

## Other checks, run once during the task

- `step_again.py` (one more Newton step of stored states): 3 states, largest |Delta moved| 1.48e-21
  (`step_again_M17.log`), and 12 states, 8.90e-19 (`step_again_run2.log`); exit 0. `--mutate`: 2.18e-10, 1 fail, exit 1.
- `six_poly.py --check --write` without `--only` exits 1, as it should: 27 march rows of the main table miss.
- Build: `clang++ -O3 -mcpu=native -std=c++17 -DDDNUM` of `ladder_newton_n.cpp` at 447108a46; a repeat of D 14, M 49,
  J 850 matched the older build to 2.1e-19 (relative, in omega).

## Not done

- D 10 as a row. t5 asked for it after the first report: M 65 J 3500 gives Delta 5.93532628891086 and J 4100 gives
  5.93531215307321, a step of -1.41e-5, above 1e-6 (logs/d10_run.log). J stops it, and on t5's instruction J was not
  raised again. The J 4100 value is 1.9e-5 below the six rows above. No M step and no second a. State and logs are in
  I1326-six-macm3. D 9 and below: not tried.
- RT for solution 6: paused by t5 until RT passes on solution 4. The three RT solves made (below) do not count: their
  error by rows is above 3e-7. No seeds near D 11 to 16 and no RT walk.
- D 42, 38, 28 and 24 have no step in M of their own.
- The cause of the 27 march rows was not looked for.
- `f64=1` (e40f40b12) is not used: D 12, M 49, J 1490 from the start of the stored solve did not converge in 12 steps
  (first step: d omega -0.116), against 5 steps without it.

RT solves of solution 6 (from `rt_table.md`):

| D | smallest singular value | Jacobians | steps | constraint | RT Delta - series Delta | error by rows |
|---|---|---|---|---|---|---|
| 17 | 1.5e-20 | 1 | 2 | 2.2e-12 | -1.2e-10 | 2.4e-6 |
| 16 | 3.2e-20 | 1 | 2 | 5.6e-12 | -7.7e-10 | 2.4e-6 |
| 15 | 1.9e-19 | 1 | 2 | 1.5e-11 | -1.6e-09 | 2.3e-6 |

## Wrong in the notes, data or history

1. 27 rows of `hp/data/solutions_all_D.csv` graded solved, D 62.4 to 71.8, miss the polynomial by 1.0e-6 to 2.0e-6.
2. The 32-point grid rows of raw `I1326-1326s6` (d2.log, d32.log) are above the polynomial by 1.3e-3 at D 46, 1.6e-3
   at D 47 and 1.2e-3 at D 50. At D 40 the series value is neither of the two grid values.
3. `hp/plot_all_solutions.py` of main (4e3fab9e2) prints D with 12 digits in "not known before FAIL"; an OFF entry
   copied from that line does not match, it needs all of D's digits.
4. The title of commit 620e2fbf1 says D 38 and 34; it adds D 38 only.

## Traps met

- A D 10 start extrapolated linearly from D 11 and 12 did not settle (3 steps, stopped); one from D 10.5 (solved first)
  and D 11 settled in 5. A high degree in x is much worse for whole states: predicting D 11 from D 12 to 16, the
  largest coefficient error is 1.3e5 at degree 1 and 9.2e9 at degree 4 (logs/start_poly_test.log).

- J 130 is too short at finite D (J step -7.2e-7 at D 60), and a = 0.03 is too small below D 46.
- At D 12 and 12.5 a start at J 1000 converged to a wrong state (Delta off by 0.09 to 0.15).
- A tolerance of 1e-12 sits below the rounding floor at D 13, M 65, J 1490 (step floor about 1e-11, 72 min lost).

## Proposed findings row

numerical evidence: solution 6's period is one polynomial in 1/(D-2) from D 46 to infinity, 20 center-series nodes,
node steps in M, J at most 3.1e-10, held-out D to 3.7e-14; series rows down to D 11 (steps below 1e-6); 27 march
rows at D 62-72 are off by 1-2e-6.

## Proposed issue comment

Solution 6 now has one polynomial in 1/(D - 2) for D 46 to infinity, through 20 center-series solves (largest node step
in M or J 3.1e-10; six held-out D met to 3.7e-14; numerical evidence). Below D 46 there are series solves down to
D 11, with M up to 73 and J up to 2930. 27 march rows of the all-D table, D 62.4 to 71.8, are off by 1 to 2e-6.
See notes/SIX_ALL_D.md.
