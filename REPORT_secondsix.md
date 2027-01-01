# Solutions 5 and 6 at D = 4 from a second solver (#1326)

## Verdict

`family_referee.py solve` meets the periods of solutions 1, 2 and 4 at D = 4 within 1e-9 from both moved starts on two
grids, each start in its own process. Solution 5 does not count: both moved starts agree on grid A (N 32, cone 32) at 18.68816642511, 2.8e-9 from
flow_period's; grid B's moved start did not settle. Solution 6 was not tried. The forecast (5 and 6 within 1e-9) is not
met for 5 on grid A, not decided on a finer grid, not decided for 6.

| solution | flow_period's Δ | miss, grid A | miss, grid B | counts |
|---|---|---|---|---|
| 1 | 3.445452402228 | +3.0e-10 | -8.0e-12 | yes |
| 2 | 7.696308522514 | -1.3e-10 | +6.1e-12 | yes |
| 4 | 15.011519051880 | -2.6e-10 | +2.0e-11 | yes |
| 5 | 18.688166427901 | -2.8e-9 | +3.7e-11 from the stored start only | no |
| 6 | 22.391725483007 | not tried | not tried | no |

Every miss is the difference from flow_period's value, not an error bar.

Shared with flow_period: the equation and the starting state (values, number of pieces, smallest length of each, which
sets the width of the center domain). Not shared: grid, time steps, linearization, double-double arithmetic, Newton,
phase condition.

## What decided it

- Rays move outward in X = r/R in part of the cone region (10 interfaces on solution 2, 23 on 4, 29 on 5). Taking the
  shared point from the outer domain there is downwind: rates 8, 16, 27 at N 28, 40, 52 and periods scattered by 1e-7 to
  1e-5. With the upwind value the largest rate is 2.67 at all three.
- The cone degree: 24 leaves solution 4 1.0e-7 off, 32 leaves 2.6e-10.
- A moved start needs a small first step (1e-6). With 1e-2 solution 5 crept to 18.688057 with the drift jumping between
  4.9e16 and 3e19: a near-null direction, not counted.
- Drift on grid A, h per unit residual: 2.4e4, 1.0e8, 1.1e15, 3.2e19 for solutions 1, 2, 4, 5.

## Independence of the starts

Where one command ran both moved starts (solutions 1, 2, 4), the second began with the first's last factorization,
computed near the answer. Those second starts are marked `shared_factors` in the CSV and not counted. All six were run
again alone, and the solver no longer shares. Solution 5's starts ran separately from the beginning. A message of mine
during the task reported solution 4 as counting before this was found.

## Commits (wip/i1326-secondsix)

- 543f258f9 notes: forecast the periods of solutions 5 and 6 from a second solver
- 26b46e980 newmath: make family_referee solve the pieces and half period
- fbc5de3f8 newmath: speed up family_referee solve and print the drift
- e7aba1fea newmath: sum the dd products with a carry in family_referee
- 8e9af2b7c newmath: take family_referee's Jacobian in double-double where needed
- 5a980d8e6 newmath: share family_referee's factorization and resume solves
- 21c2c4e4b newmath: let family_referee solve on Legendre points too
- 440011abe newmath: feed family_referee's domains from upwind in solve
- df2181399 newmath: drop family_referee's Legendre points and dd Jacobians
- 59fdefa4c newmath: hold family_referee's weak step while it is long
- 520c8ccd9 newmath: differentiate family_referee's steps with respect to h
- b2394df70 newmath: solve family_referee's strong directions again after each step
- 831ed8f05 notes: list family_referee's kernel among the software folders
- c581cceed newmath: take family_referee's strong corrections down to the floor
- cc5b42c53 notes: describe family_referee's solver in the flow check
- f70cac179 newmath: hold family_referee's first weak step to 1e-6
- c25c7b8b5 newmath: let family_referee's corrector contract slowly
- 7d7a2bdcc newmath: tabulate family_referee's periods at D = 4
- 991efc40a notes: record solution 5's period on the finer grid
- 0836822b3 newmath: give each of family_referee's starts its own factorization
- 36fe788b9 newmath: count family_referee's periods from independent starts
- b0c07481a notes: wrap the flow check's second solver section

## Commands and exit codes

From the repository root, each solve with `--out=DIR`; all records in `I1326-secondsix-win2` of choptuik-large-d-raw2.

- `family_referee.py solve s1_4_G3.txt --bump=0.001`: exit 0; converged: period 3.4454524025249; nearest 1 (3.4454524022278), +2.97e-10
- `family_referee.py solve s2_4_G3.txt --bump=0.001`: exit 0; converged: period 7.6963085223875; nearest 2 (7.6963085225140), -1.26e-10
- `family_referee.py solve s2_4_G3.txt --mutate=source --move=0.001`: exit 1; converged: period 7.6953677096741; nearest 2 (7.6963085225140), -9.41e-04
- `family_referee.py solve s1_4_G3.txt --solution=2 --move=0.001 --tag=_neighbor`: exit 1; converged: period 3.4454524025249; nearest 1 (3.4454524022278), +2.97e-10; asked for solution 2: this is not it
- `family_referee.py solve s2_4_G3.txt --N=20 --move=0.001`: exit 1; converged: period 7.6963083967000; nearest 2 (7.6963085225140), -1.26e-07
- `family_referee.py kernel`: exit 0
- `family_referee.py kernel --mutate=source`: exit 1
- `family_referee.py solve s2_4_G3.txt --Nc=24 --move=0.001`: exit 0; converged: period 7.6963085223857; nearest 2 (7.6963085225140), -1.28e-10
- `family_referee.py solve s2_4_G3.txt --cfl=2 --move=0.001 --tag=_cfl2`: exit 0; converged: period 7.6963085223877; nearest 2 (7.6963085225140), -1.26e-10
- `family_referee.py table runs runs_alone`: exit 1; solution 1: 2 grids meet the period within 1e-9 from both moved starts / solution 2: 2 grids meet the period within 1e-9 from both moved starts / solution 4: 2 grids meet the period within 1e-9 from both moved starts / solution 5: 0 grids meet the period within 1e-9 from both moved starts: does not count
- `family_referee.py table --mutate=target runs runs_alone`: exit 1; solution 1: 0 grids meet the period within 1e-9 from both moved starts: does not count / solution 2: 0 grids meet the period within 1e-9 from both moved starts: does not count / solution 4: 0 grids meet the period within 1e-9 from both moved starts: does not count / solution 5: 0 grids meet the period within 1e-9 from both moved starts: does not count
- `family_referee.py spectrum s4_4_G2.txt`: exit 0; `--mutate=inward`: exit 1

Repository checks:

- wrap_prose.py --since origin/main: exit 0: 0 of 470 files gained prose lines over 120 since origin/main
- proof_status_lint.py: exit 0: proof_status_lint: 0 lines listed, 59 results in the reference
- check_links.py: exit 0: 4861 links checked, 0 broken (40 in quoted proposal text, also resolved from the root); 0 split table rows
- make_doc_index.py check: exit 0: check: pass
- check_csv_makers.py: exit 0: 1522 tracked CSVs: 1422 named by a script, 178 covered by the registry (79 by both), 157 registry rows
- check_la_sites.py: exit 0: check_la_sites: 408 files (380 under solver/proof, 28 outside it), 3638 sites, 3638 exempt (132 in the 30 files of the claim of #1159, 3506 outside it), 0 left, 0 stale exemptions, 0 false premises

## Not done

- Solution 6.
- Solution 5: a moved start on grid B; stage 4 (H changed).
- `close` and `modes` still take all rays inward; not changed, and FAMILY_REFEREE.md's counts were not rerun.
- flow_period's and flow_check.py's handling of outward rays was not examined.

## Things to know

- The first moved starts of solutions 1 and 2 on both grids and of 4 on grid A ran with `--cap=1e-2` and on earlier commits of the corrector; the roots do not
  depend on it, but a rerun at the tip takes other iterations.
- Solution 4's first grid B run (cap 1e-2) wandered to 15.0106 and was stopped; its record was overwritten by the rerun.
- The run folders r1 to r20 in the out folder are from earlier code and are void.
- One background run was stopped from outside earlier, when the machine was very low on memory.

- Raw folder `I1326-secondsix-win2` of choptuik-large-d-raw2, last commit e99fdcc.
- The raw2 repository now holds `I1326-u2rev-dh370/r2/balls_mut_low:Psi.log`. Windows git refuses the name, so a
  clone or pull there fails. I pulled with `-c core.protectNTFS=false` for one command, in a sparse clone that does not
  write that folder.

## Wrong in the notes

- `close` and `modes` of `family_referee.py` take all rays inward, which is false where v > 0, from solution 2 on. The
  `Grid` docstring now says they assume it. `close` converges with N anyway; `modes` was not checked.

## relations.csv

Searched for flow_period, second solver, the periods, near-null, drift, inward.

- R199 (half the period Δ/2, flow of one function along the light rays): append to how_well "; a second solver of the
  same equation meets solutions 1, 2 and 4 at D = 4 within 3e-10 from moved starts on two grids"; findings add the new F.
- R202 (double precision cannot fix the period): agrees; a second solver finds 3.2e19 h per unit residual for solution 5
  at D = 4. No change of wording needed.
- New row: Light cones and horizons | direction of the rays in r/R | strongly redshifted pieces of a DSS solution |
  "Near the light cone the rays move outward in r/R there, so a scheme that takes them all inward feeds a domain from
  downwind and grows modes that are not there." | condition | numerical evidence | D = 4, solutions 2 to 5 | "piece 9 of
  solution 4: largest rate 8, 16, 27 at degree 28, 40, 52, and 2.67 at all three with the upwind value" | F(new) |
  notes/FLOW_CHECK.md

## Proposed findings row

family_referee.py solve, which shares only the equation and starting state with flow_period, meets the D = 4 periods of solutions 1, 2 and 4 within 3e-10 from starts with h moved by 0.1 % both ways on two grids. Solution 5 agrees between starts on one grid but 2.8e-9 off, so it does not count. Numerical evidence.

## Proposed issue comment

A second solver for the D = 4 periods (`solver/newmath/family_referee.py solve`, branch wip/i1326-secondsix) shares only
the equation and the starting state with flow_period. It meets solutions 1, 2 and 4 within 1e-9 from both moved starts
on two grids. Solution 5 agrees between moved starts on one grid but is 2.8e-9 off; a finer grid from the stored start
comes within 2.3e-10, which is not a count. Solution 6 was not tried.
