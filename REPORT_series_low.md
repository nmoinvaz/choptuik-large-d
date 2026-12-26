# Report: solution 3 at low D with the center series (#1326)

## Verdict

Numerical evidence. Solution 3 is solved at 16 D from 22.1407 down to **8.8** (lowest good D), and all 16 states meet
the field equations on an independent check. The aim of D 8, then 6, was not reached: the J needed grows fast going
down. Solution 4 went to t6r on t5's order, and solution 5 was not started.

| D | Δ | J | largest step (M 33 to 41, J to J+40) | field equations, worst |
|---|---|---|---|---|
| 22.1407 | 2.394014677843 | 210 | 1.7e-12 | 9.1e-11 |
| 20.1407 | 2.501649479770 | 210 | 3.8e-13 | 5.7e-11 |
| 18.3907 | 2.617515269075 | 210 | 9.2e-12 | 3.5e-11 |
| 17.3846 | 2.696209031038 | 210 | 2.0e-10 | 2.6e-11 |
| 16.5157 | 2.773104314560 | 210 | 8.5e-10 | 2.8e-11 |
| 16 | 2.823351887874 | 210 | 3.1e-09 | 2.9e-11 |
| 14.9532 | 2.937975402368 | 210 | 5.2e-08 | 3.4e-11 |
| 13.8282 | 3.084526054519 | 250 | 3.4e-09 | 4.4e-11 |
| 13.1111 | 3.194038264476 | 250 | 1.6e-07 | 8.3e-11 |
| 12.5263 | 3.294890824167 | 290 | 3.5e-08 | 1.5e-10 |
| 12 | 3.396245950236 | 330 | 1.2e-08 | 2.5e-10 |
| 11.4 | 3.526413530560 | 370 | 1.4e-08 | 4.9e-10 |
| 10.7 | 3.702398350516 | 640 | 1.7e-09 | 1.2e-09 |
| 10 | 3.911370253307 | 540 | 7.3e-09 | 2.9e-09 |
| 9.4 | 4.124432508276 | 640 | 8.9e-08 | 7.1e-09 |
| 8.8 | 4.378341820290 | 940 | 1.6e-08 | 1.9e-08 |

The steps are differences between solves, not enclosures. The last column is the largest relative residual of the
momentum, wave and dphi equations out to 5% past the light cone, in float64 (`series_low_fields.py`).

At D 8.8 the three solves took 52 min at 2 threads. D 8.2 was not tried.

## The field check at low D

The first attempt, `series_state_check.py fields --var=v` in 300 bits, failed at D 9.4: slicing, momentum and dphi
residuals of 1.0 and wave 1.98, after 30 min of CPU. The states were not at fault. That code forms c from the
coefficients of E, and the series of E in v does not reach the light cone. At D 8.8 its radius is 0.870 to 0.934 at
four times (`logs/E_radius.log`), and the cone is at v = 0.961.

The reason is that g = 1 - 2m/r obeys a linear equation in u, so E = 2c'/c has poles where g vanishes at complex u.

`series_low_fields.py` uses the series of E and ln c only up to v = 0.2. From there it integrates g and ln c along u at
each time, with Y and Z from the state, and takes about 10 s. The Hamiltonian and slicing equations then hold by
construction, so they are not tested. It shares with the solver the state file, `ladder_n.read`, and the form of the
equations.

## Commits

Branch wip/i1326-series-low, from 4df5ed73c.

| commit | time (UTC) | title |
|---|---|---|
| 2ed96453d | 12-25 23:43 | series: refuse a build whose growing parts pass the fraction words |
| e173edf06 | 12-25 23:59 | series: walk solutions to low D with two M and two J at each point |
| b68b7cefe | 12-26 00:10 | series: take the low-D constraint from powers below 30 |
| 7bd237ca1 | 12-26 00:25 | series: add solution 3 from D 22.14 down to 16 |
| d3da69423 | 12-26 00:39 | series: start the two check solves of a point from the state just solved |
| 8dc447dfc | 12-26 01:11 | series: add solution 3 down to D 12 |
| e0fa98d90 | 12-26 01:15 | series: let the low-D walk set how small a J step need be |
| a4aa2c663 | 12-26 01:39 | series: redo a low-D point that fails its step test |
| 6cca8669a | 12-26 01:50 | series: truncate a state before re-expanding it to a larger a |
| ad6dd092a | 12-26 02:00 | series: let a low-D point set J and start from its own state |
| 3c86fc300 | 12-26 02:03 | series: take the stop rule that needs a taken step |
| 36397ef26 | 12-26 02:27 | series: add solution 3 at D 10.7 |
| 363b356a3 | 12-26 02:59 | series: add solution 3 at D 10 |
| 485179143 | 12-26 03:00 | series: document the low-D table and read gzipped states |
| 0b0c03aa7 | 12-26 03:01 | series: do not compare the low-D table with its own rows in main |
| 902763c70 | 12-26 03:26 | series: add solution 3 at D 9.4 |
| 2a9d447a8 | 12-26 03:47 | series: sum the finite-n field check in v at low D |
| 710651a6d | 12-26 04:43 | series: add solution 3 at D 8.8 |
| 6c54213a8 | 12-26 05:45 | series: check low-D states by radial integration |

**The branch does not merge into main as it stands.** Main (50c669673) already holds an earlier copy of this work, with
newer versions of `series_low.py`, `ladder_nodes.py` and `ladder_newton_n.cpp`. Do not take those three from here.
Main lacks only:

- the D 8.8 row of `hp/data/points_series_low.csv`;
- `solver/inner_conv/series_low_fields.py`, a new file;
- in `series_state_check.py`, the finite-n `--var=v` branch, the reading of a decimal D, and one note in its docstring;
- the file count in `SOFTWARE.md`.

## Commands

Run from the worktree, one thread each.

| command | exit | decisive line |
|---|---|---|
| `series_low.py table <raw folder> --write= --main=` | 0 | 16 points count, 0 fail, 3 compared with main; CSV identical to the committed one |
| same, `--mutate=jump` | 1 | 11 points count, 5 fail |
| same, `--mutate=main` | 1 | 15 points count, 1 fail |
| same, `--mutate=step` | 1 | 15 points count, 1 fail |
| same, `--mutate=state` | 1 | 0 points count, 16 fail |
| `series_low_fields.py` on the 16 states (`bin/fields_all.sh`) | 0, 16 times | worst 1.9e-08, at D 8.8 |
| same, D 8.8, `--mutate=lapse` / `--mutate=omega` | 1 / 1 | worst 1.1e-03 / 8.6e-05 |
| same, D 22.1407, `--mutate=lapse` / `--mutate=omega` | 1 / 1 | worst 3.2e-04 / 9.6e-05 |
| same, on the M 17 state at D 8.8 | 1 | worst 5.9e-04 |
| `bin/vu_check.py` (c and E, v against u at small u) / mutated | 0 / 1 | worst 1.5e-51 / 3.5e-02 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 261 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 2302 links, 0 broken |
| `check_csv_makers.py` | 0 | 494 tracked CSVs |
| `make_doc_index.py write`, then `check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |

Stop rule: 8 of 59 stored states ended with |R| above 1e-24. One more step moved their Δ by at most 3.3e-22
(`logs/onemore.log`, `logs/onemore_final.log`). Those runs used the rule of e6704cab8. Main has a newer one
(95e0f4aae), which I did not build.

Raw output: I1326-series-low-macm3 in choptuik-large-d-raw.

## Against main's other sources

Series minus main, where main has a row from another file at the same D (`logs/compare.log`):

| D | difference | main's error | method | grade |
|---|---|---|---|---|
| 13.8282 | +1.5e-05 | 1.3e-05 | RT | preliminary |
| 14.9532 | -5.1e-07 | 6.7e-06 | RT | preliminary |
| 16.5157 | +1.1e-06 | 1.1e-06 | RT | preliminary |
| 16.5157 | +8.4e-07 | 8.4e-07 | Gundlach | solved |
| 18.3907 | +1.9e-07 | 5.8e-07 | RT | solved |
| 20.1407 | -7.2e-08 | 1.7e-07 | RT | preliminary |
| 22.1407 | +8.8e-09 | 1.7e-07 | RT | solved |

The preliminary RT row at D 13.8282 misses by a little more than its error.

## Not done

- No point below D 8.8.
- No field check of the intermediate states (M 33, or M 41 at the smaller J).
- Solution 4 below D 46 and solution 5: not mine after 01:58 UTC, and not started.

## Wrong or worth knowing

1. `series_state_check.py` on main still has `int(D) - 2` (lines 826 and 844), which silently truncates a decimal D.
2. Its `fields` command fails at low D with either variable. Do not read that as a bad state.
3. M 17 gives the J at which a low-D value settles, not the value: it is 4.9e-3 low at D 8.8. I forecast 4.3734 from it
   and the answer was 4.3783.
4. `series_low.py` stops raising J on its own at J 610. Below D 10.7 J was set by hand with `--Jfix`.

## Proposed findings row

Numerical evidence: the center series solves solution 3 at 16 D from 22.1407 down to 8.8 (Δ 2.394014677843 to
4.378341820290). The M and J steps are under 2e-7, and the states meet the momentum, wave and dphi equations to 2e-8
past the cone. At D 8.8 the series of E in v stops short of the cone, so fields must be integrated along u there.

## Proposed issue comment

Solution 3 is now solved with the center series from D 22.1407 down to 8.8 (16 points; Δ = 4.378341820290 at D 8.8). The
M 33 to 41 and J to J+40 steps are under 2e-7, and every counted state meets the momentum, wave and dphi equations to
2e-8. The J needed grows from 210 at D 14 to 940 at D 8.8, which is what stops the walk. Note for anyone checking a
low-D state: the series of E in v does not reach the light cone, so integrate g and ln c along u instead
(`series_low_fields.py`).
