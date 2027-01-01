# REPORT: the reversal shell at other D (#1326, branch wip/i1326-shellD)

## Verdict

*Numerical evidence.* The exact shell path holds within 2 % of r/R (1.5 core sizes and outward) for solutions 4 to 6 at D 4.5 to 6
(largest miss 0.0077 at D 4.5, 0.0048 at D 5, 0.0019 at D 6), but it fails at D 3.5 and 3.7: the miss grows to 0.11 and 0.05 in
ln(r/R), with waves between the rays, and the path holds to 2 % only from 6 to 10 core sizes outward. Above D 5 the path fails inside the
core (0.4 to 0.47 core radii), not at 1.5 core sizes. The delay of the peak of 2m/r after the shell reaches the core's radius is 1.22 to
1.30 for D 3.5 to 6 (spread between solutions at one D at most 1.4 %), so it is about a function of D alone there, and it is not a
function of D at D 7, where the largest 2m/r is no longer a core peak (1.26 to 1.52).

Branch tip: see the last commit below (REPORT_shellD.md on top of it is a commit of its own).

## Commits (wip/i1326-shellD on origin/main 396b2f01a)

    09ebf045b flow_period: add a metric dump for the light ring reader          (picked: d53fb6b76)
    b6cff9eec flow_rings: read light rings from a flow solution's metric        (picked: 3addbf15c)
    78a0e814a flow_rings: add --w0 for tables that reach deeper than X = e^-7.5
    d8174435d flow_shell: read the reversal shell from the flow metric at other D
    0e009ba2e plot_flow_shell: graph the shell's miss, its break and the peak's lag
    9450c69bf flow_shell: add --frac for the cut and --out for the table's folder
    b33942cdc SOFTWARE: count the flow_shell files in the newmath folder

## Method

The reader (`solver/newmath/flow_shell.py`) takes the metric table of a flow solution (`flow_rings.py table`, Chebyshev series in
ln X) and, at each clock since the least 2m/r^(D-3) on the cone, takes the local minima of C = 2m/r^(n-1) on 2500 points of ln X below
cut = 1/n^2 + 0.2 (1/n - 1/n^2), n = D - 2. The core is the X of the largest C of the state. The claim region is X >= 1.5 cores.
A distance is ln X of a ray less ln X of `flip_shell.curve(clock, n, s)`. 33 states, 2741 rays (flow_shell.csv,
flow_shell_states.csv). Graph: flow_shell.svg (plot_flow_shell.py).

## Results

Largest and median distance over the claim rays, where the miss first passes 2 % (X over the core's X), lag.

| Solution | D | claim rays | median | largest | 2 % break / core | lag |
|---|---|---|---|---|---|---|
| 4 | 3.5 | 91 | 0.0033 | 0.109 | 9.9 | 1.2967 |
| 4 | 3.7 | 80 | 0.0039 | 0.0513 | 5.6 | 1.3018 |
| 4 | 4 | 67 | 0.0027 | 0.0177 | 0.94 | 1.2865 |
| 4 | 4.5 | 50 | 0.00083 | 0.0077 | 0.84 | 1.2488 |
| 4 | 5 | 37 | 0.0026 | 0.0048 | 0.63 | 1.2225 |
| 4 | 5.39 | 28 | 0.0022 | 0.0028 | 0.42 | 1.2183 |
| 4 | 6 | 15 | 0.0019 | 0.0019 | 0.46 | 1.2575 |
| 4 | 7 | 0 | - | - | 0.475 | 1.2643 |
| 5 | 3.5 | 111 | 0.00195 | 0.110 | 10.1 | 1.2891 |
| 5 | 3.7 | 98 | 0.00074 | 0.0504 | 6.3 | 1.2971 |
| 5 | 4 | 83 | 0.0010 | 0.0180 | 0.93 | 1.2885 |
| 5 | 4.5 | 63 | 0.00045 | 0.0067 | 0.82 | 1.2588 |
| 5 | 5 | 47 | 0.0010 | 0.0038 | 0.39 | 1.2326 |
| 5 | 5.45 | 36 | 0.0011 | 0.0018 | 0.43 | 1.2243 |
| 5 | 6 | 24 | 0.0009 | 0.0010 | 0.46 | 1.2538 |
| 5 | 7 | 0 | - | - | 0.40 | 1.4335 |
| 6 | 4 | 98 | 0.00016 | 0.0174 | 1.37 | 1.2856 |
| 6 | 4.5 | 75 | 0.00026 | 0.0064 | 0.80 | 1.2620 |
| 6 | 5 | 57 | 0.00032 | 0.0031 | 0.41 | 1.2402 |
| 6 | 6 | 31 | 0.00047 | 0.0011 | 0.47 | 1.2546 |
| 6 | 7 | 0 | - | - | 0.35 | 1.5183 |

(Solution 3 at D 4: 50 rays, median 0.0056, largest 0.0152, lag 1.2753. Solution 4 at D 3.5 and 3.7 is on grid G1; the others on G2
or G3, which agree to about 1e-9 in the delay. Solution 5 at D 3.5 is read on a table down to X = e^-10 because its core is at
X = 4.8e-4, below the default table's edge.)

The power far inside, solutions 4 to 6 at D 3.5 to 5, fitted on the claim rays at X <= 0.3:

| D | data (solution 4 / 5 / 6) | shell over the same clocks | (s+1)/(s-1) |
|---|---|---|---|
| 3.5 | 4.00 / 4.16 / - | 4.04 / 4.18 | 4.44 |
| 4 | 3.39 / 3.53 / 3.60 | 3.40 / 3.53 / 3.59 | 3.73 |
| 5 | - / 2.78 / 2.86 | 2.79 / 2.86 | 3.00 |

The data follow the shell's own slope over the same range to 1 %, but that range is not far enough to reach the asymptote: the fit is
6 to 10 % below (s+1)/(s-1). At D >= 6 there are too few claim rays (at most 31, X <= 0.3 fewer than 6) to read a power.

## Commands

| Command (from solver/newmath, venv-1326k) | Exit | Decisive line |
|---|---|---|
| `flow_shell.py --check` | 0 | stage 1: solution 5 at D 4 against flip_shell.csv, 68 rows, largest miss in ln X 7.9e-04 |
| `flow_shell.py --check --mutate=speed` | 11 | lines FAIL |
| `flow_shell.py --check --mutate=clock` | 11 | lines FAIL |
| `flow_shell.py --check --mutate=data` | 7 | lines FAIL |
| `flow_shell.py --check --mutate=planted` | 3 | planted shell not recovered |
| `flow_shell.py --check --mutate=n` | 6 | n = D - 1 in the curve: solution 3 at D 4 largest 0.0494 |
| `plot_flow_shell.py --check` | 0 | flow_shell.svg is current |
| `plot_flow_shell.py --check --mutate=stale` | 1 | flow_shell.svg DIFFERS |
| `wrap_prose.py --since origin/main` | 0 | 0 of 474 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 59 results in the reference |
| `check_links.py` | 0 | 4891 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | check: pass (SOFTWARE.md count 222 to 225, committed) |
| `check_csv_makers.py` | 0 | 1538 tracked CSVs: 1439 named by a script |
| `solver/proof/check_la_sites.py` | 0 | 3638 sites, 0 left |

Controls: the planted shell (curve at D 3.5, 4, 7 written as rays) is recovered to 1.4e-8. The cut sweep (`row --frac` and
`table --frac` at 0.05, 0.2, 0.5; out-shellD/frac/RESULT.txt) leaves every claim ray and distance of solution 5 at D 3.5 and 3.7
unchanged, so the D 3.5 and 3.7 waves are not an artifact of the cut.

## Forecasts scored (out-shellD/forecast.md, 12:26 UTC; coordinator's first)

| Forecast | Score |
|---|---|
| Coordinator: within 2 % for solutions 4 and up at D 3.5 to 5.4 | Refuted at D 3.5 and 3.7 (0.05 to 0.11 at 1.5 cores, 2 % from 6 to 10 cores out). Holds at D 4.5 to 5.45. |
| Coordinator: far inside the power (s+1)/(s-1) | Not reached: data are 6 to 10 % below it over X <= 0.3; they follow the shell's own slope to 1 %. |
| Coordinator: above D 5.4 it fails first near the core | Confirmed in the sense that the path breaks inside the core (0.4 to 0.47 core radii) at D >= 5; at 1.5 cores and outward it is better than at D 4 (0.001 to 0.002 at D 6). |
| Mine 1: stage 1 within 1e-3 | Confirmed, 7.9e-4. |
| Mine 2: D 4 largest 0.016 to 0.018, a third of the states cross 2 % | D 4 confirmed (0.0174 to 0.0180). Wrong above it: the largest miss falls with D (0.0077, 0.0048, 0.0019) and the crossings are at D 3.5 and 3.7 only, by 2.5 to 5.5 times. "Largest at the innermost ray" holds for D <= 4 only; at D >= 4.5 it is at 2 to 2.9 core sizes. |
| Mine 3: D 6 largest 0.03, D 7 0.06, shell ahead of the path | Refuted. D 6 largest 0.001 to 0.002, D 7 no rays in the claim region. The shell is behind the path in the core (X larger than the curve), and the least C drops below 1/n^2. |
| Mine 4: power within 5 % (D <= 5) and 15 % (D 6, 7) | Refuted for D 3.5 to 5 (6 to 10 % below); not readable at D >= 6. |
| Mine 5: lag nearly a function of D alone (1 %), and 1.275 sqrt(2/(D-2)) within 15 % | First part holds at D <= 6 (spread at most 1.4 %), fails at D 7. Second part refuted: the lag is 1.22 to 1.30, not 1.47 at D 3.5 and 0.80 at D 7. |
| Mine 6: 24 tables about an hour | Wrong: 33 tables under 12 minutes. |

## relations.csv

- R237 (place of the reversal inside the light cone): *sharpened*. valid_for "solutions 3 to 6, D 4" becomes "solutions 3 to 6, D 4;
  solutions 4 to 6, D 4.5 to 6 in the claim region"; not valid at D 3.5 and 3.7 (miss 0.05 to 0.11 at 1.5 cores).
- Proposed new row (columns topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, graph, source, asked; no id):
  `Reversals and rests,delay of the peak of 2m/r in the core after the shell reaches its radius,D,constant in solution; 1.22 to 1.30,law,numerical evidence,"solutions 3 to 6, D 3.5 to 6",within 1.4 % between solutions at one D; weak minimum near D 5.4,,flow_shell.svg (solver/newmath/flow_shell_states.csv),`
- Proposed new row: `Reversals and rests,largest miss of the exact shell path in ln(r/R) at 1.5 core sizes,D,falls from 0.11 at D 3.5 to 0.0019 at D 6,trend,numerical evidence,"solutions 4 to 6, D 3.5 to 6",0.0177 at D 4,,flow_shell.svg,`

## Not done

- D 7: the largest 2m/r of the state sits at X 0.35 to 0.8 of the cone, so the claim region is empty (vacuous, not a pass).
- The power far inside is not reached at these depths; it would need rays with X well below 0.01, which exist only where the core is
  small (D <= 4, solutions 5 and 6), and there the data follow the shell's own slope.
- Solution 4 at D 5.4 is D 5.39 (and solution 5 is at 5.35 and 5.45): the walk has no state at exactly 5.4.
- No notes/REVERSAL_FORMULA.md edit (not named by the task). Proposed text for its section 5, after the D 4 table: "At other D the
  shell follows the exact path to 0.8 % of ln(r/R) at D 4.5, 0.5 % at D 5, 0.2 % at D 6 (solutions 4 to 6, 1.5 core sizes and
  outward), but only from 6 to 10 core sizes out at D 3.5 and 3.7, where waves of 5 to 11 % sit between the rays. The delay of the core's
  peak after the shell reaches its radius is 1.22 to 1.30 for D 3.5 to 6 (`flow_shell.py`, flow_shell_states.csv)." It also says "Other D are not tested", which this
  replaces.

## Wrong in the notes

- The delays of the task, 2.405 2.735 3.054 3.368 at D 4 for solutions 3 to 6, differ from this reader's 2.3984 2.7344 3.0538 3.3654 by up to
  0.007 (solution 3). The task's values look like the 24-step grid's (`largest_gravity`); mine are the Brent refinement on the table's Chebyshev
  series. The lag at D 4 is 1.2753 to 1.2885 here against the task's 1.27 to 1.28.

## Proposed findings row (status word, at most 400 characters)

Numerical evidence: the exact reversal shell path holds to 2 % in r/R at 1.5 core sizes for solutions 4 to 6 at D 4.5 to 6 (largest miss 0.0077 at D 4.5 down to 0.0019 at D 6), but at D 3.5 and 3.7 it misses by 0.11 and 0.05 (waves). The core's peak of 2m/r follows the shell by 1.22 to 1.30 for D 3.5 to 6, within 1.4 % between solutions, and not at D 7.

## Proposed issue comment

Tested the reversal shell at D 3.5 to 7 on the flow metric (wip/i1326-shellD, flow_shell.svg). D 4.5 to 6: within 0.8 % in ln(r/R) down to 1.5 core sizes. D 3.5 and 3.7: misses of 0.11 and 0.05 with waves between the rays, within 2 % only from 6 to 10 core sizes out. D 7: no ray outside the core. The core peak comes 1.22 to 1.30 after the shell, about constant in D up to 6.

## Raw

`choptuik-large-d-raw2`, folder `I1326-shellD-dh370/`, commit 25744bde (rows, logs, the D 3.5 table, inputs' checksums, scripts; the other 32 tables are rebuilt by tables.sh).
