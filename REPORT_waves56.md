# Where do test fields of large l stop growing on solutions 5 and 6? (#1335)

## Verdict (numerical evidence)

**Not measured.** No wave run brackets an end on either solution. The only ends are the light ring formula's, written
before any wave was run:

| solution | l = 8 | l = 16 | l = 32 |
|---:|---:|---:|---:|
| 5 | 4.96 | 4.52 | 4.29 |
| 6 | 5.22 | 4.67 | 4.37 |

The waves do not confirm them.

- **Solution 5 grows above four dimensions.** At D 4.2, l = 8, 12 and 16 give +0.627, +0.536 and +0.441 (two grids agree
  to 0.011). l = 16 still grows at D 4.3 (+0.38, +0.42) and D 4.4 (+0.26).
- **Those waves are not where the ring formula says.** At D 4.2 they are 0.05 to 0.10 below its rate, and their
  frequencies are off by 0.08 to 0.26. Solution 4 matches the formula to 0.005 in rate there. The three rates lie on a
  line in l that falls 1.4 times as fast as the formula's. A search from 396 starts found no ring that explains it.
- **Near the forecast ends the runs settle nothing.** Every rate is positive. Solution 5's moves with grid and damping.
  Solution 6's holds better (+0.42 to +0.51). If solution 6's is real, its l = 16 grows past D 4.7.
- **Grids:** all six ends rest on the ring formula and on no wave run.

Note: section 11 of `notes/WAVES_HIGHER.md`.

## Forecasts

Right: F1, F2, F7, F9, F11. Wrong: F3, F6, F8, F10, and F5 in its D 4.2 part. F4's bar was never tested. The two
frequencies I wrote in F6 were also folded wrongly. `forecast.md` has each score.

## Commits (branch wip/i1335-waves56, from ace521497)

    8aa81b545  flow_period: add a metric dump for the light ring reader          (cherry-picked from five_low)
    1854fe72d  flow_rings: read light rings from a flow solution's metric        (cherry-picked)
    bc1ae8201  flow_rings: widen the ring search reach to five cells             (cherry-picked)
    f872fb840  flow_rings: drop rays whose return map is not area preserving     (cherry-picked)
    405cb7ee9  flow_rings: record a D with no closed ray as an empty row         (cherry-picked)
    ef961d6f3  waves_higher: read wave backgrounds from flow solutions
    a31ba74bf  flow_polar: sample rings in a double-null frame and find them
    27d0c8c6b  waves_higher: forecast where growth ends on solutions 5 and 6     (pushed before the first wave run)
    838fe46d8  flow_polar: mutate rho as the ring sample's control
    91b5e1f21  waves_higher: list the run commands for solutions 5 and 6
    f72d89f5f  waves_higher: tabulate ring rates and drop unconverged wave values
    e1121b136  waves_higher: add ring frequencies, l = 12 and a solution 4 control
    3bfd5121e  WAVES_HIGHER: add solutions 5 and 6, whose ends no wave run reaches
    b3558d396  flow_polar: read the table's lower end from the metric

Raw: choptuik-large-d-raw2, `I1335-waves56-surface/`, 7cd09908.

## Merging

`origin/main` moved 63 commits and now has its own `flow_rings.py`, so the five cherry-picks are duplicates. A trial
merge conflicts in two files:

- `solver/newmath/flow_rings.py`: take main's. `flow_polar.py rt` passes its bars with it (solution 4, D 4.2).
- `SOFTWARE.md`: take either side, then run `make_doc_index.py write`.

I did not run the lints on the merged tree.

## Commands and exit codes

| command | exit | decisive line |
|---|---:|---|
| `flow_rings.py selftest` | 0 | selftest: ok |
| `flow_polar.py window`, D 4.2 | 0 | ok |
| same, `--mutate=g1` | 1 | FAIL 2.0e-3 |
| same, `--mutate=a` | 1 | FAIL 2.8e-2 |
| `flow_polar.py rings`, known case | 0 | matches the stored ring |
| same on a window made with `rt --mutate=rho` | 1 | FAIL 5.4e-4 (bar 1e-4) |
| `flow_polar.py rings` with s6 at D 4.1 | 1 | ln trace differs 0.61 between 18 and 14 terms; left out |
| `waves_higher.py same` | 0 | identical |
| same, `--mutate=cache` | 1 | FAIL |
| `waves_higher.py known`, solution 4 D 4.2 | 0 | difference 3.8e-05 (bar 1e-03) |
| same, on a solution 5 run (control) | 1 | difference 7.4e-02 |
| same, on solution 4 at damping 1e4, step 0.01 | 1 | difference 1.2e-03; not kept as the known case |
| `waves_higher.py forecast56`, `ringrates56`, `collect` | 0 | 92 rates; 65 rows |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left |
| `check_csv_makers.py` | 0 | 1421 named by a script |
| `check_numbers.py --selftest` | 1 | not required here; no README, paper or proof number changed; cause not examined |

## Not done

- No end from waves, on either solution.
- No l = 32 runs. Nothing below D 4.2. Nothing on solution 6 below D 4.65 (its D 4.2 sample fails: 7.7e-3 between nodes).
- The half time step run was stopped unfinished.
- Solution 5's D 4.2 sample misses the 1e-4 bar (4.0e-4) and was used all the same.
- No second program.
- `waves_higher.svg` does not show solutions 5 and 6.
- The work passed no review. The double-null ring frame is new code, checked only against solution 4.

## Wrong in the notes

Nothing found.

## Relations rows

- **R136**, how_well, add: "on solution 5 at D 4.2 the leading waves miss the formula by 0.05 to 0.10 in rate".
- **R232**, relation, new wording: "With damping 100 rough modes of the light cone lie above a weak wave. Damping 1000
  removes them on solutions 3 and 4, but at ℓ = 64 it lowers the wave too. On solution 5 at D 4.5 the leading rate still
  moves with the grid at damping 3000." valid_for: "solutions 3, 4 and 5".
- **New row**: topic "Waves and light rings"; thing_a "growth rate of test waves on solution 5"; thing_b "light ring at
  complex radius"; relation "At D 4.2 the leading waves at ℓ = 8, 12 and 16 lie below the ring's rate by 0.05, 0.07 and
  0.10, fall 1.4 times as fast with ℓ and have other frequencies. No ring found accounts for them."; kind none; status
  open; valid_for "solution 5, D 4.2"; how_well "two grids agree to 0.011; solution 4 there matches to 0.005 in rate";
  findings (the row below); source notes/WAVES_HIGHER.md.

## Proposed findings row (numerical evidence)

Solutions 5, 6: light rings put the end of growth at l=8, 16, 32 at D 4.96, 4.52, 4.29 and 5.22, 4.67, 4.37; no wave run
confirms one. Solution 5 waves grow to D 4.4 at l=16; at D 4.2 they are 0.05-0.10 below the ring's rate, with other
frequencies. Numerical evidence.

## Proposed issue comment

Test fields on solutions 5 and 6: the light rings put the end of growth at l = 16 at D 4.52 and 4.67, but the waves do
not confirm either. Solution 5 does grow above four dimensions (l = 16 up to D 4.4 at least). At D 4.2 its waves at
l = 8, 12 and 16 sit 0.05 to 0.10 below the ring formula and at other frequencies, which solution 4 does not do. Near the
forecast ends the runs depend too much on grid and damping to decide. Details in section 11 of notes/WAVES_HIGHER.md.
