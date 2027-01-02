# lowpair (#1326): the slowest test-field pair at high solutions, D = ∞

## Verdict

The slowest pair of a test field stops growing between solutions 21 and 22: its rate is +0.00081 at 21, -0.0025 at 22
and -0.0244 at 30, the highest solved, and it is still falling there. A winding count at solution 23 finds 21 growing
pairs, not 22; the rate stays above -2, so as a mode of the solution the pair still grows. Numerical evidence.

![rate, frequency and second pair against the solution number](solver/newmath/low_pair.svg)

| solution | rate, forecast | rate, solved | spread | frequency | second pair's rate |
|---|---|---|---|---|---|
| 16 | 0.0210 | 0.02089 | 7.0e-06 | 1.0536 | 0.565 |
| 18 | 0.0125 | 0.01208 | 1.7e-04 | 1.0503 | 0.553 |
| 20 | 0.0050 | 0.00435 | 1.8e-05 | 1.0476 | 0.542 |
| 21 |  | 0.00081 | 1.0e-05 | 1.0464 | 0.537 |
| 22 | -0.0012 | -0.00254 | 7.8e-06 | 1.0454 | 0.532 |
| 25 | -0.0095 | -0.01164 | 3.6e-05 | 1.0429 | 0.519 |
| 30 | -0.021 | -0.0244 | 3.7e-04 | 1.0400 | 0.501 |

Spread: the largest difference between the finest block and any other block or radial scaling. It is not a bound.

## The five questions

1. Stored values: `mode_field.csv` (2 to 11) and `chain_high.csv` (12, 15). Reproduced: 11, 12, 15. Solution 15 is off
   the stored value by 4e-5 in the rate and 1.3e-4 in the frequency, inside that solve's step of 3.4e-4.
2. Forecasts: in `forecast.md`, written before any solve, and scored there.
3. The rate crosses zero between 21 and 22 and does not turn back by 30. The limit is not determined: fits in 1/omega
   and in 1/k give -0.07 to -0.22. The second pair falls too (0.565 at 16, 0.501 at 30), and every fit keeps it
   growing. The frequency is not a multiple of the solution's own (7.3 to 9.3 there); it falls toward a value near 1.
4. Yes: at solution 23 there are 21 growing pairs, k - 2, on one block (J 210, M 33).
5. Sentence for Sec. VI: "The pairs do not all stay growing: from solution 22 to 30, the highest we solved, the slowest
   decays as a test field, with a real part between -0.025 and 0, which is still above -2, so the solution keeps its two
   modes." Fig. 7's caption needs no change: the figure shows solutions 1 to 11.

## Commits (wip/i1326-lowpair)

    e8614496d newmath: forecast the slowest test-field pair at solutions 16 to 30
    2ce32da3a newmath: solve a test-field pair in double-double at a given solution
    1d3fa6ae0 newmath: find the test-field pair as a root of the determinant
    9c16765d6 newmath: list the growing test-field pairs for a winding count
    dfdf1a878 newmath: table the test-field winding count beside its root list
    2b0396f1e newmath: carry the second test-field pair to infinity too
    42968462a newmath: table the slowest test-field pair at solutions 2 to 30
    5d55627ce notes: write up where the slowest test-field pair stops growing
    4dff293e0 notes: add the slowest-pair note to the index
    7c1dbded9 newmath: record the test-field winding counts of solution 23
    b37dae86a notes: give the winding count of the test-field pairs at solution 23
    cb3c7e5ad notes: say which of the solution's modes the slowest pair covers

The last commit on the branch adds this file as `REPORT_lowpair.md`; drop it.

## Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| `low_pair.py forecast --check` | 0 | PASS |
| `low_pair.py forecast --check --mutate=data` | 1 | FAIL |
| `run.py r2 5 A B C` (40 solves) | 3 of 40 exit 1 | `n15_B`, `n16_B`, `n17_B`: second block cut 16 powers, exact root 0 off; left out |
| `extra.py` (7 solves) | 0 each | `extra done` |
| `low_pair.py solve ... --mutate=term` (solution 15) | 1 | FAIL |
| `mode_field_dd.py walk` solution 23, line 0.003 | 0 | 44 in the rectangle, the list holds 44 |
| the same against the list without one root | 1 | 44 in the rectangle, the list holds 43 |
| `mode_field_dd.py walk` solution 23, line -0.02 | 0 | 49 in the rectangle, the list holds 49 |
| `low_pair.py table RUNS COUNT --check` | 0 | PASS the four tables |
| the same with `--mutate=state` | 1 | FAIL on all four |
| `low_pair.py plot --check` | 0 | PASS figure against low_pair.csv |
| the same with `--mutate=state` | 1 | FAIL |
| `wrap_prose.py --since origin/main` | 0 | 0 of 489 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 5039 links, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1599 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale |

Raw records: choptuik-large-d-raw2, folder `I1326-lowpair-mm5`, commit 8f6efa5d. No script needs an 80-bit long double.

## Not done

- Nothing above solution 30.
- The count is at one solution and one block. That block is coarser than the tables': the slowest pair is at -0.0049
  there and -0.0057 on the finest, the second pair 0.5291 against 0.5279.
- The control at solution 11 that the forecast named was replaced by the list with one root removed.
- No bound on the truncation error.
- Newton on the pencil, used for the lower solutions, did not converge at tj 0.7 from about solution 22. The solves here
  use the secant method on the determinant at tj 1.0.

## Wrong or misleading in the task and notes

- The task's "-0.100 with the correction and +0.025 without" for solution 20 is tone 0 of
  `mode_tones_forecast_20.csv`, the front dot (true value 0), not the slowest pair. Tone 1 there gives 0.087 and 0.188;
  the solve gives 0.0043. `chain_forecast_20.csv` had 0.0052.
- `solver/inner_conv/mode_scalar.py`, named in the task, is the scalar-gravity program (#1335), not the test field.
- `ladder_inf_high.csv`, named in the task beside the raw states, lists solutions 110 and 125 only. The states used
  here are all from choptuik-large-d-raw.
- `WHY_2K_MINUS_1.md`'s extrapolated zero near solution 22 holds.

## relations.csv

| id | effect | new wording |
|---|---|---|
| R224 | sharpened | Each passage adds one growing mode without an echo, two for an oscillating field. For the oscillating field the slowest pair falls back below 0 between solutions 21 and 22, so solution 23 has 21 growing pairs of a test field, not 22. The spherical count does not change, since the rate stays above -2. |
| R033 | not tested | unchanged: the count 2k - 1 was not computed; only the slowest pair is shown to stay above -2 |
| R037, R039 | not tested | unchanged |

New row, without an id (topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, graph, source,
asked):

    Growing modes,rate of the slowest test-field pair,solution number k,"The rate falls with k, passes zero between 21 and 22 and is −0.024 at 30. It stays above −2, so the pair is still a growing spherical mode.",law,numerical evidence,"solutions 2 to 30, D = ∞","two blocks and two radial scalings, spread at most 4e-4; winding count at solution 23",,,notes/LOW_PAIR.md,yes

## Proposed findings row (numerical evidence)

> On solution k at D = ∞ the slowest pair of a test field stops growing between k = 21 and 22: its rate is 0.00081 at
> 21, -0.0025 at 22 and -0.024 at 30, the highest solved, still falling. A winding count at 23 finds 21 growing pairs,
> not 22. The rate stays above -2, so it still grows as a mode of the solution. (numerical evidence)

## Proposed issue comment

> At D = ∞ the slowest pair of a test field starts to decay between solutions 21 and 22 and is still falling at 30. A
> winding count at solution 23 finds 21 growing pairs, not 22. The rate stays above −2, so the pair still grows as a
> mode of the solution itself.
>
> | solution | 16 | 20 | 21 | 22 | 25 | 30 |
> |---|---|---|---|---|---|---|
> | rate | 0.02089 | 0.00435 | 0.00081 | −0.00254 | −0.01164 | −0.0244 |
>
> Numerical evidence. Note `notes/LOW_PAIR.md`, records in choptuik-large-d-raw2 `I1326-lowpair-mm5`.
