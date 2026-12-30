# Why does the two-lobed shape fade so slowly at four dimensions? (#1335)

## Verdict (*numerical evidence*)

A second program with another method repeats the l = 2 rate of solution 1: −0.017385 + 0.537400i at D = 4, with the
sign change of Re λ between D = 3.95 and 4. The bar set before the first D = 4 rate is met. The fading is slow at D = 4
because D = 4 lies just above that change; why the change is there is not answered.

The cubic reading is not refuted and is weakly supported. One published curve (paper three, ε² = 0.75) fixes c and
recovers a planted c: c = 8.5 (7.9 to 8.9), threshold size A* = 0.045 (0.044 to 0.047) in the half-period mean of the
pole-equator difference. The ranges are spreads over fit windows. No other curve fixes c.

## Commits (wip/i1335-oldpuzzle, from origin/main)

    d7792a40a newmath: solve perturbation rates by matching at the light cone
    51518be41 newmath: add controls and renormalization to the light-cone solve
    df463fc34 newmath: read the size curves of two published collapse figures
    2ec595570 newmath: compute a table of l = 2 rates over truncations
    7f090b82c newmath: tabulate l = 2 rates from the light-cone solve
    aed06b7d3 newmath: test a cubic amplitude law against published size curves
    c7a6071bc newmath: tabulate the threshold size against dimension
    cbdde29d8 newmath: plot the l = 2 rate against dimension and size
    1eb89a7b1 newmath: re-solve the l = 2 rates from shifted starting values
    d10693de9 notes: answer why the l = 2 distortion fades slowly at D = 4

The last commit on the branch adds this file and is to be dropped. Raw folder `I1335-oldpuzzle-mm5/` of
choptuik-large-d-raw2, pushed to its main.

Note `notes/OUT_OF_ROUND_PUZZLE.md`; code, tables and picture in `solver/newmath/`. Also changed: the rows
`make_doc_index.py write` makes in `notes/README.md` and `SOFTWARE.md`.

## Commands, exit codes, decisive lines

Controls. `check`, `rates` and `seeds` are `cone_match.py` with the `--in` and `--d5` given in the note.

| command | exit | decisive line |
|---|---|---|
| `check` | 0 | l = 1 translation 1.0000002, \|λ − 1\| 1.8e-07, bar 1e-05 |
| `check --mutate=coupling` | 1 | translation reads 0.627 + 0.141i |
| `check --mutate=cone` | 1 | translation reads 0.919 − 0.094i |
| `check --mutate=parity` | 1 | translation reads 0.177 − 0.220i |
| `check --mutate=planted` | 1 | rejected: residuals rr 1.7e-01, thth 6.6e-01, tt 1.2e-01, bar 1e-02 |
| `rates` | 0 | 72 of 72 solves converged; rerun gives the same CSV byte for byte |
| `seeds` | 0 | 11 of 11 starts, farthest 4.0e-08 from the table |
| `seeds --mutate=coupling` | 1 | a start does not return the table's rate |
| `size_curves.py --check` | 0 | Fig. 12 slope −0.020290 against −0.020317; widths 1.003, 1.089 |
| `size_curves.py --check --mutate=axis`, `--mutate=colour` | 1, 1 | the check fails |
| `cubic_amplitude_test.py` | 0 | writes the four tables |
| `cubic_amplitude_test.py --plant` | 0 | c = +8 recovered at the 0.75 size (medians 8.0, 8.9) |
| `cubic_amplitude_test.py --plant --mutate=sign` | 1 | c = −8 fails the same rules |
| `plot_out_of_round.py --check` | 0 | out_of_round.svg is current |
| `plot_out_of_round.py --check --mutate=c` | 1 | out_of_round.svg DIFFERS |

Final checks, from the root.

| command | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since origin/main` | 0 | 0 of 402 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py check` (Python 3.14) | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1066 tracked CSVs |
| `check_la_sites.py` (in `solver/proof`) | 0 | 0 left, 0 stale exemptions |

## What the two programs share

The stored background states and the equations of `solver/inner_pert/scalar_modes_eqs.py`. The second rebuilds the
background with its own reader and shares no code with `scalar_waves.py`.

## Things to know

- The phase that matters for the cubic reading. The task compares 0.2945 (ωΔ/2π over a full period) with 1/3 and 1/4.
  The half-period map with the field's sign flipped turns the mode by 0.147 of a turn. The square terms average out
  either way. The note states the half-period version.
- The estimator's exit status rests on the 0.75-size rows. That rule was set after the first results. The rows at the
  0.5 size and paper four's curves fail the planted test and are printed as failed.
- Two forecasts were wrong: 48 background harmonics move Re λ by 1e-6 (forecast: over 1e-3), and paper four's rescaled
  curves fail the planted test (forecast: pass).
- Begun at 20 harmonics from starts 0.03 + 0.03i away, the solve did not converge below D = 5
  (`seeds_r1_fail.log`). The starts converge when begun at 12 and carried to 16 and 20.
- A solve at 16 harmonics once went singular and printed a false D = 3.95 value. A guard and renormalization fixed it.
  No quoted number comes from it.

## Wrong in the notes or papers

- `notes/SCALAR_WAVES.md` (branch wip/i1335-scalarw) quotes the growth rate 0.1 to 0.4 of Choptuik et al. without saying
  it is their ε² = 0 run. At ε² = 2/3 they give 0.05 to 0.15.
- Gundlach, Baumgarte and Hilditch, Table II: max \|δψ\| at ε² = 0.01 is given as 0.005 and 0.008. The curves of the two
  papers' own figures give about 0.00095. Recorded in the note under "A disagreement".
- `make_doc_index.py write` under the system `python3` (3.9) changes the `solver/proof/review_354/` line of
  `SOFTWARE.md`, which nothing here touches. Under Python 3.14 it does not.

## Not done

- No search of the complex plane: that this is the leading l = 2 mode rests on the first program.
- No rates between D = 4 and 5.
- c not computed from the equations (plan in the note, section 4).
- The note is not independently reviewed. The Ruhe and Kuznetsov references were checked against publisher pages, not
  read.

## Proposed findings row

*Numerical evidence*: a second program repeats solution 1's l = 2 rate, −0.0174 + 0.537i at D = 4, with the sign change
between D = 3.95 and 4; the slow fading is nearness to it. A cubic term with threshold size about 0.045 fits one
published curve: not refuted, weakly supported (notes/OUT_OF_ROUND_PUZZLE.md).

## Proposed issue comment

A second program, which solves the l = 2 problem of solution 1 by matching at the light cone, gives
λ = −0.017385 + 0.537400i at D = 4 and agrees with the time-evolution rates to 4e-6 at D = 3.9, 3.95 and 4. Re λ changes
sign between D = 3.95 and 4. There is no whole D between 3 and 4.

So the fading at D = 4 is slow because D = 4 lies just above the sign change. Why the change is there is still open.

Large distortions that do not die can be read as a cubic term with a threshold size of about 0.045 at D = 4. One
published curve supports this and nothing tried refutes it. That is weak support. See `notes/OUT_OF_ROUND_PUZZLE.md`.
