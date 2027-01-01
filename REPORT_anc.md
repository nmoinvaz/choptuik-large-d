# Ancillary files of the family paper

**Verdict.** `paper/family/anc/` is ready and passes in an empty folder with a fresh venv (numpy 2.6.0).
No identity ties all three functions together. The checks are the sign change, dr_c/dT ≥ 1/2,
and the paper's Δ and 1/a.

What `example.py` can catch (● the check depends on that column; nothing tests the values of `center`):

| check | center | cone | radius | period | mutation that fires it |
|---|---|---|---|---|---|
| sign change after half a period | parity only | parity only | parity only | | `even` |
| dr_c/dT ≥ 1/2 | | | ● | ● | `radius` |
| 1/a as in the paper, 3 digits | | ● | ● | ● | `cone` |
| Δ as in the paper, 1e-9 | | | | ● | `period` |

## The slope of the cone

- `cone_field.py` has dr_c/dT = ḡ/2, with ḡ the mean of g from the center to the cone. ḡ needs the field inside, which
  the CSV does not hold. The paper's own count says the same: one free function at the center, two at the cone.
- What does follow from the cone data alone, with μ = 2m/r and p = dφ/d ln r along the cone:
  dμ/d ln r = 2p²(1−μ) − μ, and a = average of (1−2μ)/(1−μ) over ln r along one period.
- Here a is the paper's rate at which light rays leave the cone.

| k | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| 1/a from the CSV | 1.62905 | 2.94997 | 4.30445 | 5.69819 | 7.09502 | 8.50135 |
| paper's table | 1.63 | 2.95 | 4.30 | 5.70 | 7.10 | 8.50 |

The same digits come from 512, 1024 and 2048 points.

## Which paper

The checks and the README follow `paper/family` on `origin/wip/family-pages-pictures` at `a50d700b1`, which cites the
CSV. The paper on `merge/second` has no table of 1/a. The two files were also taken from `a50d700b1`. That branch
moved while I worked: the CSV gained `#` header lines and its data rows are unchanged.

## Commits on wip/i1326-anc (from origin/merge/second, a6ed449bc)

- `4ead9ade2` newmath: add the free data of solutions 1 to 6 as Fourier series
- `8ee5b56a1` paper: add the ancillary files of the family paper
- `abe1f5594` paper: tighten the wording of the ancillary files
- `eb6678966` paper: state the light rays' rate as an average over ln r
- every commit after `eb6678966` touches only this file, at the branch root (drop them)

## Commands

In the empty folder `~/Source/out-anc/run/fresh` with `../freshvenv` (uv, Python 3.14, numpy only):

| command | exit | decisive line |
|---|---|---|
| `python3 example.py` | 0 | `all checks passed` (13.6 s, 455 MB on the Pi) |
| `--mutate=even` | 1 | `FAIL solution 1: sign change after half a period` (1 FAIL) |
| `--mutate=cone` | 1 | `1/a as in the paper` (6 FAIL) |
| `--mutate=radius` | 1 | `dr_c/dT >= 1/2` (2 FAIL) |
| `--mutate=period` | 1 | `period as in the paper` (6 FAIL) |

Repo checks, from the root:

| command | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since a6ed449bc` | 0 | 0 files gained long prose lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `solver/proof/check_la_sites.py` | 0 | 0 left |
| `check_csv_makers.py` | 0 | 1548 tracked CSVs |
| `make_doc_index.py check` | **1** | `SOFTWARE.md's folder list is stale` |

The one failure is the new folder's missing row. SOFTWARE.md is outside this task, so it is not committed.
Fix: `python3 make_doc_index.py write`. The diff it makes is in `~/Source/out-anc/run/software_md.diff`: a row for
`paper/family/anc/`, and the count of `solver/newmath/` from 227 to 228.

Upstream script, on a copy beside the source branch's `family_fields.csv` and `cone_field.csv`:
`solution_harmonics.py --check` exit 0. Its mutations `drop`, `phase`, `scale`, `cone`, `radius` each exit 1.

## What was unclear in the docstring of solution_harmonics.py

1. `u = -ln T`: the paper's u is r²/(n t²). The same letter means two things. The CSV header repeats it. Use s.
2. `period` is not said to be the paper's Δ. Nor that center and cone change sign after half of it and radius repeats.
3. It does not say that T is the paper's −t at the center, or that "time left" runs to the singularity.
4. It does not say that u = 0 also fixes the unit of length, so of T and r.
5. It does not say that the cone data are not in the paper's (u, θ): t at a point of the cone is not the T of its ray.
6. No accuracy is given, and "exits 1 when the sums miss the stored states" gives no tolerance.
7. Nothing on how to start a solver: θ = ωs and Y(0, θ) = 2√2 d center/ds.
8. `--check` does not say it needs files that `merge/second` lacks. On this branch it exits 1 with `FileNotFoundError`.
9. `--check` compares cone and radius with independent data for solution 1 only. For 2 to 6 it tests just the size of
   the last two harmonics. The 1/a check in `example.py` reaches cone and radius of all six.

## Accuracy figures in README.txt

Estimates, not bounds: the difference between the finest and the next grid, and for `cone` also against the stored
pieces (`run/diff_grids.log`, `run/fine/table.log`). Solution 4 has no third grid, so its row compares the second and
first. The Δ row is the change on coarser grids.

## Not done

- The CSV in `anc/` is a second copy. Nothing checks that it equals `solver/newmath/solution_harmonics.csv`. One line in
  `paper/family/check_paper.py` would.
- The smallest coefficient error that each check sees was not measured.
- `paper/family` itself does not mention `README.txt` or `example.py`.

Forecast (`run/forecast.md`): the build of `flow_period` took 1 min 40 s against 3 to 8 min. The 12 tracks took 6 min
with the two table runs, against under 5 min. Both missed, one on each side.

## Notes found wrong

None.

## relations.csv

- **R229 confirmed** at D = 4. 4 arcoth√3/Δ against a from the cone data differs by 9.6e-3, 1.1e-3, 2.0e-4, 2.6e-5
  and 5.1e-6 for k = 2 to 6 (`run/r229.log`). The row says 1 %, 1e-3, 2e-4, 3e-5 and 5e-6. Both rest on solutions of
  `flow_period`.
- R156 and R240 use the same rate and were not tested.
- Proposed new row: topic "Light cones and horizons"; thing_a "rate a at which light rays leave the past light cone";
  thing_b "2m/r along the cone"; relation "a is the average of (1 − 2μ)/(1 − μ), μ = 2m/r, over ln r along one period
  of the cone."; kind identity; status proved (by hand); valid_for "DSS solutions, D = 4"; how_well "matches the
  paper's 1/a to its 3 digits, solutions 1 to 6".

Proof of the row: ingoing rays obey dr/du = −ḡ/2. Linearize about the cone, r = r_c(1+δ). With r ∂ḡ/∂r = g − ḡ this
gives dδ/ds = δ T (2ḡ − g)/(2 r_c). Then use g = ḡ/(1−μ) and d ln r_c/ds = −T ḡ/(2 r_c).

## Proposed findings row

proved (by hand): the rate a at which light rays leave the past light cone is the average of (1−2μ)/(1−μ), μ = 2m/r,
over ln r along one period of the cone. The cone data of D = 4 solutions 1 to 6 give the paper's 1/a to its 3 digits.

## Proposed issue comment

The ancillary folder of the family paper is on `wip/i1326-anc`: the coefficients, a 40-line description and a 40-line
example that passes in a fresh venv with numpy only. The example compares Δ and 1/a with the paper. SOFTWARE.md needs
`make_doc_index.py write`.
