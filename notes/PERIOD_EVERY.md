# One formula for the period of every echoing solution, 1 to 50, from low D up (#1326)

**Verdict.** Not yet written: the runs have not been made. The rules below were written before them.

## 0. Rules, written before any run (2026-12-28 22:30 UTC)

Data: `hp/data/solutions_all_D.csv` (best = 1, grade solved), `limit_miss_table.csv` (suspect not 1),
`period_all_unseen.csv`, and `ladder_law_states.csv` for D = ∞ (solutions 1 to 50). Rows are thinned to at most 70 per
solution, evenly in ln(D − 2). A "miss" is 100 (formula/solved − 1) in percent.

| test | pass bar (worst miss over the rows tested) |
|---|---|
| fit, all solutions 1 to 50, D ≥ 4, no limit on x | 0.01% in the fit, at most 45 numbers; report the fewest numbers at 0.1%, 0.03%, 0.01% |
| solution k left out, k = 4 to 11 (fit on the rest) | 0.03% |
| solution k left out, k = 2 and 3 | 0.1% |
| solution 1 left out | extrapolation: reported, no bar |
| block D 4 to 5 left out (all solutions) | 0.3% |
| block D 6 to 8 left out (all solutions) | 0.1% |
| planted table: stored formula plus Gaussian noise of the rows' own errors (floor 3×10⁻⁶), refitted by the same code | refit within 10⁻³% of the planted formula on every row |
| controls: one solution's periods moved by 0.05%; labels of two solutions exchanged; one coefficient changed by 0.1% | each must make the check fail (exit 1) |
| forecasts (item 5) | stored before anyone solves them; error estimate = worst left-out miss of the region, rounded up |

The structure is picked on the data: every structure scored is counted and the count is stated with each result. The
left-out bars are optimistic where the folds chose the structure; the forecasts and the unseen points are the unused
test. Status words: *numerical evidence*. Nothing here is claimed to be new.
