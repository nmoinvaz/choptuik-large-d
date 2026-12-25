# Closing the gaps of the single-D review (#89, #361)

Branch `wip/i89-finite-d-close`, from `origin/wip/i89-finite-d-review` at `4c490ab6a`. Started 2026-12-25 00:10 UTC,
finished 00:58 UTC (cap 06:10).

## Verdict

All six gaps are closed, each with a control that exits 1. The records of both programs were not rerun, and
`nk_box_second_point.py --check` on the stored records gives the verdicts of before: inside, same solution, overlapping
Δ enclosures and the cone condition at D = 300, 1000, 10⁴ and 10⁵.

The cone condition is now *certified* for every solution in the ball and not only for the center: the sup of |c| is at
most 1.523104 (D = 300) to 1.536706 (D = 10⁵), and e m² is below ρ by factors 5.14, 17.0, 170 and 1695. The code of the
changes is mine and not reviewed.

## Commits (all pushed to `wip/i89-finite-d-close`)

| commit | title | length |
|---|---|---|
| b6b1ae057 | inner_conv: refuse a degree above 0 centre of zero width in shift_to | 68 |
| b7f1a6ed4 | inner_conv: bound the change of c in ball arithmetic, verified vector | 69 |
| 6a0b1600b | inner_conv: join the point records in exact fractions, add --selftest | 69 |
| 905a2e89b | inner_conv: compare the box program's columns with differences at exact e | **73** |
| fa68a039f | proof: state what A_finite_D certifies for the solution | 55 |

905a2e89b is one character over 72. I did not amend it, since it is pushed; shorten it when you squash.

## What each item did

| item | change | control (exit) |
|---|---|---|
| 1 change of c | `c_change_89.py`: arb upper bounds of the norms of the stored arrays, μ-weighted tail by the column bound along the shift in θ, verified vector, cone for the solution | `--mutate=r10` 1, `--mutate=cone` 1 |
| 2 three missed mutations | `c_change_89.py --selftest`: four made centers (yc, loop, exp, w), each with one term the largest | `noyc` 1, `noloop` 1, `noexp` 1, `now` 1, `small` 1 |
| 3 constants in `distance()` | arb at 256 bits from exact fractions; slack of `pack()` (2⁻¹⁰⁰ relative, 10⁻⁴⁰ per dropped entry, 10⁻⁴⁸ on ω) only when an input is packed | see 5 |
| 4 guard in `shift_to` | one assert; `shift_guard_89.py` | `--mutate=noguard` 1 |
| 5 faults that pass | `nk_box_second_point.py --selftest` on made centers with a known distance | `nod`, `r09`, `c05`, `nodb`, `rmin`, `now`: each 1 |
| 6 1% error of e | `columns_89.py`: columns of dΦ at the program's e against differences at e = 1/(D − 2) | `--mutate=e101` 1 |

Before coding item 1 I checked the four rows of the change of c against the equations by hand (they match the review's
table). The first design of the verified vector, a uniform inflation, did not close: the `a` and `e` rows have no r, so
the ratio stays at 1. The vector is the fixed point at r(1 + δ) with a × (1 + 2η) and e × (1 + η), then checked strictly
at the true r.

## Commands and exit codes

All with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 19`, python `venv-1326m`, from `solver/inner_conv`. The log
of the whole set is `out-89fin/run_all.log`.

| command | exit | decisive line |
|---|---|---|
| `shift_guard_89.py` | 0 | a centre of degree 1 with no width refused |
| `shift_guard_89.py --mutate=noguard` | 1 | was returned: FAILS |
| `c_change_89.py --selftest` | 0 | selftest: ok |
| `c_change_89.py --selftest --mutate=noyc\|noloop\|noexp\|now\|small` | 1 each | selftest: FAILS (noyc at ratio 33.2, noloop 12.3, noexp 1.995, now 3.11, small about 33) |
| `nk_box_second_point.py --selftest` | 0 | selftest: PASS |
| `nk_box_second_point.py --selftest --mutate=nod\|r09\|c05\|nodb\|rmin\|now` | 1 each | selftest: FAIL |
| `c_change_89.py` on D = 300 | 0 | e m^2 <= 7.784713e-03 against rho 0.040039 (slack factor 5.14) |
| same, `--mutate=r10` | 1 | the loop does not close at this r |
| same, `--mutate=cone` | 1 | e m^2 <= 7.006241e-02: FAILS (slack factor 0.57) |
| same, `--planted` (2 min) | 0 | largest actual/bound 0.3182 |
| `nk_box_second_point.py --check` | 0 | PASS; diff against the check before the changes: only the `m` text and the box distance |
| same, `--mutate=stored\|e\|overlap\|cone` | 1 each | DIFFERS from the records / FAIL |
| `columns_89.py 300 e_300.json.gz interval_0_of_1.json` (7.6 min) | 0 | worst relative difference 3.3e-16 against 1e-9 (6 columns) |
| same, `--mutate=e101` (7.4 min) | 1 | worst relative difference 3.2e-3; every column 2e-5 to 3e-3 |

`--mutate=cone` of the point script (norm of c × 3) fails at D = 300 only (e m² = 0.0701 against 0.0400) and passes at
the other three. The note said "× 100, at all four"; it now says what the run shows.

Lints from the root, at `fa68a039f`:

| command | exit | line |
|---|---|---|
| `wrap_prose.py --since origin/main` | 0 | 0 of 221 files gained prose lines over 120 (after `--write` on A_finite_D.md) |
| `proof_status_lint.py` | 0 | 0 lines listed, 52 results in the reference |
| `check_links.py` | **1** | `proof/A_finite_D_review.md:71` and `:73`: table row with 5 cells in a table of 3 columns; 2027 links, 0 broken |
| `make_doc_index.py check` | 0 | check: pass (after `write`, which moved SOFTWARE.md's count of `solver/inner_conv/` from 92 to 94) |
| `check_csv_makers.py` | 0 | 366 tracked CSVs |
| `check_la_sites.py` (in `solver/proof`) | 0 | 3005 sites, 0 left, 0 stale exemptions |

## Printed numbers that changed

`data/nk_box_second_point.csv`, regenerated from the stored records. `norm_c` is now `c_bound` (sup of |c| over the
ball: 1.5367, 1.5363, 1.5325, 1.5231 became 1.536706, 1.536317, 1.532498, 1.523104) and `e_norm_c_squared` is
`e_c_bound_squared`, equal at the printed digits. The box distance at D = 300 is 3.156×10⁻²⁴, not 4.156×10⁻²⁴ (the old
+10⁻²⁴ is gone). Every other cell is identical, the center distances included.

The change of c, as bounds:

| D | r_max | ‖Δc‖ ≤ | m ≤ | e m² ≤ | ρ / (e m²) |
|---|---|---|---|---|---|
| 100000 | 3.765×10⁻¹⁰ | 1.501×10⁻¹⁰ | 1.536706 | 2.362×10⁻⁵ | 1695 |
| 10000 | 3.468×10⁻¹⁰ | 1.450×10⁻¹⁰ | 1.536317 | 2.361×10⁻⁴ | 170 |
| 1000 | 1.540×10⁻¹⁰ | 9.556×10⁻¹¹ | 1.532498 | 2.353×10⁻³ | 17.0 |
| 300 | 1.495×10⁻¹¹ | 1.886×10⁻¹¹ | 1.523104 | 7.785×10⁻³ | 5.14 |

The review's table had ‖Δc‖ 1.497e-10, 1.404e-10, 7.378e-11 and 1.031e-11; mine are larger, by 1.8× at D = 300 and 1.0
to 1.3× elsewhere, with the same margin class. Each ± is an upper bound in ball arithmetic. The float64 FFT planted
check (D = 300) is *numerical evidence* that the formula holds, not part of the bound.

## What is not done

- No review of the new code by someone else. `proof/A_finite_D.md` says so.
- Review's N2 (b × 0.99 in `consts`, an error in a bound and not in a column) is not seen by `columns_89.py`. Only a
  certificate run sees it, and no new run was allowed.
- `columns_89.py` was run at D = 300 only (8 minutes a run). The other D take the same code and a larger centre.
- The records' `code_sha256` is the hash of `nk_box_second.py` before the guard (one added line). No computed value
  depends on it. A new run would carry the new hash.
- The issue still lacks a D near 40 to 60 and the basin of Theorem B (`A_finite_D.md` 5).

## Wrong or stale in the notes and scripts

1. `proof/A_finite_D_review.md` lines 71 and 73: `|μ|` inside table cells splits the rows, so `check_links.py` exits 1.
   Not mine and not fixed (outside the named files). Escape the bars as `\|`.
2. `solver/inner_conv/faulty_copies_89.py` replaces text of the old point script (for example
   `nc = norm_c(path) * (100 if mutate == "cone" else 1)`). That text is gone, so the script stops. Its job is now done
   by `--selftest`.
3. The note said `--mutate=cone` multiplies ‖c‖ by 100 and fails at all four D. It is ×3 now, and fails at D = 300 only.
4. The raw clone `../choptuik-large-d-raw` has no `I89-*` folders on disk; I took them with `git archive origin/main`
   into `out-89fin/raw`.

## Proposed findings row

```
2026-12-25,dh370,"/home/nathan/Source/choptuik-large-d",friction,"*certified* #89 single-D: cone condition now bounded for the solution (e m^2 <= 7.8e-3 vs rho 0.040 at D 300), six review gaps closed with controls; unreviewed; N2 needs a run"
```

## Proposed issue comment (#89)

The single-D certificates at D = 300, 1000, 10⁴ and 10⁵ now bound the change of c in ball arithmetic: for every solution
in the ball, e m² is at most 7.8×10⁻³ against ρ = 0.040 (slack 5.14 at D = 300, 1695 at 10⁵), so the cone condition
holds for the solution and not only for the center. The join distance no longer carries the two argued constants, a
center of degree above 0 and zero width is refused, and the join, the change of c and the columns of dΦ each have a
control that exits 1. The records were not rerun and `--check` gives the same verdicts. The new code is not reviewed.
Still missing: a D near 40 to 60, the basin of Theorem B, and a run that tests an error in a bound of e (the review's
N2).
