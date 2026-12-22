# Stored parts read as the doubles they name (#1165)

Status words are AGENTS.md's. Every ± below is named: a "max" or "rms" is the size of a difference between two readings
of the same file, a scatter is an estimate, an E is a stored estimate.

## The artifact

`hp/data/delta_all.csv`, `delta_qd.csv` and `delta_series.csv` store each part of a Δ (`Delta_q0..3`, `Delta_hi`,
`Delta_lo`) as `repr()` of an f64. Taking that text as the number, at 40 or 60 digits (`mp.mpf("1.79…")`), reads a
decimal that is up to half an ulp from the double the solver held: 1.1×10⁻¹⁶ for a first part near 1.7. Reading
`mp.mpf(float(…))` gives the double exactly. The same artifact was fixed once before for `dd_fits_mp.load_points`
(NUMERICS_REVIEW F7, notes/LOADER_FIX.md) and found again by #1106 (notes/ERR_SCATTER.md), which listed the remaining
sites.

A JSON number is a double already (`mp.mpf` of it is exact), and a `"Delta"` string written by `mp.nstr` is a decimal
built to be read as one. Neither is the artifact.

## The helper and its check

`hp/dd_parts.py`: `part(text)` is the double a part's text names, `total(row, names)` the sum of a row's parts (an empty
part is 0), `text_total` the old reading, kept for the controls. Eight files use it (`make_all_values.py`, `track_c.py`,
`track_c_fold.py`, `chain_vs_series.py`, `qd_remainder.py`, `form_s.py`, `jump.py`, `check_numbers.py`).
`solver/basics/eeg_gap.py` stays standalone and converts with `float()` on the line, as `solver/quadform/algfit.py`
does.

`python3 hp/dd_parts.py check` (and `check_numbers.py`, check `parts_exact`):

| id | check | pass |
|---|---|---|
| P1 | 40 planted rows of four parts, the first with a first part whose text is 1.8×10⁻¹⁶ from its double; exact sums as fractions | `total()` equals every one exactly |
| P2 | the same rows read as text | the first row misses by at least 10⁻¹⁷ (the control: the artifact is visible) |
| P3 | `total()` against the text reading, first row | differ by at least 10⁻¹⁷ |
| S1 | every tracked `.py` outside the JSON sites | no `mpf` of a `Delta_q*`, `Delta_hi` or `Delta_lo` text, and no list of the parts' raw text built with `row.get` (`OLD_LIST`) |
| S2 | the nine fixed files | each imports `dd_parts` or converts with `float()` |

Controls that must exit 1: `--mutate=text` (P1 and P3 fail), `--mutate=source` (an old line added to `track_c.py`: S1
fails), and `--root=<export of the commit before the fix>` (S1 finds 11 lines in 8 files, S2 finds 8 files). S1 is a
pattern search: it finds `mpf(<name>["Delta_q0"])` and its f-string forms, not every way to parse a part.

## `D_exact`: a row's D as its solve read it (#1320)

`dd_parts.D_exact(row, kind=None)` returns the D a row's solve used, as a `Fraction` (`D_mp` gives it as an mpf). The
kind is the row's `kind` column, or `kind=` for `delta_qd.csv` (`qd`) and `delta_series.csv` (`series`). Direct,
ladder_fit, chain_fit and series rows (and the ladder points of `sing_data.py`) read the decimal of the D string; dd
rows read `round(D, 6)` as a double; qd, kf21 and pinned rows read the double (the pinned rows' D is untested,
AGENTS.md; they are read as `anm_run.py` reads a state without `D_str`). Any other kind raises. On the stored tables
the two readings differ only for direct, ladder_fit, chain_fit and series rows (at most 3.1×10⁻¹³, at D 5657), and on
a dd or qd row a decimal read as an mpf differs from the double by up to 7×10⁻¹⁵, so a float64 reader loses nothing
and an mp or arb reader of a D string does. `check` adds D1 to D5 (planted D strings of every kind with exact values
written by hand; mutations `d_decimal`, `d_dd`, `d_double`, `d_unknown`) and S3 to S5, a source search: a file that
opens a Delta table and converts a row's D with a raw `float`, `mpf`, `arb`, `Fraction` or `Decimal` must be named in
`D_SITES` with the reason it is right, a file in `D_FIXED` must use `D_exact`, `D_mp` or `arb_D` and no raw
conversion, and a `D_SITES` entry with no raw conversion left is stale. Controls `fit_source` and `fit_new` plant a
raw line in a fixed file and in a new file; each must exit 1. It is a pattern search: a D converted another way is not
seen.

## The 19 lines of #1106's list

"max" and "rms" are the difference between the two readings of the sum the site forms, over the rows it reads
(`dd_parts.py audit`). Lines are those of the commit before the fix.

| line | reads | digits | rows | max | rms | verdict |
|---|---|---|---|---|---|---|
| `hp/track_c.py:70` | `delta_all.csv`, 4 parts | 60 | 1389 | 2.1×10⁻¹⁶ | 4.6×10⁻¹⁷ | defect, fixed |
| `hp/track_c.py:356` | `delta_series.csv`, printed `%.12f` | 60 | 170 | 1.1×10⁻¹⁶ | 3.8×10⁻¹⁷ | reads text, fixed; no printed digit moves |
| `hp/chain_vs_series.py:35` | `delta_qd.csv`, 4 parts | 60 | 53 | 1.0×10⁻¹⁶ | 3.1×10⁻¹⁷ | defect, fixed |
| `hp/qd_remainder.py:28` | `delta_qd.csv`, 4 parts | 60 | 53 | 1.0×10⁻¹⁶ | 3.1×10⁻¹⁷ | defect, fixed |
| `hp/form_s.py:419` | `delta_all.csv`, 2 parts | 40 | 2539 | 2.1×10⁻¹⁶ | 4.5×10⁻¹⁷ | defect, fixed |
| `hp/jump.py:119` | `delta_all.csv` series rows | 40 | 12 | 7.5×10⁻¹⁷ | 3.0×10⁻¹⁷ | defect, fixed |
| `hp/track_c_fold.py:107` | `delta_series.csv` | 60 | 170 | 1.1×10⁻¹⁶ | 3.8×10⁻¹⁷ | defect, fixed |
| `solver/basics/eeg_gap.py:47` | `delta_all.csv`, dd rows 10 ≤ D ≤ 61.1 | 60 | 853 | 2.1×10⁻¹⁶ | 4.9×10⁻¹⁷ | defect, fixed |
| `solver/basics/eeg_gap.py:67` | `delta_all.csv`, EEG rows D ≥ 62 | 60 | 127 | 1.1×10⁻¹⁶ | 4.1×10⁻¹⁷ | defect, fixed |
| `check_numbers.py:2911`, `:2980` | `delta_series.csv`, `float()` of the sum | 40 | 170 | 1.1×10⁻¹⁶ | 3.8×10⁻¹⁷ | reads text, fixed; at most one ulp after `float()` |
| `hp/dd_fits_mp.py:52` | `--scan` records (`scan_hp.py`) | | | | | not the artifact: JSON floats (types counted on `scan_up14.jsonl`, 57 records, and `scan_up22.jsonl`, 2) |
| `hp/lowD_highM_report.py:55, 253, 256` | `lowD_highM.py` records | | | | | not the artifact: JSON floats (types counted on `lift_D3.7.jsonl`, 8 records, and `fallback_test_points.jsonl`, 11) |
| `hp/chain_dM.py:454` | `gamma_dd.py` record | | | | | not the artifact: JSON floats (`I271-macm3/gamma_dd.jsonl`, 4 records) |
| `matter/sigma_ms/chain_table.py:61` | `run_eta.py` records | | | | | not the artifact: `Delta_hi`, `Delta_lo` are floats; `qd.Delta` is a 60-digit decimal read as one |
| `matter/sigma_ms/tables.py:67, 117` | `run_eta.py` records | | | | | not the artifact: floats (`I639-mac` data 18 records and checks 2, `I916-mac` 42) |

Not changed, and not the artifact either: `hp/lowD_highM_report.py:64, 257, 259`, `hp/large_d_extrap.py:28`,
`matter/sigma_ms/fit_min.py:175`, `matter/sigma_ms/tables.py:119` (the same JSON floats), `hp/step_spread.py:139`
(`dDelta_parts` are `float()` values), `hp/gamma_m48_gap.py:473` (decimals built by `delta_str`).
`hp/chain_monitor.py:182` reads a decimal out of a log line printed as `{x:.17f}`: a rounded print, not an f64 repr,
within 5×10⁻¹⁸ of the double (analysis, not measured). It forms differences printed to five digits.

`hp/sing_data.py:38` reads `delta_all.csv` rows with `dd_parts.part`. It writes a JSON into the raw-data repository,
not a file of this one; the `data.json` of raw `I1098-mac-sing` was written by the text reading, before the change.

The types of the stored JSON were counted by `python3 hp/dd_parts.py audit RAW`: float in every `Delta`, `Delta_lo`,
`Delta_hi` of the files named, str only in `Delta` of `run_eta.py` (a 34-digit decimal of the sum) and in `qd.Delta`.

## What changes

The scripts that read these files were run at nice 10, one at a time, on the commit before the fix and on the fix
(`hp/parts_rerun.sh`, python-flint 0.9.0, mpmath 1.3.0, Python 3.14.4; `hp/parts_diff.py` compares). Only the scripts
that run without `hpkernel` could be run; `form_s.py` and `jump.py` could not (below).

| output | old code against the file main stores | old against new |
|---|---|---|
| `delta_series.csv` (`track_c.py csv`) | identical, byte for byte | 687 of 1531 numbers differ; the exact sum of the two parts differs in 170 of 170 rows, at most 7.7×10⁻¹² |
| `track_c.py real` (printed) | not stored | Δ(250) 1.684955205950 → 1.684955205949, E 8.13×10⁻¹¹ → 9.07×10⁻¹¹; 49 of 187 numbers differ |
| `track_c_fold.py run` (`track_c_fold.json`) | differs: the stored file is older than the code (its bound at D\*ₚ 259.903, a > 0, is 2.54×10⁻¹⁰; today's old code gives 2.87×10⁻¹⁰) | 540 of 1249 numbers differ; the bound 2.87×10⁻¹⁰ → 2.79×10⁻¹⁰ |
| `chain_vs_series.py` | stored file has no `delta_qd.csv` rows (an older script) | the 53 `delta_qd.csv` rows differ (213 of 1284 numbers, at most 1.1×10⁻¹⁵); no other line |
| `qd_remainder.py` | not stored | 107 of 516 numbers differ, at most 1.0×10⁻¹⁵ |
| `eeg_gap.py` (deg 16, 18) | stored in the raw-data repository only | 140 of 898 numbers differ, at most 1.0×10⁻¹¹ |

Why Track C moves by so much more than 10⁻¹⁶: its σ is floored at 10⁻¹⁶ (`load_real` in `track_c.py`), so the text
reading's 4.6×10⁻¹⁷ rms is half a σ on every row. That shifts each fit's χ² (the central fit's 0.25 becomes 0.23), the
extrapolation to D 250–400 amplifies the data shift, and the spread over the 19 accepted fits (the E) grows 12% at D
250. *Numerical evidence* that the old reading mattered here and only here; every other changed output moves at its own
rounding level.

### Quoted numbers that move (`hp/parts_items.py`, 13 of 31 items, and 10 fold quotes it does not list)

Each is read from the old and the new output, rounded as the document rounds it. Rows 1 to 7 are the 13 items of
`hp/parts_items.py` that move, with the line numbers corrected (the 13th, the degree-18 limit in `eeg_gap.txt`, is
quoted nowhere). Rows 8 to 13 are 10 fold quotes that `hp/parts_items.py` lacks; `check_numbers.py`'s `track_c_fold`
reads all of them.

| # | where quoted | item | quoted before | after the fix |
|---|---|---|---|---|
| 1 | README.md:551–552; notes/LARGE_D_WALL.md:623, 1512 | Δ(250) ± E | 1.684955205950 ± 8.1×10⁻¹¹ | 1.684955205949 ± 9.1×10⁻¹¹ |
| 2 | README.md:552; notes/LARGE_D_WALL.md:624, 1513 | Δ(300) ± E | 1.678171015417 ± 1.25×10⁻¹⁰ | 1.678171015416 ± 1.38×10⁻¹⁰ |
| 3 | README.md:552; notes/LARGE_D_WALL.md:625, 1513 | E(400) | 2.31×10⁻¹⁰ | 2.49×10⁻¹⁰ (Δ(400) 1.669658064111 and the limit 1.6438937453 ± 1.85×10⁻⁹ do not move) |
| 4 | notes/QUAD_DOUBLE.md:955–957 (table of 12.5) | quad-double minus series at D 68.5: 1/D deg 18, 1/D deg 20, 1/n deg 20 | +2.7×10⁻¹⁶, −4.3×10⁻¹⁶, −2.1×10⁻¹⁶ | +2.9×10⁻¹⁶, −4.1×10⁻¹⁶, −1.9×10⁻¹⁶ (the cells at D 71 and 73 do not move) |
| 5 | notes/LARGE_D_BASICS.md:309 (6.2 table, D 200) | chain − fit, degree 18 | +5.1×10⁻¹¹ | +5.2×10⁻¹¹ (the other 9 cells do not move) |
| 6 | notes/LARGE_D_WALL.md:665; README.md:2027 | fold bound at D\*ₚ 259.903 | 2.5 (a > 0) and 2.3×10⁻¹⁰ (a < 0) | 2.8 and 2.5×10⁻¹⁰ |
| 7 | notes/LARGE_D_WALL.md:677 | a = 0 reproduces the stored Δ(300), Δ(400), Δ∞ | 7×10⁻¹⁷ | 5×10⁻³⁰ once `delta_series.csv` is regenerated (7.5×10⁻¹³, 5.6×10⁻¹⁴, 7.7×10⁻¹² before) |
| 8 | notes/LARGE_D_WALL.md:664; README.md:2027 | the range of bounds over D\*ₚ 259–270 | 2.3–3.0×10⁻¹⁰ | 2.5–3.3×10⁻¹⁰ |
| 9 | notes/LARGE_D_WALL.md:666 | the chain's a over the bound | 1.4×10⁸ | 1.3×10⁸ |
| 10 | notes/LARGE_D_WALL.md:680 | shift of Δ(250)–Δ∞ at 0.9 of the bound, over E | 1.4–2.6 | 1.6–2.5 |
| 11 | notes/LARGE_D_WALL.md:680 | the central fit's largest residual with the plant | 7.1–8.5σ | 7.5–9.0σ |
| 12 | notes/LARGE_D_WALL.md:681 | the real data's largest residual | 2.76σ | 2.74σ |
| 13 | notes/LARGE_D_WALL.md:681–682 | the coefficient a at which the first of the 135 fits changes acceptance | 1.0–2.4×10⁻¹⁰ | 0.9–2.3×10⁻¹⁰ |

The paper sources hold none of these (a `git grep` of their forms in `*.tex` finds nothing).

`track_c_fold.json`'s stored bound (2.54×10⁻¹⁰ at D\*ₚ 259.903, a > 0) was older than the code before the fix: the data
tables changed after 2026-11-15, and the tree at 3fdedb48 reproduces the stored file with no differing number. So rows
6 and 8 to 13 moved by the data change since the file was made as well as by the fix; the code at the fix's parent gives
2.87×10⁻¹⁰ for the bound and the fixed code 2.79×10⁻¹⁰.

### Stored files in main whose values change once the fixed code is rerun

Regenerated on `wip/i1165-review` by the documented commands only, on the pinned raw tree (`hp/pinned_raw.sh`):

1. `hp/data/delta_series.csv`: all 170 rows (`python3 track_c.py csv`).
2. `hp/data/delta_all.csv`: the 12 rows of kind `series` (D 260, 270, 280, 290, 310–350, 370–390), copied from 1 by
   `export_delta_all.py`: Δ moves by 2.2×10⁻¹³ to 1.8×10⁻¹², the error by up to 12%. `--verify` passes 2539 of 2539
   and its control `--mutate=series` fires. `all_values.csv` follows (`make_all_values.py`).
3. `hp/data/track_c_fold.json`: regenerated with `track_c_fold.py run`; it was stale before the fix (above).
4. The quoted numbers above in the notes, and the constants of `check_numbers.py` in `proposed_readme`, `series_rows`
   and `track_c_fold`. The README's text is not edited: `check_numbers.py` fails on exactly its two sites (lines 551–552
   and 2027) until the owner takes the proposed text, and passes 2374 of 2374 with it (tried on a temporary copy).
5. `hp/solver_limits.svg` (`plot_solver_limits.py`): the series error range in its title, 9 lines in all. The committed
   file already differed from its generator in row counts (notes/REPRODUCTION.md), so these lines are in a commit of
   their own.

`hp/data/chain_fit_vs_series.txt` and its plant file were regenerated afterwards by `chain_vs_series.py RAW
--folders=T138-win2/chain` (raw `I1165-dh170/chainfit`): they gain the 46 `delta_qd.csv` rows added since they were
made, and the fix changes the other rows by at most 1.1×10⁻¹⁵.

Unchanged by the fix: `delta_qd.csv`, `delta_dd.csv`, every JSON site's output, and everything that reads `Delta`
columns or `float()` parts.

Other copies of the old numbers, not edited: `notes/LARGE_D_WALL.md:1130` (Δ(142) against the series, with the spread
±8.1×10⁻¹¹, now 9.1×10⁻¹¹ at D 250; the differences of −2.25 to −3.06×10⁻¹² from the series were not recomputed),
`findings.csv:189` (a dated finding quoting Δ(300) 1.678171015417), `notes/REPRODUCTION.md:200` (a run record) and
`hp/parts_quoted.py --selftest`, which looks for the old digits in the README and fails once the README has the new
ones.

### Not rerun

`form_s.py:419` and `jump.py:119` return the Δ a solve is pinned to or compared with (`delta_csv`, `series_delta`); both
need `hpkernel`. The change is at most 2.1×10⁻¹⁶ (`form_s`) and 7.5×10⁻¹⁷ (`jump`) in that value, against an E of
8×10⁻¹¹ or more on the series rows it pins. Which stored raw outputs they steered was not traced. `eeg_gap.py --at` (the
third line of `solver/basics/run_all.sh`) needs a raw state list and was not rerun. It forms the same fit as the run
above, so its numbers move at that run's level (not measured at D 226–252).

## Checks run

| command | result |
|---|---|
| `python3 hp/dd_parts.py check` | exit 0; with `--mutate=text`, `--mutate=source` and `--root=<base export>` exit 1 |
| `python3 hp/checks_partial.py --selftest` | 99 checks, 98 ran (`hopf_law` needs `hpkernel`), 2348 of 2348 items pass, 2348 of 2348 shifts caught; the base commit: 98 checks, 97 ran, 2343 of 2343 |
| `python3 hp/parts_diff.py OLD NEW --mutate=blind` | exit 0: the comparator sees a 10⁻⁹ shift in every file |
| `python3 hp/parts_quoted.py --selftest` | exit 0; `--mutate=absent` exit 1 |
| `python3 hp/parts_items.py OLD NEW --mutate=same` | exit 0: no item moves when a file is compared with itself |

`check_numbers.py` itself stops at `hopf_law` on a machine without `hpkernel`; `hp/checks_partial.py` runs each check on
its own and reports an unavailable one as unavailable.

## Left out

No README or paper edit. The review regenerated 1 to 3 and the notes' numbers above. The README's two sites take the
digits of rows 1 to 3, 6 and 8, and `check_numbers.py --selftest` then runs on a machine with `hpkernel`.

## A reader the pattern missed: `make_all_values.py` (#1177)

`make_all_values.py` took the parts through a list (`parts = [r.get(f"Delta_q{i}", "") ...]`) and summed `mpf(p)` of the
text, so S1's pattern, which wants the subscript inside the `mpf(...)`, did not see it. Every Delta `value` of
`all_values.csv` carried the text reading's error. It now calls `dd_parts.total`; S1 also matches a list of part text
built with `row.get`; S2 lists the file among those that must import `dd_parts`.

Control, on the line it replaces: `python3 hp/dd_parts.py check --root=<export of main 9fb024bb>` exits 1 with
`S1 ... 1 lines: make_all_values.py:45` and `S2 ... missing in ['make_all_values.py']`; the fixed tree passes.

Effect on `all_values.csv` (regenerated; `all_values.csv` is an index, the table's `Delta` column was exact all along):
2186 of its 2541 Delta values change their printed text and 355 print the same. The change is at most 3.0×10⁻¹⁶ (a dd
row at D 3.0875, whose value prints to 17 digits), median 3×10⁻¹⁷, more than 10⁻¹⁶ in 74 rows. After the fix every
Delta value is within half a unit of its last printed digit of the table's `Delta` column; before, 1950 were farther,
up to 9×10¹¹ units (the high-precision rows, printed to 60 digits and more).
