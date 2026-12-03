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
part is 0), `text_total` the old reading, kept for the controls. Seven files use it (`track_c.py`, `track_c_fold.py`,
`chain_vs_series.py`, `qd_remainder.py`, `form_s.py`, `jump.py`, `check_numbers.py`). `solver/basics/eeg_gap.py` stays
standalone and converts with `float()` on the line, as `solver/quadform/algfit.py` does.

`python3 hp/dd_parts.py check` (and `check_numbers.py`, check `parts_exact`):

| id | check | pass |
|---|---|---|
| P1 | 40 planted rows of four parts, the first with a first part whose text is 1.8×10⁻¹⁶ from its double; exact sums as fractions | `total()` equals every one exactly |
| P2 | the same rows read as text | the first row misses by at least 10⁻¹⁷ (the control: the artifact is visible) |
| P3 | `total()` against the text reading, first row | differ by at least 10⁻¹⁷ |
| S1 | every tracked `.py` outside the JSON sites | no `mpf` of a `Delta_q*`, `Delta_hi` or `Delta_lo` text |
| S2 | the eight fixed files | each imports `dd_parts` or converts with `float()` |

Controls that must exit 1: `--mutate=text` (P1 and P3 fail), `--mutate=source` (an old line added to `track_c.py`: S1
fails), and `--root=<export of the commit before the fix>` (S1 finds 11 lines in 8 files, S2 finds 8 files). S1 is a
pattern search: it finds `mpf(<name>["Delta_q0"])` and its f-string forms, not every way to parse a part.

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

`hp/sing_data.py:38` is on `wip/i1098-sing`, not in this branch: it reads `delta_all.csv` rows as text, and the same
one-line change fixes it (the diff is in #1165's report). It writes a JSON into the raw-data repository, not a file of
this one.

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

### Quoted numbers that move (`hp/parts_items.py`, 13 of 31 items)

Each is read from the old and the new output, rounded as the document rounds it.

| where quoted | item | quoted now | from the new code |
|---|---|---|---|
| README.md:551–552; notes/LARGE_D_WALL.md:623, 1512 | Δ(250) ± E | 1.684955205950 ± 8.1×10⁻¹¹ | 1.684955205949 ± 9.1×10⁻¹¹ |
| README.md:552; notes/LARGE_D_WALL.md:624, 1513 | Δ(300) ± E | 1.678171015417 ± 1.25×10⁻¹⁰ | 1.678171015416 ± 1.38×10⁻¹⁰ |
| README.md:552; notes/LARGE_D_WALL.md:625, 1513 | E(400) | 2.31×10⁻¹⁰ | 2.49×10⁻¹⁰ (Δ(400) 1.669658064111 and the limit 1.6438937453 ± 1.85×10⁻⁹ do not move) |
| notes/QUAD_DOUBLE.md:954–958 (table of 12.5) | quad-double minus series at D 68.5: 1/D deg 18, 1/D deg 20, 1/n deg 20 | +2.7×10⁻¹⁶, −4.3×10⁻¹⁶, −2.1×10⁻¹⁶ | +2.9×10⁻¹⁶, −4.1×10⁻¹⁶, −1.9×10⁻¹⁶ (the cells at D 71 and 73 do not move) |
| notes/LARGE_D_BASICS.md, 6.2 table, D 200 | chain − fit, degree 18 | +5.1×10⁻¹¹ | +5.2×10⁻¹¹ (the other 9 cells do not move) |
| notes/LARGE_D_WALL.md:665; README.md:2028 | fold bound at D\*ₚ 259.903 | 2.5 and 2.3×10⁻¹⁰ (the stored JSON has 2.54×10⁻¹⁰ for a > 0) | 2.8 and 2.5×10⁻¹⁰ (old code: 2.9 and 2.6) |
| notes/LARGE_D_WALL.md:674 | a = 0 reproduces the stored Δ(300), Δ(400), Δ∞ | 7×10⁻¹⁷ | 7.5×10⁻¹³, 5.6×10⁻¹⁴, 7.7×10⁻¹² against E 1.25×10⁻¹⁰, 2.31×10⁻¹⁰, 1.85×10⁻⁹ until `delta_series.csv` is regenerated; about 10⁻¹⁶ after |

The paper sources hold none of these (a `git grep` of their forms in `*.tex` finds nothing).

### Stored files in main whose values change once the fixed code is rerun

None of these was regenerated here: they carry quoted numbers in the README, which an agent does not edit, and the order
of regeneration is the owner's (the cascade is the one #1106 named).

1. `hp/data/delta_series.csv`: all 170 rows (`python3 track_c.py csv`, 1 min).
2. `hp/data/delta_all.csv`: the 12 rows of kind `series` (D 260, 270, 280, 290, 310–350, 370–390), copied from 1 by
   `export_delta_all.py` (needs the raw-data tree); then `all_values.csv` and `named_values.csv` if they hold those rows
   (`make_all_values.py`; not checked).
3. `hp/data/track_c_fold.json`: stale already; regenerating it makes the note's fold bounds quote the code's.
4. The quoted numbers above, and the constants of `check_numbers.py` in `proposed_readme` and `series_rows`, which
   compare the quoted values with (1) and fail at the new values once it is regenerated.

Unchanged by the fix: `hp/data/chain_fit_vs_series.txt` (and `_plant`), `delta_qd.csv`, `delta_dd.csv`, every JSON
site's output, and everything that reads `Delta` columns or `float()` parts.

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

No README, paper or other table edit, no regeneration of a stored file, no change to a Δ. The proposal for the owner:
regenerate 1 to 3 in that order, then update the quoted numbers in the table above and the constants in
`check_numbers.py`, then run `check_numbers.py --selftest` on a machine with `hpkernel`.
