# Moving pictures of the growth dots (#1326)

## Verdict

Done: three moving pictures and one still of solutions 2 to 10, the table, the check and the note. The two lowest dots
meet on the drawn curves for every solution but 8, whose pictures stop at D 60.66: its only run below that, D 56,
misses the 0.008 cut (8.4e-3) although it shows the dots already met.

Branch `wip/i1326-movies`. Open `notes/DOTS_MOVE.md` for the four pictures.

## Commits

| Commit | Title |
|---|---|
| 8f1ea652b | newmath: table the growth dots of solutions 2 to 10 as D falls |
| 9a8beca5f | newmath: draw the growth dots moving as D falls |
| 9a35889e0 | docs: index notes/DOTS_MOVE.md |
| c12fcc9c5 | newmath: give each check of dots_move.py a control that must fail |

The last commit of the branch adds `REPORT_movies.md` (this file), to be dropped.

## Commands

From the repository root. `R` is `I1326-pair-pull` extracted from raw2's `origin/main` (last commit touching it
99e6e07), `S` is `~/Source/out-movies/in/spectra`.

| Command | Exit | Decisive line |
|---|---|---|
| `dots_move.py table --raw=R --spectra=S` | 0 | 169 runs read, 101 used, 648 rows |
| `... table --mutate=drop` | 1 | 17 growing rates, want 19 |
| `... table --mutate=rate` | 1 | pair_pull_rates.csv row not in the raw runs |
| `dots_move.py draw` | 0 | 76, 384, 377, 389 kB |
| `dots_move.py --check` | 0 | PASS: largest miss 2.1e-04, largest jump 0.314 of a step |
| `... --check --mutate=shift` | 1 | largest miss 1.0e-02 |
| `... --check --mutate=swap` | 1 | jump 2.089 of a step |
| `dots_move.py meet` | 0 | table in notes/DOTS_MOVE.md |
| `wrap_prose.py --since origin/main` | 0 | 0 of 390 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py write`, `check` | 0, 0 | check: pass |
| `check_csv_makers.py` | 0 | 950 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

Frames were read in headless Chrome at 6 times per movie, light and dark. No run took more than 10 minutes, so there
is no `forecast.md`.

## Where I did not follow the task to the letter

- **Curve through the pair.** It interpolates the sum and the squared half gap, not the sum and the product. With the
  product, the interpolation error of the sum squared lands in the gap: solution 3 met at D 25.40 against 25.707
  solved. With the half gap it meets at 25.73.
- **Movie in D has no 1.5 s stop.** Its nine meetings are at different D. Each panel gets a ring as its dots meet.
- **First move of each dot.** It has no two earlier moves, so it is checked backward from the next two solves.
- **High dots.** Past the half period a swing repeats. Dots 2 and up stay on their chain in `Im`; the listed value is
  in `Im_listed`, a column the task did not ask for.
- **Source for dots 6 and up.** `pair_pull_rates.csv` stops five dots above the pair, so the table reads the full
  lists of the same raw runs, and checks its 301 usable rows against them.
- `chain_finite_new.csv` is not read: its solved rows are in `chain_finite_modes_new.csv`.

## Not done, or weak

- **Not reproducible from a clone:** the 16 spectra of `in/spectra` that the table uses (solutions 5 to 10) are in
  neither raw repository; I compared all 27 files there by content hash. `draw` and `--check` need only the table.
- The jump bar passes narrowly: 0.314 against 0.333, solution 10 at D 78.30, next to its meeting.
- Solution 8 is not shown meeting.
- The meeting D are read from interpolated curves, not solved. For solutions 2 to 5 they are within 0.03 of the
  solved values in the notes.

## Against the notes

- `notes/PAIR_PULL.md` section 4 lists solution 7's meeting as "not solved", with 51.8 from the pull rule. The spectra
  in `S` have the pair swinging at D 54 and real at D 52, so the solves put it between them (curve: 52.93), about 1.1
  above the rule.
- The task says the runs pass the meetings of solutions 2 to 10. Within the 0.008 cut they do not for solution 8.

## Proposed findings row

numerical evidence (#1326): on curves through solved D, the two lowest growth rates of solutions 2–7, 9 and 10 meet at
k/(D−2) 0.116 to 0.138 (D 19.25, 25.73, 32.29, 38.99, 45.88, 52.93, 67.39, 74.61). Solution 8 has not met at D 60.66,
its lowest run within the cut. Pictures: notes/DOTS_MOVE.md.

## Proposed issue comment

Moving pictures of the growth dots for solutions 2 to 10 are in `notes/DOTS_MOVE.md`. The two lowest meet for every
solution but 8, which is drawn to D 60.66 because its D 56 run misses the exact-rates cut.

| Criterion | Verdict | Number |
|---|---|---|
| Table, exact rates within 0.008 | met | 101 runs, 648 rows |
| Each run gives 2k − 1 growing rates | met | 101 of 101 |
| No dot jumps over a third of a step | met | 0.314 |
| Drawn dots equal the table to 1e-3 | met | 2.1e-4 |
| Each file below 400 kB | met | 389 kB at most |
| Through every meeting | not met for 8 | D 60.66 |

No raw folder: no new solves.

## Recommended tasks

- **Push the spectra behind dots_move.csv.** What: put the 16 `in/spectra` files into a raw2 folder. Why: the table
  cannot be rebuilt from a clone. Accept: `table` from fresh clones gives a byte-identical CSV. Needs: the machine
  that holds the solves.
- **Solution 8 below D 60.66.** What: a spectrum near D 56 to 59 with exact rates within 0.008. Why: its meeting is
  the only one not drawn. Accept: exact rates within 0.008 and the two lowest rates real, or a stated D where they
  still swing. Needs: a converged state there.
