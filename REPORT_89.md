# #89: a certified solution at finite D

## Verdict

At D = 300, 1000, 10000 and 100000 the second program certifies a solution, every harmonic, whose Δ enclosure holds the
stored Δ, and the join test shows it is the same solution as the first program's at all four. #89 is not closed as
written: the new code and note are not reviewed, nothing on the full equations reaches D 40 to 60 (lowest certified D
279.8 here, 200 with `nk_point.py` alone), and membership in Theorem B's basin is not shown.

| D | Z | r_min | r_max | Δ (rigorous enclosure) | (stored − midpoint)/radius |
|---|---|---|---|---|---|
| 100000 | 0.5070 | 8.69e-14 | 3.76e-10 | 1.64399749514006941681 ± 3.8e-14 | 3.9e-10 |
| 10000 | 0.5145 | 8.90e-14 | 3.46e-10 | 1.64493098975030440859 ± 3.9e-14 | 3.4e-10 |
| 1000 | 0.5914 | 1.15e-13 | 1.53e-10 | 1.65424085414589171646 ± 5.1e-14 | 1.1e-9 |
| 300 | 0.8136 | 4.09e-13 | 1.49e-11 | 1.67817101540087149599 ± 1.9e-13 | 6.9e-10 |

First program, same D (its own enclosures, rerun): Δ 1.6439974951 ± 7.2e-11, 1.644930990 ± 3.2e-10,
1.6542408541 ± 5.1e-11, 1.6781710154 ± 1.91e-11, radius 7.4e-11, 1.6e-10, 1.2e-11, 4.1e-11. The Δ balls overlap at all
four. Our zero is in its ball at all four; its zero is in ours at three (not at 300, where our ball is smaller).

## Commits

Branch wip/i89-finite-d, from b1e7dc032. This report is one more commit on top (to drop).

| commit | what |
|---|---|
| 10a80e1a6 | `nk_box_second.py` accepts an interval of e of zero width |
| be8d8ebcd | `nk_box_second_point.py` and its CSV |
| 77343717d | two more controls (overlap, cone) and the column \|Y(0, 1)\| |
| f2970c620 | `proof/A_finite_D.md` (120 lines); SOFTWARE.md file count from `make_doc_index.py write` |

Raw data: choptuik-large-d-raw, folder `I89-macm3`.

## Commands

Logs are in `I89-macm3/logs/`. Centers, certificates and `nk_point.py` runs, D in 100000, 10000, 1000, 300:

| command (log) | exit | decisive line |
|---|---|---|
| `nk_box_second.py centre`, e and e(1+1e-6) (`centre_D`, `centreoff_D`) | 0 ×8 | centers written |
| `nk_box_second.py interval` (`box_D`) | 0 ×4 | Z as in the table |
| `nk_point.py` (`nkp_D`) | 0 ×4 | CLOSES at all four |
| `nk_box_second_point.py` (`point_write`, `point_check`) | 0, 0 | PASS; "the records give it" |
| `… --mutate=stored` | 1 | stored Δ OUTSIDE at all four |
| `… --mutate=e` | 1 | not shown the same solution, at all four |
| `… --mutate=overlap` | 1 | Δ balls DO NOT overlap, at all four |
| `… --mutate=cone` | 1 | e‖c‖² 0.24 to 78, above ρ = 0.040 |

Repository checks on f2970c620 (`rc_*.log`), all exit 0:

| check | decisive line |
|---|---|
| `wrap_prose.py --since origin/main` | 0 of 220 files gained long prose lines |
| `proof_status_lint.py` | 0 lines listed |
| `check_links.py` | 0 broken |
| `make_doc_index.py check` (after `write`) | pass |
| `check_la_sites.py` | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 366 tracked CSVs, exit 0 |
| `hp/dd_parts.py check` | PASS |

## Not done

- No review of the zero-width edit, `nk_box_second_point.py`, `A_finite_D.md` or section 14 of
  `A_all_box_second.md`.
- Nothing at D 40 to 60 on the full equations; no statement about Theorem B's basin.
- The spacetime statement uses the norm of the center's field c. The change of c from center to solution (at most
  4.1e-13) is not bounded by code; e‖c‖² is at most 7.8e-3 against 0.040.
- The first program was not rerun on a second machine, and both programs ran on the same one.
- Issue: nothing posted, no label.

## Notes that disagree or lag

- The scoping note is `notes/P7_scope.md`, not `proof/P7_scope.md`.
- `P7_scope.md` gives n₀ = e^65 (lines 10, 39, 40, 60). README, PROOF.md §6 and B_chain.md §§15-17 give e^62.5. The new
  note uses e^62.5.
- `A_all.md` line 8 says the second program closes for D ≥ 2002. That is true but behind: it now reaches 279.8
  (unreviewed).
- `nk_point.py` at D 300 gives Z 0.7546, r 4.07e-11, Δ ± 1.91e-11. `A_all.md` §6 gives 0.7589, 4.2e-11, ± 1.95e-11. The
  program has later commits (e.g. 7ae929694, 127a62bd8), which is the likely cause; I did not test it.

## Forecast

Scored in `forecast.md`. The certificates closed and the controls failed as forecast. Misses: Z lower than forecast at
three D (0.51 to 0.59 against 0.60 to 0.70); r_max above 3e-10 at 100000 and 10000; the one failed cross-inclusion was
at D 300, not 10000.

## Proposed findings row

*certified* (not reviewed): at D = 300, 1000, 10⁴ and 10⁵ two programs certify the same DSS solution, every harmonic;
stored Δ lies in each enclosure (radius ≤ 1.9e-13). With the range certificate, one family for D ≥ 279.8. Corollary C
still needs Theorem A(∞), B for the full equations, n₀ within reach and the continuation below 279.8 (A_finite_D.md).

## Proposed issue comment

Certified at D = 300, 1000, 10000 and 100000 (branch wip/i89-finite-d, proof/A_finite_D.md, not yet reviewed). At each D
two programs enclose the same solution with every harmonic, and our stored Δ lies inside; at D = 300 it is
Δ = 1.67817101540087149599 ± 1.9e-13. The range certificates give one family for every D ≥ 279.8.

Not met: the D of 40 to 60 asked here (lowest certified 279.8, or 200 with the first program alone) and the basin of
Theorem B's construction. Section 5 of the note lists what Corollary C needs beyond this.
