# Notes against the findings and tables (#1326): record of the pass

## Verdict

The notes now agree with each other and with the findings on the points below, on branch `wip/i1326-tidy` (from
origin/main 729e81100, which had not moved by the end). One thing is wrong and not fixed: **`period_every.py check` now
fails**, so the verdict of `notes/PERIOD_EVERY.md` is stale (item 1 under "Left for judgment"). 142 comparisons (one row
each, some of several numbers) from the verdicts of 52 notes were made against CSV files by script; after the fixes none
differs (*numerical evidence*: a reading check, not a recomputation).

## Commits

| commit | what |
|---|---|
| af1d6863c | stage 1: statements on modes, steps and numbering |
| 6b9b6bfeb | stage 2: notes cite the findings that replaced withdrawn ones |
| 146a16dbc | stage 3: the authorship line, 111 lines in 110 files |
| 1c0357985 | stage 4: ECHO_LADDER |
| 45629a2c6 | stage 4: MODE_TONES, REVERSAL_SWITCH |
| be21657c8 | stage 4: REVERSAL_FORMULA |
| cc90ac47f | stage 4: REVERSAL_CORE |
| c2731eba2 | stage 5: MODE_REACTION |
| 0245e8752 | stage 5: LIGHT_RAYS |

## Commands

Run from the repository root with one thread, `nice -n 19`. Logs are in `out-tidy/final/`, `s4/` and `s5/`.

| command | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since origin/main` | 0 | 0 of 444 files gained prose lines over 120 (this file included) |
| `proof_status_lint.py` | 0 | 0 lines listed, 59 results in the reference |
| `check_links.py` | 0 | 3990 links checked, 0 broken |
| `check_terms.py` | 0 | 47 texts, 41 words: PASS |
| `make_doc_index.py write`, then `check` | 0, 0 | check: pass (write changed nothing) |
| `check_csv_makers.py` | 0 | 1388 tracked CSVs, 157 registry rows |
| `solver/proof/check_la_sites.py` | 0 | 3638 sites, 0 left |
| `check_numbers.py` (wrapper, see below) | 1 | 3304 of 3306 checks pass |
| `check_numbers.py --selftest` (wrapper) | 1 | 3306 of 3306 reject a shifted value; 38 of 38 input mutations rejected |
| `s4/compare.py REPO` | 0 | 64 comparisons in 24 notes, 0 differ |
| `s4/compare.py REPO --mutate=plant` | 1 | 2 differ (both planted numbers) |
| `s5/compare5.py REPO` | 0 | 78 comparisons in 28 notes, 0 differ |
| `s5/compare5.py REPO --mutate=plant` | 1 | 2 differ (both planted numbers) |
| `solver/newmath/period_every.py check` | 1 | E010: worst miss 0.37493% over 3417 rows (bar 0.01%): FAIL |

`check_numbers.py` cannot run whole here: two checks need multidouble, which needs a Rust build. The wrapper
(`s1/check_no_md.py`) skips the checks that raise ImportError (`f64_dinf_range`, `f64_dinf_exact`). The two failures are
audit counts that follow from the skip (computed 20 and 3, quoted 0). The self-test also reports one audited margin in
`data/float64_audit.csv` (`b7_flow_chain`, `ln n0`) that is not `margin(unit, quoted, err)`; this branch changes neither
that file nor `check_numbers.py`. Whether it shows on a full run elsewhere was not checked.

## Left for judgment (nothing changed for these)

1. **`notes/PERIOD_EVERY.md` is stale.** The formulas were fitted on 2026-12-28. `hp/data/solutions_all_D.csv` has grown
   since (solutions 4 and 5 were carried lower, among others). E100, E030, E010, L303, L31 and L35 all miss their bars.
   E010 is over its 0.01% on 21 of 3417 rows: solution 4 on 10 rows from D 4 to 4.9 (up to 0.375%, not mentioned in the
   verdict), solution 5 on 5 rows from D 6 to 6.8, solution 6 on 3 rows, solution 2 on 1 (D 4, 0.18%, mentioned), 8 and
   11 on 1 each. The verdict's "3377 rows to 0.0090%" and "`check` exits 0" no longer hold. A refit or a reworded
   verdict is needed. The check also stops at its planted test here (multidouble).
2. `notes/ECHO_LOWER.md` "by at most 0.19": `echo_lower.csv` has 0.193821, just over the bound.
3. `notes/MODE_COUNT_RULE.md` "between k − 1.27 and k − 1.04": the smallest c in `mode_rule_constant.csv` is 1.0379.
4. `notes/RING_THRESHOLD.md` section 9 "the largest M at D 4 is 1.22": true for s = 0 (1.221) and 0.5 (1.215); s = 1
   gives 1.235.
5. `notes/CHAIN_BEND.md` verdict "to 0.15": holds for solutions 7 to 11; `chain_bend_derive.csv` also has solutions 5
   and 6, at 0.169 and 0.173. "Within 5% of a step" is 0.0515 at solution 11.
6. 36 other "written ... Anthropic" places have other wording than the line the task names (dated "Written 2026-.. by
   Claude (Anthropic) under ...", lines written for a session, two with a model's name, one quotation). They are listed
   in `s1/authorship_dry.txt`. A second commit can change the dated ones the same way if wanted.

## Proposed text for files not edited

1. `findings.csv` F1243: "go in even steps to 1.4%" → "go in even steps to 1.6%", or mark it superseded by F1344.
2. `findings.csv` F1358 and `FINDINGS.md`: "solution 3 within 2.6e-3 from D 3.2 to 5.5" → "from D 3.2 to 5.4" (the miss
   is 3.7e-3 at D 5.5). `notes/FORMULAS.md` says "come close at D 3.2 to 5.5" with no bound and was left.
3. `findings.csv` F1368 and `FINDINGS.md`: "varies by 18 to 70 %" → "varies by 18 to 69 %".
4. `paper/light/main.tex` line 112: "Nothing is computed between $D=10$ and 45." → "Between $D=10$ and 45 only the
   scalar type at $\ell=2$ is computed, and it decays."
5. `paper/family/main.tex` line 280: "For solutions 3 and 4 we did not search for complex rates, so there the count is a
   lower bound." → for solution 4 a winding count finds exactly the seven at λ from 0.21 to 5.0 and no complex one that
   keeps the constraint (F1376), with λ below 0.21 not settled; only solution 3's count is a lower bound (F1176).

## Stage 1: GAPS.md section C

| items | outcome |
|---|---|
| 3, 4, 5, 6, 7, 8 | fixed in the notes (4 and 5 also have proposed text above) |
| 1, 2, 9, 10, 11, 12, 13, 16 | already right in the notes (16 also has proposed text above) |

For item 7 the numbers are from `s1/meet.py`: over solutions 7 to 10, k/(D − 2) at the meeting spreads 0.16% and
(Δ/Δ∞) 0.89% (2.26% with `--mutate=drift`).

## Stage 2: mentions of withdrawn findings

76 rows of `findings.csv` have `superseded_by`. They are named 15 times in tracked .md files outside `FINDINGS.md` and
`video/` (`s1/superseded.py`; .tex files were not scanned). Line numbers are those before the fix.

| place | withdrawn → newer | outcome |
|---|---|---|
| notes/FORMULAS.md:516 | F1347 → F1353 | fixed |
| notes/FORMULAS.md:534 | F1140 → F1167 | fixed |
| notes/FORMULAS.md:843 | F1096 → F1108 | fixed |
| notes/LOW_D_FORM_S.md:88 | F578 → F662 | fixed |
| notes/PAPERS_AUDIT.md:124 | F1042 → F1068 | fixed |
| proof/A_all_modes_shift.md:140 | F1140 → F1167 | fixed |
| notes/DERIVED_PERIOD.md:145 | F282 → F287 | already right |
| notes/FORMULAS.md:36 | F1158 → F1343 | already right |
| notes/FORMULAS.md:880, 882 | F1096 → F1108 | already right |
| notes/LOW_D_FORM_S.md:494 | F578 → F662 | already right |
| notes/NEAR_SECOND.md:97 | F396 → F397 | already right |
| notes/NEW_MATH.md:303 | F1140 → F1167 | already right |
| proof/B1_ustar_M_review.md:109, 110 | F910, F877 → F926 | already right |

## Stages 4 and 5: slips fixed

| note | text had | table gives |
|---|---|---|
| ECHO_LADDER | solution 4's lowest D 3.9 | 3.15 |
| MODE_TONES | 5 to 14%; cells +14%, +10%, +5% | 4 to 15%; +13%, +8 to +12%, +4% |
| REVERSAL_SWITCH | at D 8 | at D 8.25 |
| REVERSAL_FORMULA | D 3.2 to 5.5 | to 5.4 (3.7e-3 at 5.5) |
| REVERSAL_CORE | 18% to 70%; a cell 1.70 | 18% to 69%; 1.69 |
| MODE_REACTION | 4×10⁻⁵ between M 25 and 29 | 4.8×10⁻⁵, so 5×10⁻⁵ |
| LIGHT_RAYS (body) | a step 0.919 | 0.918 |
| LIGHT_RAYS (body) | first rate −l to within 0.03 | 0.043 at vector l = 12 |

## Not done

- Numbers that a script computes and no CSV holds were not recomputed: among others the fits' slopes in RING_END and
  RING_STAY, the medians in LIGHT_RAYS_HIGHER, the fall factor in TURNOVER, the radius in CHAIN_BEND, the flux-to-leak
  ratio in RING_WAVES_CAUSE, κ_c in STEP_FIXED_D, and the rates in DERIVED_RATES and DERIVED_PERIOD.
- MODE_FIELD_DD's −0.0565 at (120, 43) is in no CSV the note names (`mode_field.csv` has the (140, 51) block).
- Notes past the 80th most recently changed were not compared.
- `period_every.py` was not refitted.

One side effect, undone: running `solver/newmath/plot_even_steps.py` rewrote the tracked `even_steps.svg`; it was
restored with `git checkout`.

## Proposed findings row

Status *numerical evidence*:

> Reading the notes against findings and tables found one stale result: the period formulas of period_every.py, fitted
> 2026-12-28, now miss their bars on the grown table of solved periods (E010 by up to 0.375 % against 0.01 %, on 21 of
> 3417 rows, mostly solutions 4 and 5 at low D).

## Proposed issue comment

> The notes were checked against findings.csv and their tables on `wip/i1326-tidy`: contradictions and citations of
> withdrawn findings fixed, the authorship line shortened, and the verdicts of 52 notes compared with their CSV files.
> Open: `period_every.py check` now fails because the table of solved periods grew after the fit (E010 misses its 0.01%
> on 21 of 3417 rows, up to 0.375%), so PERIOD_EVERY.md needs a refit or a new verdict. Proposed text for F1243, F1358,
> F1368 and two paper sentences is in the pass's record.


## Stage 4: comparisons, notes 1 to 40

| note | quantity | text | table | same |
|---|---|---|---|---|
| FOURTH_SOLUTION_RT | Delta at D 3.2 | 19.906982977 | 19.90698300000 | yes |
| FOURTH_SOLUTION_RT | Delta at D 3.15 | 20.268843785 | 20.26884400000 | yes |
| FOURTH_SOLUTION_RT | lag and % at D 3.15 | 0.24, 1.2 | 0.2390, 1.166 | yes |
| AXI_LOWD | f2 reached at D 3.5, 3.4; % off linear | 0.16, 0.15, 3.1 | 0.1634, 0.1485, 3.120 | yes |
| RING_RESONANCES | overshoot % | 25, 32, 21 | 25.15, 31.72, 20.73 | yes |
| RING_RESONANCES | ends low by, in D | 0.036, 0.048 | 0.03597, 0.04817 | yes |
| RING_RESONANCES | solution 1's extra pair, end | 3.0296 | 3.029643 | yes |
| REVERSAL_PUSH | two tails, solutions 3, 4, % | 21, 18 | 21.32, 17.93 | yes |
| REVERSAL_PUSH | two tails, solution 5, % | 52 | 52.27 | yes |
| REVERSAL_PUSH | with the wave, % | 13, 11 | 12.80, 10.91 | yes |
| REVERSAL_PUSH | states meeting 5 % | 10, 85 | 10.00, 85.00 | yes |
| REVERSAL_PUSH | solution 5 with wave, % | 29 | 29.38 | yes |
| REVERSAL_PUSH | first harmonic within % | 5 | 4.70 | yes |
| REVERSAL_PUSH | g on the cone within % | 5.2 | 5.180 | yes |
| ECHO_LADDER | lowest D, solution 2 solved, any | 3.00009, 3.00005 | 3.0000889, 3.0000498 | yes |
| ECHO_LADDER | lowest D, solution 3 | 3.0017 | 3.001700 | yes |
| ECHO_LADDER | lowest D, solution 4 | 3.15 | 3.1500 | yes |
| ECHO_LADDER | lowest D, solution 5 | 6 | 6.00 | yes |
| ECHO_LADDER | lowest D, solution 6 | 7.4 | 7.400 | yes |
| ECHO_LADDER | lowest D, solution 7 | 9.3 | 9.300 | yes |
| ECHO_LADDER | lowest D, solution 8 | 11.6 | 11.600 | yes |
| ECHO_LADDER | lowest D, solution 9 | 17.7 | 17.700 | yes |
| ECHO_LADDER | lowest D, solution 10 | 18 | 18.00 | yes |
| ECHO_LADDER | lowest D, solution 11 | 19.5 | 19.500 | yes |
| SECOND_SOLUTION | lowest D | 3.00005 | 3.0000498 | yes |
| PERIOD_CLOSURE | one turn to, D 3.3 to 5.4 and up to 7.5 | 0.022, 0.044 | 0.02190, 0.04409 | yes |
| PERIOD_CLOSURE | step of h, %, at D 3.4, 4, 5, 6 (highest pair) | 2.2, 0.5, 0.6, 1.4 | 2.249, 0.538, 0.583, 1.392 | yes |
| WAVES_HIGHER | solution 2 ends, l = 2 to 64 | 4.607, 4.190, 3.997, 3.895, 3.836, 3.801 | 4.60660, 4.19010, 3.99720, 3.89510, 3.83640, 3.80130 | yes |
| REVERSAL_SWITCH | solution 1 and magnet at D 4 | 0.817, 0.865 | 0.81714, 0.86455 | yes |
| REVERSAL_SWITCH | gap to the magnet at D 8.25 | 0.14 | 0.1413 | yes |
| REVERSAL_SWITCH | gap to the magnet at D 60 | 0.57 | 0.5691 | yes |
| REVERSAL_SWITCH | D where the second hump is born | 3.1997 | 3.199721 | yes |
| REVERSAL_CORE | F varies by, % | 18, 69 | 17.79, 69.49 | yes |
| REVERSAL_CORE | least F, solutions 1 to 4 at D 4 | 1.95, 1.65, 1.52, 1.42 | 1.9528, 1.6519, 1.5156, 1.4233 | yes |
| REVERSAL_FORMULA | solution 3 area miss, 1e-3 | 2.6 | 2.515 | yes |
| REVERSAL_FORMULA | solution 4 area miss, 1e-3 | 1.5 | 1.453 | yes |
| REVERSAL_FORMULA | extrapolation miss, 1e-4 | 1, 6.4 | 1.12, 6.400 | yes |
| REVERSAL_FORMULA | solution 4 at D 3.4, 1e-4 | −6.2 | -6.182 | yes |
| L2_LINE | solved mean at D 4 and 3.95 | −0.017, 0.015 | -0.01739, 0.01520 | yes |
| RING_STATIC | turns = rate x wait + constant at D 3.4 | 0.558, 1.017, 0.046 | 0.55761, 1.01686, 0.04594 | yes |
| RING_STATIC | solution 1's turns at D 3.4 | 1.049 | 1.04947 | yes |
| RING_STATIC | rate at D 3.2, 3.3, 3.4, 3.6 | 0.87, 0.66, 0.56, 0.45 | 0.8687, 0.6559, 0.5576, 0.4476 | yes |
| ECHO_LOWER | spread of L and W at a fixed dot | 0.19, 0.29 | 0.1938, 0.2883 | yes |
| ECHO_LOWER | spread at a fixed distance from the top | 4.7, 9.2 | 4.662, 9.163 | yes |
| MODE_TONES | averaged misses, solutions 2 to 15 | 0.064, 0.154 | 0.06366, 0.15389 | yes |
| MODE_TONES | corrected misses, solutions 2 to 15 | 0.005, 0.064 | 0.00541, 0.06383 | yes |
| MODE_TONES | growth steps too large, % | 4, 15 | 3.97, 14.59 | yes |
| MODE_COUNT_RULE | pairs away in lam', solutions 2 and 15 | 0.83, 0.61 | 0.8331, 0.6099 | yes |
| MODE_COUNT_RULE | -Re nu from k - ..., up to k = 125 | 1.27 | 1.2646 | yes |
| MODE_COUNT_RULE | -Re nu to k - ..., up to k = 125 | 1.04 | 1.0379 | yes |
| MODE_COUNT_RULE | top mode, k = 2 and 100 | 0.187, 0.1695 | 0.18731, 0.169506 | yes |
| MODE_COUNT_RULE | tones to %, position and spacing | 1.4, 1.7 | 1.354, 1.747 | yes |
| RING_MAP | solution 1's rings meet at D | 3.46268 | 3.4626800 | yes |
| LIGHT_TURNS_COLLAPSE | echoing solution's turns over pi | 3.46, 4.08, 5.15, 6.12, 8.23, 11.52 | 3.4630, 4.0810, 5.1460, 6.1230, 8.2320, 11.5240 | yes |
| LIGHT_TURNS_COLLAPSE | bump ring below p*, % at D 3.44 and 4 | 19.1, 7.3 | 19.062, 7.302 | yes |
| LIGHT_TURNS_COLLAPSE | shell ring below p*, % at D 3.44, 3.8, 4 | 13.3, 3.7, 0.49 | 13.250, 3.749, 0.4880 | yes |
| WHY_TWO_LOBES | candidate's starts, l = 3, 4, 6, 8 | 3.627, 3.573, 3.539, 3.526 | 3.62727, 3.57252, 3.53900, 3.52595 | yes |
| WHY_TWO_LOBES | solved starts, l = 3, 4, 6, 8 | 3.673, 3.604, 3.555, 3.535 | 3.67300, 3.60400, 3.55500, 3.53500 | yes |
| SCALAR_WAVES | onsets, l = 2, 3, 4, 6, 8 | 3.97, 3.67, 3.60, 3.555, 3.535 | 3.9729, 3.6734, 3.6037, 3.55499, 3.53522 | yes |
| SCALAR_WAVES | Re lambda, l = 2 at D 4 | −0.0174 | -0.017388 | yes |
| OUT_OF_ROUND_EDGES | D_l table | 3.9729, 3.6734, 3.6037, 3.5727, 3.5550, 3.5352, 3.5241 | 3.972860, 3.673430, 3.603720, 3.572680, 3.554990, 3.535220, 3.524140 | yes |
| NO_ECHO_FORMULA | beta_1 | 0.9102721693 | 0.910272169339 | yes |
| RINGS_MERGE_WAVES | Re lambda at D_end, l = 4 to 256 | 0.270, 0.341, 0.399, 0.448, 0.485, 0.523, 0.551 | 0.26987, 0.34053, 0.39913, 0.44799, 0.48524, 0.52292, 0.55137 | yes |
| RING_WAVES | leading rows not converged at D 3.8, 4, 5 | 28, 33 | 28.00, 33.00 | yes |

## Stage 5: comparisons, notes 41 to 80

| note | quantity | text | table | same |
|---|---|---|---|---|
| CHAIN_FINITE_D | meeting D of solutions 2, 3, 4 (medians of the fits) | 19.2, 25.7, 32.3 | 19.235, 25.707, 32.276 | yes |
| DOT_SLOPE | slopes passing the bar | 38, 40 | 38.00, 40.00 | yes |
| DOT_SLOPE | three-term series' meetings in x | 25.1, 34.8, 44.0, 52.9 | 25.094, 34.821, 44.006, 52.903 | yes |
| MODES_FINITE_D | growing modes of solutions 2 and 3 | 3, 5 | 3.00, 5.00 | yes |
| MODES_FINITE_D | lowest D of solutions 2 and 3 | 46.1, 48.8 | 46.145, 48.799 | yes |
| MODES_FINITE_D | solution 4: count and D range | 7, 55.0, 2934.8 | 7.00, 55.014, 2934.830 | yes |
| MODES_FINITE_D | solution 5: count and D range from 100 | 9, 104.6, 2174.5 | 9.00, 104.602, 2174.460 | yes |
| MODES_FINITE_D | known modes off at D 55.2 | 0.31 | 0.3100 | yes |
| MODES_6_7 | growing spherical modes, solutions 6 to 11 | 11, 13, 15, 17, 19, 21 | 11.00, 13.00, 15.00, 17.00, 19.00, 21.00 | yes |
| MODES_6_7 | fastest spherical rate, solutions 6 to 10 | 4.331879, 4.843937, 5.351770, 5.856136, 6.357586 | 4.33187882, 4.84393740, 5.35177016, 5.85613593, 6.35758577 | yes |
| MODES_6_7 | growing tensor waves at l = 2 | 2, 4, 6, 8, 10 | 2.00, 4.00, 6.00, 8.00, 10.00 | yes |
| MODES_6_7 | growing tensor waves at l = 3 | 0, 0, 2, 4, 6 | 0.00, 0.00, 2.00, 4.00, 6.00 | yes |
| MODES_6_7 | growing tensor waves at l = 4 | 0, 0, 0, 0, 2 | 0.00, 0.00, 0.00, 0.00, 2.00 | yes |
| MODES_6_7 | fastest tensor rate at l = 2 | 0.332, 0.844, 1.352, 1.856, 2.358 | 0.33188, 0.84394, 1.35177, 1.85614, 2.35759 | yes |
| PULL_AVERAGE | R with harmonic 0 only, k = 2 to 10 | 0.24, 0.32 | 0.2382, 0.3169 | yes |
| PULL_AVERAGE | R with H = 2 and the top of H = 4 | 0.09, 0.93, 1.23 | 0.0893, 0.9297, 1.2341 | yes |
| PULL_AVERAGE | closed curve's first tone | 1.56, 1.64, 1.07, 1.10 | 1.5584, 1.6413, 1.0711, 1.0982 | yes |
| PULL_STRENGTH | R at large k | 0.936 | 0.93594 | yes |
| PULL_STRENGTH | slope at k = 2 and 12 | −31.0, −19.4 | -31.034, -19.361 | yes |
| RING_END | D where the two rings come together | 3.4627 | 3.462695 | yes |
| RING_END | wave-end misses, l = 8 to 128, % | 13.4, 7.4, 4.5, 2.9, 2.1 | 13.443, 7.429, 4.502, 2.861, 2.081 | yes |
| RING_STAY | wave-end misses with the rule's D_end, % | 11.6, 6.4, 3.8, 2.3, 1.6 | 11.597, 6.355, 3.781, 2.303, 1.584 | yes |
| RING_STAY | map's miss of the five counts within, % | 0.01 | 0.0092 | yes |
| LIGHT_RAYS_HIGHER | ring table, solution 1 | 3.3, 3.5, 0.7692, 0.6667, 0.3620, 0.3745 | 3.300, 3.500, 0.769200, 0.666700, 0.362000, 0.374500 | yes |
| LIGHT_RAYS_HIGHER | ring table, solution 2 | 3.73125, 3.83125, 1.1552, 1.0922, 0.6642, 0.6632 | 3.7312500, 3.8312500, 1.155200, 1.092200, 0.664200, 0.663200 | yes |
| LIGHT_RAYS_HIGHER | ring table, solution 3 | 3.85, 3.9, 1.6216, 1.5789, 0.7704, 0.7695 | 3.8500, 3.900, 1.621600, 1.578900, 0.770400, 0.769500 | yes |
| VECTOR_WAVES | last vector wave to stop, l = 4 | 3.52 | 3.5240 | yes |
| VECTOR_WAVES | vector l = 2 stops | 3.48 | 3.4791 | yes |
| RING_WAVES_SECOND | growth ends, l = 2, 4, 8, 16 | 3.551, 3.540, 3.521, 3.504 | 3.55110, 3.53960, 3.52100, 3.50430 | yes |
| RING_WAVES_SECOND | growth ends, l = 32, 64, 128 | 3.491, 3.482, 3.476 | 3.49146, 3.48221, 3.47575 | yes |
| RING_WAVES_SECOND | vector type stops between | 3.478, 3.524 | 3.47760, 3.52380 | yes |
| RING_WAVES_SECOND | input's share of the fall, two energies, % | 19, 29, 84, 96 | 19.13, 29.27, 84.29, 96.23 | yes |
| FIRST_ORDER | second solution's slope at M = 3, 5, 7 | 17.9907, 16.2714, 17.0459 | 17.990679, 16.271410, 17.045947 | yes |
| FIRST_ORDER | omega_1 at M = 3, 5, 7 | −53.2788, −46.0244, −47.7567 | -53.278780, -46.024414, -47.756745 | yes |
| FIRST_ORDER | distances from the fitted slope | 1.090, −0.629, 0.145 | 1.08998, -0.62929, 0.14525 | yes |
| TURNOVER | tops of solutions 1, 2, 3 | 3.7557, 3.1924, 3.0675 | 3.755730, 3.192360, 3.067450 | yes |
| TURNOVER | forecast tops of 4, 5, 6 | 3.027, 3.013, 3.008 | 3.02725, 3.01343, 3.00832 | yes |
| TURNOVER | forecast s, range | 0.65, 0.76 | 0.6452, 0.7610 | yes |
| LADDER_LAW | verdict table, n = 30 | 0.0018, −0.0038, 0.0092, 0.0028, 0.0058, −0.0108, 0.0037, 0.0033 | 0.001822, -0.003802, 0.009152, 0.002803, 0.005795, -0.010784, 0.003665, 0.003303 | yes |
| LADDER_LAW | verdict table, n = 40 | 0.0042, −0.0064, 0.0167, 0.0042, 0.0114, −0.0221, 0.0062, 0.0053 | 0.004230, -0.006377, 0.016650, 0.004161, 0.011435, -0.022071, 0.006210, 0.005269 | yes |
| LADDER_LAW | verdict table, n = 50 | 0.0069, −0.0085, 0.0236, 0.0048, 0.0171, −0.0340, 0.0083, 0.0067 | 0.006936, -0.008498, 0.023565, 0.004804, 0.017082, -0.034021, 0.008315, 0.006651 | yes |
| LADDER_LAW | verdict table, n = 75 | 0.0014, −0.0043, 0.0092, 0.0010, −0.0010, −0.0011, 0.0039, 0.0027 | 0.001427, -0.004331, 0.009228, 0.001007, -0.001033, -0.001127, 0.003901, 0.002669 | yes |
| LADDER_LAW | verdict table, n = 100 | 0.0037, −0.0076, 0.0177, 0.0005, −0.0030, −0.0027, 0.0070, 0.0040 | 0.003750, -0.007588, 0.017712, 0.000469, -0.003041, -0.002670, 0.006981, 0.004029 | yes |
| MODE_TONES_FINITE_D | averaged sq at the lowest D (stack) | 0.83, 0.70, 0.64 | 0.8258, 0.7013, 0.6351 | yes |
| MODE_TONES_FINITE_D | lowest D of the three | 18.06, 24.48, 30.54 | 18.0580, 24.4812, 30.5369 | yes |
| MODE_TONES_FINITE_D | solved sq there | −0.02, −0.01, −0.01 | -0.0225, -0.0143, -0.0143 | yes |
| MODE_TONES_FINITE_D | slope ratio | 2.4, 2.8 | 2.382, 2.824 | yes |
| PAIR_PULL | listed runs within | 0.0053 | 0.005300 | yes |
| PAIR_PULL | rule too low close to the axis | 0.003, 0.008 | 0.00270, 0.00760 | yes |
| OUT_OF_ROUND_PUZZLE | rate at D 4 | −0.017385, 0.537400 | -0.01738537, 0.53740039 | yes |
| SECOND_BRANCH | D of the fold | −0.0546625, −16.294 | -0.054662500, -16.29408 | yes |
| SECOND_BRANCH | omega on the second branch near e = -0.0456 | 27 | 27.06 | yes |
| SECOND_BRANCH | pole bound from omega scans, 1e-11 | 7 | 6.65 | yes |
| STEP_FIXED_D | limit of s n^1.5 at D 10 and 18 | 15.14, 14.57 | 15.1441, 14.5690 | yes |
| RING_WAVES_SECOND | rates apart from the first program within | 0.0011 | 0.001104 | yes |
| RING_WAVES_SECOND | flux and 2 Re lambda reproduced, 1e-4 and 1e-3 | 6, 7 | 5.80, 7.31 | yes |
| RING_WAVES_CAUSE | flux through x = 1 at l = 4 | 0.24, 0.83, 1.53, 2.79 | 0.2442, 0.8322, 1.5293, 2.7869 | yes |
| MODES_FINITE_D_DD | complex pair at D 40.5 | 2.000929, 0.098086 | 2.00092939, 0.09808608 | yes |
| MODES_FINITE_D_DD | two real rates at D 38 | 2.076218, 1.916025 | 2.07621848, 1.91602527 | yes |
| LADDER_LAW | solved Delta at 75 and 100 | 0.462308, 0.407594 | 0.46230757, 0.40759399 | yes |
| LADDER_LAW | steps of omega^2 and A^2 | 2.191, 4.357, 2.137, 4.286, 2.105, 4.245 | 2.19143, 4.35711, 2.13692, 4.28635, 2.10534, 4.24487 | yes |
| CENTER_SHIFT | held solves at four frequencies | 0.033, 0.003 | 0.03260, 0.00280 | yes |
| CENTER_SHIFT | misses between solutions | 0.08, 0.53, 0.001, 0.114 | 0.0776, 0.5286, 0.00130, 0.11410 | yes |
| MODE_REACTION | roots against solved rates, solutions 2, 3, 4 | 2, 9, 3 | 2.31, 8.65, 2.98 | yes |
| MODE_REACTION | movement between M 25 and 29, 1e-5 | 5 | 4.79 | yes |
| HORIZON_RULE | third harmonic's share of \|B\|, % | 86, 103 | 86.45, 102.94 | yes |
| CONNECTION_LAWS | J - 2k at D = infinity | 1.71, 28.5 | 1.7083, 28.466 | yes |
| CHAIN_FINITE_D | series with leading power 1 (within 0.12) | 25, 28 | 25.00, 28.00 | yes |
| LIGHT_RAYS | starts per state and D range | 7200 | 7200.00 | yes |
| LIGHT_RAYS | D range of the stored states | 4, 67.74 | 4.00, 67.7422 | yes |
| LIGHT_RAYS | cone exponent against 1 - x, 1e-8 | 3 | 3.20 | yes |
| LIGHT_RAYS | shifts off the flat ladder, largest | 0.12 | 0.1176 | yes |
| LIGHT_RAYS | step between rungs | 0.86, 0.97 | 0.8564, 0.9651 | yes |
| CHAIN_BEND | limit's T against the closed form, solutions 7 to 11 | 0.15 | 0.1373 | yes |
| RING_THRESHOLD | crossing D for s = 0, 0.5, 1 | 4.63, 4.59, 4.49 | 4.6300, 4.5857, 4.4888 | yes |
| RING_THRESHOLD | largest M at D 4, s = 0 | 1.22 | 1.2208 | yes |
| RING_THRESHOLD | ring before the black hole, % of p* | 7.3, 0.49 | 7.302, 0.4883 | yes |
| RING_THRESHOLD | largest turning angle at D 4 and 5, over pi | 1.88, 2.07, 1.49 | 1.8796, 2.0666, 1.4852 | yes |
