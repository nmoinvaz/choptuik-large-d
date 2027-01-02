# modeall (#1326), 2027-01-02

## Verdict

**None of the three items gives a law of K.** The action to the center's point is now computed at solutions 8 to 100.
Whether ln|K| = c + ln ω + action holds is **open**: the ln|K| it was tested on is off by up to about 0.2 in ln above
solution 20 (F1506). Whether the action depends on ω alone is **not settled** either: at a held shape it reads to
about 0.3, and the test needs about 0.03.

```
what stands                                              what does not
action at 8 and 28..100 from the states   [solid]        "relation refuted" (sent earlier)   withdrawn
solution 8's point, spread 0.001          [solid]        "solution 100 missed by 0.116"      tests nothing
point at 12, 16, 20                       [weak]         item 1's ln|K| table above 20       suspect, same step
action at a held shape                    [+- 0.3]       pure number                         not started
```

## What changed since the earlier messages

- I called the relation refuted, and solution 100 was scored as missed. Both used ln|K| readings that F1506 has since
  corrected. The action values do not use them and stand, so they can be set against the corrected reading as it is.
- Item 1's table applies A(S) at one real S, which is the step F1506 names. I have not rechecked it against a corrected
  reading, since none is on a branch yet.

## Item 2

- At 8 the reader had the wrong point. The right one is −1.08 + 1.90i, steady to 0.001.
- `solver/inner_conv/data/sing_action.csv`: the action is 1.830 at 8, 2.471 at 28, 2.669 at 36 and 3.261 at 100.
- g = ω²(C² − C₀²)η near S = −S₀: g/(1−η)² is flat near 0.48 for η 0.09 to 0.18. The limit is not readable (ωη < 2).
- No ω^(3/2) and no 3π term comes out of the theory as it is.

## Item 3

`data/sing_action_held.csv`, action from 90 to 110 terms, F = 3, 6, 12. Ranges over choices, not bounds.

| state | ω | ℓ | all terms | 90 to 110 terms |
|---|---|---|---|---|
| solution 28 | 9.049 | 6.033 | 2.471 | 2.31 to 2.72 |
| held | 9.049 | 5.733 | not read | 2.04 to 2.43 |
| solution 36 | 9.996 | 6.197 | 2.669 | 2.50 to 2.98 |
| held | 9.996 | 5.519 | not read | 2.62 to 2.86 |

- The held series are noise from about term 125. At ℓ = 5.519, 320 bits, octo-double and 125 written digits did not
  move this. The cause is not known. A cut of the solve at 500 powers is my guess and is not tested.
- At 110 terms solution 28's three F agree at 2.61 to 2.72, and its full value is 2.47. Agreement of F means nothing
  here.
- The forecast (solution 36's 2.669 within 0.03 if the action depends on ω alone; I expected 2.55 ± 0.1) is not scored.

## Commits (`wip/i1326-modeall`)

| commit | what |
|---|---|
| 96c8cb7c1 | each solution's own mode factor taken off its readings (item 1) |
| 49ce1af17 | the point next to the center and the action to it |
| 42a0e5941 | the action at every solution, and g |
| 7846ffadd | note `ACTION_TO_CENTER.md` |
| b2cec50db | indexes regenerated |
| 95a88ff53 | held shapes |
| baf9b6c4e | the relation left open |

Raw: choptuik-large-d-raw2 39857d03, `I1326-modeall-m3/` (held states and logs).

## Commands, from `solver/inner_conv`

| command | exit | decisive line |
|---|---|---|
| `sing_action.py check` | 0 | point missed by 0.0e+00, value by 3.8e-14: ok |
| `sing_action.py check --mutate=coef` | 1 | value missed by 1.0e-06: FAIL |
| `sing_action.py check --mutate=scale` | 1 | point missed by 2.4e-05: FAIL |
| `sing_action.py check --mutate=map` | 1 | value missed by 9.6e-01: FAIL |
| `sing_action.py held ...` (`out-modeall/held.sh`) | 0 | 36 rows |
| `sing_action.py g ...` | 0 | rerun identical to the stored CSV |
| root: `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| root: `proof_status_lint.py`, `check_links.py` | 0 | 0 lines listed; 0 broken |
| root: `make_doc_index.py check`, `check_csv_makers.py` | 0 | pass |
| `solver/proof`: `check_la_sites.py` | 0 | 0 left |

`sing_action.py table ...` (`out-modeall/table.sh`) wrote `data/sing_action.csv`.

## Found on the way

- `ladder` stops on the largest absolute step over all coefficients, which reach 5e36. A tolerance of 1e-85 cannot be
  met, and the run then writes nothing. I lost 67 minutes to it.
- `ladder` writes octo-double states with 80 of their 127 digits (`num.rs`, `DIGITS`). It did not matter here.
- The shared raw2 clone does not pull: it holds an untracked `I1326-s6log-macm3/` that the remote also has. I left it
  and committed from a worktree.

## Proposed findings row

numerical evidence: the action to the singular point next to the center is read at D = ∞, solutions 8 to 100 (1.830 at
8, 3.261 at 100). ln|K| = c + ln ω + action is open, its ln|K| being off above solution 20. At a held shape the series
is clean to about 110 terms, which reads the action to 0.3 only.

## Proposed relations

No row confirmed, sharpened or refuted (R258 and R263 read). One new row:

```
Structure of the problem,size of the near part at D = ∞,action from the center to its next singular point,"ln|K| = c + ln ω + the action, c one number for every solution.",law,open,"D = ∞, solutions 8 to 100","rest −0.25 to −0.07 on a reading of ln|K| at fault above solution 20",,,notes/ACTION_TO_CENTER.md,
```

## Proposed issue comment

The action to the singular point next to the center is now computed at D = ∞ for solutions 8 to 100. Whether
ln|K| = c + ln ω + action holds is open until ln|K| is read again above solution 20. Whether the action depends on the
frequency alone is not settled: at a held shape the series only reads it to about 0.3. See `notes/ACTION_TO_CENTER.md`.
