# Report: tones (#1326), branch wip/i1326-tones

## Verdict

The growth dots are tones of the echo-averaged equation (*numerical evidence*). Averaged tones miss the dots of solutions 2 to 12 and 15 by 0.07 to 0.15 in lam'; second-order correction cuts that to 0.005 to 0.064. The solution 20 forecast, committed before scoring (097b2de00), missed nine float64 solves by 0.0047 to 0.0147 (corrected). The ladder's step and bend come out with nothing fitted: frequency steps from the exact elliptic curve match the solved ones to 0.4% (solution 20), growth steps are 5 to 14% too large. Not derived: the WKB quantization, the reason for the constant |lam'_top| u_s of about 0.175 that ends the list at k − 1 dots, dot 1's growing miss, and the front dot (the 2 x 2 block with its twin helps at solutions 6 and 10, fails at 3).

## Commits (tip: see `git log`, last commit REPORT_tones.md)

| commit | what |
|---|---|
| 63ace5304, b16e682b4 | mode_tones.py: averaged, corrected, table, unfold checks |
| 097b2de00 | forecast of every tone of solution 20 (the record; unchanged since) |
| 1fea8a14d | score against t5's float64 solves |
| 7608dff52 | table of solutions 2 to 12 and 15, steps rung by rung |
| 257180eda, 536bfb68a, 8201babda | `leading`, `leadscore`: elliptic-curve route for 6, 10, 20 |
| 455a38442 | `ends`: the top tone against u_s |
| 73e4cb752 | `turning`: roots of c0² = 4 lam' u |
| 3756621df | `front`: the front tone with its twin |
| ed340f8ea | forecast of solution 15 (written after its solved dots were stored; not blind) |
| 9dbe62a23 | `graph` and mode_tones_steps.svg |
| 8f51a0610 and the commit after it | solution 50's leading tones in `ends` |
| 8fb16c5aa, b6d34139a, a38d93a9e, 3d05aa369 | notes/MODE_TONES.md, CSV makers, controls, index |

## Commands and exits

All run on dh170-fedora, venv-1326s5 (flint 0.9.0), one thread each, nice 10.

| command | exit | decisive line |
|---|---|---|
| `check --states=DIR` | 0 | 7 PASS, solution 3 corrected miss 0.0158 |
| `check ... --mutate=c1` / `half` / `fold` / `recur` / `sign` | 1 each | each prints FAIL |
| `leading --mutate=c1` | 1 | no tone with growth above 1.9 |
| `ends` / `ends --mutate=shift` | 0 / 1 | ratio 1.0890 / 1.2733 against the 1.12 bound |
| `turning` / `turning --mutate=c1` | 0 / 1 | arg u_t smallest at the top tone (−141.8, −143.9, −146.4 deg) / at tone 1 |
| `front` k = 6, 10 | 0 | miss 0.184 to 0.113, 0.114 to 0.0905 |
| `front` k = 3 | 1 | 0.262 to 0.671, worse (a real result, not a fault) |
| `front --mutate=sign` k = 6 | 1 | miss 1.416 |
| `graph` / `graph --mutate=swap` | 0 / 1 | picture differs from the steps CSV |
| `check_csv_makers.py`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `wrap_prose.py --since origin/main`, `check_la_sites.py` | 0 each | |

## Not done

* WKB: no quantization condition. No turning point inside the series disc (roots at |v| 1.02 to 1.06); closed-form roots lie at |u|/u_s 3.3 to 25 on several log sheets (notes section 4).
* Solution 50 leading run (J 480, unit tones-lead-50): finished in 48 min (forecast 1.5 h); 45 tones, top |lam'| u_s 0.1687, continuing the fall of the constant. No solved dots at 50 to score against.
* Item 2: the small number behind the second-order miss is not identified (the next order was not computed). Dot 1's growing miss is not explained; the distance to the front twin's pole falls only 8%.
* Item 4: the k − 1 count and |lam'_top| u_s are numerical evidence and a conjecture, not derived.
* Item 5: the front tone's miss is the size a twin coupling gives at 6 and 10, and not at 3.
* `mode_tones_solved_20.csv` is hand-entered from t5's float64 solves.
* The issue's `running` label and "started" comment were not added (t5's job).

## Wrong or odd in the repo

Nothing wrong found. The hashes of the states of solutions 8 to 11 differ from the `mode_field.csv` entries (M25 and M41 variants used). The in/ scripts of the task use private /Users/nathan paths.

## Proposed findings row (at most 400 characters)

mode_tones (#1326): the growth dots are tones of the echo-averaged equation; second order leaves misses 0.005 to 0.064 (solutions 2 to 12, 15) and a blind forecast of solution 20 missed by 0.005 to 0.015; elliptic-curve c0 gives the Im L step to 0.4% and the growth step 5 to 14% high; top tone has |lam'| u_s about 0.175; WKB and the front dot not settled. *numerical evidence*

## Proposed issue comment

Tones, branch wip/i1326-tones (notes/MODE_TONES.md, solver/newmath/mode_tones.py). The dots of solutions 2 to 12, 15 and 20 are tones of the averaged equation: misses 0.07 to 0.15 averaged and 0.005 to 0.064 with second order. The solution 20 forecast committed before scoring missed nine float64 solves by 0.0047 to 0.0147. The step of the ladder and its bend follow from c0 of the exact elliptic curve alone: Im L steps to 0.4% at solution 20, growth steps 5 to 14% high. The list ends at k − 1 dots with |lam'_top| u_s between 0.172 and 0.196; this is numerical evidence only. WKB was not completed (no turning point in the series disc), and the front dot is only partly explained by its twin.
