# A second choice of the higher harmonics behind the misfit map, D = ∞ (#1326)

## Verdict (numerical evidence)

- No second choice was found at 30 points of the map. The search carried 13 harmonics at the center (17 in the check),
  so it cannot see choices that need more. `MISS_BRANCH_THEORY.md` shows that second choices do exist.
- The backward over turning share of the misfit is settled at solutions 6 to 12 and 15. It lies 0.000 to 0.021 above
  the formula from the center. It is not settled at 1 to 5 or at 20.

Figures: `solver/inner_conv/data/miss_branch.svg` and `miss_share.svg`. Note: `notes/MISS_BRANCH.md`.

## Commits and raw output

Branch `wip/i1326-branch`, 18 commits over origin/main before the one that adds this file. Last: `13de423e2`.
Raw output: choptuik-large-d-raw2, `I1326-branch-mm5`, commit `4ea79019ea4f04291613c27334af12b9c8bff322`.

## Commands, exit codes, decisive lines

`miss_branch.py` unless another script is named.

| command | exit | decisive line | control | exit |
|---|---|---|---|---|
| `repro` | 0 | numbers 3.0 and 5.5: 49/49 rows equal; 0.5 within 3.6e-07 | `--mutate=conj` | 1 |
| `acheck` | 0 | harmonic 3 moves with A | `--mutate=dead` | 1 |
| `plant` | 0 | the planted second root is found | `--mutate=noplant` | 1 |
| `scan` | 0 | 30 points, 8160 starts, one solution at each | `--mutate=shift` | 1 |
| `zeros` (4 runs) | 0 | winding -3, 3 zeros | `--mutate=short` | 1 |
| `fit` | 0 | planted 0.4000 fitted 0.4000 | `--mutate=oneway` | 1 |
| `center` | 0 | formula at the line's centers | `--mutate=half` | 1 |
| `bound`, 6 points | 1 | norm 7.66 at (5.5, -2.4) | `--mutate=far` | 1 |
| `miss_share.py run --procs=0` | 0 | table written from the finished parts | | |
| `miss_share.py check` | 0 | ok | `--mutate=conj`, `order`, `half` | 1, 1, 1 |
| `plot_miss_branch.py --check` | 0 | the stored pictures match | `--mutate=drop` | 1 |

Lints: `proof_status_lint.py`, `check_links.py`, `check_csv_makers.py` and `check_la_sites.py` exit 0.
`wrap_prose.py --since origin/main` and `make_doc_index.py check` first exited 1; both exit 0 after the note was wrapped
and the indexes were rebuilt.

## Not done

- The share at solutions 13, 14, 16 to 19 and 30: the run was stopped for load. The formula gives 0.801 at 30.
- The bound fails at (5.5, -2.4). The rerun at 320 bits was stopped before it wrote a row.
- The bound was computed at 6 points, not at all 30. It is an estimate, and its balls (5.6e-21 to 7e-4) exclude nothing
  useful.
- The 1346 starts that did not converge say nothing either way.

## Wrong in existing notes

Nothing found.

## Relations

None refuted or sharpened. R162 is consistent with the zeros near solutions 8, 9 and 10 (net count 3). New row:

| column | value |
|---|---|
| topic | Structure of the problem |
| thing_a | backward over turning part of the misfit at a solution |
| thing_b | the field at the center |
| relation | The share is the second harmonic of 1/K over its mean, K = exp[(1/2ω) ∫ (E₀ − mean E₀) dθ]. |
| kind | law |
| status | numerical evidence |
| valid_for | solutions 6 to 12 and 15, D = ∞ |
| how_well | read value 0.000 to 0.021 above; not settled at 1 to 5 and 20 |
| source | notes/MISS_BRANCH.md |

## Proposed findings row

Numerical evidence: 8160 Newton starts with 13 harmonics at 30 points of the D=∞ misfit map found no second choice of
the higher harmonics that survives more harmonics and terms; choices needing more are not seen. The backward share of
the misfit is settled at solutions 6-12 and 15, 0.000-0.021 above the formula from the center.

## Proposed issue comment

At 30 points of the D = ∞ misfit map, Newton's method from 8160 starts with 13 harmonics at the center found no second
choice of the higher harmonics that stays with more harmonics and terms. The search cannot see choices that need more
harmonics, and `MISS_BRANCH_THEORY.md` shows that such choices exist. The backward share of the misfit, read from its
derivatives, is settled at solutions 6 to 12 and 15 and lies 0.000 to 0.021 above the formula from the center.
Branch `wip/i1326-branch`.
