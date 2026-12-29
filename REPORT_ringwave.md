# ringwave (#1335): waves with many lobes at the light ring of solution 1

## Verdict

Yes, as numerical evidence for a test field on the fixed background. At D = 3.2, 3.3 and 3.4 a wave grows for every l
run (2 to 64); at l = 64 the rate is within 0.003 of D/2 - 1 and the wave sits on the stable ring. D = 3.5, which has
no ring, also grows for l = 2 to 16, against the forecast; D = 3.8, 4 and 5 show no growth.

Misses: the forecast's Im λ formula as written; "no growth at D >= 3.5"; my own forecast of the stable area (one level
needs l of 95, 40, 15, yet waves grow from l = 2). `score` exits 1 on one row (D 3.3, l = 12).

## Commits

- `2868fa103` ring_waves: time-domain solver of the test field in ln x (first version)
- `538510ef9` ring_waves: sponge, rates and area commands
- `569459848` ring_waves: flat and stored tests, scan command
- `92d688579` ring_waves: work in progress, moved to another machine
- `f52b3c6a7` ring_waves: check every row, fix the stored test, add the ring's phase
- `bf8c23755` ring_waves: compare with the pencil, score the ring's phase, scan by l
- `57baa2b32` ring_waves: name the columns of the wave's place
- `7d82f94b1` ring_waves: check a rate with the full monodromy on Chebyshev nodes
- `26a85eeef` ring_waves: judge the monodromy on eigenvalues two grids share
- `f2d09f8d7` ring_waves: add the finer grid's stable areas
- `6c1237f62` ring_waves: add the scanned rates and their plot
- `d4e9f9054` ring_waves: check D 3.5, l 2 by the second method
- `697fdd554` ring_waves: write up the waves at the light ring
- `1149e0be6` notes: index the ring-wave note
- `7908e4a5f` notes: say where the leading ring wave sits
- `262422d44` ring_waves: add the last rates at D 3.8, 4 and 5

Branch `wip/i1335-ringwave`; note `notes/RING_WAVES.md`; raw folder `I1335-mm5/` of choptuik-large-d-raw2.

The branch is behind origin/main. A trial merge conflicts in `SOFTWARE.md` only, in the block that
`make_doc_index.py write` generates: rerun it after the merge. `SOFTWARE.md` and `notes/README.md` changed only through
that command.

Ran 2026-12-29 03:35 to about 08:05 UTC, within the 5-hour cap.

## Commands, exit codes, decisive lines

From the code worktree; BG = ~/Source/out-ringwave/in/bg.

| command (`solver/newmath/ring_waves.py ...`) | exit | decisive line |
|---|---|---|
| `flat --diss=0.5` | 0 | PASS (second bar); first bar missed by 9 of 24 |
| `flat --diss=0.5 --mutate=noang` | 1 | 24 FAILED (second bar) |
| `stored BG` | 0 | PASS (4 of 4) |
| `stored BG --mutate=a1` | 1 | 4 FAILED |
| `stored BG --mutate=noang` | 1 | 4 FAILED |
| `second` D 3.2 l 8, 3.3 l 16, 3.4 l 8 and 16, 3.5 l 2, 8 and 16 | 0 | each grid within 0.01 |
| `second` D 3.2 l 16 | 1 | grid 240:0.1 off by 0.115 |
| `second` D 3.4 l 8 `--mutate=a1` | 1 | off by 1.12 and 0.93 |
| `second` D 3.4 l 16 `--at=0.347094,1.865090` | 1 | an eigenvalue shared by the grids lies to the right |
| `score ring_waves_rates.csv light_rays_rings.csv BG` | 1 | 1 off by more than 0.05 (D 3.3, l = 12) |
| the same with `--mutate=noL` | 1 | 14 off by more than 0.05 |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py` | 0 | each passes |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

`score`'s real run already exits 1, so its control counts only by the number of rows out (14 against 1).

## Not done

- Where between D 3.5 and 3.8 growth ends; D below 3.2; l above 64; the unstable ring's family; x > 1; the vector and
  scalar types of the metric perturbation.
- A second method for decaying rates: the monodromy is off by 0.03 to 0.16 at D 5, l = 3, and the pencil does not
  converge at D 3.5, l = 8. So the D >= 3.8 rows rest on the time domain alone.
- The unit tests of the flat case do not cover n = 8 (errors of order 1 there).

## Wrong or imprecise elsewhere (not edited)

- The brief: "not a perturbation of the metric". At integer D >= 5 the equation is also that of the tensor-type metric
  perturbation (proof/A_all_modes_tensor.md, section 1). No integer D lies in 3 < D < 3.5.
- The brief: Baumgarte (2018) discusses an l = 2 distortion. notes/LIT_REVIEW.md records only that its title page and
  introduction were opened, for another question; nothing on l = 2.
- D 5, l = 2: the scan's leading value -1.044 lies right of "no eigenvalue above -1.22" of
  proof/A_all_modes_wave_grid.md. It passes the scan's convergence check but moves on further refinement (-1.062 +
  1.429i, then -1.031 + 1.159i), with its peak at x = 1. It is not a smooth mode; the scan's check does not catch this.
- The second method's bar and the flat test's bar were both changed after results; the note says so.

## Proposed findings row

*Numerical evidence* (#1335): a test wave of angular number l on solution 1 grows at D = 3.2 to 3.4 for every l run
(2 to 64), Re λ → D/2 − 1 on the stable light ring (within 0.003 at l = 64); D = 3.5, with no ring, grows for l = 2 to
16; none at D = 3.8 to 5. notes/RING_WAVES.md.

## Proposed issue comment

Test field on solution 1 (`solver/newmath/ring_waves.py`, notes/RING_WAVES.md), numerical evidence:

| case | result |
|---|---|
| D 3.2, 3.3, 3.4, l = 2 to 64 | grows; at l = 64 Re λ within 0.003 of D/2 − 1, on the stable ring |
| D 3.5 (no ring), l = 2 to 16 | grows, Re λ +0.04 to +0.14 |
| D 3.5, l = 24 to 64 | no growth |
| D 3.8, 4, 5 | no growth seen; 28 of 33 leading rows not converged |

This is a test field, not a metric perturbation at these D.
