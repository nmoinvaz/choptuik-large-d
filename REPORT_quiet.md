# REPORT: do solutions 2, 3 and 4 share one reversal at D 4? (#1326)

**Verdict.** On the past light cone, yes: one reversal, and a static quiet interval between reversals whose length is
what differs. At the center, no: the pulse still sharpens from solution 2 to 4 and no interval is flat, so the overlay
bar fails there. The limit k -> infinity was therefore not posed and the step of the period is not explained.
Numerical evidence, three solutions at one D.

| Overlay, largest difference of neighbors | (1,2) | (2,3) | (3,4) | fall | bar 2 |
|---|---|---|---|---|---|
| past light cone | 0.407 | 0.0205 | 0.0024 | 8.6 | met |
| center | 1.154 | 0.386 | 0.286 | 1.35 | missed |

| Quiet interval on the cone, solution | 2 | 3 | 4 |
|---|---|---|---|
| least \| \|G\| - 1/sqrt 2 \| | 1.95e-2 | 1.26e-3 | 2.70e-4 |
| half period in ln r minus length with deviation < 0.05 | 2.280 | 2.273 | 2.266 |

Note: `notes/QUIET_INTERVAL.md`. Figure: `solver/newmath/quiet_interval.svg`.

## Stages

1. Clock: done. dlnN/dt = -(mu + d3/2), F = -(d4 / 2 sqrt 2) T/N. Matches hp to 2.1e-12 (center), 3.1e-13 (cone).
2. Overlay: done, fails as worded (center). Unchanged with M 128 and 192 for solutions 3 and 4.
3. Quiet interval: done. Static solution on the cone. Its static rates do not describe the deviation (ratio 0.34 and 1
   against 1.2e-4 for a planted mode). Two real rates show instead: -5.4 to -5.6 onto the plateau, +1.5 to +1.6 off it.
   The field drifts: 1/sqrt 2 per unit ln r on the cone, 1.01 to 1.35 per unit ln T at the center (solution 4).
4. Limit: not run, since its condition is that stage 2 passes.

## Commits on wip/i1326-quiet (from origin/main aaa4a237d)

    bc0a22ab4 newmath: check the center clock of RT states against hp at D 4
    d2794f0e4 newmath: overlay the reversals of solutions 1 to 4 at D 4
    14a3ccc52 newmath: measure the quiet interval of solutions 2 to 4 at D 4
    046300db4 notes: say what solutions 2 to 4 at D 4 share and what they do not
    0a515e9fe notes: add the finer-grid check of the overlay at D 4

The last commit on the branch adds this file only. Raw: choptuik-large-d-raw2, `I1326-quiet-mm5/` (b4a10397).

## Commands and exit codes

`Q` and the arguments are as in section 5 of the note. All rerun from a fresh CSV: it is byte-identical to the tracked
one. The two
files of the first raw repository are not checked out in this machine's shared clone, so `clock` read them from
copies made with `git show origin/main:<path>`.

| Command | Exit | Decisive line |
|---|---|---|
| `clock` | 0 | PASS clock F 2.14e-12, G 3.09e-13 (bar 1e-6) |
| `clock --mutate=sign` | 1 | FAIL clock F 1.24 |
| `clock --mutate=norm` | 1 | FAIL clock F 0.965 |
| `clock --mutate=rho` | 1 | FAIL clock G 8.95e-2 |
| `overlay` | 1 | FAIL center fall 1.35; PASS cone fall 8.62 |
| `overlay --mutate=max` | 1 | FAIL center 1.48, cone 1.18 |
| `overlay --mutate=swap` | 1 | FAIL center 0.74, cone 0.12 |
| `overlay`, finer grids | 1 | same six differences within 1e-8 |
| `quiet` | 0 | PASS planted 1.21e-4, cone, length spread 0.014 |
| `quiet --mutate=value` | 1 | FAIL cone; FAIL length spread 3.65 |
| `quiet --mutate=gamma` | 1 | FAIL planted 0.200 |
| `plot --check` | 0 | quiet_interval.svg is current |
| `plot --check --mutate=move` | 1 | quiet_interval.svg DIFFERS |

`wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`,
`check_csv_makers.py` and `solver/proof/check_la_sites.py` each exit 0. `make_doc_index.py write` also changed one
count in SOFTWARE.md. No script needs an 80-bit longdouble.

## Weak points

- Stage 2 has no forecast: the differences were looked at before one was written. Not a blind test.
- The exchange control is weak. It reverses the two differences, so it fails whenever the plain run passes.
- Stage 3 forecast: (a) and (c) held, (b) was wrong (the static rates hold on neither side).
- Solution 4 at M 192 stops at max|F| 2.1e-20, above rtshoot's 1e-24 bar, so rtshoot says NOT SOLVED.
- The overlay looks only at the center and the cone. Nothing between them was analyzed.

## Not done

- The one-reversal limit problem and its w (forecast 1.3175 +- 0.0005: not tested).
- The step of the period, and J going up by 1.32, 1.35, 1.39 at D 4 and 2.0 at D 7 to 10.

## Wrong in the notes

Nothing found.

## Proposed findings row

At D 4 solutions 2, 3, 4 share one reversal on the past light cone, with a static interval |dphi/dln r| = 1/sqrt 2
between reversals; half period minus its length is 2.28, 2.27, 2.27. At the center the pulse still sharpens (neighbor
difference 0.386, 0.286), so no high-k limit was posed. Numerical evidence (#1326, notes/QUIET_INTERVAL.md).

## Proposed issue comment

Solutions 2, 3 and 4 at D 4 share one reversal on the past light cone, but not at the center.

| Largest difference of neighbors, aligned at the reversal | (2,3) | (3,4) |
|---|---|---|
| past light cone | 0.0205 | 0.0024 |
| center | 0.386 | 0.286 |

On the cone the field rests near the static scale-invariant solution between reversals. The half period minus the
length of that rest is 2.28, 2.27, 2.27, so the higher solutions rest longer. At the center no interval is flat and the
pulse keeps sharpening, so the high-k limit was not posed and the step of the period is not explained. Numerical
evidence, three solutions at one D. Details: notes/QUIET_INTERVAL.md.
