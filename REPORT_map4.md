# map4 (#1326), step 1 at D = 12: failed; step 2 not started

Written by Claude under Nathan Moinvaziri's direction. Status words as in AGENTS.md.

## Verdict (numerical evidence)

The bordered (h, A0) walk from solution 2 does not reach solution 3 at D = 12 on grid c20. Every walk stops at a wall at 6% to 9% of
the straight line, and a loop around solution 2 stops at half a turn. The wall sits at the same place for five frame rules and
step sizes down to 0.004. Newton's basin there is about 1e-3 of the line parameter, because F has no spectral gap (five singular
values between 1.4e-8 and 1.0e-7 beside the two forced). Whether the wall is also a true fold of the forced orbit is not decided.
Per t5's rule step 2 was not started.

## Commits (branch wip/i1326-map4)

| hash | what |
|---|---|
| 3f10cce5b | plane_map4.py, first version |
| 14c3246f9 | frame from the bordered plane, tilt cap, chord Newton with Euler predictor |
| f915b6cc5 | notes/PLANE_MAP_D4.md |
| last | index regeneration and REPORT_map4.md |

Raw: `I1326-map4-dh610/` at fa247308 of choptuik-large-d-raw2.

## Decisive lines

| run | last converged (line parameter) | stop |
|---|---|---|
| fixed singular-vector frame | 0.056 | diverged |
| refreshed every point | 0.082 | diverged |
| bordered plane | 0.088 | diverged |
| plane, tilt 0.05 | 0.062 | tryfail |
| plane, tilt 0.03, steps 0.004 to 0.008 | 0.062 | maxit, diverged |

Across the wall |s| goes from 2e-9 to 7e-8. Smallest singular value of the bordered matrix: 4e-10 to 1.6e-9 all along.
Commands: `plane_map4.py frame|walk|loop` exit 0; the runs ended with STOP: step below the minimum. `--mutate=swapv` exists but
was not run on a closed loop, since no loop closed.

## Not done

Period of solution 3 to 1e-8, loops around solution 3 and halfway, swapped-frame control on a loop, all of step 2. No
novelty claim. The notes have nothing wrong that I found. REPORT_scan4.md on this branch carries 16 prose lines over 120 (not mine).

## Findings row

tool-gap: bordered map at finite D has no gap in F (five singular values 1e-8 to 1e-7 beside the two forced), Newton basin 1e-3 of the line; needs a different continuation (numerical evidence).

## Proposed issue comment

Step 1 of map4 failed at D = 12: the bordered (h, A0) walk stops at 6% to 9% of the line from solution 2 to 3 under five frame rules, because F has no spectral gap and the Newton basin is about 1e-3 wide. Step 2 was not started. Branch wip/i1326-map4, raw I1326-map4-dh610.

relations.csv ids: none proposed.
