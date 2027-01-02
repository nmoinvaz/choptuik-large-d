# The (h, A0) plane map at finite D: step 1 at D = 12 stopped at a wall

Written by Claude under Nathan Moinvaziri's direction. Status words as in AGENTS.md.

`solver/newmath/plane_map4.py` solves `F(x; h) + s1 v1 + s2 v2 = 0` with the amplitude A of the field at the center held at A0 and
h held, over the weighted square system of `flow_period`, and logs s = s1 + i s2 and the smallest singular value of the bordered
matrix at each point. Raw output: `I1326-map4-dh610/` of the raw-data repository (step1/).

## Result (numerical evidence)

Step 1 (D = 12, from solution 2 toward the (h, A0) of solution 3 on a straight line) was not passed. Every walk stops at a wall
short of 9% of the line, and a loop of 0.007 by 0.0036 around solution 2 stops at half its turn.

| frame rule | steps in the line parameter | last converged | what stopped it |
|---|---|---|---|
| two smallest singular vectors, fixed | 0.01 to 0.03 | 0.056 | diverged, then step below 0.001 |
| the same, refreshed at every point | 0.01 to 0.03 | 0.082 | diverged |
| bordered plane (F^-T of the phase and amplitude rows) | 0.01 to 0.03 | 0.088 | diverged |
| the plane, tilted at most 0.05 rad per point | 0.01 to 0.03 | 0.062 | tryfail, diverged |
| the plane, tilted at most 0.03 rad per point | 0.004 to 0.008 | 0.062 | maxit, diverged |

The wall is at the same place for every frame and step size. Before it |s| is 2e-9 and smooth. Within 1e-3 of the line parameter |s|
jumps to 1e-7 and Newton does not converge. The smallest singular value of the bordered matrix stays between 4e-10 and 1.6e-9 all
along, so the bordered system never becomes singular in a way the frame could cure.

## Cause

F has no gap: its smallest singular values at solution 2 are 1.4e-8, 1.9e-8, 3.3e-8, 4.9e-8, 1.0e-7 (the first, 1.7e-13, is the gauge).
Forcing two of these directions leaves five of the same size. The solve amplifies by about 1e9, and the Newton basin in (h, A0) is
about 1e-3 of the line parameter wide, while the line is 0.25 long in h. With 30 to 90 s per point near the wall, crossing needs
far more points than the 3 h allowed. Whether the wall is also a true fold of the forced orbit is not decided: `try` fails at some
of the trial points, but the converged side looks smooth.

Not done: the bar on the period of solution 3 (1e-8), the loops around solution 3 and halfway, the swapped-frame control on a
closed loop, and all of step 2 (D = 4).
