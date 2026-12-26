# REPORT: solution 8 at every D (#1326), stopped 05:19 UTC 26 Dec on dh170

Stopped on t5's order (dh170 at load 20 to 25 is 8 times slower than the Mac mini). Nodes move to the Mac mini; RESUME_1326s8.md says how to go on. No polynomial, no held-out check, no `nodes_eight.csv` yet.

## Done

- Build: `ladder_newton_n.cpp` of e6704cab8 (66c6f010d), three builds (FL 4 IL 2, FL 5 IL 3, FL 6 IL 4) by `build.sh` (raw folder `scripts/`).
- Control, D = inf, M 33 J 170: Delta 1.0757192307, main's M 41 J 98 row 1.07571925561, diff -2.5e-8.
- D = inf grid, M 25/33/41/49 by J 170/210/250 (12 solves, all converged). omega does not depend on J at D = inf (same 16 digits).
  Delta: M 25 1.075725104001, M 33 1.075719230684, M 41 1.075719255585, M 49 1.075719255563. Steps -5.9e-6, +2.5e-8, -2.1e-11.
- D 56 (J 210): M 25 1.823748032896, M 33 1.823776289178, M 41 1.823764004266. Steps +2.8e-5, **-1.23e-5**. M 41 to 49 not measured.
  J 210 to 250 at M 25: +7.2e-10 in Delta. J 170 to 210 at M 25: -3.8e-5 (J 170 is wrong at D 56).
- Nodes (M 41, J 170, nice 10, one thread, load 18 to 25): see `nodes_one/nodes.csv` in the raw folder.

| D | Delta | seconds |
|---|---|---|
| inf | 1.075719255585 | 1777 (J 130 start) |
| 2668.2 | 1.091075841327 | 1833 |
| 682.33 | 1.135691845580 | 3797 |
| 314.917 | 1.205538857748 | 4699 |
| 67.2623 (J 210) | 1.693462368310 | 3941 |

## Findings

1. **M 41 is not enough at D 56.** The M 33 to 41 step is -1.2e-5 at J 210, far above t5's 1e-6. Raise D_low or use M 49 and M 57 at the low nodes (t5's 04:05 rule).
2. J 170 is wrong below D 80 (3.8e-5 at D 56, M 25); J 210 holds at M 25.
3. Cost on this machine: M 41 J 170 took 1833 to 4699 s; M 41 J 210 at D 56 took 3267 s. The grid at nice 19 was 2 to 5 times slower than forecast (forecast.md F4).
4. `ladder_n.py`'s solve adds `nice -n 10` to the caller's nice, so a caller at nice 12 ran at 19 until 03:50.
5. The static_assert is `GROW < 64 FL - 64`, weaker than t5's FL >= IL + 2. e3 is FL 5 IL 3 (ladder_n.py's comment says FL 4).
6. The start's inf M 25 J 210 state is BAD (residual 1.5e-5); I used the solved grid state.

## Not done

Nodes D 186.746 (killed at 87 min), 127.92, 96.5449, 78.3027, 60.6557, 57.1163, 56; the M 41 to 49 step at D 67.2623 (M 49 killed unfinished); held-out 300, 74, 63; M step near D 100 (done at inf); J step at the lowest D; M 41 to 49 step; the polynomial and its checks; notes section; lints.
