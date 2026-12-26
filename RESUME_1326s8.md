# RESUME: solution 8 nodes (#1326), from dh170 at 05:19 UTC 26 Dec

Raw folder `I1326-s8-dh170` of choptuik-large-d-raw holds the scripts (`scripts/`), the states and `forecast.md`. Branch `wip/i1326-s8` holds the solver (e6704cab8 stop rule) and the node tools of `wip/i1326-ninth`.

1. Build with `scripts/build.sh` (edit the gmp/mpfr include paths). The M >= 29 solves use the FL 5 IL 3 build.
2. Node D (D_low 56): 56, 57.1163, 60.6557, 67.2623, 78.3027, 96.5449, 127.92, 186.746, 314.917, 682.33, 2668.2, inf. Held-out: 300, 74, 63.
3. Finished at M 41 J 170: inf (also M 33 J 170 for the M step), 2668.2, 682.33, 314.917 and 67.2623 (at J 210) (states `nodes_one/*.npz`, `grid_inf/`). 186.746 was killed unfinished.
4. `scripts/nodes2.py OUT D[:M49|:M33]...` solves each D once (M 41; J 170, J 210 below D 80) from the polynomial through the four nearest states and writes `OUT/nodes.csv`; several copies share `OUT/claims/`. `:M49` adds the M 41 to 49 step (`OUT/msteps.csv`). Edit the hardcoded paths (`O`, `EXE`, the solver dir).
5. **Decide D_low first.** The M 33 to 41 step at D 56 is -1.23e-5 at J 210 (above t5's 1e-6), so either raise D_low or solve the low nodes at M 49, and D 56 also at M 57 for its error. J 210 below D 80 (J 170 is off by 3.8e-5 at D 56, M 25); 250 at the lowest node.
6. Then: `hp/delta_nodes.py` (from `wip/i1326-ninth`) for the polynomial, held-out and leave-one-out checks, `--mutate` (node moved by 1e-6) and `--mutate=swap` (exit 1 each), write `solver/inner_conv/data/nodes_eight.csv`, name its maker in a tracked script, then the notes section and the lints of the task.
7. Solves on dh170: one thread each, at load 20 to 25 they took 1800 to 4700 s (M 41 J 170) and 3270 s (D 56 M 41 J 210).
