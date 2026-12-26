# Solution 5 on 48 points: D 45, 46, 47, 74 (#1326)

Status: numerical evidence, tied tail. The rows are `hp/data/points_1326s5up.csv`, made by `hp/points_1326s5up_csv.py`
from the stage states of the raw folder I1326-1326s5up (`points_walk.py`: ladder_reduce.py walk, kf 5, 9, 13, tail 5).
They are independent checks of the series solver's solution 5. Every row holds the high harmonics of p1 tied to the
state's own quotients, so none is a solve with every harmonic free.

| D | M | kf | Delta | error (kf 5 to 9 change, a size) |
|---|---|---|---|---|
| 45 | 48 | 9 | 1.9180441161992292123 | 5.1e-9 |
| 46 | 48 | 5 | 1.9025119658770705854 | none (one stage) |
| 47 | 48 | 9 | 1.8876756059356513449 | 4.9e-9 |
| 74 | 48 | 9 | 1.6431440706271613958 | 2.4e-9 |

The kf 13 stage finished at no D (D 74 and D 45 were in it; a per-D time cap had ended D 47).
D 46 is the stored state of I1326-owntails-fleet/dh610 (kf 5), reproduced by a run from it to 5.8e-19.
Checks of each row: the center check `horizon_ks_check.py --kc2=420` (ks 500 and 650, kc 330 and 420) moved 0.0 at D 45,
46, 47 and 74 (first node 0.15, last node 0.7, bound 1e-24). The table's own check is coarse: with four rows it compares
the two interior rows with the polynomial in 1/(D-2) through the others (misses 1.7e-6 and 3.2e-6, bar 1e-5), and its
control `--mutate=bump` exits 1. No constraint residual (ham.json) was made. No value was checked on 64 points, at last
node 0.8, or with `--shift=1e-4`.

## Cost
One 48-point solve at one thread costs about 7900 s for the kf 5 stage and 4450 s more for kf 9, about 5 h per D. A
start from the old-tail 32-point states converged only linearly and gave no root at D 120 (10737 s); D 63 and D 250
showed the same and were stopped.

## sixth_grid.py on solution 5 (hp/sixth_grid.py of wip/i1326-s6-all, ce90a8c29)
It holds the weak directions of one Jacobian. Solution 5 at D 46 has a slow direction of rate 1005 that they do not
contain, so no step converges. The run from the stored state is a null check.

| start | target | guess miss in Delta | result |
|---|---|---|---|
| D 46 | D 46 | 0 | solved, change 3.8e-33, 439 s |
| D 46, `--mutate=ties` | D 46 | 0 | exit 1, not solved (Delta does not move) |
| D 46 | D 47 | 1.5e-2 | fails at once |
| D 47 and D 74 | D 46 | 1.6e-5 | fails, \|F\| 6.6e-4 then 6e6 |
| D 46 and D 47 | D 46.5 | 4.5e-5 | fails, \|F\| 2.3e-7 then 6e3 |
| D 46 and D 47 | D 46.01 | 1.8e-6 | Delta 1.90236207788, \|F\| stalls at 1e-11 |
