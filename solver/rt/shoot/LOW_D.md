# A solution followed toward D = 3 with `rtshoot`

How to take one of the echoing solutions from its center-series states to low D (#1326). Measured on solution 3 from D
9.4 down and on solution 4's first states. The numbers are numerical evidence. "Points" are the points in time, M.

The method in one paragraph: at low D the shooting solver's Jacobian has 60 to 130 directions in which it is nearly
singular, and Δ hangs on the weakest of them. `--noise` solves the strong directions to rounding and the weak ones in
stages, each stage trusting the equations to a finer level. Double-double's residual ends near 1e-30, so there is a D
above which the weakest direction is lost. Where that is has not been measured. Solution 3's walk started at D 9.4, and
its states up to D 12.5 kept the series' values in the weakest directions. The "sigma" that the program prints is a
rough estimate: it scatters by 1e3 to 1e5 between Jacobians of one state.

## 1. The program

Branch `wip/i1326-lowd-speed`. It adds `newton --noise`, `--accept` and `--mutate=joint` to `strong.rs`; a build of
afe8209f5 with pass2.patch does not have them. Check with `rtshoot newton x y --noise=1`: "unknown option" means the
old one.

- macm3: ready, `~/Source/out-lowd/target/quick/rtshoot`. Copy it into your own folder, since that file is rebuilt.
- dh610: one build, for both runners there. It needs about 10 GB of memory and takes 5 to 10 minutes.

```
cd solver/rt/shoot
CARGO_TARGET_DIR=$HOME/Source/out-rtq/target RUSTFLAGS="-C target-cpu=native" CARGO_BUILD_JOBS=4 nice cargo build --profile quick --locked
```

Python needs numpy and scipy.

## 2. Six series states

Take six solved series states about 1 apart or closer, from the lowest D you can reach (solution 3: 9.4, 10,
10.7, 11.4, 12, 12.5263; solution 4: 11, 12, 13, 14, 15, 16). M 41 or more, at the J where the J step is below 1e-7. If
your solution has not come below D 14, walk the series there first, with the double-double build.

Turn each into an RT start, one thread and one to two minutes each:

```
python3 solver/rt/series_to_rt.py STATE.txt 12 start/12.rts
```

It must end with exit 0 and print "ok". It fails when the state has too few harmonics: solution 4 at D 10 with M 41
failed ("harmonics to 10 kept, floor of the rest 1.1e-05"). Then use a higher M or leave that D out.

## 3. Solve the six states

```
python3 solver/rt/rt_low.py seed OUT 4 11=start/11.rts 12=start/12.rts ... --exe=RTSHOOT --threads=4
```

Each must solve, with Δ within 1e-7 of its series value ("from the source"). These six are not independent of the
series.

## 4. Walk down

```
python3 solver/rt/rt_low.py walk OUT 4 10.5 10 9.6 9.2 8.8 8.5 8.2 7.9 7.6 7.3 7 6.7 6.4 6.2 6 ... --exe=RTSHOOT --threads=4
python3 solver/rt/rt_low.py fine OUT 4 8.8 8.2 7.6 7 6.4 ... --exe=RTSHOOT --threads=4        beside it, or afterwards
```

`walk` starts each D from the polynomial in 1/D through the six nearest solved states, its own last ones included, and
goes to more points when the top quarter of the harmonics passes 3e-7. Run again with the same OUT, it goes on where it
stopped. `fine` solves the same D on the next number of points (48 to 64, 64 to 96). Everything is in OUT/walk.jsonl,
and each solve's log lies beside its state.

What `walk` runs at each point, for 48 points (`--weak` is 230 at 64, 340 at 96, 450 at 128):

```
rtshoot predict PRE STATE x6 --to=D --by=1/D
rtshoot newton PRE NEW --kc=120 --ks=240 --weak=170 --iter=5 --noise=1e-12,1e-16,1e-19,1e-22 --tau_c=1e-9 --pass=1e-8 --tol=1e-8 --accept=3e-7
```

The nodes are 0.07, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9. With 0.8 as the last one the solve at D 9.1 diverged at the
light cone. Settings that failed: `--noise` ending at 1e-16 (Δ off by 1.5e-6 at D 9.1, with exit 0), and at D 7.3 on 48
points the stage 1e-22 without `--accept` (it drifts off). Plain Newton is refused at D 6.7 from the same start (|F|
1.4e-5).

**A higher solution needs lower seeds.** Solution 4 from seeds at D 11 to 16 went wrong at once. At D 10.5 it ended with
exit 0, 6.6e-6 above the series points' polynomial, and its own error said 2e-6. At D 10, where the series has
4.588931518657, it gave 4.588970652 on 48 points and 4.588972300 on 64 points with one stage more (1e-25), both with
exit
1.

**The test before a walk.** A seed keeps its source's values in the directions that the solve cannot resolve, so its
agreement with the series proves nothing. Solve one seed again with `--kick=1e-5` added to `rtshoot newton`. It moves
the start along the weakest directions, in the combination that moves Δ most, and prints how far. Δ must come back to
1e-7. If it does not, the walk will not hold from that D: take lower seeds. The printed "sigma" does not decide this,
since it is a rough estimate.

## 5. When a point counts

- Exit 0, and "Delta's error by the rows" ("rows" in the driver's lines) below 3e-7. The walk goes on from a point that
  misses this, but the point is no value.
- One RT point of the walk, not a seed, meets a series point at the same D to 1e-7, before the walk goes below the
  series. If none does, take the series one or two D lower and seed again.
- Δ on 64 points or more, and within 1e-6 of the next lower number of points.
- A second setting within 1e-6: the series at the same D, or `rt_low.py nodes` (other nodes).
- The cubic in 1/D through the four neighbors meets Δ to 1e-3. A larger miss may be another solution.
- The constraint falls by 100 or more from 48 to 64 points (solution 3, D 7.3: 2.4e-10 to 2.3e-13). A false root keeps
  it: the one known for solution 2, at D 3.43, has 0.23.

`python3 solver/rt/rt_low.py table OUT` applies the numbers and exits 1 when one fails.

## 6. What to expect

Solution 3 on macmini-m5-pro, 4 threads, the machine at 2 to 3 times its cores: 100 to 220 s a point on 48 points, 270 s
on 64. The miss of the prediction is 1e-6 to 1e-5 with steps of 0.3 in D.

| D | 48 points | against |
|---|---|---|
| 9.1 | 4.245582668771 | series +1.9e-10 |
| 7.9 | 4.865535431897 | series +2.9e-9 |
| 7.3 | 5.291657099882 | 64 points -1.2e-10 |

Not covered yet: below D 6.7, and the maximum of Δ that solutions 1 and 2 have near D 3.8 and 3.2. Below D 3.2 the walk
should run in √(D - 3) and in W = √(D - 3) ω₁. This file will say how once solution 3 has passed there.
