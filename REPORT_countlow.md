# #1274 countlow report (dh610-fedora, branch wip/i1274-countlow)

## Verdict

Not settled for the whole range. Solution 1 has one growing way at D 4, 3.8, 3.5 and 3.003, counted by winding number of
det M, and one growing zero at each of 29 stored D from 3.05 to 3.0000097 (found, not counted). Solution 2 has three
growing real zeros at D 3.73125 (Beyn ellipse, M 32 only; a search, not a count). Solution 3 has five at D 4 (stored M 64
rows). The extra zeros of solution 1 at Im σ near 1/2 (D 3.8 at 0.127023 + 0.489141i, D 3.5 at 0.250452 + 0.514883i)
violate the constraint, so they are not growing ways. The full program (ten D, two M each, both parities, the strip below
σ 0.05, solution 3 at D 6, 5, 3.5 and lower, solution 2 below D 3.73) was not done.

## Things to know first

* No label or "started" comment was put on the issue, per the message (t5 comments after review).
* The release build of rtshoot peaked at 11.6 GB (42 min), over the 7 GB budget. It was 6.4% faster than the quick
  build, so every run used the quick build (peak 0.1 to 0.19 GB per rtshoot process).
* `rt_shoot_modes.py check` exits 1 on one row: solution 2, D 3.73125, M 32, gauge rate minus μ = −3.5e-8 (bar 1e-9). The
  state has constraint 6.6e-4 and M 24 does not solve there. It is left failing: the bar was not loosened. A state at M 48
  would settle it. All five `--mutate=` modes also exit 1.
* `open` does not exist on this machine, so the picture solver/rt/growing_ways_low.svg was rendered with render_svg.py
  and looked at as a PNG, not opened in a browser.
* The D 3.5 real-axis Beyn ellipse returned a spurious zero at 0.064 (shift to the sample 6.2e-2). Its record was cut out of
  the vectors file by hand before the refine (raw folder README).
* The D 6 solution 3 Beyn ellipse (32 points, 12 columns) was stopped at the cap (5 h 55 min): its 16 values took
  14339 s, then its columns, which did not end. No result of it is in any file.

## Commits (branch tip below)

```
152051fc7 notes: add GROWING_WAYS_LOW_D, the growing ways of solutions 1 to 3
cd77a0c0e rt: add the zeros of D 3.5 and D 3.73125 and keep each rate's top M
d58ad55d0 rt: add the D 3.5 boxes and the violating zero of solution 1
611fa761e rt: add the plot of the growing rates of solutions 1 to 3
3f504db5b rt: add the D 3.8 and D 3.5 counts of solution 1
0a39d385b rt: scale the echo check's mutation by its bar
d52cd583b rt: add rt_count_low.py, the echo check of a state's Delta
```

Raw folder I1274-countlow-dh610 in choptuik-large-d-raw2: logs, states, scripts, forecast.md (scored).

## Commands, exit codes and decisive lines

| Command | Exit | Decisive line |
|---|---|---|
| `rtshoot modes s1_D4_M16n.rts --box=1.1,2.5,-0.05,0.55` | 0 | 0 zeros less poles (42 values): box around nothing counts 0 |
| same, `--box=0.05,1.1,-0.05,0.55` | 0 | 2 zeros less poles (77 values), as stored |
| `rtshoot modes s1_D3.8_M24n.rts --beyn` ring about 1.275 (64 points) | 0 | 2 zeros less poles: gauge μ 0.1700140434 and σ 0.7693625576 (λ 2.789494) |
| D 3.8 box 0.05..2.5 at Im 0.3..0.7 | 0 | 0 zeros less poles, with 1 pole: one violating zero 0.127023 + 0.489141i |
| D 3.5 box 1.1..2.5 at Im −0.05..0.55 (M 24) | 0 | 0 zeros less poles (42 values) |
| D 3.5 box 0.05..1.1 at Im −0.05..0.55 (M 24) | 0 | 3 zeros less poles: gauge 0.170284, growing 0.844880 (λ 3.101876), violating 0.250452 + 0.514883i |
| D 3.73125 solution 2 Beyn about 1.1, refined | 0 | gauge 0.2208011; growing 0.7403598, 1.1751796, 1.9524021 |
| `rtshoot modes s1_D4_M16n.rts --scan=0.5,0.9,2 --coarse=4,1e-2` | 1 | ratio to a coarser plan within 1.0e0 of 1: NOT SETTLED |
| `rt_shoot_modes.py check` | 1 | solution 2 D 3.73125 M 32 gauge rate minus mu −3.5e-08 (bar 1.0e-09) FAIL |
| `rt_shoot_modes.py check --mutate=drop` (and basis, sign, ratio, ring) | 1 each | more FAIL lines than the unmutated run |
| `rt_count_low.py echo ... --mutate=delta` | 1 | FAIL |
| `plot_growing_ways_low.py --check` | 0 | 65 points in the CSV, 65 in the table: ok |
| `plot_growing_ways_low.py --check --mutate=drop` | 1 | 64 points in the CSV, 65 in the table: FAIL |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_la_sites.py`, `check_csv_makers.py` | 0 each | |

The control "a zero left out of the list breaks the closing of the box" is `check --mutate=drop` (exit 1).

## What is not done

* Solution 1 by winding at D 3.3, 3.2, 3.1, 3.05, 3.02, 3.01, 3.001, 3.0003 (a value costs 2 h or more at the M they
  need), and a second M at D 3.8 and 3.5. The count at D 3.5 uses M 24 only (M 16 does not solve).
* The strip below σ 0.05 on an ellipse about 0, at every D.
* Solution 2 at D 4, 3.5, 3.33 and lower; solution 3 at D 6, 5 (states solved at M 32 and echo-checked), 3.5 and lower. Real
  against swinging pairs and where two ways meet: untested.
* The repeats of the stored D 8 counts of solution 2 (its box was stopped: more than 18 h) and of the stored D 3.003 rate
  (no state at hand for M 96).
* Both parities: the Im 0.3..0.7 box was run only for solution 1 at D 3.8. At D 3.5 the Im −0.05..0.55 box covers both.

## Anything wrong in the notes

Nothing found wrong in an existing note. The budget in the message (a 10-D by 2-M grid of boxes) was about five times the
machine time of the cap.

## Proposed findings row (status: numerical evidence)

solution 1 has one growing zero of det M at D 4, 3.8, 3.5 and 3.003 by winding count; the other zeros in the boxes (Im σ near 1/2, off axis) violate the constraint. Solution 2 has three growing real zeros at D 3.73125 (M 32, Beyn). Numerical evidence; not a count below D 4.13125 for solution 2 or D 4 for solution 3.

## Proposed issue comment

Counts of growing spherical modes at low D, branch wip/i1274-countlow, raw I1274-countlow-dh610. Solution 1: one growing way at D 4, 3.8, 3.5 (σ 0.844880) and 3.003, by winding number of det M; the extra zeros at Im σ near 1/2 violate the constraint. Solution 2: three growing real ways at D 3.73125 (σ 0.7404, 1.1752, 1.9524; M 32, Beyn ellipse, not a count). Solution 3: five at D 4 (stored). Not run: the other D of solutions 2 and 3, the strip below σ 0.05, a second M at D 3.8 and 3.5. `rt_shoot_modes.py check` exits 1 on the D 3.73125 gauge row (3.5e-8 over μ at M 32).
