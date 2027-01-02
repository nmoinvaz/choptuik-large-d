# Newton from random starts for echoing solutions at D = 4 (#1326)

**Verdict.** Not settled: this search cannot say whether a seventh echoing solution exists at D = 4, because it does
not find five of the six known ones.

- At D = 4, 1540 random starts found solution 1 in 34 and no other state. Running 134 of them again with another chain
  added nothing else.
- The known case failed. At D = 12, with solution 3 left out of the blends, no start converged to anything.
- So the absence of a seventh says something only about a solution that a random start reaches as easily as solution 1,
  with h below 12.

The forecast before the runs was the six known solutions and no other. One of the six came.

The starts, their ends and the checks are in `solver/newmath/random_search4.csv`, `random_search4_counts.csv` and
`random_search4_checks.csv`.

## 1. The solver

The equations, grids and state files are those of [FLOW_PERIOD.md](FLOW_PERIOD.md): the function H on a light ray
returns as −H after half a period h, and the ray is cut into pieces in time (multiple shooting). The crate
`solver/newmath/flow_random` has the flow in float64, checked against the double-double flow of `flow_period`
(`check`, exit 0; `mutate=tangent`, exit 1), and a residual in double-double near a solution, without which solutions
5 and 6 stall.

Damped Newton alone found nothing from random starts. Its matrix is close to singular away from a solution, and its
step is many times the field. The search therefore uses:

- shooting pieces at most 0.2 long,
- Levenberg-Marquardt on the sum of squares of the residuals,
- damped Newton after it.

The short pieces and the Levenberg-Marquardt stage were chosen on trial starts near solutions 1 and 2 and on pilots of
32 seeds. Deflating the zero solution was tried and removed: it drove h outward.

The runs `d4`, `d12` and `d12-amp` also put Levenberg-Marquardt on a coarser grid ahead of the search grid, with 20
terms of the series at the cone in place of 30. Runs named `-fine` leave that stage out, and runs named `-k30` give it
30 terms. Neither of the first two chains is better everywhere: with the coarse stage of 20 terms nothing converges at
D = 12, and without a coarse stage solutions 5 and 6 at D = 4 are not reached even from next to them (section 3).

The search grid is the one of the six known runs in section 3. A coarser one was not tried, so it is not shown to be
the coarsest that holds the periods.

## 2. A start

A start depends on its seed alone (`random_search4.py`, `draw`):

- h, uniform from 0.5 to 12;
- one to three stored solutions, each with its number uniform among 1 to 7 and its D uniform among the stored ones from
  4 to 8, with random weights and a random phase, each stretched in time to h;
- a smooth change of 1 to 30 % of the largest stored coefficient: Chebyshev polynomials of degree 0 to 2 in X times the
  lowest harmonics that keep the closing sign.

Runs named `-amp` also multiply each stored field by h over its own h. The largest stored field is roughly proportional
to h (0.7 to 0.9 h at D = 4, 0.4 to 0.5 h at D = 8), and a plain blend keeps the stored size at any h.

A start ends as: **converged**; **zero** (the field fell below 0.02); **stuck** (no step makes progress); **period out**
(h below 0.3 or above 14); **blowup** (a piece of the start cannot be evolved); **time** (300 s).

## 3. Known cases

### The D = 12 known case fails

`walk` takes each solution from its stored state of largest D to D = 12 on the search grid, with damped Newton. The
periods of solutions 1, 2, 3 and 5 there are within 4.0×10⁻⁷, 3.8×10⁻⁷, 4.7×10⁻⁶ and 4.6×10⁻⁵ of the given ones.
Solution 4 was followed only to D = 9.875, and solution 6 did not leave D = 8.

The random search was then run at D = 12 with the stored states of solution 3 left out. **Nothing converged**, neither
solution 3 nor any other:

| run | coarse stage | draw | starts | dead at the start | stuck | other ends |
|---|---|---|---|---|---|---|
| `d12` | 20 terms | plain | 926 | 665 | 250 | 11 |
| `d12-amp` | 20 terms | amplitude matched | 1287 | 1039 | 212 | 36 |
| `d12-fine` | none | plain | 135 | 96 | 37 | 2 |
| `d12-amp-fine` | none | amplitude matched | 290 | 233 | 47 | 10 |
| `d12-k30` | 30 terms | plain | 438 | 319 | 110 | 9 |
| `d12-amp-k30` | 30 terms | amplitude matched | 1448 | 1181 | 220 | 47 |

Each run takes its seeds from 1000, so runs with the same draw repeat each other's starts with another chain. There are
2374 different starts here: 926 plain and 1448 amplitude matched. The rate at which the search finds solution 3 is
therefore not measured. Most starts die because fields stored at D = 4 to 8 cannot be evolved at D = 12, where the
solutions' own fields peak at 0.4 to 1.0.

One fault was in the chain. Started 0.1 % in h from the walked solutions (`near`):

| solution at D = 12 | Newton alone | no coarse stage | coarse, 20 terms | coarse, 30 terms |
|---|---|---|---|---|
| 1, 2, 3 | converges | converges | stalls | converges |
| 5 | converges | stalls at residual 4×10⁻⁷ | stalls | converges |

The coarse stage's 20 terms of the series at the cone are too few at D = 12. With 30 terms on the same coarse points all
four converge. The runs `d12-k30` and `d12-amp-k30`, with that chain, still converge to nothing from random starts.

### D = 4

Each known solution from its stored state, h moved by 0.1 % both ways (`known`, and `known --coarse`):

| chain | solutions 1 to 4 | solution 5 | solution 6 | largest period error of those that return |
|---|---|---|---|---|
| with the coarse stage | both ways | both ways | one way | 6.6×10⁻⁶ |
| without it (`-fine`) | both ways | stalls | stalls | 2.0×10⁻⁸ |
| with 30 terms on it (`-k30`, `known --k30`) | both ways | both ways | one way | 6.5×10⁻⁶ |

So the search grid keeps the six periods to 10⁻⁴ with a coarse stage, on 11 of 12 starts. The chain with 30 terms on
that stage is the only one tried that does this and also converges next to the D = 12 solutions.

The set of starts around each solution is much smaller than that. `basin` starts from a solution's own field with h and
the smooth change off by set amounts. Starts of three that reach it, at a 1 % change:

| chain | solution 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| with the coarse stage | 3 | 2 | 2 | 2 | 0 | 0 |
| without it | 3 | 3 | 2 | 1 | 0 | 0 |

The three starts have h times 1, 1.03 and 1.1. Without the coarse stage, only solutions 1 and 2 are reached from 10 %
off in h. Solutions 5 and 6
are not reached even at their own h with a 1 % change. With the coarse stage, only solution 1 is reached from 10 % off.
A random start is much farther off than any of these.

## 4. D = 4

| run | starts | solution 1 | 3 or 5 turns of it | solutions 2 to 6 | other | zero | stuck | dead at the start | time | period out |
|---|---|---|---|---|---|---|---|---|---|---|
| `d4` | 1540 | 24 | 7 and 3 | 0 | 0 | 542 | 745 | 168 | 31 | 20 |
| `d4-fine` | 134 | 3 | 0 | 0 | 0 | 41 | 45 | 21 | 21 | 3 |

- **Only solution 1 was found**, in 34 of the 1540 starts of `d4` (2.2 %), counting the starts that went around it 3 or
  5 times. `d4-fine` repeats the first 134 of those seeds without the coarse stage.
- Solutions 2 to 6 were never reached, though all five lie inside the range of h.
- No other state converged. So there was no candidate to confirm or to test with `constraint`.
- A start of `d4` took 21 s in the median and 50 s on average, on one thread.

A converged state is accepted only if `confirm` holds it: h moved by 0.1 % both ways, on two finer grids. `confirm`
took one converged state of each kind from the runs `d4`, `d4-fine` and `d4-plus-fine`. All 10 starts hold:

| state | h on the finest grid | next grid differs by | h moves, per unit of residual |
|---|---|---|---|
| solution 1 | 1.722726201114 | 8×10⁻¹² | 36 |
| 3 turns of solution 1 | 5.168178603342 | 3×10⁻¹¹ | 60 |
| 5 turns of solution 1 | 8.613631005570 | 2×10⁻¹¹ | 91 |
| solution 1, same sign, doubled | 3.445452402228 | 1×10⁻¹¹ | 63 |
| solution 2, same sign, doubled | 7.696308522514 | 2×10⁻¹¹ | 2767 |

The last column is how far h goes per unit of the 2-norm of the residual on the finest grid (`drift`), computed from
the normal equations and checked by a Newton solve on the worst residual (`mutate=drift` must exit 1).

Limits that are not solutions are rejected by the residual. `plant` changes a solved state until its residual is
1.0×10⁻⁶, and `accept` exits 0 on the solved state and 1 on the planted one. Solution 6 from its own field with a 1 %
change stalls at residual 9×10⁻⁷ with h = 11.174, off by 0.2 %, and with a Newton correction of 132 (`basin`, without
the coarse stage). `accept` exits 1 on it, though its residual alone is small.

## 5. The same sign after a full period

With `sign=plus` the ray returns as +H after h. A solution that changes sign then has to come out at twice its half
period.

**The check is met for solutions 1 to 4 only.** Started from each known solution over twice its half period, h moved by
0.1 % both ways, 7 of 12 starts return (`known --sign=plus` exits 1). Solutions 1 to 3 return from both sides, to
within 1.4×10⁻⁸ in that doubled period, solution 4 from one side, and solutions 5 and 6 stall.

The random search (`d4-plus-fine`, 143 starts) found solution 1 once and solution 2 once, each at twice its half
period, and nothing else. It ran into 28 zero states, 69 stalls, 16 dead starts, 14 time limits and 14 periods out of
range. This is too few starts to say much: a solution reached once in 143 starts, as these two were, is missed by 143
starts with probability (1 − 1/143)^143 = 0.37. Of the known solutions only 1 to 3, doubled, lie inside the range of h.

## 6. How likely a seventh solution was missed

Assume that the starts are independent, which the seeds make so, and that each start reaches a given solution with a
fixed probability p. N starts then miss it with probability (1 − p)^N, about e^(−Np).

| a seventh reached as often as | p | missed by N = 1540 starts |
|---|---|---|
| solution 1 | 34/1540 | about 1×10⁻¹⁵ |
| solutions 2 to 6 (0 finds each) | below 3/1540 at 95 % | not bounded below 1 |

**A seventh of the kind of solutions 2 to 6 would have been missed, as far as this search can tell.** All five of those
were missed. The counts of the found states alone cannot show this. Every find is solution 1, and the usual
estimate of the unseen share from states found once (Good–Turing) gives zero, while five known solutions are missing.

The estimate also says nothing about solution 7 itself. Its half period, near 13, is outside the range of the starts.

## 7. Limits

- The known case at D = 12 fails, so the search has no demonstrated power beyond solution 1 at D = 4.
- The search starts only at h from 0.5 to 12.
- The set of starts that reach solutions 5 and 6 is not found even next to them (section 3).
- Levenberg-Marquardt stops a start when its sum of squares falls by less than 30 % in 10 steps. Some stalls may be
  slow descents, and this rule was not varied.
- 300 s a start is the other cut, and it hit 21 of the 134 `d4-fine` starts.
- The search grid was not shown to be the coarsest one that holds the periods.
- The chain with 30 terms on the coarse grid came last, and the random search at D = 4 was not repeated with it.

## Reproducing

```
cd solver/newmath/flow_random && cargo build --release && cd ../../..
python3 solver/newmath/random_search4.py check
```

The second command needs only the tracked CSV files: it draws every start again from its seed and recounts them
(`--mutate=seeds`, `counts` and `class` must exit 1). With `--lib` it also rebuilds every 97th start and compares its
hash, which holds on the machine and numpy build that made it.

The states, logs and forecasts of the runs here are in the folder `I1326-rand4-win2` of the second raw-data repository
(2971185c).

A full run needs the stored solutions of the second raw-data repository
(`git clone git@github.com:nmoinvaz/choptuik-large-d-raw2`), then `library`, `walk`, `known`, `near`, `basin`, `run`,
`confirm` and `table` as the script's header gives them.
