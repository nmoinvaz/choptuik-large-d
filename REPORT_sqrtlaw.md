# sqrtlaw

## Verdict

1. The derivation gives **no n^(-1/2) term**. The correction is the mode factor A(S), a series in S, so in 1/n. With
   nothing fitted it takes solution 8's seven readings to one number within 0.021 and solution 16's three within 0.016.
2. **The data lean to A(S) at solution 8 but do not settle it.** Two blind readings (J 300, 400) meet A(S) to 0.003 and
   miss the square root by 0.011 and 0.026. On J 90 to 220, and on solution 16, the square root is tighter.
3. The square-root coefficient: dA/d√(S/S₀) is 0.88, 0.87, 0.83, 0.80 between 1 and 0.23 (read 0.9055), then 0.74,
   0.66. Solutions 8 and 16 agree to 0.001 in A. Beyond 16 there is no state, so the change to 50 is not computed.
4. If A(S) is right, the far part at S → 0 and ln|𝒦| are **0.22 to 0.26 higher** than with the square root.
5. **Power of ω: not derived.** A hand count gives ω¹; the mode factor near −S₀ does not confirm it. That S₀ drops out
   is not shown. **Pure number: not derived.**
6. One relation with one fitted number: ln|𝒦| − ln ω − (action to the center's singular point) is constant to sd 0.023
   on solutions 20 to 75. It misses at solution 8 by 1.0. Forecast before any reading: ln|𝒦| = 5.669 at solution 100
   (5.554 at 90), square-root convention. Pass within 0.05; the ω-only forms give 5.56 and are refuted above 5.62.

## Commits (wip/i1326-sqrtlaw, from b916b699d)

- c467cc419 solver: read the far part's mode factor and the source's power of omega
- 4ba2c8def solver: add the source's amplitude less the derived mode factor
- b485701c5 solver: measure the mode factor near -S0 and drop the shape factor
- 2ffb0f66c solver: add the square-root law beside the derived mode factor
- a1600eab7 notes: record the derived mode factor and the source's power of omega
- 287947b07 notes: add the J 300 reading to the square-root test (holds only the CSV rows)
- ed4d3ecbb notes: give the two blind readings of the far part
- then one commit with this report, to drop

**Merge:** `git merge-tree` against origin/main 40facc502 conflicts in SOFTWARE.md and notes/README.md, both generated.
`make_doc_index.py write` should settle them.

## Commands

From solver/inner_conv, one thread, venv-1328s4. `$S8` = out-1326serchk/states4/n8.txt, `$S16` =
out-sizelaw/in/lawstates/top/n16.txt, `$O` = out-sqrtlaw.

| command | exit | decisive line |
|---|---|---|
| `sqrtlaw.py mode 8 $S8 --readings=$O/in/ladder_arms_apart.csv --log=$O/logs/read8.log` | 0 | J=400 left=-3.7681 |
| `sqrtlaw.py mode 16 $S16 --readings=$O/in/ladder_arms_apart.csv` | 0 | J=290 left=-4.1286 |
| the same with `--points=361` (before the J 300 row) | 0 | no value moves by more than 0.00001 |
| `sqrtlaw.py power --zero=$O/in/ladder_arms_zero.csv --apart=$O/in/ladder_arms_apart.csv --state=$S16` | 0 | ln_rest mean -0.3949 sd 0.0235 |
| `sqrtlaw.py turn` | 0 | writes data/sqrtlaw_turn.csv |
| `sqrtlaw.py check` | 0 | max - min 0.0214 (bound 0.025); sd 0.0234 (bound 0.05) |
| `check --mutate=length` | 1 | max - min 0.0974 |
| `check --mutate=factor` | 1 | max - min 0.3394 |
| `check --mutate=power` | 1 | sd 0.2016 |
| `check --mutate=added` | 1 | sd 0.2713 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 494 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py write`, `check` | 0, 0 | check: pass |
| `check_csv_makers.py` | 0 | |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

## The three ideas in the task

1. Center in 1/√S: the derivation has no such term.
2. Curvature of the path integral at the saddle: A averaged over the saddle (scratch script, not committed) fits no
   better than A at the peak, and worse at S/S₀ ≥ 1.
3. Mean of the l and n readings: not analyzed.

What could still give a true square root: a part of the disturbance not analytic at S = 0.

"S" in the readings is the saddle of the power J + 1 of the late-term integral.

## Your news and correction

- 𝒦 = 𝒦(ω) alone on held shapes: **not checked**. One held state at l = 5.23 was tried: its reading depends strongly
  on S and the singular-point reader lands on a wrong root.
- ln|𝒦| = c + ln ω + size_added reads your omega-dependence as 1 plus the growth of size_added, not as a power.
  LADDER_LAW.md step 4 has 𝒦(l); I did not reconcile that with 𝒦(ω).

## Not done

The pure number; the power of ω and of S₀; the held-shapes test; states beyond solution 17; the readings with the
1/ω terms; idea 3.

## Wrong or to watch

- Nothing to fix in the notes. The zero values on 0.9055 √(S/S₀) are low by about 0.23 if A(S) is right.
- SQRTLAW.md names the note on the source's inner problem without a link, since it is not on this branch.
- `sqrtlaw.py mode` and `power` read CSVs and states that are not in the branch (data/ladder_arms_*.csv are on
  wip/i1326-arms).
- Forecast misses: on solution 16 A misses my own ±0.005 by 0.009 (forecast.md).
- **Thread budget broken once:** a held solve (3 threads) started while a J 800 run (3 threads) was still going, about
  6 threads for a few minutes. I ended my own J 800 run.

## Relations (relations.csv, not edited)

Nothing confirmed or refuted. R258 (the inner problem does not fix the source's size) stands. Rows without an id:

| topic | thing_a | thing_b | relation | kind | status |
|---|---|---|---|---|---|
| Structure of the problem | first correction of the late terms | next order of the path integral on the center | it is A(S), a series in 1/n that looks like n^(-1/2) for S/S₀ from 0.2 to 1 | law | numerical evidence |
| Structure of the problem | size of the source | action to the center's singular point | ln\|𝒦\| = c + ln ω + size_added, solutions 20 to 75 | law | numerical evidence |

## Proposed findings row

The square root seen in the late terms at D = ∞ is not derived as n^(-1/2): the path integral's next order on the
center is a series in 1/n that looks like it. It meets two blind readings at solution 8 that the square root misses;
at solution 16 the square root is tighter. (numerical evidence)

## Proposed issue comment

The late terms' first correction: the next order of the path integral on the solved center, with nothing fitted, takes
the far part's readings to one number (0.021 at solution 8, 0.016 at 16). It has no n^(-1/2) term; it only looks like
one between S/S₀ = 0.2 and 1. The power of ω in the source and its pure number are still open. See notes/SQRTLAW.md.
