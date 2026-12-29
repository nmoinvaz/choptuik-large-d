# #1335 growwhy report

## Verdict (numerical evidence; a test field on the fixed background, l = 2 to 24)

- **Feed and leak.** The split of the energy change into feed and flux is a choice of weight: a weight that vanishes at
  x = 1 has no flux through it, so only 2 Re lambda is fixed. With the weight c x^p the volume terms are about 1.1 per
  unit tau at D 3.4 to 3.8 (l = 4) and the flux through x = 1 is 0.24, 0.83, 1.53 and 2.79 at D 3.4, 3.5, 3.6, 3.8,
  which takes the feed away near D 3.53; the largest real rate crosses 0 at D 3.551. Another program finds that with the
  weights a^-2, 1 and x^-n the input carries 19 to 29 %, 32 to 42 % and 84 to 96 % of the fall of 2 Re lambda. So no
  single cause is read from the split, and "the flux does the work" holds for c x^p only. The leak of light (K_2_3)
  follows the flux of c x^p (ratio 0.52 to 0.95 from D 3.425 to 3.55) but its prediction n/2 - K_2_3/2 crosses 0 at
  3.629, not 3.551.
- **Echo average.** On the two consistent static backgrounds the growth is larger than on the real one at every D (3.4,
  3.5, 3.55, 3.6) and l (2, 4), so the statement is kept: (ii) means of a and c with c_xi from the derivative of the
  mean c, +0.05 to +0.14; (i) means of ln c and a^2, +0.22 to +0.72. The size of the margin depends strongly on the
  pair. (ii) crosses 0 at 3.580 (l 2) and 3.582 (l 4); (i) is still positive at 3.6.
- **Rings on average depend on the average.** Extrema of V = alpha^2/x^2 - a^2 (table in note section 3): A means of a,
  c: D 3.5 yes (x 0.0740), 3.55 none; B means of a, alpha: none at 3.5; C means of a^2, alpha^2: none at 3.4; D means of
  ln a, ln alpha and F means of ln c, a^2: to D 3.65; E ray energy: 0.0744 at 3.475, none at 3.5. "A ring on average at
  D 3.5" is not a conclusion; the earlier avgring table and its 3.656 extrapolation are withdrawn and removed.
- **Real ring.** The real ring pair is gone between D 3.45 and 3.475, so D 3.475 to 3.55 grows with no real ring.

## Commits on wip/i1335-growwhy (tip 9da6d518e, 17 over origin/main)

Titles over 72 characters, not rewritten because they are pushed: 60b484f1b (80), 4fe2ab4f7 (73), 0c142fe4a (73).

- 63bb72afb ring_waves_cause: add energy, frozen and ray leak tests
- bb43e6d92 ring_waves_cause: split energy terms in time and x, flat check once
- 258a1ead6 ring_waves_cause: add energy terms at D 3.4 to 3.8, bar 1e-3
- 90021a8af ring_waves_cause: check the leak rate on planted decay
- ca5d2e661 ring_waves_cause: add weighted energy and averaged-ring search
- b8aaff622 ring_waves_cause: add weighted-energy tables and fix transport weight
- 227084b6e ring_waves_cause: add real-ring table for D 3.2 to 3.475
- 6492823a1 ring_waves_cause: add zero-crossing table of the frozen rates
- d117a16a1 ring_waves_cause: add feed and work shares of the change in 2 Re lambda
- 23a4a57c3 ring_waves_cause: add the picture of feed, flux, leak and rings
- 60b484f1b ring_waves_cause: store the finished frozen rates, extrapolate the averaged ring
- 4fe2ab4f7 ring_waves_cause: add rates at D 3.425 to 3.475, frozen control exit code
- 0cefaa7b7 ring_waves_cause: tabulate the leak prediction against the largest rate
- 0c142fe4a ring_waves_cause: add energy and leak rows for the window D 3.425 to 3.55
- fc4c37db2 ring_waves_cause: add the note and its index rows
- 643c3b61e ring_waves_cause: test averaged metrics by V extrema, add frozen pairs
- 9da6d518e ring_waves_cause: rewrite the note for V extrema and frozen pairs

Raw folder: I1335-growwhy-dh370 in choptuik-large-d-raw2, commit dc657eb (rebased on origin/main, no force).

## D 3.6, l 16

The leading Re lambda at dxi 0.02, 0.0125, 0.01, 0.0075, 0.006, 0.005 is -0.926, -1.021, -1.064, -1.072, -1.036, -1.042.
It does not settle (the four finest spread over 0.036; the other program has -1.080), so the starred row is dropped
from `ring_waves_cause_rates.csv` and shown as "not settled" in the note. Forecast F13: the value at dxi 0.0075 in the
predicted range, met; the three finer values within 0.02, refuted.

## Commands (from solver/newmath, venv-1326k) and exit codes

| command | exit | decisive line |
|---|---|---|
| ring_waves_cause.py avgV (15 states) | 0 | planted extrema to 1e-9, all six averages |
| avgV --mutate=novterm | 1 | planted check FAILED |
| consist | 0 | real below 1e-3, (i) below 1e-5, (ii) above 1e-3 of the scale |
| consist --mutate=nolog | 1 | (i) residual 3.0e-2 FAIL, 15 rows |
| frozen --kmax=i,ii (8 runs, D 3.4 to 3.6, l 2 and 4) | 0 | PASS, (i) coefficient 2e-9 to 4e-9, (ii) 3.5e-2 to 6.4e-2 |
| frozen --kmax=i,ii --mutate=nocx | 1 | (ii) coefficient check FAILED |
| tables / --mutate=gap | 0 / 1 | PASS / 42 file bars failed |
| plot_ring_waves_cause.py --check / --mutate=shift | 0 / 1 | is current / DIFFERS |
| wrap_prose.py --since origin/main | 0 | 0 of 390 files gained prose lines over 120 |
| proof_status_lint.py | 0 | 0 lines listed |
| check_links.py | 0 | 3267 links, 0 broken |
| make_doc_index.py check / write | 0 / 0 | pass / no change |
| solver/proof/check_la_sites.py | 0 | 0 left, 0 stale |
| check_csv_makers.py | 0 | 958 tracked CSVs |

Earlier controls (flat, identity, energy, leak, frozen --mutate=noharm) are in note section 9 with their exit codes.

## Forecast scores

F12 part 1 (V table repeats t5's five readings) met, D and F run one step further than forecast (3.65). F12 part 2
(neither pair above real at 3.55 and 3.6) refuted. F5 row 2 (ring to 3.6, frozen zero near ring loss) withdrawn with
avgring.

## Not done

- D = 3.1 was not run.
- (i) and (ii) were run at l = 2 and 4 and four D only, as ordered; larger l and the other D are not run.
- Six averages are tried; the list is not exhaustive.

## Wrong or changed

- avgring (old table, section 3) used x c_x = (n-1) c (a^2-1) with averaged a and c, which do not satisfy it. Replaced
  by avgV; its CSV is deleted.
- The kmax 0 frozen rates use the same inconsistent coefficient. The rows stay in ring_waves_cause_frozen.csv, labeled
  "not a wave on an averaged metric", and the consistent pairs are the result.
- The real-background consist bar (1e-3) was set after the first run (3.1e-4 at D 3.2).
- Not touched, per scope: RING_WAVES.md and ring_waves_rates.csv.

## Proposed findings row

friction: a pre-checked identity (x c_x = (n-1) c (a^2-1)) was not tested before a frozen-background solver was built on
averaged a and c; a consistency check of every averaged background against the identity belongs next to the solver.
Status: numerical evidence (note RING_WAVES_CAUSE.md section 3).

## Proposed issue comment

On a static background built from the echo series the waves grow faster than on the real background at D 3.4 to 3.6, l =
2 and 4, for both consistent averages tried (means of ln c and a^2: +0.22 to +0.72; means of a and c with the
coefficient from c_x: +0.05 to +0.14), so the margin depends on the average. Whether the average has a light ring also
depends on it: at D 3.5 two of six have an extremum of V, at 3.55 only the log means do. At D 3.5 the growth is fed by
the volume terms (about 1.1 per unit tau), and the flux through x = 1 takes the feed away near D 3.53 (real rate zero at
3.551); the leak of light follows that flux but is not exact. Numerical evidence; note notes/RING_WAVES_CAUSE.md on
wip/i1335-growwhy.
