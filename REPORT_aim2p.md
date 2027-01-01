# Report: aim2p (#1331), the aim tuning repeated in the flow program

## Verdict

Numerical evidence, negative, and at D 12 not a test. Decisive result of the border check you asked for
(`solver/newmath/border_check.py`, on the stored end runs of the bisections, no new run; controls `--mutate=swap` and
`--mutate=qmax` exit 1):

- **D 12: the border is false.** The two ends of the last bracket are one trajectory: H(0) agrees to 1.1e-16 to 2.2e-16
  on every row of the lower end (three brackets: K 2 refit, K 2 end point held, K 0). The end called "dispersal" is
  stopped by the quiet timer (`qmax` 2: 1.994 of quiet clock, quiet since 7.78, stop at 9.776). The end called "horizon"
  has a feature at X = 0.819 inside the cone at that same clock and collapses 0.43 of clock later (2m/r 0.96). The last
  2m/r is 0.0094 on one side and 0.96 on the other, but the first is a cut, not a fate. What the bisection splits is
  whether the feature crosses 0.25 before the timer runs out. So the D 12 stage 2 bracket cannot test the claim for this
  sign, and the dispersal class of every D 12 stage 2 run is the timer.
- **D 4: the border is a jump.** The ends are equal on every row up to clock 1.12 to 1.28 (f = 0.56 there for `d100a`),
  then part. The lower end is quiet with nothing in the cone and 2m/r = 0.0000 for 3.0 of clock (`qmax` 3), the upper
  one ends at a horizon with 2m/r 0.95 to 0.99 at clock 1.2 to 1.5. The four D 4 brackets read the same. The no-visit
  result stands at D 4 for this program; the split is at the integrator's step choice, so the side a run takes there may
  be decided by its noise.

So what the paper may say: the flow program does not reproduce the visit to solution 1 at D 4 (jump border, no visit),
and at D 12 its tuning reached no fate border at all (it was cut by the timer) and says nothing for or against AIM_TUNE.
Not run, and the one run that would settle D 12: the dispersal end continued with `qmax=1e9`. The reading that it
collapses rests on its equality to the horizon end to 2e-16 up to the timer.

What else came out:

- Stage 1: the refit keeps the frame on a planted wrong end point (planted run equals the unplanted one to 3.7e-7 in
  proper time at D 12, 5.3e-8 at D 4; the run without the refit is 60 to 470 times further). It does not keep the dwell
  (ends at s = 13 to 14 against 33 unplanted at D 12). The refit is lost once the run is on no orbit (y = -0.75 at the
  fifth reversal); AIM_TUNE.md cuts the domain exactly at each zero, which was not built here.
- False growing multipliers of the half-period map: none at D 4 to D 10 on the grids tried, three rows at D 11, six at D
  12. The n0-only two-grid rule of growth_flow.py does not remove the complex pair of modulus 1.173 (it moves with nn).

Branch `wip/i1331-aim2p`. Raw: `I1331-aim2p-dh610/` of choptuik-large-d-raw2, commits b08300dfe and 8d38e9aa (folder
`border`). Note: notes/AIM_FLOW.md, section "Borders: timer or jump".

## Commits (merge base to tip)

Source (flow_cascade, aim_flow.py and the checkers), 13 commits: ab24ff8dd, c3072268b, 90a0a5eef, a6307b4f0, 6dfefeda4,
4ad91f82e, ec5fca676, 72a6a0b05, e2e68cd54, dd2abced7, 64c96e505, 88b13904c, 5c0e5f20d (border_check.py).
64c96e505 also carried the build folder `solver/newmath/flow_cascade/target` (122 files, binaries) by mistake; 898114521
removes it from the index and ignores it (the folder stays on disk).
Notes (AIM_FLOW.md, CASCADE_DD.md corrections, document index), 15 commits: e075a97c6, 2e5a5b0e1, 7a9b430f2, 46673a011,
f55924506, d7b91f33a, 6dfb4e3cc, b34b667f7, 523a2ff3d, 967a64974, 8d540f19a, a368f5c46, 807d598a3, 9a1d7c3b2, ca23663f6.
Last commits: 898114521 (build folder), then this report alone.

## Commands and results

| Command | Exit | Decisive line |
| :-- | --: | :-- |
| `border_check.py DIR a24e3:2:timer a24e3nr:2:timer a24i0:2:timer d100a:3:jump d100b:3:jump n40b:3:jump b1e-4:3:jump` | 0 | all seven read as expected; D 12 quiet length 1.994, max\|dH\| 1.1e-16 to 2.2e-16; D 4 lower end 2m/r 0.0000, upper 0.95 to 0.99 |
| same with `--mutate=swap`, `--mutate=qmax` | 1, 1 | controls fire (swap: all neither; qmax: the three timer rows fail) |
| `aim_flow.py calibrate` (D 12 n0 18, 24, 28; D 4 n18) | 0 | constants in `cal12_*`, `d4/const.txt` |
| `aim_flow.py stage1` D 12 n14, n24; D 4 n18 | 0 | refit dtau 3.7e-7 (D 12), 5.3e-8 (D 4); no-refit dtau 2.25e-5 to 5.8e-6 |
| stage 1 `--mutate=gain`, `drift`, `yext` (D 12 n14, D 4 n18) | 1 each | 4, 5, 1 of 7 checks fail (D 12); 5, 5, 1 (D 4) |
| `aim_flow.py stage1` n18, n28 | 1 | a false multiplier above 13.3 takes the run over |
| `aim_flow.py stage2` D 12 n0 24 K 2 E 1e-3 (100 and 45 rounds, `--norefit`, `--refine=2`) | 1 | best visit 0 to 1 extrema of solution 1 |
| stage 2 D 12 K 2 E 1e-4 (n14, n24), K 0 E 1e-3 | 1 | same |
| stage 2 D 12 K 1 E 1e-3, K 2 E 1e-3 `--family=mode`, K 2 E 1e-3 `--refine=2` bracket | 2, 2, 1 | no bracket (both ends horizon), no bracket, no visit |
| stage 2 D 4 (K 1 E 1e-3 n18 and n40, E 1e-4 n18) | 1 | best visit 1 extremum |
| stage 2 D 4 (K 1 E 1e-4 n40, K 2 E 1e-4 n18, E 0) | 2 | no bracket |
| `false_spectrum.py` D 12 s1 (8 grids), s2 (4), D 4 s1, s2 | 0 each | kept 2, 2, 2, 2 multipliers (11 to 22 false rows at D 12) |
| `false_spectrum.py` walk D 4.6 to 9.5 (D 4 grid), D 4.6 to 11 (D 12 grid), D 12 | 0 each | false rows 0 up to D 10, 3 at D 11, 6 at D 12 |
| `false_spectrum.py --mutate=shift|drop|loose` D 11 | 1 each | controls fire |
| same at D 6 | 1, 1, 0 | `loose` exits 0: nothing at D 6 is false, so it cannot fire |
| `wrap_prose.py --since origin/main` | 0 | 0 of 471 files gained long lines |
| `proof_status_lint.py`, `check_links.py`, `check_csv_makers.py`, `solver/proof/check_la_sites.py` | 0 each | |
| `make_doc_index.py check` | 0 after `write` | regenerated notes/README.md and SOFTWARE.md |

## Forecast scoring

D 12 forecast (solution 1 for at least 8 half periods, reached from solution 2 plus 1e-3 of a growing mode): wrong.
Stage 1: invariance right (3.7e-7), dwell and the end of the no-refit run wrong. D 4: shift multiplier 2.879 right,
invariance right, 15 extrema unplanted right in size, no visit right, 2 half periods near solution 2 wrong. Full table
in notes/AIM_FLOW.md.

## Not done

- Exact cut or rescale of the frame at each zero (the method of AIM_TUNE.md). Only the continuous clamped drift was
  built.
- Solution 2 with two tuned numbers; D 12 K 3 and E above 1e-3; D 4 at other E.
- D 10.5 to 10.9 false-multiplier check; D 11.5; solution 2 in the D walk; no D 11.75 by a step down from D 12 (did not
  converge; the D 11 state is from the walk up).
- Win2's D 4 results were not read before the D 4 stage was committed. They were not read afterwards either.

## Anything wrong in the notes

- `cascade_dd.py modes` keeps real multipliers only, so complex false ones are invisible to any mode count made with it.
- The n0-only two-grid rule of growth_flow.py does not remove the false pair of modulus 1.173 at D 12 (it depends on
  nn).
- notes/CASCADE_DD.md: the "Controls" correction and the 0.3 quiet-cut caveat are in commits 46673a011 and f55924506.
  F1411 and F1430 as stated before the audit are to be corrected at the merge (per the exchange).
- notes/AIM_FLOW.md said before this check that the D 12 tuned ends "are a step in x at a fixed clock, with no dwell";
  that was the quiet timer, and the note now says so (sections Verdict, Stage 2 reading 1 and Borders).
- An early reading in my own note (same grid confound between n14 45 rounds and n24 100 rounds) and a first claim that
  ends are decided by amplified integration noise were replaced by a same-grid rerun and a step-halving rerun; the noise
  hypothesis is not supported (ends unchanged to 6 digits on the dispersal side).

## Proposed findings row

flow_cascade repeat of the aim tuning, numerical evidence, negative. From solution 2 plus a growing mode, no tuned run
visits solution 1 at D 4 (the border is a jump). At D 12 the bracket is the quiet timer: its ends agree to 2e-16 until
it stops one, so that run tests nothing. Refit holds the frame on solution 1 to 3.7e-7, is lost off an orbit.

## Proposed issue comment

#1331, flow_cascade repeat (branch wip/i1331-aim2p, raw I1331-aim2p-dh610 at 8d38e9aa): no visit to solution 1 at D 4 (ends part at clock 1.1 to 1.3, one quiet for 3.0 of clock with 2m/r 0.0000, the other at a horizon with 0.95 to 0.99: a jump). At D 12 the bracket is not a fate border: the two ends agree in H(0) to 2e-16 until the quiet timer stops the dispersal end (9.776 = 7.78 + 2), while the horizon end has a feature at X = 0.82 in the cone and collapses 0.43 of clock later (2m/r 0.0094 against 0.96). Stage 2 at D 12 is therefore no test of AIM_TUNE, like the cut runs of AIM_TUNE_D4. The refit holds the frame on planted end points on solution 1 (3.7e-7 in proper time at D 12, 5.3e-8 at D 4) and is lost once the run is on no orbit; an exact cut at each zero is not built. False growing multipliers of the half-period map: none at D 4 to 10, three rows at D 11, six at D 12; the n0-only rule of growth_flow.py keeps a complex pair of modulus 1.173 at D 12.

## Relations (relations.csv not edited)

Changed wording: R173 (collapse next to solution 2 to solution 1: this program does not reproduce it at D 4, and at D 12
its bracket is a timer, so it does not test it), R216 and R174 (runs end on the homogeneous or disperse fate; the tuned
ends here are a step in x at fixed clock), R220 (strength against aim: same border reading at the run level), R172 and
R222 (unchanged; the mode counts of solution 2 were 4 growing, 3 physical + the shift one), R033 (count of growing
modes: false ones appear from D 11 in this program and are removed only by a two-grid rule over n0 and nn), R214 (false
growth rates: the grid-dependent multipliers here are not rounding; they move with nn), R194 and R026 (no change).

New rows (topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, source):

1. Computation, false multipliers of the half-period map of the flow program, D, "None at D 4 to D 10, three rows at D
   11 and six at D 12 on the grids tried", threshold, numerical evidence, solution 1, "grids n0 24 and 30, nn 24 and 44
   (D 12 grid), n0 18 and 30, nn 36 and 44 (D 4 grid)", , notes/AIM_FLOW.md
2. Computation, two-grid rule of growth_flow.py, complex false pair at D 12, "The n0-only rule keeps the pair of modulus
   1.173 (share 0.34 to 0.59); it moves with nn", limit, numerical evidence, D 12 solution 1 and solution 2, , ,
   notes/AIM_FLOW.md
3. Near-critical collapse, tuned strength from solution 2 (flow program), visit to solution 1, "No visit at D 4 in
   double-double (border is a jump). At D 12 the bracket is cut by the quiet timer (ends equal to 2e-16 until it), so no
   test", negative result, numerical evidence, D 4 (jump) and D 12 (timer), "refit on orbit constants, no exact cut", ,
   notes/AIM_FLOW.md
4. Computation, stopping rule of a run with a quiet timer, border of a bisection, "A bisection on the class of a
   timer-cut run splits where a late feature crosses a threshold, not fates; check that the two ends part before the
   timer starts", warning, numerical evidence, flow_cascade stage 2 at D 12 (qmax 2), "border_check.py", ,
   notes/AIM_FLOW.md
