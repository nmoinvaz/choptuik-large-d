# Report, round 2 of #1331: the cascade test with the end point as a second tuned number

Written 2027-01-01 04:30 UTC on dh370-fedora. Branch `wip/i1331-cascade` at 6dcfa1621 (four new commits on
origin/merge/cascade 9d52cd25c). Raw folder `I1331-cascade2-dh370` in choptuik-large-d-raw2 (9384fb4e).

## Verdict

**Not shown, not refuted.** With the shift b of the end point and the strength x1 tuned, read in each run's own clock
(-ln(T* - tau), T* fitted), no run has an oscillation of half period 1.7227 before the homogeneous collapse, at any of 13
values of b and at any of the 148 re-read runs near solution 2 (fit of solution 1's cycle 0.36 to 0.78 of the rms
against 0.25). The control passes: solution 1 with b = 1e-2 fits at 0.009 over 5.9 half periods.

The limit is the arithmetic. The dwell near solution 2 is at most 2.4 half periods in float64: the bisection of x1 stops
at 1.7e-16, that leak grows as e^{2.877 s} and reaches the size of mode 2's content (1e-11 e^{1.761 s}) at s about 10.
A longer dwell needs x1 to 1e-18 relative to mode 2, and x2 to the same. So a visit near solution 1 after a longer
dwell is not excluded. With the second strength x2 tuned, the end is the homogeneous collapse, of one sign for x2 below
-1.9e-5 and of the other sign above -1.8e-5; a central horizon above +1.4e-5.

## What was done, in the order t5 gave

1. Forecast first: `forecast2.md` (raw folder), one table and four addenda, each written before the runs it covers.
2. Step 3, the cheap readout (no second bisection): horizon side near the circle's threshold, re-read in its own end
   point. Solution 2: at most three extrema of its own kind (-2.90, +2.55 to +2.86, -0.5 to -0.9), fit 0.36 to 0.49 over
   at most 1.6 half periods, no fit. Solution 3: one extremum (-4.16), no fit.
3. Step 4, control: solution 1 with b = 1e-2 (and 0, 3e-2): fit 0.009 over 5.9 half periods, T* 0.382654 (tau at the
   end 0.382650); six half periods come back after the re-reading.
4. Step 2, two numbers: 13 values of b (-3e-3 to 3e-3), x1 bisected at each. x1*(b) = x1*(0) + 1.77 b² (1.77 ± 0.03,
   the range of twelve ratios 1.75 to 1.80). The clock -ln(T* - tau) of the run's end: s_end 6.7 to 10.9, no maximum
   beyond scatter, longest dwell 2.4 half periods at b = -1e-5. No half period 1.7227 at any b.
5. Second strength x2, to get past 2.5 half periods: x2 = +1e-4 ends on a central horizon (slope -6, core at X 0), s 5.78.
   x2 = -1e-4 gives two extrema, then 4.0 to 16.5 in s on the homogeneous collapse (|slope| 0.4087 to 0.4121 against
   0.40825, min |grad r|² 0.742 to 0.757 against 0.75, core at X 0.6245), end at s 18.6 to 30.7. Longest at b = -7e-4 (10.5
   to 27.0, s_end 30.7; its dispersal side 23.8). Fit of solution 1's cycle, the 10 runs of `cascade_aim_x2_reread.csv`: rms ratio 0.47 to 0.78.
6. Search in x2 (ten rounds of six, b = 0): the class "has a stretch" is not a change of kind (54 of 54 runs with
   x2 <= -2.6e-5 have two extrema and slope -0.393 to -0.401). The change of kind is a flip of the sign of the end in x2
   = -1.95e-5 to -1.78e-5 (scan of twelve values, section 3.9): 2 extrema and slope -0.40 to -0.57 below, 3 extrema (third
   -3.4 to -5.6, larger than solution 2's 2.90) and slope +0.26 to +0.40 above; in the band the two sides of x1 differ. The
   third swing grows toward the band without a plateau.
7. Step 5, modes left: the table is in `notes/CASCADE.md` 3.8 (stage 0: 1, 2, 3, shift; stage 1: 2, 3, shift; stage 2: 3,
   shift; stage 3: shift). Seen at stage 1: the homogeneous collapse (x2 < 0) and the central horizon (x2 > 0). Stage 2
   (x1 and x2 tuned, leaves along mode 3) is not seen: its dwell is not longer than stage 1's, because x2 cannot be tuned
   below the float64 floor.

## Commits on wip/i1331-cascade (over origin/merge/cascade)

| Commit | Title |
|---|---|
| 1e612a834 | newmath: re-read the cascade runs in their own end point |
| 0a6104264 | newmath: follow solution 2 with x2 tuned and find the homogeneous collapse |
| 7c2e332f5 | notes: add CASCADE 3.8 and the x2 search of solution 2 |
| 6dcfa1621 | notes: add CASCADE 3.9, the sign of the end flips in x2 |

New script `solver/newmath/cascade_aim.py` (commands track, reread, clock, check, svg, search; float64 only), CSVs
`cascade_aim_*.csv`, `cascade_aim.svg`, sections 3.8 and 3.9 and the new Reproduction block of `notes/CASCADE.md`.
The flow program itself is not in the repository.

## Commands with exit codes (each run from solver/newmath on dh370-fedora)

| Command | Exit | Decisive line |
|---|---|---|
| `reread` on the three solution 1 control runs | 0 | "a run fits the solution-1 template within 0.25 of its rms over at least 2 half periods: yes" |
| `check` | 0 | "sol 1, b 1e-2 horizon rms ratio 0.009 over 5.9 half periods"; "check: all controls as expected" |
| `check --mutate=period` | 1 | "check: planted field not recovered; sol 1, b 1e-2 does not fit" (planted rms 0.693, sol 1 rms 0.847) |
| `clock` on the 13 plane runs; diff against `cascade_aim_plane.csv` | 0 | identical |
| `clock` on the 12 x2 = -1e-4 runs; diff against `cascade_aim_x2.csv` | 0 | identical |
| same with `--expect_hom` | 1 | b = -6e-3 has no stretch (by design) |
| same with `--expect_hom --mutate=slope` | 1 | slope 0.6 is not found |
| `clock` on `x2m_b-7e-4` with `--expect_hom` | 0 | horizon side stretch 10.5 to 27.0, slope -0.4092, g 0.748; dispersal side 10.5 to 18.5 | |
| same with `--mutate=slope` | 1 | no stretch columns printed (control fires) |
| `clock` on the x2 = +1e-4 runs; diff | 0 | identical |
| `search` (ten rounds, about 75 min) | 0 | bracket [-3.44437678e-5, -3.44437671e-5], class flips run to run below width 1e-8 (noise) |
| `search --mutate=slope --rounds=1` | 1 | "the ends are not N and P: ['P', 'P']" |
| `clock` on the 62 search runs; diff against `cascade_aim_x2search_clock.csv` | 0 | identical |
| `reread` on the 62 search runs (124 runs with both sides) | 1 | rms ratio 0.4699 to 0.7676, no fit |
| `clock` on the 12 scan runs | 0 | `cascade_aim_x2scan.csv` |
| `reread` on the 12 scan runs (24 runs) | 1 | rms ratio 0.528 to 0.647, no fit |
| `svg --check` / `svg --check --mutate=shift` | 0 / 1 | current / the mutated plot differs |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, `check_terms.py`, `solver/proof/check_la_sites.py` | 0 each | see the terminal |

## Forecast scored

| Item | Forecast | Result | Score |
|---|---|---|---|
| Step 3: half period within 3% of 1.7227 | no (75%) | no | right |
| Step 3: extrema after solution 2's last | at most 1 | none | right |
| Step 4 control | 5 to 6 half periods, 1.7227 | 5.5 to 6.0, 1.723 | right |
| Step 4: T* differs from the frame's by ~1e-3 of tau | order 1e-3 | 1.1e-3 between b = 0 and 1e-2 | right |
| Step 2: end clock flat in b, 4.6 to 4.9 | flat, no maximum | s_end 6.7 to 10.9 (double limit), no maximum beyond scatter | magnitude wrong, shape right |
| Step 2: oscillation 1.7227 before the end | none (70%) | none | right |
| Addendum 1 (x2 = ±1e-4): leaves later than s 10 for every b | yes (85%) | x2 < 0 yes, x2 > 0 no (5.78) | wrong for one sign |
| Addendum 1: no 1.7227 oscillation | no (65%) | none | right |
| Addendum 1: tail slope 0.2 to 0.45 for one sign | yes | -0.40 (the other sign -6) | right |
| Addendum 2: longest end at some b* in (-6e-3, -5e-4); 3 s later than b = 0; scatter 2 s | 70%, 65% | b* = -7e-4: lo 30.7 against 18.7 at b = 0 (+12.1 s); hi best at -3e-3, 27.3 against 22.4 (+4.9 s); scatter at one b up to 6.9 s (b = -7e-4) | right, scatter larger |
| Addendum 2: stretch slope -0.4085 ± 0.005, g 0.749 ± 0.005, at least 5 s at every b | 85% | |slope| 0.4087 to 0.4121 (within 0.0039); g 0.742 to 0.757; 17 of 22 stretches at least 5 s, 2 of 24 runs have none | wrong for g and length |
| Addendum 3: the class changes once | 85% | irregular, flips run to run below width 1e-8 | wrong |
| Addendum 3: x2* below 1e-8 | 65% | class band at -3.4e-5, sign flip at -1.8e-5 | wrong |
| Addendum 3: nearest runs at most 3 half periods, end later than s 10 | 80%, 60% | scan of x2 = -2.5e-5 to -1.5e-5: 2 or 3 extrema, s_end 12.1 to 22.0 | right |
| Addendum 3: no 1.7227 oscillation; no third kind of end | 80%, 70% | none; only the slope -0.73 run fits no class | right, one borderline |
| Addendum 4: one sign change in a band narrower than 6e-6 | 70% | inside (-1.95e-5, -1.78e-5) | right |
| Addendum 4: largest s_end at the change | 40% | 21.1 at -1.5e-5, not at the change | wrong |
| Addendum 4: third kind of end | 25% | one run (slope -0.73) | right |
| Addendum 5: the two sides of x1 end with opposite signs at some x2 | 60% | at -1.85e-5, -1.8e-5, -1.7e-5 | right |
| Addendum 5: at most 3 extrema | 75% | 3 | right |
| Addendum 5: a run stays on solution 2 for 3 half periods or more | 25% | none (third extremum -4.3 to -5.6) | right |
| Addendum 5: no 1.7227 oscillation | 85% | rms 0.53 to 0.65 | right |

The forecast of the class in x2 was wrong in a way that matters: I bisected on a criterion (length of a stretch) that
is not a change of kind, and found that only after the search ended. The scan at Addendum 4 replaced it.

## Not done

- Stage 3 (x1, x2, x3 tuned): each needs a tuning below the float64 floor. A run with quad precision in the flow would
  do it; the flow program is float64 only.
- A dwell longer than 2.5 half periods: the same limit.
- Solution 3 with two or more numbers tuned.
- The region x2 from -1.4e-5 to +1.4e-5 is sampled at two values.

## Wrong or out of date in the notes

- `notes/CASCADE.md` 3.4 (round 1): "the end clocks stop growing after about ten steps" is the float64 floor of the
  bisection, not a property of solution 2. I changed the sentence in 3.4 and the Summary.
- The Summary of round 1 said the other sign of x2 gives "a long-lived state neither solution 1 nor 2, not identified".
  It is the homogeneous collapse (3.7, 3.8). Changed.
- `notes/WHICH_SOLUTION.md`: text below. Not edited by me.

## Relations

Searched `relations.csv` first.

| Id | Effect | New wording |
|---|---|---|
| R173 | sharpened, stays open | "Does it go over to solution 1 at the threshold? Not seen at D 4 in the cone frame: with the strength and the end point tuned, a run next to solution 2 dwells at most 2.4 half periods (float64) and ends on the homogeneous collapse, with no oscillation of half period 1.7227. The second program's tuning was probably of the aim. A longer dwell needs more than float64." |
| R172 | not touched | no run reached solution 1; this does not bear on why only solution 1 |
| R150, R089 | confirmed for the end state | the end of an orbit that leaves solution 2 is the flat homogeneous collapse (slope 0.408, min grad r² 0.75, one growing mode, the shift, rate 2/3) |
| R033 | consistent | the three physical modes of solution 2 and the shift (0.339) are used as stage 0 to 3 |

New rows (columns: topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, source):

1. Near-critical collapse, orbit leaving solution 2 along its second mode, end state, "The sign of x2, the strength of the second growing mode, sets the end: the homogeneous collapse of one sign for x2 below -1.9e-5, of the other sign above -1.8e-5, a central horizon above +1.4e-5 (in units of the note)", condition, numerical evidence, D 4 cone frame float64, "band of 1.7e-6 set by the float64 floor of x1", (new finding), notes/CASCADE.md.
2. Near-critical collapse, the extra mode of the cone frame, shift of the end time, "Rates 0.614 (solution 1), 0.339 (solution 2), 0.232 (solution 3); not rate 1. The homogeneous collapse has one growing mode, the shift, at rate 2/3", equality, numerical evidence, D 4, "solution 1 + b v_shift could not be planted", (round 1 finding), notes/CASCADE.md.

## Text for notes/WHICH_SOLUTION.md

> **Solution 2 at its threshold, in the cone frame (#1331, D 4).** The orbit stays near solution 2 for at most 2.4 half
> periods in float64 and leaves along its second mode, not along solution 1's. With the end point (shift b) and the strength
> x1 tuned, and read in the run's own clock, no run shows an oscillation of half period 1.7227 before the end; the
> fit of solution 1's cycle is 0.36 to 0.78 of the rms (a fit is below 0.25) on 148 runs, while the control (solution 1,
> b = 1e-2) fits at 0.009. The end is the flat homogeneous collapse. A longer dwell, and so a visit near solution 1, is not
> excluded: it needs x1 and the second strength to 1e-18 in the content of mode 2. See notes/CASCADE.md 3.8 and 3.9.

## Proposed findings row (at most 400 characters)

numerical evidence: At D 4, in the cone frame, solution 2 tuned by x1 and the end point b (13 values) leaves along its second mode after at most 2.4 half periods (float64) and ends on the homogeneous collapse; its sign flips at x2 = -1.95e-5 to -1.78e-5, a central horizon above +1.4e-5; no half period 1.7227 in 148 re-read runs, the control fits. The cascade is not shown and not refuted.

## Proposed issue comment

Round 2 of the cascade question is done at D 4 in float64. With the end point and the strength tuned and the runs read
in their own clock, no run near solution 2 oscillates with half period 1.7227 before the homogeneous collapse; solution 1
with a wrong aim still shows its six half periods. Solution 2 is left along its second mode after at most 2.4 half
periods, which is the float64 limit, so the cascade is not shown and not refuted. The end of the orbit is the homogeneous
collapse (sign set by x2 around -1.8e-5) or a central horizon (x2 above +1.4e-5). The next test needs higher precision in
the flow. Branch wip/i1331-cascade, notes/CASCADE.md 3.8 and 3.9.
