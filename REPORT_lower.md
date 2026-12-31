# Growing modes from the lower solutions: next order, finite D, echo (#1326)

## Verdict

**None of the three formula bars is met.** No corrected formula without an echo, none at finite D, and none with an
echo. What stands is below, all as numerical evidence.

1. **The formula without an echo, 2 + r_m(r_j − r_m), is not the leading order away from the top.** At x = 0.85 of the
   spectrum its miss, read in the level N, goes −0.031, −0.056, −0.126, −0.200 at indexes 10, 15, 29, 43. So the
   correction is not one function of r_m/r_j.
2. **A reason.** The center is not 1 + r²u past y = r²u = −1. It stays small and positive there (0.042, 0.014, 0.0030 at
   indexes 10, 20, 39 at y = −1.5, where the line gives −0.5). The second turning point of the derivation is not on the
   real axis.
3. **Every mode at indexes 11 to 20 is computed** (j − 1 by the winding number). There are 13 complex pairs.
4. **With an echo, a pair is set almost by its number d from the lowest frequency.** Over solutions 6, 10 and 15 the
   growth at fixed d differs by at most 0.19, against at least 0.51 from one d to the next.

## Bars

| part | bar | result |
|---|---|---|
| 1 next order | largest miss at 8, 9, 10 falls 5 times; below 0.02 at 15 and 20 | missed; the old formula gives 0.024, 0.029, 0.039, 0.074, 0.098 at 8, 9, 10, 15, 20, and the top rule is worse |
| 2 pairs | derive the splitting, forecast 11 to 20, compute | computed; not derived; forecast 11 pairs, 8 right, 5 missed |
| 3 finite D | all stored modes at D = 12, 22 within 0.05 | missed; (1 − r²/n)(k + 1) misses up to 0.11; nothing derived from F1289 |
| 4 echo | pairs of 6, 10, 15 within 0.15, nothing fitted, 20 blind | missed; no formula |

## Failures in one list

- The next order: g(y) and the two next-order exponents are in closed form, but the planted control fails. For
  C = 1 + y + y²/r² the zero moves by 1.4, 1.8 and 2.4 times the predicted amount at r = 12, 24, 48.
- The top rule x² = 1 − 2(j − m)/r_j² is not the leading order either: its residual over r² at x = 0.9 is 0.00103,
  0.00119, 0.00127 at indexes 29, 43, 73.
- The integral between the nearest complex turning points stays below 0.5 while the modes need up to 1.6. It is not the
  level function. Which further turning points enter was not worked out.
- The splitting of the pairs was not derived.
- Finite D: no formula.
- With an echo: the same-levels route was not computed (N needs the profile next to its branch point). No combination of
  ω, r, A and shape number beats the plain growth rate and frequency. The nearest rule, the top pair of solution d + 1,
  misses by 0.105, 0.149, 0.203 at 6, 10, 15 and 0.182 at 20 (3 pairs readable), and it is not a formula.
- Part 4 was done in the order (b) then (a).

## Commits (branch wip/i1326-lower)

| commit | title |
|---|---|
| d2b482471 | modes: check the next order of the modes without an echo |
| 29b8ecdef | modes: list the pairs without an echo and compare the echoing ones |
| 75835e504 | modes: record the next order and every mode at indexes 11 to 20 |
| f869f143a | modes: compare the echoing pairs with the lower solutions |
| d350557c9 | modes: test the top rule in the bulk and at a longer series |
| a04723cef | modes: wrap a line in the note on modes without an echo |
| 6297a76e2 | modes: show where the line stops describing the center |

The last commit after these adds this file as REPORT_lower.md, to be dropped.

Raw output: choptuik-large-d-raw2, folder I1326-lower-win2, last commit 60cb9afd.

## Commands

From `solver/newmath`, `no_echo_lower_next.py` unless named. Each control must exit 1.

| command | exit | decisive line | control, exit |
|---|---|---|---|
| center | 0 | PASS (y⁵: limit −1.59919, g −1.60000) | --mutate=g, 1 |
| exponent | 0 | J = 2π(2x − 1) at x = 0.55, 0.7, 0.9, 0.98 | --mutate=term, 1 |
| straight | 0 | at r = 64 the other quantity steps by 0.995, 1.023, 0.992 | --mutate=level, 1 |
| planted | 0 | PASS: the move has the sign of G and does not tend to G | --mutate=sign, 1 |
| pairs 11 … 20 | 0 | winding j − 1 at each index | pairs 12 --mutate=drop, 1 |
| pairs 14 17 18 20 --cut=1.25 | 0 | largest move from the table 0.0e+00 | |
| modes 29:520:… 43:780:… --cut=1.25 | 0 | 8 modes, largest move 0.0e+00 | modes 10:160:1,2 --cut=1.25 --mutate=table, 1 |
| beyond | 0 | C(−1.5) agrees along three paths, positive | --mutate=line, 1 |
| turning | 0 | the integral stays under 0.5 while the modes need more than 1.5 | --mutate=scale, 1 |
| finite | 0 | the bar of 0.05 is missed, largest miss 0.1135 | --mutate=inf, 1 |
| compare | 0 | PASS | --mutate=lower, 1; --mutate=branch, 1 |
| echo_lower.py | 0 | PASS | --mutate=shuffle, 1 |

From the root: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`,
`check_csv_makers.py` and, in solver/proof, `check_la_sites.py` each exit 0.

## Wrong or stale in the notes

Not edited, except where new sections were added.

- NO_ECHO_LOWER.md verdict 1 says "Formal, leading order for large r". Items 1 and 2 above contradict it away from the
  top. A new item 4 of the verdict says so; item 1 is unchanged.
- Section 1 says the center is a straight line up to 1/r². That holds for y above −1 only.
- Section 3 says an error of order one "is not yet visible as a limit". It is visible at fixed x.
- Section 2's two forecast rates at index 15, 8.914 and 9.075, are real modes at 8.981 and 9.031.

## Machine

A full checkout of the second raw repository filled D: for under a minute (4 GB free). git removed the partial worktree.
The logs of the job writing to D: at the time show no write error. A sparse worktree was used instead.

## Proposed findings row (numerical evidence)

At D = infinity the echo-free mode formula 2 + r_m(r_j - r_m) is not the leading order in the bulk: at x = 0.85 its miss
in N grows with r (r² 20 to 86), and the center is not 1 + r²u past y = -1. All modes at indexes 11 to 20 are computed,
with 13 complex pairs. Echoing pairs are set by their number from the lowest frequency within 0.19. No formula found.

## Proposed issue comment

The next order, finite D and echo formulas for the modes from the lower solutions were tried. None meets its bar.

- Without an echo, 2 + r_m(r_j − r_m) is not the leading order away from the top of the spectrum: at x = 0.85 the miss
  grows with r. The center stops following 1 + r²u past y = −1, so the turning point of the derivation is not there.
- Every mode at indexes 11 to 20 is computed; 13 complex pairs.
- With an echo, pair d (counted from the lowest frequency) changes by at most 0.19 over solutions 6, 10, 15. No formula
  in the data of a lower solution was found.

Notes: NO_ECHO_LOWER.md sections 6 to 8 and ECHO_LOWER.md on branch wip/i1326-lower.
