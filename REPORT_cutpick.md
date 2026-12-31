# #1331 round 3: the bar is missed, and none of J, c, d or the aim removes the drift of the peaks 5 to 7

Bar missed: the best setting holds 0 more half echoes than untuned (bar 5 more), and the cause of the common drift
(peaks .0535 .0467 .0446) is not found.

## Result (numerical evidence)

- At the tuned strength (cone2, p = +5.1298730557e-9, double-double) none of the six runs holds the peak within 2 % of
  .0545 for two half echoes longer than (a), which holds 5 (peaks 1 to 8: .0545 ×4 .0535 .0466 .0446 .0148).
- (b) J 120: 5 held, peaks 5 to 7 within 1 % of (a); fade. (c) c halved: identical to (a) to four digits. (d) d = .1: 3
  held, ends by collapse (p* moved, k = 2). (e) `--aim=1`: 2 held, fade (k = 3). (f) `--aim=1` with d = .1: 2 held,
  collapse.
- The peak the tables carry is the maximum of 1 − g over x ≤ 1/m, and it sits near the light cone. Over all x the peak 5
  of (a) is .0546, so part of the drop at peak 5 is the cut. The peaks 6 and 7 still fall (.0500, .0474).
- Extras, not asked for: d = .025 and .0125 hold 5. `--aim=1` aims from the start-up swing at its first crossing (u* off
  by 8.6e-3); `--aimfrom=3` fixes that, keeps the peaks 1 to 5 equal to (a), and ends by collapse at the tuned strength.
- The aimed edge moves p* from 5.13e-9 to between 6.4256e-12 and 6.4384e-12 (13.3^(−7.3)). At p = 0 it holds 7, the same
  as the unaimed edge at p = 0 (`r22/shift0_dd.log`, 7). Tuning the aimed edge (5 rounds, width 1.28e-14, then both ends
  in full) gives the same peaks as p = 0 to four digits. Gain: 0.
- Item 3 applies: none of the four is the cause. The note ends there. Also found: the tuned unaimed run (a), at 5 held,
  is worse than p = 0.

## Commits (branch wip/i1331-cutpick, tip below)

60b893e28 (q error in section 4), 40ef43140 and 25ee423a5 (aimfrom, radius probes, causes table), b2174f0a5 (print lower
end each round), 1ed976ecd (note section 9), 5939b87d8 (read an end past u*), 88a7381e3 (SOFTWARE.md count). Raw:
I1331-cutpick-dh370 at 958c3f4d in the second raw repository.

## Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| `one_strength_causes.py r3all` | 0 | a_J80 holds 5, m_lo and n_hi 7 |
| `one_strength_causes.py r3all --mutate=shift` | 1 | FAIL a_J80 holds 6, the stored r4 peaks give 5 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 407 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3447 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | check: pass |
| `check_csv_makers.py` | 0 | 1096 tracked CSVs |
| `check_csv_makers.py --mutate=plant`, `stale`, `gone` | 1, 1, 1 | |
| `check_la_sites.py` (solver/proof) | 0 | 3215 sites, 3215 exempt |

## Not done

- No bisection of the six prescribed runs (as told). The aimed edge's bisection stopped at width 1.28e-14 (clock), its
  side test is not an enclosure.
- The solution 2 families were not run with q = .2342 (item 2's condition for them was not met), and the solution 2 rows
  of section 4 remain aimed with solution 1's q.
- The half echoes beyond 7 of (a) were not compared against a fixed bar other than the 2 % count.

## Wrong in the notes

- Section 4's solution 2 rows were aimed with q = .30283 of solution 1, not .2342 (`common` takes `--q`, `s2fix.sh` does
  not pass it). A paragraph now says so; the rows were not rerun.
- The stored peaks are cut at x ≤ 1/m, and the peak lies near the cone, so the drop at peak 5 in the tables is partly
  that cut.
- `--aim=1` with the default `aimfrom=2` is aimed from the start-up swing, so rows e and f are a poor test of aiming in
  flight.

## Proposed findings row (status: numerical evidence)

D 12, solution 1's data: J, c, d and the in-flight aim do not remove the drift at peaks 5 to 7; the aimed edge moves p*
by 13.3^(−7.3) and holds 7 half echoes at p = 0 and at its tuned strength alike, the same as the unaimed edge at p = 0.

## Proposed issue comment

Round 3 of #1331: at the tuned strength none of J 80/120, c halved, d = .1 or `--aim=1` keeps the peaks within 2 % for
two more half echoes than the reference (5). The edge aimed from the third crossing moves the critical strength by
5.1e-9 and holds 7 half echoes at p = 0 and at its tuned strength alike, as the unaimed edge does at p = 0, so the bar
(5 more than untuned) is missed and the cause of the drift is not found. Branch wip/i1331-cutpick, raw
I1331-cutpick-dh370.
