# eight67: solution 8 at D 7 and D 6 (issue #1326)

Status: blocked. No period for D 7 or D 6, and no state below D 11.6. The forecast (kit rounds.md, round 98) was not read.

## Done
| Item | Result |
|---|---|
| Flow start from the stored D 11.6 state | needs `--xc=0.04` and the narrow series (x1 0.05, xs 0.2, yw 0.1, deg 10, 24 pieces) |
| Grid | n0 26 nn 30 nf 22, 24 pieces, k 50; solution 7's n0 20 nn 24 nf 18 loses the h direction |
| D 11.6 solved | period 6.0300113178612641757, +8.3e-7 from the stored 6.030010484181 (check asked 1e-6); matches to -2.8e-8 at Newton step 0 |
| Spread over grids at D 11.6 | about 4e-6 (n0 28 nn 36 nf 26 gives 6.0300071); a spread of solves, not a bound |
| D 12.1 check | not run |

## Blocked: the walk in D
Every step below D 11.6 fails. The closing matrix fixes h only through one left direction, and the residual along it is not a smooth
function of h at the 1e-3 level once the start is off by 1e-5 or more in residual. Free Newton asks dh of -6e-3 where +6e-4 is right.
Tried (logs in raw folder r1/, r2/): free Newton at ΔD 0.002 to 0.05; `pinh` (h fixed; halves the residual per step at best);
`dhcap` (clamp, then least squares with dh held; 5.0e-5 -> 6.6e-8 in one step at D 11.598, then no further progress);
`still=1`; a residual-decrease acceptance. Four close states from the stored grid solutions do not exist (one state only; its grid
solve took 9326 s and 37 GB).

## Code (branch wip/i1326-eight67)
`flow_period`: `floor`, `pinh`, `dhcap`, `still` (from wip/i1326-sixdown), a product-size print under FLOW_WHERE; `flow_period.py start`:
`--xc --yw --deg --series`; `flow_eight.py`: walk, drive, known, moved, table, check (the last four untested).

## Relations
No relations row is changed or added.

## Next
notes: NEXT.md in raw3 `I1326-flow8-dh610`.
