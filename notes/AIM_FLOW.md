# AIM_FLOW: strength tuned near solution 2 with the frame refitted inside the run, in the flow program (D 12 and D 4, #1331)

Status: in progress. A second program for the result of notes/AIM_TUNE.md (branch wip/i1331-aim12, win2), made with
`solver/newmath/flow_cascade` (double-double, H on a light ray in the past light cone), which shares no code with it.

## Forecast

Written at 2027-01-01 10:27 UTC, before any run of this program at D 12. What exists: the flow program and its D 4
runs (notes/CASCADE_DD.md), where the end point of the frame was held, and notes/AIM_TUNE.md's numbers for D 12.

The run: D = 12, solution 2 plus 1e-3 of a growing mode, times 1 + p, with p the one tuned number. The frame is refitted
inside the run at each reversal of the field at the center.

| Question | Forecast |
| :-- | :-- |
| the run reaches solution 1 | yes, half period 1.194595 in s |
| half periods on solution 1 | at least 8 in double-double |
| growth of the difference of the two ends of the bracket | 13.32 per half period (AIM_TUNE: 13.32 to 13.36) |
| half periods near solution 2 | 1 to 2 (its fastest mode grows by 59 per half period at 1e-3) |

Not forecast yet: the stage 1 planted shift and the D 4 run. Their forecasts are written and committed before their runs.
