# AIM_THREE_D4: strength and aim tuned together, starting near solution 3 at D = 4 (#1331)

[AIM_THREE.md](AIM_THREE.md) found that at D = 12 a start next to solution 3 goes over to solution 1 and does not stay
near solution 2. This note asks the same in four dimensions.

## Forecast

Written at 2027-01-01 17:41 UTC, before any run that starts at solution 3. What had been run: short evolutions of the
stored slices of solutions 1, 2 and 3 to their next zero, to see where their past light cones sit in the frame of
[AIM_TUNE_D4.md](AIM_TUNE_D4.md).

| Forecast | Chance | Reason |
| :-- | --: | :-- |
| a start 10⁻³ from solution 3, tuned, goes to solution 1 in the end | 85 % | solution 1 is the only one with a single growing mode |
| it comes within 0.1 of solution 2 at some zero | 15 % | solution 2 has three growing modes and one tuned number; 0.14 at best at D = 12 |
| at most one zero is within 0.1 of solution 3 | 90 % | its fastest mode grows 4×10⁷ per half period |
| the state and map of solution 3 give the flow program's five rates within 1 % | 60 % | the frame has to be about 4.5 times wider than for solution 1 |
| the known case (solution 1, same frame) parts at 100.15 within 2 % | 80 % | the wider frame coarsens the grid near the center |

The frame. At a zero the program of AIM_TUNE_D4.md cuts to a domain of 0.34 of the radius of solution 3's past light cone
(traced as the ingoing ray from the cone of a stored slice, J 480). A domain that ends inside the cone closes long before
the next zero, a factor 290 later. The runs here cut 3 times wider, to 1.02 cone radii (9.5 for solution 1, 3.4 for
solution 2). The forecast above said 4.5, from a J 100 probe that was too coarse.
