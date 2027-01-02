# The room above the growing modes, D = 4 to 9

Solution k has 2k − 1 growing spherical modes (R033), and the room for them in half turns of a wave is larger
([STORY_GRAVITY.md](STORY_GRAVITY.md) section 3). Computed for solutions 3 to 6: the offset (room less 2k − 1) **drifts
and does not jump**. No mode leaves. [WHY_2K_MINUS_1.md](WHY_2K_MINUS_1.md) explains the count at D = ∞; why it holds
at these D is not explained here.

Method: flow states on two grids and the multipliers of their half-period map in double-double (`flow_period` with a
command `rates`, kept with the raw output). A mode is a real growing rate, above the light cone's rate, that both grids
give. Room and the lag of a rate, in half turns from the rate 0, are those of `story_gravity.py` and `growth_low_d.py`.

| solution | D = 4 | 5 | 6 | 6.5 | 7 | 7.5 | 8 | 8.5 | 9 |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 1.97 | 2.21 | 2.49 | 2.71 | 3.01 | 3.41 | 3.90 | 4.44 | 4.99 |
| 4 | 1.96 | 2.19 | 2.43 | 2.63 | 2.93 | 3.35 | 3.86 | 4.40 | 4.95 |
| 5 | 1.92 | 2.18 | 2.38 | 2.56 | 2.87 | 3.30 | 3.82 | 4.35 | 4.90 |
| 6 | 1.89 | 2.17 | 2.34 | 2.51 | 2.82 | 3.27 | 3.79 | not solved | not solved |

The grids differ by at most 6 × 10⁻⁷ half turns (a grid difference, not a bound). From D = 6 up each step of 0.5 adds
0.17 to 0.55, and neighboring steps differ by at most 0.15. A mode that left would add 1 at once, a pair 2.

## Next to zero and next to the top

- The slowest mode grows with D in every solution (0.35 to 0.90 over the table). Along a smooth branch only a pair could
  leave (section 6 of that note); none does, and no growing mode of the opposite symmetry appears.
- No real decaying rate is closer to 0 than −0.186. The two nearest give way to a complex pair between D = 6.5 and 7
  (solutions 3 to 5) or between 7 and 7.5 (solution 6).
- The fastest mode stays between 3.04 and 3.63. The rate where the wave stops rises from 4.0 to 5.1, and in solutions 3
  to 5 it turns down near D = 8 to 8.5.

## Where the rise sits (half turns gained, smallest to largest over the solutions)

| part of the offset | D = 4 to 6 | D = 6 to 8 | D = 6 to 9 (solutions 3 to 5) |
|---|---|---|---|
| room above the fastest mode | +0.48 to +0.61 | +0.31 to +0.34 | +0.36 to +0.41 |
| last step between modes, less 1 | −0.11 to −0.09 | −0.10 to +0.01 | −0.08 to +0.11 |
| extra spacing below it | −0.12 to +0.04 | +0.49 to +0.75 | +1.18 to +1.67 |
| slowest mode's lag, less 1 | +0.07 to +0.10 | +0.45 to +0.60 | +0.56 to +0.80 |
| offset | +0.45 to +0.52 | +1.41 to +1.45 | +2.50 to +2.52 |

- Up to D = 6 the modes stay put: mode j (slowest first) lags j + 0.57 to 0.82 half turns, the fastest j + 0.86 to
  1.02. The rise is the room above the fastest.
- From D = 6 up every mode's lag grows. At D = 9 the slowest lags j + 1.35 to 1.62 and the fastest j + 3.04 to 3.06.

Two readings of the offset fail.
- **The light cone's rate counted in.** The half-period map has 2k growing numbers, the modes and that rate. Counting
  2k only takes 1 off. Counting the phase from the cone's rate instead of 0 gives 1.29 to 1.38 at D = 4, 1.56 to 1.76
  at 6, 2.76 to 2.86 at 8 and 3.84 to 3.89 at 9.
- **The fastest mode carries the rest.** Its last step and the room above it carry 0.17 to 0.23 of the rise from D = 6
  to 8.

At D = 4 the room above the fastest mode (0.87 to 1.05) is less than the last step between modes (1.30 to 1.36). At
D = 6 it is more (1.48 to 1.52 against 1.21 to 1.25), and it stays more up to 9. So from 6 up a further mode one such
step higher would lie inside the room, and there is none.

## Against other results, and limits

- The three fastest modes agree with `growth_low_d.csv` within 8 × 10⁻⁴, the offsets with `story_gravity.csv` at 13
  points within 4 × 10⁻⁶, the periods at 10 states with other programs within 2 × 10⁻⁹, and the lowest rate with the
  light cone's rate read off the solution within 2 × 10⁻⁵.
- Each grid also gives up to 10 complex growing numbers that the other does not. As in `midcount_count.py` they are not
  counted. At solution 4, D = 6, a third grid gives the same seven modes and none of those numbers.
- Not solved: solution 6 at D = 8.5 and 9 (Newton stalled from extrapolated states). Nothing outside D = 4 to 9.

```
python3 solver/newmath/modes_offset.py check           # every statement above; --mutate=NAME plants a fault
python3 solver/newmath/modes_offset.py plot --check    # modes_offset.svg from modes_offset.csv
git clone https://github.com/nmoinvaz/choptuik-large-d-raw3 ../choptuik-large-d-raw3
python3 solver/newmath/modes_offset.py table ../choptuik-large-d-raw3/I1326-modes69-surface --write
```
