# How far does the free search for the center's course reach? (#1326)

Runs of [center_climb.py](../solver/newmath/center_climb.py), described in [CENTER_CLIMB.md](CENTER_CLIMB.md). All results are computed.

## Forecast, written before the first run

Cases are the 14 commands: 9 `free` (D 4 solution 4 at four δ, D 4 solution 6 at M 5, D 5, 4.5, 3.5) and 5 `valley`.

- h within 0.5 % of the solved one: 12 of 14 (7 of 9 `free`, 5 of 5 `valley`).
- L within 5 %: 0 of 9 `free`, 4 of 5 `valley`.
- From three wrong starts for each of solutions 4, 5 and 6: h returns within 0.1 % of the first search's in 7 of 9, L within
  5 % in 5 of 9.
