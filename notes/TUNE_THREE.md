# TUNE_THREE: reach solution 2 in a collapse at D = 4 by tuning three numbers (#1331)

Status: in progress.

## Forecast

Written at 2027-01-01 10:56 UTC, before any run.

The hypothesis under test: data that differ from solution 2 by 10 to 30 % at the start, in a smooth shape that is no
mode of it, come to solution 2 when three numbers of the data are tuned, stay one half period longer for each factor
6.4e4 = e^(2.877 × 3.848) in precision, and leave along the three known rates. With one of the three held they do not
come.

The run: `solver/newmath/flow_cascade` (double-double, past light cone), data = stored orbit + a smooth shape + three
tuned smooth shapes. The end point of the frame is a fourth tuned number (its mode has rate 0.339), unless the frame
refits it inside the run. Distance is max |H − H*| over the points divided by max |H*|. A run stays while the distance
is below 0.1.

| Stage | Forecast |
| :-- | :-- |
| solution 1, one number, from 20 % off | reached; stays 8 or more half periods of 1.723 |
| solution 2, three numbers, from 1 % off | reached; stays 4 half periods of 3.848; leaves at 2.877 within 5 % |
| solution 2 from 10 % off | reached (chance 0.8) |
| solution 2 from 20 % off | reached (chance 0.6) |
| solution 2 from 30 % off | reached (chance 0.35): the tuned corrections get too large, or runs collapse before one half period |
| solution 2 from a Gaussian | not reached (chance 0.8) |
| control: two numbers tuned | leaves at 1.113 within 5 %, stays 2 half periods or fewer |
| control: a decaying mode cancelled in place of the third | as with two numbers |

Time: one run to s = 20 takes about 1 minute, and the whole task ends by 17:00 UTC.
