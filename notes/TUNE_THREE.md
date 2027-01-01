# TUNE_THREE: reach solution 2 in a collapse at D = 4 by tuning three numbers (#1331)

Status: in progress.

## Method

The data are H(X) = (1 + p1) (H*(X) + eps S(X)) + p2 B2(X) + p3 B3(X) + a v(X): H* is solution 2 on one null slice, S
a smooth shape that is added once and held, B2 and B3 two Gaussians, and v the end-point mode. The numbers tuned are p1,
p2, p3 and a. `solver/newmath/tune_three.py` solves for them by Newton's method: the amplitudes of the three growing
modes and of the end-point mode, read with their left vectors at a clock T, are brought to zero, and T is then moved
out stage by stage (24 stages to a half period).

Three things were needed before Newton converged.

- The numbers are combined by the inverse of their linear response, so that each coordinate moves one mode.
- The fastest mode is brought to zero again at every point that Newton tries, and the response of the slower modes is
  measured there. The plain Jacobian is of rank one to one part in a thousand: a change that moves the fastest mode
  also moves the readings of the others, through the data's distance from the solution.
- For solution 1 the stored time steps are halved. At the stored steps a change of 1.5e-8 in the data can move the run
  by 1 % without stopping it. For solution 2 the readings at the stored steps and at a half and a quarter of them agree
  to 1e-7 of their size.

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
