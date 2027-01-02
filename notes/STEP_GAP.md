# The step of the half period at D = 5.3 and 5.5 (#1326)

A formula from the dimension alone gives the step of the half period h from one solution to the next:

```math
h_{k+1}-h_k = 2\pi\Big/\Big[\tfrac14\sqrt{n(64-17n)}+\tfrac n{2w_0}\arccos\frac{-\sqrt{n(n+1)}}{8-n}\Big],
\quad n=D-2,\ w_0=2\,\mathrm{arcoth}\sqrt{D-1},\quad D\lt 5.765 .
```

It was written down after the solved steps it had been held against. `hp/data/solutions_all_D.csv` has no step from
solution 3 on between D = 5 and 5.6.

## Forecast, committed 2027-01-02 11:22 UTC, before any solve of this note

- The formula gives a step of 1.2085 at D = 5.3 and 1.1376 at D = 5.5.
- The solved steps 3 to 4, 4 to 5 and 5 to 6 lie 0 to 2 % below it (its miss is −0.5 to +0.6 % at D = 5 and +1.4 to
  +2.5 % at D = 5.6).
- The step from 5 to 6 lies closest to it.

## Second forecast, committed 2027-01-02 12:22 UTC, before any solve of solution 7

The step from 6 to 7 is a second test of the formula. And after a reversal the slowing of the center,
d artanh(1/F)/dτ, swings. The second swing is last seen at D = 4.7 in solution 4, 5.225 in solution 5 and 5.55 in
solution 6.

- If the trend goes on, solution 7 still swings at D = 5.65 and 5.75.
- If the corner of the formula at D = 98/17 = 5.765 is the reason, it swings up to there and never above, and the swing
  at D = 5.65 is already below 10⁻⁴.
