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
