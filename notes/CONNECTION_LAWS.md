# One exponent at every light cone, and what it ties together (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).

## Forecasts, written before their runs

**2026-12-28, rates and trial strengths** (`solver/newmath/cone_law_rates.py`, before `rates` and `trial` were run).
Seen before: the rates of six members (n = ∞, 20, 40, 80) and the stored rates of `no_echo_pairs.csv`. Not seen: the
five members of MEMBERS and every trial r.
- Members: rate over 1 − Q within 0.02 of 2, 0.05 of 3 and 0.12 of 4.
- Trial r between two members: the zeros in λ of the disturbance's rough part lie within 0.05(1 − Q) of (1 − Q)(J − 3/4 −
  b(1 − Q/2)/r − m), m whole, for 1.4 < λ/(1 − Q) < 3.6.
- The size of that rough part over the solution's own is the formula of the script's docstring within 3/r of itself, at
  eight rates of which two are complex. No constant is fitted.

**2026-12-28, second version of the trial test, before it was run.** The first version read the rough part from the late
coefficients of the center's series. It failed at every trial r, and so did its reading of the solution's own rough part:
with J near 10 to 30 the coefficients at 240 to 300 are not late enough. So it says nothing about the formula. The new
version continues the equations around the cone, where the rough part is an imaginary part. It was tried at three trial
r (n = 40, J = 9.25 and 9.5; n = 90, J = 12.4) and agrees there to 2% to 20% for λ > 0 and less well for λ < 0. Not seen:
the five r of TRIAL. Bar: the miss is below 1.5/r of the size of the formula's terms at all eight rates and both
places, and falls with r at Q = 0.3. The member n = 12, number 10 is dropped: its Q is 0.67, and above Q = 1/2 the
series ends before the cone.
