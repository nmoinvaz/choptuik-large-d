# A second program for the passage factors and the flux constant (#1326)

## Forecasts, committed before any passage factor was computed

By hand, from α h + β = 2πij of [PERIOD_FROM_ENDS.md](PERIOD_FROM_ENDS.md) section 1, with
β = iπ(q − θ₀ − w₀/2)/w₀ + ln(c f/(8Θ)) and tanh θ₀ = s/3:

1. The step needs neither f nor Θ. Both are free of h. Re α vanishes at F = 3/s, so long rests have F = 3/s + K/h, with
   K set by Re β. Then h Im α(F) + Im β = 2πj gives dh/dj = 2π/Im α(3/s) up to terms of order 1/h². f and Θ enter K and
   the offset only.
2. Θ at D = 4 is 2.377 within 1 %, the value in [REST_LENGTH.md](REST_LENGTH.md) section 1.
3. f at D = 4 and F = 2, counted from i = 0, has size 0.60 within 1 % or its inverse, and a phase of 0.26 of a turn
   within 0.01 (the numbers of the same section). Counted from i = 1 it does not.
