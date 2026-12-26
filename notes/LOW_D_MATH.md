# A cheaper method for solutions 4 to 11 at low D (#1326)

Work in progress. Numbers are *numerical evidence*.

## Forecasts, written before the runs

1. **What sets J** (2026-12-26 20:20 UTC). On solution 4 at D 18, 12, 10 and 8 the powers used satisfy J ln(1 + a/u_c) = 58, 45, 50, 55, with u_c the
   largest u of the light cone. Forecast for states that had no part in this, solutions 5 (D 10), 6 (D 11), 7 (D 16), 10 and 11 (D 47): the same number
   lies between 38 and 70. A value outside is a miss. A runner's J is the first that passed its J step, not the least that would, so 30 % of slack is
   expected.
2. **D 12, M 41 by `log_colloc.py`.** At 40, 48 and 56 radial points the period is off by 4.3e-3, 9.8e-5 and about 1.6e-6 (first step). Forecast: 64 points
   within 1e-7, 72 within 1e-8 of the converged M 41 value. Pass: 1e-8 against 3.881116833604, up to the change by M. From a start 1e-5 off in the period
   the solve must return to the same value within 1e-10. The control `--mutate=kinetic` must not give that period.
