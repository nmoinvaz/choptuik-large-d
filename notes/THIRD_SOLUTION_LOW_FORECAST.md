# Forecast, stage 1 (written 2026-12-25 00:5x UTC, before any walk run)

Source: forecast_delta2.py (output forecast_delta2.out). Two extrapolations of Delta(D) of the third,
each a polynomial in 1/(D-2): (a) direct through the 13 ladder states D 45..140, degrees 4-6;
(b) the second's walked Delta plus the third-minus-second difference (degrees 2-4). The spread over
the degrees is the only error estimate; it is a spread over fit choices, not an enclosure.

| D  | Delta forecast | spread over degrees |
|----|----------------|---------------------|
| 40 | 1.9329         | 1e-4                |
| 35 | 2.012          | 1e-3                |
| 30 | 2.119          | 3e-3                |
| 25 | 2.27           | 1e-2                |
| 20 | 2.50-2.53      | 3e-2                |
| 15 | 2.9-3.2        | unusable            |
| 12 | 3.2-3.5 (1-sided guess) | unusable   |
| 10 | 3.4-4.1        | unusable            |

Below D 25 the ladder fit has no information: the walk's own fit of the nearest solved points takes over,
and the step rule (--own 1) sets the guess.

Harmonics (p1 odd, M 32 states, ratio of successive amplitudes): third at D 45 about 0.30 against the
second's 0.234 (ln ratio 0.83). With the singularity at 0.047 against 0.066 (0.71) the third needs about
1.2-1.4 times the second's points.

| D  | M (points) forecast | time per point (3 threads, load ~25) |
|----|---------------------|--------------------------------------|
| 45-36 | 32-48 (pilot decides) | qq/od 6 min at M 32, about 3.4x at M 48 |
| 30 | 48                  | 20 min (dd/qd 2-3 min once Delta known) |
| 20 | 64                  | 40 min (dd/qd 5 min)                  |
| 12 | 80-96               | 2 h (dd/qd 15 min)                    |
| 10 | 96-128              | 3 h (dd/qd 25 min)                    |

Pass criteria are the task's three. The held-harmonic effect on Delta is about 1e-4 times the held
amplitude, so a 1e-9 bar needs kf such that the held top is below 1e-5: kf 17-19 or more at D 45.
Predicted: the M 32 kf 13 value (1.8715837462629) differs from the task's 1.87158375284 by 6.6e-9
because of held harmonics; kf 21 should land within 1e-9 of the task's value.

## Settings that passed (kf 13 walk, written by settings_table.py from the walk.jsonl files; 2026-12-25 04:13 UTC)

A point passed when |F| is at the floor and the truncation bars (kc+20, ks+200, steps halved) are below 1e-12. Failures: D 37.5157 and 37.6407 (kc 400): kc+20 moves Delta by 2.3e-12 and 1.1e-12. Next: M 64 there (t5).

| D | kf | kc | ks | M | step h | start max abs F | forecast miss | seconds | folder |
|---|---|---|---|---|---|---|---|---|---|
| 44.75 | 13 | 330 | 504 | 32 | 0.25 | nan | 1.0e-10 | 258 | walk13b |
| 44.5 | 13 | 330 | 504 | 32 | 0.25 | nan | -2.0e-11 | 154 | walk13b |
| 44.25 | 13 | 330 | 504 | 32 | 0.25 | nan | 3.4e-11 | 151 | walk13b |
| 44 | 13 | 330 | 504 | 32 | 0.25 | nan | -5.2e-11 | 150 | walk13b |
| 43.75 | 13 | 330 | 504 | 32 | 0.25 | 2.5e-10 | 7.5e-11 | 147 | walk13d |
| 43.5 | 13 | 330 | 504 | 32 | 0.25 | 3.5e-10 | -8.7e-11 | 162 | walk13d |
| 43.25 | 13 | 330 | 504 | 32 | 0.25 | 3.9e-10 | 8.4e-11 | 210 | walk13d |
| 43 | 13 | 330 | 504 | 32 | 0.25 | 2.8e-10 | -5.2e-11 | 175 | walk13d |
| 42.75 | 13 | 330 | 504 | 32 | 0.25 | 1.1e-10 | 1.8e-11 | 176 | walk13d |
| 42.5 | 13 | 330 | 504 | 32 | 0.25 | 2.5e-19 | 4.8e-20 | 55 | walk13d |
| 42.125 | 13 | 330 | 504 | 32 | 0.375 | 9.9e-19 | 1.9e-19 | 57 | walk13d |
| 41.8438 | 13 | 330 | 504 | 32 | 0.28125 | 1.0e-18 | 1.9e-19 | 49 | walk13d |
| 41.4063 | 13 | 330 | 504 | 32 | 0.4375 | 4.4e-18 | 8.4e-19 | 49 | walk13d |
| 41.0938 | 13 | 330 | 504 | 32 | 0.3125 | 4.2e-18 | 9.1e-19 | 93 | walk13d |
| 40.5938 | 13 | 330 | 504 | 32 | 0.5 | 2.0e-17 | 3.0e-18 | 129 | walk13d |
| 40.2188 | 13 | 330 | 504 | 32 | 0.375 | 2.2e-17 | 5.8e-18 | 138 | walk13d |
| 40.0782 | 13 | 330 | 504 | 32 | 0.140625 | 2.8e-18 | 2.6e-19 | 95 | walk13d |
| 40.0157 | 13 | 400 | 504 | 32 | 0.0625 | 1.3e-19 | 3.6e-20 | 58 | walk13e |
| 39.8907 | 13 | 400 | 504 | 32 | 0.125 | 5.3e-20 | 5.1e-21 | 60 | walk13e |
| 39.7032 | 13 | 400 | 504 | 32 | 0.1875 | 6.3e-20 | 1.5e-20 | 59 | walk13e |
| 39.4532 | 13 | 400 | 504 | 32 | 0.25 | 1.4e-19 | 2.4e-20 | 61 | walk13e |
| 39.0782 | 13 | 400 | 504 | 32 | 0.375 | 9.2e-19 | 1.6e-19 | 57 | walk13e |
| 38.5157 | 13 | 400 | 504 | 32 | 0.5625 | 1.4e-17 | 2.7e-18 | 101 | walk13e |
| 38.0782 | 13 | 400 | 504 | 32 | 0.4375 | 3.3e-17 | 5.8e-18 | 104 | walk13e |
| 37.7657 | 13 | 400 | 504 | 32 | 0.3125 | 2.7e-17 | 5.0e-18 | 60 | walk13e |
| 37.7032 | 13 | 400 | 504 | 32 | 0.0625 | 1.2e-18 | 1.8e-19 | 57 | walk13e |
