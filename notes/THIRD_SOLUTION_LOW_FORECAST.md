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

## Settings that passed (kf 13 walk at M 32, written by settings_table.py from the walk.jsonl files; 2026-12-25 07:31 UTC)

A point passed when |F| is at the floor and the truncation bars (kc+20, ks+200, steps halved) are below 1e-12. The first
node moves inward as D falls, because the centre series converges only within a radius that shrinks with D:

| D range | first node | kc | folders |
|---|---|---|---|
| 44.75 to 40.08 | 0.3 | 330 | walk13b, walk13d |
| 39.9 to 37.58 | 0.3 | 400 | walk13e (kc 330 fails the kc+20 bar from D 39.9) |
| 41.84 to 28.14 (regridded `--x 0.2`) | 0.2 | 400 | x02, walk13f (0.3 fails at D 37.5157 and 37.6407 at kc 400: kc+20 moves Delta by 2.3e-12 and 1.1e-12; M 48 and 64 regrids of the 0.3 layout start at max \|F\| 4.7e3 to 3e18, so it is the node, not M) |
| 27.14 to 14.39 (regridded `--x 0.1`, node 0.14) | 0.14 | 400 | x01, walk13g, walk13h, walk13i (0.2 fails at D 20.1407, kc+20 2.5e-12) |

Nodes after the first are 0.2..0.7 (0.2 layout) with M 32, ks 504, mob 8, kfreeze 13. Higher kf is a ratio-start ladder
from the same-D kf 13 state (hp/ratio_start.py, kc 400). At M 32 kf 37 is impossible (harmonics stop at 31).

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
| 37.5157 | 13 | 400 | 504 | 32 | 0.0625 | 1.5e-19 | -6.1e-20 | 48 | walk13f |
| 37.3907 | 13 | 400 | 504 | 32 | 0.125 | 8.6e-19 | 2.6e-19 | 95 | walk13f |
| 37.2032 | 13 | 400 | 504 | 32 | 0.1875 | 8.1e-18 | -1.6e-18 | 98 | walk13f |
| 36.9532 | 13 | 400 | 504 | 32 | 0.25 | 7.6e-17 | 1.0e-17 | 93 | walk13f |
| 36.5782 | 13 | 400 | 504 | 32 | 0.375 | 1.1e-15 | -9.9e-17 | 142 | walk13f |
| 36.0157 | 13 | 400 | 504 | 32 | 0.5625 | 1.4e-14 | 8.6e-16 | 142 | walk13f |
| 35.1407 | 13 | 400 | 504 | 32 | 0.875 | 1.0e-13 | -4.0e-15 | 155 | walk13f |
| 34.1407 | 13 | 400 | 504 | 32 | 1.0 | 2.0e-14 | 3.2e-15 | 146 | walk13f |
| 33.1407 | 13 | 400 | 504 | 32 | 1.0 | 1.4e-13 | 2.1e-14 | 126 | walk13f |
| 32.1407 | 13 | 400 | 504 | 32 | 1.0 | 5.6e-13 | 8.6e-14 | 133 | walk13f |
| 31.1407 | 13 | 400 | 504 | 32 | 1.0 | 1.6e-12 | 2.5e-13 | 137 | walk13f |
| 30.1407 | 13 | 400 | 504 | 32 | 1.0 | 3.9e-12 | 5.9e-13 | 120 | walk13f |
| 29.1407 | 13 | 400 | 504 | 32 | 1.0 | 8.0e-12 | 1.3e-12 | 152 | walk13f |
| 28.1407 | 13 | 400 | 504 | 32 | 1.0 | 1.5e-11 | 2.6e-12 | 165 | walk13f |
| 27.1407 | 13 | 400 | 504 | 32 | 1.0 | 2.6e-11 | 5.0e-12 | 153 | walk13g |
| 26.1407 | 13 | 400 | 504 | 32 | 1.0 | 4.6e-11 | 9.6e-12 | 208 | walk13g |
| 25.1407 | 13 | 400 | 504 | 32 | 1.0 | 7.9e-11 | 1.8e-11 | 219 | walk13g |
| 24.1407 | 13 | 400 | 504 | 32 | 1.0 | 2.6e-10 | 3.7e-11 | 256 | walk13g |
| 23.1407 | 13 | 400 | 504 | 32 | 1.0 | 7.5e-10 | 8.1e-11 | 212 | walk13g |
| 22.1407 | 13 | 400 | 504 | 32 | 1.0 | 1.8e-09 | 2.2e-10 | 289 | walk13g |
| 21.1407 | 13 | 400 | 504 | 32 | 1.0 | 5.1e-09 | 6.7e-10 | 288 | walk13g |
| 20.6407 | 13 | 400 | 504 | 32 | 0.5 | 3.0e-09 | 2.0e-10 | 253 | walk13g |
| 20.3907 | 13 | 400 | 504 | 32 | 0.25 | 6.7e-10 | -8.7e-12 | 259 | walk13g |
| 20.1407 | 13 | 400 | 504 | 32 | 0.25 | 2.8e-10 | -1.6e-11 | 263 | walk13h |
| 19.8907 | 13 | 400 | 504 | 32 | 0.25 | 1.1e-10 | -9.5e-12 | 284 | walk13h |
| 19.6407 | 13 | 400 | 504 | 32 | 0.25 | 5.2e-11 | -4.1e-12 | 312 | walk13h |
| 19.3907 | 13 | 400 | 504 | 32 | 0.25 | 3.0e-11 | -9.3e-13 | 277 | walk13h |
| 19.1407 | 13 | 400 | 504 | 32 | 0.25 | 1.7e-10 | -8.6e-12 | 321 | walk13i |
| 18.7657 | 13 | 400 | 504 | 32 | 0.375 | 3.4e-10 | 8.0e-12 | 264 | walk13i |
| 18.3907 | 13 | 400 | 504 | 32 | 0.375 | 5.1e-10 | 4.1e-11 | 332 | walk13i |
| 18.0157 | 13 | 400 | 504 | 32 | 0.375 | 8.0e-10 | 6.8e-11 | 291 | walk13i |
| 17.6407 | 13 | 400 | 504 | 32 | 0.375 | 1.0e-09 | 6.6e-11 | 332 | walk13i |
| 17.2657 | 13 | 400 | 504 | 32 | 0.375 | 1.3e-09 | 1.5e-11 | 338 | walk13i |
| 16.8907 | 13 | 400 | 504 | 32 | 0.375 | 2.2e-09 | -1.1e-10 | 281 | walk13i |
| 16.7032 | 13 | 400 | 504 | 32 | 0.1875 | 5.9e-10 | -5.1e-11 | 340 | walk13i |
| 16.5157 | 13 | 400 | 504 | 32 | 0.1875 | 2.8e-10 | -2.4e-11 | 342 | walk13i |
| 16.2657 | 13 | 400 | 504 | 32 | 0.25 | 2.8e-10 | -2.7e-11 | 348 | walk13i |
| 15.8907 | 13 | 400 | 504 | 32 | 0.375 | 7.0e-10 | -8.9e-11 | 237 | walk13i |
| 15.5157 | 13 | 400 | 504 | 32 | 0.375 | 9.0e-10 | -1.5e-10 | 351 | walk13i |
| 15.1407 | 13 | 400 | 504 | 32 | 0.375 | 4.1e-09 | 5.9e-11 | 341 | walk13i |
| 14.9532 | 13 | 400 | 504 | 32 | 0.1875 | 1.7e-09 | 2.3e-10 | 362 | walk13i |
| 14.7657 | 13 | 400 | 504 | 32 | 0.1875 | 1.1e-09 | 2.7e-10 | 367 | walk13i |
| 14.5782 | 13 | 400 | 504 | 32 | 0.1875 | 9.1e-10 | 2.7e-10 | 373 | walk13i |
| 14.3907 | 13 | 400 | 504 | 32 | 0.1875 | 1.0e-09 | 2.6e-10 | 448 | walk13i |

## Forecast, the M 48 ladder at D 24.1407 (written 2026-12-25 08:51 UTC, before the run)

Why: at D 14.2032 the M 48 solve moved Delta by +9.4e-7 from M 32 (kf 13), ks 504 -> 704 by +7.6e-10, and the kf 21
ratio start (|rho| 0.86 per two harmonics, |c13| 0.053; at D 30 |rho| 0.52, |c13| 0.0015) did not converge (it 2, |F|
8e-6, lam 0.25). Below about D 20 the p1 harmonics fall too slowly for M 48. The question is where the ladder still
works.

Predicted at D 24.1407, M 48, ks 704, kc 400, node 0.14, 6 threads: kf 13 solve 30 min (|F| floor 1e-28); each ratio
stage 25-40 min; Delta shift kf 13 -> 21 about -1e-7, 21 -> 29 about +2e-8, 29 -> 37 about 3e-9, 37 -> 45 about 5e-10
(counted when the last is below 1e-9). M 48 against M 32 at kf 13: about 2e-8. Stage 1 ends by about 11:30 UTC.

## Forecast, the RT walk down from D 28.1407 (written 2026-12-25 09:37 UTC, before the run)

Solver rtshoot-n (the other agent's, copied; t5's choice), prec d, M 48, cut 1e-2..1e-14, weak 140, 2 threads, nice 12.
Start states D 30 and D 28.1407 (stage files of the overlap solves). Targets 26, 24.1407, 22, 20.1407, 18, 16, 14, 12,
10, the start in 1/D from the last 4 states. Predicted: about 10 min per point; a step of 2 in D passes to D 14, then
halves at least once (2 steps lost to failures); D 10 reached by about 15:00 UTC. Directions left out by the cut: 90-96
at D 28, still above 50 at D 20, none at D 10-12 (t5 expects the change between D 20 and 10). Constraint stays below
1e-8 to D 14. Delta against form S kf 29 M 48 at D 24.1407 (ladder running): within 1e-9 if that ladder is counted. M 64
end points: Delta moves by under 1e-9 above D 16, and by more than 1e-9 at D 10 (not scored until run).

### Scores (2026-12-25 10:41 UTC)

M 48 ladder at D 24.1407: kf 13 solved (it 3, |F| 4.2e-32). Wrong after that: the kf 21 ratio start had max |F| 8.8e-3
(forecast: a stage of 25-40 min that converges), its first step had lam 0 and the solve ended unconverged after 31 min,
and the kc+20 change of |F| there is 4.7e-3, so kc 400 does not hold at this node layout and M. The ladder stops at kf
13 below D 28.14; the last counted form S point is D 28.1407 (kf 29). RT walk by extrapolation in 1/D from the states of
D 30 and D 28.1407: wrong. The starts missed by |F| 3.6e-3 (D 27.9) to 2.8e-2 (D 26); the cut Newton did not finish its
first stage in 8 steps (|F| 6e-7 after a restart). The RT walk is instead started from each D's form S kf 13 M 32 state
mapped to RT (|F| of the mapped start: 1.2e-6 at D 24.14, 7.7e-6 at D 20.14, 9.4e-5 at D 16.27, 2.4e-4 at D 15.14),
solved with cuts 1e-2, 1e-6, 1e-10, 2 threads, about 16 min a point at D 27.14 (forecast 10 min).

## Forecast, RT Delta at D 15 and D 12 (written 2026-12-25 12:05 UTC, before those points are solved)

Extrapolation of the nine RT M 48 Deltas of D 19.1407-27.1407 (stage 1e-2) in 1/(D-2), 1/D and D^-1/2, cubic to quintic.
The range of the nine extrapolations is a spread over fit choices, not an error bar. D 15: Delta 2.9324 (range
2.9313-2.9330). D 14.2032: 3.0325 (3.0306-3.0337), against form S M 48 kf 13 ks 704 at 3.0325694. D 12: 3.395
(3.387-3.402). The RT walk must get to D 15 with the constraint below 1e-5 on 48 points; I expect the constraint to pass
1e-5 near D 16-17 and M 64 to be needed from there (constraint grows 5-fold per 0.4 in D at D 19). RT M 48 at D 14.2032,
if it solves, differs from form S M 48 by under 1e-7 (the form S M 32 value is 9.4e-7 below it).

### Scores (2026-12-25 15:20 UTC)

RT Delta at D 15 and D 14.2032 (forecast of 12:05): D 15, quartic through the nine RT M 64 and M 96 rows (cubic to
quintic, 5 and 7 rows) gives 2.93245 at every degree, forecast 2.9324 (2.9313-2.9330): held. D 14.2032: RT M 64
3.0325627 (M 48 not solved, 3.0325609), forecast 3.0325 (3.0306-3.0337): held; form S M 48 ks 704 is 3.0325694, so RT M
64 differs from it by 6.7e-6, not under 1e-7: wrong, and the scatter of RT below D 15.2 (4e-7 to 1.1e-5 from the form S
M 32 curve) is the reason. D 12: not reached (form S M 32 reaches D 13.5; RT M 64 stops at D 14.2). The same quartic
through the M 64 rows gives 3.397 at D 12, unscored. M 64 needed from D 16-17: held (M 48 constraint 1.2e-5 at D 17.64,
2.8e-5 at D 16.52, M 64 3.0e-6). Constraint grows 5-fold per 0.4 in D at D 19 (forecast): M 64 constraint goes 5.2e-7 (D
19.14), 3.0e-6 (16.52), 8.8e-6 (15.14), 2.1e-5 (14.20): a factor 4 over 5 in D, slower than forecast. Constraint not
falling with M (M 96 9.5e-6 against M 64 8.8e-6 at D 15.14): not forecast.
