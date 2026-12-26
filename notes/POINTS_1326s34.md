# Solutions 3 and 4 at 48 points, D 50 to 519 (#1326)
**Verdict.** No kf 5 row is solved. Each is *tied tail*: harmonics above the 5th of the centre field are held by
quotients that are not the solution's own. Solution 4's rows miss the series solver's Δ by 7.0×10⁻⁵ (D 50) to 2.4×10⁻⁷
(D 140). Freeing more harmonics did not test it: the t loop of `hp/sixth_grid.py` (M = 48, nodes 0.15 to 0.8,
octo-double) cannot resolve Δ below about 10⁻⁶ at kf 9 and above. `hp/data/grid_1326s34.csv` comes from
`python3 ladder_table.py points write <raw>/I1326-1326s34`; `points check --mutate=shift` exits 1. `error` is the larger
of the largest change and the miss from `series_ref_1326s34.csv` (series Δ to 7 digits: a miss under 5×10⁻⁸ is
unresolved).

| solution | D | Δ, kf 5 | series Δ | error | verdict |
|---|---|---|---|---|---|
| 3 | 50 | 1.82276982703 | 1.8227699 | 7.3e-8 | tied tail |
| 3 | 120 | 1.56833385131 | 1.5683338 | 5.1e-8 | tied tail |
| 3 | 250 | 1.47359115792 | 1.4735912 | 4.2e-8 | tied tail |
| 3 | 519 | 1.42796518531 | 1.4279652 | 1.5e-8 | tied tail |
| 4 | 50 | 1.83120186407 | 1.8312723 | 7.0e-5 | tied tail |
| 4 | 74 | 1.65719853377 | 1.6572561 | 5.8e-5 | tied tail |
| 4 | 120 | 1.51986283889 | 1.5198642 | 1.4e-6 | tied tail |
| 4 | 140 | 1.48836724296 | 1.4883670 | 2.4e-7 | tied tail |
| 4 | 250 | 1.40514773069 | 1.4051486 | 8.7e-7 | tied tail |
| 4 | 519 | 1.35006291317 | 1.3500660 | 3.1e-6 | tied tail |

The two rows of verdict *own tail* (kf 9, D 140 and 250, solution 4) miss the polynomial of `hp/delta_nodes.py`, which the
series solver gives, by +3.7×10⁻⁹ and −1.1×10⁻⁹. They share neither equations' form nor code with it.

## Freeing harmonics (kf 9 and above; `no test` is a repeat of its start)
- Solution 4 D 120, kf 9, 13, 23, own quotients from the kf 5 state: Δ moves by 10⁻⁴⁷ (`no test`).
- Solution 4 D 140, 250 from stored kf 9 states: 2.6×10⁻⁷ and 8.2×10⁻⁷ from kf 5, with the series; kf 13 repeats.
- Solution 3 D 50, kf 9: 200 steps, Δ from 1.82276982660 to 1.82276982703 (`not solved`).
- Solution 4 D 74, kf 9 (`--tcap 3e-3`): 200 steps, Δ 1.6571985 to 1.6572045, 5×10⁻⁵ under the series (`not solved`).

## Why the shift test cannot see it
The five weakest directions at solution 3 D 120 are interior c fields (c0, n0c, n1c, n2c, 85% of each
column), gains (1/σ) 4.4e33, 2.5e32, 2.2e32, 1.6e32, 5.9e31 (`hp/sixth_dirs.py`). A shift of 10⁻⁵ along them changes
F by 2.3×10⁻³⁹ to 1.7×10⁻³⁷, under the 10⁻³⁶ to 10⁻³⁴ noise of s: |F| cannot see an error that size. s(t) is flat for
|t| ≤ 10⁻³ while Δ moves ±2×10⁻⁶.

## Last node and limit
- Δ at 0.8 less Δ at 0.75: solution 3 +1.8×10⁻²¹ (D 120), +9.4×10⁻²⁴ (250), −3.2×10⁻²⁴ (519); 4: +2.1×10⁻²¹ (250).
- D = ∞, `limit_1326s34.py` (`--mutate=x` exits 1): polynomial in 1/(D − 2), highest degree;
  the spread is its change from the degree below (a fit-choice spread, no bound). Solution 3, stored rows D 100–1291:
  1.385299 ± 7.6×10⁻⁶. Solution 4, stored kf 5 rows (tied tail): 1.298618 ± 8.6×10⁻⁶. Series Δ at D 50–519 alone:
  1.298630 ± 1.3×10⁻⁴, too short a range.
