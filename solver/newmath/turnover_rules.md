# Rules of the turnover tests, written before `turnover.py tests` and `forecast` were run (#1326)

Written 2026-12-29 after `turnover.py table` and a look at the deviation of s from the common curve (s of the
solutions 8 to 11 at the same x). The deviation is smooth in x and falls by about 0.4 per solution, so a sharp
peel-off does not exist. A solution "leaves" where its s is 0.02 or 0.05 below the common curve.

## What leaves means

- Common curve of solution k: the mean s of solutions 6 to 11 other than k at the same x (`turnover.common`).
- Leaving point: the first row, scanning down in D from x = 0.01, where s minus the common curve is at most −thr,
  by linear interpolation between the two rows around it. thr = 0.02 and 0.05, both reported, none preferred.
- Solutions 2, 3, 4 have leaving points. Solution 1 is below the common curve at its first x. Solution 5 and up have
  no leaving point in their solved range, or only one at the edge: they enter as a bound.

## Rules for item 3 (each rule passes or fails at both thr)

| Rule | Candidate | Passes when |
|---|---|---|
| R1 | (a) n alone | n = D − 2 at the leaving point of solutions 2, 3, 4 is the same within 5% |
| R2 | (b) x alone | x at the leaving point of solutions 2, 3, 4 is the same within 5% |
| R3 | (c) k^p n^q | ln n_leave = a + b ln k fitted on solutions 2 and 3 (two numbers, two points: no test of its own) predicts n_leave of solution 4 within 5% |
| R4 | (d) the light cone | cone_min and cone_max of the stored state at the leaving point of solution 4 equal those at solution 5's within 10%; undetermined when 5 has no leaving point |
| R5 | s_k − s_common = −b_k x, with b_k falling by one ratio r per solution (found in the table, so a candidate made after the data) | at x = 0.4, 0.5 and 0.6, r fitted from b_3, b_4, b_5 (common curve from solutions 8 to 11) predicts b_6 within 10% |

Constants fitted: R3 two, R5 one (r) and the b_k themselves, which are measured, not fitted.

## Forecast (item 4): the even-step line

At one D the periods of solutions 2 and up lie on a line in k (notes/PERIOD_ALL.md 8). So Δ_k(D) = Δ_2(D) + (k − 2)(Δ_3(D) − Δ_2(D)), and s_k and the top
(dΔ_k/dD = 0) follow from the spline derivatives of solutions 2 and 3. No number is fitted. The error estimate is the
miss of the same construction when solution 3 is left out: the line through solutions 2 and 4 (and 2 and 5) predicts
solution 3, at the D where all of them are solved (D 5.2 to 12). The forecast error is the largest miss of s found
there, scaled by (k − 2)/(j − 2) when the line passes through j. The forecast is stored in `turnover_forecast.csv` before
anyone solves solutions 4 to 6 below D 5.08, 6.25 and 8.
