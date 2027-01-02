# Solution 8 near D 9 from shorter solutions at the same D (#1326)

Written by Claude under Nathan Moinvaziri's direction.

## Forecast

Fixed on 2027-01-02, before any run. h is half the period Δ, b the slope of the line arcoth F = y0 + b t at the center
during a rest, and w0 = 2 arcoth √(D − 1).

- At D = 9.0493 solution 7 has h = 3.7665 (stored) and solution 8 has h = 4.175 ± 0.006.
- b h / w0 of solution 8 is 0.975 ± 0.01 at its largest and not above 1.

## Planted test: solution 7 built from shorter ones

At D = 9.0493 solution 7 is stored (h = 3.766536), so a start built for it from solutions 4, 5 and 6 can be judged.
The program is `flow_period` as `flow_build.py` makes it. Starts on a line from the stored solution 7 to solution 6
stretched to its h say how close a start must be.

"h held" solves at the stored h with two shapes, X^20 and X^38, added to the closing equation. Their sizes μ₁ and μ₂
are unknowns, and both are zero at a solution. The value at the center is held at the start's own, which only picks the
phase.

| start | residual | h free | h held |
| --- | --- | --- | --- |
| stored solution 7 | 1e-16 | solved, 1 step | |
| 2 % of the way to stretched 6 | 1.1e-3 | not solved, 11 steps | solved, 7 steps |
| 10 % | 5.0e-3 | not solved, 10 steps | solved, 23 steps |
| 30 % | 1.2e-2 | growing, stopped at 9 steps | not solved, 20 steps, residual 1.2e-3 |
| stretched 6 | 3.8e-2 | not solved | not solved, 30 steps, residual 2.8e-4 |
| built from 4, 5 and 6 | 7.6e-2 | not solved | no step taken |

No start built from shorter solutions reaches solution 7. With h free the start has to be much closer than 2 % of the
build's error. With h held about 10 % is enough.
