# Solution 5 from D 39.6 down to D 9.5 with the center series (#1326)
**Verdict.** *Numerical evidence.* `hp/data/points_series_s5low.csv` has 29 rows, D 39.6 to 9.5 (M 41 to 65, J 210 to
3570, a = 0.065), each with its M step and J step below 10⁻⁶; Δ is the value at the second J. The table command is in
the docstring of `solver/inner_conv/series_low.py`; it exits 1 while four candidates fail (D 46, 42.5: conv_v
constraint; D 13.4783, 11.2432: steps), which are not in the CSV. Raw: `I1326-s5low-dh610`.
## J rule
A row counts when its second J satisfies J₂ ≥ 10·floor(1.15 J / 10), or dJ ≥ 40 at small J, and the step to J₂ is below
10⁻⁶. `--mutate=grid` takes one grid step (10) off J₂ and 10 more rows fail (exit 1).
- D 10.5 has 14.8% (2300 to 2640, J step −2.8e-10).
- D 12 and D 11.5 meet it by `jcheck` (1340 to 1540: −5.3e-11 and −9.2e-8). The CSV's J_step column holds the walk's own
  step from 1300 to 1340 (−1.9e-10 and −1.6e-7) and has no column for the other.
- A later directory may not replace a row by one of lower J: the table exits; `--mutate=order` exits 1.
## Leave-one-out
Each row meets the cubic through its four nearest other rows to 10⁻³ (10⁻² at an end). At D 13 and below, not at an end,
it meets the quintic through the six nearest to 10⁻⁶ (`--mutate=quintic`: D 12 + 3e-6 fails six rows). The cubic's miss
is mostly its own truncation error on a smooth degree-5 curve: rebuilt on the quintic it misses by −2.5e-6 (D 10.5) and
+4.7e-6 (D 10) of its −2.3e-6 and +4.2e-6 (`loo_explain.py`, raw folder); the quintic's own misses are +1.4e-7 and
−4.7e-7. The septic through eight rows misses D 10 by −2.6e-6, so D 10 agrees to between 4.7e-7 and 2.6e-6. D 9.5 is an
end point: its test is its two steps (M 3.4e-8, J 3.2e-7, over 470) until a lower row exists.
## J step rate
`j_rate.py` (`--selftest`, `--mutate=sign`): at M 57 the J step per unit J falls geometrically, one e-fold in J 46 (D
11, J 1590 to 1935), 63 and 60 (D 10.5, 1935 to 2470), 73 (D 10, 2475 to 2725), about 12 more per 0.5 of D. D 9.5 has
one window (M 65, 3100 to 3570: 6.9e-10 per J, 200 times D 10's 3.4e-12 at J 3015) and no J 2750 solve: its rate is not
measured.
## Other checks
Δ3 < Δ4 < Δ5 < Δ6 < Δ7 in the 26 rows of `nb/neighbors.txt` (D 39.6 to 11). At D 12 (M 33, J 1300) a = 0.064, 0.065,
0.066 give Δ 4.361218887293, ...894862, ...900703; a = 0.07 (M 49, J 940) gave a non-finite Δ, so a stays 0.065.
