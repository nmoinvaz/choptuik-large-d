# A rule for the wave left at the inner horizon

Issue #1332 (task echoleft). Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words are
AGENTS.md's. Code: [`horizon_rule.py`](../solver/cauchy/horizon_rule.py) and
[`plot_horizon_rule.py`](../solver/cauchy/plot_horizon_rule.py); tables `solver/cauchy/data/horizon_rule*.csv`. The wave
and its split into A and B are those of [HORIZON_WAVE.md](HORIZON_WAVE.md); the data are those of
[CAUCHY_HORIZON.md](CAUCHY_HORIZON.md). n = D − 2, ω = 2π/Δ, p1 the first harmonic of p on the horizon, m1 and m3 the
first and third harmonics of m on the past cone, x_p = 2⟨p₀²⟩. Angles are in the frame where m1 is real. χ = arg(m3
conj(m1)³) and f = arg(B/A) − χ do not depend on that frame.

## 1. Verdict

- **No rule met its bars as written before the fit.** Rule R (§5) fails all four. Rule R2 was fitted after the test
  cases had been seen under R, so it is *exploratory*, not a test. It meets three of the four bars (the A and B share,
  the share of p1 within a factor 2, and the D of the dips) and fails the median error of p1 (0.43 against 0.30).
- **|A| does not follow the free wave without a fitted number** (§3). It has the free wave's exponent, e^{−πω}, with a
  prefactor of about 0.70, but it has none of the free wave's zeros at even n. Above ω ≈ 2.9 it stops falling and sits
  near 10⁻⁴ |m1|. The prefactor and the floor are fitted, not derived.
- **B is the cone's third harmonic's response** (§4, *numerical evidence*): 86 to 103% of |B| in the three cases that
  were split by harmonic. In the one case cut by g's harmonics it needs g up to its fourth harmonic.
- **The dips of solutions 2 to 5 come from |A| ≈ |B| with arg(B/A) near χ + 180°.** The rule puts them where they are
  to within the D grid (§6). Its dips are too shallow.
- Not derived: the saturation level of A, the level of B (its q₃ ≈ 2.26 is a fit), and the phases. m3/m1 and χ are a
  fourth input from the cone that (ω, D, x_p) do not give.

## 2. A and B for every case that has them (step 1)

A is the replay of the horizon wave with only the first harmonic of m, with g of the full run. B is the replay with the
others. A + B equals the run to 10⁻¹⁰ in the rows of solutions 1, 3 and 4 (3×10⁻⁵ at solution 5, D 33.5, and 5×10⁻⁶ to
9×10⁻⁴ at solution 6). A replay needs Mb = M; `horizon_rule.py replay` passes it, and it drops a row where |A + B − run|
> 10⁻³ |run|, a limit written before the rows. That drops solution 6 at D 31, 34 and 38 (misfit 1.38×10⁻³, 1.40×10⁻³,
1.29×10⁻³; the same at 532 and 640 bits, so more bits do not cure it). `data/horizon_rule_ab.csv` has 25 rows, with the
cone's features (`horizon_rule_cone.csv`: 237 rows). Table of the rows (the solution number is the third index, k, of
the case):

| sol | D | ω | ln\|A\| | ln\|B\| | arg A | arg B | f |
|---|---|---|---|---|---|---|---|
| 1 | 4 | 1.824 | -6.72 | -11.59 | 48° | 114° | -97° |
| 1 | 5 | 1.950 | -6.88 | -11.49 | 38° | 1° | 175° |
| 1 | 10 | 2.492 | -8.81 | -10.88 | 25° | 40° | -133° |
| 1 | 20.04 | 2.976 | -10.11 | -10.72 | 17° | 141° | -37° |
| 1 | 25.08 | 3.105 | -11.37 | -10.69 | 6° | 76° | -96° |
| 1 | 36.07 | 3.283 | -10.89 | -10.69 | 93° | -13° | 84° |
| 1 | 60.31 | 3.473 | -10.51 | -10.75 | 27° | -100° | 57° |
| 1 | 100 | 3.601 | -10.48 | -10.86 | -29° | -153° | 56° |
| 3 | 10 | 1.606 | -5.89 | -8.56 | 65° | 173° | -57° |
| 3 | 20.14 | 2.512 | -8.44 | -9.73 | 60° | -102° | 32° |
| 3 | 22.14 | 2.625 | -8.85 | -9.82 | 44° | -138° | 11° |
| 3 | 24.48 | 2.741 | -9.43 | -9.91 | 18° | -176° | -2° |
| 3 | 27.86 | 2.885 | -10.28 | -10.02 | -55° | 137° | 23° |
| 3 | 39.11 | 3.230 | -9.53 | -10.27 | 159° | 23° | 53° |
| 4 | 23.28 | 2.529 | -8.52 | -9.71 | 59° | -116° | 16° |
| 4 | 24.36 | 2.588 | -8.77 | -9.76 | 49° | -134° | 9° |
| 4 | 28 | 2.767 | -9.71 | -9.92 | -9° | 171° | 10° |
| 4 | 30.54 | 2.875 | -9.93 | -10.02 | -75° | 138° | 42° |
| 4 | 34.12 | 3.009 | -9.60 | -10.13 | -132° | 96° | 58° |
| 4 | 38.95 | 3.163 | -9.37 | -10.24 | -174° | 49° | 52° |
| 5 | 30.5 | 2.770 | -9.70 | -9.97 | -24° | 170° | 23° |
| 5 | 33.5 | 2.897 | -9.64 | -10.08 | -90° | 132° | 52° |
| 6 | 22 | 2.182 | -7.45 | -9.44 | 108° | -23° | 58° |
| 6 | 24 | 2.313 | -7.82 | -9.55 | 96° | -59° | 34° |
| 6 | 28 | 2.544 | -8.80 | -9.80 | 80° | -131° | -23° |

What the table shows:

- ln|B| varies slowly: −8.6 to −11.6, and −9.4 to −10.9 at D ≥ 20. ln|A| falls at about −π per unit of ω up to ω ≈ 2.9
  and then turns up.
- arg A and arg B both rotate with D by about −10 to −26° per unit of D. Their difference, f, stays between −2° and 58°
  for solutions 3, 4 and 5 at D ≥ 20, and scatters (−96° to 84°) for solution 1. Solution 6 has 58°, 34° and −23° at
  D 22, 24 and 28: it does not follow the ramp below ω = 2.95.
- At the dips (solution 3 at D 27.86, solution 4 at D 28, solution 5 at D 30.5) |A| ≈ |B| and f is 10° to 23°, so
  arg(B/A) = χ + f is near 180° and A and B cancel. At D ≥ 34, f ≈ 52° to 58° and they do not.

Rows exist for solutions 1, 3, 4, 5 and 6 only (see §8).

## 3. The size of A against the free wave (step 2)

Free wave (g = 0), in closed form, the one of HORIZON_WAVE §2 (*proved* by hand there):

```math
\frac{|P|}{|m_1|}=\frac{|\sin(\pi n/2)|}{\sqrt{\sin^2(\pi n/2)+\sinh^2(\pi\omega)}}
\;\to\;2\,|\sin(\pi n/2)|\,e^{-\pi\omega}\quad(\omega\gg1).
```

- **Large ω at fixed D:** 2|sin(πn/2)| e^{−πω}, which is exp(−πω) times a factor that is zero at every even n.
- **Large D at fixed c = ω/√n:** 2|sin(πn/2)| e^{−πc√n}. The envelope is a stretched exponential in √n; sin(πn/2) has no
  limit as n grows. *Proved* by hand (the expansion of the formula).

`horizon_rule.py free` divides |A|/|m1| by the closed form. Summary (`data/horizon_rule_free_summary.csv`) for the 17
cases at ω < 2.9; the ± is the standard deviation of the cases' values, a spread over cases and not an error of the
mean:

| Cases | n | mean of A e^{πω}/\|m1\| | spread over cases |
|---|---|---|---|
| all, ω < 2.9 | 17 | 0.698 | 0.121 |
| \|sin(πn/2)\| < 0.3 | 10 | 0.673 | 0.124 |
| \|sin(πn/2)\| > 0.7 | 5 | 0.732 | 0.125 |

- The exponent is the free wave's. A e^{πω}/|m1| is flat in ω below 2.9, between 0.49 and 0.89.
- A has no factor |sin(πn/2)|. At even n the free wave is 10⁻¹⁸ of |m1|, and |A|/|m1| is 2.6×10⁻⁴ to 3.6×10⁻³ there. The
  two means above agree within their spreads.
- The prefactor, about 0.70, is not derived. 2/π = 0.637 is inside the spread, which is no evidence for it.
- Above ω ≈ 2.9 to 3.0, |A|/|m1| stays near 10⁻⁴ and A has an interference dip of its own (solution 1, D 25.08).

Answer: the free wave's size is e^{−πω} times a constant, but the constant, and the absence of the zeros, are not given
by the free wave. *Numerical evidence.*

## 4. What B is made of (step 3)

`horizon_rule.py parts` takes the stored one-harmonic replays (k3, k5, k7, k9 and the rest, kr) and the cuts of g to its
first h harmonics (`data/horizon_rule_parts.csv`). The harmonic parts add up to B to 10⁻¹⁰.

| Case | k3 share of \|B\| | k5 | k7 | k9 | \|B\| without k3 / \|B\| |
|---|---|---|---|---|---|
| sol 1, D 10 | 1.029 | 0.045 | 0.0007 | 6×10⁻⁶ | 0.045 |
| sol 1, D 36.07 | 0.865 | 0.136 | 0.014 | 0.001 | 0.136 |
| sol 4, D 28 | 0.892 | 0.145 | 0.034 | 0.010 | 0.181 |

The shares are of |k_j|/|B| and need not add to 1, since the parts have phases. The third harmonic of m on the cone
gives most of B. Cutting g to its first harmonic changes the run by 37% at solution 1, D 10 (h1 share 0.63); the first
two by 1.1%, the first three by 7×10⁻⁵ and the first four by 1×10⁻⁷. At solution 1 D 36 and solution 4 D 28 only the
first-harmonic cut was run, and it is off by a factor 330 and 2600. So the metric's reaction (g up to its fourth
harmonic) is needed for B; B is no function of m3 alone. Leaving out one reaction term at a time was done only for these
cuts. A modes run (`horizon_wave.py --groups=modes`) was not made. *Numerical evidence.*

## 5. The rules and their bars (step 4)

The bars were written in `forecast.md` (18:29 UTC on 29 December) before any fit:

| Bar | Limit |
|---|---|
| ab_share: share of ln\|A\| and ln\|B\| of the test cases within a factor 1.5 of the solved ones | ≥ 0.75 |
| p1_median: median \|ln(predicted p1 / p1)\| over the test rows | ≤ 0.30 |
| p1_share: share of test rows within a factor 2 | ≥ 0.80 |
| dips: largest miss of the D of the smallest p1, observed against predicted, solutions 2 to 5 | ≤ 3 |

Test cases are all A/B rows or rows of `cauchy_horizon.csv` with D ≥ 20 that are not of solutions 1, 3, 5 (the A and B
share counts the rows of solutions 4 and 6: 9 cases). The p1 rows
use cone features interpolated within each solution's own cone sets; the dips use features extrapolated linearly beyond
the last set (solution 2 has none above D 16).

**Rule R.** |A| = |m1| (e^{−π(ω+d)} + k); |B| = |m3| e^{−πq₃}; arg(B/A) = χ + f₀; |p1| = |A + B|. Fit on solutions 1, 3,
5 at D ≥ 20 (12 cases): d = 0.306, k = 5.63×10⁻⁵, q₃ = 2.260, f₀ = 21.3°, rms of ln|A| 0.50. Spread over cases: q₃
0.098, f₀ 46.7°. (d and k are found by a coordinate search that minimizes the squared ln residuals, with planted-truth
recovery to 5% in `check`; q₃ and f₀ are means by `la.lstsq`.)

**Rule R2** (*exploratory*; made after seeing R's failures on the test cases). |A| = |m1| sqrt(e^{−2π(ω+d)} + k²). f is
a ramp from f_lo to f_hi over ω_c ± 0.10, with ω_c = 2.95 chosen by eye from the table. Fit on the same 12 cases: d =
0.168, k = 6.52×10⁻⁵, q₃ = 2.260, f_lo = 23.3°, f_hi = 54.5° (medians over 6 and 6 cases; spreads over cases 16.6° and
63.9°), rms of ln|A| 0.46. The fits and bars moved with each row added (the fit has been run at 8 to 12 cases), so
they are the numbers of the tables at the end of the work.

| Bar | Limit | R | R2 |
|---|---|---|---|
| ab_share (18 values of 9 cases) | ≥ 0.75 | 0.667 fail | 0.833 pass |
| p1_median (90 rows) | ≤ 0.30 | 0.813 fail | 0.430 fail |
| p1_share (90 rows) | ≥ 0.80 | 0.267 fail | 0.967 pass |
| dips | ≤ 3 | 10 fail | 2 pass |

R2's ab_share passes by 3 values of 18. Its p1 median of 0.43 is a typical error of a factor 1.5. The ± of the fits are
spreads over the fit cases, not errors of the constants; the constants have no error bar here. `horizon_rule.py check`
recovers planted constants, reproduces the stored fits and bars, and each of the mutations `swap`, `phase`, `plant`,
`dropB`, `stale` and `extrap` makes it exit 1 (`check_mutations.log` in the raw folder). `check` exits 0 when the tables
reproduce, whether the bars pass or not; `test` exits 1 when a bar fails.

## 6. The D where the wave nearly vanishes (step 4)

`data/horizon_rule_dips2.csv`: the D of the smallest p1 on the cauchy grid in D 20 to 40, solved and by R2, with the
depth (smallest p1 over the smaller neighbor).

| Solution | D solved | D by R2 | Depth solved | Depth by R2 |
|---|---|---|---|---|
| 1 | none | none | 0.99 | none |
| 2 | 26 | 26 | 0.55 | none (min at an end of D 15 to 80) |
| 3 | 27.86 | 27.86 | 0.38 | 0.64 |
| 4 | 28 | 30 | 0.56 | 0.82 |
| 5 | 30.5 | 30.5 | 0.42 | 0.75 |
| 6 | 31 | 34 | 0.77 | 0.75 |
| 7 | 34 | 34 | 0.52 | 0.50 |
| 8 | 34 | 34 | 0.59 | 0.73 |
| 10 | 38 | 38 | 0.59 | 0.60 |
| 9 | none (D 40 at an end) | 40 | 0.96 | 0.70 |
| 11 | 38 | 38 | 0.61 | 0.62 |

- The D grid has a spacing of 2 to 3, so a dip is located to about that.
- Solution 2's prediction rests on features extrapolated from D 12 and 16. The same extrapolation applied to solutions
  3, 4 and 5 from D ≤ 21 is wrong by at most 0.21 in ln|m3|, 0.049 in ln|m1| and 1.7° in χ (`check`).
- R2's dips are shallower than the solved ones. By the depth criterion (≤ 0.8 of both neighbors) it finds the dip for
  solutions 3, 5, 6, 7, 8, 10 and 11 (solution 6 at D 34, 3 from the solved D 31), and misses 2 and 4 (depth 0.82 for
  4). It adds a dip for solution 9 that was not solved (depth 0.96 solved, 0.70 predicted). Solution 1 has none, as
  solved.
- R puts the dips of solutions 2, 3 and 4 at D 36, 32.5 and 30.5: it fails the bar.

## 7. What is derived, fitted, and where it fails (step 5)

| Piece | Status |
|---|---|
| Free wave, closed form and its large-ω and large-D limits | *proved* (by hand, HORIZON_WAVE §2; limits here) |
| exp(−πω) as A's exponent below ω ≈ 2.9 | *numerical evidence*, matches the free wave's; not derived for g ≠ 0 |
| Prefactor of A (0.70, or d = 0.17 in R2) | fitted |
| Level of A above ω ≈ 2.9 (k ≈ 6.5×10⁻⁵) | fitted |
| B ≈ \|m3\| e^{−π·2.26} | fitted (q₃ is a mean over 12 cases; its spread is 0.098) |
| Third harmonic and g up to h4 make B | *numerical evidence* (three cases) |
| Phase ramp f_lo → f_hi at ω_c = 2.95 | fitted; ω_c and the width chosen by eye |
| Dips of solutions 2 to 5 | *numerical evidence* that \|A\| ≈ \|B\|, arg(B/A) ≈ χ + 180° gives them |

Where it fails:

- **Solution 1 toward D 3** (below D 20) is outside the rule. Its f is −97°, 175° and −133° at D 4, 5 and 10; its ln|A|
  at D 4 and 5 is −6.7 and −6.9, which e^{−πω} fits only through the prefactor.
- **Sol 1 at D ≥ 20:** f scatters (−96° to 84°), and the rule's constant ramp is wrong there by up to about 100°.
- **Phases rotate** with D by −10 to −26° per unit and the rule does not give that rotation; it uses only the
  difference.
- **Large D.** The leading order p = −m, g = 2m² (HORIZON_WAVE §5) does not give A or B. The turning-point argument for
  the exponent is not carried through (*conjecture*).
- **Cone inputs.** |m3/m1| is mostly a property of the solution (0.05 for solution 1, 0.10 to 0.14 for the others). The
  rule needs |m1|, |m3| and χ from the cone solve: it is not a function of (ω, D, x_p).
- **Few solved cases.** The A and B table has 25 rows of five solutions. Solution 2 was not replayed (no cone data at D
  ≥ 17). The replays of solutions 7 (D 31, 34), 8 (D 34), 9 (D 34), 10 (D 38) and 11 (D 34) at M 48 stopped with "the
  equation left out misses by 1e-3" (at 640 bits too, for D 34 of 7, 8, 9 and 11); the cause is not found. Those
  solutions are test cases for p1 only. A replay takes 5 to 90 min at M 32 to 48 on a loaded machine.
- **Solution 6** has three valid rows, D 22, 24 and 28 (misfit 4.5×10⁻⁶, 2.2×10⁻⁵, 8.8×10⁻⁴). Its rows at D 31, 34
  and 38 do not close within 10⁻³ and are not used.

## 8. Not done

- Replays of solutions 7 to 11 (solver stops, above), of solution 2, and of solution 6 at D ≥ 31 (A + B misfit above
  the limit). The cause of the misfit and of the stops is not found; the next steps would be `--tol`, `--bits`, `--J`
  and `--Jc` of `horizon_wave.py`.
- The fit is a coordinate search for d and k, not a `la.lstsq` fit (AGENTS.md); q₃ and the f medians go through `la`.
- A `--groups=modes` run and the leave-one-out of reaction terms on more than three cases.
- A rule that gives A's phase.
- A derivation of A's prefactor and floor from the equations.

## 9. How to run

```
python3 solver/cauchy/horizon_rule.py table     # horizon_rule_ab.csv
python3 solver/cauchy/horizon_rule.py fit2      # horizon_rule_fit2.csv
python3 solver/cauchy/horizon_rule.py test2     # bars of R2, exit 1 if any fails
python3 solver/cauchy/horizon_rule.py check     # exit 0 when the tables reproduce
python3 solver/cauchy/plot_horizon_rule.py --check
```

`horizon_rule.py replay SOL:D:M ... --csv=FILE` makes new A and B rows (needs `horizon_wave.py`'s cone data; 5 to 13
min each at M 32 to 48). Raw output: `I1332-echoleft-dh170/` of the second raw-data repository.
