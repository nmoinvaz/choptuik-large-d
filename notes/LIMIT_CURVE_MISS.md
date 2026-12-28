# What the period law still misses (#1326)

**Verdict.** At one k/n the miss of `limit_next.py` changes sign with the solution's number and is still rising where
it was solved, so the data do **not decide** whether the law tends to the solves: the constant c0 of a fit in 1/ω flips
sign with the range of solutions and with a fourth term, and the model with c0 = 0 fits as well (*numerical evidence*).
ν alone does not carry the gap. The state's own C² (S < 0 and S ≥ 0) does not close the size gap and widens it, while
its S ≥ 0 part lowers the phase gap by 43%. What is left, the amplitude at order ω⁰, is not derived (*conjecture*: the
angle dependence of c). The forecast is a fit.

Code: `solver/inner_conv/limit_miss.py` (`inputs`, `table`, `order`, `collapse`, `split`, `forecast`, `again`, `slope`,
`check`); data: `data/limit_miss*.csv`; `limit_next.py` is unchanged. The inputs are stored in
`data/limit_miss_inputs.csv`, so only `inputs` (needs `refined.csv`) and `split` (needs the text states) leave the
repository; `table` without `--states` leaves the state columns empty. `limit_miss.py check` exits 0 and
`--mutate=law|gap|split|scale|offset|labels` each exit 1. Open: the ω⁰ amplitude, a new solve of the four suspect rows,
and solutions 60 to 100 at x ≤ 0.1 (ω to 15), which would decide c0.

## 1. The table (item 1)

`limit_miss.py table --states=<states> --csv=data/limit_miss_table.csv` (`_all.csv` keeps every row). The solved ω goes
into `limit_next.balance`; the phase condition fixes θ₀ (the root nearest the law's own) and what is left of the size
condition there is the size gap. At one ω only that one gap exists, so both gaps at the state's own θ₀ are recorded
where a state is stored (21 rows; the state's ω equals the solved one to 2×10⁻⁵). Miss = law over solve − 1, percent.

| solution | rows | x | ω | miss % | size gap | worst error % |
|---|---|---|---|---|---|---|
| 3 | 63 | 0.022 to 0.484 | 1.34 to 4.07 | −2.28 to +7.03 | −0.60 to +3.06 | 2e-05 |
| 15 | 13 | 0.021 to 0.289 | 3.07 to 6.57 | −0.07 to +0.57 | −0.07 to +0.73 | 0.001 |
| 50 | 2 | 0.033 to 0.050 | 9.49 to 10.08 | +0.09 to +0.13 | +0.31 to +0.46 | 0.006 |

The file has 501 rows of 14 solutions (the table shows 3). Of 508 solved in range, 3 are dropped for an error above a
tenth of the miss (misses under 0.005%) and **4 are set aside as suspect**, kept in `_all.csv` and left out of every
fit: solution 15 at D 52.09, 50.34, 47.18 and solution 40 at D 514.7. For solution 15 dΔ/dD is 0.020, 0.056, 0.026 over
D 54 to 52, 52 to 50, 50 to 47 and the miss +1.06, −1.27, −0.44 between neighbors at +0.57 and +0.37; for solution 40 it
is −0.28 between +0.14 and +0.18. They need a new solve. For solution 15 the walk with 57 points in the echo and 1000
series coefficients follows a smooth curve down to D 53.0 and leaves it below (a later solve at D 52.01 is off by 0.3%
as well); 73 points give the same Δ at D 53.97 to 2×10⁻⁵. The opening table again (`again`, error 0.002 to 0.003%): x =
0.10, solution 40 +0.204; 0.1875, solutions 9, 11 +0.017, +0.093; 0.20, solutions 9, 11, 15 +0.091, +0.152, +0.222;
0.285, same +0.681, +0.620, +0.556. At x = 0.285 the miss times ω is 1.71 to 2.08 for solutions 3 to 15 (`slope`) and
the local exponent of the fall in ω goes 1.8, 1.8, 1.8, 1.6, 1.5, 1.4, 1.3, 0.9 for solutions 5 to 11 and 15: slower
than ω⁻², drifting to ω⁻¹ and below.

## 2. The order (item 2)

`limit_miss.py order`. Each solution's miss and ln ω are interpolated in ln x (polynomial of degree 2 to 5 by least
leave-one-out error, rows thinned to 0.3% apart, inside the solution's range only). The error of a value is the
leave-one-out rms of the three nearest rows with the row's own error, floored at 0.005 (series and fit sources differ by
0.01 at D 127.9 and 186.7): an interpolation estimate, not an enclosure. Fits are weighted least squares at 9 values of
x from 0.04 to 0.285, solutions 8 and up for the primary run (6 and 10 are kept in the CSV).

**Planted test, bars written before the run.** The solves are replaced by the law and a planted miss c0 + c1/ω + c2/ω²
(c0 = 0.1, c1 = 0.5 or c2 = 2.5: 0.1 to 0.2% at ω = 5) with the solves' own errors, and the same code runs on
it: 20 noise seeds, 140 fits a case. Bars: the single-term model of least χ² is the planted one at 80% of the x, by 9 in
χ² at half of them; the planted coefficients are inside 3σ at 80%; with c0 planted as 0, or nothing planted, c0 is
inside 3σ of 0 at 80%. All 7 cases pass (c0, c1, c2, c0 + c1, nothing, and c1, c2 again as the c0 = 0 controls), each at
1.00. `--mutate=scale` (ω times 1.5) and `offset` (+0.05) exit 1. A control with no bar: c0 = 0 with c1, c2, c3 = 2.4,
4.2, −82 (the data's own fit at x = 0.1, solutions 6 up) gives a three-term c0 of −0.42, median σ 0.37.

**The data** (`data/limit_miss_order.csv`, solutions 8 and up; χ²/dof of the three-term fit, then of c1 + c2 + c3):

| x | 0.04 | 0.06 | 0.10 | 0.15 | 0.20 |
|---|---|---|---|---|---|
| ω range | 4.9 to 8.9 | 4.6 to 8.4 | 4.0 to 7.4 | 3.4 to 4.8 | 3.0 to 4.2 |
| c0 of c0 + c1/ω + c2/ω² | −0.44 ± 0.06 | −0.47 ± 0.06 | −0.37 ± 0.05 | −0.40 ± 0.19 | −0.08 ± 0.19 |
| c0 of the four-term fit | +0.59 ± 0.36 | +0.67 ± 0.35 | +0.60 ± 0.34 | +1.5 ± 2.1 | +0.7 ± 2.0 |
| χ²/dof, 3 terms; c1 + c2 + c3 | 8.3/5; 2.7/5 | 10.8/5; 3.7/5 | 9.0/5; 3.6/5 | 0.8/3; 0.5/3 | 0.15/3; 0.12/3 |

At x = 0.285 (solutions 6 up) the three-term c0 is +1.18 ± 0.19. In ω from 2.2 to 9 no model of three or four terms
separates c0 = 0 from c0 of order 0.5; for c0 = 0 the c1 of c1 + c2 + c3 is 3.3 at x = 0.1 (2.4 from solution 6, 3.7
from 10). **Verdict: the data do not decide the order.** They show the miss positive and rising at x ≤ 0.1 up to
ω = 8.6, and at x = 0.285 falling like c1/ω with c1 about 1.7.

## 3. Which quantity carries it (item 3)

`limit_miss.py collapse`. R: each solution is left out in turn, the others' rows (ten bins in ln q) predict its gaps,
and R is the rms error over solutions. Null: labels shuffled, each solution keeps its gaps and takes another's q
(400 shuffles). **Bar, written before:** a candidate collapses the gaps if R ≤ 0.5 sd(gap), R ≤ 0.5 of the shuffled
median, and at most 1% of shuffles are at or below R. Planted first: gaps made from 0.3 + 2q of one of ν, x, 1/n have
R/sd ≤ 0.035 under that candidate and at least 0.38 under the other two; `--mutate=labels` exits 1. ν = 4π²/F(x)² on the
limit curve, so ν and x are one variable to leading order, and θ₀ is a function of x: these tests cannot split them.

| R/sd | ν | ν/θ₀ | x | 1/n | ω |
|---|---|---|---|---|---|
| size gap, 178 rows of 10 solutions | 0.89 | 0.38 | 0.38 | 0.51 | 0.37 |
| the miss, same rows | 0.86 | 0.36 | 0.35 | 0.42 | 0.31 |
| phase gap, 21 states, linear fit | 1.00 | 0.88 | 0.84 | 0.99 | 0.99 |
| size gap, 20 states | 0.75 | 1.00 | 1.00 | 0.68 | 0.57 |

By the bar the miss collapses on ν/θ₀, x, 1/n and ω, the size gap on ω only, and ν alone neither (shuffled p = 0.25,
0.14). No candidate leaves under 31% of the spread, and the state gaps collapse on none (θ₀ alone gets 0.55 for the
phase gap). **LIMIT_CURVE_LEFT.md's phase gap of 0.043 to 0.045 ν/θ₀ is in radians** and is the value at x ≤ 0.05 only:
0.043, 0.043 and 0.045 at solutions 10, 15 and 20 (D 300, 302, 402). It is 0.049 to 0.055 at solutions 30 to 50 there,
0.033 to 0.043 at x of about 0.1, and falls to 0.005 at solution 15, D 54. So it is no law either.

## 4. The term (item 4)

`limit_miss.py split --states=<states> --csv=data/limit_miss_split.csv`. A state's own C²(S) goes into the two integrals
of `limit_next.balance` through r = (C² − closed)/(closed − 1) (`limit_center.Bal`): S = 0 to 3, and from −0.5 S₀ (0.7
S₀ or as far as the series in v = u/(u + a) converges is also in the CSV: 0.7 for solutions 4 to 10, 0.6 for 15 to 50).
What a_k already holds at D = ∞ is taken from the five D = ∞ states (8 to 47, interpolated in k) and taken off: gap +
change − that. With r = 0 the integrals equal `balance` to 3×10⁻⁹. At the 11 states of solution 9 up with θ₀ above 0.005
(rms; phase in turns):

| | size gap | phase gap | mean change of size |
|---|---|---|---|
| limit_next | 0.242 | 0.0520 | |
| with S ≥ 0 | 0.430 | 0.0296 | +0.201 |
| with S < 0 | 0.288 | 0.0507 | +0.091 |
| with both | 0.495 | 0.0309 | |

So **the center does not remove the size gap**. At solutions 15 to 50 its parts are +0.19 to +0.32 (S ≥ 0) and +0.04 to
+0.13 (S < 0) and the gaps +0.13 to +0.52 from solution 30, so they add. The reference leaves 0.1 open (S ≥ 0 at
solution 47: +0.443 from the D = ∞ state, 0.333 from the hierarchy).
The angle dependence of c is not small where it counts: ω² var(c)/⟨c⟩² is 0.04 to 0.24 at S = 0.05, 0.5 to 3.1 at 0.3
and 1.4 to 9.5 at 1. Replacing C² by ⟨c²⟩ moves the size by −11 to −49, so the right average differs from ⟨c⟩² by 0.2%
to 5% of the variance (the gap over that shift): the size of the missing term, not the term.

**Not derived.** The exponent and its first harmonic are LIMIT_CURVE_LEFT.md section 1's, for a C without θ; the mean of
c₂ is in the C² above and c₁ (odd) has no mean. What does not close is the order ω⁰ of the amplitude
(LIMIT_CURVE_CENTER.md section 5): the θ-dependent part p̃ of the disturbance's S-derivative (its first harmonic mixed
into 1 ± m by c₁ along the center) and the integral of ⟨p̃(c − ⟨c⟩)⟩ from −S₀ through the cone, which c₁ smears.
Missing: that coupled harmonic system on a state's c₁ and its matching to the cone's coefficient.

## 5. The forecast (item 5)

`forecast`, written before these periods were solved; they are not known: solution 15 at D 39.5 (x 0.4), 50 at D 502
(x 0.1), 20 at D 60 (x 0.345). No term with nothing fitted came out, so everything here is a **fit**: the law's Δ over
1 + the fixed-x fit's miss at the forecast's ω. The spread of the three models is their disagreement, not an error bar.

| solution | D | law Δ | c1 + c2 | c1 + c2 + c3 | c0 + c1 + c2 |
|---|---|---|---|---|---|
| 15 | 39.5 | 2.57226 | 2.54902 | 2.54404 | 2.54283 |
| 50 | 502 | 0.77751 | 0.77563 | 0.77586 | 0.77592 |
| 20 | 60 | 2.05910 | 2.04847 | 2.04414 | 2.04236 |
