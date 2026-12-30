# The growing rates of solutions 2 to 5 at finite D (#1326)

Status words as in [AGENTS.md](../AGENTS.md). L is a growing rate, m the number of its dot (m = 0 the real rate, the
front; m ≥ 1 the pairs, folded by the mirror Im L = ω), n = D − 2, e = 1/n. Rates:
`solver/inner_conv/data/mode_finite.csv` (D 46 to 2935) and new spectra (`mode_finite.py spectrum` on the
stored states, raw folder `I1326-chaind-dh370` of choptuik-large-d-raw2). Code: `solver/newmath/chain_finite.py`; its
docstring lists every command and the CSV each writes. Every ± below is a change between two blocks of one state (block
A against B or C), a size of the truncation error, not a bound.

**Verdict.** No one rule covers all D (*numerical evidence*). (1) Every rate of solutions 2 to 5 is smooth in e and ends
at its D = ∞ value, with the leading power 1 (25 of 28 series). (2) None of the six candidate units written down before
the comparison holds; four more chosen afterwards fit one split and fail the other, and every one of them misses more as
D falls. (3) The chain changes shape at low D: the first pair shrinks in Im and meets on the real line, where it becomes
two real rates, at D 19.2 for solution 2, 25.7 for solution 3 and 32.3 for solution 4 (fits of the signed half-square,
three points, no rule); the count stays 2k − 1. Solutions 6 and 7 were not run. (4) No single formula in k, m and D is
offered.

## 1. Table and picture (`chain_finite.py table`, `check`, `powers`, `plot`)

`chain_finite_rates.csv` has 106 rates of 32 cases (solutions 2 to 5, D 46 to 2935, D = ∞ included). The largest block
change is 1.5×10⁻⁴, so none passes the 10⁻³ cut and none is dropped (`keep` is 1 on every row).

r(e) − r(0) of each of the 28 series (Re of every dot, Im of the dots m ≥ 1, ω) was fitted with e, e², e³, e⁴ through
the D = ∞ value (`la.lstsq`). Planted series are recovered first. The worst residual of the 4-term fit is 5.5×10⁻⁵ (bar
10⁻⁴; `check --mutate=swap` exits 1). The local power between the two largest n is 0.93 to 1.12 in 25 series. The three
others: the front of solution 2 (1.25), dot 3 of solution 4 (0.84) and dot 4 of solution 5 (2.30, whose coefficient 0.30
is the smallest of all). Their 3-term and 4-term coefficients differ by 0.02 to 0.2 in n × the offset
(`chain_finite_powers.csv`). The offsets n (L − L∞) are of order 1 to 130 and grow with k (front: −0.5, −3.7, −6.7, −9.7
for solutions 2 to 5).

`chain_finite.svg`: (top) solution 5 at several D, (middle) solutions 2 to 5 at about one D, (bottom) n |L − L∞| against
D.

## 2. Natural unit (`compare`, `compare2`, `plant`)

The rule was committed before any comparison (comment above `STEP` in the script): one linear fit per dot and component,
equal weights, candidates M0 to M5 from ω, x = J/(J + n/2), N = J + n/2, 1/n and k/n; split A fits solutions 2 to 4 and
scores solution 5, split B fits D above 300 and scores D = 300 and below; a candidate holds when its worst miss is at
most 5% of a step (1.18) in both. Planted truth for every candidate names the planted one (`plant`; `--mutate=labels`
exits 1).

| Model | Parameters | Worst miss, split A | Worst miss, split B |
|---|---|---|---|
| M0 null | 0 | 66.1% | 95.7% |
| M1 ω | 3 | 31.4% | 109.7% |
| M2 ω, x | 3 | 34.4% | 12.7% |
| M3 N | 2 | 22.3% | 20.3% |
| M4 1/n | 1 | 16.4% | 40.0% |
| M5 k/n | 1 | 6.6% | 28.5% |

None holds. Round 2 was written after that table, so its forms are post hoc (*numerical evidence*, not a test): M6 (1/n,
k/n), M7 (+ 1/n²), M9 (1/N, k/N) and M10 (1/n, k/n, e² ln n). M10 is the best, 1.8% in A and 8.3% in B; M9 3.1% and
11.4%; M7 1.9% and 20.6%; M6 4.1% and 29.7%. Round 2 does not hold in B either.

## 3. New runs (`mode_finite.py spectrum`, `chain_finite.py show`, `scorenew`, `pairs`)

Forecasts were written before the runs (`forecast.md` in the raw folder). Continuing solutions 3 and 4 in D on
60-harmonic states gave states whose Δ is off the table by up to 7×10⁻² at D 28, so every spectrum from them is dropped.
Since then `spectrum` refuses a state whose Δ differs from the table by more than 10⁻⁶ (`--mutate=period` exits 2). The
spectra here are on the stored states (80 digits, 170 to 200 harmonics), blocks A (J 100, M 33) and B (J 120, M 29);
block C for solution 3 at D 24.4812 is J 140, M 25. Solution 4 at D 34.116 and 30.5369 has two more, (J 110, M 33) and
(J 100, M 37).

| Solution | D | Front | First pair | Second pair | Third pair | A against B | Known modes off, A / B |
|---|---|---|---|---|---|---|---|
| 3 | 39.11 | 1.734782 | 2.148006 ± 0.408726 i | 2.765449 ± 1.313282 i | | 5.9×10⁻⁷ | 2.0×10⁻⁸ / 2.7×10⁻⁶ |
| 3 | 32.5204 | 1.628950 | 2.161795 ± 0.287241 i | 2.762378 ± 1.164633 i | | 5.1×10⁻⁷ | 5.6×10⁻⁷ / 3.3×10⁻⁶ |
| 3 | 27.8642 | 1.529342 | 2.170484 ± 0.160407 i | 2.759341 ± 1.025530 i | | 2.4×10⁻⁶ | 6.8×10⁻⁷ / 5.7×10⁻⁵ |
| 3 | 24.4812 | 1.445560 | 2.290089 and 2.050591 (real) | 2.757021 ± 0.897255 i | | rates to 2.9×10⁻⁵ | 9.7×10⁻⁶ / 2.0×10⁻³ (C 1.4×10⁻⁴) |
| 4 | 45.6005 | 1.667619 | 2.063444 ± 0.346712 i | 2.644375 ± 1.223910 i | 3.245309 ± 2.044239 i | 1.1×10⁻⁴ | 2.8×10⁻⁵ / 4.6×10⁻⁴ |
| 4 | 38.9488 | 1.564296 | 2.067962 ± 0.240126 i | 2.627870 ± 1.098735 i | 3.229650 ± 1.884704 i | 3.4×10⁻⁴ (front), 4×10⁻⁶ (pairs) | 7.6×10⁻⁵ / 1.3×10⁻² |
| 2 | 35.4278 | 1.877089 | 2.267399 ± 0.555644 i | | | 1.0×10⁻¹⁰ | 6.9×10⁻¹¹ / 3.5×10⁻¹⁰ |
| 2 | 28.5071 | 1.800171 | 2.298801 ± 0.423157 i | | | 3.9×10⁻¹⁰ | 1.3×10⁻¹⁰ / 6.7×10⁻¹⁰ |
| 2 | 23.8003 | 1.712005 | 2.334007 ± 0.295888 i | | | 6.0×10⁻¹⁰ | 1.9×10⁻¹⁰ / 7.1×10⁻⁹ |
| 2 | 20.4744 | 1.630305 | 2.364671 ± 0.154281 i | | | 1.8×10⁻⁹ | 4.3×10⁻¹⁰ / 2.2×10⁻⁸ |
| 2 | 18.058 | 1.562252 | 2.537783 and 2.237763 (real) | | | 8.2×10⁻⁸ | 3.9×10⁻¹⁰ / 8.3×10⁻⁶ |
| 4 | 34.116 | 1.471404 | 2.067440 ± 0.124823 i | 2.611936 ± 0.984324 i | 3.213515 ± 1.739937 i | 1.2×10⁻⁴ (pair), 8.5×10⁻⁴ (front) | 5.3×10⁻⁵ (J 110, M 33) / 2.2×10⁻³ (A) |
| 4 | 30.5369 | 1.394818 | 2.180011 and 1.940576 (real) | 2.597247 ± 0.881538 i | 3.197705 ± 1.611018 i | 1.3×10⁻³ (first pair), 5.3×10⁻³ (front) | 1.0×10⁻³ (J 110, M 33) / 1.0×10⁻² (A) |

The solution 2 rows and solution 4 at D 34.116 (two of its blocks) and 30.5369 were made on other machines with the same
program. In the last two rows the values are the (J 110, M 33) block's and "A against B" is its distance from block A.
Imaginary parts are in the units of L (not of ω). The winding of block A equals the list on every row (solution 3: 7 = 5
growing + the two known modes; solution 4: 9 = 7 + 2). At D = ∞ solution 3 has front 2, first pair 2.167013 ± 1.149527
i, second pair 2.757804 ± 2.280365 i. Block B of solution 4 at D 38.9488 has its known mode off by 1.3×10⁻², so only its
pairs are used as a check on A. Block C of solution 3 at D 24.4812 gives 2.290090 and 2.050589 for the two real rates
(A: 2.290089 and 2.050591) and 1.445570 for the front, so the two real rates are given by three blocks; the known modes
of A and C are off by 10⁻⁵ and 1.4×10⁻⁴.

**Solution 4 needs the right block at low D.** At D 34.116 the block (J 110, M 33) has its known modes off by 5.3×10⁻⁵,
and its pair agrees with those of (J 100, M 33) and (J 100, M 37) to 1.5×10⁻⁴. At D 30.5369 the same three blocks all
give two real rates, 0.238 to 0.242 apart, with the known modes off by 1.0×10⁻³, 1.0×10⁻² and 8.0×10⁻²: the split is
clear, its size is good to about 2%. The blocks (J 120, M 29) and (J 80, M 41) fail at these D (known modes off by 0.5
to 1) and are not used.

### The first pair across the meeting (`pairs`, `chain_finite_pairs.csv`)

Write the first pair as a ± i b, or as the two real rates above the front. The mean (L1 + L2)/2 and
sq = −((L1 − L2)/2)² are one real function across the meeting: sq = b² for a pair and minus the squared half gap for two
real rates. Planted pairs and real rows are recovered first (`pairs --mutate=sign` exits 1).

| Solution | D | k/(D − 2) | Mean Re | sq |
|---|---|---|---|---|
| 3 | 39.11 | 0.0808 | 2.148006 | +0.167057 |
| 3 | 32.5204 | 0.0983 | 2.161795 | +0.082508 |
| 3 | 27.8642 | 0.1160 | 2.170484 | +0.025730 |
| 3 | 24.4812 | 0.1334 | 2.170340 | −0.014340 |
| 4 | 45.6005 | 0.0917 | 2.063444 | +0.120209 |
| 4 | 38.9488 | 0.1083 | 2.067962 | +0.057660 |
| 4 | 34.116 | 0.1245 | 2.067440 | +0.015581 |
| 4 | 30.5369 | 0.1402 | 2.060293 | −0.014332 |
| 2 | 35.4278 | 0.0600 | 2.267399 | +0.308740 |
| 2 | 28.5071 | 0.0754 | 2.298801 | +0.179062 |
| 2 | 23.8003 | 0.0913 | 2.334007 | +0.087550 |
| 2 | 20.4744 | 0.1084 | 2.364671 | +0.023802 |
| 2 | 18.058 | 0.1247 | 2.387773 | −0.022503 |

#### Meetings (`meetings`, `chain_finite_meetings.csv`)

sq is fitted against x = D − 2 and against x = ln(D − 2), in degree 1 and 2, through the 3, 4 or 5 rows of smallest
|sq|, with `la.polyfit`; the root nearest the row of smallest |sq| is the meeting. The fits are planted first (sq
quadratic in ln n, root at D 25.69: the fit of that form recovers it to 10⁻⁶, the others to 0.2;
`meetings --mutate=shift` exits 1). At each D the block with the nearest known modes is used. Picture:
[chain_meetings.svg](../solver/newmath/chain_meetings.svg) (`solver/newmath/plot_chain_meetings.py`).

| Solution | Fits | Meeting D, range over the fits | Median | k/(D − 2) at the median |
|---|---|---|---|---|
| 2 | 12 | 19.16 to 19.41 | 19.235 | 0.116 |
| 3 | 8 | 25.64 to 25.80 | 25.707 | 0.127 |
| 4 | 8 | 32.16 to 32.31 | 32.276 | 0.132 |

The range is a spread over fit forms, not a bound. The meetings derived from the equations are 19.2290, 25.6973 and
32.2622, and solves next to the first two agree with them ([DERIVED_RATES.md](DERIVED_RATES.md) section 4), so the
medians here are 0.006 to 0.014 too high. The steps between meetings are 6.47 and 6.57: three points, not a
rule. The k/(D − 2) at the meeting is not constant (0.116, 0.127, 0.132). **Forecast, not a result:** for solution 5 the
meeting is at D 38.8 if the steps stay even and 41.5 if k/(D − 2) stays at solution 3's 0.127. Both were written before
any run of solution 5. Solved since, it meets at D 39.0 ([MODES_FINITE_D_DD.md](MODES_FINITE_D_DD.md)). The mean Re
stays between 2.15 and 2.17 for solution 3, 2.06 to 2.07 for solution 4 and 2.27 to 2.39 for solution 2, so across the
meeting the pair is a real function of D.

Count of growing modes: 2k − 1 at every D here, solution 3 at D 24.4812 included (front, two real rates, one pair).

### Scoring the forecasts

The first-pair Im against the forecasts written before the runs (F4 of `forecast.md`):

| Solution | D | Forecast | Observed |
|---|---|---|---|
| 3 | 39.11 | 0.408 | 0.408726 |
| 3 | 32.5204 | 0.276 (0.256 to 0.288) | 0.287241 |
| 3 | 27.8642 | 0.10 (two real up to 0.18) | 0.160407 |
| 3 | 24.4812 | two real rates | two real rates |
| 4 | 45.6005 | 0.338 (0.30 to 0.43) | 0.346712 |
| 4 | 38.9488 | 0.18 (two real to 0.37) | 0.240126 |
| 2 | 28.5071 | 0.416 (0.38 to 0.50) | 0.423157 |
| 2 | 23.8003 | 0.25 (0.09 to 0.43) | 0.295888 |

Every observed value lies inside its forecast's range. Where the observed value is not the middle (six of eight), it is
above it: the first pair's Im falls more slowly than the forecasts had it.

The models of section 2 (fitted on all of `mode_finite.csv`, no new data) against the dots of the new runs, worst / mean
miss in percent of a step (`chain_finite_new.csv`; solution 3 at D 24.4812, solution 4 at D 34.116 and 30.5369 and
solution 2 at D 18.058 are not counted, since their dots number differently from the forecast's):

| Model | 3 at 39.11 | 3 at 32.5204 | 3 at 27.8642 | 4 at 45.6005 | 4 at 38.9488 | 2 at 28.5071 | 2 at 23.8003 | 2 at 20.4744 |
|---|---|---|---|---|---|---|---|---|
| M3 N | 11.1 / 9.2 | 18.4 / 12.3 | 25.2 / 15.8 | 26.0 / 16.8 | 29.8 / 20.5 | 15.0 / 7.9 | 16.7 / 11.2 | 17.0 / 13.6 |
| M7 | 5.4 / 2.7 | 11.7 / 5.5 | 21.0 / 9.0 | 3.3 / 2.5 | 7.9 / 4.5 | 7.6 / 6.4 | 13.9 / 11.7 | 24.2 / 20.6 |
| M9 | 8.6 / 4.1 | 15.4 / 7.2 | 21.9 / 10.4 | 9.9 / 4.3 | 16.4 / 6.9 | 8.9 / 6.4 | 15.1 / 10.7 | 20.9 / 15.0 |
| M10 | 3.5 / 2.2 | 7.1 / 4.4 | 11.9 / 6.3 | 3.5 / 2.4 | 6.1 / 4.0 | 4.8 / 3.7 | 7.9 / 5.9 | 13.5 / 10.4 |

`scorenew --mutate=shift` moves the miss (exit 0, M7 at D 39.11 from 5.4 to 11.7). The miss of every model grows as D
falls, and the best (M10) stays within 5% only down to D 45.6005 for solution 4, D 39.11 for solution 3 and D 28.5071
for solution 2.

## 4. One formula

None. Item 1 holds (smooth, power 1, ending at L∞). Item 2 fails: no candidate of the rule holds in both splits, and the
post hoc ones fail the low-D side. Item 3 shows why a smooth fit in e cannot carry the chain to the lowest D here: the
first pair's b² crosses zero near D 25.7 for solution 3, where its two rates leave the complex plane's conjugate pair. A
formula that carries sq across the meeting (it is smooth there) is the open piece; the dots m ≥ 2 and the front show no
such change at D ≥ 24.

## 5. Not done, and what the notes say

- Solutions 6 and 7 at D 300 and 1000: no state is stored for them and the 8 GB limit rules out J above 120 at M 29.
- Solution 4 at D 35 and 45 by continuation in D: |R| stalls at 10¹⁵ to 10¹⁶ on M 33 and M 41 (J 100) or the run runs
  out of memory. The spectra of solution 4 are on the stored states instead.
- Solution 3 at D 40 and 35 by continuation: on 60 harmonics the state is wrong (above). Replaced by the stored states.
- Solution 5 at low D ran elsewhere and is not in the tables here; the solution 2 rows come from dh170 (another
  machine).
- `mode_finite.csv` has no ω column; ω is read from the state files and `omegas()` in the script. No wrong statement was
  found in the notes read for it.
