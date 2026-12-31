# L2_LINE: the l = 2 mode of solution 1 from infinite D to its onset of growth

Issue #1335. Numerical evidence throughout; not reviewed. The script is `solver/newmath/l2_line.py`, its table
`solver/newmath/l2_line.csv`.

![The l = 2 mode of solution 1 against D](../solver/newmath/l2_line.svg)

## Verdict

**The onset at D 3.973 is not derived.** The series from infinite D, summed without a fit, follows the pair to D 12
within 3×10⁻³ and to D 8 within 1.5×10⁻². At D 4 it gives a mean of −0.48 ± 0.08, where the solved mean is −0.02. It
has no zero. The solved mean itself crosses 0 between D 4 (−0.017) and D 3.95 (+0.015).

| D | mean, series | mean, solved | square, series | square, solved |
|---|---|---|---|---|
| 24.08 | −0.454533 | −0.454536 | −0.135233 | −0.135244 |
| 20.04 | −0.44374 ± 0.00005 | −0.44377 | −0.25007 ± 0.00007 | −0.25019 |
| 12 | −0.431 ± 0.002 | −0.4340 | −0.809 ± 0.009 | −0.824 |
| 10 | −0.435 ± 0.006 | −0.4416 | −1.16 ± 0.04 | −1.218 |
| 8 | −0.442 ± 0.017 | −0.4573 | −1.80 ± 0.12 | −2.021 |
| 5 | −0.475 ± 0.048 | −0.370 | −5.1 ± 0.7 | −1.30 |
| 4 | −0.481 ± 0.084 | −0.017 | −8.2 ± 2.2 | −0.289 |

The mean and the square are those of the two rates a and b: (a + b)/2 and ((a − b)/2)². For a conjugate pair the square
is −(Im)². Each ± is the middle half of the spread over ways of summing. It is not a bound. The solved values fall
outside it at eight of the nine D compared, D 10 and D 5 among them, so the bar "within the estimate at D 10, 6 and 5"
fails.

What stops the series: the nearest singular points of the pair in e = 1/(D − 2) sit at e = 0.0076 ± 0.026 i. The onset
is at e = 0.51, about 19 times farther out.

## 1. The line

The line starts at the two rates 0 and −1 at D = ∞.

```text
D = ∞     rates 0 and −1, both real
          two real rates that approach each other
D 32.38   they meet and become a conjugate pair; its frequency rises as D falls
D 6       the frequency reaches the echo frequency ω (locked from D 6.07 to 5.90)
D 4.25    the frequency is back at 0, then rises again
D 3.973   the real part crosses 0: the mode grows
```

At D = ∞ the second rate is −1 with first slope 0:

| | value at D = ∞ | coefficient of e | coefficient of e² |
|---|---|---|---|
| first rate | 0 | −3.03245 | −176.7 |
| second rate | −1 | 0 | +368.6 |

The first slope is −a1 of [FIRST_ORDER.md](FIRST_ORDER.md) section 6, as [L2_MODE.md](L2_MODE.md) section 9 found. The
table's two largest D give −3.03250 against −3.03240. With solution 2's a1 = −0.47
([FRONT_SLOPE.md](../proof/FRONT_SLOPE.md)) in its place the check fails.

**Programs.** The series gives D 10,000 to 40. Shooting gives D 34 to 3.45. It is `cone_match.py`'s program with a
stiffer centre leg and a series-only cone leg, and it finds a zero of det M. Above D 35 float64 leaves it no signal.
The grid program (`grid_mp.py`, 192 bits) is the second one.

| D | grid against | difference | grid's two resolutions | bar 10⁻⁶ |
|---|---|---|---|---|
| 8 | shooting | 3.1×10⁻⁵ | 1.4×10⁻⁵ | not met |
| 12 | shooting | 5.2×10⁻⁷ | 3.8×10⁻⁶ | met |
| 20.04 | shooting | 9.3×10⁻⁸ | 1.5×10⁻⁶ | met |
| 40.02 | series | 1.7×10⁻³ | 3.4×10⁻⁴ | not met |

At D 12 and 20 the grid needs 14 time harmonics; with 12 it was 1.6×10⁻⁶ off at D 20. At D 8 shooting itself changes
by 4×10⁻⁵ between its two settings, and at D 40 the grid's second rate still moves. D 6 has no second program: the grid
run there is not resolved.

**Joins.** `l2_line.py overlap` joins each solved D to the next by the eigenvector (overlap above 0.99) or, where two
partners trade places, by the span of the two. All 55 steps from D 34 to 3.45 are joined. Above D 34 the line is the
series'. The steps where the overlap alone does not join, so the line could have jumped to another mode:

| between D | overlap | overlap with the partners' span |
|---|---|---|
| 33.03 and 32.02 | 0.983 | 0.9999 |
| 6.25 and 6.00, 6.00 and 5.75 | 0.76, 0.71 | 0.999 |
| 4.50 and 4.25, 4.25 and 4.125 | 0.94, 0.94 | 0.995, 0.998 |

**Another pair is less damped.** At D 19 to 60 a pair at the multiple iω has real parts nearer zero than the line
followed here. It also starts at 0 and −1 at D = ∞. So the line that crosses at 3.973 is not the slowest l = 2 mode
there.

| D | followed line | the pair at iω (real parts) |
|---|---|---|
| 19.02 | −0.441 ± 0.538 i | −0.234, −0.903 |
| 40.02 | −0.222, −0.745 | −0.096, −0.970 |
| 60.00 | −0.106, −0.892 | −0.062, −0.986 |

## 2. The expansion

The background is `large_d_series.py`'s series in e. The linear equations are solved on it order by order, with one
operator, to order 30. Two resolutions (J 40, M 15 and J 56, M 21) agree to 1.5×10⁻⁴ of each coefficient or better.
`l2_line.py sum` forms the mean and the square as series and sums them by fractions of polynomials, in a variable that
moves the background's singular point e = −1/18.29 away.

| control | result |
|---|---|
| planted pair with known rates that meet | passes; with one coefficient moved it fails |
| the translation, rate 1 at every D, through the equations | passes to 1.2×10⁻⁹; with one coefficient moved it fails |
| one term of the metric's coupling dropped | the rates change |

The translation's bar of 10⁻⁸ was set after the first control showed that a moved coefficient shifts it by only
1.6×10⁻⁷. The boost (rate 0) is not used as a planted truth: at finite D the pencil is ill conditioned next to 0.

The two meet (square 0) at D 32.38207 ± 0.000004, where ± is the sum's spread over the slope of the square.

## 3. The locks

A pair locks when both rates sit on one multiple of iω. This line locks twice: from D 32.38 up (multiple 0) and from D
5.90 to 6.07 (multiple iω). The square, taken about the lock's own multiple, runs smoothly through zero at a lock edge.
So the points outside a lock predict the split inside (`l2_line.py lock`):

| D | half the split, solved | from | fit |
|---|---|---|---|
| 6 | 0.0497 | six points, D 5.25 to 6.75 | −0.6 % |
| 6 | 0.0497 | four points, D 5.5 to 6.5 | +17 % |
| 33.03 | 0.0858 | D 25 to 31, degree 2, 3, 4 | −15 %, +2.4 %, −0.0 % |
| 34.05 | 0.1342 | D 25 to 31, degree 2, 3, 4 | −11 %, +2.9 %, +0.5 % |

With the frequency taken from 0 in place of the lock's multiple, the fit at D 6 fails.

The series' pair is a rate and its conjugate, so its square is about multiple 0. That square is smooth through the
meeting at D 32 but not through the lock near D 6. There the rate meets its conjugate shifted by 2iω: the frequency
reaches ω from below on both sides (0.154 below at D 6.25, 0.151 below at D 5.75). So the series' square has a branch
point at each edge of that lock, at e near 0.246 and 0.256. No single multiple is smooth both at D 32 and at D 6. These
points are far outside the series' present radius, so they are not what stops it.

## 4. Not done

- D 8 and D 40 miss the 10⁻⁶ bar between the two programs; D 6 has no second program.
- D 3.4 is not a result: its two shooting settings differ by 0.3.
- The test of the lock's square uses shooting points only.

## 5. Commands

The states are in the repository's `hp/data` and in the two raw-data repositories; `states/SOURCES.txt` of the raw
folder `I1335-l2line-mm5` of choptuik-large-d-raw2 lists each file's place. `RAW` is that folder, `STATES` a folder
with those files, and `NK` the file `states/n1.txt` of its folder `I1326-dseries-dh610`.

```sh
cd solver/newmath
python3 l2_line.py planted                                     # exit 0; --mutate=order2 exits 1
python3 l2_line.py series NK s.json --J=40 --M=15 --K=4 --prec=500 --l=1   # exit 0; --mutate=order2 exits 1
python3 l2_line.py series NK A.json --J=40 --M=15 --K=30 --prec=500            # 11 min
python3 l2_line.py series NK B.json --J=56 --M=21 --K=30 --prec=500            # 21 min
python3 l2_line.py sum A.json B.json                           # the sums, their singular points, the meeting D
python3 l2_line.py shoot --raw=OUT --guess=-0.4340,0.9078 STATES/up_D12.0000.npz
python3 l2_line.py overlap RAW/shoot3/shoot.jsonl RAW/shoot4/shoot.jsonl RAW/shoot5/shoot.jsonl   # exit 0; --mutate=fields exits 1
python3 l2_line.py lock l2_line.csv                            # exit 0; --mutate=multiple exits 1
python3 l2_line.py plot l2_line.csv --check                    # exit 0
```

The table is written by `l2_line.py table l2_line.csv`, with the files and dimensions listed in the raw folder's
`README.md`. It exits 1: the grid misses at D 8 and 40, and the sum misses the solved values by more than its estimate.
