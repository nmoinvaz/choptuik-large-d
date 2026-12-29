# Moving pictures of the growth dots as D falls (#1326)

Each solution has a set of growth rates. Drawn as dots, growth across and swing up, they move as the dimension D
falls, and the two lowest meet on the middle line and part. `solver/newmath/dots_move.py` draws this from solved
spectra of solutions 2 to 10. Nothing is solved anew.

![Solution 4: its dots move as D falls from infinity to 30.5](../solver/newmath/dots_move_4.svg)

![Solutions 2 to 10 moving together in k/(D − 2)](../solver/newmath/dots_move_strength.svg)

![The same nine moving in D](../solver/newmath/dots_move_D.svg)

![The paths of the dots of the nine solutions](../solver/newmath/dots_paths.svg)

## Table

[dots_move.csv](../solver/newmath/dots_move.csv) has one solved run per solution and D: the run whose exact rates 0
and 1 come out best, and within 0.008. A run of solution k gives 2k − 1 growing rates: `steady`, the lowest pair `1`
and `1'`, and the pairs `2` to `k − 1` above it. A swing above the half period ω is the same rate as 2ω minus it. Dots
2 and up stay on their chain in `Im`, with the listed value in `Im_listed`. Two rates with a swing of exactly ω are
`j` and `j'`.

The rows come from the tables in `solver/newmath` and `solver/inner_conv/data`, and from the spectra in two
folders of `choptuik-large-d-raw2`: `I1326-pair-pull`, and `I1326-meetings-mm5` for solutions 5 to 10 near their
meetings. From the repository root:

```sh
git clone git@github.com:nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
python3 solver/newmath/dots_move.py table --raw=../choptuik-large-d-raw2/I1326-pair-pull --spectra=../choptuik-large-d-raw2/I1326-meetings-mm5
python3 solver/newmath/dots_move.py draw
python3 solver/newmath/dots_move.py --check
python3 solver/newmath/dots_move.py --check --mutate=shift
python3 solver/newmath/dots_move.py meet
```

`draw` needs only the table.

## Curves between the solved D

In 1/(D − 2), each dot follows a monotone cubic through its solved values. The lowest pair is drawn from two
symmetric functions of its two rates, their sum and the squared half of their gap, which pass smoothly through the
meeting. Using the product in place of the squared half gap would leave the interpolation error of the sum squared in
the gap, which moves the meeting of solution 3 from D 25.73 to 25.40.

## Where the two lowest dots meet on the drawn curves

`meet` prints these. They are read from the curve, not solved for.

| Solution | D | k/(D − 2) | Solved D on either side |
|---|---|---|---|
| 2 | 19.25 | 0.1160 | 20.47, 18.06 |
| 3 | 25.73 | 0.1264 | 27.86, 24.48 |
| 4 | 32.29 | 0.1321 | 34.12, 30.54 |
| 5 | 38.99 | 0.1352 | 40.5, 38 |
| 6 | 45.88 | 0.1367 | 46, 42 |
| 7 | 52.93 | 0.1374 | 54, 52 |
| 8 | not by 60.66 | | last solve D 60.66 |
| 9 | 67.39 | 0.1376 | 78.30, 67.26 |
| 10 | 74.61 | 0.1377 | 78.30, 74 |

For solutions 2 to 5 the solved meetings are D 19.235, 25.707, 32.276 and 39.0
([CHAIN_FINITE_D.md](CHAIN_FINITE_D.md), [MODES_FINITE_D_DD.md](MODES_FINITE_D_DD.md)). The curves are within 0.03 of
them.

Solution 8 has no run within 0.008 below D 60.66, so its pictures stop there, before the meeting. Its run at D 56
misses by 0.0084; there the two rates are already real.

## Check

`--check` reads the keyframes of the three movies and the marks of the still picture. Wherever a solved D is reached,
each dot drawn must show the table's value to 1e-3; the largest miss is 2.1e-4. It also follows each dot from one solve
to the next: no dot may miss the continuation of its last two moves by more than a third of the step between dots
(largest 0.31, solution 10 at D 78.30). `--mutate=shift` moves one drawn dot by 0.01 and `--mutate=swap` swaps two
dots at one D; both must fail. `table` stops if a run does not give 2k − 1 growing rates, or if a row of
`pair_pull_rates.csv` within 0.008 is not in the raw spectra; `--mutate=drop` and `--mutate=rate` must make it stop.
