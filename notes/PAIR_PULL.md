# How the two lowest swinging growth rates pull each other together

*Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Issue #1326. Status: numerical evidence. The rule
was found by looking at solutions 5 and 6 and then tested on solutions 7, 8 and 9. Its cause is not proved.*

## Verdict

- At finite D the lowest swinging pair of growth rates, c ± i s, lies closer to the real axis than the rates above it
  put it. Near the axis the two are pulled together until they meet and become two real rates
  ([CHAIN_FINITE_D.md](CHAIN_FINITE_D.md)).
- The pull is one curve per solution. It is largest about halfway in and small far from the axis.
- The curves of solutions 7, 8 and 9 follow from those of 5 and 6, straight in one over the solution number. Eleven of
  eleven runs on a list fixed beforehand agree within 0.0053, against a bar of 0.008.
- Close to the axis (height under 0.45) the rule is too low, by 0.003 to 0.008, in every run so far. Those
  runs were not on the list. So it does not yet give the meeting's D better than one or two units.

![The pull of solutions 5 to 9 against the height of the lowest dot. The curves rise to a maximum near height 0.45 and fall to almost nothing at height 1.1. Dashed curves for 7, 8 and 9 come from 5 and 6 and run through the ringed test dots](../solver/newmath/pair_pull.svg)

Drawn by `solver/newmath/plot_pair_pull.py`.

## 1. What is measured

Number the swinging growth rates of a solution from the lowest up: dot 1, dot 2, and so on. Each has a growth (real
part) and a swing (imaginary part). Dots 2 to 6 lie on a smooth chain with nearly equal steps. Two quantities follow
from it:

- the height h: a cubic through dots 2 to 6 by least squares, run down one step, puts dot 1 at height h above the axis;
- the pull P = h² − s², where s² is the solved swing squared of dot 1. When the pair has met and split, s² is minus the
  square of half the distance between the two real rates, so P passes through the meeting without a jump.

P = 0 would mean that dot 1 simply continues the chain. The pair meets where P = h².

A dot whose swing is near ω, half the period of the pattern, is listed twice, as itself and as its mirror image about ω.
`pair_pull.py` takes the copy that continues the steps and their change. Taking equal steps instead picks the wrong
copy of dot 6 for solution 6 at D 274.7, and its pull comes out at 0.080 instead of 0.030.

## 2. The rule

With P₅ and P₆ the measured curves of solutions 5 and 6, for solution k:

```math
P_k(h) = P_6(h) + t\,\big(P_6(h) - P_5(h)\big), \qquad t = \frac{1/6 - 1/k}{1/5 - 1/6}.
```

So t is 0.71 for solution 7, 1.25 for 8 and 1.67 for 9. The numbers of P₅ and P₆ were stored on 29 December 2026 at
08:16 UTC together with the bar 0.008 and the list of test runs: solutions 7 and 8 at D 128, 315 and 682, solutions 9
and 10 at D 97, 128, 187, 315 and 682. None of these had been read. A second form, with t = k − 6, was stored beside it
and misses the bar in four of the eleven
(`score --mutate=number`).

`python3 solver/newmath/pair_pull.py knots` compares the stored numbers with the runs behind them (exit 0).

## 3. The test

`python3 solver/newmath/pair_pull.py score` (exit 0; `pair_pull.csv`):

| Solution | D | h | Pull | Rule minus pull |
|---|---|---|---|---|
| 7 | 127.92 | 0.6766 | 0.0669 | +0.0019 |
| 7 | 314.917 | 0.9039 | 0.0334 | -0.0011 |
| 7 | 682.33 | 1.0013 | 0.0196 | -0.0011 |
| 8 | 127.92 | 0.6345 | 0.0772 | +0.0020 |
| 8 | 314.917 | 0.8795 | 0.0409 | -0.0034 |
| 8 | 682.33 | 0.9860 | 0.0252 | -0.0033 |
| 9 | 96.5449 | 0.4748 | 0.1004 | -0.0005 |
| 9 | 127.92 | 0.5955 | 0.0865 | -0.0004 |
| 9 | 186.746 | 0.7261 | 0.0673 | +0.0014 |
| 9 | 314.917 | 0.8569 | 0.0477 | -0.0053 |
| 9 | 682.33 | 0.9722 | 0.0303 | -0.0052 |

- `--mutate=none` (no pull) misses the bar in 11 of 11, `--mutate=flat` (solution 6's curve for all) in 6, and
  `--mutate=back` (t with the wrong sign) in 9. Each exits 1.
- A run counts when its two exactly known rates, 0 and 1, come out within 0.008. In the eleven they are within 0.002.
  This condition was written down after most runs had been read.
- Solution 10 has no usable run yet: at D 187 its exact rates are off by 0.2 or more on four block sizes in float64.
- The runs not on the list are in the same table. Above height 0.45 the rule is within 0.002 of them.

## 4. Where the pair meets

`python3 solver/newmath/pair_pull.py meet` solves h² = P(h) and reads D from the runs' heights. Solutions 5 and 6 are no
test, since the rule was made from them.

| Solution | Height at the meeting | D from the pull rule | D from solves |
|---|---|---|---|
| 5 | 0.234 | 39.1 | 39.1 |
| 6 | 0.241 | 45.7 | 45.9 |
| 7 | 0.248 | 51.8 | not solved |
| 8 | 0.254 | 58.2 | not solved |

For solutions 7 and 8 the height lies below the runs used, so D is extrapolated. The solved D of solution 6 rests on
a run at D 42 whose exact rates are off by 0.027. A forecast from the light cone's energy, also
stored before any solve (`forecast6.md` of the raw folder), puts solution 7 at D 52.5 and solution 8 at 59.3.

## 5. Limits

- The pull is a fit to rates, not a derivation. A pull between a dot and its mirror image below the axis would look like
  this, but one strength for all heights does not fit the curves.
- Two solutions fix the dependence on the solution number. That it is straight in 1/k is an assumption that the test
  supports from 7 to 9 and not beyond.
- At low D the float64 rates limit the test. Solution 9 below D 97 needs double-double
  ([MODES_FINITE_D_DD.md](MODES_FINITE_D_DD.md)).

The spectra are in `I1326-pair-pull` of choptuik-large-d-raw2. `python3 solver/newmath/pair_pull.py rates` with its
three folders `s5`, `s6` and `s789` and `--csv=pair_pull_rates.csv` makes the table of dots again.
