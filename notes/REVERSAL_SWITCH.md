# The reversal as the switching of a magnet, and solution 1 toward D = 3 (#1326)

On the past light cone let $`g = \sqrt2\,d\phi/d\ln r`$, $`\tau = -\ln r`$, $`n = D - 2`$, $`s = \sqrt{D-1}`$ and
$`C = 2m/r^{n-1}`$, which is 1 at a horizon. The reversal and the rests are those of
[REVERSAL_FORMULA.md](REVERSAL_FORMULA.md).

![Solution 1 against a switching magnet at D = 4, and its swing from D 4 to 3.00001](../solver/newmath/reversal_switch.svg)

**Verdict.**

1. **The law of one reversal is that of a small magnet switched by a field** (*exact*). The magnet has one easy axis.
   The field lies along it and is $`\sqrt{D-1}`$ times the anisotropy field.
2. **At low D an echoing solution is close to a magnet whose field switches sides every half period** (*numerical
   evidence*). Nothing is fitted. Solution 1 reaches 0.817 of a full turn at D = 4, the magnet 0.865. For solutions 3
   and up the largest rate is a weak test: from D 3.2 to 6 it is within 0.005 of 1 at 60 of 62
   states, and its distance from 1 is 1.2 to 3.2 times the magnet's.
3. **Solution 1 leaves the magnet at both ends.** It is 0.14 below the magnet at D 8.25 and 0.57 at D 60. Below D 3.06
   it is above the magnet, by 0.06 at D 3.06, 0.38 at D 3.0006 and 0.46 near D 3.000006. A forecast that it would hold
   at higher D missed.
4. **A rest needs gravity at 1/(D − 2) of a horizon's** (*exact* for the static solution). So near D = 3 a rest sits at
   the edge of a horizon, and at D = 3 there is none.
5. **Toward D = 3 each swing of solution 1 splits in two** (*numerical evidence*). The second hump is born at D 3.1997.
   At D 3.00001 the field is almost still between two bursts. The change is smooth.

## 1. The magnet

Let m be the direction of a magnet of fixed size with one easy axis z, h the field along z in units of the anisotropy
field, and α the damping. The Landau–Lifshitz equation gives, whatever the precession,

```math
\dot m_z = \alpha\,(1-m_z^2)(h+m_z) .
```

This is *checked symbolically* (`exact`). Bazaliy[^bazaliy] has it for the angle in his Appendix D. It is the law of
the reversal, $`dg/d\tau = (1-g^2)(s+g)`$, with g = m_z, h = s and τ = αt.

- The same law stands inside black holes with a scalar field and in cosmology ([LIT_REVIEW.md](LIT_REVIEW.md), addendum
  of 2027-01-02). Any cubic with three real zeros takes this form between two neighboring ones, so it shows no relation
  between these systems.
- Above h = 1 the magnet switches by itself. Here s exceeds 1 at every D above 2, so a rest is an unstable balance. The
  deviation 1 + g grows at the rate 2(s − 1).
- A magnet turns back only when its field is reversed. The solution's next reversal is the mirror image of the last, as
  if the field switched sides once per half period. What does so is not in this law.

## 2. A magnet in a switching field

Let the field switch sides every half period h = Δ/2. The magnet then swings between −g₁ and g₁ with

```math
\int_{-g_1}^{g_1}\frac{dg}{(1-g^2)(s+g)} = \frac\Delta2 .
```

So D and the period give its largest turn g₁. For long periods $`1-g_1`$ falls like $`e^{-n\Delta/2s}`$.

| D | solution | largest rate, solved | magnet | share of the period at rest |
|---|---|---|---|---|
| 3.2 | 1 | 0.7288 | 0.7664 | 0 % |
| 3.5 | 1 | 0.7734 | 0.8271 | 0 % |
| 4 | 1 | 0.8171 | 0.8646 | 0 % |
| 4 | 2 | 0.9724 | 0.9889 | 49 % |
| 4 | 3 | 0.9982 | 0.9987 | 65 % |
| 4 | 4 | 0.9996 | 0.9998 | 74 % |
| 5 | 3 | 0.9950 | 0.9981 | 62 % |
| 5 | 4 | 0.9992 | 0.9997 | 71 % |
| 6 | 5 | 0.9999 | 0.9999 | 72 % |

*At rest* is |g| within 0.1 of 1. Solution 1 never rests at these D. Over half a period at D = 4 its rate differs from
the magnet's by 0.044 on average. With $`\sqrt{D-2}`$ in place of $`\sqrt{D-1}`$ the bars fail.

Solution 1 leaves the magnet at higher D and toward D = 3
([reversal_switch_swing.csv](../solver/newmath/reversal_switch_swing.csv)):

| D | largest rate, solved | magnet |
|---|---|---|
| 3.000006 | 1.157 | 0.699 |
| 3.0006 | 0.945 | 0.564 |
| 3.06 | 0.744 | 0.681 |
| 8.25 | 0.793 | 0.934 |
| 14 | 0.708 | 0.963 |
| 20.04 | 0.640 | 0.977 |
| 32.02 | 0.548 | 0.990 |
| 60 | 0.429 | 0.998 |

At the higher D $`\sqrt n`$ times the largest rate rises slowly, 1.98 at D 8.25 and 3.27 at D 60.

## 3. What a rest costs

Along the light cone C obeys

```math
\frac{dC}{d\tau} = C\,(n-1+g^2) - g^2 ,
```

*checked symbolically* from the equation of y in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) section 5. A rest has g² =
1, so C = 1/n = 1/(D − 2). In the middle of the exact reversal, where g = 0, C is 2/(n(n + 1)). The difference between
the two is (n − 1)/(n(n + 1)), which vanishes at D = 3.

| D | solution | 1/(D − 2) | C at rest, solved |
|---|---|---|---|
| 3.0017 | 3 | 0.9983 | 0.9982 |
| 3.1 | 3 | 0.9091 | 0.9050 |
| 4 | 3 | 0.5000 | 0.4950 |
| 4 | 4 | 0.5000 | 0.4985 |
| 6 | 3 | 0.2500 | 0.2447 |
| 6 | 4 | 0.2500 | 0.2481 |
| 6 | 5 | 0.2500 | 0.2492 |

The bar of 2 % set beforehand is met by 80 of the 81 states of solutions 3 and up to D 6. Solution 3 at D 6 misses it
with 2.1 %, so `rest` exits 1. At each D the higher solution is closer.

## 4. Solution 1 toward D = 3

| D | humps in half a period | rate between them | C, least | C, most |
|---|---|---|---|---|
| 4 | 1 | none | 0.2124 | 0.3348 |
| 3.5 | 1 | none | 0.3792 | 0.4682 |
| 3.2 | 1 | none | 0.6130 | 0.6535 |
| 3.18 | 2 | 0.6597 | 0.6373 | 0.6735 |
| 3.1 | 2 | 0.5926 | 0.7562 | 0.7746 |
| 3.0475 | 2 | 0.5046 | 0.8625 | 0.8697 |
| 3.01 | 2 | 0.3374 | 0.9647 | 0.9666 |
| 3.00085 | 2 | 0.1541 | 0.9966 | 0.9968 |
| 3.000224 | 2 | 0.0910 | 0.9991 | 0.9992 |
| 3.00001 | 2 | 0.0023 | 0.99996 | 0.99996 |

- **The split.** The slope of the shoulder is zero at D 3.1997, between solved states at 3.18 and 3.2. A forecast of
  3.127 ± 0.01, drawn from the depths of the dip below D 3.05, missed: near its birth a dip grows slower.
- **Two walks,** one down from D 3.2 and one up from D 3.0475, give the same period and dip where they overlap.
- **A reading, not shown to be the cause:** toward D = 3 gravity on the light cone is pinned near a horizon's and no
  longer moves with the field, while the reversal needs it to move by (n − 1)/(n(n + 1)).
- **Left out:** the lowest states, D 3.0000057 to 3.0000095. The last of them has a narrow spike of height 1.16 and a
  period that rises fast.

## 5. Reproducing

The states are in the raw-data repositories, in the folders that the script's docstring lists. `ONE` is the folders with
solution 1, `ALL` all of them.

```sh
python3 solver/newmath/reversal_switch.py exact
python3 solver/newmath/reversal_switch.py swing ALL...
python3 solver/newmath/reversal_switch.py high
python3 solver/newmath/reversal_switch.py rest ALL...      # exits 1: solution 3 at D 6
python3 solver/newmath/reversal_switch.py hump ONE...
python3 solver/newmath/reversal_switch.py plot --check
```

The planted faults `exact --mutate=axis` (the field across the axis) and `static`, `swing --mutate=sqrt_n`,
`high --mutate=sqrt_n`, `rest --mutate=static` and `hump --mutate=label` exit 1.

[^bazaliy]: Ya. B. Bazaliy, *Analytic treatment of the precessional (ballistic) contribution to the conventional magnetic
    switching*, arXiv:1106.4002 (2011), doi:10.1063/1.3639305.
