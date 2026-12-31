# The pairs of an echoing solution against its lower solutions (#1326)

Status words as in [AGENTS.md](../AGENTS.md). Everything is at D = ∞. Solution k with an echo has its own field and
k − 1 pairs. Here the pairs are numbered by "dot" d = 1, …, k − 1 from the lowest frequency, L is a pair's growth rate
and W its frequency minus ω_k. Code `solver/newmath/echo_lower.py` (stored data only, no solve), table
`echo_lower.csv`.

**Verdict.**

1. No formula that takes a pair from a lower solution was found. The bar, the pairs of solutions 6, 10 and 15 within
   0.15 with nothing fitted and solution 20 blind, is not met.
2. *Numerical evidence.* A pair is set almost by its dot alone. Across solutions 6, 10 and 15, L at a fixed dot differs
   by at most 0.19 and W by at most 0.29, while one dot to the next is at least 0.51 and 1.02. At a fixed distance k − d
   from the top they differ by 4.7 and 9.2.

## 1. The dot orders the pairs

| dot | L at solution 6 | at 10 | at 15 |
|---|---|---|---|
| 1 | 2.102 | 2.058 | 2.026 |
| 2 | 2.671 | 2.614 | 2.572 |
| 3 | 3.224 | 3.146 | 3.088 |
| 4 | 3.779 | 3.684 | 3.611 |
| 5 | 4.332 | 4.223 | 4.138 |

At dots 1 to 7, L at a fixed dot falls slowly as k rises, through every solution in `mode_tones_table.csv`. So the pair
that solution d + 1 adds stays, nearly, in every solution above it. That is the sense in which each lower solution has
its pair. It is not yet a formula: the values at dot d still have to be computed.

`python3 solver/newmath/echo_lower.py` exits 0; `--mutate=shuffle` (the odd solutions numbered one off) exits 1.

## 2. What was tried

**Data first.** For each lower solution m and each of the combinations of L and W with ω, the drift rate r = √(2 L2), A
and the shape number (`echo_lower.csv`, rows `combination`), the spread over k = 6, 10 and 15 was compared with the
range over m. With m = d the smallest spreads belong to L − 2 and W themselves; every factor made of the two solutions'
numbers makes it worse. With m = k − d every combination has a spread larger than its range.

**Rules with nothing fitted**, largest miss of the growth rate:

| rule | solution 6 | 10 | 15 | 20 |
|---|---|---|---|---|
| the formula without an echo, m = d | 8.6 | 13.1 | 18.7 | 15.4 |
| the same, m = k − d | 6.5 | 10.0 | 14.2 | 18.2 |
| x² = 1 − 2d/r_k², growth 2 + r_k² x(1 − x) | 2.2 | 3.8 | 5.6 | 7.5 |
| the top pair of solution d + 1 | 0.105 | 0.149 | 0.203 | 0.182 |

Here r² = 2 L2. The last row is not a formula: it takes a solved pair of another solution. Its largest misses of W are
0.11, 0.20, 0.29 and 0.37. At solution 20 the stored dots are 10, 11 and 13 to 19, and the rule can be read at 3 of
them.

**The same levels** (N_k(λ) = N_m(iω_m), with each profile from its stored state) was not computed. N needs c0 next to
its branch point, and [MODE_COUNT_RULE.md](MODE_COUNT_RULE.md) section 6 reaches that only by Padé approximants that
agree at the first three dots. With the closed form of c0, the levels of that note's rule are real, at m′ + ½. Its
own-field values −ν(iω) lie 0.74 to 0.80 above a whole number with an imaginary part of 0.14 to 0.63 (its section 4). So
the lower solution's own-field level is not one of the rule's levels, as far as the closed form goes.

## 3. Not done

- N_m(iω_m) from the stored states.
- A formula for the pair at dot d from the data of one solution.
