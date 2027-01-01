# A second choice of the higher harmonics behind the misfit map, D = ∞ (#1326)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). The map is
`solver/inner_conv/miss_map.py` ([CONNECTION_LAWS.md](CONNECTION_LAWS.md)): it holds ω and A, the first harmonic of Y at
the center, solves harmonics 3 to M of Y there, and leaves one complex number g, the misfit. `miss_branch.py` asks
whether the same ω and A admit another choice of harmonics 3 to M.

![Points of the map with the number of distinct solutions found at each](../solver/inner_conv/data/miss_branch.svg)

**Verdict (*numerical evidence*).** No second choice was found. At 30 points of the map, edge included, 8160 starts of
Newton's method (M 13, J 44) gave 85 other roots of the truncated equations. None of them is the same root with J 52,
J 60 and M 17: each moves by at least 11% of its harmonics in one of the three. The stored root moves by at most
1.3×10⁻⁴ there. This is a search, not a proof.

**What the search cannot see.** It had 13 harmonics at the center (17 in the check). A second choice does exist: solution
k read over three of its periods, at frequency ω_k/3 (`MISS_BRANCH_THEORY.md`). The ones computed there lie below the
map's frequencies. Those that could reach the map belong to k of 23 and up, and that note expects them to need more than
120 harmonics. The search says nothing about them.

## 1. What could give the same solution again

A is held real and positive, so a symmetry counts only if it keeps A.

| change | A | same solution again? |
|---|---|---|
| φ → −φ with a shift by half a period | kept | yes, every odd harmonic returns to itself |
| φ → −φ alone, or the half-period shift alone | −A | outside the search: A is held positive |
| any other shift of time | complex | outside the search: A is held real |
| time reversal | — | not a symmetry of the equations |

So two different roots at one point are two different solutions of the system.

## 2. The search sees a second root when there is one

`build` compiles the solver with a term added to the equations that keeps the stored root and adds a second one at a
chosen place. The same starts as below, without the other solutions' fields, found it at all 18 pairs of point and place
(149 starts each). The distance is the change of harmonics 3 to M over their size (`data/miss_branch_planted.csv`).

| distance | starts that reach the planted root, of 149 |
|---|---|
| 0.09 to 0.11 | 25 to 69 |
| 0.3 | 36 to 61 |
| 1 | 17 to 37 |
| 2 | 8 to 19 |
| 3 | 1 to 16 |

Control: `plant ... --mutate=noplant` leaves the term out and fails (exit 1).

## 3. The search

At each point (number 0.5 to 5.5, ln size −2.4 to 2.4): random changes of every higher harmonic of size 0.1 to 30 times
itself, the fields of solutions 1 to 9 scaled to this A, sign patterns, and the conjugate (`data/miss_branch.csv`,
`data/miss_branch_roots.csv`).

| starts | back at the stored root | at another root of J 44 | not converged | other roots | that stay |
|---|---|---|---|---|---|
| 8160 | 6672 | 142 | 1346 | 85 | 0 |

- Every start with random changes of size up to 1 returns to the stored root, at all 30 points. At size 3 the worst point
  keeps 70%.
- All 810 starts from other solutions' fields and all 150 sign and conjugate starts return to it.
- The 1346 starts that do not converge say nothing either way.

A does move the field: over A ± 1% harmonic 3 changes by 5% (`acheck`, `data/miss_branch_a.csv`). A second code gives the
same g to 4.9×10⁻¹².

## 4. The zeros near solutions 8, 9 and 10

`zeros` solves g = 0 from numbers 8, 9 and 10 at ln size 0, and counts the turns of the phase of g round 7.5 ≤ number ≤ 10.5,
|ln size| ≤ 0.3. A place is given as number, ln size (`data/miss_zeros_*.csv`).

| J, M | zero from 8 | zero from 9 | zero from 10 | net turns |
|---|---|---|---|---|
| 100, 13 | 8.0095, +0.044 | 9.0072, +0.120 | 9.9742, +0.185 | −3 |
| 140, 13 | 8.0095, +0.044 | 9.0084, +0.121 | 9.9930, +0.186 | −3 |
| 100, 17 | 7.9979, −0.007 | 8.9973, −0.022 | 9.9815, −0.038 | −3 |
| 100, 21 | 8.0003, −0.0004 | 8.9993, +0.002 | 9.9806, +0.003 | −3 |

Each run finds three zeros of the same sense, and the loop turns three times: the net count inside is three. A pair of
zeros of opposite sense would not show in the count.

With more harmonics the zeros close on ln size 0, the solutions' own size: 0.04 to 0.19 off at M 13, 0.007 to 0.038 at
M 17, at most 0.003 at M 21. The number at 10 is the one that J moves: 9.974 at J 100, 9.993 at J 140.

The size of g itself is no measure of convergence. Its normalization depends on J: |g| at J 140 is 38 to 2300 times that at
J 100 (`compare`). The zeros' places are what can be compared.

Control: `zeros ... --mutate=short` ends the loop at number 9.5 and fails (exit 1).

## 5. Turning and backward turning along a line

Near a solution g = E (z₀ + z + c z̄) with z = e^{2πin}, n the number and E smooth. `fit` takes E as a quadratic times an
envelope and reads |c|, the backward part over the turning part. At ln size 0 (`data/miss_line_paper_*.csv`):

| number | J 100, M 13 | J 140, M 13 | J 100, M 17 | formula of section 7 |
|---|---|---|---|---|
| 8 | 0.600 | 0.608 | 0.601 | 0.587 |
| 9 | 0.619 | 0.623 | 0.619 | 0.609 |
| 10 | 0.648 | 0.639 | 0.640 | 0.629 |

At ln size −0.3 and +0.3 the values lie within 0.007 of these. The spread over envelopes of degree 1 to 3 reaches 0.07 at
number 10.

Farther out in size, at ln size +1.8, where g is all but periodic in form (`data/miss_line_late_*.csv`):

| number | J 120, M 13 | J 150, M 13 | J 120, M 21 | formula at this size |
|---|---|---|---|---|
| 9 | 0.630 | 0.634 | 0.630 | 0.614 |
| 10 | 0.651 | 0.650 | 0.652 | 0.633 |
| 11 | 0.672 | 0.673 | 0.670 | 0.651 |

More terms and more harmonics do not move these. They stay 0.016 to 0.023 above the formula taken at the same size
(`data/miss_line_center.csv`). That difference is not explained.

Control: `fit ... --mutate=oneway` fits no backward part and fails (exit 1).

## 8. The sentence for Appendix B

The sentence to replace is "All this holds for one choice of the higher harmonics, followed from point to point. A second
choice for the same period and A is not excluded." (`paper/family/main.tex`, Appendix B, *Zeros of the misfit*). Second
choices exist, so the new sentence has to say which one the count is on. `MISS_BRANCH_THEORY.md` gives that wording.

What this search adds, if wanted beside it:

> At 30 points of the map between numbers 0.5 and 5.5, 8160 starts of Newton's method with 13 harmonics found no second
> choice that stays with more harmonics and more terms.

## 9. Runs and controls

All commands are in the docstrings of `miss_branch.py`, `miss_share.py` and `plot_miss_branch.py`. The states come from
the two raw-data repositories, and the solver is `ladder/`.

`repro` gives three columns of the stored map again: numbers 3.0 and 5.5 digit for digit, number 0.5 to 3.6×10⁻⁷ in g.

Each control below must fail, and does (exit 1):

| command | control | what is broken |
|---|---|---|
| `repro` | `--mutate=conj` | g conjugated |
| `acheck` | `--mutate=dead` | A has no effect |
| `plant` | `--mutate=noplant` | no second root planted |
| `scan` | `--mutate=shift` | the stored root taken 1% off; fails at all 30 points |
| `zeros` | `--mutate=short` | the loop ends before number 10 |
| `fit` | `--mutate=oneway` | no backward part in the fit |
| `center` | `--mutate=half` | the exponent of K halved |
| `plot_miss_branch.py --check` | `--mutate=drop` | a point left out of the picture |
