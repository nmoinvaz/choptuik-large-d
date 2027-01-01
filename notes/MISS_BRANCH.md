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
