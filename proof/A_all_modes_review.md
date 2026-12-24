# Review of A_all_modes: the count of growing modes at D = ∞ (#361)

**Draft.** Reviewed: [A_all_modes.md](A_all_modes.md) sections 1 to 4 and `solver/inner_conv/mode_cert.py` at 37f3c5e75.
Not yet done: the probe, its controls, the findings.

## Verdict

Not yet given.

## 1. The paper argument

The operator was derived from the equations of [A_all.md](A_all.md) section 1 before `mode_cert.py` was opened.

| item | verdict |
|---|---|
| K(λ) of section 1 | right |
| the strip \|Im λ\| ≤ ω with odd harmonics holds every mode once, even ones included | right |
| modes 0 and 1 are exact (h = ∂θY, and h = cZ) | right |
| Lemma 1 (homotopy, no commuting, compactness, analyticity, multiplicities) | right; see 1.1 |
| the version with the center's operator (end of section 4) | right; see 1.2 |
| mirror argument, real axis included | right |
| top edge at a float height instead of ω | right, not written; see 1.3 |
| bound to the right, every p ≥ 1 and complex λ | right |
| bordered inverse, both Schur formulas | right |
| r_Z, r_Y, the error of s as \|Y(t)\| r_Z | right |
| inverse of s by its series, error terms, a zero of det F₀ cannot pass | right |
| high harmonics and powers at complex λ, 1/(2x) + (1 + max(0, −σ))/x², the shift by one harmonic, ĥ | right |
| paths back into the block, weighted by χ(m) − χ(m+2) | right |
| phase: branch, traces k ≤ 6, the rest, ∫tr(s̄⁻¹s̄′), trace bound of the error of s | right |

1.1. Lemma 1 asks that every column has norm below 1. With infinitely many columns it needs a uniform bound below 1.
The program's class bounds give one. Proposed: "every column of 1 − X′(1 − K(λ)) has norm at most some θ < 1".

1.2. The matrix whose determinant is followed is not PK̄P. It is the block of the center's operator on the finite box,
without the paths that leave the box and come back. The homotopy still holds, because those paths are bounded by the
triangle inequality with the rest of the column. Proposed: say "the box block of the center's operator".

1.3. The top edge is run at the float nearest ω, not at ω. Every piece of the top edge certifies invertibility on a disc
of radius r, far larger than the rounding of ω. So no singular point lies between the two heights. The note should say
so.

## 2. The code

`mode_cert.py` at 37f3c5e75. u is the unit roundoff, g4(k) = 4.04 (k + 4) u. "Fine" means that the quantity bounds what
it must and that its rounding is covered as stated.

| quantity | what it must bound | float64 rounding and its cover | verdict |
|---|---|---|---|
| `Fields`: f, e, n | fields of the center, float error, norms | error from `floats()`; norms times 1 + 1e-12 | fine |
| R, dw, dY | distance of the center from the zero | R + 1e-25; dw adds \|w − float(w)\| | fine |
| dc, dW, dZ, dG | change of c, cY, Z, cZ within R | times 1 + 1e-9, plus 1e-300 | fine |
| `kap` | relative change of A and B with ω | larger of 3/(2ω) and 1/0.7 | fine |
| `defect` | change of K without the outer A | times 1.01 | fine |
| `Tail` | sum of profile convolutions beyond a shift | times 1 + 1e-9, plus 1e-30; negative shift gives inf | fine |
| `far`, `farj`, `first`, `onec`, `tY`, `home` | the path classes of A_all.md 3 | inside `Tail` | fine |
| `toep` | product with a field, rows minus columns in harmonic | exact copies of the floats | fine, no transposition |
| k, R0, low, C and the moduli | I(Yh), G I(Yh), W I(Yh) + ch, c | `round` = g4 of the three inner sizes + 4e-14, on the moduli | fine |
| M2, Lm, N1, jc, mc | box, columns j ≤ J + 1 and \|μ\| ≤ M2 | none | fine |
| `times_c` | C diag(v) low in chunks of 8 powers | inside `eta` | fine |
| `left` | sums of moduli over the paths of order m | enters through `dlt`, `zo` with 1.01 to spare | fine |
| sg, ĥ, a, b, qa, qb, q | factors on the whole disc | `eta` | fine; see F5 for the step |
| h(d) | Σ over m > d of (m + 1) q^m | none needed | fine |
| K, F0, X, V, W̃, B̂, X̂ | any choice is valid | not used as bounds | fine |
| col, N0, nb, H, Np, Nm | ‖N(t)‖ on the disc | g (col·\|B̂\| + 1), and `dlt` = rest(D + 1) + eta·rest(0)·1.01 | fine |
| `nu` | column sums of N | times 1 + 1e-9, refused from 0.9 | fine |
| `rz`, `ry`, `eq`, `qc` | residuals of Z and Y, Y(t) P K e | being replaced on the branch | left for the new commit |
| `ec` | error of s by column, \|Y(t)\| r_Z | times 1 + 1e-9, plus 2e-15 k Σ\|Z_m\| r^m | fine |
| `es`, `eps` | s̄⁻¹ (s − s̄) | times 1 + 1e-9, refused above 0.1 | fine |
| x, `sing` | columns of Z s⁻¹ Y P K e | 4e-16 (len W + k + 4) on the moduli | fine |
| `ends`, `derr` | trace term of s − s̄ at both ends, higher powers | 1e-13 on \|W\| | fine, indices checked (3.3) |
| So, Ro, Kc, `zo` | rows outside the block of a column | `eta` times Ro(0) | fine |
| `XX`, `XA` | columns of X′A in the block | times 1 + 1e-9 | see F1 |
| `env`, `lev`, `land` | paths into the block, by landing harmonic | from `XX` | fine |
| `cut`, `back`, `err` | paths out of the box, and back; the center's error | tails as above | fine |
| `total` | each column of j ≤ J + 1, \|μ\| ≤ M2 | zo times 1 + 1e-9, reg + sing times 1 + 1e-9 | fine |
| `high` | every column with j ≥ J + 2 | scalar, rounding far below its slack | fine |
| `beyond`, `wide` | every column with \|μ\| ≥ M2 + 2, any split z | the same | fine |
| Traces, v3, t3, `nuc` | log det(1 − N), k ≤ 6 and the rest | `nuc` = Σ dlt + g Σ(col·\|B̂\| + 1); 1e-6 per end | fine |
| `inverse_series`: W, rest | s̄ W = 1 + rest on \|x\| ≤ 1 | 400-bit balls; rest refused from 1e-3 | fine |
| `inverse_series`: log, error | integral of tr(s̄⁻¹ s̄′) | ball radius twice, plus 1e-12 | fine |
| `right` (method and command) | ‖K‖ for Re λ ≥ R | stops at 0.99, not 1 | fine |
| `join` | that the pieces are the contour | 1e-12 on shared coordinates, 1e-9 on ends | see F2 |

The seams were checked: the columns j = J + 1 are computed one by one and j ≥ J + 2 are in `high`; \|μ\| ≤ M2 (M2 is
odd) are computed one by one and \|μ\| ≥ M2 + 2 are in `wide`. Both signs of μ are columns. No bound of a column is taken
at the middle of the piece and used on the disc: a, b enter through the Taylor orders with r qa, r qb, and every scalar
bound uses σ = Re l − r and ĥ.

## 3. The probe

Pending.
