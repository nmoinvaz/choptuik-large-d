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

Pending.

## 3. The probe

Pending.
