# SECOND_EXISTENCE_D4: what a proof that solution 2 exists at D = 4 would take (#1326)

Written by Claude under Nathan Moinvaziri's direction.

## 1. The four roads

What is known. Solution 1 at D = 4 has two independent computer-assisted proofs: Reiterer and Trubowitz (RT,
arXiv:1203.3766) and Hernanz (technical report, 22 December 2026, unrefereed). Gonçalves (preprint, 23 December 2026)
repeats RT's proof at D = 5. Solution 2 has none at any D below 100.

| Road | What has to be bounded | Cost for solution 1 |
|---|---|---|
| **Series in both variables** (RT): Fourier × Chebyshev coefficients in a weighted ℓ¹ norm, weights (65/64)^m (5/4)^n | the residual L₃ of the stored solution; an approximate inverse of a 654,375 × 654,375 matrix, its defect ≤ 2⁻¹⁶ and its norm L₆ = 258; the columns outside that block, at most L₄ = 5/8 < 1; the same for the constraints | "a few thousand CPU hours" (RT); 8,706 CPU hours at D = 5 (Gonçalves), 5,309 of them for the inverse |
| **The same on a collocation grid** (our [EXISTENCE_LOW_D.md](EXISTENCE_LOW_D.md)) | Y, Z, C of a dense block | does not close at any block that fits in 24 GB: Z = 3.5 to 5.5 |
| **Flow on light rays** (Hernanz): data on outgoing rays evolve by ∂_σ x = ∂_s((1 − s)x) + N(x), an echoing solution is x(σ + T) = J x(σ); 35 shooting groups and a Newton-Kantorovich test | the defect ε of the stored orbit; the inverse S of the shooting matrix; the change K₂ of its derivative; Z₁, what the reduction to degree k₁ leaves out; 4 S² K₂ ε ≤ 1 and Z₁ < 1 | about 9 processor hours on a laptop |
| **Our certificates of large D** ([A_all.md](../proof/A_all.md)): one power series in s, all harmonics at once | Z, C of the series' coefficient space | 7 to 90 minutes each, but the series does not reach D = 4 ([A_all_spacetime.md](../proof/A_all_spacetime.md) 3); lowest D certified: 100 |

**The last road is out** before any computation: its series has to converge up to the light cone and does not at low D.

**Why solution 2 is harder, road by road.**

- *Series in both variables.* The fields are larger and need more harmonics (96 points in time against 48 for the stored
  states). The tail outside the block falls like 1/m and 1/n and is multiplied by the norm L₁ of the solution's fields,
  so the block must grow with L₁ in both directions, and the cost of a column with the block.
- *Flow on light rays.* The period is not the trouble. In the time σ = −ln(−u) of this road, u the coordinate that is
  regular on the past light cone, half an echo lasts T = 2πμ. That is 1.0575 for solution 1 and 1.3045 for solution 2,
  23 % longer and not 2.23 times. The trouble is growth. The three growing modes enter S. Above all, the proof bounds
  what the reduction to polynomials leaves out by a positive comparison flow (Hernanz calls it the majorant), which
  grows by e^29 per half echo for solution 1, against a true growth of about 10³. The fields of solution 2 are 1.5 to 2
  times larger (at the center max \|Ψ\| is 3.69 against 2.48 and max \|W\| 4.61 against 2.25), and the exponent of that
  flow grows with them.

### Forecast, written before any of section 2 was computed (2027-01-01 03:33 UTC)

| quantity | solution 1 | forecast for solution 2 |
|---|---|---|
| decay of the orbit's Chebyshev coefficients, per degree | 0.49 (ours) | 0.25 to 0.35 |
| largest multiplier over half an echo | 100.15 (published) | about 4×10⁴, from the rates at D = 4.13 |
| S, measured on polynomials | 3.2×10³ (ours) | 10⁵ to 10⁷ |
| K₂, measured | 7.5 (ours) | 50 to 500 |
| ln of the majorant's growth, general data | 29.0 (published) | 70 to 90 |
| the same, data concentrated at the edge of the ellipse | 10 (published) | 25 to 35 |
| degree k₁ of the reduction / degree n_c of the matrices | 300 / 400 (published) | 500 to 700 / 800 to 900 |
| cost of the flow road | 9 h (published) | 100 to 300 h in double precision, ten times more if double precision fails |
| cost of the series road | 2,000 to 8,700 h (published) | above 10⁵ h |
| verdict | | go by the flow road, 70 % |
