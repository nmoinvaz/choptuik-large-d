# Review of the relation for the length of a rest (#1326)

Notation as in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md), [REST_WAVE.md](REST_WAVE.md) and
[PERIOD_CLOSURE.md](PERIOD_CLOSURE.md).

## Own derivation of the tails' part, written 2027-01-02 04:42 UTC before the reviewed note was opened

*Known before:* the claim as it was sent to me (the power, Θ = 2.377 and the form of the relation). Not known: the steps.
*Formal, by hand.*

1. Let a = w₀/2, d = nh/2, U = 𝒯 − X, V = 𝒯 + X. The light cone of a rest is V = 0. The line of the next reversal is at
   χ₁ = (Ue^(−a) + Ve^a)/2 − d.
2. The exact reversal has y = n²/(n + sech²χ) − n + 1, so δy = −4e^(−2 abs(χ)) far from it.
3. In Ψ = ± r^(n/2) δy the growing tail is −4e^(−2d) exp(αU + βV), α = e^(−a) − √n/4, β = e^a + √n/4. It obeys the wave
   equation, 4αβ = 2 − n/4.
4. The solution repeats: Ψ of the boosted point is −e^(−d) Ψ. So the reversal k places later adds
   (−e^(−d))^k · (−4e^(−2d)) Θ_k exp(αUe^(−kw₀) + βVe^(kw₀)).
5. Θ_k is the product over the k lines between. A wave e^(κχ) passes one with the factor
   Γ(1+κ)Γ(κ)/Γ(½+κ)² · (κ − 3/2)/(κ + 3/2). Line m has κ_m = αe^(−(2m−1)a) + βe^((2m−1)a), at D 4: 4.5, 16.5, 61.5, …
6. Each term is smooth at V = 0. The sum is not. Its part that is not smooth is, by the Mellin transform,
   −(4Θ/w₀) e^(−2d) Σ_q Γ(−λ_q) (β abs(V))^(λ_q), λ_q = (d + iπ(2q + 1))/w₀, Θ = 1/Π over all m of the factor.

| D | 3.5 | 4 | 4.5 | 5 | 6 |
|---|---|---|---|---|---|
| Θ | 2.0273 | 2.3773 | 2.7327 | 3.0936 | 3.8319 |

Checks: the factor of step 5 against an integration of the master equation, 6 digits at four κ. The sum of step 4 against
step 6 at the periods of solutions 3 and 4, 5 digits.

*What the steps assume:* the reversals are exact and their potentials add; the tails are linear perturbations.
