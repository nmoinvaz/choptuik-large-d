# The near part K(ω, ℓ) at D = ∞ (#1326)

## Expectation, written 2027-01-02 03:45 UTC, before any number of this note was computed

*Seen before this was written:* the table of `lowk` (its tip 2c576a0c2), its own statement of the trend with ℓ, and the
hint that ln|K| at ω 4.5356 levels off at large ℓ. So this is no blind forecast of that trend. What was not seen: the
transfer below as a number, and any reading with a complex saddle.

**What K can depend on.** Near S = −S₀ put S = −S₀ + S₀Y/ω. The leading problem in Y holds one number, b = e^(−ℓ). The
lengths there are (t/ω)√(2S₀Y/ω), so a perturbation born at Y of order 1 has a displacement t S₀^(1/2) ω^(−3/2) F, with
F a function of ℓ alone. Carried to S = 0 along the exact center, and divided by the far part's jump as
`ladder_law_tail.jump` writes it, this gives

|K| = (π/2) ω √(8B) S₀⁻¹ e^(2BS₀) T(k) F(ℓ),   ℓ = ln(2ω/artanh k), T the order-one factor from −S₀ to 0.

- So K is a function of ω **and** of the shape. Nothing makes it a function of ω alone.
- √B is √k up to a logarithm. At held ω it gives −1/2 for each unit of ℓ. S₀⁻¹ gives +2/ln(8/k), about +0.35. T and F
  add logarithms, and F can also hold a power e^(cℓ), because the curve has two lengths near −S₀ whose ratio is
  e^(ℓ/2). **The slope in ℓ at one ω is not fixed by this count.**
- What is fixed is the change with ω at one ℓ, and with it the mixed derivative: ∂_ℓ ln|K| at one ω less the same at
  another ω is known without F. *Expected sign:* the slope in ℓ falls when ω rises.

**Is the trend of `lowk` real?** K is what is left of g when the far part, the size condition and A(S) are taken off. The
balance at a solution uses the same size condition, so a k-dependent term that is missing there belongs to K by
definition. The only thing that can make the trend false is an error in the step to S → 0. Its sign is a drift with S
within one solve.

**The test.** The readings take the swing P(S, θ) and A at the real S where the integral over S peaks. The integral's
saddle is complex, because the jump carries S^(∓iω). With the saddle, the swing P and A taken at complex S:
1. the wave of period π/ω in ln S inside one solve must fall from about 0.1 to below 0.02 (my probability 0.75);
2. the drift of 0.18 to 0.33 per unit of ln S must fall below 0.05 (0.6);
3. if the trend with ℓ is real, the readings then still rise with ℓ at ω 3 to 4.54 by 0.08 or more from 5.3 to 5.9
   (0.7);
4. the backward part of the tangent readings at solutions (0.07 to 0.32 of the forward part) must fall to below 0.05,
   and the readings in l and in n must meet within 0.05 (0.6).

It is refuted that the saddle is the missing step if 1 fails.
