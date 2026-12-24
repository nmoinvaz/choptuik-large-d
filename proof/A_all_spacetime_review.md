# Is the certified solution a spacetime, and is it the critical one? Review of A_all_spacetime.md (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. In progress, not reviewed.

## Forecast for the mode pilot (committed 2026-12-24 08:06 UTC, before the first run of `solver/inner_conv/mode_pilot.py`)

A perturbation e^{λτ}h(u, θ) of Y satisfies h = K(λ)h, where K(λ) is the derivative K of A_all.md 6 with 2j+1+iμω and 2j+2+iμω
replaced by 2j+1+λ+iμω and 2j+2+λ+iμω. In the gauge c = 1 at the center I expect 1 − K(λ) to be singular at

1. D = ∞: λ = 0, 1 and 2, each within 10⁻⁶ (M = 17, block j ≤ 36, |μ| ≤ 17).
2. D = 1000: λ = 0, 1 and 2.0030045309 (`hp/data/gamma_form_s.csv`), each within 10⁻⁶. Not at the solver's gauge rate 0.99268.
3. det(1 − K) winds 3 times round −0.1 ≤ Re λ ≤ 8, |Im λ| ≤ ω/2, and 0 times round the same strip about Im λ = ω.
4. Controls: with λ left out of B (`--mutate=half`) the zeros move off 1 and λ_phys by more than 10⁻². The time shift tested with
   2T + ω∂_θ in place of 2T + 1 + ω∂_θ (`--mutate=center`) is not a mode.
