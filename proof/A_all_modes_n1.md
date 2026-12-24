# A_all_modes_n1: how large is "every large D" in the count of growing modes (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. No independent review yet. The count at D = ∞
([A_all_modes.md](A_all_modes.md)) is not certified yet, its contour run is going on, so nothing here is *certified*.
Code: `solver/inner_conv/mode_n1.py`, the numbers: [mode_n1.csv](../solver/inner_conv/data/mode_n1.csv). Status words as
in [AGENTS.md](../AGENTS.md).

## 1. Verdict

⟦VERDICT⟧

## 2. The operator at e = 1/n

For e = 1/n > 0 the perturbation e^{λτ}h of the solution (Y_e, ω_e) of [A_all.md](A_all.md) 6 is a mode exactly when
h = K_e(λ)h, with e₁ = e/(1 − e), I f = ½∫₀^u f and u = ξ²:

```math
K_e h = A\,(G\,Id + c\,\delta Z),\quad \delta Z = B(W\,Id + c\,h),\quad d = H(Y_1h + Z_1\,\delta Z + R_1d),
```

```math
A = \frac{1+e(2j+1)}{2j+1+\lambda+i\mu\omega},\quad B:\ u^{j+1}\mapsto\frac{2(j+1)}{2j+2+\lambda+i\mu\omega}u^j,\quad
H = \frac{1}{1+e_1(2j+2)},
```

with Y₁ = (1 + e₁uE)Y, Z₁ = eu(1 + e₁uE)Z, R₁ = e₁u(P − 2E), W = cY, G = cZ. This is the operator of the docstring of
`mode_pilot.py`. `mode_n1.py form` derives it again: it perturbs the three evolution equations and the gauge equation of
[A_all.md](A_all.md) 1 (in the divergence form of `form_check.py`) by ε e^{λτ}h with ∂_τ → ω∂_θ + λ on the perturbation,
differentiates in ε at 0 with symbolic e and λ, and compares each linearized equation with the differential form of the
docstring. The four residuals and the multipliers of A, B and H on u^j e^{iμθ} are 0 (*checked symbolically*). The
controls leave λ out of the second equation, double the weight of S, put 3 for 2 in the E equation and double the gauge
equation: each exits 1.

## 3. What the perturbation argument gives

⟦THEOREM⟧

## 4. Why norms cannot do much better

⟦KAPPA⟧

## 5. The direct route

⟦DIRECT⟧

## 6. Where the physical mode goes

⟦FIRST⟧

## 7. Commands

⟦COMMANDS⟧
