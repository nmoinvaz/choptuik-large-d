# The limit curve of the echoing periods, a second derivation (#1326)

**Verdict.** Δ√n = F(k/n)(1 + O(k^(-1/2))) with one curve F, from two conditions on the center's disturbance
(*formal*; the center's curve and the half-turn rule are *assumed*). F has its minimum 17.58 near x = 0.24,
F√x → 4.564 for x → 0 and F − 16x → 4 for x → ∞, with one solution for each x. A program written without sight of the
other one agrees with it to 1.3×10⁻⁵ in F at 20 values (CSV rounding). The next order g(x) is **not derived**: the
size shift gives 16% to 36% of the observed g, and the rest needs the angle dependence of the center.

Code: `solver/inner_conv/limit_second.py` (`check`, `table`, `point`, `g`, `data`); data: `data/limit_second*.csv`.

## 1. Derivation from the equations of series_state_check.py

With u = ξ², e = 1/n, T = u∂_u, ω = 2π/Δ and n = ω²/(2m), so that m = 2π²/F² is of order 1.

- **(a) What survives.** The center has Y ~ ω, Z ~ ω², E ~ ω², c ~ 1, u = 2S/ω², and T, ∂_θ ~ 1. A disturbance
  e^(−Λ) has T ~ ω², ∂_θ ~ ω. The "1" and "2" in (2T+1+ωL), (2T+2+ωL) are removed by y = ξY, σ = uZ.

| term | on the center | on the disturbance |
|---|---|---|
| e(2T+1) in the first equation | 1/n, dropped | e·2T ~ 2m: **kept**, the factor 1 − 2eup |
| e·uZ² in P, e₁(2T+2) and e₁uE(P−E) in E | 1/n, dropped | δE gets 1/(1−2eup), enters δc |
| 2Tc = c·uE, δc, δE, ∂_θc | in c | 1/ω of the exponent: amplitude only |
| the removed "1" and "2", and e·1 | 0 and 1/n | 1/ω² |

  So the center is that of D = ∞ to relative size 1/n. Its curve is taken from LADDER_LAW step 1 (*assumed*):
  $`C^2(S)=\tfrac{2}{\pi^2B}K\!\left(-\tfrac1{e^{4B(S+S_0)}-1}\right)^2`$, S = ω²u/2, C(0) = 1, one number b₀ = 2BS₀.
- **(b) Exponent.** The second-order equation is exact: B A Y = (1+e(2T+1))(2c(cY)_u + c·uE·Z), A = 2T+1+ωL, B = A+1.
  For p = ∂_uΛ, q = ∂_θΛ and s = 2up + ωq it gives s² = −2c²p(1 − 2eup). With p = Λ′(u) and ∮q dθ = 0:

```math
\Lambda'=-\frac{\langle c\rangle^2}{2u\,(u-e\langle c\rangle^2)},\qquad
-d\Lambda=\omega^2\,\frac{C^2\,dS}{4S\,(S-mC^2)},\qquad \omega q=\frac{\langle c\rangle(\langle c\rangle-c)}{u-u_*}.
```

  At e = 0 this is w₀′ = −C²/(4S²) of step 2 with C = ⟨c⟩ (*checked*, below). *Formal* expansion: the 1/ω terms are
  amplitudes, except the ν term and ⟨p̃(c−⟨c⟩)⟩ (section 4).
- **(c) Singular points.** Residues of −dΛ/dS in units of ω², and what the half turn above each adds:

| point | residue | half turn above it adds to the phase, to the size |
|---|---|---|
| center S = 0 (u^(−n/2)) | −1/(4m) | +πn/2, nothing |
| light cone S* = mC(S*)² ((u−u*)^(n/2)) | 1/(4m(1−mC²′(S*))) | −πn/(2(1−mC²′)), nothing |
| zigzag S = −S₀ | none: the source 𝒦, C² → 0; more zigzags at −S₀ + iπj/(2B) | starts the path, below them |
| S → ∞ | none: Λ′ ~ −C∞²/(2u²) | where the tail's disturbance starts |

- **(d) Conditions.** Smooth at the center and across the cone: the tail's and the zigzag's disturbances cancel.
  With I = ∫ C²/(4S(S−mC²)) dS from −S₀ to ∞ along a path above both poles (Cauchy: any such path):

```math
\mathrm{Re}\,I=0,\qquad x=\frac kn=-\frac m\pi\,\mathrm{Im}\,I=\frac m4\,\frac{(C^2)'(S_*)}{1-m\,(C^2)'(S_*)},\qquad F=\frac{2\pi}{\sqrt{2m}}.
```

  For m → 0 the cone joins the center, Re I = 0 is Re E(k) = 0 and x = (m/4)(C²)′(0) is πL₂ = 2πk of step 5. The program
  gives shape number 0.0275233 and ω² growing by 8/(C²)′(0) = 1.89506 per solution (LADDER_LAW: 0.02752, 1.895).
  The ν = 1 term iνω ln(u−u*) and the Gamma factors are O(ω) and left out. *Proved:* the algebra of (b) (`check`: the
  exact tail ODE, hypergeometric, leaves a residual ∝ 1/ω). *Formal:* (b), (d), the tail. *Assumed:* the center's curve;
  half turns above both poles; the phase 2πk.
- **Half turns.** Above the center and below the cone gives x = ¼(1 + 1/(1−mC²′)) ≥ ½, with no solution for the solved
  k ≤ 11 at D = 40. Both below gives x < 0. Only both above joins the n = ∞ law. This is *plausible* and fits the data,
  not proved: for angle-dependent c the cone is smeared, and the exponent uses its mean. The phase is 2πk up to O(ω).

## 2. The curve

| x | 0.005 | 0.0199 | 0.0792 | 0.158 | 0.223 | 0.315 | 0.629 | 1.256 | 2.506 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|
| F | 65.670 | 34.596 | 20.760 | 18.036 | 17.593 | 17.801 | 20.624 | 28.394 | 45.890 | 84.166 |
| b₀ | 0.02583 | 0.02144 | 0.01057 | 0.00440 | 0.00222 | 0.00088 | 4.5e-5 | 1.8e-7 | 3.4e-12 | 4.1e-22 |

- **Method.** The contour above the poles (mpmath tanh-sinh, 20 digits, no principal value); m and b₀ by bracketed
  Illinois and a secant in ln(1/b₀). `check` has 7 groups: eikonal against the exact tail ODE, one cone root, the n = ∞
  numbers, path height, Im I against the two residues (1e-9), 20 against 35 digits, both ends of the curve.
  `--mutate=below|nocone|shift|pole|eik|wavy` each exit 1.
- **x → 0 by hand.** m = 4x/(C²)′(0), so F√x → π√((C²)′(0)/2) = 4.564, (C²)′(0) = 4.2214. Table: 4.644 at x = 0.005.
- **x → ∞ by hand.** b₀ → 0 and C² ≈ (2y/π²)L², L = ln(4/(By)), y = S+S₀. The cone S* = mC² gives m = π²(1−r)/(2L²)
  with r = S₀/y*, and 1 − mC²′ = r + (2/L)(1−r), so x = L/8 − 1/4 and F = 2L = 16x + 4. Table: F − 16x − 4 = 0.166 at
  x = 5. The slope 16 is the constant that EVEN_SPACING section 6 leaves open; the solved steps are 15.3 to 15.9.
- **One solution or several.** For each b₀ < 0.02752 Re I has exactly one zero in m (scan m = 0.005 to 30 at five b₀),
  and none above. x(b₀) rises as b₀ falls, so x ↦ (b₀, m) is one to one. m(x) rises to 0.0638 and falls: one minimum.
- **Solved periods.** Three terms in k^(-1/2) fitted to k = 5..11 miss F by −0.1% (x = 0.02), 1.5% (0.1), 2.3% (0.2) and
  3.2% (0.5) (`data`): the size of the next order at k ≤ 11.

## 3. The other curve (`limit_curve.py`, opened after the table was committed in 4a024d97a)

At 20 values of x from 0.0055 to 4.8 the curves differ by at most 1.3×10⁻⁵ in F, at x = 0.00548, and by 4×10⁻⁶ or less
elsewhere. That one is the rounding of their x to 8 decimals (2.3×10⁻⁹ times |dF/dx| = 5.7×10³), not a discrepancy.
**One discrepancy, settled since,** outside my range, at ν = 3×10⁻⁴ (x = 1.6×10⁻⁴): their shape number is 0.0274660,
mine 0.0274678 (contour and residues agree to 14 digits), so x differs by 2.9×10⁻⁵ relative, and F at that x by about
5×10⁻³. Cause: their principal values are symmetrized Gauss-Legendre pairs in ln θ; with the poles within ν of each
other the sums lose digits, and their size integral at my root depends on the node count (−1.3e-5, −5e-5, −2e-4 for 20,
40, 80 nodes; at ν = 0.003 and up it does not). I did not change my program. Their program now takes the principal value
on a semicircle about each pole and gives 0.02746777, this one's value (`limit_curve.py pvcheck`). **Shared:** the
center's curve (the same K² form), C(0) = 1, the tail's size and phase from step 5 with nothing added at finite n, the
two poles, size by principal value, both poles passed above, F = 2π/√ν. **Not shared:** the disturbance equation (mine
from Y, Z; theirs f_s + (2s/n)f_ss = f_ll), the quadrature, the root finding. The two agree on the algebra, not on the
assumptions.

## 4. The next order

Forecast, written before g was computed (`forecast.md` of the task folder): at O(1/ω) the conditions are
Re I = −π/(2ω) and x = x₀ − (m/(πω))(ln ω + c(x)), ω = √(2mn). `limit_second.py g` solves them: Δ√n = F(1 + g/√k) with
g = g_s(x) + g_p(x)(ln ω + c). `data` scores them; slopes are of g against ln k over k = 5..11:

| x | 0.005 | 0.02 | 0.1 | 0.2 | 0.3 | 0.5 |
|---|---|---|---|---|---|---|
| g_s | −0.348 | −0.328 | −0.247 | −0.183 | −0.141 | −0.090 |
| g_p/2, forecast slope | −0.052 | −0.0445 | −0.0186 | −0.0034 | +0.0038 | +0.0093 |
| observed slope | −0.090 | −0.090 | −0.0425 | 0.0000 | +0.032 | +0.080 |
| observed g(k = 11) | −0.954 | −0.925 | −0.797 | −0.707 | −0.649 | −0.572 |

- **Passed:** the sign of the ln k slope follows F′ and vanishes at the minimum; g_s < 0 and grows for x → 0.
- **Failed:** the size of the slope (1.7 to 8.5 times the forecast; the slope over k = 5..11 also holds the k^(-1/2)
  part), and at D = ∞ the slope is −0.0169 against −0.052 (solutions 12 to 100; rms 0.0026 with the log term, 0.0325
  without).
- **Not derivable here:** c(x), and ⟨p̃(c−⟨c⟩)⟩, which is O(ω) like the ν term and needs c(S, θ) on the exact curve (not
  worked out). g_s alone is 36% of g(11) at x = 0.005, 26% at 0.2 and 16% at 0.5. No number was fitted to the periods
  here; g₀ = −0.980 of the D = ∞ fit is a fit and no forecast.

## Formal and open

*Formal:* the eikonal, the two conditions, the Gamma factors at finite n (copied from n = ∞, size e^(−πω/2) in both)
and the first correction. *Open:* the center's curve as the limit of the true center; the half turns for an
angle-dependent cone; the O(ω) terms; complex solutions of the two conditions; the inner layer of width 1/ω.
