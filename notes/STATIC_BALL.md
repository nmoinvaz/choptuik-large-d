# The static ball as the core of the plateau (#1326)

**Verdict.** The idea is refuted at step 2. The core of an echoing solution during a plateau does look like a static
ball with a regular center, to 2 to 8%. But its size is not fixed: it shrinks like the light cone,
$`r_c \propto e^{-\tau}`$, by 15 to 26% across the middle third of the plateau (the test allowed 5%). The cone never
catches the ball. The ball ends when the center's $`d\phi/dt`$ passes through zero, and then its size runs to infinity.
Steps 3 to 5 were not run: they need a ball of fixed size. Status: the ball is *checked symbolically*; the comparison
with the solutions is *numerical evidence*.

## 1. The ball (derived, checked)

Polar-areal metric $`-\alpha^2dt^2+a^2dr^2+r^2d\Omega_n^2`$, $`\phi=\omega t`$, so $`\Phi=\phi_{,r}=0`$ and
$`\Pi=(a/\alpha)\phi_{,t}=\omega a/\alpha`$. $`R_{ab}=2n\,\partial_a\phi\,\partial_b\phi`$ gives
$`R_{rr}=R_{\theta\theta}=0`$ and $`R_{tt}=2n\omega^2`$. With $`s=r\,\Pi(0)`$, $`\psi=\Pi/\Pi(0)`$, and the gauge
$`\alpha(0)=1`$ (so $`c=\alpha/a=1/\psi`$):

```math
s\,\frac{a_s}{a}=s^2\psi^2+\tfrac{n-1}{2}(1-a^2),\qquad s\,\frac{\psi_s}{\psi}=-(n-1)(a^2-1),\qquad a(0)=\psi(0)=1 .
```

One free number, $`r_c=1/\Pi(0)`$. Near the center $`a=1+s^2/(n+1)`$, $`\psi=1-\tfrac{n-1}{n+1}s^2`$.

| Check | Result | Command |
|---|---|---|
| Ricci formulas of the metric against the Christoffel symbols, n = 2, 3 | pass | `static_ball.py derive` |
| the system satisfies $`R_{tt},R_{rr},R_{\theta\theta}`$ equations, n symbolic | pass | same |
| the cone $`a^2=n/(n-1)`$, $`s\psi=1/\sqrt2`$ is its fixed point | pass | same |
| linearization at the cone: $`\mu^2+n\mu+2n=0`$, the Λ = 0 relation of EVEN_SPACING.md | pass | same |
| integration, n = 1.5 to 11: tends to the cone; deviation fits the two modes $`s^\mu`$ to 0.01 to 0.3% (rms) | pass | `static_ball.py ball` |

The deviation goes like $`s^{-n/2\pm i\sqrt{2n-n^2/4}}`$ for D < 10 and like two real powers above ($`s^{-4}(A+B\ln s)`$
at n = 8). Planted errors, each exits 1: `derive --mutate=ricci|rate`, `ball --mutate=exponent`.

## 2. Is the ball there? (numerical)

States read: `s3_D8.5`, `s4_D8.5` (center series, conv_v.py's variables), `s5_D9.5`, `s5_D10` (log_colloc npz). Each
period is within 1e-6 of `solutions_all_D.csv`. In the gauge c(0) = 1, t is the center's proper time,
$`\Pi(0)=e^\tau Y(0,\theta)/(2\sqrt n)`$, $`s=\sqrt u\,|Y(0)|/2`$, and $`x_c=r_ce^{\tau}=2\sqrt n/|Y(0)|`$. The cone
($`\omega x_h'=x_h-c`$) is at $`x_h`$ = 2.6 to 5.7, so u = 1 to 4. The evaluator is checked by the Y and Z equations at
points (3e-5 for the text states), the cone equation (1e-13 text, 4e-8 npz) and the least d on the cone against
`plateau.csv` (2e-4). `ball_slice.py check RAW/I1326-lowd-mm5/series/s3/states/s3_D8.5_M41_J1100.txt.gz 8.5 3`, with
`RAW` a clone of choptuik-large-d-raw; `--mutate=omega|cone` each exit 1.

**Forecast, written before the run** (`forecast.md`): refuted; r_c changes by more than 30%; the profile misses by more
than 2%. **Window:** the plateau is the stretch with d < 0.1 on the cone; its middle third in τ. **Pass:** every profile
within 2% over $`0.02\le s\le\min(5,s_{cone})`$ and r_c within 5%. Compared: $`\psi=\Pi/\Pi(0)`$, the mass function
$`h=1-1/a^2`$, $`\phi_{,t}/\phi_{,t}(0)=c\psi`$ (1 for the ball) and $`\Phi/\Pi`$ (0 for the ball). Worst over the
window:

| Solution, D | least d | middle third, in τ | r_c change | ε_ψ | ε_h | ε_φt | Φ/Π | 1 + d ln Y(0)/dτ | control ε_h |
|---|---|---|---|---|---|---|---|---|---|
| 3, 8.5 | 0.0476 | 0.177 | −14.8% | 5.8% | 7.7% | 6.2% | 4.6% | 0.90 | 172 |
| 4, 8.5 | 0.0176 | 0.255 | −20.8% | 3.2% | 4.8% | 3.6% | 4.8% | 0.91 | 20 |
| 5, 9.5 | 0.0147 | 0.322 | −25.7% | 2.2% | 4.1% | 3.1% | 4.2% | 0.92 | 15 |
| 5, 10 | 0.0196 | 0.277 | −22.5% | 2.2% | 3.9% | 2.9% | 3.9% | 0.92 | 25 |

None passes. The control (middle third of the stretch with d > 0.5, where Y(0) crosses zero) misses by 1500% to 17000%
in ε_h, so the comparison can fail. Planted balls through the same code (`ball_slice.py selftest`): a ball of fixed r_c
passes (ε 6e-15), one with $`Y(0)`$ constant (r_c ∝ e^{−τ}, −15.7%) and one with the mass function of n + 2 fail;
`--mutate=planted` exits 1.

**What the solutions do.** Y(0) is flat (4.9 to 5.7) through the plateau, so $`x_c`$ stays at 1.00 to 1.07 and
$`r_c\propto e^{-\tau}`$. $`\kappa=1+d\ln Y(0)/d\tau`$ is 0.90 to 0.92, 0 for a ball of fixed r_c and 1 for r_c ∝
e^{−τ}. The ball shrinks at the speed of light, $`dr_c/dt=-x_c\approx-1`$, and keeps the same ratio
$`r_c/r_{cone}=x_c/x_h`$ (0.2 to 0.3) to the cone: $`s_{cone}`$ stays above 3.0 (3.5 to 3.8 for solutions 4 and 5). The
plateau ends when Y(0) crosses zero: $`x_c`$ grows to 16 and $`s_{cone}`$ falls to 0.3. So the last part of the idea (a
ball with the opposite sign of ω forms) matches, the first part (fixed size, cone reaches it) does not. The errors fall
with k (ε_h 7.7%, 4.8%, 4.1%, 3.9%) but not toward 0 within these four. At the center the mass function agrees with the
ball at order $`s^2`$ whether or not the solution is static ($`E_0=Y_0^2/(2(1+2e_1))`$), so the mismatch is at order
$`s^4`$.

## 3. Prior work

| Source | Read | Has | Does not have |
|---|---|---|---|
| Franzin, Smolić, arXiv:2101.05816, Sec. 3, App. B (ar5iv) | the passages on IIb | "Wyman IIb": the power series at r = 0 of the time-linear scalar, in D dimensions (B.7), and a numerical solution from IIb to IIa with damped oscillation (3.8) | the ball's one-parameter family in the variables here, an echoing solution |
| Faraoni, Jose, Leblanc, arXiv:2110.11289 | search summary only | the time-linear Wyman solution and its cosmological-constant extension | not read; no claim from it |
| Banijamali, Fazlpour, Faraoni; arXiv:0903.1185 | abstract | Wyman's non-static family, singular center for the exact solution | regular-center ball |

The series agrees with theirs at leading order for n = 2: $`\ln\alpha=\tfrac23 s^2`$ against $`\nu/2=4\pi\gamma^2r^2/3`$
with $`s^2=2\pi\gamma^2r^2`$ from the normalizations ($`R_{ab}=2n\partial\phi\partial\phi`$ against $`8\pi`$). The ball
is not claimed to be new.

## 4. Not done, open

- Steps 3 to 5 (count of zeros, the ball's spectrum, the step formula): not run, since step 2 refutes the premise.
- A ball whose size follows $`e^{-\tau}`$ is the self-similar scale itself and adds no length. What fixes the step is
  still open.
- Whether the 2 to 8% mismatch is the first correction in a small parameter (it falls with k) is not tested; four
  solutions only.
- Solution 3 at D 8.5 is the shortest plateau (d < 0.1 for τ = 0.49); its worse agreement is as forecast.
