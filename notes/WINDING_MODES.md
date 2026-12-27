# Echoing solutions whose scalar also grows per echo: the equations and the branch test (#1333)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).
Scripts: `solver/newmath/winding_equations.py` (section 1), `no_echo_pairs.py` (section 2). No sentence here claims that
a result is new. The question comes from Ecker, Ecker, Grumiller and Jechtl (arXiv:2602.10185, Sec. 8.3, "Winding
modes"), as quoted in the issue; their text was not read for this note. The related 2 + 1 cases are Garfinkle
(gr-qc/0008023) and Pretorius and Choptuik (gr-qc/0007008), cited only as the issue cites them.

## 1. Which equations change

A winding solution is $`\phi = \kappa\tau + g(\tau,x)`$ with $`g`$ periodic in $`\tau`$, $`\tau = -\ln(-t)`$, $`x = r/(-t)`$.
Notation as in `no_echo.py`: $`n = D-2`$, $`\hat\phi = \phi/\sqrt{2n}`$ ($`\mathrm{Ric} = d\phi\,d\phi`$), so the echo-free
solutions have $`\hat\phi_\tau = r/\sqrt{2n}`$ in the sign of the code.

### 1.1 The system with the time derivatives put back

Put $`p = \tfrac{x}{c}(\hat\phi_\tau + (x+c)\hat\phi_x)`$, $`m = -\tfrac{x}{c}(\hat\phi_\tau + (x-c)\hat\phi_x)`$ and
$`\eta = (n-1)(a^2-1)`$, for the metric $`ds^2 = -a^2c^2dt^2 + a^2dR^2 + R^2d\Omega_n^2`$ of the echo-free paper
(`paper/echofree`, Appendix A). Then

```math
x(x-c)\,p_x + x\,p_\tau = c\big(\eta p - p + \tfrac n2(p+m)\big), \qquad
x(x+c)\,m_x + x\,m_\tau = c\big(m - \eta m - \tfrac n2(p+m)\big),
```
```math
x\,c_x = c\,\eta, \qquad x\,\eta_x = (n-1+\eta)(p^2 + m^2 - \eta).
```

*Checked symbolically* (`winding_equations.py` S0 to S2). The first two are the wave equation
$`\partial_t(R^n\phi_t/c) = \partial_R(R^n c\,\phi_R)`$ and the equality of the mixed derivatives of $`\hat\phi`$, in
$`(\tau,x)`$; the last two are the radial constraints, taken from `paper_review_phys_eqs.py` and the echo-free paper, not
derived again here. With $`y = p-m`$, $`\sigma = \sqrt n(p+m)`$, $`\xi = x/\sqrt n`$ and $`L = x\partial_x + \partial_\tau`$
they are the equations of [A_all.md](../proof/A_all.md) 1 and [CONVERGENT_SERIES.md](CONVERGENT_SERIES.md) 1,

```math
\xi L y = c\sigma + \tfrac cn(\xi\sigma_\xi + (\eta-1)\sigma), \qquad \xi L\sigma = c(\xi y_\xi + (\eta-1)y),
```

with $`\partial_\tau = \omega\partial_\theta`$ there.

What the echo-free programs use is the case with no $`\tau`$ dependence. Then $`p_\tau = m_\tau = 0`$, and $`\eta`$ is no
longer an unknown: the momentum constraint gives $`\eta = q = ((x-c)p^2 + (x+c)m^2)/x`$ (S3, symbolic: the system equals
`no_echo.rhs`, and $`x q_x = (n-1+q)(p^2+m^2-q)`$ holds along it). So **three things change** when $`\tau`$ is put back:

| | echo-free (`no_echo.py`, `no_echo_modes.py`) | echoing, and winding |
|---|---|---|
| $`p`$, $`m`$ | ODEs in $`x`$ | PDEs: $`+\,x p_\tau`$, $`+\,x m_\tau`$ |
| $`\eta`$ | $`= q`$, algebraic | its own radial equation; $`\eta - q`$ is proportional to $`\partial_\tau a^{-2}`$ (`paper_review_phys_eqs.py` (8)) |
| $`\hat\phi_\tau`$ | the constant, a first integral (S4) | a function whose mean over $`\tau`$ is the constant (below) |

### 1.2 Where $`\kappa`$ enters

Only $`d\phi`$ appears in the equations, through $`p`$ and $`m`$: $`\hat\phi_x = (p+m)/(2x)`$ and
$`\hat\phi_\tau = (c(p-m) - x(p+m))/(2x)`$. Nothing else in them contains $`\phi`$. So $`\kappa`$ is **not a parameter of
the equations**, and not an extra equation either. It is a property of a solution of them. The mixed-derivative equation
says that $`\hat\phi_\tau\,d\tau + \hat\phi_x\,dx`$ is closed, so $`\hat\phi`$ exists, and for $`p, m, c`$ periodic in $`\tau`$

```math
\hat\phi(\tau+\Delta, x) - \hat\phi(\tau, x) = \oint \hat\phi_\tau\,d\tau = \hat\kappa\Delta, \qquad
\partial_x \langle\hat\phi_\tau\rangle_\tau = \langle\partial_\tau\hat\phi_x\rangle_\tau = 0,
```

with the same $`\hat\kappa`$ at every $`x`$: the winding per echo. At the center $`c = 1`$ and
$`\hat\phi_\tau = D_0(\theta)/(2\sqrt n)`$, with $`y = D_0(\theta)\,\xi + \dots`$. So

**$`\hat\kappa = D_{0,0}/(2\sqrt n)`$: it is the zero harmonic of the center's datum.** The echoing solutions have
$`D_{0,0} = 0`$ (odd harmonics only). In the echo-free solutions $`\omega`$ is absent and $`D_0`$ is the constant
$`2\sqrt n\,r/\sqrt{2n} = \sqrt2\,r`$, so $`\kappa = r`$ there (in $`\mathrm{Ric} = d\phi\,d\phi`$).

*Checked on series* (`winding_equations.py` N1, N2, a forward solve in $`u = \xi^2`$ from $`D_0(\theta)`$ and $`\omega`$,
$`n = 8`$): the mean of $`\hat\phi_\tau`$ equals $`D_{0,0}/(2\sqrt n)`$ at every order in $`u`$ to $`4\times10^{-18}`$ of the
size of its terms, for $`D_{0,0} = 0.05`$ with the first solution's other center data; with $`\omega = 0`$ and
$`D_{0,0} = \sqrt2 r_1`$ it is $`r_1/\sqrt{2n}`$, and $`c, E, O`$ equal those of `no_echo.center` to $`4.5\times10^{-15}`$.

### 1.3 The symmetry that goes, and the harmonics each unknown needs

The equations are invariant under $`\phi\to-\phi`$, that is $`(p,m)\to(-p,-m)`$ with $`c, \eta`$ unchanged. The echoing
solutions have $`\phi(\tau + \Delta/2) = -\phi(\tau)`$, which gives the harmonics of [A_all.md](../proof/A_all.md) 2: $`y`$
and $`\sigma`$ odd, $`c`$ and $`\eta`$ even. With $`\kappa\ne0`$ this fails, because
$`\phi(\tau + \Delta/2) = \kappa\tau + \kappa\Delta/2 + g(\tau+\Delta/2)`$. What is left is $`\phi\to-\phi`$ alone, which
maps $`\kappa\to-\kappa`$: solutions come in pairs.

| unknown | echoing ($`\kappa = 0`$) | winding |
|---|---|---|
| $`y`$, $`\sigma`$, $`p`$, $`m`$ | odd $`\mu`$ | every $`\mu`$, the zero harmonic included ($`\propto\kappa`$) |
| $`c`$, $`\eta`$ | even $`\mu`$ | every $`\mu`$ |
| $`\hat\phi_\tau`$ | odd $`\mu`$ | every $`\mu`$; mean $`\hat\kappa`$ |

Checked (`winding_equations.py` N2): with $`D_{0,0} = 0.05`$ the series of $`y`$ has even harmonics and those of $`c`$ and
$`\eta`$ have odd ones, from the first order in $`u`$ on; with $`D_{0,0} = 0` they stay at 0.0 exactly.

### 1.4 The count: is $`\kappa`$ isolated or free?

Truncate to harmonics $`|\mu| \le M`$ of the center's datum $`D_0(\theta)`$. The conditions are regularity at the past
light cone, one for each harmonic: $`C_\mu = 0`$, complex for $`\mu \ge 1`$ (the Stokes multiplier $`S_\mu`$ at
$`D = \infty`$; analyticity of the convergent series beyond the cone at finite $`D`$, [A_all.md](../proof/A_all.md) 7) and
real for $`\mu = 0`$. The $`\mu = 0`$ condition is the echo-free one: late coefficients of the static series without a growing
part, the sign that `no_echo.py` bisects. The two shifts: the origin of $`\theta`$ (time translation) removes one real
unknown; the shift of $`\phi`$ by a constant is not an unknown at finite $`D`$, since only $`d\phi`$ appears.

| case | unknowns (real) | conditions (real) |
|---|---|---|
| echo-free, $`\omega`$ absent | $`D_{0,0}`$: 1 | $`C_0`$: 1 |
| echoing, odd $`\mu \le M`$, $`h`$ of them | $`\omega`$; $`2h`$; minus the origin of $`\theta`$: $`2h`$ | $`2h`$ |
| winding | $`\omega`$; $`D_{0,0}`$; $`2M`$; minus the origin of $`\theta`$: $`2M+1`$ | $`C_0`$; $`2M`$: $`2M+1`$ |

Every row is square. So **at a given $`D`$, $`\kappa`$ is isolated**, generically: the winding solutions are a discrete set
at each $`D`$ (as the echo-free $`r_j`$ and the echoing solutions are), in $`\pm\kappa`$ pairs. A free $`\kappa`$ is not
what the count gives. They form curves in the $`(D,\kappa)`$ plane when $`D`$ varies.

*Near an echo-free solution* (periodic part of size $`\epsilon`$ in harmonic 1). Unknowns $`\kappa`$, $`\omega`$, $`\epsilon`$;
conditions $`C_0`$ and $`C_1`$. At $`\epsilon = 0`$ the echo-free solution $`r_j`$ satisfies them all, so
$`C_1 = \epsilon f(\kappa,\omega,D) + O(\epsilon^3)`$, and after dividing by $`\epsilon`$: unknowns $`(\kappa,\omega,\epsilon^2)`$,
conditions $`C_0 = 0`$ (real) and $`f = 0`$ (complex): three against three. At $`\epsilon = 0`$ the first gives
$`\kappa = r_j`$ and the second says that $`F_j(i\omega; D) = 0`$, where $`F_j(\lambda;D)`$ is the late coefficient of
`no_echo_modes.py`: **a mode of $`r_j`$ with $`\mathrm{Re}\,\lambda = 0`$.** That is two real conditions on one unknown
$`\omega`$, so it holds at isolated $`D^*`$ only: a complex pair crossing the imaginary axis. At $`D^*`$ a curve starts, with
$`\epsilon^2 \propto D - D^*`$ and $`\kappa = r_j + O(D-D^*)`$, period $`2\pi/\mathrm{Im}\,\lambda`$.

*Near an echoing solution* ($`\kappa`$ small). Let $`R`$ be the symmetry ($`\phi\to-\phi`$ with $`\tau\to\tau+\Delta/2`$). The
conditions split into the $`R`$-even sector (odd $`\mu`$: $`2h`$ real conditions, which have the echoing solution as an
isolated solution) and the $`R`$-odd sector (even $`\mu \ge 0`$, $`1 + 2\lfloor M/2\rfloor`$ unknowns and as many conditions).
The $`R`$-odd conditions vanish at $`v = 0`$ and are odd in the $`R`$-odd unknowns $`v`$: $`C_{\rm even}(v;D) = L(D)v + O(v^3)`$.
A branch needs $`\det L(D^*) = 0`$, at isolated $`D^*`$, with $`\kappa^2 \propto D - D^*`$: a pitchfork. $`L`$ is the linearization of
the winding conditions at the echoing solution in its $`R`$-odd directions, and $`\omega`$ and the origin of $`\theta`$ are in the
$`R`$-even sector.

*The two agree.* Each end has unknown minus condition 0 at fixed $`D`$. Each trivial branch (the echo-free line $`\epsilon = 0`$, the
echoing line $`\kappa = 0`$) takes a factor out of its conditions, and what is left is a bifurcation equation in
$`(D, \text{amplitude})`$: one equation, so a curve. Both are 1-parameter families in $`D`$, and $`\kappa`$ is isolated at each
$`D`$ on them.

*What would make the count fail.*

- A condition that holds without being imposed. Then $`\kappa`$ is free at fixed $`D`$. A continuous symmetry that moves $`\kappa`$
  would do it; none is known (scale and boost at $`D = \infty`$ and the shift of $`\phi`$ leave $`\kappa`$ alone).
- A singular Jacobian (a fold): $`\kappa(D)`$ turns, and locally two solutions meet. The count is then right but not transversal.
- Resonance at the cone. The non-smooth exponent is $`\nu_\mu = N - 1 - i\mu\omega/(1-Q)`$ with $`Q`$ the mean of $`q`$ at the cone
  (section 2.1); if $`N - 1`$ is a whole number, harmonic $`\mu`$ has a logarithm and its condition is a different one
  (the poles of the echo-free expansion at whole $`N`$, `paper/echofree`).
- The solution not reaching the cone: for the echo-free ones $`0 < Q < 1`$, that is $`\kappa^2 < n`$ at the cone, and an
  apparent horizon before it (found at $`D = 4`$ to 16 beyond the cone, `NEW_MATH.md`) would end the family there.
- The truncation: the count is per harmonic and assumes the conditions of high harmonics are independent and decoupled enough
  for a Newton method (they are, for the echoing solutions: [A_all.md](../proof/A_all.md) 3). Nothing here shows it for
  $`\kappa\ne0`$.

*Status:* the count is an argument (*conjecture*, not proved); the equations are *checked symbolically*, and *checked on
series*; no winding solution is known or excluded by it.

### 1.5 The check

`python3 solver/newmath/winding_equations.py` (exit 0, 12 s; table of what it checks):

| check | what | result |
|---|---|---|
| S0 to S2 | wave and mixed-derivative equations give the system; it equals the divergence form of A_all 1 | symbolic, exact |
| S3, S4 | with no $`\tau`$ dependence and $`\eta = q`$: `no_echo.rhs`; $`xq_x`$ equation; $`\hat\phi_\tau`$ constant | symbolic, exact |
| N1 | $`D = 10`$, $`\omega = 0`$, $`D_{0,0} = \sqrt2 r_1`$ ($`r_1 = 1.408784308680`$): `no_echo.center`'s $`c, E, O`$ | $`4.5\times10^{-15}`$ |
| N2 | $`D = 10`$, the first solution's center data, odd harmonics only; then $`D_{0,0} = 0.05`$ | parity stays; mean of $`\hat\phi_\tau`$ is $`D_{0,0}/(2\sqrt n)`$ |
| N3 | a stored echoing state at $`D = 1000`$ ($`M = 9`$, $`J = 34`$, solved by `solver/inner_conv/conv.py` in one second) solves both series equations | $`3\times10^{-14}`$, $`5\times10^{-14}`$ of the term's size |

**What is missing.** The solutions of the echoing programs stored for $`D = 10`$ are not on this machine, and the convergent
series of `conv.py` does not reach $`D = 10`$ (it needs $`1/n`$ below its radius of convergence, about $`D \gtrsim 45`$). So N2
is a formal series at $`D = 10`$ (valid for any center data, not regular at the cone), and the check on a real echoing state
is at $`D = 1000`$ (N3), with the same equations. The constraints $`xc_x = c\eta`$ and $`x\eta_x = \dots`$ are used, not
re-derived.

Controls (each exit 1): `--mutate=kappa` puts a constant $`\kappa`$ into $`\phi_t`$ of the wave equation (S1 fails);
`wave` drops the $`-(n-1)g`$ term; `compat` flips the sign of the mixed derivative; `tau` flips the sign of $`i\mu\omega`$ in the
series (N3 fails); `eta` takes $`n`$ for $`n-1`$ in the radial equation (S3 and the series fail).
