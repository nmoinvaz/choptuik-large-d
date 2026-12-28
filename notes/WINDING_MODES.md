# Echoing solutions whose scalar also grows per echo: the equations and the branch test (#1333)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).
Scripts: `solver/newmath/winding_equations.py` (section 1), `no_echo_pairs.py` (section 2), `winding_pitchfork.py`
(section 3). No sentence here claims that a result is new. The question comes from Ecker, Ecker, Grumiller and Jechtl
(arXiv:2602.10185, Sec. 8.3, "Winding modes", Eq. (129)): the field may be a multiple of τ plus a periodic part. They
set that multiple to zero, say that others are mathematically allowed, and know of none in an asymptotically flat
spacetime. Logs of the runs are in the raw-data repository, folder `I1333-sprite1/` (named below by file). The related 2
+ 1 cases are Garfinkle (gr-qc/0008023) and Pretorius and Choptuik (gr-qc/0007008), cited only as the issue cites them.

![The scalar field at the center: echoing, echo-free, and a sketch of a winding solution](../solver/newmath/winding.svg)

The field at the center in D = 4. An echoing solution repeats, an echo-free one climbs, and a winding one would do both.
The third curve is a sketch, not a solution (`solver/newmath/plot_winding.py`).

## 1. Which equations change

A winding solution is $`\phi = \kappa\tau + g(\tau,x)`$ with $`g`$ periodic in $`\tau`$, $`\tau = -\ln(-t)`$,
$`x = r/(-t)`$. Notation as in `no_echo.py`: $`n = D-2`$, $`\hat\phi = \phi/\sqrt{2n}`$
($`\mathrm{Ric} = d\phi\,d\phi`$), so the echo-free solutions have $`\hat\phi_\tau = r/\sqrt{2n}`$ in the sign of the
code.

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
$`(\tau,x)`$; the last two are the radial constraints, taken from `paper_review_phys_eqs.py` and the echo-free paper,
not derived again here. With $`y = p-m`$, $`\sigma = \sqrt n(p+m)`$, $`\xi = x/\sqrt n`$ and
$`L = x\partial_x + \partial_\tau`$ they are the equations of [A_all.md](../proof/A_all.md) 1 and
[CONVERGENT_SERIES.md](CONVERGENT_SERIES.md) 1,

```math
\xi L y = c\sigma + \tfrac cn(\xi\sigma_\xi + (\eta-1)\sigma), \qquad \xi L\sigma = c(\xi y_\xi + (\eta-1)y),
```

with $`\partial_\tau = \omega\partial_\theta`$ there.

What the echo-free programs use is the case with no $`\tau`$ dependence. Then $`p_\tau = m_\tau = 0`$, and $`\eta`$ is
no longer an unknown: the momentum constraint gives $`\eta = q = ((x-c)p^2 + (x+c)m^2)/x`$ (S3, symbolic: the system
equals `no_echo.rhs`, and $`x q_x = (n-1+q)(p^2+m^2-q)`$ holds along it). So **three things change** when $`\tau`$ is
put back:

| | echo-free (`no_echo.py`, `no_echo_modes.py`) | echoing, and winding |
|---|---|---|
| $`p`$, $`m`$ | ODEs in $`x`$ | PDEs: $`+\,x p_\tau`$, $`+\,x m_\tau`$ |
| $`\eta`$ | $`= q`$, algebraic | its own radial equation; $`\eta - q`$ is proportional to $`\partial_\tau a^{-2}`$ (`paper_review_phys_eqs.py` (8)) |
| $`\hat\phi_\tau`$ | the constant, a first integral (S4) | a function whose mean over $`\tau`$ is the constant (below) |

### 1.2 Where $`\kappa`$ enters

Only $`d\phi`$ appears in the equations, through $`p`$ and $`m`$: $`\hat\phi_x = (p+m)/(2x)`$ and
$`\hat\phi_\tau = (c(p-m) - x(p+m))/(2x)`$. Nothing else in them contains $`\phi`$. So $`\kappa`$ is **not a parameter
of the equations**, and not an extra equation either. It is a property of a solution of them. The mixed-derivative
equation says that $`\hat\phi_\tau\,d\tau + \hat\phi_x\,dx`$ is closed, so $`\hat\phi`$ exists, and for $`p, m, c`$
periodic in $`\tau`$

```math
\hat\phi(\tau+\Delta, x) - \hat\phi(\tau, x) = \oint \hat\phi_\tau\,d\tau = \hat\kappa\Delta, \qquad
\partial_x \langle\hat\phi_\tau\rangle_\tau = \langle\partial_\tau\hat\phi_x\rangle_\tau = 0,
```

with the same $`\hat\kappa`$ at every $`x`$: the winding per echo. At the center $`c = 1`$ and
$`\hat\phi_\tau = D_0(\theta)/(2\sqrt n)`$, with $`y = D_0(\theta)\,\xi + \dots`$. So

**$`\hat\kappa = D_{0,0}/(2\sqrt n)`$: it is the zero harmonic of the center's datum.** The echoing solutions have
$`D_{0,0} = 0`$ (odd harmonics only). In the echo-free solutions $`\omega`$ is absent and $`D_0`$ is the constant
$`2\sqrt n\,r/\sqrt{2n} = \sqrt2\,r`$, so $`\kappa = r`$ there (in $`\mathrm{Ric} = d\phi\,d\phi`$). In the notation of
the echo-free paper, $`\phi = \sqrt n\,k\ln(-t)`$ with $`0 < k < 1`$, that is $`\kappa = \sqrt n\,k`$ and $`Q = k^2`$;
the issue's $`k`$ of the winding solutions is this $`\kappa`$ (a change of letter, not a second normalization).

*Checked on series* (`winding_equations.py` N1, N2, a forward solve in $`u = \xi^2`$ from $`D_0(\theta)`$ and
$`\omega`$, $`n = 8`$): the mean of $`\hat\phi_\tau`$ equals $`D_{0,0}/(2\sqrt n)`$ at every order in $`u`$ to
$`4\times10^{-18}`$ of the size of its terms, for $`D_{0,0} = 0.05`$ with the first solution's other center data; with
$`\omega = 0`$ and $`D_{0,0} = \sqrt2 r_1`$ it is $`r_1/\sqrt{2n}`$, and $`c, E, O`$ equal those of `no_echo.center` to
$`4.5\times10^{-15}`$.

### 1.3 The symmetry that goes, and the harmonics each unknown needs

The equations are invariant under $`\phi\to-\phi`$, that is $`(p,m)\to(-p,-m)`$ with $`c, \eta`$ unchanged. The echoing
solutions have $`\phi(\tau + \Delta/2) = -\phi(\tau)`$, which gives the harmonics of [A_all.md](../proof/A_all.md) 2:
$`y`$ and $`\sigma`$ odd, $`c`$ and $`\eta`$ even. With $`\kappa\ne0`$ this fails, because
$`\phi(\tau + \Delta/2) = \kappa\tau + \kappa\Delta/2 + g(\tau+\Delta/2)`$. What is left is $`\phi\to-\phi`$ alone,
which maps $`\kappa\to-\kappa`$: solutions come in pairs.

| unknown | echoing ($`\kappa = 0`$) | winding |
|---|---|---|
| $`y`$, $`\sigma`$, $`p`$, $`m`$ | odd $`\mu`$ | every $`\mu`$, the zero harmonic included ($`\propto\kappa`$) |
| $`c`$, $`\eta`$ | even $`\mu`$ | every $`\mu`$ |
| $`\hat\phi_\tau`$ | odd $`\mu`$ | every $`\mu`$; mean $`\hat\kappa`$ |

Checked (`winding_equations.py` N2): with $`D_{0,0} = 0.05`$ the series of $`y`$ has even harmonics other than 0 (1.9e-1
at order 1 in $`u`$) and those of $`c`$ and $`\eta`$ have odd ones (5.3e-2 and 1.1e-1), from the first order on; with
$`D_{0,0} = 0` they stay at 0.0 exactly.

### 1.4 The count: is $`\kappa`$ isolated or free?

Truncate to harmonics $`|\mu| \le M`$ of the center's datum $`D_0(\theta)`$. The conditions are regularity at the past
light cone, one for each harmonic: $`C_\mu = 0`$, complex for $`\mu \ge 1`$ (the Stokes multiplier $`S_\mu`$ at
$`D = \infty`$; analyticity of the convergent series beyond the cone at finite $`D`$, [A_all.md](../proof/A_all.md) 7)
and real for $`\mu = 0`$. The $`\mu = 0`$ condition is the echo-free one: late coefficients of the static series without
a growing part, the sign that `no_echo.py` bisects. The two shifts: the origin of $`\theta`$ (time translation) removes
one real unknown; the shift of $`\phi`$ by a constant is not an unknown at finite $`D`$, since only $`d\phi`$ appears.

| case | unknowns (real) | conditions (real) |
|---|---|---|
| echo-free, $`\omega`$ absent | $`D_{0,0}`$: 1 | $`C_0`$: 1 |
| echoing, odd $`\mu \le M`$, $`h`$ of them | $`\omega`$; $`2h`$; minus the origin of $`\theta`$: $`2h`$ | $`2h`$ |
| winding | $`\omega`$; $`D_{0,0}`$; $`2M`$; minus the origin of $`\theta`$: $`2M+1`$ | $`C_0`$; $`2M`$: $`2M+1`$ |

Every row is square. So **at a given $`D`$, $`\kappa`$ is isolated**, generically: the winding solutions are a discrete
set at each $`D`$ (as the echo-free $`r_j`$ and the echoing solutions are), in $`\pm\kappa`$ pairs. A free $`\kappa`$ is
not what the count gives. The solutions form curves in the $`(D,\kappa)`$ plane when $`D`$ varies.

*Near an echo-free solution* (periodic part of size $`\epsilon`$ in harmonic 1). Unknowns $`\kappa`$, $`\omega`$,
$`\epsilon`$; conditions $`C_0`$ and $`C_1`$. At $`\epsilon = 0`$ the echo-free solution $`r_j`$ satisfies them all, so
$`C_1 = \epsilon f(\kappa,\omega,D) + O(\epsilon^3)`$, and after dividing by $`\epsilon`$: unknowns
$`(\kappa,\omega,\epsilon^2)`$, conditions $`C_0 = 0`$ (real) and $`f = 0`$ (complex): three against three. At
$`\epsilon = 0`$ the first gives $`\kappa = r_j`$ and the second says that $`F_j(i\omega; D) = 0`$, where
$`F_j(\lambda;D)`$ is the late coefficient of `no_echo_modes.py`: **a mode of $`r_j`$ with
$`\mathrm{Re}\,\lambda = 0`$.** That is two real conditions on one unknown $`\omega`$, so it holds at isolated $`D^*`$
only: a complex pair crossing the imaginary axis. At $`D^*`$ a curve starts, with $`\epsilon^2 \propto D - D^*`$ and
$`\kappa = r_j + O(D-D^*)`$, period $`2\pi/\mathrm{Im}\,\lambda`$.

*Near an echoing solution* ($`\kappa`$ small). Let $`R`$ be the symmetry ($`\phi\to-\phi`$ with
$`\tau\to\tau+\Delta/2`$). The conditions split into the $`R`$-even sector (odd $`\mu`$: $`2h`$ real conditions, which
have the echoing solution as an isolated solution) and the $`R`$-odd sector (even $`\mu \ge 0`$,
$`1 + 2\lfloor M/2\rfloor`$ unknowns and as many conditions). The $`R`$-odd conditions vanish at $`v = 0`$ and are odd
in the $`R`$-odd unknowns $`v`$: $`C_{\rm even}(v;D) = L(D)v + O(v^3)`$. A branch needs $`\det L(D^*) = 0`$, at isolated
$`D^*`$, with $`\kappa^2 \propto D - D^*`$: a pitchfork. $`L`$ is the linearization of the winding conditions at the
echoing solution in its $`R`$-odd directions, and $`\omega`$ and the origin of $`\theta`$ are in the $`R`$-even sector.

*The two agree.* Each end has unknown minus condition 0 at fixed $`D`$. Each trivial branch (the echo-free line
$`\epsilon = 0`$, the echoing line $`\kappa = 0`$) takes a factor out of its conditions, and what is left is a
bifurcation equation in $`(D, \text{amplitude})`$: one equation, so a curve. Both are 1-parameter families in $`D`$, and
$`\kappa`$ is isolated at each $`D`$ on them.

*What would make the count fail.*

- A condition that holds without being imposed. Then $`\kappa`$ is free at fixed $`D`$. A continuous symmetry that moves
  $`\kappa`$ would do it; none is known (scale and boost at $`D = \infty`$ and the shift of $`\phi`$ leave $`\kappa`$
  alone).
- A singular Jacobian (a fold): $`\kappa(D)`$ turns, and locally two solutions meet. The count is then right but not
  transversal.
- Resonance at the cone. The non-smooth exponent is $`\nu_\mu = N - 1 - i\mu\omega/(1-Q)`$ with $`Q`$ the mean of $`q`$
  at the cone (section 2.1); if $`N - 1`$ is a whole number, harmonic $`\mu`$ has a logarithm and its condition is a
  different one (the poles of the echo-free expansion at whole $`N`$, `paper/echofree`).
- The solution not reaching the cone: for the echo-free ones $`0 < Q < 1`$, that is $`\kappa^2 < n`$ at the cone, and an
  apparent horizon before it (found at $`D = 4`$ to 16 beyond the cone, `NEW_MATH.md`) would end the family there.
- The truncation: the count is per harmonic and assumes the conditions of high harmonics are independent and decoupled
  enough for a Newton method (they are, for the echoing solutions: [A_all.md](../proof/A_all.md) 3). Nothing here shows
  it for $`\kappa\ne0`$.

*Status:* the count is an argument (*conjecture*, not proved); the equations are *checked symbolically*, and *checked on
series*; no winding solution is known or excluded by it.

### 1.5 The check

`python3 solver/newmath/winding_equations.py` (exit 0, under 15 s; table of what it checks):

| check | what | result |
|---|---|---|
| S0 to S2 | wave and mixed-derivative equations give the system; it equals the divergence form of A_all 1 | symbolic, exact |
| S3, S4 | with no $`\tau`$ dependence and $`\eta = q`$: `no_echo.rhs`; $`xq_x`$ equation; $`\hat\phi_\tau`$ constant | symbolic, exact |
| N1 | $`D = 10`$, $`\omega = 0`$, $`D_{0,0} = \sqrt2 r_1`$ ($`r_1 = 1.408784308680`$): `no_echo.center`'s $`c, E, O`$ | $`4.5\times10^{-15}`$ |
| N2 | $`D = 10`$, the first solution's center data, odd harmonics only; then $`D_{0,0} = 0.05`$ | parity stays; mean of $`\hat\phi_\tau`$ is $`D_{0,0}/(2\sqrt n)`$ |
| N3 | an echoing state at $`D = 1000`$ (first solution, $`M = 9`$, $`J = 34`$, solved by `solver/inner_conv/conv.py` in one second; its $`\Delta = 1.6542419`$ against 1.6542409 of the direct solve in `hp/data/delta_all.csv`, the harmonics left out) solves both series equations | $`3\times10^{-14}`$, $`5\times10^{-14}`$ of the term's size |

**What is missing.** The solutions of the echoing programs stored for $`D = 10`$ are not on this machine, and the
convergent series of `conv.py` does not reach $`D = 10`$ (it needs $`1/n`$ below its radius of convergence, about
$`D \gtrsim 45`$). So N2 is a formal series at $`D = 10`$ (valid for any center data, not regular at the cone), and the
check on a real echoing state is at $`D = 1000`$ (N3), with the same equations. The constraints $`xc_x = c\eta`$ and
$`x\eta_x = \dots`$ are used, not re-derived.

Controls (each exit 1): `--mutate=kappa` puts a constant $`\kappa`$ into $`\phi_t`$ of the wave equation (S1 fails);
`wave` drops the $`-(n-1)g`$ term; `compat` flips the sign of the mixed derivative; `tau` flips the sign of
$`i\mu\omega`$ in the series (N3 fails); `eta` takes $`n`$ for $`n-1`$ in the radial equation (S3 and the series fail).

## 2. The branch test

A family of winding solutions starts on an echo-free solution $`r_j`$ at a $`D^*`$ where a complex pair of its modes
crosses $`\mathrm{Re}\,\lambda = 0`$ (section 1.4), with period $`2\pi/\mathrm{Im}\,\lambda`$. The modes are the zeros
of the late coefficient $`F_j(\lambda; D)`$ of `no_echo_modes.py`: the coefficient of $`u^{K-1}`$, $`u = x^2`$, of the
series of the perturbation $`\propto e^{\lambda\tau} = (-t)^{-\lambda}`$ that is regular at the center. So far all
*growing* modes were real (`NEW_MATH.md`, the entries of 04:56 to 05:22). This section follows the *decaying* complex
pairs nearest to zero.

### 2.1 How far below zero a mode can be resolved

**Claim.** A zero of $`F_j`$ at the order $`K`$ is a mode only while the $`K`$th coefficient is the one of the
non-smooth part of the solution at the light cone. That holds for $`\nu(\lambda) \le \nu_{\max}`$, with the exponent
$`\nu`$ of that part (derived next) and $`\nu_{\max}`$ of the last step of this section, which depends on $`D`$, $`j`$
and $`K`$ through $`u_2/u_c`$. Below $`\mathrm{Re}\,\lambda = -(1-Q)(\nu_{\max} - N + 1)`$ the test sees the other tail,
the analytic part's own.

*1. The exponent at the cone.* Put $`p \propto e^{\lambda\tau}`$ in the first equation of 1.1, so
$`p_\tau = \lambda p`$. Where $`x = c`$ (the cone) the equation reads
$`x(x-c)p_x = (c(\eta - 1 + n/2) - x\lambda)p + \dots`$. There $`c_x = c\eta/x = \eta`$ and $`\eta = q = Q`$, so
$`x - c \approx (1-Q)(x - x_c)`$ and

```math
p \propto (x - x_c)^{\nu}, \qquad \nu(\lambda) = \frac{n/2 + Q - 1 - \lambda}{1 - Q} = N - 1 - \frac{\lambda}{1-Q}, \qquad
Q = \frac{r_j^2}{n},\ N = \frac{n}{2(1-Q)}.
```

At $`\lambda = 0`$ this is the exponent $`N - 1`$ of the echo-free solution ([NEW_MATH.md](NEW_MATH.md), Theorem 1; the
paper's $`|{\rm distance}|^{N-1}`$). Larger $`\lambda`$ makes the part more singular, smaller $`\lambda`$ smoother: a
decaying mode has a smoother non-smooth part, so the zero of $`F_j`$ is harder to see.

*2. What the $`K`$th coefficient holds.* The solution regular at the center is a smooth part plus
$`A(\lambda)(1 - u/u_c)^{\nu}(1 + \dots)`$, $`u_c = x_c^2`$. A mode is a zero of $`A`$. The $`K`$th coefficient of the
second part is

```math
A\,u_c^{-K}\,(-1)^K\binom{\nu}{K} = -A\,u_c^{-K}\,\frac{\sin\pi\nu}{\pi}\,\frac{\Gamma(\nu+1)\,\Gamma(K-\nu)}{\Gamma(K+1)}.
```

As a function of $`\nu`$ at fixed $`K`$ its size has its minimum at $`\nu = K/2`$, where it is $`\sim 2^{-K}`$.

*3. The competing tail.* The smooth part is analytic at the cone but not beyond it: its own series has its nearest
singularity at $`u_2 > u_c`$ (measured from the late coefficients of the series of $`c`$ of the background,
`no_echo_pairs.tails`), so it adds a term $`B\,u_2^{-K}`$ to the $`K`$th coefficient and moves the zero of $`F_j`$ off
the zero of $`A`$. The zero counts as a mode when that shift is small, that is when the first part beats the second by
$`e^{c_1}`$:

```math
\ln\frac{\Gamma(\nu+1)\,\Gamma(K-\nu)}{\Gamma(K+1)} + K\ln\frac{u_2}{u_c} \ge c_1 .
```

The left side falls from $`\nu = 0`$ to $`\nu = K/2`$ and then rises. So the test is resolved up to the first $`\nu`$
below $`K/2`$ where the left side reaches $`c_1`$; if it never does, up to $`K/2`$ and not beyond (the data below show
this edge). This gives $`\nu_{\max}(K, u_2/u_c)`$ (`no_echo_pairs.nu_limit`, with $`c_1 = 14`$, set beforehand as
$`\ln 10^6`$ for the shift of $`10^{-6}`$ of the test) and

```math
\mathrm{Re}\,\lambda_{\min} = -(1-Q)\,(\nu_{\max} - N + 1).
```

It depends on $`D`$ and $`r_j`$ through $`Q`$, $`N`$ and $`u_2/u_c`$, and on $`K`$: a longer series resolves deeper. The
amplitude ratio $`B/A'`$ is not known, so $`c_1`$ is right only to a few units, and the edge at $`K/2`$ for a large
$`u_2/u_c`$ is *read from the data, not derived*. The formula was shaped on the first two cases of the table (D 12 and D
6 at $`K = 100`$) and then checked on the other three. Where $`u_2 \le u_c`$ (the series of $`c`$ ends before the cone:
D 4, and the higher $`j`$ at small $`D`$) the late coefficient does not test the cone at all, and the case is skipped;
the estimate of $`u_2/u_c`$ itself moves with $`K`$ when the ratio is near 1 (D 5.5, $`r_2`$: 1.30 at $`K = 100`$, below
1 at $`K = 260`$).

*4. The exponent, measured* (`no_echo_pairs.py --D=12 --j=1 --K=100 --exponent`, `exponent_12_1.log`). Fitting
$`o_k/o_{k-1} = \rho(1 - s/k + a/k^2)`$ over $`k = 50 \dots 100`$ gives $`\nu = s - 1`$: 5.257, 6.506, 9.000 and 12.730
at $`\lambda = 0, -1, -3, -6`$, against the formula's 5.319, 6.582, 9.110 and 12.901 (1.2 to 1.3 percent low at every
rate), and the limit ratio of the fit is 0.8090 to 0.8095 against $`1/u_c = 0.8097`$ ($`u_c = 1.2351`$).

*5. The check against the $`5K/4`$ rule* (`no_echo_pairs.py --edge=LO`, logs `edge_*.log`): the real rates in
$`(\mathrm{LO}, -0.5)`$ at $`K`$ and at $`5K/4`$; "shift" is how far the rate moves.

| case | $`K`$ | predicted $`\mathrm{Re}\,\lambda_{\min}`$ | lowest rate with shift $`<10^{-6}`$ | next rate below, and its shift |
|---|---|---|---|---|
| D 12, $`r_1`$ | 60 | −19.5 | −15.442 (2.7e-8) | −18.237 (6.4e-5) |
| D 12, $`r_1`$ | 100 | −35.4 | −33.644 (9.2e-7) | −36.444 (4.0e-4) |
| D 6, $`r_2`$ | 100 | −1.18 | none: −1.158 moves by 8.9e-5 | −2.199 (0.36) |
| D 6, $`r_2`$ | 125 | −2.08 | −1.158 (8.0e-8) | −2.564 (2.0e-3) |
| D = ∞, $`r_1`$ | 60 | none ($`-0.8K`$ is the box) | −36.260 (7.0e-9) | −49.876 (4.4e-5) |
| D = ∞, $`r_3`$ | 60 | none ($`-0.8K`$ is the box) | −19.047 (1.4e-7) | −20.019 (1.4e-6) |

For finite $`D`$ the prediction lies inside the gap between the last stable and the first moving rate in three cases of
four: D 12 at $`K = 100`$, D 6 at $`K = 125`$, and D 12 at $`K = 60`$ if the gap is read as ending at the first rate
that moves by more than $`10^{-4}`$ (the prediction, $`-19.5`$, is 1 to 4 deeper than the edge at the criterion
$`10^{-6}`$: $`-15.4`$ stable, $`-18.2`$ moving). In D 6 at $`K = 100`$ the rate $`-1.158`$ lies inside the prediction
($`-1.18`$) and moves by $`9\times10^{-5}`$, two orders above the criterion. So the formula is good to a few units of
$`\mathrm{Re}\,\lambda`$, not to the $`10^{-6}`$ it is written for.

*At $`D = \infty`$* the late coefficient has factorial growth, there is no $`u_c`$, and none of this applies. The last
two rows of the table give the edge for $`r_1`$ and $`r_3`$ at $`K = 60`$: between $`-0.60K`$ and $`-0.83K`$ for $`r_1`$
and between $`-0.32K`$ and $`-0.34K`$ for $`r_3`$ (`edge_inf_1_60.log`, `edge_inf_3_60.log`). So the box edge $`-0.8K`$
used there is too deep for $`j \ge 2`$, and the rows that move are what the 5K/4 rule removes. *Observed edge on two
cases, no derivation.*

### 2.2 The search

`solver/newmath/no_echo_pairs.py` finds every zero of $`F_j`$ with $`\mathrm{Re}\,\lambda`$ between the limit of 2.1 and
$`\min(6, D - 3.02)`$ and $`|\mathrm{Im}\,\lambda| < 12`$. Real ones are the sign changes of $`F_j`$ on a grid. Complex
ones are found by the winding number of $`F_j`$ round boxes of the upper half plane, halved until a box holds one zero,
and then by Newton. Two counts must agree: the winding number of $`F_j`$ round the whole box, which counts every zero,
and the real zeros plus twice the complex ones found. A real rate that the grid of 0.1 misses (two zeros closer than the
step) shows as a difference and is looked for again on a grid of 0.02. A rate counts only if it moves by less than
$`10^{-6}`$ from $`K`$ to $`5K/4`$ (the strength $`r_j`$ is found again at $`5K/4`$). Real $`D`$ is allowed: the series
has $`n = D - 2`$ as a real number.

*Planted check.* Every case must return the rate 1 (the shift of $`t`$), and at $`D = \infty`$ also 0 and 2. With
`--mutate=shift`, which leaves out one term of `no_echo_modes.mode`, the case D 12, $`r_1`$ returns 17 real rates and no
pair, and not the rate 1: exit 1 (`mut_shift_12.log`). A case whose limit lies above 0.3 cannot be checked this way and
is skipped.

*Forecast and outcome* (`forecast.md`). Before the run: 5 to 10 minutes a case on four processes, 100 minutes for 48
cases, and I expected pairs between $`-3`$ and $`-0.5`$ (from an earlier winding count at D 12 that showed two zeros
more than the real ones). Outcome: 3 to 5 minutes a case at $`K = 80`$, 14 minutes at $`K = 180`$ (the first pass at D
4.5; the final table has $`K = 160`$ there), about 80 minutes of wall time for the whole list, the runs at larger $`K`$
included; the pairs are all below $`-1.58`$, not between $`-3`$ and $`-0.5`$ as I expected for the nearest, and there
are none above $`-1.58`$.

*What ran.* 34 of the 52 cases $`(D, j)`$ with $`D = 4, 4.5, 5, 5.5, 6, 7, 8, 10, 12, 16, 22, 40, \infty`$ and
$`j = 1 \dots 4`$ (the log lines are in `final/` of the raw folder). The rest were skipped, for one of two reasons, each
printed by the script: the series of $`c`$ ends before the cone ($`u_2 \le u_c`$, no $`K`$ helps), D 4 for $`j \ge 2`$
at $`K = 80`$ and the higher $`j`$ at $`D \le 7`$; or no $`K`$ up to 320 puts the limit below $`-4`$. D 4, $`r_1`$ was
run at $`K = 240`$ (the strength is $`1.0734356`$, as in `NEW_MATH.md`; at $`K = 80`$ the root search returns another
number) and is *not* in the table: the box ends at $`D - 3.02 = 0.98`$, below the planted rate 1 (the test is blind
above $`D - 3`$, and 1 is $`D - 3`$ at $`D = 4`$), and the winding number is 3 against 1 real rate found.

### 2.3 Result

`no_echo_pairs.csv`: one row for each stable or moving rate; columns $`D`$, $`j`$, $`r_j`$, index,
$`\mathrm{Re}\,\lambda`$, $`\mathrm{Im}\,\lambda`$, $`K`$, change with $`K`$, the limit, kind. "Moving" are the rates
that change by $`10^{-6}`$ or more from $`K`$ to $`5K/4`$ (they lie below the limit or near it). The limit column at
$`D = \infty`$ is only the edge of the box ($`-0.8K`$); there the K test decides. A pair is written $`a \pm bi`$: the
two conjugate rates, not an error bar. The only errors in this section are the changes with $`K`$. Table made by
`no_echo_pairs.py --summary=no_echo_pairs.csv`:

| D | j | r_j | K | limit | stable real | stable pairs | moving | nearest pair | nearest real below 0 |
|---|---|---|---|---|---|---|---|---|---|
| 4.5 | 1 | 1.138291 | 160 | -3.0 | 4 | 1 | 1 | -1.5884 ± 0.1934i | -0.6060 |
| 5 | 1 | 1.189013 | 120 | -5.9 | 4 | 2 | 3 | -1.7308 ± 0.2227i | -0.6767 |
| 5.5 | 1 | 1.229875 | 80 | -5.7 | 4 | 1 | 3 | -1.8487 ± 0.2459i | -0.7362 |
| 6 | 1 | 1.263552 | 80 | -7.6 | 5 | 2 | 3 | -1.9481 ± 0.2647i | -0.7870 |
| 6 | 2 | 1.454221 | 160 | -4.1 | 6 | 1 | 2 | -2.1073 ± 0.2660i | -0.5763 |
| 7 | 1 | 1.315898 | 80 | -24.3 | 8 | 3 | 16 | -2.1069 ± 0.2932i | -0.8694 |
| 7 | 2 | 1.536296 | 100 | -4.5 | 6 | 1 | 2 | -2.3272 ± 0.3136i | -0.6516 |
| 8 | 1 | 1.354777 | 80 | -25.5 | 9 | 5 | 13 | -2.2283 ± 0.3136i | -0.9334 |
| 8 | 2 | 1.599538 | 80 | -7.2 | 6 | 1 | 4 | -2.5040 ± 0.3473i | -0.7131 |
| 8 | 3 | 1.756339 | 140 | -3.7 | 7 | 0 | 2 | none | -0.5787 |
| 10 | 1 | 1.408784 | 80 | -26.8 | 10 | 8 | 7 | -2.4021 ± 0.3401i | -1.0264 |
| 10 | 2 | 1.690978 | 80 | -22.3 | 8 | 3 | 16 | -2.7711 ± 0.3899i | -0.8076 |
| 10 | 3 | 1.880083 | 80 | -5.3 | 7 | 0 | 5 | none | -0.6701 |
| 10 | 4 | 2.015516 | 140 | -3.8 | 8 | 0 | 2 | none | -0.5735 |
| 12 | 1 | 1.444580 | 80 | -27.4 | 13 | 10 | 2 | -2.5206 ± 0.3562i | -1.0908 |
| 12 | 2 | 1.754121 | 80 | -23.4 | 10 | 5 | 10 | -2.9637 ± 0.4136i | -0.8770 |
| 12 | 3 | 1.968294 | 80 | -17.6 | 8 | 1 | 15 | -3.2659 ± 0.4292i | -0.7399 |
| 12 | 4 | 2.125599 | 100 | -6.5 | 8 | 0 | 6 | none | -0.6418 |
| 16 | 1 | 1.489162 | 80 | -27.5 | 13 | 10 | 0 | -2.6723 ± 0.3740i | -1.1743 |
| 16 | 2 | 1.835902 | 80 | -24.1 | 16 | 6 | 4 | -3.2237 ± 0.4349i | -0.9718 |
| 16 | 3 | 2.086257 | 80 | -21.3 | 12 | 4 | 11 | -3.6218 ± 0.4420i | -0.8395 |
| 16 | 4 | 2.276720 | 80 | -18.8 | 10 | 1 | 15 | -3.9169 ± 0.4253i | -0.7425 |
| 22 | 1 | 1.525552 | 80 | -26.2 | 11 | 10 | 0 | -2.7995 ± 0.3861i | -1.2452 |
| 22 | 2 | 1.905495 | 80 | -23.6 | 18 | 6 | 0 | -3.4547 ± 0.4412i | -1.0573 |
| 22 | 3 | 2.190270 | 80 | -21.2 | 16 | 6 | 2 | -3.9520 ± 0.4182i | -0.9335 |
| 22 | 4 | 2.414052 | 80 | -19.1 | 13 | 4 | 7 | -4.3207 ± 0.3265i | -0.8413 |
| 40 | 1 | 1.569178 | 80 | -19.3 | 7 | 7 | 0 | -2.9563 ± 0.3971i | -1.3336 |
| 40 | 2 | 1.992662 | 80 | -17.7 | 10 | 6 | 0 | -3.7576 ± 0.4264i | -1.1706 |
| 40 | 3 | 2.325794 | 80 | -16.2 | 11 | 5 | 0 | -4.4028 ± 0.2723i | -1.0649 |
| 40 | 4 | 2.599412 | 80 | -14.7 | 15 | 3 | 0 | -4.5193 ± 0.3138i | -0.9861 |
| inf | 1 | 1.622522 | 80 | -64.0 | 24 | 21 | 0 | -3.1546 ± 0.4035i | -1.4469 |
| inf | 2 | 2.105483 | 80 | -64.0 | 27 | 19 | 2 | -4.1742 ± 0.3376i | -1.3282 |
| inf | 3 | 2.511055 | 80 | -64.0 | 21 | 15 | 11 | -4.4380 ± 0.2055i | -1.2620 |
| inf | 4 | 2.866293 | 80 | -64.0 | 15 | 12 | 17 | -5.3119 ± 0.3592i | -1.2187 |

34 cases, 549 stable rates (370 real, 179 complex pairs) and 181 that move; the pair nearest to zero is -1.5884 ±
0.1934i (D 4.5, r_1); |Im| of a stable pair lies between 0.0201 and 0.5626; stable pairs with Re >= 0: 0; the stable
negative real rate nearest to zero: -0.5735; the largest real part of any complex zero found, moving or not: -1.5884.

*Following the nearest pair in $`D`$* (`no_echo_pairs.py --follow=no_echo_pairs.csv`; the pair with the largest real
part at each $`D`$; the straight line is an extrapolation from the three smallest $`D`$ of that $`j`$, in $`1/D`$, not
data):

```
r_1: nearest pair by D: 4.5: -1.588+0.193i  5: -1.731+0.223i  5.5: -1.849+0.246i  6: -1.948+0.265i  7: -2.107+0.293i  8: -2.228+0.314i  10: -2.402+0.340i  12: -2.521+0.356i  16: -2.672+0.374i  22: -2.800+0.386i  40: -2.956+0.397i  inf: -3.155
   straight line in 1/D through the three smallest D (4.5, 5, 5.5): Re = -3.019 +6.440/D, Im = +0.482 -1.299/D; Re reaches 0 at D = 2.13, Im reaches 0 at D = 2.69
r_2: nearest pair by D: 6: -2.107+0.266i  7: -2.327+0.314i  8: -2.504+0.347i  10: -2.771+0.390i  12: -2.964+0.414i  16: -3.224+0.435i  22: -3.455+0.441i  40: -3.758+0.426i  inf: -4.174
   straight line in 1/D through the three smallest D (6, 7, 8): Re = -3.689 +9.504/D, Im = +0.592 -1.953/D; Re reaches 0 at D = 2.58, Im reaches 0 at D = 3.30
r_3: nearest pair by D: 12: -3.266+0.429i  16: -3.622+0.442i  22: -3.952+0.418i  40: -4.403+0.272i  inf: -4.438
   straight line in 1/D through the three smallest D (12, 16, 22): Re = -4.766 +18.075/D, Im = +0.413 +0.258/D; Re reaches 0 at D = 3.79, Im reaches 0 at D = inf
r_4: nearest pair by D: 16: -3.917+0.425i  22: -4.321+0.327i  40: -4.519+0.314i  inf: -5.312
   straight line in 1/D through the three smallest D (16, 22, 40): Re = -4.955 +15.853/D, Im = +0.227 +2.897/D; Re reaches 0 at D = 3.20, Im reaches 0 at D = inf
```

For $`r_1`$ and $`r_2`$ the pair seems to be the same one from $`D = \infty`$ down (not checked by continuation):
$`\mathrm{Re}\,\lambda`$ and $`\mathrm{Im}\,\lambda`$ change smoothly and monotonically (for $`r_1`$ from $`-3.155`$ at
$`D = \infty`$ to $`-1.588`$ at $`D = 4.5`$, while $`\mathrm{Im}\,\lambda`$ falls from 0.40 to 0.19). The real part
rises toward zero as $`D`$ falls, by 0.29 per unit $`D`$ at $`D = 4.5`$ to 5, but the straight line in $`1/D`$ meets
$`\mathrm{Re} = 0`$ only at $`D = 2.1`$ (outside $`D > 3`$), and meets $`\mathrm{Im} = 0`$ earlier, at $`D = 2.7`$: the
pair would reach the real axis and split into two real decaying rates before it reached the imaginary axis. For $`r_3`$
and $`r_4`$ the three smallest $`D`$ are 12 to 40 and the line is no guide (the identity of the pair is not followed
between $`D`$ with a smooth $`\mathrm{Im}`$). **No pair crosses, and no bracket in $`D`$ was needed.** (The bracket
mode, `--bracket=Da,Db,Re,Im --level=L`, was only tested: on the pair of $`r_1`$ from $`D = 12`$ to 16 it finds
$`\mathrm{Re}\,\lambda = -2.6`$ at $`D = 13.8188`$, period 17.171, exit 0, and for the level 0 it reports no sign
change, exit 1; `bracket_*.log`.) Had one crossed, its period would be $`2\pi/\mathrm{Im}\,\lambda`$: with
$`\mathrm{Im}\,\lambda`$ between 0.02 and 0.56 for the stable pairs, 11 to 310 in $`\tau`$, several times to a hundred
times the 1.6 to 3 of an echo.

### 2.4 Verdict

**Is there a branch of winding solutions from an echo-free solution in the range searched?** No pair of modes of
$`r_1, \dots, r_4`$ comes within 1.58 of the imaginary axis. All 179 stable complex pairs have
$`|\mathrm{Im}\,\lambda| \le 0.563`$, and every complex zero found, stable or moving, has
$`\mathrm{Re}\,\lambda \le -1.588`$; none has $`\mathrm{Re}\,\lambda \ge 0`$; the nearest decaying real rate is
$`-0.5735`$ or farther. So, for the $`D`$ and $`j`$ of the table and for $`|\mathrm{Im}\,\lambda| < 12`$, no pair of
modes crosses $`\mathrm{Re}\,\lambda = 0`$, and no family of winding solutions starts at an echo-free solution there.
*Status:* numerical evidence, from the late coefficient of the series at $`K`$ and $`5K/4`$, with the resolution limit
of 2.1 (Re $`\lambda`$ above $`-3`$ to $`-27`$ for finite $`D`$, set by the case). The grid in $`D`$ is coarse. The pair
of $`r_1`$ nearest to zero moves by at most 0.29 per unit $`D`$ between neighbouring $`D`$, so a crossing between two of
them would need a rate five times larger.

**What the negative answer does not exclude.**

- *Branches from echoing solutions.* Section 1.4: a pitchfork where the $`R`$-odd linearization at an echoing solution
  is singular. Section 2 does not look at them; section 3 does.
- Cases not run: $`D < 4.5`$ ($`D = 4`$ was tried at $`K = 240`$ and does not close, 2.2); $`r_j`$ with $`j \ge 5`$;
  $`r_3`$ below $`D = 8`$ and $`r_4`$ below $`D = 10`$ (the series of $`c`$ ends before the cone, or $`K`$ above 320 is
  needed); and, for $`r_3`$ and $`r_4`$ at $`D = 8`$ to 16, no pair resolved at all (the pair lies below the limit).
- Pairs below the resolution limit; $`D = \infty`$ has no formula for it, only the K test ($`-0.32K`$ to $`-0.34K`$ on
  $`r_3`$ at $`K = 60`$).
- Winding solutions that are not a small-amplitude branch of either end: isolated ones, or a family that closes between
  an echoing and an echo-free solution without passing near either.
- A winding solution that is $`C^k`$ but not analytic at the cone: the test asks for analytic modes.

**Next.** Section 3 took the echoing solutions, with the existing mode programs and no new equations. What is left is
listed in 3.4.

## 3. Branches from the echoing solutions

**Verdict.** No winding branch is found at an echoing solution, and none starts at solution 1 for any real
$`D \ge 10026/13`$ or at $`D = \infty`$ (*certified*, 3.2). A branch needs a mode of rate 0 in the opposite parity
(1.4). The linearized equations have one, the constant shift of $`\phi`$, which every solution has at every $`D`$ and
which is no branch (3.1). Besides it, the real opposite-parity rate nearest to 0 at $`D = \infty`$ is at least 0.92
below 0 for solutions 1 to 7 and at least 0.75 for solutions 8 to 10. For solution 1 it rises from $`-1.3817`$
($`D = \infty`$) to $`-1.11`$ ($`D = 70`$) and $`-0.895`$ ($`D = 4`$, RT) with no sign change, and hp counts at $`D`$
8.25 to 61 find no zero right of $`\mathrm{Re}\,\lambda = -0.06`$ to $`-0.15`$. *Status:* numerical evidence, except
solution 1 at $`D \ge 772`$. Not covered: 3.4.

### 3.1 The dictionary

Perturbations are $`e^{L\tau}`$ times a function of period $`\Delta = 2\pi/\omega`$. The symmetry $`R`$ splits them into
the solution's parity (odd harmonics of $`\delta\phi`$) and the opposite one (even, the constant harmonic included). A
rate $`L`$ with even harmonics is the rate $`\lambda = L + i\omega`$ with odd ones, and $`\lambda`$,
$`\lambda + 2i\omega`$ are one mode. So $`|\mathrm{Im}\,\lambda| \le \omega`$ holds the rates of both parities once, and
"rate 0 in the opposite parity" is $`\lambda = \pm i\omega`$. A real $`L`$ lies on $`\mathrm{Im}\,\lambda = \omega`$,
which the mirror $`\lambda \to \bar\lambda`$ keeps. There $`\det(1 - K)`$ is real up to a phase, so a real zero is a
sign change (on solution 1 the phase turns by less than $`6\times10^{-4}\pi`$ between grid points for $`D \ge 150`$).

| program | opposite-parity rate $`L`$ | read as |
|---|---|---|
| $`K(\lambda)`$ of `mode_pilot.py`, `mode_box.py` | $`\lambda = L + i\omega`$ | zero of $`\det(1 - K)`$; poles at $`L = -1, -2, \dots`$ |
| hp det $`M(\lambda)`$, folded | $`\lambda = L + i\omega`$ | box U0 of `modecount_wind.py`, Im $`\omega/2`$ to $`3\omega/2`$ |
| test field, `mode_field.py` | $`\lambda_t = L - 2 + i\omega`$ | eigenvalue, $`D = \infty`$ only |
| `rt_modes.csv` | rate $`r = L/(2\omega) + i/2`$ | $`\lambda = (4\pi/\Delta)\,r`$, rates modulo $`i`$ |

*Checked on stored lists* (`check`): `mode_field.csv` has the rates of `modes_by_solution.csv` (solutions 1, 3, 4, 5);
the K program's $`-1.3816654473 \pm \omega i`$ is the test field's $`-1.381665447`$; the RT gauge row at $`D = 4`$ has
$`\lambda = 0.6138552748`$ ([MODE_COUNT.md](MODE_COUNT.md)) and $`\lambda/\mu = 4\pi/\Delta`$.

**The shifts.** $`\lambda = 0`$ (time translation) and $`\lambda = 1`$ (shift of $`t`$) are changes of coordinates, and
at $`D = \infty`$ $`\lambda = 2`$ is the physical growing mode. All three are in the solution's parity, none has a
partner in the other. The test field has three exact copies at $`\mathrm{Im} = \pm\omega`$, $`L = 0, 1, 2`$. The map of
[A_all_modes_shift.md](../proof/A_all_modes_shift.md) sends $`L = 1, 2`$ to zero (a constant vector,
$`u = \mathrm{const}`$), but does not exclude $`L = 0`$ ($`\lambda_t = -2 + i\omega`$). Its image is
$`\delta\phi = \mathrm{const}`$, $`g = 0`$: `shiftmap` finds every other entry of $`p`$ at $`1.2\times10^{-11}`$ of the
constant and $`g`$ at $`7\times10^{-12}`$ (solution 1, block (40, 41)); at $`\lambda_t = -2`$ the same test gives 1.0.
So **the constant shift of $`\phi`$ is a mode of $`(\delta\phi, g)`$ and not of $`K`$, which carries $`d\phi`$: a
symmetry that moves no $`d\phi`$, no branch.** A winding branch is its partner $`\delta\phi = \kappa\tau + \dots`$,
which makes $`-2 + i\omega`$ a double zero of det $`M`$. The winding round it is 1 at two radial scalings for solutions
1 to 10, with one listed eigenvalue inside (`multiplicity`).

### 3.2 What the counts exclude

[A_all_modes_box.md](../proof/A_all_modes_box.md) states: "three modes have Re λ > −0.1, of which λ = 0 and λ = 1 are
the shifts of the scale and of the time. The third is real and larger than 1.5". A mode there is a singular point of
$`1 - K(\lambda, e)`$ on the cylinder modulo $`2i\omega`$ (its sections 1 and 2), which holds both parities
([A_all_modes.md](../proof/A_all_modes.md) 1: "the strip $`|\mathrm{Im}\,\lambda| \le \omega`$ holds every spherical
mode once"), and the edge $`-0.1`$ is left of 0. The three are at $`\mathrm{Im} = 0`$; one at $`\mathrm{Im} = \omega`$
would be a fourth. **Corollary** (*certified*): $`1 - K`$ has no zero at $`\lambda = i\omega`$ for solution 1 at
$`D = \infty`$ and every real $`D \ge 10026/13`$, so $`\det L(D) \ne 0`$ (1.4) and no branch starts there. The count
sees $`d\phi`$ only.

| solution | $`D`$ | program | strip | left edge, Re $`\lambda`$ | zeros of the opposite parity |
|---|---|---|---|---|---|
| 1 | $`\ge 772`$, $`\infty`$ | `mode_box.py`, `mode_cert.py` | $`\lvert\mathrm{Im}\rvert \le \omega`$ | −0.1 | 0 (*certified*) |
| 1 | 8.25, 16.76, 30.07, 45.05, 61.03 | hp det $`M`$ ($`M = 32`$), box U0 | Im $`\omega/2`$ to $`3\omega/2`$ | −0.08, −0.058, −0.15, −0.13, −0.08 | 0 |
| 1 | 45.05, 100, 1000, $`\infty`$ | `mode_pilot.py` | Im 0.5 to 1.5 $`\omega`$ | −0.1 | 0 (45.05 at $`J = 24, 30`$: 2, 3, unresolved; 0 at $`J = 44, 54`$) |
| 1, 3, 4, 5 | $`\infty`$ | `mode_dd.py` | $`\lvert\mathrm{Im}\rvert \le \omega`$ | −0.1 | 0 |
| 1 to 10 | $`\infty`$ | `mode_field.py` walk | $`\lvert\mathrm{Im}\rvert \le 1.05\,\omega`$ | −0.1 | 0 besides the 3 copies |
| 6, 7 | $`\infty`$ | `paper_review_phys_modes.py` | one period | −0.1 | 0 (13, 15 counted, all listed) |
| 1, 2 | $`\infty`$ | `growth_count.py`, $`M = 3, 5`$ | $`\lvert\mathrm{Im}\rvert \le \omega/2`$ each | −0.5 | 0 ($`M = 1`$: the pair $`-0.169 \pm 0.750i`$) |
| 1 to 3 | 3.003 to 8 | RT boxes | Im to 1.04 to 1.1 $`\omega`$ | 0.07 to 1.07 | none: the edge is right of 0 |

### 3.3 The rates

At $`D = \infty`$, `mode_field.py spectrum` (test field, Re $`L > -2.1`$) at two blocks $`(J, M)`$. The real
opposite-parity rates are the three copies and one more; none lies right of it. "Spread" is the difference of the two
blocks, no error bound.

| solution | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| blocks | (40, 21), (60, 31) | (50, 25), (60, 31) | (60, 29), (70, 31) | (70, 29), (80, 31) | (80, 29), (90, 31) | (90, 31), (110, 35) | (100, 33), (110, 37) |
| nearest $`L < 0`$, first | −1.3816653 | −2.0512864 | −1.5915671 | −1.3535099 | −1.1809820 | −1.0382156 | −0.9270068 |
| second | −1.3816654 | −2.0513878 | −1.5935684 | −1.3676720 | −1.2090199 | −1.0784808 | −0.9850199 |
| spread | $`1\times10^{-7}`$ | $`1\times10^{-4}`$ | $`2\times10^{-3}`$ | $`1.4\times10^{-2}`$ | $`2.8\times10^{-2}`$ | $`4.0\times10^{-2}`$ | $`5.8\times10^{-2}`$ |

| solution | 8 | 9 | 10 |
|---|---|---|---|
| blocks | (110, 37), (130, 41) | (120, 41), (140, 45) | (150, 47), (165, 51) |
| nearest $`L < 0`$, first | −0.8342300 | −0.7528504 | −0.8108279 |
| second | −0.9155949 | −0.8607243 | −0.8173693 |
| spread | $`8.1\times10^{-2}`$ | $`1.1\times10^{-1}`$ | $`6.5\times10^{-3}`$ |

The states of solutions 8 to 10 were solved again for this with 57 harmonics and 220 powers. Their periods agree with
`solutions_all_D.csv` to $`4\times10^{-11}`$, $`1.7\times10^{-10}`$ and $`1.5\times10^{-9}`$ of their size. The strip's
top edge is 1.05 $`\omega`$ for solution 8's second block and 1.08 $`\omega`$ elsewhere. Solution 8's first block ends
with exit 1 because four dense eigenvalues lie beside the edge at 1.08 $`\omega`$. Solution 10's nearest rate is not
resolved at (130, 41), so that block is left out of the table. The constant shift of $`\phi`$ is simple on all seven
blocks (`multiplicity`).

Solution 1 at finite $`D`$ (K program, `scan`, boxes (36, 17) and (44, 17), zeros refined by secants; states below 200
made here from the 200 state, periods within $`10^{-13}`$ to $`3\times10^{-6}`$ of the table):

| $`D`$ | $`\infty`$ | 10000 | 2002 | 1114 | 500 | 200 | 150 | 100 | 70 | 50, 45.05 |
|---|---|---|---|---|---|---|---|---|---|---|
| nearest $`L < 0`$, (36, 17) | −1.381665 | −1.381592 | −1.381126 | −1.380369 | −1.376523 | −1.346967 | −1.312911 | −1.227406 | −1.106077 | none |
| (44, 17) | −1.381665 | −1.381592 | −1.381126 | −1.380369 | | −1.346942 | −1.312762 | −1.226145 | −1.148670 | none |

There is no sign change in $`(-0.95, 2.95)`$ at any $`D`$ listed, and the controls on $`\mathrm{Im} = 0`$ find 0, 1 and
$`\lambda_{\rm phys}`$ (to $`6\times10^{-3}`$ at 45.05). At 70 the boxes differ by 0.04; at 50 and 45.05 no real zero is
found in $`(-1.4, 2.95)`$ (the phase of det turns up to $`0.19\pi`$ near the pole at $`L = -1`$), so the rate is not
followed below 70. RT at $`D = 4`$ ($`M = 24`$, constraint $`4.6\times10^{-4}`$): $`\lambda = -0.8947 + i\omega`$; a
zero at $`-0.362`$ violates the constraint (0.93) and is no mode. No sign change needed a bisection. Solutions 2 to 5
have no state at finite $`D`$ here; solution 2's at 1000 and 300 fail their controls.

### 3.4 What would make this wrong, and what is not done

- *A shift taken for a branch:* the copy $`L = 0`$ is the constant shift of $`\phi`$ (3.1), simple, and absent from
  $`K`$. `check --mutate=shifts` counts it as a rate and exits 1 (so does `--mutate=swap`).
- *A count whose strip leaves out the opposite parity:* the strip column of 3.2. RT and `growth_count.py` $`M = 5`$ box
  A have edges right of 0 (`--mutate=edge` reads them as left of 0 and exits 1).
- *A rate read at one size:* two blocks everywhere. The spread grows with the solution's number, so only the distance of
  solutions 4 to 7 (at least 0.9) and 8 to 10 (at least 0.75) from 0 is a result, not the rate.
- Not done: solutions 2 to 10 at finite $`D`$; $`D`$ between 4 and 70 and
  between the hp $`D`$; $`D < 4`$; complex opposite-parity pairs (a Hopf-type branch); branches far from an echoing
  solution. Commands: the docstring of `winding_pitchfork.py`; logs: raw `I1333-pitchfork/`
  and `I1333-winding-8-10/`.
