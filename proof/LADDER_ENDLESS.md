# Does the list of echoing solutions end? (#1326)

**Verdict so far.** For the complex scalar field at D = ∞ the question is reduced to four statements, A1 to A4 below.
Given them, there are infinitely many smooth solutions, with frequencies that grow without bound. This reduction is
proved by hand in section 2. A1 is proved. A2, A3 and A4 are being written; until they are here the result is
*conditional* on them. For the real field nothing is proved (section 5).

**Whose problem.** A complex field $`\Phi=|t|^{-i\omega}f`$ whose phase rotates at one frequency is the ansatz of
Hirschmann and Eardley (gr-qc/9412066, known to us by its abstract; gr-qc/9506078 v3, Secs. VI and VII read), here at
κ = 0 and in the limit D = ∞. The equations of that limit and the first three solutions are in
[matter/CSS.md](../matter/CSS.md), sections 7 and 8. Nothing here is claimed to be new.

## 1. The function whose zeros are the solutions

Write $`T=-t`$, $`\varepsilon=1/\omega`$, $`S=\omega^2s/T^2`$ and $`\xi=x/\omega^2`$, where $`x=2A^2`$ is
$`|\Phi_\ell|^2`$ at the center at t = −1. With $`m=f'`$, $`C=c^2`$, $`a=f-2i\varepsilon Sm`$,
$`b=f^*+2i\varepsilon Sm^*`$ the equations $`\Phi_s=\Phi_{\ell\ell}`$, $`c_s=|\Phi_\ell|^2c`$ are, with ' = d/dS,

```math
C'=2ab,\qquad 4\varepsilon^2S^2m'=[C-2i\varepsilon S(2-3i\varepsilon)]\,m+(1-i\varepsilon)f+i\varepsilon S\,aC'/C,
```

and the same for $`m^*`$ with i replaced by −i. The center values are $`f=1`$, $`f^*=\xi`$, $`C=1`$ at S = 0.

A regular center fixes one power series in S. It diverges for almost all (ξ, ω). Its sum along S < 0 is one solution,
which can be continued to S > 0 below or above S = 0. The two continuations differ, for S → 0 along S > 0, by

```math
\delta m\simeq D(\xi,\omega)\,e^{-\omega^2/4S}\,S^{-3/2-i\omega+x/2}.
```

- **D is the function of this note.** It is entire in ξ and analytic in ω > 0.
- **D = 0 with ξ > 0 real is a smooth solution.** Then the partner amplitude, of $`\delta m^*`$, vanishes too, since it
  is −ξ times the complex conjugate of D. The two continuations agree, the sum is single valued and bounded around
  S = 0, and the series converges. The converse is clear. This item is used in both directions.
- **A1 (proved).** At ξ = 0 the equation for f is linear and its series is $`{}_2F_0(i\omega/2,(1+i\omega)/2;;4S/\omega^2)`$,
  so
  $`D(0,\omega)=\pm2\pi i\,(\omega^2/4)^{1/2+i\omega}/[\Gamma(i\omega/2)\,\Gamma((1+i\omega)/2)]`$. It has no zero for
  ω > 0, $`\ln|D(0,\omega)|=O(\omega)`$, and its argument is $`O(\omega\ln\omega)`$.

## 2. From the size of D to the number of solutions

**Notation.** $`u_\omega=\omega^{-2}\ln|D(\cdot,\omega)|`$. N is the inverse of $`E_1`$, and $`e=E_1(\xi)`$; the open lower
half of the ξ plane near our curves is 0 < Im e < π, and ξ = 0 is Re e = +∞. P is analytic near ξ = 0 with P(0) = 0,
and $`Q_-=P+H`$ with

```math
H(e)=\tfrac12\int_0^\infty\frac{e^{-N}dN}{E_1(N)-e},\qquad \mathrm{Im}\,H>0 .
```

**What is assumed in this section.** R > 0 is one real number.
- **A2.** For ω ≥ ω₀, D(R, ω) ≠ 0 and its argument, followed in ω, is $`\omega^2\pi R/2+o(\omega^2)`$. Here
  $`\pi R/2=\mathrm{Im}\,Q_-(R)`$, the value from below the axis.
- **A3.** $`\limsup u_\omega\le V`$, uniformly on compact sets, with V the explicit function of A4; and for every
  small η > 0, $`u_\omega(R-i\eta)\to\mathrm{Re}\,Q_-(R-i\eta)`$.
- **A4.** There are 0 < y₁ < y₂ < π and r₁ < r₂ such that V = Re P on a connected open set $`U_P`$ that contains a full
  disc about ξ = 0 and all e = r + iy with r ≥ r₂, y₁ ≤ y ≤ y₂; and V = Re Q₋ on a connected, simply connected open set
  $`U_Q`$ in the lower half plane that contains r₁ + iy, y₁ ≤ y ≤ y₂, and R − iη for all small η. Between them,
  $`V\le\mathrm{Re}\,P+\max(\mathrm{Re}\,H,\delta)`$, and Re H changes sign once on each line, at r = b(y).

**Step 1: the limit.** The family $`u_\omega`$ is bounded above on compact sets by A3, and $`u_\omega(0)\to0`$ by A1, so it
does not tend to −∞. Every sequence ω → ∞ therefore has a subsequence with $`u_\omega\to v`$ in $`L^1_{loc}`$, v subharmonic,
v ≤ V, and $`\limsup u_\omega(z_\omega)\le v(z)`$ when $`z_\omega\to z`$ (Hörmander, *Notions of Convexity*, Thm. 3.2.12;
quoted from memory, *unverified*). Hence v(0) ≥ 0 = V(0), and v(R − iη) = V(R − iη). Both points are interior points of
their sets, where V is harmonic, and v − V ≤ 0 is subharmonic there. By the strong maximum principle v = Re P on
$`U_P`$ and v = Re Q₋ on $`U_Q`$. These limits do not depend on the subsequence, so there the whole family converges.
In the strip between, v may depend on the subsequence; only its bounds are used.

**Step 2: the argument where v is harmonic.** *If $`u_\omega\to\mathrm{Re}\,h`$ in $`L^1_{loc}(W)`$ with h analytic, then
along a segment J in W without zeros the argument of D changes by ω²(Δ Im h + o(1)), uniformly in J on compact sets.*
The zeros of D per ω² converge to the measure Δv/2π = 0, so a disc of radius 2r in W has n = o(ω²) of them. There
$`D=e^g\prod(z-z_j)`$, and $`\omega^{-2}\mathrm{Re}\,g\to\mathrm{Re}\,h`$ in $`L^1`$, hence with its derivatives on the
disc of radius r. Each factor $`z-z_j`$ turns by at most π along a segment. ∎

**Step 3: the strip between.** Let ρ ≥ 0 be smooth on (y₁, y₂) with compact support and integral 1. For almost every y the
segment from r₂ + iy to r₁ + iy has no zero. With $`w=v-\mathrm{Re}\,P`$ (limits along a subsequence) the change of
$`\arg(De^{-\omega^2P})`$ along it, averaged with ρ, is

```math
\int\rho(y)\int_{r_1}^{r_2}\partial_y\ln|De^{-\omega^2P}|\,dr\,dy=-\omega^2\Big(\iint\rho'(y)\,w\,dr\,dy+o(1)\Big),
```

by the Cauchy–Riemann equations and Fubini; $`\ln|z-z_j|`$ has a locally integrable gradient, so zeros do no harm.
For $`w_0=\max(0,\mathrm{Re}\,H)`$ the same integral is
$`\int\rho\,[\mathrm{Im}\,H(r_1+iy)-\mathrm{Im}\,H(b(y)+iy)]\,dy`$.

**Step 4: the curve κ.** Let $`\kappa_y`$ run from ξ = 0 along Im e = y to r₁ + iy, then inside $`U_Q`$ to R − iη, then straight
up to R. On the last piece D has at most C(η)ω² sign changes of its real part, C(η) → 0 as η → 0 (Jensen's formula in
discs of radius 4η about R − iη, where $`V-\mathrm{Re}\,Q_-=O(\eta)`$). Adding the pieces, the argument of D changes along
$`\kappa_y`$, averaged over y, by at most

```math
\Phi_\kappa(\omega)\le\omega^2\Big(\frac{\pi R}2-2\pi c+o(1)\Big),\qquad
2\pi c=\int\rho(y)\,\mathrm{Im}\,H(b(y)+iy)\,dy-\iint|\rho'|\,|w-w_0|\,dr\,dy .
```

**Step 5: the count.** Let $`\Phi_0(\omega)`$ be the change of arg D from ξ = 0 to ξ = R along the real axis, for an ω
without a zero there.
1. *Below the axis.* The region between $`\kappa_y`$ and [0, R] contains $`M(\omega)\ge0`$ zeros of D(·, ω), and the argument
   principle gives $`2\pi M(\omega)=\Phi_\kappa(\omega)-\Phi_0(\omega)`$. So $`\Phi_0(\Omega)\le\Phi_\kappa(\Omega)`$.
2. *In the real (ξ, ω) plane.* Go around the rectangle 0 ≤ ξ ≤ R, ω₀ ≤ ω ≤ Ω. By A1 and A2 there is no zero on its two
   vertical sides. If it contains infinitely many zeros there is nothing to prove. Otherwise its zeros are isolated, and
   the sum I(Ω) of their indices is

```math
2\pi I(\Omega)=\Phi_0(\omega_0)+[\arg D(R,\cdot)]_{\omega_0}^{\Omega}-\Phi_0(\Omega)-[\arg D(0,\cdot)]_{\omega_0}^{\Omega}
\ \ge\ \frac{\pi R}2\Omega^2-\Phi_\kappa(\Omega)-o(\Omega^2)\ \ge\ 2\pi c\,\Omega^2-o(\Omega^2).
```

Every isolated zero has a finite index. So if c > 0, I(Ω) → ∞ and there are infinitely many real zeros (ξ, ω) with
0 < ξ < R, with ω unbounded. Different (ξ, ω) are different solutions. ∎

**Proposition 1 (proved by hand).** *If A1 to A4 hold with c > 0, the complex field has infinitely many smooth solutions
with one rotating phase at D = ∞, and their number with frequency below Ω, counted with index, is at least
(c − o(1)) Ω².*

**In terms of crossings.** Item 1 at Ω and at ω₀ and item 2 together say R₊ − L = M(Ω) − M(ω₀): R₊ zeros come in
through ξ > 0, L leave through κ. The proof never counts L alone. It uses M(Ω) ≥ 0 only, and M(ω₀) is a constant.
