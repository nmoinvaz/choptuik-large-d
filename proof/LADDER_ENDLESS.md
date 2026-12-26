# Does the list of echoing solutions end? (#1326)

**Verdict so far.** For the complex scalar field at D = ∞ the list does not end, given two statements about one explicit
function D, A2 and A3 below. The rest is proved: by hand, with six numerical constants certified in ball arithmetic. For
the real field nothing is proved.

| step | what it says | status |
|---|---|---|
| A0 | the zeros of D are the smooth solutions; D is entire in ξ | *being written* |
| A1 | size and argument of D at ξ = 0 | proved |
| A2 | size and argument of D near one ξ = R | *open here, being written* |
| A3 | an upper bound for \|D\| for complex ξ | *open here, being written* |
| A4 | what that bound is | proved, constants certified (section 3) |
| count | A1 to A4 give infinitely many zeros | proved (section 2) |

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

**Notation.** $`u_\omega=\omega^{-2}\ln|D(\cdot,\omega)|`$. N is the inverse of $`E_1`$, and $`e=E_1(\xi)`$; the open
lower half of the ξ plane near our curves is 0 < Im e < π, and ξ = 0 is Re e = +∞. P is analytic near ξ = 0 with P(0)
= 0, and $`Q_-=P+H`$ with

```math
H(e)=\tfrac12\int_0^\infty\frac{e^{-N}dN}{E_1(N)-e},\qquad \mathrm{Im}\,H>0 .
```

**What this section uses.** R = 2.1, so $`E_1(R)=0.0426`$. V is an explicit function of e, made in section 3.
- **A2.** For ω ≥ ω₀, D(R, ω) ≠ 0 and its argument, followed in ω, is $`\omega^2\pi R/2+o(\omega^2)`$. Here
  $`\pi R/2=\mathrm{Im}\,Q_-(R)`$, the value from below the axis. For every small η > 0,
  $`u_\omega(R-i\eta)\to\mathrm{Re}\,Q_-(R-i\eta)`$.
- **A3.** $`\limsup u_\omega\le V`$, uniformly on compact sets.
- **A4** gives V. On a connected open set $`U_P`$, V = Re P; it contains a full disc about ξ = 0 and all e = r + iy with
  0.72 ≤ r, 0 ≤ y ≤ 1.19. On a connected, simply connected open set $`U_Q`$, V = Re Q₋; it contains 0.05 ≤ r ≤ 0.313,
  0.4 ≤ y ≤ 0.8, and R − iη for small η. For 0 < r ≤ 1, 0 ≤ y ≤ 1.19, V ≤ Re P + max(0, Re H, δ), δ = 0.0077.

**Step 1: the limit.** The family $`u_\omega`$ is bounded above on compact sets by A3, and $`u_\omega(0)\to0`$ by A1,
so it does not tend to −∞. Every sequence ω → ∞ therefore has a subsequence with $`u_\omega\to v`$ in $`L^1_{loc}`$, v
subharmonic, v ≤ V, and $`\limsup u_\omega(z_\omega)\le v(z)`$ when $`z_\omega\to z`$ (Hörmander, *Notions of
Convexity*, Thm. 3.2.12; quoted from memory, *unverified*). Hence v(0) ≥ 0 = V(0), and v(R − iη) = V(R − iη). Both
points are interior points of their sets, where V is harmonic, and v − V ≤ 0 is subharmonic there. By the strong
maximum principle v = Re P on $`U_P`$ and v = Re Q₋ on $`U_Q`$, for every subsequence. In the strip between, v may
depend on the subsequence; only its bounds are used.

**Step 2: the argument where v is harmonic.** *If $`u_\omega\to\mathrm{Re}\,h`$ in $`L^1_{loc}(W)`$ with h analytic,
then along a segment J in W without zeros the argument of D changes by ω²(Δ Im h + o(1)), uniformly in J on compact
sets.* The zeros of D per ω² converge to the measure Δv/2π = 0, so a disc of radius 2r in W has n = o(ω²) of them.
There $`D=e^g\prod(z-z_j)`$, and $`\omega^{-2}\mathrm{Re}\,g\to\mathrm{Re}\,h`$ in $`L^1`$, hence with its derivatives
on the disc of radius r. Each factor $`z-z_j`$ turns by at most π along a segment. ∎

**Step 3: the strip between.** Let r₁ = 0.313, r₂ = 0.72, and let ρ(y) = (1 − |y − 0.6|/ℓ)/ℓ, ℓ = 0.2, be the tent on
[0.4, 0.8]. Its integral is 1 and |ρ′| = 25. For almost every y the segment from r₂ + iy to r₁ + iy has no zero. With
$`w=v-\mathrm{Re}\,P`$ (limits along a subsequence) the change of $`\arg(De^{-\omega^2P})`$ along it, averaged with ρ,
is

```math
\int\rho(y)\int_{r_1}^{r_2}\partial_y\ln|De^{-\omega^2P}|\,dr\,dy=-\omega^2\Big(\iint\rho'(y)\,w\,dr\,dy+o(1)\Big),
```

by the Cauchy–Riemann equations and Fubini; $`\ln|z-z_j|`$ has a locally integrable gradient, so zeros do no harm. For
$`w_0=\max(0,\mathrm{Re}\,H)`$ the same integral is $`\int\rho\,[\mathrm{Im}\,H(r_1+iy)-\mathrm{Im}\,H(b(y)+iy)]\,dy`$.

**Lemma 1 (w is not far below w₀; proved by hand).** *Let B be the disc of radius 0.411 about z₀ = r₂ + iy₀, y₀ = 0.45
or 0.55. Then $`\int_B(w_0-w)_+\le\int_Bw_0+\delta\,|B|/2`$.* w is subharmonic on B and w(z₀) = 0, as z₀ is in
$`U_P`$. So $`\int_Bw\ge0`$. Also w ≤ 0 for r ≥ r₂ and w ≤ w₀ + δ for r < r₂. Now $`(w_0-w)_+=w_0-w+(w-w_0)_+`$. ∎

ρ′ > 0 only for y < 0.6. The two halves of that part of the strip lie in the two discs. For y > 0.6, w ≤ w₀ + δ is
enough. So with $`2\pi c`$ = the gain less the loss,

```math
2\pi c:=\int\rho\,\mathrm{Im}\,H(b(y)+iy)\,dy+\iint\rho'(w-w_0)\,dr\,dy
\ \ge\ 0.466-25\Big[\sum_{j=1,2}\int_{B_j}w_0+\delta|B|+0.2\,\delta\,(r_2-r_1)\Big]\ \ge\ 0.324 .
```

Both numbers are certified (C6 in section 3). They hold for every subsequence, so **c ≥ 0.0516**.

**Step 4: the curve κ.** Let $`\kappa_y`$ run from ξ = 0 along Im e = y to r₁ + iy, then inside $`U_Q`$ to
$`z_1=R-i\eta`$, then straight up to R. On the last piece take $`F=e^{i\theta}De^{-\omega^2Q_-}`$ with the constant θ
that makes F(z₁) real. Its argument changes by at most π(1 + n), n the number of real zeros in [0, η] of
$`G(w)=\tfrac12[F(z_1+iw)+\overline{F(z_1+i\bar w)}]`$, as G = Re F for real w. Here ln|G(0)| = o(ω²) by A2. For |w| ≤
3η, $`\ln|G|\le\omega^2(2\pi\eta+o(1))`$ by A3: above the axis V = Re Q₊, and Re(Q₊ − Q₋) = π Im ξ ≤ 2πη. Jensen's
formula gives n ≤ ω²(2πη + o(1))/ln 3. Adding the pieces and letting η → 0, the change of arg D along $`\kappa_y`$,
averaged over y with ρ, is

```math
\Phi_\kappa(\omega)\le\omega^2\Big(\frac{\pi R}2-2\pi c+o(1)\Big).
```

**Step 5: the count.** Let $`\Phi_0(\omega)`$ be the change of arg D from ξ = 0 to ξ = R along the real axis, for an ω
without a zero there. If from some ω on there is no such ω, there is a solution at every ω, and nothing to prove. So take
ω₁ ≥ ω₀ and Ω > ω₁ of this kind, ω₁ as large as we like.
1. *Below the axis.* The region between $`\kappa_y`$ and [0, R] contains $`M(\omega)\ge0`$ zeros of D(·, ω), and the argument
   principle gives $`2\pi M(\omega)=\Phi_\kappa(\omega)-\Phi_0(\omega)`$. So $`\Phi_0(\Omega)\le\Phi_\kappa(\Omega)`$.
2. *In the real (ξ, ω) plane.* Go around the rectangle 0 ≤ ξ ≤ R, ω₁ ≤ ω ≤ Ω. By A1 and A2 there is no zero on its two
   vertical sides. If it contains infinitely many zeros there is nothing to prove. Otherwise its zeros are isolated, and
   the sum I(Ω) of their indices is

```math
2\pi I(\Omega)=\Phi_0(\omega_1)+[\arg D(R,\cdot)]_{\omega_1}^{\Omega}-\Phi_0(\Omega)-[\arg D(0,\cdot)]_{\omega_1}^{\Omega}
\ \ge\ \frac{\pi R}2\Omega^2-\Phi_\kappa(\Omega)-o(\Omega^2)\ \ge\ 2\pi c\,\Omega^2-o(\Omega^2).
```

Every isolated zero has a finite index. As c > 0, I(Ω) → ∞, so there is a zero above every ω₁. Different (ξ, ω) are
different solutions. ∎

**Theorem 1.** *Given A2 and A3, the complex field has infinitely many smooth solutions with one rotating phase at D =
∞, with 0 < x < 2.1 ω² and with ω above any bound. If N(Ω) counts those with ω ≤ Ω with their index, and there are
finitely many below every Ω, then lim inf N(Ω)/Ω² ≥ 0.0516.*

**In terms of crossings.** Item 1 at Ω and at ω₁ and item 2 together say R₊ − L = M(Ω) − M(ω₁): R₊ zeros come in
through ξ > 0, L leave through κ. The proof never counts L alone. It uses M(Ω) ≥ 0 only, and M(ω₁) is a constant.

## 3. A4: how high a path can stay

**The phase.** For ω → ∞ the slow flow is $`m=-f/C`$. With N = ff\* it gives $`C=e^{\xi-N}`$ and
$`S=\tfrac12e^\xi(E_1(N)-e)`$. Use $`t=E_1(N)=e+2e^{-\xi}S`$, $`n(t)=e^{-N(t)}`$, so $`n'=N`$ and $`N'=-Ne^N`$. The
phase of the fast part is

```math
\psi=-\frac1{4S}+\frac\xi2\ln S+o(1)\ (S\to0),\qquad d\psi=\frac{C\,dS}{4S^2}=\frac{n\,dt}{2(t-e)^2}.
```

The center S = 0 is the pole t = e. n vanishes only at the *tips* $`T_k=2\pi ik`$, where N = ∞. On Re t > 0, N is
2πi-periodic. P = −ψ(∞) and Q₋ = −ψ(T₀), T₀ reached from S > 0 below e; Q₊ is the same above e. Since n(T₀) = 0, one
integration by parts gives Q₋ = P + H(e), and $`-\psi(T_k)=P+H(e-2\pi ik)`$. Also $`Q_--Q_+=i\pi\xi`$, so
Re Q₋ > Re Q₊ for Im ξ < 0, and Im Q₋ = πξ/2 on the real axis.

**The height L\*.** Near the pole {Re ψ < ℓ} is, for ℓ → −∞, a small disc that touches the pole on its S > 0 side. As ℓ
grows its edge, a loop through the pole, moves outward, because dψ ≠ 0. Fix a region Δ around the pole. L\* is the
largest ℓ ≤ Re ψ(∞) up to which all loops stay inside Δ; if T₀ is on the edge of Δ, also ℓ ≤ Re ψ(T₀). V = −L\*. A loop
first touches the edge at a tip, at a corner that points into Δ, or at a **stop**: a point where Re ψ, restricted to the
edge, has a local minimum and grows outward. At any other point the edge nearby is lower and was touched before.

**A4 (proved by hand, with six constants C1 to C6 certified in ball arithmetic).** *Write e = r + iy.*
1. *V = Re P for r ≥ 3.8 and all y, and for 0.72 ≤ r ≤ 3.8, 0 ≤ y ≤ 1.19.*
2. *V = Re Q₋ for 0.05 ≤ r ≤ 0.313, 0.4 ≤ y ≤ 0.8, and for 0.03 ≤ r ≤ 0.05, 0 ≤ y ≤ 0.8. In both, Re H > 0.013. The
   second set contains e(R − iη) for R = 2.1, as $`E_1(2.1)=0.0426`$.*
3. *For 0 < r ≤ 1, 0 ≤ y ≤ 1.19, V ≤ Re P + max(0, Re H(e), δ(r)), where δ(0.30) ≤ 0.0077.*
4. *For 0.4 ≤ y ≤ 0.8, Re H falls in r from r₁ = 0.313 to r₂ = 0.72 with one zero b(y), and Im H(b(y) + iy) ≥ 0.466.*

V is not max(Re P, Re Q₋) at b(y): the tips T₁ and T₋₁ are higher by up to δ there. So the bound of w from below in
step 3 is needed.

**Far out, r ≥ 3.8 (by hand).** Let Δ be Re t > r/2. Here |1 − n| ≤ 0.7 e^{−Re t} for Re t ≥ r/2. Put s = Im(t − e) on
the line Re t = r/2. Then $`\psi(t)-\psi(\infty)=-\frac1{2(t-e)}+\frac12\int_t^\infty\frac{1-n}{(t'-e)^2}dt'`$. The
first term has real part r/(r² + 4s²) > 0. For |s| ≥ r/2 go right from t: the integral is at most $`0.7e^{-r/2}/s^2`$,
and half of it is smaller than r/(8s²). For |s| < r/2 go first up or down to |s| = r/2: half the integral is at most
$`0.35e^{-r/2}(4/r+4/r^2)`$ < 0.07, against 1/(2r) > 0.13 at r = 3.8, and the ratio falls with r. So no loop below Re
ψ(∞) reaches Re t = r/2, on either side of e, and L\* = Re ψ(∞). ∎

**The region Δ for r < 3.8, 0 ≤ y ≤ 1.19.** For r ≥ 1 it is Re t > 0. For r < 1 it is Re t > 0 together with the disc
|t − e| < d = 1.95, cut from T₀ straight away from e. As y + d < π, the disc stays in |Im t| < π. Put α = arg n = −Im N.

**Lemma 2 (proved by hand).** *Re n > 0 for Re t ≥ 0, t ≠ T_k.* On Im N = −π/2, Re N = X,
$`\mathrm{Re}\,t=-\tfrac\pi2\int_X^\infty e^{-\tau}d\tau/(\tau^2+\pi^2/4)<0`$, and α = 0 on t > 0. ∎

**Lemma 3 (circles, proved by hand).** *On a circle |t − e| = ρ inside Δ, cut behind T₀ if ρ > |e|, Re ψ has one local
minimum, at |χ| < π/2, χ = arg(t − e). It grows from there to both ends of the cut, or for ρ < |e| to one maximum.*
*Proof.* $`\partial_\chi\mathrm{Re}\,\psi=-\tfrac12|n/(t-e)|\sin(\alpha-\chi)`$. Where it vanishes r₀ = n/(t − e) is real and
$`\partial_\chi(\alpha-\chi)=(\mathrm{Re}\,N-r_0)/r_0`$. This is negative:
- *r₀ < 0.* Otherwise κ = −Re N ≥ |r₀|, and $`\rho=|n/r_0|\ge e^\kappa/\kappa\ge2.718>d`$. For r ≥ 1 we use ρ ≤ r < 3.8
  only, and there κ ≤ 0.3731 (C1), so $`e^\kappa/\kappa>3.89`$.
- *r₀ > 0.* Otherwise Re N ≥ r₀. Write $`t=e^{-N}J`$, $`J=\int_0^\infty e^{-s}ds/(N+s)`$, so $`e=e^{-N}(J-1/r_0)`$ and
  |J| < 1/r₀. Say Im N < 0; then Im J > 0 and 0 < α < arg t < arg e + π. So J − 1/r₀ is in the second quadrant, and
  arg e lies in (α + π/2, α + π) mod 2π. That contradicts 0 ≤ arg e < π/2. Im N > 0 is the mirror image. If N > 0,
  then e > 0, and $`t<e^{-N}/N`$ gives $`t-e<n/N`$, that is N < r₀.

So α − χ passes each multiple of π at most once, downward. At the ends of the cut α − χ = −arg J, in (0, π) at the lower
one and in (−π, 0) at the upper one: it passes 0 once and no other multiple. For ρ < |e| it falls by 2π from a value in
(0, π). At χ = ∓π/2, Re t = r > 0, so |α| < π/2 and α − χ has the signs ±: the zero is between. ∎

**No loop below L\* goes around the pole.** On the segment from T₀ to e, arg t = arg e and 0 < α < arg e < π/2, so Re
ψ rises from T₀ to the pole on both sides of the pole. (Above e the value at T₀ is −Re Q₊ > −Re Q₋.) So on each full
circle the maximum is above Re ψ(T₀) ≥ L\*, and no loop crosses it. On the other circles the cut or the edge is in the
way.

**Lemma 4 (proved by hand from C1).** *There is no stop on Re t = 0 outside the disc, and none for r ≥ 1.*
*Proof.* On t = iτ let β = arctan(r/|τ − y|). Above e, ∂_τ Re ψ has the sign of sin(α − 2β) and the outward derivative
the sign of cos(α − 2β). As |α| < π/2, a stop needs α = 2β passed upward: $`p=(\tau-y)\tan(\alpha/2)`$ rises through r,
with α > 0 and τ − y > r. With q = tan(α/2), p falls where τ − y > −q/q′. By periodicity take q on (0, π); on (π, 2π)
α < 0. Below e the same holds with −α. C1 says −q/q′ < 1.67, and < 1 where q ≥ 1/1.67. If r < 1, outside the disc
|τ − y| > 1.67. If r ≥ 1 and |τ − y| < 1.67, then q = r/|τ − y| > 1/1.67 and −q/q′ < 1 ≤ r < |τ − y|. ∎

C1 is certified on [0.001, π]. For τ < 0.001, $`-q/q'\le\tau(|N|+2)^2<0.2`$ by hand, from $`Ne^N\,t=1-\int_0^\infty
se^{-s}ds/(N+s)`$.

**The arc, the cut, the corners.** On the arc |t − e| = d behind Re t = 0 there is no stop by Lemma 3. On the cut
$`\int_{T_0}n\,dt=E_1(2N)`$; a second integration by parts with the weight |t − e|⁻² shows Re ψ > Re ψ(T₀) (C2). At
the two corners, where the circle meets Re t = 0, Re ψ(∞) − Re ψ < max(0, Re H(e)) for all r ≤ 1, 0 ≤ y ≤ 1.19 (C3).

**The other tips.** Under the measure $`e^{-N}dN`$, E[t] = ln 2. With Y = 2πk − y, by hand,

```math
2\,\mathrm{Re}\,H(e-2\pi ik)=E\,\frac{t-r}{(t-r)^2+Y^2}\le\frac1{Y^2}\Big(\ln2-\frac{rY^2}{Y^2+r^2}\Big)=:2\delta .
\tag{3.1}
```

It is largest at |Y| = 2π − 1.19, and negative for 0.72 ≤ r ≤ 3.8.

**End of the proof.** The heights left are Re P, Re Q₋ = Re P + Re H(e), and (3.1). Item 3 follows. For item 1, Re H <
0 on the edge of 0.72 ≤ r ≤ 3.9, 0 ≤ y ≤ 1.19 (C4), hence inside. For item 2, Re H > 0.0134 ≥ δ(0) on the edge of the
first set and Re H > 0.15 on the edge of the second (C5). Item 4 is C6. ∎

| constant | what is certified (`geometry`, python-flint, 80 bits) | value |
|---|---|---|
| C1 | −q/q′ on [0.001, π]; the same where q ≥ 1/1.67; Re N on Re t = 0 | ≤ 1.6493; ≤ 0.8291; ≥ −0.3731 |
| C2 | the level behind T₀, all directions, distance up to 1.95 | margin 0.0105 |
| C3 | the corners against max(0, Re H) | no failure on the cover |
| C4 | Re H < 0 on the edge of [0.72, 3.9] × [0, 1.19] | margin 0.045 |
| C5 | Re H > 0.0134 and Re H > 0.15 on the two edges | margins 0.0012, 0.0074 |
| C6 | slope of Re H; Im H at b(y); the loss of step 3; c | ≤ −0.279; ≥ 0.466; ≤ 0.142; ≥ 0.0516 |
