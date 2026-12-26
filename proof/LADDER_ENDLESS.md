# Does the list of echoing solutions end? (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction; not checked by a mathematician.

**Verdict.** For the complex scalar field at D = ∞ the list does not end. There are infinitely many smooth solutions
with one rotating phase, with frequencies above any bound (Theorem 1). *Smooth* is proved from the center out to S = 28
for large ω, and not for all S. The bound on how fast the list grows is for the sum of the indices of the zeros of D,
not for the number of solutions. The proof is by hand, with six numerical constants certified in ball arithmetic. An
independent review with its own program found no error ([LADDER_ENDLESS_REVIEW.md](LADDER_ENDLESS_REVIEW.md)); the gaps
it names in the text have been filled in since, and that text (the paragraph after Lemma 7, the last sentence of A3,
Lemma 11's use of both) has not been reviewed again. For the real field nothing is proved.

| step | what it says | status |
|---|---|---|
| A0 | the zeros of D are the smooth solutions; D is entire in ξ | proved (section 4) |
| A1 | size and argument of D at ξ = 0 | proved |
| A2 | size and argument of D near one ξ = R | proved (section 5) |
| A3 | an upper bound for \|D\| for complex ξ, uniform also near ξ = 0 | proved (section 4) |
| A4 | what that bound is | proved, constants certified (section 3) |
| count | A0 to A4 give a zero of D above every ω | proved (section 2) |
| range | for large ω these solutions are smooth for 0 ≤ S ≤ 28 | proved (section 5) |

**Whose problem.** A complex field $`\Phi=|t|^{-i\omega}f`$ whose phase rotates at one frequency is the ansatz of
Hirschmann and Eardley (gr-qc/9412066, known to us by its abstract; gr-qc/9506078 v3, Secs. VI and VII read), here at
κ = 0 and in the limit D = ∞. The equations of that limit and the first three solutions are in
[matter/CSS.md](../matter/CSS.md), sections 7 and 8. Nothing here is claimed to be new.

## 1. The function whose zeros are the solutions

**The equations.** Write $`T=-t`$, $`S=\omega^2s/T^2`$ and $`\xi=x/\omega^2`$, where $`x=2A^2`$ is $`|\Phi_\ell|^2`$
at the center at t = −1. For a real solution f\* is ξ times the conjugate of f; in general it is a second unknown
function. Put C = c², $`a=f-\frac{2iS}\omega f'`$, $`b=f^*+\frac{2iS}\omega f^{*\prime}`$, ' = d/dS. Then
$`\Phi_s=\Phi_{\ell\ell}`$, $`c_s=|\Phi_\ell|^2c`$ are, exactly (checked symbolically, `derive`),

```math
f'=\frac{i\omega(a-f)}{2S},\quad a'=\frac{\omega^2C}{4S^2}(a-f)+\frac{a^2b}C-\frac{1+i\omega}{2S}a,\quad C'=2ab,\tag{1.1}
```

with the same equations for (f\*, b) with −i for i. The center is f = 1, f\* = ξ, C = 1 at S = 0. With u = a/f, v =
b/f\* and N = ff\* the function f drops out:

```math
u'=\frac{\omega^2C}{4S^2}(u-1)+\frac{Nu^2v}C-\frac{u+i\omega u^2}{2S},\quad N'=\frac{i\omega N(u-v)}{2S},\quad C'=2Nuv,\tag{1.2}
```

and v′ is u′ with u and v exchanged and −i for i. *Smooth* means here: analytic at S = 0. This is the selection rule of
matter/CSS.md, section 8. S = ω²s/T² with s = r²/2n, so S = 0 is all r of order 1, with the light cone, and S of order 1
is r of order √D. Out there the solution could still end at a finite S (section 7).

**The function D.** The center values fix one power series in S. It diverges for almost all (ξ, ω). But there is
exactly one solution on small S < 0 that is bounded and has the center values at S = 0 (section 4). Continue it to S >
0 below S = 0, call this $`y_-`$, and above, $`y_+`$. Both have the center values again at S → 0⁺, and

```math
u_--u_+\simeq D(\xi,\omega)\,E(S)\,S^{-i\omega},\qquad v_--v_+\simeq D^*(\xi,\omega)\,E(S)\,S^{i\omega},\qquad
E=e^{-\omega^2/4S}S^{x/2-1/2}\qquad(S\to0^+).
```

**A0 (proved in section 4).** (a) D and D\* are entire in ξ and analytic in ω > 0. (b) If D = D\* = 0 at (ξ, ω), the
solution is analytic at S = 0. (c) For real ξ, D\* is minus the complex conjugate of D. *So for real ξ > 0 the zeros
of D are exactly the smooth solutions.*

**A1 (proved).** At ξ = 0 the equation for f is linear with the series
$`{}_2F_0(i\omega/2,(1+i\omega)/2;;4S/\omega^2)`$, so
$`D(0,\omega)=2\pi(\omega^2/4)^{i\omega}/[\Gamma(i\omega/2)\,\Gamma((1+i\omega)/2)]`$. It has no zero for ω > 0,
ln|D(0, ω)| = O(ω), and its argument is O(ω ln ω).

## 2. From the size of D to the number of solutions

**Notation.** $`u_\omega=\omega^{-2}\ln|D(\cdot,\omega)|`$. N is the inverse of $`E_1`$, and $`e=E_1(\xi)`$; the open
lower half of the ξ plane near our curves is 0 < Im e < π, and ξ = 0 is Re e = +∞. P is analytic near ξ = 0 with P(0) =
0, and $`Q_-=P+H`$ with

```math
H(e)=\tfrac12\int_0^\infty\frac{e^{-N}dN}{E_1(N)-e},\qquad \mathrm{Im}\,H>0 .
```

**What this section uses.** R = 2.1, so $`E_1(R)=0.0426`$. V is an explicit function of e, made in section 3.
- **A2.** For ω ≥ ω₀, D(R, ω) ≠ 0 and its argument, followed in ω, is $`\omega^2\pi R/2+o(\omega^2)`$. Here
  $`\pi R/2=\mathrm{Im}\,Q_-(R)`$, the value from below the axis. For every small η > 0,
  $`u_\omega(R-i\eta)\to\mathrm{Re}\,Q_-(R-i\eta)`$.
- **A3.** For each ξ₀ in an open set W that holds all points used below, and each h > 0: $`u_\omega\le V(\xi_0)+h`$ for
  ξ near ξ₀ and ω large. V need not be continuous.
- **A4** gives V. On a connected open set $`U_P`$, V = Re P; it contains a full disc about ξ = 0 and all e = r + iy
  with 0.72 ≤ r, 0 ≤ y ≤ 1.19. On a connected, simply connected open set $`U_Q`$, V = Re Q₋; it contains 0.05 ≤ r ≤
  0.313, 0.4 ≤ y ≤ 0.8, and R − iη for small η. For 0 < r ≤ 1, 0 ≤ y ≤ 1.19, V ≤ Re P + max(0, Re H, δ), δ = 0.0077.

**Step 1: the limit.** The family $`u_\omega`$ is bounded above on compact sets by A3, and $`u_\omega(0)\to0`$ by A1,
so it does not tend to −∞. Every sequence ω → ∞ therefore has a subsequence with $`u_\omega\to v`$ in $`L^1_{loc}`$, v
subharmonic, v ≤ V at every point, and $`\limsup u_\omega(z_\omega)\le v(z)`$ when $`z_\omega\to z`$ (Hörmander, *The
Analysis of Linear Partial Differential Operators I*, Theorem 4.1.9; the book was not opened, the theorem is taken as
quoted in arXiv:1210.0834, (69)). Hence
v(0) ≥ 0 = V(0), and v(R − iη) = V(R − iη). Both points are interior points of their sets, where V is harmonic, and v −
V ≤ 0 is subharmonic there. By the strong maximum principle v = Re P on $`U_P`$ and v = Re Q₋ on $`U_Q`$, for every
subsequence. In the strip between, v may depend on the subsequence; only its bounds are used.

**Step 2: the argument where v is harmonic.** *If $`u_\omega\to\mathrm{Re}\,h`$ in $`L^1_{loc}(W)`$ with h analytic,
then along a segment J, or a fixed smooth arc, in W without zeros the argument of D changes by ω²(Δ Im h + o(1)),
uniformly in J on compact sets.* The zeros of D per ω² converge to the measure Δv/2π = 0, so a disc of radius 2r in W
has n = o(ω²) of them. There $`D=e^g\prod(z-z_j)`$, and $`\omega^{-2}\mathrm{Re}\,g\to\mathrm{Re}\,h`$ in $`L^1`$,
hence with its derivatives on the disc of radius r. Each factor $`z-z_j`$ turns by at most π along a segment, and by a
bounded angle along a smooth arc. ∎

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
\ \ge\ 0.468-25\Big[\sum_{j=1,2}\int_{B_j}w_0+\delta|B|+0.2\,\delta\,(r_2-r_1)\Big]\ \ge\ 0.321 .
```

Both numbers are certified (C6 in section 3). They hold for every subsequence, so **c ≥ 0.051**.

**Step 4: the curve κ.** Let $`\kappa_y`$ run from ξ = 0 along Im e = y to r₁ + iy, then inside $`U_Q`$ to
$`z_1=R-i\eta`$, then straight up to R. On the last piece take $`F=e^{i\theta}De^{-\omega^2Q_-}`$ with the constant θ
that makes F(z₁) real. Its argument changes by at most π(1 + 2n), if zeros of F on the way are passed on a small half
circle. Here n is the number of real zeros in [0, η], with multiplicity, of
$`G(w)=\tfrac12[F(z_1+iw)+\overline{F(z_1+i\bar w)}]`$, as G = Re F for real w. Here ln|G(0)| = o(ω²) by A2. For |w| ≤
3η, $`\ln|G|\le\omega^2(2\pi\eta+o(1))`$ by A3: above the axis V = Re Q₊, and Re(Q₊ − Q₋) = π Im ξ ≤ 2πη. Jensen's
formula gives n ≤ ω²(2πη + o(1))/ln 3. Adding the pieces and letting η → 0, the change of arg D along $`\kappa_y`$,
averaged over y with ρ, is

```math
\Phi_\kappa(\omega)\le\omega^2\Big(\frac{\pi R}2-2\pi c+o(1)\Big).
```

**Step 5: the count.** Let $`\Phi_0(\omega)`$ be the change of arg D from ξ = 0 to ξ = R along the real axis, for an ω
without a zero there. If from some ω on there is no such ω, there is a solution at every ω, and nothing to prove. So
take ω₁ ≥ ω₀ and Ω > ω₁ of this kind, ω₁ as large as we like.
1. *Below the axis.* The region between $`\kappa_y`$ and [0, R] contains $`M(\omega)\ge0`$ zeros of D(·, ω), and the
   argument principle gives $`2\pi M(\omega)=\Phi_\kappa(\omega)-\Phi_0(\omega)`$. So
   $`\Phi_0(\Omega)\le\Phi_\kappa(\Omega)`$.
2. *In the real (ξ, ω) plane.* Go around the rectangle 0 ≤ ξ ≤ R, ω₁ ≤ ω ≤ Ω. By A1 and A2 there is no zero on its two
   vertical sides. If it contains infinitely many zeros there is nothing to prove. Otherwise its zeros are isolated,
   and the sum I(Ω) of their indices is

```math
2\pi I(\Omega)=\Phi_0(\omega_1)+[\arg D(R,\cdot)]_{\omega_1}^{\Omega}-\Phi_0(\Omega)-[\arg D(0,\cdot)]_{\omega_1}^{\Omega}
\ \ge\ \frac{\pi R}2\Omega^2-\Phi_\kappa(\Omega)-o(\Omega^2)\ \ge\ 2\pi c\,\Omega^2-o(\Omega^2).
```

Every isolated zero has a finite index. As c > 0, I(Ω) → ∞, so there is a zero above every ω₁. Different (ξ, ω) are
different solutions. ∎

**Theorem 1.** *(a) Above every ω there is a zero of D with 0 < ξ < 2.1. So at D = ∞ the complex
field has infinitely many solutions with one rotating phase and 0 < x < 2.1 ω² that are smooth at S = 0. From some ω on
they are smooth for 0 ≤ S ≤ 28 (Lemma 11). (b) Let N(Ω) be the sum of the indices of the
zeros of D in 0 < ξ < 2.1, ω ≤ Ω. If they are finitely many for every Ω, then lim inf N(Ω)/Ω² ≥ 0.051.*

**Remark on the index (proved).** D is analytic in ξ but not in ξ + iω, so an index can have either sign, and N(Ω) is
not a number of solutions. But *the index of an isolated zero (ξ₀, ω₀) is at most the multiplicity m of ξ₀ as a zero of
D(·, ω₀)*. For ω near ω₀ a small disc about ξ₀ holds m zeros of D(·, ω). As in item 1, now with a lower half circle in
the place of κ, the index is the number of them below the axis just after ω₀, less the number just before. ∎ So the
solutions with ω ≤ Ω, *each counted m times*, are at least (0.051 − o(1))Ω². That m = 1 is not proved.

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

**The height L\*.** Near the pole {Re ψ < ℓ} is, for ℓ → −∞, a small disc that touches the pole on its S > 0 side. As
ℓ grows its edge, a loop through the pole, moves outward, because dψ ≠ 0. Fix a region Δ around the pole. L\* is the
largest ℓ ≤ Re ψ(∞) up to which all loops stay inside Δ; if T₀ is on the edge of Δ, also ℓ ≤ Re ψ(T₀). V = −L\*. A
loop first touches the edge at a tip, at a corner that points into Δ, or at a **stop**: a point where Re ψ, restricted
to the edge, has a local minimum and grows outward. At any other point the edge nearby is lower and was touched
before.

**A4 (proved by hand, with six constants C1 to C6 certified in ball arithmetic).** *Write e = r + iy.*
1. *V = Re P for r ≥ 3.8 and all y, and for 0.72 ≤ r ≤ 3.8, 0 ≤ y ≤ 1.19.*
2. *V = Re Q₋ for 0.05 ≤ r ≤ 0.313, 0.4 ≤ y ≤ 0.8, and for 0.03 ≤ r ≤ 0.05, 0 ≤ y ≤ 0.8. In both, Re H > 0.013. The
   second set contains e(R − iη) for R = 2.1, as $`E_1(2.1)=0.0426`$.*
3. *For 0 < r ≤ 1, 0 ≤ y ≤ 1.19, V ≤ Re P + max(0, Re H(e), δ(r)), where δ(0.30) ≤ 0.0077.*
4. *For 0.4 ≤ y ≤ 0.8, Re H falls in r from r₁ = 0.313 to r₂ = 0.72 with one zero b(y), and Im H(b(y) + iy) ≥ 0.468.*

V is not max(Re P, Re Q₋) at b(y): the tips T₁ and T₋₁ are higher by up to δ there. So the bound of w from below in
step 3 is needed.

**Far out, r ≥ 3.8 (by hand).** Let Δ be Re t > r/2. Here |1 − n| ≤ 0.7 e^{−Re t} for Re t ≥ r/2. Put s = Im(t − e) on
the line Re t = r/2. Then $`\psi(t)-\psi(\infty)=-\frac1{2(t-e)}+\frac12\int_t^\infty\frac{1-n}{(t'-e)^2}dt'`$. The
first term has real part r/(r² + 4s²) > 0. For |s| ≥ r/2 go right from t: the integral is at most $`0.7e^{-r/2}/s^2`$,
and half of it is smaller than r/(8s²). For |s| < r/2 go first up or down to |s| = r/2: half the integral is at most
$`0.35e^{-r/2}(4/r+4/r^2)`$ < 0.07, against 1/(2r) > 0.13 at r = 3.8, and the ratio falls with r. So no loop below Re
ψ(∞) reaches Re t = r/2, on either side of e. Nor does one go around the pole: at t = e − ϱ, ϱ ≤ r/2, take the integral
along a quarter circle about e and then to the right. Half of it is at most $`0.35e^{-r/2}(1+\pi/2)/\varrho`$ <
0.14/ϱ, against 1/2ϱ. So L\* = Re ψ(∞). ∎

**The region Δ for r < 3.8, 0 ≤ y ≤ 1.19.** For r ≥ 1 it is Re t > 0. For r < 1 it is Re t > 0 together with the disc
|t − e| < d = 1.95, cut from T₀ straight away from e. As y + d < π, the disc stays in |Im t| < π. Put α = arg n = −Im
N.

**Lemma 2 (proved by hand).** *Re n > 0 for Re t ≥ 0, t ≠ T_k.* On Im N = −π/2, Re N = X,
$`\mathrm{Re}\,t=-\tfrac\pi2\int_X^\infty e^{-\tau}d\tau/(\tau^2+\pi^2/4)<0`$, and α = 0 on t > 0. ∎

**Lemma 3 (circles, proved by hand).** *On a circle |t − e| = ρ inside Δ, cut behind T₀ if ρ > |e|, Re ψ has one local
minimum, at |χ| < π/2, χ = arg(t − e). It grows from there to both ends of the cut, or for ρ < |e| to one maximum.*
*Proof.* $`\partial_\chi\mathrm{Re}\,\psi=-\tfrac12|n/(t-e)|\sin(\alpha-\chi)`$. Where it vanishes r₀ = n/(t − e) is
real and $`\partial_\chi(\alpha-\chi)=(\mathrm{Re}\,N-r_0)/r_0`$. This is negative:
- *r₀ < 0.* Otherwise κ = −Re N ≥ |r₀|, and $`\rho=|n/r_0|\ge e^\kappa/\kappa\ge2.718>d`$. For r ≥ 1 we use ρ ≤ r <
  3.8 only, and there κ ≤ 0.3731 (C1), so $`e^\kappa/\kappa>3.89`$.
- *r₀ > 0.* Otherwise Re N ≥ r₀. Write $`t=e^{-N}J`$, $`J=\int_0^\infty e^{-s}ds/(N+s)`$, so $`e=e^{-N}(J-1/r_0)`$ and
  |J| < 1/r₀. Say Im N < 0; then Im J > 0 and 0 < α < arg t < arg e + π. So J − 1/r₀ is in the second quadrant, and
  arg e lies in (α + π/2, α + π) mod 2π. That contradicts 0 ≤ arg e < π/2. Im N > 0 is the mirror image. If N > 0,
  then e > 0, and $`t<e^{-N}/N`$ gives $`t-e<n/N`$, that is N < r₀.

So α − χ passes each multiple of π at most once, downward. At the ends of the cut α − χ = −arg J, in (0, π) at the
lower one and in (−π, 0) at the upper one: it passes 0 once and no other multiple. For ρ < |e| it falls by 2π from a
value in (0, π). At χ = ∓π/2, Re t = r > 0, so |α| < π/2 and α − χ has the signs ±: the zero is between. ∎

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
| C6 | slope of Re H; Im H at b(y); the loss of step 3; c | ≤ −0.280; ≥ 0.468; ≤ 0.147; ≥ 0.0511 |

## 4. Slow solutions: proof of A0 and A3

**Coordinates.** Let N₀, C₀ be the slow flow of section 3 and N = N₀e^ν, C = C₀e^γ. Put τ = ω²ψ,
$`r_0=2S/(\omega C_0)`$, G₀ = N₀r₀², η = r₀/ω, Q = G₀uve^{ν−γ}. Then (1.2) is exactly

```math
\begin{aligned}u_\tau&=e^\gamma(u-1)+u(Q-\eta-ir_0u),&\quad \nu_\tau&=ir_0(u-v)+2r_0^2,\\
v_\tau&=e^\gamma(v-1)+v(Q-\eta+ir_0v),&\quad \gamma_\tau&=2Q-2G_0,\end{aligned}\qquad (r_0)_\tau=2r_0(\eta-G_0).\tag{4.1}
```

A path is *damped* if Re ψ falls along it at a rate at least κ|dψ|, κ > 0. Write U = u − 1 − ir₀, V = v − 1 + ir₀.

**Lemma 5 (slow solutions, proved).** *Let K be a compact set of ξ, with a damped path from S = 0⁻ for each, of
bounded length in S, on which N₀ and 1/C₀ are bounded. Then for ω ≥ ω₀ there is exactly one solution of (4.1) on the
path with bounded u, v and with ν = γ = 0 at S = 0. It has |U| + |V| ≤ B|S|/ω² and |ν| + |γ| ≤ B|S|²/ω² there. It is
analytic in ξ. B and ω₀ depend on K, κ and the bounds only. A path may also return to S = 0⁺; then ν = γ = 0 there as
well.* *Proof.* η, r₀², G₀ and (r₀)_τ are O(|S|/ω²), so U_τ = e^γU + O(|S|/ω²) + O(|r₀|)(|U| + |γ|) + O(G₀)|ν|.
Integrate from the start. The kernel has size $`e^{\mathrm{Re}(\tau-\tau')/2}`$, and dτ = ω²C₀dS/4S², so its integral
is bounded, also with the weight |S′/S|. This gives the bound of U and V. Their main terms are equal, being even in
r₀. So |U − V| = O(|S|²/ω³) + O(|r₀|)(|ν| + |γ|). By (4.1) ν_τ = ir₀(U − V) exactly, |r₀dτ| = ω|dS|/2|S| and |G₀dτ| =
|N₀dS/C₀|, so

```math
|d\nu|+|d\gamma|\le B\,(|S|\omega^{-2}+|\nu|+|\gamma|)\,|dS| .
```

Gronwall's lemma bounds ν and γ. The same estimates for the difference of two candidates, with a weight e^{−λ·length}
for ν and γ, make the map a contraction. At a return to S = 0 a path can be shrunk to S = 0 through damped paths, so
its end values are the center's. ∎

For *fixed* ω the lemma holds on |S| ≤ s₁(ω, K), with |S| as the small parameter, C₀ = 1 and r₀ = 2S/ω. The path runs
from S < 0 to S > 0 close to a small half circle, below or above, so that it is damped. This defines y₋ and y₊.

**Lemma 6 (differences, proved).** *Let y₁, y₂ be two solutions with the bounds of Lemma 5 on a damped path from S₀ to
S = 0⁺, which ends along real S, and with center values at 0⁺. Then the difference has amplitudes D₁₂, D₁₂\* as in
section 1, both 0 only if y₁ = y₂, and*

```math
|D_{12}|+|D_{12}^*|\le e^{B\omega}\,\big|e^{-\omega^2\psi(S_0)}\big|\,(|\delta u|+|\delta v|)(S_0).
```

*Proof.* The difference solves a linear system. Seek δν and δγ as X·(δu, δv). X obeys a Riccati equation in which,
going away from 0⁺, −e^γX damps. So there is one bounded X, of size O(|r₀| + |G₀|). A difference that vanishes at 0⁺
lies on this graph, because the distance from it satisfies an equation without a fast term. What is left is

```math
\delta u_\tau=[e^\gamma+2Q-\eta-2ir_0u+\epsilon]\,\delta u+[uQ/v+\epsilon]\,\delta v,\qquad
\delta v_\tau=[e^\gamma+2Q-\eta+2ir_0v+\epsilon]\,\delta v+[vQ/u+\epsilon]\,\delta u,\tag{4.2}
```

ε = O(|r₀|³ + |G₀|^{3/2}). Here $`2ir_0d\tau=i\omega\,dS/S`$, ηdτ = dS/2S, and e^γ − 1, Q, r₀U and ε are O(|S|²/ω²),
so they integrate to O(1). On the last part S is real and $`|S^{\pm i\omega}|=1`$. ∎

**Proof of A0.** (a) Lemma 5 for fixed ω, on any compact set of ξ, and the limit in Lemma 6 is uniform. (b) If D =
D\* = 0, then y₋ = y₊ for small S > 0. So the solution is single valued and bounded around S = 0, hence analytic.
Conversely an analytic solution is y₋ and y₊, by uniqueness. (c) For real ξ, if (u, v, N, C)(S) solves (1.2), so do the
conjugates of (v, u, N, C) at $`\bar S`$, with the same center. So u₊ is the conjugate of v₋ for S > 0, and u₋ − u₊ is
minus the conjugate of v₋ − v₊. ∎

**A3 (proved).** *Let W be the set of ξ with e in {0 < r, |y| ≤ 1.19} or r ≥ 3.8, with ξ = 0. On W let V be the function
of section 3, and for y < 0 its mirror image, with Q₊ for Q₋. For every ξ₀ in W and h > 0 there are ω₀ and a disc about
ξ₀ with $`u_\omega\le V(\xi_0)+h`$ for ξ in the disc and ω ≥ ω₀. If ξ₀ is real, then for ω ≥ ω₀ and real ξ in the disc
the two solutions y₋ and y₊ obey the bounds of Lemma 5, so are finite, at every real S > 0 with ψ(S) ≤ L\* − h.* W holds
all of $`U_P`$, $`U_Q`$, the strip, the discs of Lemma 1, and the disc |w| ≤ 3η of step 4. *Proof.* Let L = L\* − h/3 at
ξ₀. By section 3 the loops below L\* fill a region where S is an analytic function of ψ on Re ψ < L\*, and S → 0 for ψ →
∞. In the ψ plane S = 0⁻ is +∞, and a small disc about S = 0 is the outside of a large disc. Start from S = 0⁻ in this
disc and go around S = 0 below, on a straight line in ψ on which Re ψ falls, until Re ψ = L. Then go almost straight in
ψ, with Re ψ falling slowly, to the point S₀ with ψ = L − h/3. Do the same above S = 0. Both paths are damped and stay
away from the tips. By Lemma 5 y₋ and y₊ are both within B/ω² of the same slow flow at S₀. From S₀ go on to 0⁺, with Re
ψ falling. Lemma 6 gives |D| ≤ exp(−ω²(L\* − 2h/3) + Bω) at ξ₀. The same paths serve for all ξ near ξ₀, with a loss
below h/3, since N₀, C₀ and ψ are continuous in ξ at fixed S. For the last sentence end the first path elsewhere: from
the point with Re ψ = L a straight line in ψ leads to ψ(S), which is real and at most L\* − h < L, so Re ψ falls along
it and it is damped. Near S = 0 the small half circle of Lemma 5 does. All this holds at ξ₀ = 0 too, where N₀ = 0, C₀ =
1, ψ = −1/4S, L\* = 0 and S₀ = 3/8h: the pole t = e goes to infinity there, but nothing happens in S. ∎

## 5. A2: the size and the argument of D at ξ = R

**Set-up.** ξ is R = 2.1 or a point near it with Im ξ ≤ 0. So e is near 0.0426, and T₀ is the lowest tip. Write
$`\psi_\mp=-Q_\mp`$ for the value of ψ at T₀ from below and from above. The idea: compare y₋ and y₊ with one reference
solution that is slow *behind* T₀, seen from the pole. Each of the two differences is born at the tip, where it solves
an explicit limit problem.

**Lemma 7 (geometry, proved).** *There is h₀ > 0 such that, for ξ near R, S is an analytic function of ψ on the half
plane $`\mathrm{Re}\,\psi\lt\mathrm{Re}\,\psi_-+h_0`$ without two cuts, from ψ₋ and from ψ₊ to the right. The lower side
of the lower cut is the segment from T₀ to e, seen from below. Its upper side is the cut of section 3 behind T₀, seen
from below.*

*Proof.* Take ξ = R and let the loops of section 3 grow past T₀. At a level just above ψ₋ they are three arcs. Two go
from the pole to the segment from T₀ to e, on which Re ψ rises from T₀ to e. The third goes around from one side of the
cut behind T₀ to the other. On the cut Re ψ > Re ψ₋ by C2, and it rises near T₀, where dψ ≈ N₀|t||dt|/2e². So for small
h₀ the third arc ends close to T₀. The other obstacles are higher than T₀ by at least Re H − max(0, corners, δ) > 0
(C3, C5). For ξ near R all this persists. ∎

**Other values of ξ.** Lemmas 7 to 10 are stated near R, and Lemma 11 uses them near every real ξ₀ in X = {0 < ξ ≤ R, Re
H(e) ≥ 0.0088}. Their proofs use of ξ₀ only this:
- ξ₀ is real, so 0 < e. On X, E₁(2.1) = 0.0426 ≤ e < E₁(ln 2) = 0.379, as shown below. So the circles about e of radius
  up to e lie in Δ, and Lemma 3 holds on them.
- Re ψ > Re ψ₋ on the cut behind T₀. C2 certifies this for all directions and distances up to 1.95, not for R only.
- The other obstacles are higher than T₀: the corners by C3, the other tips because (3.1) gives at most ln 2/8π² <
  0.00878 at y = 0, and ψ(∞) because Re H > 0.
- The limit problem of Lemma 9 does not contain ξ.

*Re H(e) < 0 for 0 < ξ ≤ ln 2.* On the real axis 2 Re H(e) is the principal value of $`\int_0^\infty N\,dt/(t-e)`$, N
falls in t, and $`\int_a^bN\,dt=n(b)-n(a)`$. The part 0 < t < 2e is $`-\int_0^e(N(e-s)-N(e+s))ds/s`$, at most −(2n(e) −
n(2e))/e. The part t > 2e is less than (1 − n(2e))/e. Together: less than (1 − 2n(e))/e, and $`n(e)=e^{-\xi}`$ is at
least 1/2.

So X is compact, finitely many of the neighborhoods cover it, and h₀, κ, B, c, A₀ and ω₀
can be chosen once for all of X. The mirror image in the proof of A2 needs a real ξ₀ only.

**The reference solution.** Let S₀ be the point with ψ = Re ψ₋ + ¾h₀, a real number. Start there with U = V = 0 and
with small ν, γ. Lemma 5 holds for this start as well. The two end values at 0⁺ depend on the two start values by an
invertible linear map up to O(ω⁻²). So one start of size O(ω⁻²) gives ν = γ = 0 at 0⁺. This solution $`y_r`$ is slow on
the part of the region of Lemma 7 between the cuts, below the level of S₀ and away from T₀, and on to 0⁺. For ξ = R it
is its own mirror image, as S₀ is real. Let (D₋, D₋\*) be the amplitudes of $`y_--y_r`$, and (D₊, D₊\*) those of
$`y_+-y_r`$. Then **D = D₋ − D₊**.

**Near the tip.** Now let τ = ω²(ψ − ψ₋). By Lemma 7 arg τ = 0 on the pole's side of T₀, −π below T₀, and −2π behind it.
As t → 0, N₀ → ∞ and $`4\tau G_0\to1`$, because $`G_0=(t-e)^2N_0e^{2N_0}/\omega^2`$ and
$`\tau\approx\omega^2E_1(2N_0)/2(t-e)^2`$. Also r₀² = G₀/N₀ and η = r₀/ω.

**Lemma 8 (slow up to the tip, proved).** *There are c, B, A₀ such that for A ≥ A₀ and ω ≥ ω₀(A), on A ≤ |τ| ≤ cω²,
|U| + |V| + |ν| + |γ| ≤ B/|τ|: for y₋ where −π ≤ arg τ ≤ 0, for $`y_r`$ where −2π ≤ arg τ ≤ −π.*

*Proof.* Fix c < h₀/2 so small that |N₀| ≥ M, a large number. Reach τ along the line τ + ϱe^{∓iπ/4}, ϱ falling to 0,
from |τ′| = cω², where Lemma 5 gives B/ω². On it |τ′| ≥ |τ|/√2 and Re τ′ falls. Now |r₀| ≤ (M|τ|)^{−1/2} and |G₀| ≤
1/|τ|. As in Lemma 5, |U| + |V| = O(1/|τ|) + O(|r₀γ|), and U − V = O(|τ|^{−3/2}) + O(|r₀|)(|ν| + |γ|). Hence

```math
|\nu_\tau|\le B|\tau|^{-2}+\frac B{M|\tau|}(|\nu|+|\gamma|),\qquad \gamma_\tau+2G_0\gamma=2G_0\big(\nu+O(1/|\tau|)\big).
```

As 4τG₀ = 1 + O(1/N₀), the integrating factor of the second equation differs between τ and τ′ from (τ′/τ)^{1/2} by at
most a factor |τ′/τ|^{O(1/M)}. So |τγ| ≤ B(1 + sup|τν|), and then the first closes the estimate when M is large. ∎

**Lemma 9 (what the tip does, proved).** *As ω → ∞ at fixed τ = −A, $`u_--u_r\to k_A\ne0`$ and
$`(v_--v_r)/(u_--u_r)\to1`$.*

*Proof.* On bounded sets of τ, G₀ → 1/4τ, r₀ → 0 and η → 0. So the limits of y₋ and $`y_r`$ satisfy ν = 0, u = v,
$`u_\tau=e^\gamma(u-1)+uQ`$, γ_τ = 2Q − 1/2τ, Q = u²e^{−γ}/4τ, with the bound of Lemma 8. By the contraction there is
one such solution on each side. With z = τe^{2γ} and f = u − 1 the limit problem is exactly (`derive`)

```math
f_z=\frac f{(1+f)^2}+\frac{1+f}{4z}.\tag{5.1}
```

Suppose the limit of $`u_--u_r`$ is 0. By the graph of Lemma 6 the two limits agree in γ too, so they are equal at arg
τ = −π and form one function on −2π ≤ arg τ ≤ 0. The limit problem is the same at arg τ = 0 and at −2π, and has only
one slow solution on that ray. So the function is single valued for |τ| > √2A and O(1/|τ|), hence analytic in 1/z near
z = ∞. Put q = −1/4z and F = 1 + f. Then (5.1) reads F = 1 + qF²(F + 4qF_q). Its power series F = Σ c_k q^k has c₀ = 1,
and c_k is the sum of c_i c_j(4l + 1)c_l over all i, j, l that add up to k − 1. So c_k ≥ (4k − 3)c_{k−1} > 0, and the
series diverges for every q ≠ 0. Contradiction. ∎

(5.1) is equation (T) of [NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md), step 5, a note on the real field without
echoes. The recursion for c_k is item 2 of its Lemma 2 and is proved again above. Nothing else of that note is used.

**The way to S = 0⁺.** Let Λ be the path τ = −ℓ, ℓ from A to cω², and then a path on which Re ψ falls and arg S rises
from near −π to 0, both at a rate at least κ|dS|. For ξ = R it exists: by Lemma 3 both hold on a circle about e from
arg(t − e) = −π to 0. So follow such circles while shrinking them slowly, and end on S = s(1 − iκs), s → 0. On the first
part arg S rises too. For ξ near R shift the path a little.

**Lemma 10 (transport, proved).** *Uniformly for ξ near R, with $`\ln S_T=\ln(\tfrac12e^\xi E_1(\xi))-i\pi`$,*

```math
\ln D_-=\omega^2Q_-(\xi)+i\omega\ln S_T+O(\ln\omega),\qquad |D_-^*|\le\frac B\omega|D_-| .
```

*Proof.* Let p = δv/δu for $`y_--y_r`$. The graph of Lemma 6 holds up to the tip, as r₀ and G₀ are small on Λ. By (4.2)
$`p_\tau=4ir_0p+Q(1-p^2)+\epsilon'(1+|p|^2)`$, ε′ = O(|r₀|³ + |G₀|^{3/2}).
Here 4ir₀dτ = 2iω dS/S has the real part −2ω d arg S ≤ 0.
- *First part.* Write α = 4ir₀ = 2(1 + O(1/N₀))/√(N₀ℓ). Then $`p_\ell=-\alpha p+(1-p^2)(1+o(1))/4\ell`$, with o(1) =
  O(ℓ^{−1/2} + 1/N₀). p starts near 1. Up to ℓ = |N₀|² Re p stays positive: at Re p = 0 its derivative is at least (1 +
  |p|²)/8ℓ − |Im α||p| > 0. And |p|² does not grow where |p| ≥ 1, up to an error whose integral is O(A^{−1/2}) + o(1).
  After ℓ = |N₀|², Re α is larger than 1/ℓ by a factor of order |N₀|^{1/2}, so |p| falls below 1/2 and stays there.
- *Second part.* |p|′ ≤ −2ωκ|p| + B(1 + |p|²) per length of S. So |p| = O(1/ω) at the end.

So |p| ≤ 2 on Λ. In (4.2) e^γ − 1, Q, r₀², r₀U, r₀V, Qp and ε are O(1/ℓ) on the first part and O(|S|²/ω²) on the second.
They integrate to O(ln ω). The rest is explicit: ln δu changes by Δτ − (iω + ½)Δ ln S + O(ln ω), from ln k_A + o(1). ∎

**Proof of A2.** *At ξ = R.* The mirror image gives D₊ = the conjugate of D₋\*. So D = D₋(1 + O(1/ω)) is not 0 for
ω ≥ ω₀, and its argument, followed in ω, is ω² Im Q₋(R) + O(ω) = ω²πR/2 + O(ω). *At ξ = R − iη.* The mirror image of
Lemma 10 gives |D₊| ≤ exp(ω² Re Q₊ + Bω), and Re Q₊ = Re Q₋ − πη. So D = D₋(1 + o(1)) and
$`u_\omega\to\mathrm{Re}\,Q_-`$. ∎

**Lemma 11 (how far the solutions are smooth, proved).** *There is ω₀ so that, for every zero of D with 0 < ξ ≤ 2.1 and
ω ≥ ω₀, the solution is analytic on 0 ≤ S ≤ 28.* *Proof.* Let h = 10⁻⁴.
1. Let ξ₀ be in [0, R]. By A3, for real ξ near ξ₀ and ω ≥ ω₀ both y₋ and y₊ are finite at all real S > 0 with ψ(S) ≤ L\*
   − h, where ψ and L\* are those of ξ₀. At a zero of D they are one function, analytic at S = 0 too. Now N₀ ≤ ξ for S >
   0, so C₀ ≥ 1 and ψ(∞) − ψ(S) = $`\int_S^\infty C_0dS/4S^2`$ ≥ 1/4S. So all S ≤ 1/4(V − Re P + h) are covered.
2. *Re H(e) ≤ 0.0088.* For y = 0 the bound (3.1) is at most ln 2/8π² < 0.00878. So V − Re P ≤ 0.0088 by A4, and
   1/4(0.0088 + h) > 28. These ξ₀ form a compact set. So finitely many of the neighborhoods of item 1 cover it, and one
   ω₀ serves.
3. *Re H(e) ≥ 0.0088.* This is the set X after Lemma 7. The proof of A2 at ξ = R holds near each of its points, so D(ξ,
   ω) ≠ 0 on X for ω ≥ ω₀. ∎

28 is not the limit of the method. With the slow flow itself in place of C₀ ≥ 1 the bound is 125 or more (the review's
`lemma11`, *numerical evidence*).

## 6. Numerical checks

`python3 solver/inner_conv/ladder_endless.py COMMAND`, with the packages of requirements.txt. Each check exits 1 when
it fails, and each control (`--mutate=NAME`) fails and exits 1. The solved numbers are *numerical evidence*; only
`geometry` is certified, and `derive` is a symbolic check.

| command | what it checks | result | control |
|---|---|---|---|
| `derive` | (1.1) from the field equations; (1.2), (4.1), (5.1); the recursion of c_k | residuals exactly 0 | the sign of iω in a′ |
| `amplitude` | A1's closed form at ω 2 and 4; A0(c) at ξ = 0.5 | to 6×10⁻¹⁹ and 10⁻⁵⁷ | D\* = +conjugate |
| `slow` | Lemma 5 for ω 20 to 160: ω²\|ν\|, ω²\|γ\| after a half circle; Lemma 8: \|τ\| times each deviation | constant to 6×10⁻⁴; at most 1.06 | r₀ with the wrong sign: 126 |
| `region` | A3 at four complex ξ, ω 4 to 10: (ln\|D\| − ω²V)/ω must not grow | 1.63 to 3.01 at ω 10, and flat from 8 on | the other branch for V |
| `ratio` | Lemma 10's ratio p from \|τ\| = 30 to 0⁺ at ξ = 2, 2.1 and 2.1 − 0.05i, ω 20 to 5120 | \|p\| ≤ 1 on the way; ω\|p\| = 0.0843, 0.0856, 0.0856 at the end, the same at every ω | S around 0 the other way: \|p\| up to 6×10⁴ |
| `transport` | Lemma 10 at ξ = 2.1, ω 3 to 10: what is left of ln D | real part grows by 2.8 to 2.7 per unit of ln ω; argument settles at 0.62 turns | Q₊ for Q₋ |
| `zeros` | the 30 stored zeros by one Newton step of a second program (`--n=30` for all) | all 30 within 5×10⁻¹¹ in x and ω, index +1 | ω moved by 10⁻⁴ |
| `flux` | the crossings of step 5 as whole numbers, \|x\| < 40, arg x from −20° to 0, counted from ω = 0.3 to 5.9 | 5 stored zeros in through x > 0, 1 out through the ray, 0 through the arc; N = 4 at 5.9, 0 at 0.3: 5 − 1 = 4 | one stored zero left out: 4 − 1 against 4, fails |
| `height` | A4 at nine e from its definition, without C1 to C6: the lowest pass of Re ψ to the edge of Δ on a grid, against max(0, Re H); Lemma 3 on each circle | within 2×10⁻⁴ where Re H > 0, and there the pass is at T₀; infinity elsewhere; all circles as in Lemma 3 | T₀ left out; "circles": n³ for n |
| `outward` | solutions 1, 2, 3, 5 and 10 along real S to 10⁶ | regular; y₋ and y₊ agree to 10⁻⁷ or better; C ends 2 to 5% above e^ξ | x moved by 10⁻³: C → ∞ at S = 9 to 37 |
| `geometry` | C1 to C6 | section 3 | c1 to c6 |
| `tip`, `fresh` | the size of the jump at the tip against the limit problem | below | the terms odd in iω left out |

`flux` failed at first. Its sampler lost turns of the argument on the edge arg x = −20°, at ω below 0.6, and one face
had the wrong sign. A turn lost on an edge that two faces share cancels in the balance. So each edge, over the whole
range from 0.3, is now sampled until halving all steps changes nothing.

**The zeros** (`data/ladder_endless_zeros.csv`). The first is x = 7.97664, ω = 3.97897; the 30th x = 151.745, ω =
10.7274. Below ω = 5, 6, 8 and 10 there are 3, 5, 13 and 25. All 30 have index +1. So N/ω², the sum of the indices of
the solved zeros over ω², is 0.12, 0.14, 0.20 and 0.25 there, against 0.051, the proved lower limit for the sum of all
indices. A second method (`solver/matter/css_inner.py`: matching the two continuations) gives zeros 1 to 3 too. The
review's program finds zeros 1 to 5 from its own D, and continues the solution of zero 30 along real S to 30.

**Forecasts of counts, written before the counts** (`counts`). Zeros of D(·, ω) at ω = 16 with Im e above a mark. Above
1.0: forecast 7, counted 7. Above 1.6: forecast 3, counted 4, a miss by one; the zero in question was forecast at
1.578. An earlier forecast at ω = 10, the mean number above a mark between 1.0 and 1.6, missed: 2.0 ± 0.5 against 0.60.
Its constant came from the wrong part of the plane.

**The tip test, as it happened.** The forecast is the limit problem of section 5 with its first correction, 1/√N₀.
- First run, six points (ξ 10, 20, 40; ω 160, 320), error bars written before: three missed. The cause was the
  tolerance of the integration. With converged runs all six pass, to 0.0003.
- Two fresh points, forecast before their runs, (ξ, ω) = (10, 640) and (5, 320): the size of the jump passed at both,
  0.1151 against 0.1154 and 0.1582 against 0.1584. The complex value missed its error bar at both.
- So the size is evidence, and the phase is not. The proof uses neither: only that the limit is not 0.

## 7. What is not proved

In order of difficulty, the hardest first.

1. **The real field.** There a solution carries all odd harmonics, and one complex number S_ν must vanish for each odd
   ν (notes/LADDER_LAW.md). *Assume* (H1) that the conditions for ν ≥ 3 can be met by the center's higher harmonics for
   all (ξ, ω) used in section 2, by a family that is analytic in ξ, and (H2) that A1 to A3 hold for S₁ on this family,
   with a height V for which step 3 gives c > 0. Then section 2 gives infinitely many solutions. Neither is proved. The
   slow flow of section 3 has one harmonic. Higher ones change V, so the new V would have to be found first.
2. **Finite D.** Theorem 1 is about D = ∞ only. At finite D nothing follows without a bound that is uniform in the
   solution.
3. **How many.** The theorem bounds the sum of the indices. It does not say that this sum over Ω² has a limit, that
   every index is +1 (all 30 solved are), or that the zeros in ξ are simple.
4. **Large S.** Nothing is proved beyond S = 28, and below ω₀ only that the solution is analytic at S = 0. (1.2) alone
   gives no bound: C′ = 2ξ|a|² ≥ 0 for a real solution, but at a wrong x the solution ends at a finite S with C → ∞
   (`outward`). The solutions 1, 2, 3, 5 and 10 are regular up to S = 10⁶ (*numerical evidence*). For very large ω the
   answer may be no. *Formal, not tested:* the zeros gather at ξ = 1.567, where T₀ and T₋₁ have one height, 0.0069
   above Re P. There y₋ would leave the slow flow at $`e^\xi/4S=0.0069`$, S = 174.

*Quoted, not proved here:* the compactness theorem of step 1, Jensen's formula and the argument principle. *Trusted
code:* `geometry` with python-flint 0.9.0 (Arb), one implementation; a float64 recomputation of C4 to C6 by separate
code agrees. *Where to look first for an error:* Lemma 3, Lemma 7 and the first part of Lemma 10. `height`, `ratio`,
`region`, `slow` and `transport` test what these lemmas give, not their proofs.
