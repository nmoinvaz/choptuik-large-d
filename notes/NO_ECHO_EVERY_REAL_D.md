# Theorem B at every real D > 3: no exceptional dimension

Status words as in [AGENTS.md](../AGENTS.md). Notation and statements of [NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md); n =
D − 2. Proof of 2026-12-25. Script: `solver/newmath/no_echo_every_real_D.py`, with its CSV beside it.

## Result

**Claim (computer-assisted).** At κ = ∞ the center's solution f_c and the cone's solution f_1 differ for every real n ≥
4: δ(ω_b) = f_c(ω_b) − f_1(ω_b) ≠ 0.

Step 5 of Theorem B does 1 \< n \< 4 by hand (S(n) > 0 there). So δ(ω_b) ≠ 0 at every real n > 1. So **Theorem B
holds at every real D > 3: the finite set of exceptions is empty.**

*Trusted:* python-flint's ball arithmetic (arb, acb) and the program. *By hand:* the lemma below and the argument that
follows it. *Used from the other note:* steps 1 to 3 of Theorem B and the Schwarz-Christoffel map.

## Variables

Let t = 1 + w, z = t²/(1 − t²), ζ = 1 + z = 1/(1 − t²). At κ = ∞ the variable of Theorem B is

```math
\omega = \tfrac n2\,(z - \ln\zeta), \qquad \mathrm{Im}\,\omega > -\tfrac{n\pi}{2},
```

one to one from the upper half plane of ζ onto that strip without the slit ω ≥ 0. Put m = 1/√n, q = z/m and e = (w +
ψ)/(t − 1/t) − 1. The plane equation (w + ψ)² ψ′ = n((1 + w)ψ − w) becomes (checked symbolically)

```math
\frac{de}{d\omega} = \frac{e}{(1+e)^2} + c\,e + a,\quad a = \frac{\zeta}{q^2},\quad c = \frac{2\zeta-1}{q^2},\quad
\frac{dq}{d\omega} = \frac{2\zeta}{q},\quad \frac{d\zeta}{d\omega} = \frac{2m\zeta}{q},
```

with q² g(mq) = 2ω, g(z) = (z − ln(1 + z))/z². (In the other note's variables e = a h.) The coefficients are analytic in
m down to m = 0, which is n = ∞.

## The lemma: |ω| ≥ 20

Let n ≥ 4 and |ω| ≥ 20 in the closed slit strip.

1. **|a| ≤ 0.9/|ω|.** aω = F(z) = (z − ln(1 + z))(1 + z)/(2z²) is bounded and analytic in the upper half z-plane, so its
   largest modulus is on the real line. For z > −1, 0 ≤ F ≤ 1/2, since ln(1 + z) ≥ z/(1 + z). For z \< −1 put v = −1/z:
   F = (1 + v ln((1 − v)/v) + iπv)(1 − v)/2, so |F| ≤ (1 − v + 1/e + πv(1 − v))/2 ≤ 0.867.
2. **Above the slit |c| ≤ 0.135.** Im ω ≥ 0 reads Im ζ ≥ arg ζ, so |ζ| ≥ 1, and c = a(2 − 1/ζ).
3. **Below it |c| ≤ 0.351.** c = 2a − 1/(nz²), and |ω| ≥ 20 says n|z|²|g(z)| ≥ 40. For |z| ≤ 0.98, |g| ≤ g(−0.98) \<
   3.06, so 1/(n|z|²) \< 0.077. For |z| ≥ 0.98, 1/(n|z|²) ≤ 1/(4 · 0.98²) \< 0.261.

**Barrier.** On |e| = 0.12, |arg (1 + e)| ≤ arcsin 0.12, so Re (1 + e)⁻² ≥ (1 − 2 · 0.12²)/1.12² > 0.774. Along a
horizontal line d|e|²/dx = 2[|e|² Re((1 + e)⁻² + c) + Re(ē a)] ≥ 0.24 (0.12 · (0.774 − 0.351) − 0.045) > 0. So **|e| ≤
0.12 is kept going left** as long as |ω| ≥ 20.

**One solution.** On |e| ≤ 0.12, Re ∂/∂e [e/(1 + e)²] ≥ 0.555 > |c|. So two solutions with |e| ≤ 0.12 for all large Re ω
separate going right and must be equal. One exists: start at e(X + iy) = 0 and let X → ∞. On each side of the slit it is
the solution of the other note, since both of those tend to 0 as Re ω → ∞: the center's because ζ → 0, the cone's
because |e| = |a h| ≤ 1.5 |a|.

**Past the bottom line.** For n \< 42/π the center's strip is less than 21 high, and a strip of rows below may reach
past its bottom line. The rows then follow the analytic continuation of f_c, and start it at Re ω = 22. There, for every
Im ω, take the root of ζ = e^(ζ − 1 − 2m²ω) with |ζ| ≤ 1/2. Here 2m² Re ω \> 3.28, so |ζ| \< 0.0141, |a| =
|ζ|/(n|1 − ζ|²) \< 0.004 and |c| ≤ 2|a| + 1/(n|1 − ζ|²) \< 0.265, within the bounds above. So the barrier's solution
exists and is analytic on the whole half plane Re ω ≥ 22. It is f_c inside the strip, so it is f_c's continuation.

So each solution is known to be regular, with |e| ≤ 0.12, on |ω| ≥ 20 wherever a horizontal line from Re ω = +∞ reaches.
It remains to treat |Re ω| ≤ 21, |Im ω| ≤ 21, and then to go on to the left from Re ω = −21.

## What is computed

For every m in [0, 1/2], f_1 in the upper half (h = Im ω) and f_c in the lower half (h = −Im ω):

```
        h
     21 ┌───────────────────────────┐
        │  rows, x = 22 → −21       │
  h = 1 ├──────┬────────────────────┼──── path, x = 22 → −1
        │ rows │ (not needed: the tip ω = 0 and the slit)
  h = 0 └──────●────────────────────┘
      x = −21  x = −1
```

- The path runs along h = 1 from x = 22, where |e| ≤ 0.12, to x = −1, then down to the real axis. Its end is e(−1).
- Rows cover strips of h: from x = 22 for h in [1, min(21, nπ/2)] (21 for f_1), from x = −1 for h in [0, 1]. A row runs
  at the middle height of its strip, and a Picard box about each step's rectangle covers the strip, e being analytic.
- Every row ends at x = −21 with |e| ≤ 0.12 on its whole strip. So the barrier takes the solution on to the left.

Steps are Taylor series of order 8 with the integral remainder, on a Picard enclosure. A piece of m is carried as e at
its mid value and a ball for de/dm. Roots ω → q are certified by Krawczyk's test. Which root is meant is proved, not
guessed:

- At x = 22 by the center, ζ = e^(ζ − 1 − 2m²ω) has one root in |ζ| ≤ 1/2 when 2m² Re ω > 1/4, since the right side
  contracts that disc. It is the slit's root 0 \< ζ \< 1 at h = 0 and moves continuously with h.
- At x = 22 elsewhere, the root with Im z > 0, since ω maps the upper half plane one to one.
- After each step, the equation is shown to take no value twice on the hull of the step's box and of the new root's box:
  the real part of its derivative, over the derivative at the root, is positive there (Noshiro-Warschawski). The hull is
  less than π high in Im ζ, so no root on another branch of the logarithm is in it.

**The computed fact:** e(−1) of f_1 and e(−1) of f_c are disjoint balls, on each of 64 pieces of m.

## The proof

Suppose δ(ω_b) = 0 at κ = ∞, with ω_b = x_b − inπ/2 far to the left. Then e of f_c and of f_1 solve the same equation
and agree at ω_b. Both are regular on the line Re ω = x_b from ω_b up to the real axis (f_c by the barrier, f_1 by step
2 of Theorem A, whose region holds x − y ≤ −2R), and from there along the real axis to ω = −1 (the rows and the
barrier). So they agree at ω = −1. The computation says they do not. ∎

The tip ω = 0 needs nothing: both solutions are compared at ω = −1, which the center's reaches from below and the cone's
from above. The difference behaves like e^ω, so at ω_b it is exponentially small, too small to separate two balls. At
ω = −1 it is of order 1.

## Numbers

All from `no_echo_every_real_D.py --procs=2 --csv=no_echo_every_real_D.csv`, run from `solver/newmath`: exit 0, 64 of 64
pieces, 36 minutes on two processes (python-flint 0.9.0, FLINT 3.6.0, 80 bits). Each row is one of the 64
pieces. Midpoints are rounded to three decimals. Each ± is the radius, rounded up, of an enclosure that holds for every
n of the piece; the CSV has the full midpoints.

| n | e(−1) of f_1 | e(−1) of f_c | gap between the balls, at least |
|---|---|---|---|
| 4 to 4.13 | −0.035 + 0.237i ± 0.0043 | 0.128 − 0.333i ± 0.013 | 0.570 |
| 16 to 17.0 | −0.003 + 0.243i ± 0.0032 | 0.075 − 0.283i ± 0.0063 | 0.521 |
| 37 to 41 | 0.009 + 0.247i ± 0.0030 | 0.059 − 0.272i ± 0.0045 | 0.513 |
| 97 to 114 | 0.018 + 0.251i ± 0.0028 | 0.049 − 0.266i ± 0.0037 | 0.510 |
| 334 to 455 | 0.025 + 0.254i ± 0.0028 | 0.041 − 0.261i ± 0.0031 | 0.509 |
| 655 to 1024 | 0.027 + 0.255i ± 0.0028 | 0.038 − 0.260i ± 0.0029 | 0.508 |
| 16384 on | 0.032 + 0.257i ± 0.0026 | 0.033 − 0.258i ± 0.0026 | 0.509 |

Over all 64 pieces:

| quantity | value | the proof needs |
|---|---|---|
| gap between the two balls | at least 0.508 | more than 0 |
| \|e\| at the left end of a row | at most 0.035 | at most 0.12 |
| \|e\| on the computed steps | at most 0.370 | under 0.9 |
| \|1 + e\| on the computed steps | at least 0.845 | more than 0 |

## Checks and controls

- The root test takes each of the two roots near the tip for itself and refuses the other.
- At n = 4 the cone's solution is ψ = w exactly. The same steps enclose it at every tested point.
- At n = 1000, e(−1) from this program agrees with e(−1) obtained from y(0) of `no_echo_tip.py` (which starts far out,
  by another contraction) through the equation regular at the tip.
- Controls, each exiting 1: `--mutate=same` (f_1 by two paths in place of f_1 and f_c, so δ = 0), `coef` (c times 1.001:
  the exact solution and the n = 1000 value are missed), `drop` (one row left out), `lemma` (R = 12),
  `sheet` (a start root on the next sheet of the logarithm), `hull` (Krawczyk's derivative over the box alone).

## Gaps

[Reviewed](NO_ECHO_EVERY_REAL_D_review.md) by an agent that had not seen the work: the theorem holds. It found two steps
that the program did not prove, the sheet of a start root and Krawczyk's test at a point outside its box. Both are
repaired, and all 64 pieces pass again. The reviewer's own certificate, by another method, passes them too, with a gap
of at least 0.513. Both programs use the same ball library. Nobody outside the project has read this.
