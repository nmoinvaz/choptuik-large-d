# When two modes lock to the echoing period (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code: `solver/newmath/locked_pairs.py`, table
`solver/newmath/locked_pairs.csv`, figure by `solver/newmath/plot_locked_pairs.py`. The points of the table are the
ℓ = 2 rates of the raw folder `I1335-l2points-mac` of the second repository. They come from one program at most D and
are not reviewed.

**Verdict.**

1. *Proved* (by hand, for a pair of modes apart from all others). Two partner modes of a solution that pulses have the
   rates m ± √Q. Both m and Q are analytic in D, also where the pair locks to the period. Where Q > 0 the pair is
   locked and splits into two real rates. Where Q < 0 it is one pair that oscillates.
2. *Formal*, first order in the pulsing: Q = κ² − δ², with δ the frequency of the pair less the lock's own and κ the
   coupling of the pair to its complex conjugate by one harmonic of the pulsing. In D the split traces an ellipse.
3. *Numerical evidence*. On the ℓ = 2 modes of Choptuik's solution a cubic in D through the points outside a lock gives
   the split inside to 2.2 %, 4.3 % and 2.5 % at three locks.

![Q against D at four locks](../solver/newmath/locked_pairs.svg)

## 1. The exact form

Let T be half an echoing period. After T the background is back, with the scalar field reversed. The linearized
equations over T, with that reversal taken out, give a real map. Take two of its multipliers that stay apart from all
others over a range of D. They belong to a real 2 × 2 block with trace t(D) and determinant d(D) > 0. If the background
is analytic in D, so are t and d. Put ε = +1 for a lock at which the shape is back after T, and ε = −1 for one at which
it is reversed. The multipliers are ε e^(λT) with

```math
\lambda_\pm = m \pm \sqrt{Q}, \qquad m = \frac{\ln d}{2T}, \qquad
Q = \frac{1}{T^2}\,\mathrm{arccosh}^2\!\left(\frac{\varepsilon\,t}{2\sqrt d}\right).
```

*Proof.* The multipliers solve μ² − tμ + d = 0. With μ = ε√d e^z this is cosh z = εt/(2√d), and λT = ln √d ± z. The
square of arccosh is analytic at 1:

```math
\mathrm{arccosh}^2(1+w) = 2w - \frac{w^2}{3} + \frac{4w^3}{45} - \dots
```

So Q is analytic in D through its zeros, and so is m. ∎

What follows:

- The edges of a lock are the zeros of Q. At a simple zero the split grows like the square root of the distance.
- The mean rate passes through a lock without a kink.
- Inside a lock the frequency is exactly the lock's own, a multiple of π/T.
- To follow or to sum a pair through a lock, use m and Q and not the two rates.

This is Floquet theory. For one oscillator (Hill's equation) the trace is the discriminant, an entire function of the
parameter ([DLMF 28.29](https://dlmf.nist.gov/28.29)).

## 2. Weak pulsing

Let the averaged background have the pair m ± iν, and let the pulsing be weak. Near a lock write the mode as
A(τ) e^(iν₀τ) with ν₀ the lock's frequency and δ = ν − ν₀. One harmonic of the pulsing couples A to its conjugate:

```math
\dot A = (m + i\delta)A + \kappa\,\bar A \quad\Longrightarrow\quad \lambda = m \pm \sqrt{\kappa^2 - \delta^2},
\qquad Q = \kappa^2 - \delta^2 .
```

The phase of A can be chosen so that κ > 0. If δ = δ′(D − D₀) near the lock, the half split s = √Q and D lie on an
ellipse, and outside the oscillation frequency f = √(−Q) on the hyperbola with the same axes:

```math
\frac{s^2}{\kappa^2} + \frac{(D-D_0)^2}{h^2} = 1, \qquad \frac{(D-D_0)^2}{h^2} - \frac{f^2}{\kappa^2} = 1,
\qquad h = \frac{\kappa}{|\delta'|} .
```

So the width in D and the largest split are both proportional to the pulsing. For x″ + 2gx′ + (a + 2q cos 2τ)x = 0 the
law is Q = (q/2)² − (√(a − g²) − 1)².

## 3. Checks

`python3 solver/newmath/locked_pairs.py check` exits 0 and prints three lines.

| check | result | control that fails it |
|---|---|---|
| section 1 against the eigenvalues of 1962 random real blocks, 772 of them locked | largest difference 5×10⁻¹⁴ | `--mutate=lock`, the other ε |
| section 2 on the pulsing oscillator, relative to κ² | 2.3 %, 4.6 %, 9.5 % at q = 0.02, 0.04, 0.08: first order in q | `--mutate=coupling`, twice the κ |
| a lock planted at q = 0.25: a cubic for Q through 14 points outside, 5 points inside | within 2.0 % of the largest Q | `--mutate=root`, the gap in place of its square: 61 % |

## 4. The ℓ = 2 modes of Choptuik's solution

`python3 solver/newmath/locked_pairs.py data` takes the points outside each lock only:

| lock | edges in D | D: half split from outside, computed |
|---|---|---|
| second mode near D = 4.86, shape back after T | 4.837, 4.893 | 4.85: 0.0323, 0.0319; 4.875: 0.0353, 0.0345 |
| slowest mode near D = 6, shape reversed | 5.906, 6.065 | 5.95: 0.0466, 0.0458; 6: 0.0506, 0.0494; 6.05: 0.0296, 0.0284 |
| slowest mode from D = 32, shape back after T | 32.380 | 33.03: 0.0864, 0.0855; 34.05: 0.1364, 0.1347; 36.07: 0.1986, 0.1939 |

- The limit of 5 % was set after the numbers had been seen, and so was the degree. With a parabola in place of the cubic
  the lock near 4.86 is missed: its zeros come out at 4.866 and 4.872.
- Farther in, the last row drifts: 4.5 % at D = 38 and 7.4 % at D = 40.
- From D = 11.7 the second mode is locked too. Three points outside are too few to test it.

## 5. The same algebra elsewhere

- **Spherical modes.** The lowest pair of growing modes of solutions 2 to 11 becomes two real rates as D falls.
  `solver/inner_conv/large_d_rates.py` sums the pair's sum and product, which is this statement with ε = 1.
- **Light rings.** The two rings of a pair are two roots of one real analytic equation, so the square of their distance
  is analytic in D and changes sign where they merge ([RING_END.md](RING_END.md)). That is a fold and no lock: a ring is
  a periodic path and not a mode. The number of small oscillations about a ring does lock to the period, and each
  further pair of rings comes from such a resonance. Its strength enters as a power 2/3, not 1, because the frequency of
  that oscillation depends on its size.

## 6. Not shown

- κ is read from the rates. It is not computed from the pulsing of the background.
- The rates of section 4 have one grid at D 4.25 to 6.15 and 28 to 33.
- Why the locks sit at D = 4.86, 6, 11.7 and 32: these are the D at which the frequency in the averaged background
  passes a multiple of π/T. That frequency is not derived.
