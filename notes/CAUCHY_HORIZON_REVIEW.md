# A second program for the Cauchy horizon: review of notes/CAUCHY_HORIZON.md

Issue #1332. Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status of every number below:
*numerical evidence*.

## 1. Verdict

**The second program agrees with `outer_patch.py` for solution 1 at D = 4, 5, 6 and 10, and for three states I added
(solution 1 at D 3.6, solution 2 at D 6.23125, solution 3 at D 3.3).** The mean of 2p² on the horizon agrees to 2×10⁻⁴
(the largest difference of the seven states with a result, against the pass bar of 10⁻³), and the largest |p| to 5×10⁻⁴.
The two programs share the field on the past cone, the normalization of the field (R_ab = 2(D−2) ∂_aφ ∂_bφ) and the idea
that x is the mean of 2p² on the horizon. They share no equation form, no coordinate, no expansion and no code.

- **Item 1 (x and max|p|): passed** for every state that has a result, within 10⁻³ or within my own grid difference. The
  grid difference is 2×10⁻⁶ at D 4 and 2×10⁻⁴ at D 10. The reference program's own spread over its M rows is 7×10⁻⁹ in
  x.
- **Item 2 (ε fitted without the formula): met at D 5, not at D 4, 6 and 10.** The exponent p = 1 + ε of the non-smooth
  part of φ is read from how fast the Chebyshev coefficients of φ along a ray fall, |c_k| ∼ k^{−(2p+1)}, with a plain
  fit and with a (1 + b/k) correction (`horizon_check.py epsfit`, section 6). At D 5: p = 1.4999 ± 0.0074 (half the
  difference of the two medians), against 1.5000016 from the formula. At D 3.6: 0.8053 ± 0.0067 against 0.8000007. At
  solution 3, D 3.3: 0.606 ± 0.038 against 0.6566, where the fit is not stable. This confirms the n/2 of the exponent to
  0.5% and says nothing about x, which moves p by at most 4×10⁻⁶ for D ≥ 3.6 and by 0.0066 at solution 3 D 3.3. At D 4,
  6 and 10 the exponent is an integer to 10⁻⁶ or less and cannot be measured (section 6). A fit of φ itself by smooth
  plus non-smooth terms fails.
- **Item 3 (D = 4 against Martín-García and Gundlach): passed at my accuracy.** ε = 1.4710499×10⁻⁶ from my x, against
  1.4710439(8)×10⁻⁶; the difference is 4.1×10⁻⁶ relative, twice my grid difference. The reference program's
  1.471043997×10⁻⁶ is inside their error bar; mine is not, because their error bar (5×10⁻⁷ relative) is tighter than my
  grid.
- **Controls fail as they must** (section 5): a 1% wrong coefficient moves x by a factor 119; 5% on the normalization
  moves it by 0.7% and max|p| by 2%; the data in the wrong time direction moves x by 4%; the field scaled by 1.001 moves
  x by +2.91×10⁻⁴, which is the +2.91×10⁻⁴ that the slope at 0.99 and 1.01 predicts.
- **Two requested states are missing.** `cone_data.csv` has no row for solution 2 at D = 10 (its rows stop at 6.23125
  and restart at 12). Solution 2 at D 6.23125 agrees; at D 12 my program in 64-bit arithmetic gives no result (section
  6).
- The note has gaps and wordings to fix (section 7, ten findings). None changes a number in its table.

## 2. Derivation

The equations were derived before `outer_patch.py`, `equations.py` or the equations of the note were opened. The
normalization κ = 2n cannot be derived from the cone data. I took it from the `2(rφ_r)²` of the docstring of
`cone_states.py` and the `2p²` of the note, and the runs confirm it: 5% on that coefficient (control c2, section 5)
moves x by +0.74% and max|p| by −2.0% at D 4, and max|p| agrees with the reference to 3×10⁻⁶ there, so the
coefficient is right to about 10⁻⁴.

n = D − 2. Take ds² = −2f du dv + r² dΩₙ and R_ab = κ ∂_aφ ∂_bφ with κ = 2n. The components that are used, for a field
that depends on (u, v) only:

```math
r_{uu}-\frac{f_u}{f}r_u=-2\,r\,\phi_u^2,\qquad r_{uv}=-\frac{n-1}{2r}\,(f+2r_ur_v),\qquad
\phi_{uv}=-\frac{n}{2r}\,(r_u\phi_v+r_v\phi_u).
```

**Ingoing rays and r as the coordinate.** On an ingoing ray v = const the areal radius r is a coordinate. With H =
−f/r_u and k = r_v at fixed u the metric is $`2H\,dv\,dr-2Hk\,dv^2+r^2d\Omega_n`$, and u drops out of everything (a
relabeling of u rescales f and r_u together). The three equations above become ordinary differential equations in r on
each ray:

```math
\partial_r\ln H=2r\phi_r^2,\qquad \partial_rk=\frac{n-1}{2r}(H-2k),\qquad
\partial_rQ+\frac n{2r}Q=-\frac{nk}{2r}\phi_r,\qquad \partial_v\phi\big|_r=Q-k\phi_r,
```

with Q = ∂_vφ at fixed u. The first two follow from the (rr) and (θθ) components of the Ricci tensor, the third is
□φ = 0. `horizon_check.py symbolic` checks all three against the Ricci tensor of this metric by sympy for n = 2 and 3,
and with `--mutate=coef` (1.01 on the coefficient of the second) it fails, exit code 1.
The (v, v) equation, which these do not use, is a separate check on the numbers (section 5).

**Echoes.** The solution repeats under (v, r) → (λv, λr), λ = e^{−Δ}. Label the ingoing rays by v with exactly this
weight. Then φ (up to the sign of the half echo), H, k and q = v Q are functions of S = ln r and ν = v/r that are
periodic in S with period Δ, and a field equation turns into one equation in (S, ν) (σ = ln v, z = ln ρ with ρ = r/v =
1/ν):

```math
\partial_z\ln H=2\phi_z^2,\quad \partial_zk=\tfrac{n-1}2(H-2k),\quad \partial_zq=-\tfrac n2\,(q+k\phi_ze^{-z}),\quad
\phi_\sigma=(1-ke^{-z})\,\phi_z+q .
```

The fourth is the evolution along the outgoing rays. They run along $`\mathrm d z/\mathrm d\sigma=ke^{-z}-1`$.

**The cone.** Let m = φ_S be the data. In (S, ν) the derivative ∂_z at fixed σ is ∂_S − ν∂_ν. For $`H=\nu^{-a}e^{\ell}`$
the first equation at ν → 0 reads $`\partial_S\ell+a=2m^2`$, so a periodic ℓ exists only if H and k carry the factor
ν^{−a} with

```math
a=\overline{2m^2}\ \ (\text{the mean over an echo in }\ln r).
```

So the label v is the power ν^{1−a} of the label that is regular on the cone. With $`H=\nu^{-a}e^{\ell}`$,
$`k=\nu^{-a}\hat k`$, $`q=\nu^{1-a}\hat q`$, y = ν^{1−a} and $`P=r\phi_r=(\phi_S-y\hat q)/(1-y\hat k)`$ the equations in
(S, ν) are

```math
\partial_\nu\phi=\nu^{-a}\frac{\hat q-\hat k\phi_S}{1-y\hat k},\quad
\nu\partial_\nu\ell=\partial_S\ell+a-2P^2,\quad
\nu\partial_\nu\hat k=\partial_S\hat k+a\hat k-\tfrac{n-1}2(e^{\ell}-2\hat k),\quad
\nu\partial_\nu\hat q=\partial_S\hat q+(a+\tfrac n2-1)\hat q+\tfrac n2\hat kP .
```

At ν = 0 they are linear ordinary differential equations in S, with a periodic solution that is unique when none of
$`j(1-a)-a-(n-1)`$, $`j(1-a)-a-\tfrac n2+1`$ is zero. That solution is the one that is smooth across the cone, and the
series in ω = ν^{1−a}/(1−a) then follows order by order from the same operators. The horizon is where $`1-y\hat k=0`$.
There P stays finite only if $`\phi_S=\hat q/\hat k`$.

**The horizon and x.** Take an affine parameter V on the horizon, an outgoing ray along which r increases. The (v, v)
equation is $`r_{VV}=-2r\phi_V^2`$, that is $`\partial_V\ln r_V=-2\,p^2\,\partial_V\ln r`$ with $`p=r\phi_r`$. One echo
maps V → bV and r → e^{−Δ}r, so that $`r_V(bV)\,b=e^{-\Delta}r_V(V)`$, and integrating over the echo gives

```math
\ln b=-\Delta\,(1+x),\qquad x=\frac1\Delta\int_{\rm echo}2p^2\,d\ln r=\overline{2p^2}.
```

The product of the scalings of U and V is the scaling e^{−2Δ} of the metric, so the regular null coordinate U across the
horizon scales by $`e^{-\Delta(1-x)}`$. Near the horizon φ = smooth + A(V) U^{1+ε}. The scalar equation at leading order
in U gives $`A'=-\tfrac n2(r_V/r)A`$, so $`A\propto r^{-n/2}`$ and A(bV) = e^{Δn/2} A(V). The echo symmetry A(bV)
e^{−Δ(1−x)(1+ε)} = A(V) then needs

```math
(1+\varepsilon)(1-x)=\frac n2,\qquad 1+\varepsilon=\frac{D-2}{2(1-x)} .
```

This is the note's formula, with x the mean of 2p² in ln r. It needs no more than the two facts above, the echo symmetry
and the (v, v) equation. The outgoing rays also approach the horizon like $`e^{-(1-x)\sigma}`$, which is a second way to
measure x (section 6).

## 3. Method

`solver/cauchy/horizon_check.py`, float64 only, finite differences and Chebyshev collocation in real space, no Fourier
modes.

1. **Series at the cone.** Order 0 to J of the series in ω, with periodic coefficients on the grid of the cone data.
   Every order solves $`(c-\partial_S)X=\text{rhs}`$ on the grid with a 21-point (R = 10) or 25-point (R = 12) central
   stencil of Fornberg weights. The grid is the cone data itself, taken at every stride-th point, 2M points over an echo
   (the field is antiperiodic over a half echo). One value of ω (0.15 to 0.35) sets ν₀ and the series is summed there.
2. **March in ν.** RK4 in ν on the slices ν = const, with the series as start, until the smallest value of 1 − y k̂ is
   g₁ = 0.05. On a central stencil the alternating mode of the grid is invisible and grows like ν^{n−1+a}, so it is
   removed after every step.
3. **March along the outgoing rays.** From that slice (ν₁) the field is carried down the rays in σ with Chebyshev
   collocation in ξ ∈ [0, 1]: ξ = 1 is ν₁, ξ = 0 is the outgoing ray z_H(σ), which obeys its own equation and attracts
   the others, so the lower boundary needs no condition. The ray equations are integrated from the top with the integral
   matrix of the collocation. Seven echoes, the last two kept. The echo difference of x is the drift (column drift_B);
   it is below 1.4×10⁻⁵ in every state.

Two grids per state (table 3): grid A has fewer data points, 24 to 32 nodes in ξ, R = 10 and a time step in ν of 0.1 of
the CFL limit. Grid B has the denser or full data, 40 to 48 nodes, R = 12 to 14, a different ω₀ with more orders, and a
time step of 0.05.

**Table 3: the two grids of every state**

| sol | D | cone M | grid | stride | points per echo | R | ω₀ | orders J | nodes in ξ | ν step / CFL |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 4 | 192 | A | 3 | 128 | 10 | 0.15 | 16 | 32 | 0.1 |
| 1 | 4 | 192 | B | 2 | 192 | 12 | 0.25 | 20 | 48 | 0.05 |
| 1 | 5 | 128 | A | 2 | 128 | 10 | 0.15 | 16 | 32 | 0.1 |
| 1 | 5 | 128 | B | 1 | 256 | 12 | 0.25 | 22 | 48 | 0.05 |
| 1 | 6 | 96 | A | 2 | 96 | 10 | 0.15 | 16 | 32 | 0.1 |
| 1 | 6 | 96 | B | 1 | 192 | 12 | 0.25 | 24 | 48 | 0.05 |
| 1 | 10 | 48 | A | 1 | 96 | 10 | 0.3 | 60 | 24 | 0.1 |
| 1 | 10 | 48 | B | 1 | 96 | 14 | 0.35 | 70 | 40 | 0.05 |
| 1 | 3.6 | 160 | A | 2 | 160 | 10 | 0.15 | 16 | 32 | 0.1 |
| 1 | 3.6 | 160 | B | 1 | 320 | 12 | 0.25 | 22 | 48 | 0.05 |
| 3 | 3.3 | 288 | A | 3 | 192 | 10 | 0.15 | 16 | 32 | 0.1 |
| 3 | 3.3 | 288 | B | 2 | 288 | 12 | 0.25 | 22 | 48 | 0.05 |
| 2 | 6.23125 | 48 | A | 1 | 96 | 10 | 0.2 | 40 | 32 | 0.1 |
| 2 | 6.23125 | 48 | B | 1 | 96 | 14 | 0.25 | 50 | 48 | 0.05 |
| 2 | 12 | 48 | A | 1 | 96 | 10 | 0.2 | 40 | 32 | 0.1 |
| 2 | 12 | 48 | B | 1 | 96 | 14 | 0.25 | 50 | 48 | 0.05 |

What this program does not share with `outer_patch.py`: coordinates (ingoing rays with r as the coordinate, against
outgoing cones), the form of every equation, the expansion at the cone (power series in ν^{1−a} against a series in s
with Fourier modes in log time), the handling of the horizon (an outgoing ray found by integration, against a series in
the distance), the time stepping and the precision (64 bits, against 160 or more).

## 4. Results

**Table 1: x, the mean of 2p² on the horizon** (`data/horizon_check.csv`)

| sol | D | cone M | a | x grid A | x grid B | reference | A − B | B vs ref | status |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 4 | 192 | 0.3861 | 1.471045×10⁻⁶ | 1.471048×10⁻⁶ | 1.471042×10⁻⁶ | 1.8×10⁻⁶ | +4.0×10⁻⁶ | ok |
| 1 | 5 | 128 | 0.3841 | 1.084491×10⁻⁶ | 1.084484×10⁻⁶ | 1.084484×10⁻⁶ | 6.8×10⁻⁶ | −6.2×10⁻⁷ | ok |
| 1 | 6 | 96 | 0.3732 | 5.025898×10⁻⁷ | 5.025902×10⁻⁷ | 5.025903×10⁻⁷ | 8.4×10⁻⁷ | −7.5×10⁻⁸ | ok |
| 1 | 10 | 48 | 0.3198 | 2.809035×10⁻⁸ | 2.809638×10⁻⁸ | 2.809597×10⁻⁸ | 2.1×10⁻⁴ | +1.5×10⁻⁵ | ok |
| 1 | 3.6 | 160 | 0.3787 | 9.019043×10⁻⁷ | 9.018256×10⁻⁷ | 9.020041×10⁻⁷ | 8.7×10⁻⁵ | −2.0×10⁻⁴ | ok |
| 3 | 3.3 | 288 | 0.7770 | 1.003376×10⁻² | 1.003491×10⁻² | 1.003502×10⁻² | 1.1×10⁻⁴ | −1.2×10⁻⁵ | ok |
| 2 | 6.23125 | 48 | 0.5884 | 4.603675×10⁻⁵ | 4.612901×10⁻⁵ | 4.612894×10⁻⁵ | 2.0×10⁻³ | +1.4×10⁻⁶ | ok |
| 2 | 12 | 48 | | no result | no result | 2.6804×10⁻⁷ | | | no result: x not positive |

**Table 2: the largest |p|, the shape of p and ε**

| sol | D | p max grid A | p max grid B | reference | A − B | B vs ref | p₃/p₁ B | reference p₃/p₁ | ε from my x | ε reference |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 4 | 1.21287×10⁻³ | 1.21287×10⁻³ | 1.2129×10⁻³ | 8.7×10⁻⁸ | +2.7×10⁻⁶ | 4.8×10⁻⁷ | 4.0×10⁻⁷ | +1.4710499×10⁻⁶ | +1.4710440×10⁻⁶ |
| 1 | 5 | 1.04139×10⁻³ | 1.04139×10⁻³ | 1.0414×10⁻³ | 3.1×10⁻⁶ | +8.0×10⁻⁶ | 3.4×10⁻⁷ | 2.9×10⁻⁷ | 0.50000163 | 0.50000163 |
| 1 | 6 | 7.08935×10⁻⁴ | 7.08936×10⁻⁴ | 7.0889×10⁻⁴ | 1.2×10⁻⁶ | +6.8×10⁻⁵ | 1.9×10⁻⁷ | 1.7×10⁻⁷ | 1.000001 | 1.000001 |
| 1 | 10 | 1.67658×10⁻⁴ | 1.67621×10⁻⁴ | 1.6760×10⁻⁴ | 2.2×10⁻⁴ | +9.8×10⁻⁵ | 5.6×10⁻⁶ | 7.5×10⁻⁸ | 3.0000001 | 3.0000001 |
| 1 | 3.6 | 9.49688×10⁻⁴ | 9.49657×10⁻⁴ | 9.4974×10⁻⁴ | 3.3×10⁻⁵ | −8.5×10⁻⁵ | 2.9×10⁻⁵ | 3.1×10⁻⁷ | −0.19999928 | −0.19999928 |
| 3 | 3.3 | 1.00032×10⁻¹ | 9.99974×10⁻² | 9.9992×10⁻² | 3.4×10⁻⁴ | +5.6×10⁻⁵ | 1.1×10⁻³ | 2.1×10⁻³ | −0.34341119 | −0.34341112 |
| 2 | 6.23125 | 6.78229×10⁻³ | 6.79437×10⁻³ | 6.7913×10⁻³ | 1.8×10⁻³ | +4.6×10⁻⁴ | 9.9×10⁻⁶ | 1.6×10⁻⁵ | 1.1157226 | 1.1157226 |

Columns: x is the mean of 2p² on the horizon, p max the largest |p|; "A − B" is |A − B|/B of the two grids. "vs ref" is
(B − reference)/reference, where the reference is the last row of `cauchy_horizon.csv` for that solution and D (its
spread over its M rows is 7×10⁻⁹ in x at D 4 and zero in the digits shown for the others; in p max it is up to 4×10⁻⁴).
The pass bar is |vs ref| ≤ max(10⁻³, grid A − B). Every error in this note is the difference of two grids, an estimator
range of two discretizations and not an enclosure.

The wave on the horizon is a pure tone at D 4, 5 and 6: p₃/p₁ is 2×10⁻⁷ to 5×10⁻⁷ against 4×10⁻⁷, 3×10⁻⁷ and 2×10⁻⁷ for
the reference. It is larger in my solution where my grids are coarser: 6×10⁻⁶ at D 10, 3×10⁻⁵ at D 3.6, and at solution
3 D 3.3 1.1×10⁻³ against 2.1×10⁻³, where my two grids differ by 3×10⁻⁴ in max|p|. These ratios decide nothing about x,
which they change at second order.

## 5. Controls

Grid A at D 4, from `horizon_check.py controls` (exit code 0 when all four are seen):

```
D 4, grid A:
  base     x=1.471045e-06 (+2.17e-06 of ref)  max|p|=1.212867e-03  series constraint=2.9e-09
  coef     x=1.746855e-04 (+1.18e+02 of ref)  max|p|=1.323612e-02  series constraint=1.0e-03
  reverse  x=1.409115e-06 (-4.21e-02 of ref)  max|p|=1.187062e-03  series constraint=1.3e-09
  c2       x=1.481947e-06 (+7.41e-03 of ref)  max|p|=1.188015e-03  series constraint=2.7e-09
  up       x=1.471474e-06 (+2.93e-04 of ref)  max|p|=1.213044e-03  series constraint=2.9e-09
  up2      x=1.475375e-06 (+2.95e-03 of ref)  max|p|=1.214652e-03  series constraint=2.8e-09
  lo2      x=1.466806e-06 (-2.88e-03 of ref)  max|p|=1.211118e-03  series constraint=2.9e-09
  d ln x / d ln s = 0.291 from s = 0.99 and 1.01; predicted shift of x at s = 1.001 +2.91e-04, measured +2.91e-04
  control coef: seen
  control reverse: seen
  control c2: seen
  control scale: seen
```

The scale control moves x by 2.9×10⁻⁴, below the pass bar of 10⁻³ and above my grid difference (2×10⁻⁶), so only the
grid-level comparison sees it. x changes slowly with the size of the cone field (d ln x/d ln s = 0.29).

The (v, v) field equation is not used by the program. On the series it holds to 3×10⁻⁹ of its largest term at D 4 on
grid A, and to 1×10⁻⁸ at the worst state (column constraint_B), and with the wrong coefficient it is 10⁻³.

## 6. What did not work, and limits

- **The exponent.** `horizon_check.py epsfit SOLUTION:D` (96 nodes in ξ, grid A of the state otherwise) tries two ways.
  (a) A joint fit over 32 phases of the echo of φ = Σ cⱼξʲ + ξᵖ Σ bⱼξʲ, with models of four orders. It does not work:
  the models give p between 0.33 and 1.32 at D 3.6, between 1.54 and 1.83 at D 5 and between −0.50 and 0.56 at solution
  3 D 3.3, with errors of 0.03 to 0.5 from the curvature of the sum of squares. The last Chebyshev nodes carry an error
  of about 3×10⁻⁴ in φ, the same for 24 to 96 nodes and for any time step, which is larger than the non-smooth part
  there. (b) The Chebyshev coefficients of φ(ξ) along the ray: a term ξᵖ at the end ξ = 0 gives |c_k| ∼ k^{−(2p+1)}, and
  a smooth term gives none. The fit over k from k₀ to 95, for k₀ = 10 to 20, is:

  | state | formula 1 + ε | plain fit, median (half range) | with 1 + b/k, median (half range) | p |
  |---|---|---|---|---|
  | solution 1, D 3.6 | 0.8000007 | 0.7987 (0.0027) | 0.8120 (0.0048) | 0.8053 ± 0.0067 |
  | solution 1, D 5 | 1.5000016 | 1.4925 (0.0020) | 1.5073 (0.0056) | 1.4999 ± 0.0074 |
  | solution 3, D 3.3 | 0.6565886 (0.65 without x) | 0.6430 (0.0077) | 0.5679 (0.0237) | 0.6055 ± 0.0376 |

  The last column is the midpoint of the two medians and half their difference, which is the error I use; the half range
  over k₀ is smaller than the difference at every state. The plain fit is biased low and the corrected one is not stable
  at D 3.3, so that state has the largest error. At D 4, 6 and 10, 1 + ε is 1 + 1.5×10⁻⁶, 2 + 1.0×10⁻⁶ and 4 + 1.1×10⁻⁷:
  the term ξᵖ with that small an excess over an integer is ξ² ln ξ times 10⁻⁶ and lies under the noise, so no exponent
  can be read.
- **Floquet exponent.** The outgoing rays approach the horizon like e^{μσ}, and my derivation says 1 + μ = x. The mean
  of the linearization along z_H(σ), column floquet_B of the table, is +1.4×10⁻⁵ at D 4 (x = 1.5×10⁻⁶), +1.2×10⁻⁶ at D 5
  (1.08×10⁻⁶), +5.0×10⁻⁷ at D 6 (5.03×10⁻⁷), −4.0×10⁻⁶ at D 10 (2.8×10⁻⁸), +5.2×10⁻⁴ at D 3.6 (9.0×10⁻⁷), +5.0×10⁻⁵ at
  solution 2 D 6.23 (4.6×10⁻⁵) and +1.5×10⁻² at solution 3 D 3.3 (1.0×10⁻²). It agrees where it is resolved: to 11% at D
  5, to the two digits of the column at D 6 and to 8% at solution 2 D 6.23. Elsewhere it is noise (it takes ∂_ξk at ξ =
  0, where the non-smooth part sits). At solution 3 D 3.3 it is 50% above x (1.5×10⁻² against 1.0×10⁻²), so the relation
  is *not* confirmed where x is large, and I did not find out whether the cause is the derivative at the horizon or the
  relation.
- **Large D.** A series error ε₀ at ν₀ grows like (ν/ν₀)^{n−1} in the k mode on the way to the horizon. At solution 1
  the march ends at ν₁ = 1.1 to 2.8 (column nu1_B) and ν₀ = ((1−a)ω₀)^{1/(1−a)} is 0.02 to 0.1, so for n = 8 the factor
  is 10⁷ to 10¹⁰ and ω₀ = 0.30 with 60 orders is needed (ω₀ = 0.15 with 16 orders gives x off by 35% at D 10). At
  solution 2 the horizon is nearer the cone (ν₁ = 0.474 at D 6.23) and the horizon is not at one ν: 1 − y k̂ differs
  between S at the same ν, so the slices are poorly adapted. At D 12 (n = 10, a = 0.456) the march in 64 bits ends in no
  result (a negative x). The note says the same of its own program, in 64 bits from about D 70; mine fails from about D
  11. I did not try extended precision.
- **Solution 2 at D 6.23125** agrees (x +1.4×10⁻⁶, p max +4.6×10⁻⁴ against the reference) but my two grids differ by
  2×10⁻³, so the claim there is only as good as that.

## 7. Findings on `notes/CAUCHY_HORIZON.md`

Checked and found right: ε = (n/2 − 1 + x)/(1 − x) (§2, derived again in section 2 above); the sign change at x = (4 −
D)/2; that x of solution 1 is below 1.6×10⁻⁶ (largest 1.52×10⁻⁶ at D 4.25); that √x is largest at D 4.25 and falls
54.98-fold to D 60 and then stays level; that the D 4 rows of 64 and 192 points agree in ε to 7×10⁻⁹ (the note says
10⁻⁸).

1. **wrong** (§1): "The change of sign is at x = (4 − D)/2, so within 2×10⁻⁶ of D = 4." With x = 1.4710×10⁻⁶ at D 4 the
   root is D = 4 − 2x = 4 − 2.94×10⁻⁶: within 3×10⁻⁶.
2. **gap** (§1): the line "TABLE" stands where the table should be (line 29), and the next line explains a column "left
   out" that is on no page. The note has no table; the numbers are in `cauchy_horizon.csv` and in the graph only, and
   that file calls the column `constraint`.
3. **gap** (§1, §3): no run of the note measured ε. The `eps` column of `cauchy_horizon.csv` is (D−2)/(2(1−x)) − 1 with
   x = mean 2p² in every row, so "φ = smooth + y^{1+ε}" and "the slope grows like y^ε for D < 4" are consequences of the
   argument in §2, which I derived again and agree with, and not measurements. The status word "numerical evidence"
   holds for x; for the exponent it was an argument. The second program now reads the exponent from the Chebyshev tail
   at D 5 (1.4999 ± 0.0074) and at D 3.6 (0.8053 ± 0.0067), which confirms n/2 to 1%, and agrees in x at x = 0.010
   (solution 3 at D 3.3). At D 4, 6 and 10, and for the small-x part of ε, it stays an argument.
4. **gap** (data): `cauchy_horizon.csv` has rows for 27 pairs (solution, D) that have no row in `cone_data.csv` at any
   M, among them solution 2 at D 7, 8.5, 9, 10, 14 to 120 (the D 10 of this task), solution 3 at D 47 to 100, solution 4
   at D 30 to 40.75, and solution 1 at D 3.2, 7 and 85. Those rows cannot be rerun from the repository. (The rows of
   other M for D that are in `cone_data.csv` come from `--points`, as §3 says.)
5. **gap** (data): `cone_data.csv` has no header that explains its columns (the first line is `solution,D,M,Delta,k,m`).
   What I needed: k runs along log time, that is against ln r, with spacing Δ/(2M); m = dφ/d ln r on the cone; the field
   is antiperiodic over a half echo (m(k + M) = −m(k)); and the normalization of φ (R_ab = 2(D−2)∂φ∂φ) that is only
   implicit in b_s = b(2p² − g). I took the first three from the docstring of `cone_states.py` and checked them on the
   smoothness of the data; the normalization is confirmed by the agreement of x.
6. **wording** (§1, §2): "x is the mean of 2p² on the horizon" does not say with respect to what. It is the mean in ln r
   over an echo. `two_p2` and `mean_g` are two estimates of it that agree to 10⁻¹² at D 4, to 1.7×10⁻⁴ at solution 3 D
   3.3 and to 5×10⁻³ at solution 3 D 3.2 (1.0747×10⁻² against 1.0800×10⁻²); which one is x should be stated.
7. **wording** (§1): "In every D computed x is below 1.6×10⁻⁶, so ε is (D − 4)/2 almost exactly" holds for solution 1
   only. The CSV has x up to 1.1×10⁻³ (solution 2, D 3.93), 1.1×10⁻² (solution 3, D 3.2; ε = −0.3935 against −0.4) and
   5.1×10⁻⁵ (solution 5).
8. **wording** (§1): ε = 1.471043997×10⁻⁶ has ten digits, but its own two states (M = 64 and 192) give 1.471044007 and
   1.471043997: the spread is 7×10⁻⁹, so the value is 1.4710440×10⁻⁶ to seven digits.
9. **gap** (CSV): `max_p` differs between M rows by up to 4×10⁻⁴ (D 10: 1.6754×10⁻⁴ against 1.6760×10⁻⁴) while `two_p2`
   is the same to 16 digits, so they are not computed alike; `two_p2` is evidently from the harmonics and `max_p` from a
   sample. The note says "the largest |p|" without an error.
10. **wording** (§3, §4): "No second program has repeated the values for D ≠ 4" and "Open: solutions 2 and up" are out
    of date once this review is accepted (second program: solution 1 at D 3.6, 4, 5, 6, 10, solution 2 at 6.23125,
    solution 3 at 3.3), and the CSV already has solutions 1 to 6.


## 8. Commands

From the root (4 processes, about 4 minutes for the table):

```
python3 solver/cauchy/horizon_check.py symbolic                      # the Ricci check, exit 0
python3 solver/cauchy/horizon_check.py table                         # writes solver/cauchy/data/horizon_check.csv
python3 solver/cauchy/horizon_check.py controls                      # exit 0 when the four controls are seen
python3 solver/cauchy/horizon_check.py run 1:10 --grid=B             # one state
```
