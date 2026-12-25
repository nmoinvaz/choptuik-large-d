# A law for the list of echoing solutions at D = ∞ (#1326)

Work in progress, 2026-12-25. Script: `solver/inner_conv/ladder_law.py`.

## Forecast, written 2026-12-25 18:51 UTC, before any solve of solution 8 at D = ∞ was read

From `ladder_law.py forecast` (the two conditions of the script's docstring; gR, gI and A²/⟨F²⟩ continued from the lower solutions as
polynomials in 1/(n + 1)). The same code, given solutions 3 to 6, gives solution 7 to 8×10⁻⁶ in A and 1.9×10⁻⁴ (low) in ω.

| solution | A | ω/ω₁ | Δ |
|---|---|---|---|
| 8 | 6.6739 ± 0.0003 | 1.5282 ± 0.0002 | 1.0757 ± 0.0002 |
| 9 | 7.0275 ± 0.0010 | 1.5849 ± 0.0006 | 1.0373 ± 0.0004 |

The ± is the miss I expect, no bound. A miss of more than three times that refutes the law as used here.

**Withdrawn as a test, 19:10 UTC.** Plain polynomials predict solution 8 as well as the law does (A² and ω² as cubics in √(n + 1): 6.6739
and 5.8411). Solved at M 17, solution 8 has A 6.67447 and ω/ω₁ 1.52824: ω inside the stated miss, A at twice of it. Neither says anything
for the law.

## The far forecast, written 19:21 UTC

`ladder_law.py far` uses solutions 1 to 7 only and was committed at 19:11 UTC (89b641ad1, `data/ladder_law_far_forecast.csv`), with sixteen
plain polynomials as nulls. Seen by then: 8 to 12 at M 17. Seen by 19:21: 13 and 14 as well. Nothing above 14.

| n | law: ω | A | k | phase step − 2π | step of ω² | nearest null minus law, ω and A |
|---|---|---|---|---|---|---|
| 20 | 7.955 | 10.029 | 0.0479 | 0.072 | 2.35 | +0.062 and −0.074 (A², ω² quadratic in √(n + 1)) |
| 30 | 9.288 | 12.059 | 0.0426 | 0.052 | 2.27 | +0.113 and −0.141 (the same) |
| 40 | 10.425 | 13.764 | 0.0398 | 0.041 | 2.22 | +0.160 and −0.208 (the same) |

**Pass:** at n = 20 ω and A within 0.03 of the law, at 30 within 0.055, at 40 within 0.08 (half the distance to the nearest null), with a
solve error below a tenth of that. The phase step minus 2π must fall with n and stay below 0.1 from n = 20 on. **Fail:** anything else. The
law's limits, with nothing fitted: phase step 2π, k → 0.02726, step of ω² → 1.932, step of A² → 4.008, step of ⟨F²⟩/2 → 2.048.

## The second form, committed 19:40 UTC (fc881464c) as a new hypothesis

It was made after states up to 11 at M 17 to 33 had been seen, and after 12, 13 and 14 at M 17 (ω off by up to 4×10⁻³). Nothing above 14 has
been seen. In it the partner of the zigzag at −s₀ is the tail s → ∞, not the zigzag shifted by half a period (derivation below). With
L₂ = ⟨F²⟩/2, k the shape number of the center, ℓ = ln(2ω/artanh k) and E(k) the integral of `ladder_law_tail.py`:

```math
L_2+\frac1\pi\Bigl[\arg\Gamma(1+i\omega)+\omega\ln\frac{2\,\mathrm{artanh}\,k}{\omega^2}\Bigr]-\frac12=2n+p(\ell),\qquad
\omega^2\,\mathrm{Re}\,E(k)+\frac{\pi\omega}{2}=q(\ell).
```

For large ω the bracket is −ω ln(eω/(2 artanh k)) + π/4 and vanishing terms. p and q are quadratics in ℓ, so six free numbers. A follows from k
by the shape's first harmonic times a quadratic in k (three more, for A only). The rivals carry six too: the first form (zigzag, 1, ln ω and
ln|s₁/s₀| in each condition) and A², ω² as quadratics in √(n + 1). "Tail, 4" has p and q linear, "plain, 8" cubics. All are fitted to
solutions 2 to 9 (`data/ladder_law_forms_forecast.csv`, `ladder_law_tail.py forms --first=2 --write`).

**Scored on n ≥ 15 only**, by ω and k, at states whose M step moves ω by less than a tenth of the distance between the forms.

## The derivation, step by step

*Proved* means by hand below, or by the file named. *Assumed* means used without a proof. Nothing here is a proof of the law.

**The problem.** At D = ∞ the center is a curve in the plane with metric dX² − dT² that moves with its curvature κ. This picture is taken from idea 1 of
[NEW_MATH.md](NEW_MATH.md) (*checked symbolically*, `solver/newmath/curve_flow_check.py`). It is the mean curvature flow in the Minkowski plane [1]. With s = r²/(2n) as the time of
the motion and φ the rapidity of the tangent, φ_s = κ_l, κ = φ_l and κ_s = κ_ll − κ³, where l is the length along the curve and l = t at s = 0.
Echoing means that κt depends on S = ω²s/t² and has period 2π in ϑ = ω ln|t|. The solution is smooth when its power series in s converges. The
series in general diverges, and its Borel sums on the two sides of the line S > 0 differ by exponentially small terms, one complex amplitude S_ν for each odd
harmonic ν. Convergence means that all S_ν vanish. S₁ = 0 is two real conditions, for A and ω. *Assumed:* the conditions for ν ≥ 3 are met by
small changes of the center's higher harmonics, one complex number each.

**Step 1, the center for large ω.** For ω → ∞ only the derivative in ϑ is left of t∂_t = ω∂_ϑ − 2S∂_S. Then

```math
\frac{\kappa^2t^2}{\omega^2}=a(S)-B\cosh 2\varphi,\qquad a=B\coth 2B(S+S_0)
```

solves the motion for every constant B (*proved* by insertion). It is Halldórsson's exact solution sin y = e^(−t) sin x [1, Theorem 11.1], which he
calls in some sense the Minkowski analogue of the Grim Reaper wave; it starts at his t = 0 from the triangle wave. The oscillaton of
Rozali and Way's limit equations, their Eq. (2.9) [2], is the same curve (`curve_flow_check.py`, C8). No paper read for this work links the two, which is
a statement about the reading and not a claim of priority.
lines, and at S₁ = −S₀ + iπ/(2B) the same zigzag moved by half a period. Let 2πC(S) be the length of a period. C(0) = 1 fixes B, so one number is
left, the shape number k = B/a(0) = tanh 2BS₀. *Assumed:* the true center tends to this form. Measured on the solutions, κ² misses it by 0.68% at
n = 2 and 0.48% at n = 7.

**Step 2, a small disturbance for large ω.** A normal displacement f obeys f_s = f_ll − κ²f. Put f = t e^(iνϑ − W) with W = ω²w₀ + ωw₁ + … .

- Order ω⁴: −w₀′ = (2Sw₀′ − ∂_ϑw₁)²/c² with c = ∂l/∂t. Take the root, multiply by c and average over a period. This gives w₀′ = −C²/(4S²).
- Order ω³ gives in the same way the mean of w₁, −iν ln S, for every C.

So a disturbance is e^(ω²∫C²/(4S²)dS) S^(iνω) times a factor without ω in the exponent (*proved* as a formal expansion). Near S = 0, c_s = cκ²
averaged over a period gives C² = 1 + 4(L₂/ω²)S + …, with L₂ = ⟨F²⟩/2. The integral therefore has a simple pole's residue L₂/ω² at S = 0. On the
half circle above S = 0, from S < 0 to S > 0, it gains exactly −iπL₂/ω². This is why ⟨F²⟩/2 and no other number of the center sets the phase.

**Step 3, the tail (the Kummer step).** For S ≫ 1 the rapidity is small: φ ≈ αe^(−2BS) cos ϑ with α = e^(−2BS₀), and C² → C∞² = 1/(2B). There the motion is
the heat equation on a line, φ_s = φ_tt/C∞². Put x = C∞²t²/(4s) = C∞²ω²/(4S).

1. Start from |t|^(iω) at s = 0. Each power of s takes two derivatives, so the term s^m carries iω(iω − 1)…(iω − 2m + 1)/(C∞^(2m) m!). In x,

```math
\varphi=|t|^{i\omega}\sum_{m\ge0}a_mx^{-m},\qquad a_m=\frac{(b)_m(b+\frac12)_m}{m!},\qquad b=-\frac{i\omega}2,\qquad (b)_m=b(b+1)\cdots(b+m-1).
```

2. This is the asymptotic series of z^b U(b, ½, z) at z = −x, with U Kummer's second function (DLMF 13.7.3). It diverges, since a_m grows like m!.
3. All a_m x^(−m) have nearly the same phase for x > 0, so x > 0 is the line on which the Borel sums from the two sides differ. The difference is

```math
\Delta\varphi=\pm\,|t|^{i\omega}\,\frac{2\pi i}{\Gamma(b)\Gamma(b+\frac12)}\,x^{b}e^{-x}\,U(\tfrac12-b,\tfrac12,x),
\qquad \Gamma(b)\Gamma(b+\tfrac12)=2^{1+i\omega}\sqrt\pi\;\Gamma(-i\omega).
```

 By hand: (b)_m(b + ½)_m/m! = Γ(m + 2b − ½)(1 + O(1/m))/(Γ(b)Γ(b + ½)). Write Γ(m + β) = ∫₀^∞ y^(m+β−1)e^(−y)dy with β = 2b − ½ = −½ − iω. The sum over m is
 ∫y^(β−1)e^(−y)/(1 − y/x)dy, and passing the pole y = x on the two sides differs by 2πi x^β e^(−x). That is the formula's leading term, as U(½ − b, ½, x) → x^(b−½).
4. 1/Γ(−iω) has no zero for ω > 0, so **the tail alone never satisfies S₁ = 0.** An echoing solution needs a second source of the same size.

Items 1 to 4 are *proved* for the heat equation: item 3 is the connection formula of U (DLMF 13.2.41). `ladder_law_tail.py check` compares its two sides (they agree
to 10⁻²⁰) and the a_m with their growth (3×10⁻⁷), and `--mutate=gamma`, a Γ(+iω) in place of Γ(−iω), fails both. *Assumed:* the true center's tail adds to the jump
only a factor that depends on ω and k through logarithms and powers. The nonlinear terms at S of order 1/B are not small against 1, only against ω.
5. For S ≪ 1/B the jump continues as step 2 says: e^(−x) and x^(−iω) are its two factors for C = C∞. *Assumed:* the terms that step 2 leaves out
stay bounded on the way from S = ∞ to S → 0.

**Step 4, the zigzag at −S₀.** Step 2 fails where S + S₀ is about S₀/ω. The disturbance born there has some amplitude 𝒦. In the variable ω(S + S₀)/S₀ the equations
hold one number only, ℓ = ln(2ω/artanh k), from C² ≈ (2y/π²) ln²(4/(By)) at y = S + S₀. So 𝒦 = 𝒦(ℓ). *Assumed:* 𝒦 ≠ 0, and ln 𝒦 grows like a power of ℓ.

**Step 5, the balance.** S₁ = 0 when tail and zigzag cancel. Divide the tail's part by the zigzag's, both at small S > 0, and let E(k) be the integral of
C²/(4S²) from −S₀ to S along a path above 0, plus C∞²/(4S), for S → ∞. The ratio is

```math
\exp\Bigl[-\omega^2E(k)+i\omega\ln\frac{2S_0e^{i\pi}}{C_\infty^2\omega^2}\Bigr]\,\frac1{\Gamma(-i\omega)}\times\bigl(\text{powers of }\omega,\,k\text{ and }\mathcal K(\ell)\bigr),
\qquad \frac{2S_0}{C_\infty^2}=4BS_0=2\,\mathrm{artanh}\,k .
```

Its phase grows by 2π from one solution to the next and its size is 1. With Im E = −πL₂/ω² (step 2), arg Γ(−iω) = π/2 − arg Γ(1 + iω) and |Γ(−iω)|⁻² = ω sinh(πω)/π,

```math
\pi L_2+\omega\ln\frac{2\,\mathrm{artanh}\,k}{\omega^2}+\arg\Gamma(1+i\omega)=2\pi n+O(\ln^p\omega),\qquad
\omega^2\,\mathrm{Re}\,E(k)+\frac{\pi\omega}2=O(\ln^p\omega).
```

These are the two conditions of the second form. The second says that Re E(k) → 0, so k tends to a fixed number k∞ = 0.02752, and then the first says that
ω² grows by 2/(L₂/ω²) = 1.895 from one solution to the next.

**Step 6, the zigzag at S₁, and which partner wins.** The zigzags at −S₀ + iπm/(2B) send disturbances too. Their size against the tail's is, in the leading
exponents, e^(0.0066ω² + 0.009ω) for m = 1 at k = 0.0275, with 0.0018, 0.0009 and 0.0005 in place of 0.0066 for m = 2, 3, 4. At ω = 6 the factor for m = 1 is only 1.4.
For ω → ∞ it must win if its amplitude is not zero, and the balance is then the first form: Φ(k) = ∫C²/(4S²)dS from −S₀ to S₁ replaces E(k). Its limits are
k∞ = 0.02726 and a step of ω² of 1.932, 2% above the tail's. In the range that can be solved both partners are of the same size, so neither form is exact there.
The amplitude at S₁ is the complex conjugate problem of step 4, so no new function enters.

## The solutions 1 to 11

`data/ladder_law_solutions.csv` (`ladder_climb.py solutions`), numerical evidence. Every solution was solved with several numbers of harmonics M: 1 to 5
with six, 6 to 11 with three (6 and 7 have older rows at six M, up to 49, at a J that was too small for 7). **None of the eleven has only one M.** J is the power at which the series is cut, a the scale of its variable.

| n | Δ | A | M solved | J | a | last step in M | J + 30 | residual, other code | verdict |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1.643893745125357513722869 | 2.719205 | 17, 21, 25, 33, 41, 49 | 70 | 0.0744 | 1.0×10⁻³⁵ | 0 | 6.6×10⁻¹⁵ | good |
| 2 | 1.496022781007737448646148 | 3.668511 | 17, 21, 25, 33, 41, 49 | 70 | 0.0473 | 1.1×10⁻²⁷ | −2.6×10⁻³¹ | 6.0×10⁻¹⁵ | good |
| 3 | 1.3852986176814631453 | 4.365165 | 17, 21, 25, 33, 41, 49 | 70 | 0.0355 | −7.7×10⁻²² | 3.6×10⁻²² | 1.5×10⁻¹⁴ | good |
| 4 | 1.2986142107235 | 4.939748 | 17, 21, 25, 33, 41, 49 | 70 | 0.0287 | −1.5×10⁻¹⁸ | 3.2×10⁻¹⁵ | 2.0×10⁻¹⁴ | good |
| 5 | 1.228212336369 | 5.439356 | 17, 21, 25, 33, 41, 49 | 80 | 0.0242 | 2.7×10⁻¹⁶ | 5.6×10⁻¹⁵ | 1.6×10⁻¹⁴ | good |
| 6 | 1.169417644 | 5.887071 | 25, 33, 41 | 90 | 0.0210 | −2.6×10⁻¹⁰ | −1.3×10⁻¹⁴ | 1.8×10⁻¹⁴ | good |
| 7 | 1.11925190 | 6.296178 | 25, 33, 41 | 98 | 0.0186 | 1.0×10⁻⁹ | −1.3×10⁻¹³ | 2.5×10⁻¹⁴ | good |
| 8 | 1.0757192 | 6.675133 | 25, 33, 41 | 90 | 0.0205 | 2.5×10⁻⁸ | −2.1×10⁻¹¹ | 7.3×10⁻¹⁴ | good |
| 9 | 1.0374245 | 7.029710 | 25, 33, 41 | 97 | 0.0187 | −4.6×10⁻⁸ | −9.3×10⁻¹² | 3.7×10⁻¹⁴ | good |
| 10 | 1.003357 | 7.364050 | 25, 33, 41 | 104 | 0.0171 | −3.5×10⁻⁷ | 3.1×10⁻¹⁰ | 6.0×10⁻¹⁴ | good |
| 11 | 0.972766 | 7.681246 | 25, 33, 41 | 110 | 0.0158 | −8.6×10⁻⁸ | 3.1×10⁻⁹ | 5.5×10⁻¹⁴ | good |

- "Last step in M" is the change of Δ from the last but one M to the last. "J + 30" is the change when 30 powers are added, at the same M for 1 to 5 and
  at M 25 for 6 to 11. Changing a by a factor 0.8 as well gives the same numbers in every row. Digits of Δ are printed as far as both changes allow.
  None of these is a bound.
- "Residual, other code" is the largest residual of the equations in the older solver `conv_v.py`, in float64. A planted relative fault of 10⁻⁶ in one
  product (`LADDER_FAULT=1`) raises it to 4×10⁻⁶ and the check exits 1.
- Against the certified periods: Δ₁ differs by 4.1×10⁻²⁵ from [A_all.md](../proof/A_all.md) and Δ₂ by 3.9×10⁻²¹ from
  [A_all_second_nk.md](../proof/A_all_second_nk.md), inside its ±8.5×10⁻²¹.

**How high J must be.** The condition Y_(J+1),1 = 0 picks out a solution only where the growing part g of Y_(J+1),1 is far above the part that stays bounded.

- *The first rule*, used for the rows above: the smallest J with J ln(2a) + ln J! + πω/2 ≥ 40. It counts the growth of the powers and leaves out how small
  the coefficient in front is near a solution. Measured halfway between two solutions, ln|g| is far below this nominal size: by 11 at n = 4, 23 at n = 9, 42 at
  n = 16 (`data/ladder_law_growth.csv`). So at J from this rule the solve grew weaker with n. Adding 30 powers moved ω by 5×10⁻⁸ at n = 13, 2×10⁻⁶ at 14,
  1.6×10⁻⁵ at 15 and 7.9×10⁻⁵ at 16 (`data/ladder_law_rungs.csv`).
- *The rule now*: ln|g| = (J ln(2a) + ln J! + πω/2 + 15.573 − 1.016ω²)/1.2543, three constants fitted to held solves at n = 3 to 10, and J such that it is 12 or
  more. `ladder_climb.py growth` solves at a point halfway between two solutions and exits 1 when the measured ln|g| is off the rule by more than 4, a factor 55.
  With `--mutate=loss`, which uses the nominal size, it fails.
- *What it means for the error.* Over the solutions 2 to 16 the change of Δ with J + 30 follows e^(−ln|g| − 10.3) through 26 decades, and it was e^(−ln|g| − 7.9)
  at most. The table's decimals are limited by that size too. `ladder_climb.py solutions` refuses to write a table with a row of fewer than 6 such decimals. Two
  controls do fail: solution 9 at M 13, J 70, and the older row of solution 7 at J 80 (4 decimals).

A solve at too small a J converges to a wrong root: it gave a false solution 11 at ω 6.397 (the right one is at 6.459).

**How far the series variable may reach.** The scale a of the series variable is given as r = a/(4S₀/ω²), and r = 1 is the limit: there the harmonics stop
falling. r = 0.8 was **found by trying** on solutions 8 to 11: r = 0.65 needs a much larger J, r = 1 leaves the last harmonic at 4% of the first. No argument
gives 0.8.

**The refused solution 17.** The walk from 16 to 17 came out at ω 7.4695, where 7.503 was expected, and its guard refused it (off by 0.2 of a step). The cause is the
first rule. At its J the growing part was below the bounded part. The walk tries to keep |g| near 10, so it raised a step by step until r was 0.94, near the limit.
There neither more powers nor more harmonics repair the root: J 147 in place of 116 gives 7.4813, M 25 in place of 17 gives 7.4690. The walk now takes J from the
rule above and keeps r ≤ 0.84, a 5% margin on 0.8 chosen by hand.

## Is every solution on the list, and no other

The solutions are the zeros of g = Y_(J+1),1 at given A and ω, all other harmonics solved. The number of zeros inside a loop is the winding number of g
along it. The loop around solution n is one cell of the second form: its phase from half a step below n to half a step above, its size within ±2 of the
solution's. So neighboring cells share a side, and the cells cover the strip along the curve without a gap.

`ladder_climb.py count` at M 13, `data/ladder_law_count.csv`: the winding number is −1 around each of the solutions 2 to 7. The argument of g never turns
by more than 0.9 between two points of a loop. So there is one solution in each cell, and none is missing between 2 and 7 (*numerical evidence*, at M 13).
Outside the strip nothing was searched. An earlier run at a smaller J gave 0 around 6 and 7. That J broke the rule above, and the run is withdrawn.

## Forecasts for every solution from 15 to 25, from 2 to 14

Written 20:36 UTC, before any solve of 15 was read: `data/ladder_law_forms_forecast_2_14.csv` (`ladder_law_tail.py forms --first=2 --last=14 --to=25 --write`), the same
three forms with the same numbers of constants. `data/ladder_law_forms_forecast_2_9.csv` holds the rows for every n from the earlier fit to 2 to 9.

## What a proof that the list never ends would need

The count above suggests an argument that needs no exact value of any amplitude. Take the two sources of S₁ in the balance, P (tail, or the zigzag at S₁) and Q
(zigzag at −S₀), as functions of k and ω. Look at a long rectangle in the plane of k and ω, k₁ ≤ k ≤ k₂ around k∞ and ω_a ≤ ω ≤ ω_b.

- On the side k₁ Q is more than twice P, and on the side k₂ it is the other way round, because R′(k) ≠ 0 at k∞ (R′ = 26.5, first form) multiplies ω².
- Along the sides the phase of P/Q moves by ω²·I(k), with I(k∞) = 3.25. So the winding number of S₁ around the rectangle grows like (ω_b² − ω_a²)·I/2π.
- The top and the bottom add at most a bounded amount. Each unit of the winding number is a zero, so the number of solutions grows without limit.

What this needs, in order:

| step | statement | state |
|---|---|---|
| 1 | for ω ≥ ω₀ and k near k∞ there is a center close to the separable one with S_ν = 0 for every odd ν ≥ 3, and it depends continuously on k and ω | **missing**, and the first obstacle: infinitely many conditions, uniformly in ω |
| 2 | that center's rapidity continues to complex S up to a distance of order S₀/ω from −S₀ and S₁, and to S → ∞ | missing; the separable part is explicit |
| 3 | S₁ = P + Q with both exponents of step 2 of the derivation and errors of o(ω²) in ln P and ln Q | formal (step 2); the tail's part is proved for the heat equation (step 3) |
| 4 | the amplitude of the zigzag is not zero, and its logarithm is o(ω²) | **missing**: a nonlinear problem with one parameter ℓ, the smoothing of a null zigzag |
| 5 | no other source reaches the size of P and Q on the path used | missing; the exponents of the zigzags with m ≥ 2 are smaller |
| 6 | R(k∞) = 0, R′(k∞) ≠ 0, I(k∞) ≠ 0 | numbers of `ladder_law.py`; one-dimensional elliptic integrals, so interval arithmetic can certify them |
| 7 | when every S_ν is zero the series converges, so the zero is a smooth solution | assumed: Borel summability of the center's series with S > 0 as its only singular line (Braaksma's theorem). The certificates of `proof/A_all.md` avoid it by bounding a convergent series directly, one solution at a time |

Bounds of o(ω²) suffice, which is much less than the law's own error (powers of ln ω). For each single n the winding number of one cell, computed with interval
arithmetic, would prove that a solution lies there. That proves any finite part of the list, never the whole of it.

## What the flow says about the law

- The length of one period grows at the rate ∫κ² dl. So L₂, whose value at the solutions grows by about 2 from one to the next, is that growth rate at
  s = 0 in the units of step 2, and the action ∫C²/(4S²) dS is an integral over the squared length of a period.
- Both ends of the zigzag form's action are times at which the period has length 0: all its pieces are null. The law compares two such times.
- The area under half a period changes at the rate ∫κ dl, the difference of the largest and the smallest rapidity. This gives no condition on k.
- No conserved or monotone quantity was found that fixes k∞. It comes only from the equal size of the two contributions, Re ∫ = 0.
- Each corner of the triangle wave opens like the expanding hyperbola [1, after Theorem 11.1]. A disturbance of that hyperbola is the local problem behind
  the zigzag's amplitude, step 4 of the table above. It is not worked out here.

## Reference

[1] H. P. Halldórsson, Self-similar solutions to the mean curvature flow in the Minkowski plane R^{1,1}, arXiv:1212.0276v2 (2013); abstract, introduction
and Section 11 read here.

[2] M. Rozali, B. Way, Gravitating scalars and critical collapse in the large D limit, JHEP 11 (2018) 106, arXiv:1807.10283; Eq. (2.9), the oscillaton
of the limit equations, read by the coordinator of #1326 and not for this note.
