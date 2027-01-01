# Is a miss a phase that one region adds? The period law and the growing-rate chain (#1326)

Status words as in [AGENTS.md](../AGENTS.md). D = ∞ throughout. Code `solver/newmath/center_shift.py`, tables
`solver/newmath/center_shift_*.csv`, graph `solver/newmath/center_shift.svg`. `center_shift.py check RAW` runs every
command plain (exit 0) and with each `--mutate=` (exit 1); RAW is the folder `I1326-centershift-sprite/` of the
raw-data repository.

**Verdict.** The idea is right in the planted atom and is not established here. (1) In the atom the core alone gives the
defect at every energy, on the levels and between them. (2) For the period law the same test is neither passed nor
failed: held solves at four solution frequencies return the solved misses (size within 0.033, half phase within 0.003
turn), but at six frequencies between solutions the fit has a resolution of about 0.5 in size and 0.1 turn, and the
misses there (0.08 to 0.53; 0.001 to 0.114 turn) are inside it at 4 of 6, 5 of 6 miss the bar written before. (3) The
miss is not one region's phase: the timing miss varies with the tail's factor, the size miss with the center's source.
(4) The limit row, calculated from the center with nothing fitted, does not give the chain's bend: its Im T rises where
the stored one falls. The average slopes have the same size (1 to 6%), the shapes differ. (5) The test field is of heat
type after eliminating Q. *Numerical evidence* throughout; nothing here is derived except the atom's identity.

![The misses, solved and between the solutions, and the bend of the chain](../solver/newmath/center_shift.svg)

| item | result | status |
|---|---|---|
| 1 planted atom | the defect from the core alone, at any energy, equals the levels' defects to 2×10⁻⁷ and lies on the Ritz curve between them | *checked numerically*; the Gamma identity behind it *proved* (DLMF 13.14.33) |
| 2 period law, on the solutions | both remainders are smooth in ω: cubic through the four nearest solutions misses by 1×10⁻⁷ turn and 3×10⁻⁶ in size (median) | *numerical evidence*; no test of a phase, see below |
| 2 off the solutions | controls pass (0.033, 0.003 turn); 6 midpoints: bar missed at 5, outside the planted-noise error at 2 | *numerical evidence*, inconclusive |
| 3 where | the timing miss varies with the tail's factor, the size miss with the center's source | *numerical evidence*, from stored readings |
| 4 chain | the limit row does not give the measured bend: wrong sign, equal average size (1 to 6%), another shape | *numerical evidence*; not derived |
| 5 light | after eliminating Q the test field is parabolic in the variables of `mode_field.py` | *checked symbolically* |

## 1. The planted atom (item 1)

Radial equation −u″/2 + [λ(λ+1)/(2r²) + V]u = Eu with λ = 3/8, V = −2 for r < 1 (a flat core) and −1/r beyond.
Outside the core u = αf + βg with f = r^(λ+1)(1+…) and g = r^(−λ)(1+…), the two Frobenius solutions, analytic in E. The
decaying Whittaker function W_(ν,λ+½)(2r/ν), ν = (−2E)^(−1/2), is c_f f + c_g g, and by the reflection formulas
c_g/c_f = −G(ν) sin π(ν−λ)/sin π(ν+λ) with G smooth (checked to 10⁻²⁰). A level needs β/α = c_g/c_f, that is
tan πν = (1+ρ)/(1−ρ) tan πλ with ρ = −(β/α)/G. The core alone gives ρ, hence a defect μ(E), at every E, and a level is
where ν = n − μ(E). The levels come from a finite-difference solve of the whole equation (Richardson in h, first and
second order), which shares no code with the core's integration.

| quantity | value | bar |
|---|---|---|
| core integrator against the exact √r J_(λ+½)(Kr) | 3×10⁻⁹ | 10⁻⁶ |
| defect from the core alone against the level's, levels 1 to 6 | worst 2.1×10⁻⁷ | 10⁻⁵ |
| Ritz curve through levels 3 to 6 against the core's defect at four midpoints | worst 9.4×10⁻⁷ | 2×10⁻⁵ |
| control: a constant defect against the core's at the midpoints | 2.4×10⁻³ | over 20 times the Ritz curve's |

`--mutate=core` (core depth ×1.1) misses by 5×10⁻², `norm` (wrong power in G) and `levels` (wrong depth in the
finite-difference solve) fail too; all exit 1. This is the picture of the idea: a phase that the core adds, defined
between the levels, running smoothly through them. Not tested: the continuation through the threshold (Seaton), since λ
is not an integer here.

## 2. The period law's two misses (item 2)

The law's two conditions (`ladder_law_tail.py conditions`) at each solved solution give, with h = ½ (timing) − n and q
(size), the table `center_shift_table.csv`: h goes from −1.098 at 1 to −1.673 at 100, q from −2.83 to −8.91 at 46 and
back to −8.20. Both are smooth in ω at the spacing of the solutions (cubic through the four nearest solutions: median
leave-one-out miss 1×10⁻⁷ and 3×10⁻⁶, worst 8×10⁻⁴ and 2×10⁻², solutions 3 to 48).

**This is no test of a phase.** The solutions are a one-parameter list; a smooth miss along it holds for any such list.
The test is off the list: at ω between two solutions g does not vanish, but g divided by the tail's leading part is τ(ℓ)
+ K(ℓ)·exp(size + 2πi·half phase) (LADDER_LAW.md, "The two parts apart"), with the tail's own factor τ and the source's
amplitude K, both slowly varying in the shape variable ℓ. Their zero, ln|τ/K| and arg(−τ/K)/2π, is the pair of misses at
that ω. At a solution it equals (q, h). At another ω it is the miss function continued, if the idea holds.

**Held solves.** `center_shift.py offrun` solves the ladder at J 150, M 17 with ω and A held, from the nearest stored
state (n7, n8, n10, n11, n12), at 15 values of A (step 0.1) around the solved A at that ω, for the g of the first power
past the series. `offfit` fits ln(g/tail) = ln(τ + K·exp(size + 2πi·half)) with ln τ and ln K straight lines in ℓ (8
real numbers) over
|ℓ − ℓ_sol| ≤ 0.25, 0.35 and 0.5, with and without the slopes. Its pair (ln|τ/K|, arg(−τ/K)/2π) at ℓ_sol(ω) is compared
with the cubic through the four nearest solved pairs. The ± in the table is the spread over these fit choices, not an
error bar. Bars written before the run: controls within 0.15 and 0.03 turn, midpoints within the larger
of these and twice the worst control. The fit's misfit is 0.35 to 0.5 in ln g (rms), since g at one power carries the
swing. Planted truth: g made from τ and K with the slopes of the real fit, the zero put at the solved pair, complex
noise of 0.35 in ln g, the same A grid, 30 seeds (`offplant`; without noise the zero comes back to 10⁻³).

| ω | | size miss | half-phase miss (turns) | spread over fits (size; turns) | planted 95% error (size; turns) |
|---|---|---|---|---|---|
| 5.8409 | solution 8 | −0.003 | −0.0022 | 0.011; 0.002 | |
| 6.2622 | solution 10 | −0.033 | +0.0005 | 0.005; 0.002 | |
| 6.4591 | solution 11 | −0.013 | +0.0013 | 0.005; 0.001 | |
| 6.6483 | solution 12 | +0.012 | +0.0028 | 0.006; 0.001 | |
| 5.7273 | between 7 and 8 | +0.078 | −0.0013 | 0.41; 0.067 | 0.50; 0.091 |
| 5.9487 | between 8 and 9 | −0.221 | +0.0040 | 1.03; 0.113 | 0.52; 0.093 |
| 6.1593 | between 9 and 10 | −0.300 | +0.0164 | 0.88; 0.103 | 0.52; 0.094 |
| 6.3606 | between 10 and 11 | +0.091 | +0.0487 | 0.44; 0.119 | 0.51; 0.095 |
| 6.5537 | between 11 and 12 | −0.207 | +0.1141 | 0.17; 0.023 | 0.50; 0.099 |
| 6.7395 | between 12 and 13 | +0.529 | +0.0588 | 0.15; 0.109 | 0.45; 0.092 |

At the four solutions the zero is pinned by the rows where g nearly vanishes, and the fit returns the solved pair. At
the midpoints g has no zero, τ and K are extrapolated from the two flanks, and the error is that of the extrapolation.
The bar was met at 1 of 6 midpoints. Two of the six are outside the planted-noise 95% error (6.5537 in half phase, 0.114
against 0.099; 6.7395 in size, 0.529 against 0.452), by factors of 1.15 and 1.17. The solved pair changes by 0.13 in
size and 0.012 turn from one solution to the next, so the test resolves a few solutions' worth of change, not less. The
half-phase misses grow with ω (−0.001 at 5.73 to +0.114 at 6.55) as J 150 nears its floor: at ω of solution 15 (7.18)
the same solves give |g/tail| of about e⁻⁹ over 1.5 units of A and no crossing, and are void (raw folder,
`j150_too_low_omega15/`). So the off-solution continuation is consistent with a smooth curve through the solved misses
to about 0.5 in size and 0.1 turn, not shown at the registered bar, and not refuted; a tighter test needs higher J and
an average over powers that works above the crossing (the unmixed mean has no powers there: the late coefficients are
smaller than e⁴). The first two passes (g only, J 150, 5 and 4 frequencies) gave the same controls and the same midpoint
misses 11/12 and 12/13, and are kept in the raw folder.

## 3. Where the miss is picked up (item 3)

`center_shift.py split` takes the stored readings at solutions 3, 5, 8, 12, 16, 20 and 28
(`data/ladder_law_parts_at_solutions.csv`). The balance −τ = K exp(size + 2πi·half) makes q = ln|τ| − ln|K| and h = ½ +
turns(τ) − turns(K) mod 1 exact at these solutions, since K was read from it. The regions: τ is made on S > 0 out to the
cone, K at the zigzag S = −S₀ in the center.

| solutions 12 to 28 | change | from the tail (τ) | from the center (K) |
|---|---|---|---|
| size miss q | −1.013 | +0.177 | −1.191 |
| timing miss h (turns) | −0.1418 | −0.1442 | +0.0024 |

The timing miss changes with the tail's factor, the size miss with the center's source; the center's phase is a constant
three quarters of a turn (turns of K: −0.245, −0.231, −0.250, −0.247 at 12, 16, 20, 28). So the miss is not one region's
phase: each of the two numbers has its own region. The first order of τ in α² = (1−k)/(1+k), computed from the
equations' own recursion (`ladder_law_resonance.csv`, no fitted number), misses ln τ by 44% to 85% at α² ≈ 0.9, as
LADDER_LAW.md says it must.

Along the series (`profile`, one held solve at ω of solution 12, A 0.5 below the solution, J 150): the ratio of g's late
coefficients to the tail's leading part is flat for S/S₀ from 1.2 down to 0.78, ln −3.06 to −3.20 and turns −0.077 to
−0.043, and moves at S/S₀ above 1.3. At J 150 power j sees only S/S₀ from 0.78 to 1.6; the build-up above that is not
reached. *Numerical evidence*, one solve.

## 4. The chain (item 4)

T = 2πi/(dL/dm) from the stored dots (cubic in m), against T = c − d ln A/dλ of the limit row a₋ = (ω²/4)I₋(λ, 2) + T₋,
the roots of which are the chain to 2.7% (CHAIN_BEND.md 3), nothing fitted (`chain`, `center_shift_chain.csv`). The
limit's integral I₋ is taken on the grid of `cone_law_echo.py` up to X = 5. Beyond X ≈ 4 that grid's dG is rounding
noise (5.6×10⁻¹³ at X = 8), which exp((λ−2)X) amplifies at the high dots: with the full grid the Im T slope of solution
11 is +0.0250, with the cut +0.0222 (it does not change from X = 3.5 to 6).

| solution | slope of Im T per dot, stored | limit | sum | size, limit/stored − 1 |
|---|---|---|---|---|
| 7 | −0.0345 | +0.0362 | +0.0017 | +5.0% |
| 8 | −0.0298 | +0.0316 | +0.0018 | +6.2% |
| 9 | −0.0264 | +0.0279 | +0.0014 | +5.4% |
| 10 | −0.0240 | +0.0248 | +0.0008 | +3.3% |
| 11 | −0.0220 | +0.0222 | +0.0002 | +1.0% |
| 12 | −0.0205 | +0.0201 | −0.0004 | −1.9% |
| 15 | −0.0168 | +0.0153 | −0.0015 | −9.0% |

The bar written before the run was: Im T falls along the chain (sign as stored) and the size is within 20% for solutions
7 to 11, then 12 and 15. **Not met: the sign is wrong for every solution.** The size is right to 1 to 6%, and Im T of
the stored chain plus Im T of the limit is flat along the chain (slope 0.0002 to 0.0018 per dot, under 8% of either). Re
T does not cancel (−0.0079 stored, −0.0597 limit at solution 8).

**The two are not mirror images.** Only the average slopes cancel. The stored Im T falls faster and faster along the
chain and the limit's rises fast at first and then levels off. Dot by dot, the sum strays from a constant by at most 6%
of the stored spread at solution 6, 14% at 7, 25% at 8, 33% at 9, 40% at 10, 46% at 11, 50% at 12 and 58% at 15
(`chain`, last column; `--mutate=mirror`, a true mirror, fails). It grows with the solution number, so the equal average
size is taken as chance and nothing is built on it. The limit's own step is off by 20 to 26% (per-dot phase 0.74 to 0.81
of the wanted 1, 0.41 at 15 where one pair is two rates; `center_shift_chain.csv`), so even the mean delay is not
calculated from the center and the pure-power tail. The row's phase Φ = ln ρ exists for every L
(`center_shift_chain_phase.csv`, solution 11, from 0.6 steps before the first dot to 1.6 after the last) and runs
through the dots at 0.80 − 0.10i per dot, not 1. Beyond the last dot the cut sets T, so the end of the chain is not
read. Solution 15's seventh pair is two rates on the mirror line; the first is used.

## 5. Light (item 5)

`center_shift.py light` (sympy). With ∂_τ standing for λ + iμω, the test field's equations in `mode_field.py` are D₁χ =
cQ and (D₁ + 1)Q = 2cχ_u, D₁ = ∂_τ + 2u∂_u. Eliminating Q gives D₁D₁χ + (1 − uY²/2)D₁χ = 2c²χ_u, with c_u/c = Y²/4. The
second-order part is (∂_τ + 2u∂_u)², a perfect square: discriminant 0, one repeated characteristic direction, the curves
s = u e^(−2τ) = const. In (τ, s) it is ∂_τ²X + … = 2c²e^(−2τ)∂_sX: second derivative along the solution's time, first
derivative in the other variable, so of heat type, as a separate agent read it. At finite n the wave equation of ds² =
−2f du dv + r²dΩ_n is 2φ_uv + (n/r)(r_uφ_v + r_vφ_u) = 0, symbol ξ_uξ_v, two families of cones; with v = V/n and
division by n² the cross derivative has the coefficient 2/n against order-1 first-order terms, so the two families merge
as n grows. That the elimination of Q above is the large-n limit of this one is *formal*: it was not derived here.

For light rays: at D = ∞ the test field has no finite propagation speed and no null rays, so the tie of ringing to
circling light (Cardoso, Miranda, Berti, Witek, Zanchin, Phys. Rev. D 79, 064016 (2009), arXiv:0812.1806, entry checked
against arXiv) does not carry over as it stands: that tie is an eikonal statement for a hyperbolic equation, in which
the frequency is the orbit's angular velocity and the decay rate its Lyapunov exponent. What takes the rays' place here
is the complex-exponent WKB of LADDER_LAW.md step 2, e^(ω²∫C²/(4S²)dS), whose real part sets sizes and imaginary part
sets timing. A comparison with light is possible at finite D, where the cones exist; it was not made.

## What is derived, formal, numerical

| claim | status |
|---|---|
| c_g/c_f identity; the planted defect from the core alone | *proved* (reflection formulas); *checked numerically* |
| the eliminated test-field equation and its square-symbol | *checked symbolically* |
| the large-n limit of the wave equation as the same structure | *formal* |
| timing from the tail's factor, size from the center's source | *numerical evidence*, stored readings at seven solutions |
| the limit row gives the chain's bend | no: wrong sign and another shape, solutions 5 to 15 |
| fitted constants | none added; the splits use no fit; the off-solution fit has 8 real numbers per ω (named in 2) |

## Commands

```
python3 solver/newmath/center_shift.py plant --csv=solver/newmath/center_shift_plant.csv
python3 solver/newmath/center_shift.py table --csv=solver/newmath/center_shift_table.csv
python3 solver/newmath/center_shift.py split --csv=solver/newmath/center_shift_split.csv
python3 solver/newmath/center_shift.py chain --csv=solver/newmath/center_shift_chain.csv --phase_csv=solver/newmath/center_shift_chain_phase.csv
python3 solver/newmath/center_shift.py light
```
