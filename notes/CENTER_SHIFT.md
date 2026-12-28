# Is a miss a phase that one region adds? The period law and the growing-rate chain (#1326)

Status words as in [AGENTS.md](../AGENTS.md). D = ∞ throughout. Code `solver/newmath/center_shift.py`, tables
`solver/newmath/center_shift_*.csv`, graph `solver/newmath/center_shift.svg`. `center_shift.py check RAW` runs every
command plain (exit 0) and with each `--mutate=` (exit 1); RAW is the folder `I1326-centershift-sprite/` of the
raw-data repository.

**Verdict.** XXX

![The misses, solved and between the solutions, and the bend of the chain](../solver/newmath/center_shift.svg)

| item | result | status |
|---|---|---|
| 1 planted atom | the defect from the core alone, at any energy, equals the levels' defects to 2×10⁻⁷ and lies on the Ritz curve between them | *checked numerically*; the Gamma identity behind it *proved* (DLMF 13.14.33) |
| 2 period law, on the solutions | both remainders are smooth in ω: cubic through the four nearest solutions misses by 1×10⁻⁷ turn and 3×10⁻⁶ in size (median) | *numerical evidence*; no test of a phase, see below |
| 2 off the solutions | XXX | *numerical evidence* |
| 3 where | the timing miss varies with the tail's factor, the size miss with the center's source | *numerical evidence*, from stored readings |
| 4 chain | the limit row's bend is the mirror image of the measured one, size right to 1 to 6%, sign wrong | *numerical evidence*; not derived |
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

XXX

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
T does not mirror (−0.0079 stored, −0.0597 limit at solution 8). Where this mirror comes from is not known; no
derivation is claimed. The limit's own step is off by 20 to 26% (per-dot phase 0.74 to 0.81 of the wanted 1,
`center_shift_chain.csv`), so even the mean delay is not calculated from the center and the pure-power tail. The row's
phase Φ = ln ρ exists for every L (`center_shift_chain_phase.csv`, solution 11, from 0.6 steps before the first dot to
1.6 after the last) and runs through the dots at 0.80 − 0.10i per dot, not 1. Beyond the last dot the cut sets T, so the
end of the chain is not read. Solution 15's seventh pair is two rates on the mirror line; the first is used.

## 5. Light (item 5)

`center_shift.py light` (sympy). With ∂_τ standing for λ + iμω, the test field's equations in `mode_field.py` are D₁χ =
cQ and (D₁ + 1)Q = 2cχ_u, D₁ = ∂_τ + 2u∂_u. Eliminating Q gives D₁D₁χ + (1 − uY²/2)D₁χ = 2c²χ_u, with c_u/c = Y²/4. The
second-order part is (∂_τ + 2u∂_u)², a perfect square: discriminant 0, one repeated characteristic direction, the curves
s = u e^(−2τ) = const. In (τ, s) it is ∂_τ²X + … = 2c²e^(−2τ)∂_sX: second derivative along the solution's time, first
derivative in the other variable, so of heat type, as the coordinator read it. At finite n the wave equation of ds² =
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
| the limit row's bend mirrors the stored one | *numerical evidence*, solutions 5 to 15 |
| why the mirror | not derived |
| fitted constants | none added; the splits use no fit; the off-solution fit has 8 real numbers per ω (named in 2) |

## Commands

```
python3 solver/newmath/center_shift.py plant --csv=solver/newmath/center_shift_plant.csv
python3 solver/newmath/center_shift.py table --csv=solver/newmath/center_shift_table.csv
python3 solver/newmath/center_shift.py split --csv=solver/newmath/center_shift_split.csv
python3 solver/newmath/center_shift.py chain --csv=solver/newmath/center_shift_chain.csv --phase_csv=solver/newmath/center_shift_chain_phase.csv
python3 solver/newmath/center_shift.py light
```
