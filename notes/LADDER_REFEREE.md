# Referee's report: from one reversal to the half periods (#1326)

Notation as in [CORE_FORMULAS.md](CORE_FORMULAS.md): n = D − 2, s = √(D − 1), h half a period, w = 2 arcoth s, S the
closed step of its formula 13, λ_j = (nh/2 + iπ(2j + 1))/w. Scripts of my own, sharing only the table of solved periods:
[referee_passage.py](../solver/newmath/referee_passage.py), [referee_ladder.py](../solver/newmath/referee_ladder.py),
with their CSV files. Sections 1 to 4 were committed before any review in the repository was opened (0d1152e0e).

![Left: the solved half periods lie 0.1 to 0.2 of a step below those of the condition and run parallel to them. Right: at D = 4 the wave of a center of constant rate cancels the tails at the first power and is 10⁴, 10⁸ and 10¹² times too large at the next](../solver/newmath/referee_ladder.svg)

**Verdict.** The reversal, the passage factor and the power λ are right. The closed step is real evidence for the
picture of linear waves in a rest. That smoothness on the light cone picks the lengths, and that a center of constant
rate then gives them, does not stand.

**The objection that hurts most.** What is imposed is not smoothness but its first Fourier coefficient. At the lengths
the condition "allows", the same constant-rate wave leaves at the next power λ₁ a part that is 2.65×10³ (D 3.5),
1.3×10⁴ (D 4) and 4.2×10⁵ (D 5) times the tails (`next`). λ₁ has the same real part as λ₀, so this part is not smooth at
the same order. Without any wave of the center the remainder would be 1. CORE_FORMULAS.md has this number, as a reason
why the center slows down. STORY.md calls these the lengths "that leave the field smooth".

## 1. Link by link

**1. Rest and reversal.** Kol's solution solves the field equations (10⁻⁴⁰), and the mechanism is sound. But:
- It is not about the critical solution, which has no rest: say "solutions 3 and up, D 3.2 to 6, on the light cone".
- The line of a reversal is spacelike (|d ln r| > √2 |dφ| along it). Nothing "moves inward" or is "triggered" along it.

**2. Passage.** Confirmed: the equation within 6×10⁻⁴⁰ at three n, T and 1/sin πκ within 2×10⁻¹¹ and 10⁻⁸ by integration
on both sides of the pole. The reading is off: χ is a time, and |T|² − |R|² = 1. So T is no transmission but the growth
of a wave while the background changes, a Bogoliubov coefficient. The second part is made by that change, not "thrown
back"; a wall would let tanh²(πW) through. **The data do not test T:** the step is free of it, and random constants in
place of both products do as well on h in 18 % of draws (section 2).

**3. The power and "nothing else selects".** λ follows in three lines: along the cone r^(n/2) δφ of a wave front is
constant, the distance v shrinks by e^(−κ) with κ = h − ∫g²dτ (Raychaudhuri), and the field changes sign. Right, known.
- **It is a restatement.** Analyticity at the cone is part of the definition, and that it leaves discrete periods is
  the standard statement (section 3, b). "Selects" adds an approximate evaluation.
- **The count is not met.** One complex condition is set against two unknowns, F and h. The problem has one condition
  for each j and a whole function F(τ). One equation α(F)h + β(F) = 2πij has one root for each j for almost any α and β.
  So "one root for each solution and none besides" tests nothing but that the turn grows with h.
- **"Nothing triggers the next reversal" contradicts** point 5 of the same story, "it lasts until a small part has
  grown large". Both hold: growth ends a rest, regularity fixes how small the part starts.

**4. The ladder.** My own closed condition gives +1.5 to +4.4 % for solutions 4 and up, D 3.4 to 5.5, as theirs.
- **The percent flatter.** The miss is taken to the nearest root, so it can never exceed half a step, 8 to 12 % of h. In
  steps it is +0.07 to +0.18, which a random offset matches in 27 % of draws (section 2); h = (k + ¼)S, with no
  condition, has the same rms. The other output, F, makes the field 12 to 14 % too small at D 4, as the notes say.
- **Chosen after a value was seen:** the product f (without it 7 to 8 % off), the curves of the sum (others give +0.4
  to +4.9 %), solution 4 as the first that counts. Not so the range D 3.4 to 5.5: it was forecast from three D and held.
- **The step's miss is a trend, not scatter.** It is negative in 18 of 18 steps below D 4.3 and positive in 35 of 35
  above 5.3 (rank correlation with D 0.94). "0.5 % from 4.3 to 5.3" is where it crosses zero. A limit of long rests
  should fit better with each solution. It does from D 5.6 to 7, and not from 3.45 to 4.
- **Half of the steps are outside the derivation.** 32 of 66 lie at D ≥ 98/17, where the product has no limit and the
  condition fails (D 6 and 7). There the formula is 4w/n, a relation known before (R260).

**5. The sum over rest and reversal.** This is Green's identity. For any linear wave that is smooth on the cone the sum
is 1 whatever the period, and their planted wave returns 1 within 10⁻⁵. Off the solutions it returns the misfit, by the
same identity. So it measures how linear the field is, and not what selects h. The bar of 0.05 was met by 19 and by 5 of
33 curves, the better of two forms was taken after both had been seen, and one of four fields missed its bar threefold.

## 2. The null test (`null`, `offsets`; classes, ranges and bars committed before the run, c543f7732)

Solutions 4 and up at ten D. One input is replaced by random numbers, the same draw at every D. True numbers: largest
miss 4.3 %, rms 0.126 of a step, spread about the mean 0.024. The column on the spread was added after the first run.

| replaced | draws | largest miss < 4.5 % | smaller rms than the true numbers | smaller spread | step kept within 4.3 % |
|---|---|---|---|---|---|
| offset of the turn | 400 | 30 % | **27 %** | 59 % | all, by construction |
| size (e^±1) and phase of the tail | 400 | 21 % | 18 % | 33 % | 81 % |
| products f/Θ, by one constant | 400 | 16 % | 18 % | 27 % | 94 % |
| power of the tail, both parts × 0.8 to 1.25 | 200 | 14 % | 13 % | 3 % | 17 % |
| mass m², 1 to 3 | 200 | 19 % | 9 % | 20 % | 26 % |
| all five | 200 | 6 % | 7 % | 1 % | 6 % |

- **Control:** with planted half periods, right within 0.3 %, at most 0.5 % of the draws do as well.
- **For the chain:** the step does depend on the physics, and the *change* of the offset with D follows the condition:
  correlation 0.995, spread 0.078 of a step before and 0.027 after. The theory is a constant 0.12 of a step off. And at
  28 fields the gain follows the measured value through the whole turn ([REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md)).

## 3. Who had it before (the full texts were opened and read at the places named)

| part | work | what it has | what is left here |
|---|---|---|---|
| a. one equation in radius and field | M. Navarro, gr-qc/9805070, arXiv only; from Eq. (6) to the end | Eqs. (12) to (26), one equation (25) for any V and Ω. He leaves open what part of spacetime the chart covers | the reduction to formula 1, its use, and the answer that a reversal is the edge of the chart |
| b. v^λ at the cone | Martín-García, Gundlach, PRD 68, 024011 (2003), Eqs. (35) to (43) | a part abs(y)^ε times *any* periodic function of τ + K ln abs(y). "A similar analysis" at the past cone, where it "vanishes identically (because we have imposed analyticity as a boundary condition)". Its Fourier series is the λ_j; the odd ones follow from φ → −φ | λ in n, h and w |
| b. discrete periods | the same, introduction; Ecker et al., arXiv:2602.10185, Sec. 2 and Eqs. (150) to (161) | "a nonlinear PDE boundary value-problem which admits at most discrete solutions"; "a discrete set of allowed echoing periods, in complete analogy with quantized eigenvalues in quantum mechanics"; (156) is Re λ. Reiterer, Trubowitz, CMP 368, 143 (2019), prove one solution analytic across the cone | **nothing of "smoothness selects the period"** |
| c, d. rests and reversals, long periods | Lechner, Thornburg, Husa, Aichelburg, PRD 65, 081501 (2002), pp. 2 to 4 | "φ ≈ +φ_CSS and φ ≈ −φ_CSS episodes always alternate"; Δ = 2T + T_turn, T = −(1/λ) ln A₀ + const: **link 1 and "until a small part has grown large"**, for a σ-model; the limit is a heteroclinic orbit | the massless scalar, every D, the turnover in closed form, a sequence at fixed theory |
| c. higher DSS solutions | review arXiv:2507.07636, Sec. IV A 5 | in 4 + 1 vacuum: "conjectured that there is in fact a countable family of DSS solutions with n unstable modes" | for the massless scalar none found; 2k − 1 not found |
| d. matched pieces | Price, Pullin, PRD 54, 3792 (1996), abstract | two regions of space, a "transition edge" | pieces in time |
| e. passage | Cooper, Khare, Sukhatme, hep-th/9405029, p. 120 and Eqs. (30), (153) | **the potential itself**, V₂ = (A − 1)² − A(A − 1) sech²x + 2 cosech²x at A = 3/2, after Casahorran and Nam (1991, unverified). **Formula 10 is 1/T of (153) at n = −1/2 times the factor of (30) at W = ±3/2.** They make the pole a wall. Abramo, Peter, arXiv:0705.2893, after Eq. (23): in a cosmological bounce z″/z is singular where the variable is "ill-defined" | that gravity leads to it, and the way round the pole |

## 4. Sentences

**I would accept.** (1) "Solutions 3 and up, D = 3.2 to 6, alternate on the past light cone between the static
scale-invariant solution and its time reverse, as in the σ-model of Lechner et al.; each turnover follows Kol's exact
solution." (2) "Linear waves in a rest give a closed formula for the step of the half period, which follows 34 computed
steps from D = 3.2 to 5.7 within 4 %; its miss runs steadily from −4 to +3 %." (3) "To first order a wave is changed by
a reversal as by the potential 2/sinh²χ − 3/(4cosh²χ), whose amplitudes are known in closed form."

**I would strike.** (1) "Nothing triggers the next reversal: only those lengths of a rest are allowed that leave the
field smooth." (2) "The dimension alone gives the half periods within 1.2 to 3.8 %", and "one root for each solution and
none besides" with it. (3) "Counted through rest and reversal the loop closes", as a cause of the period.

**What would change my mind:** λ₀ and λ₁ solved together for a center with two more free numbers, and h predicted at a D
without solved solutions, with the equal step as the rival.

## 5. After the reviews

Already there: the step as the fair unit, one fitted offset that does better, the large further modes, "a condition, not
a cause" ([STORY_REVIEW.md](STORY_REVIEW.md), claim 19). New here: these modes as an objection to the constant rate, the
null test, the trend of the step's miss, the 32 steps beyond the derivation, T as an amplitude in time, formula 10 in
print.

## 6. Proposed for LIT_REVIEW.md

1. **Correct** "Not found in these works: the odd multiples of π/W" (exponent at the light cone): they are the Fourier
   modes of the free periodic functions in Martín-García and Gundlach, Eq. (35), and Ecker et al., Eq. (161).
2. **Add** rows a and e, and E. A. Gonçalves, zenodo.org/records/25582424 (2026), abstract only: a computer-assisted
   proof of the critical solution at D = 5. Not opened: Casahorran and Nam, IJMPA 6, 2729 (1991).
3. **Cite** Lechner et al. (there as P14) in STORY.md and CORE_FORMULAS.md, which tell their mechanism without them.

**Repeat:** the commands named at the head of the two scripts exit 0, their `--mutate` exits 1 (`pot`, `mass`).
