# MODE_ZEROS: do zeros of the test field's modes explain the count 2k − 1? (#1330, #361 P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/inner_conv/mode_zeros.py`; tables `data/mode_zeros.csv`, `data/mode_zeros_ladder.csv`. Sections 3, 5 and 6 are
reviewed ([A_all_modes_shift_review2.md](../proof/A_all_modes_shift_review2.md)) and corrected by it.

## Verdict

- **The proposition of [A_all_modes_shift.md](../proof/A_all_modes_shift.md) holds.** The commutator identities and both
  linearized equations were redone by hand below; no step fails (*proved*; *checked symbolically*:
  `mode_shift_check.py`).
- **The count appears in the test field's spectrum** (*numerical evidence*, solutions 1 to 3). Growing spherical modes
  are the rates above 0 except the symmetries 0 and 1: the data file lists 2k + 1 rates right of −0.1, 2k − 1 growing.
  In the test field they are φ itself (rate 0) and k − 1 complex pairs.
- **Zero counts do not explain it.** Per echo, φ has 2 zeros, the constant 0, and a pair 2 + 2 Im λ/ω (measured 2.54,
  3.00, 2.50 against 2.565, 3.006, 2.507): the carrier's frequency, a function of Im λ, between 2 and 4 for every pair.
  "Fewer zeros than φ" selects the constant alone. Among the pairs more zeros go with a larger real part, which is
  Sturm's order, but the real modes have equal counts.
- **The Sturm argument gives no bound on the number of modes.** It limits the zeros on lines of fixed s. Section 5 lists
  which steps hold.
- **Forecast for solution 6** (section 6): top pair at Re 2.33, Im 5.42, where Im reaches ω = 5.372; 11 growing modes.
  Nothing here proves it.

## 1. The proposition, redone

Notation: ′ is D = (1/c)∂_t at fixed s; φ_s = φ″, c_s = σκ²c, κ = φ′, so [∂_s, D] = −σκ²D. For u_s = u″, f = u′:

    κ_s = κ″ − σκ³,    f_s = f″ − σκ²f,    (f′)_s = f‴ − 2σκκ′f − 2σκ²f′.

Take a_s = σ(κ²a + κf′ − fκ′), δφ = f′ + κa, g = a′ + σκf, δκ = (δφ)′ − gκ = f″ + κ′a − σκ²f. The linearized
equations are (δφ)_s = (δκ)′ − gκ′ and g_s = 2σκδκ.

- g_s = (a′)_s + σ(κf)_s = σ(2κκ′a + κf″ − fκ″) + σ(κ″f + κf″ − 2σκ³f) = 2σκ(κ′a + f″ − σκ²f) = 2σκδκ.
- (δφ)_s = f‴ − 3σκκ′f − σκ²f′ + κ″a, and (δκ)′ − gκ′ = f‴ + κ″a − 3σκκ′f − σκ²f′. They agree.

The scaling, the gauge and the way back from a mode to a test field are in the note, sections 1 and 2. Two remarks:

- The forward map u → δφ has a kernel: u = 1 gives δφ = 0, and the table holds the −1 and −2 at Im λ = ω ("copy"
  rows) whose images 1 + iω and iω are not in `data/modes_by_solution.csv`. "Every test mode gives a spherical mode"
  needs "nonzero image".
- The operator involves only c and cE, with even harmonics, so the even class is the odd class shifted by iω in λ.
  Odd-class eigenvalues are defined modulo 2iω, and the constant (λ = 0, even class) is λ = iω in the odd class.

## 2. The table (solutions 1 to 3, D = ∞)

Odd class of `mode_tensor.py`'s `Op(bg, 0, J, M, 'odd')`, eigenvalues with Re λ > −2.5 and 0 ≤ Im λ ≤ ω, kept only if
they move by less than 10⁻³ between (J, M), (J − 8, M) and (J, M − 4). Sizes (J, M): (46, 17), (46, 21), (60, 31).
The background's coefficients are taken at 1.0, 1.3 and 1.35 times ρ, which leaves the eigenvalues alone and cuts
float64's error. Zeros are of Re(e^{iθ}u) along τ per period 2π/ω, over 24 echoes; "change" is the largest move
between sizes; the spread over the phase θ of a pair's zero count is below 0.06.

| k | λ (test field) | role | spherical λ + 2 | zeros per echo | change |
|---|---|---|---|---|---|
| 1 | 0 | φ | 2 | 2 | 3×10⁻¹⁰ |
| 1 | −1 | t shift | 1 | 2 | 9×10⁻⁹ |
| 1 | −2 | | 0 | 2 | 2×10⁻⁸ |
| 1 | 0 + iω, −1 + iω, −2 + iω | constant, copies | none | 0 | 8×10⁻⁷ |
| 2 | 0.206976 ± 1.187382 i | pair | 2.206976 ± 1.187382 i | 2.54 | 3×10⁻⁵ |
| 2 | 0, −1 | φ, t shift | 2, 1 | 2, 2 | 4×10⁻⁴ |
| 2 | 0 + iω | constant | none | 0 | 0 |
| 3 | 0.757802 ± 2.280362 i | pair | 2.7578 ± 2.2804 i | 3.00 | 6×10⁻⁶ |
| 3 | 0.166970 ± 1.149547 i | pair | 2.1670 ± 1.1495 i | 2.50 | 2×10⁻⁴ |
| 3 | 0, 0 + iω | φ, constant | 2, none | 2, 0 | 6×10⁻⁴ |

- The pairs match the spherical rates of `data/modes_by_solution.csv` minus 2 to 3×10⁻⁹ (solution 2), 5×10⁻⁵ (3).
  The last digits of a rerun move with the BLAS thread count (up to 7×10⁻⁵ for the third's first pair).
- Zeros per echo are the same on rays at 0, 25, 50 and 75 % of the series' radius, for χ and for Q = Du. On lines of
  fixed s a pair gives 2 or 3 in one echo (always 3 for the pair at Im 2.28). No zero is lost outward.
- The rate −2 of solutions 2 and 3 and −1 of solution 3 move by more than 10⁻³ between sizes in float64: not listed.
- The center harmonic of every pair's eigenvector is μ = +1 with weight 0.98 to 0.99 (φ and the real modes split it
  between ±1, the constant sits at μ = −1): the field is close to one carrier e^{i(Im λ + ω)τ}.
- Growing modes: 1, 1 + 2, 1 + 4 = 2k − 1.

**Solution 3.** `conv.py zero third` does not reach it: it stops at the M = 3 zero (Δ = 1.45961) and its step to M = 7
lands on another solution (Δ = 2.15086). The state is the raw-data repository's `s3_Dinf_M21_J140.npz`, a series in
v = u/(u + a), converted by `mode_zeros.py convert` to 60 powers of u at ρ = 1/45 (|R| 8×10⁻⁶) and polished by
`conv.py go` to M = 21 and 31 (|R| 2×10⁻¹⁵, Δ = 1.38529864 against 1.38529861768). The background is built with direct
convolution (`DBg`): with the FFT of `Bg` the products carry errors of 3×10⁻⁶ in cE and the real modes are lost.

**Solutions 4 to 7** were tried and not resolved: from the converted states (residual 10⁻⁶ to 10⁻⁵, M 17 to 25) float64
spectra move by 10⁻² or more between sizes. Solution 5's top pair came out at 1.8215 + 4.3866 i against
1.8145 + 4.3907 i, unstable; solutions 6 and 7 gave only the constant. No row is kept.

## 3. Does the zero count order the modes?

(a) **No.** The real modes φ, −1 and −2 share 2 zeros per echo, so nothing separates them. Pairs run from 2.5 to 3.0
and rise with Re λ (0.167 → 2.50, 0.758 → 3.00). For a scalar heat operator with a periodic coefficient, more zeros
mean faster decay in the direction of the flow. Along a ray that direction is larger |t|, where (−t)^(−λ) decays faster
for a larger Re λ. So the pairs follow Sturm's order, and the real modes do not follow any.

(b) **φ has 2 zeros per echo** for solutions 1, 2 and 3, equal to the zeros of Re Y at the center (the check reads Y
without the operator). Fewer zeros than φ: the constant only. So "fewer zeros than φ" gives 1, not 2k − 1. "No more
zeros than φ" gives the real modes and the constant and none of the pairs.

(c) See section 5.

Why: u at the center is close to e^{λτ} times one harmonic μ = 1, so Re u ≈ |A| e^{Re λ τ} cos((Im λ + ω)τ + θ), with
2(Im λ + ω)/ω zeros per echo. `mode_zeros.py ladder` checks this against the table. The count carries nothing
beyond Im λ.

## 4. The ladder (numerical evidence)

`data/mode_zeros_ladder.csv` lists the pairs of solutions 2 to 5 (the spherical rates of the data file minus 2).
Re λ of the top pair rises 0.207, 0.758, 1.290, 1.815. Im λ of pair j is near 1.1 j for all k. The gap ω − Im of
the top pair is 3.013, 2.255, 1.493, 0.725 (differences −0.757, −0.762, −0.768).
Solution k has pairs j = 1 to k − 1, φ is j = 0. No reason is known for the last rung: a rung j = 2 (Re 0.7, Im 2.3)
lies well inside 0 < Im < ω = 4.2 for solution 2 and is absent.

## 5. Which steps of the Sturm argument hold

The usual argument has three steps.

1. **Zero number does not rise** (Sturm, Matano, Angenent) for u_s = a u_tt + b u_t on a t-interval with u ≠ 0 at the
   ends. *Holds here.* a = c⁻² > 0, b = −c⁻³c_t, no zeroth-order term. The modes live in s < R t²/2 (R the
   series' radius), an interval in t shrinking as s grows, so zeros can only leave. The infinite interval with
   infinitely many zeros is not handled: the scaling symmetry maps a line of fixed s to another one, so it does not turn
   a count per echo on a ray into a count on such a line. That the count per echo is the same on every ray tested is
   data. Not shown either: that no zero enters at the moving end, and that the coefficients stay bounded up to the
   radius.
2. **Leading mode dominates at late time.** *Fails as stated.* The growth e^{λτ} is along a ray, toward the apex
   s = t = 0, where s falls. The zero number falls with s rising, along lines of fixed s. The two directions are
   opposite, so step 1 gives no bound on the number of growing modes.
3. **Self-adjoint, real, discrete, complete.** *Fails.* The operator is not normal (condition numbers 10⁷ and above
   in the spherical blocks), the spectrum holds complex pairs, and the eigenvalue condition is the convergence of
   the u-series at the center, not a boundary condition of an ODE. The count of Re u depends on a phase for a pair
   (2.5 to 2.6, the spread in the table).

Result: the argument gives neither an upper nor a lower bound on the number of modes. Citations: Angenent, J. reine
angew. Math. 390 (1988) 79–96 (title, volume and pages checked on EuDML and De Gruyter; contents not read). Matano,
J. Fac. Sci. Univ. Tokyo Sect. IA 29 (1982) 401–441 *(unverified)*: only seen in other papers' reference lists. Sturm,
J. Math. Pures Appl. 1 (1836) 106–186 *(unverified)*.

## 6. A forecast that can fail

Written at 10:10 UTC on 2026-12-26, before any run of `mode_zeros.py` on solutions 4 to 7. Another session had solution
6's rates from `mode_field.py` at 09:42, on another machine, and they were not used here. Its own forecast of 09:36,
before that run, also has 4.33 (raw folder `I1330-mm5`, `forecast.md`). Inputs: the ladder of section 4 and ω of
solutions 6 and 7 from `conv_walk_sol6_M17_J130.csv`, `conv_walk_sol7_M17_J130.csv` (5.3724, 5.6132). The differences of
the top pair's real part and of the gap are continued with their last second difference. *Conjecture*:

| k | top pair, test field | spherical | Im/ω | zeros per echo |
|---|---|---|---|---|
| 6 | 2.330 + 5.422 i | 4.33 | 1.009 | 4.02 |
| 7 | 2.837 + 6.444 i | 4.84 | 1.148 | 4.30 |

The gap reaches 0 between solutions 5 and 6: there the top pair passes Im λ = ω, where it meets its conjugate (mod 2iω).
It then persists as a pair or becomes two real-class eigenvalues at Im = ω; both give 11 growing modes if their real
parts stay above −2. The forecast fails if the top spherical rate of solution 6 is below 4.2 or above 4.45, or if the
count at k = 6 is not 11.

**Score: it held** ([MODES_6_7.md](MODES_6_7.md)). Rates are the same mod 2iω, so Im 5.422 and 6.444 stand for 5.323 and
4.782.

| k | top spherical rate, forecast | found | growing modes |
|---|---|---|---|
| 6 | 4.33 ± 5.323 i | 4.3319 ± 5.3225 i | 11, as forecast |
| 7 | 4.84 ± 4.782 i | 4.8439 ± 4.7806 i | 13 |

Read with the Im that continues the ladder, 5.4234 and 6.4468, the gap is −0.050 and −0.833. Its steps from solution 2
to 7 are −0.757, −0.762, −0.768, −0.776 and −0.783.

## 7. Checks (from `solver/inner_conv`; commands and states in the program's docstring)

    mode_zeros.py control | table | ladder | convert           exit 0
    --mutate=period (control, table) | shift | drop | size | y3 (table) | formula (ladder) | scale (convert)   exit 1
    mode_shift_check.py                                        exit 0;  --mutate=sign | gauge | coef exit 1
