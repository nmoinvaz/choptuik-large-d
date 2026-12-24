# HARMONY: what neighbouring fields and this project can do for each other (2026-11-07)

Six agents each compared the project with one field where a self-similar parameter is selected, as Δ is
([DINF_ANALYTIC.md](DINF_ANALYTIC.md) §5a). Each read its field's papers in both directions and ran small pilots. The
scripts are in `solver/harmony/<field>/`, and their outputs in the raw-data repository's `harmony-mac/<field>/`. Every
value below is numerical evidence: two precisions or settings agree, with the stated controls. None is an enclosure. No
one outside the project was contacted.

**In short.** No field gives a closed form for Δ∞, and the reasons are now explicit (items 2 and 3 below). Two ideas
are worth testing here. The first is a candidate second selected solution near ω/ω∞ ≈ 1.10. The second is existence
tests for the M = 5 certificate that need no derivative bounds. Going the other way, our tools gave constants that the
other fields know to 4–7 digits, to 25–55 digits, in minutes of CPU each.

## What they give us

| # | from | what | status |
|---|---|---|---|
| 1 | embedded solitons (van den Berg–King 2010; Baldomá–Guardia–Pelinovsky 2025) | zeros of S₁ arise where the two ends of its Borel arc interfere, as paired Stokes lines do; this predicts the spacing of zeros, not A₀ | a second zero of the Borel–Padé sums at A² ≈ 12.755 + 1.118i (ω∞), extrapolated real near ω/ω∞ ≈ 1.10 (A ≈ 3.68, Δ ≈ 1.49): a second selected solution, its crossing confirmed at ω/ω∞ ≈ 1.0989 by the K 45 test with both controls passing (#82, below) |
| 2 | self-gravitating Brownian particles (Sire–Chavanis 2002) | why their 1/D expansion selects an exponent and ours (Proposition 1) does not | both meet a Weber (Hermite) layer at x ~ √D. Theirs has a real index, and 1/Γ(−ν) vanishes at ν = 1 (α = 2). Ours has a complex index, and 1/Γ(1 + iμω) never vanishes. Proposed text below |
| 3 | implosion (Buckmaster–Cao-Labora–Gómez-Serrano) | their explicit resonance brackets | do not transfer: our characteristic exponents are complex, with min over j of \|Λ(ω∞) − j\| = 3.82 (μ = 1); DINF_ANALYTIC §5a corrected |
| 4 | implosion; Larson–Penston (Guo–Hadžić–Jang–Schrecker) | existence of the M = 5 zero by a sign or degree argument (Poincaré–Miranda on the box faces, or a winding number of S₁ over (A, ω)), with C⁰ enclosures only; or large validated Taylor discs in place of about 2000 Lohner steps | passed to the M = 5 builder (wip/m5-second-order), with a test that separates wrapping from curvature in T33's logs |
| 5 | Yang–Mills in odd d ≥ 11 (Bizoń–Glogić–Wasserman 2026) | self-similar profiles are roots of explicit polynomials in every odd d: an exact testbed for large-D selection and for a selected parameter's analyticity in 1/D | the transcription checked by shooting; the exact 1/d series of d(1 − z±), limits 12 ∓ 4√3, radius 1/4; our fits recover the limit and c₁ to c₃ blind (section "Yang–Mills in odd d") |
| 6 | DSS in explosions; Hirschmann–Eardley κ-model | a Hopf bifurcation in log-time from a continuously self-similar parent | at the κ-model's Hopf point the new cycle's period is 0.7–1.3% below Choptuik's Δ/2 from D = 4 to ∞ (table below), and the ratio does not tend to 1. It is not Choptuik's cycle, which exists at every κ. The real scalar has no such parent (flat space has only real modes, Proposition 2) |

The Hopf points of the κ-model (`solver/harmony/dss_explosions/`; the D = 4, κ = 0 mode reproduced to 1e-11, and the
gauge mode to 3e-12):

| D | κ_c | Im λ | 2π/Im λ | Δ/2 (Choptuik) | ratio |
|---|---|---|---|---|---|
| 4 | 0.075733 | 3.6888136 | 1.703308 | 1.722726 | 0.98873 |
| 5 | 0.084306 | 3.9299236 | 1.598806 | 1.610851 | 0.99252 |
| 6 | 0.089507 | 4.2052783 | 1.494119 | 1.504742 | 0.99294 |
| 8 | 0.095692 | 4.6699547 | 1.345449 | 1.355895 | 0.99230 |
| 10 | 0.099308 | 5.0272090 | 1.249836 | 1.260539 | 0.99151 |
| 12 | 0.101707 | 5.3081727 | 1.183681 | 1.194594 | 0.99086 |
| 15 | 0.104115 | 5.6328819 | 1.115448 | 1.126549 | 0.99015 |
| 20 | 0.106552 | 6.0137108 | 1.044810 | 1.056040 | 0.98937 |
| 30 | 0.109042 | 6.4693782 | 0.971219 | 0.982479 | 0.98854 |
| 40 | 0.110318 | 6.7339595 | 0.933060 | 0.944284 | 0.98811 |
| ∞ | 0.114341 | 7.7465455 | 0.811095 | 0.821947 | 0.98680 |

The ratio peaks at D = 6 and falls steadily to 0.98680 at D = ∞ (#1275): the two periods are close at every D, and not
equal in any limit. D 10 and ∞ are #377's points (raw `I377-mac`), D 8–40 the rest of #1275's (raw `I1275-mac`); D 20
and 40 were solved by both and agree in κ_c to 1e-11 and 1e-9. `hopf_vs_delta.py` builds the table from the raw folders
and `plot_hopf_vs_delta.py` draws it:

![The kappa-model Hopf period against Delta/2](../solver/harmony/dss_explosions/data/hopf_vs_delta.svg)

Also checked and of no use here: entropies and breather theorems of Ricci–harmonic flow (they do not apply on a
noncompact line, and cannot select ω); Sornette's log-periodic estimators (built for short noisy records).

**Proposed text for Proposition 1's discussion** (from item 2): "Large D selects an exponent order by order only when
the outer problem has a singular point at fixed x with an O(1) exponent, as in the Smoluchowski–Poisson case [SC02].
Here that exponent is O(n)."

**The second-zero test (2026-11-07).** T155 (win2) and T153 (macm3) computed σ₀…σ₁₆ at ω/ω∞ = 1.06, 1.08, 1.09, 1.10,
1.11, 1.12 and 1.14. `solver/harmony/stokes/second_zero_nodes.py RAW` tracks the zero x₁ of every Borel–Padé sum
[m/(16 − m)], m = 5…9, across the nodes (raw `harmony-mac/stokes/second_zero_nodes.log`, a711a2d). On the data Im x₁
changes sign in every sum, at ω/ω∞ = 1.0962–1.1001 (x₁ ≈ 13.4, A ≈ 3.66), so the criterion set in comms holds. Its two
controls, set at the same time, fail. With x₁ planted to cross at 1.095, the sums place the crossing at 1.0962, 1.1013
and, in [5/11], 1.0698, against a tolerance of 0.005. With the crossing planted at 1.15, [5/11] reports a false one at
1.1248, while the other sums correctly report none. So at 17 coefficients the method resolves a crossing to about
±0.006 at best, and [5/11] is unreliable. The candidate second selected solution near ω/ω∞ ≈ 1.10 (Δ ≈ 1.50) stays a
candidate. More coefficients at the bracketing nodes would settle it.

**The test at K 45 (#82, 2026-11-08).** win2 computed σ₀…σ₂₂ (K 45, J 1500, 1280 bits) at ω/ω∞ = 1.09, 1.10 and 1.11
(raw `I82-win2/`, fc926b6). `second_zero_nodes.py RAW --k45` tracks x₁ in the sums [m/(22 − m)], m = 8…14. Both
controls, set before the runs, now pass. The crossing planted at 1.095 is found at 1.0950 in every ring-free sum, and
the one planted at 1.15 shows no sign change in 1.09–1.11. On the data, all seven sums are ring-free and Im x₁ changes
sign in each, at ω/ω∞ = 1.0988–1.0989. Im x₁ is +0.105, −0.013 and −0.131 at the three nodes, linear to the printed
digits, so the interpolation between nodes does not limit the crossing; x₁ ≈ 13.465 − 0.013i at 1.10 (A ≈ 3.67). So S₁
has a second zero near ω/ω∞ = 1.0989, x₁ ≈ 13.46, and the D = ∞ inner problem a second selected solution there, with Δ =
Δ∞/1.0989 ≈ 1.496. This is numerical evidence from the Borel–Padé sums of the amplitude expansion, conditional on the
selection rule (Conjecture 1); the solution's stability is not known. The σ of the 1.10 node agree with macm3's K 33 J
1000 run at the same node to 20 digits through σ₅ and to 1.2×10⁻¹⁵ at σ₁₆ (#82). A discrepancy, now explained: #202
found the 1.10 node's distance from K 33 above both neighbours' at n = 6, 7, 15 and 16 (by up to 2.8×, at most 1.2×10⁻¹⁵
relative). It is the J 1000 truncation of the comparison files, not the K 45 node (#256; raw `I256-win2/`, b99c5e6).
Going from K 33 to K 39 changes σ₁…σ₁₅ by exactly 0 at all three nodes (σ_n needs the orders up to 2n + 1 only). At n =
16, |σ(J 1000) − σ(J 1500)| is 3.5×10⁻¹⁶, 1.2×10⁻¹⁵ and 4.4×10⁻¹⁶ at 1.09, 1.10 and 1.11, while #213's J 1250 on the new
firmware agrees with #82's J 1500 to 9.4×10⁻¹⁷, 4.9×10⁻¹⁷ and 5.2×10⁻¹⁷. #228's rerun of the 1.10 node on the new
firmware reproduces #82's log line by line through order 35. The worker count and the summation order move σ₁₆ of K 33
by at most 1.4×10⁻¹⁸ and leave σ₀–σ₁₅ unchanged (#229, #236, #247).

**An independent check (#203).** A second agent, given only the σ data, summed S₁ by a different route: the Laplace
transform F(t) = Σ n! σ_n tⁿ continued by quadratic Hermite–Padé approximants, then S₁ = Σ c̃_n xⁿ/n! to n = 220
(`solver/independent_second_zero/`). It finds the crossing at ω/ω∞ = 1.09884 (spread over approximant choices
1.09873–1.09894) and x₁ = 13.46562 − 0.01372i at 1.10, and its planted controls pass on ten seeds. The two methods share
only the σ coefficients and the pipeline that made them. The crossing needs σ_n to about 10⁻¹⁰ relative: 10⁻⁶ noise
moves it to 1.1008.

**The last coefficients against J (#213).** win2 recomputed the three nodes at J 1250 (K 45, 1280 bits; raw
`I213-win2/`, 6f7d14c). Over n = 18–22, max |σ_n(J 1250) − σ_n(J 1500)|/|σ_n| is 4.1×10⁻¹⁴ at ω/ω∞ = 1.09, 4.4×10⁻¹⁵ at
1.10 and 1.7×10⁻¹⁴ at 1.11, against the 10⁻¹⁰ the crossing needs. So the J truncation is not what limits the crossing.

**Controls on a family that is not Kummer (#214).** The planted controls of #203 used a Kummer family. #214 repeated
them on a Laplace integral over a curved arc with a non-Beta density, fitted to the three nodes' σ₁…σ₂₂ to 9×10⁻⁵ in log
(Kummer: 9×10⁻³), and planted by a shift in ω (`solver/independent_second_zero/arc_family.py`). Both controls pass on
ten seeds at 10⁻¹² noise (the crossing planted at 1.095 is found to 1.0×10⁻⁵, the one at 1.15 gives no sign change), and
both mutations fire. The spread rule fixed before the runs is not met: the real data's spread over approximants is up to
4.2 times the planted family's in Im x₁, outside the allowed 1/3–3. So the planted accuracy is not an error bar for the
crossing, whose uncertainty stays #203's spread over approximants, 1.09873–1.09894. The planted family reaches the real
data's spread only with about 3×10⁻¹² relative noise, while added noise of 10⁻¹² widens the real data's own spread about
sevenfold, so the real σ do not carry random error at that level. #213's J differences, about 10⁻¹⁴, are far below
3×10⁻¹², so the excess spread comes from the data's structure, not from J truncation errors in the σ (#233).

**Richer planted families (#434).** #434 planted four richer families (`solver/independent_second_zero/rich_family.py`):
an arc density of degree 3, a cubic arc, two arcs, and a cubic arc with a density of degree 3, each fitted jointly to
the three nodes. The two-arc family fits σ₁…σ₂₂ to 1.6×10⁻⁷ in log and, like the data, admits all 70 approximants
without noise. Its approximants still spread 34–117 times less than the data's without noise, and 8–12 times less at
10⁻¹⁴ noise, where up to 28 of the 70 are lost at a node. No family met the rule fixed before the runs (a spread within
1/3–3 of the data's, with at least 66 admitted), so the crossing's uncertainty stays #203's spread over approximants.
Moving the two-arc family's σ toward the data's (`blend.py`) shows that the data's spread comes from the last 1.6×10⁻⁷
of its coefficients, about 10⁷ times their estimated error, so it is structure or a smooth error in the data, not
random noise at the data's level (raw `I434-mac/`).

**In the truncated inner problem (#1272).** The M-harmonic selection problem (`solver/inner_stokes/`) has a zero near
this one, found by winding counts, not walks.
- **M = 3.** An argument-principle count over A 3.45–3.90 × ω/ω∞ 1.04–1.20 finds one zero, and a full `hier.py` solve
  places it at (A, ω/ω∞) = (3.770595, 1.128593). Moving the matching radius ξ₁ from 0.2 to 0.15 moves it by 10⁻⁶. The
  same session's control gives the known zero at (2.726476, 1.015603).
- **M = 5.** Full solves from the M = 3 zero do not converge: hier's level 1 stops early, or rejects every trial.
  Instead, r₁ is mapped on grids of fixed-(A, ω) `hier_nb.py` solves at ξ₁ 0.15, and its phase is wound per cell and
  around each box.
  - An 11×11 grid over A 3.635–3.685 × ω/ω∞ 1.090–1.115 has box winding +1. Exactly one cell winds, A 3.660–3.665 ×
    ω/ω∞ 1.1025–1.1050, and the zero of r₁'s bilinear interpolant there is (3.6617, 1.1029).
  - The same method on the known zero passes. A 7×7 grid winds once, in the cell holding the stored zero, and its
    bilinear zero is 1.5×10⁻⁴ from it; a sub-box without the zero counts 0.
  - In multiprecision (`solver/proof/m7_zero_mp.py`, radius 0.12) Newton converges to (3.6619102406, 1.1029741827),
    inside that cell and 2.2×10⁻⁴ from its bilinear zero, and the zero's check passes at radii 0.2 and 0.3 (F737).
- **M = 7.** In double precision at ξ₁ 0.15 the solves stop at the floor (|r₇| 9×10³, |r₅| 9×10⁸, |r₃| 6×10¹³). In
  multiprecision, Newton from the M = 5 zero stalls: at the tuned points the Jacobian's condition number is 10¹⁶ to
  3×10²¹. A winding count of the tuned r₁ (`solver/proof/m7_wind.py`, radius 0.12, raw `I1272-mm5-wind/`) finds the
  zero instead.
  - A 5×5 grid over A 3.6555–3.6755 × ω/ω∞ 1.0945–1.1045 has box winding +1. Exactly one cell winds, A 3.6655–3.6705 ×
    ω/ω∞ 1.0970–1.0995, and its bilinear zero is (3.6686, 1.0977).
  - The known zero's 4×4 control grid winds once, its bilinear zero 0.01 cells from the stored M = 7 zero, and a box
    without the zero counts 0. Re-solves at 320 bits from another start agree to at most 2.6×10⁻¹⁴ of r₁'s change
    across a cell, and twice the integration steps leave r₁ unchanged in 25 digits at the two points tried.
  - From that bilinear zero, multiprecision Newton at radii 0.10 and 0.09 converges to (3.6685430927, 1.0977175184), the
    same at both radii to 10⁻¹³. At radius 0.12 it stalls (raw `I1326-sprite-m7/`, #1326).
- **Toward S₁'s zero.** At S₁'s zero (#203's nodes interpolated to ω/ω∞ = 1.09884) A = 3.66854, range 3.66834–3.66873;
  the A ≈ 3.67 above is at 1.10. The offset from it falls from (+0.102, +0.030) at M = 3 to (−0.0066, +0.0041) at M = 5
  and (+0.00001, −0.0011) at M = 7. The ten full solves at D 240 to 1291 give (3.66851, 1.09884) at D = ∞
  ([SECOND_SOLUTION.md](SECOND_SOLUTION.md)). The known zero moved by (−0.008, −0.016) from M = 3 to 5 and by (+0.0007,
  +0.0008) from M = 5 to 7. The harmonics decay like the amplitude series': |F₅/F₃| = 0.081, and |F₇/F₅| = 0.081 at the
  M = 5 zero.
- **By #1027's rule the zero converges.** It is found at M = 3, 5 and 7, |F₇/F₅| is below 0.2, and its M 5 → 7 shift
  (0.0085) is smaller than its M 3 → 5 shift (0.112). Numerical evidence. It is a candidate second selected solution at
  D = ∞, an excited echoing solution. Full solves seeded from it find that solution at D 240 to 1291
  ([SECOND_SOLUTION.md](SECOND_SOLUTION.md)).
- **Limits.**
  - The M = 5 double-precision solves stop at |r₃| 10⁻⁴–10⁻², far above #1021's bar of 10⁻⁶.
  - r₁ differs by up to 30% next to the zero between two continuation paths, so the zero is placed to one grid cell. The
    box count does not depend on that: the boundary's phase steps are at most 22°.
  - At ξ₁ 0.2 and 0.13 the second zero's M = 5 solves fail (|r₃| 230 and 14), and at 0.13 the known zero's grid fails
    its control (spurious cell windings). So the zero's place has not been tested against the radius.
  - At M = 7, |r₁| near the second zero is 100 to 150 times smaller than near the known zero on cells of the same size,
    and the grid places the zero to one cell (0.005 × 0.0025); Newton at the two smaller radii places it.

![The second zero at M = 3, 5, 7 and 9 against S1's](../solver/inner_stokes/data/second_zero_by_M.svg)

**The low-frequency zero x2 at seven harmonics (#1326).** x2 does not converge by #1027's rule (numerical evidence).
It has a zero at M = 7, but |F₇/F₅| there is 0.53, where the rule needs it below 0.3.

| M | A | ω/ω∞ | \|F₃/F₁\| | \|F₅/F₃\| | \|F₇/F₅\| | shift from M − 2 |
|---|---|---|---|---|---|---|
| 3 | 3.526473 | 0.211498 | 0.277 | | | |
| 5 | 3.447306 | 0.230840 | 0.295 | 0.436 | | 0.0815 |
| 7 | 3.496848 | 0.198700 | 0.316 | 0.482 | 0.529 | 0.0591 |

- The rule asks for a zero at M = 7, |F₇/F₅| below 0.3 and an M 5 → 7 shift smaller than the M 3 → 5 shift. Only the
  ratio fails, and |F₅/F₃| was already 0.436 at M = 5. #1027's own text asks for 0.2 at most and fails at 0.3; x2 fails
  both. The table is `solver/inner_stokes/data/x2_zero_by_M.csv` (`x2_zero_by_M.py`), the runs raw `I1326-macm3/`.
- The M = 7 zero comes from Newton in multiprecision (`solver/proof/m7_zero_mp.py`). At radius 0.12 the last step is
  10⁻¹⁰. At radius 0.10 the zero is within 2×10⁻⁹ of it in (A, ω/ω∞).
- A 3×2 grid of tuned points (`solver/proof/m7_wind.py`, radius 0.12) over A 3.472–3.504 × ω/ω∞ 0.195–0.207 has one
  winding cell, A 3.488–3.504, holding the Newton zero. It winds −1, the other cell counts 0, and the bilinear zero of
  r₁ is (3.4962, 0.1984).
- The count alone is weak: its largest phase step is 159.9°, just under the 160° bar. It also needs `--max_move=0.01`,
  since the tuned harmonics move up to 0.004 from their predicted start (default bar 10⁻⁴). One quadratic fits the
  harmonics of seven tuned points to 8×10⁻⁵.
- With harmonics 3, 5 and 7 tuned at the M = 5 zero, |F₇/F₅| is already 0.49. The tune starts from F₇ = F₅²/F₃; started
  from F₇ = 0 it diverges, with steps of about 1 in harmonics 5 and 7 after five evaluations.
- Checks. `m7_zero_mp.py --M=5` confirms the M = 5 zero (full step 4×10⁻¹⁵). At 320 bits and local tolerance 10⁻³⁶,
  r₁ at the M = 5 zero is unchanged in 25 digits, and at one grid corner it moves by 2×10⁻⁵ of itself. At the four
  corners of the known zero's winding cell the tune gives #1272's stored r₁ to 2×10⁻¹³ or better, and the cell winds +1.
- Limits. The grid covers 0.032 × 0.012, not a disc as wide as the M 3 → 5 shift, so another M = 7 zero nearby is not
  excluded. The harmonics are still large at M = 7, so the truncation is not controlled there. M = 9 was not tried. The
  failed rule does not show that no D = ∞ solution lies near x2.

**A third zero? (#1326).** Yes, and a fourth, as numerical evidence: Z1 and Z2 both pass #1027's rule. Their M = 7
zeros are (A, ω/ω∞) = (4.359122, 1.185592) and (4.935217, 1.266926), with |F₇/F₅| = 0.096 and 0.106, and each shifts
about eight times less from M 5 → 7 than from M 3 → 5. There Δ* = 2π/ω* = 1.3866 and 1.2975 (1.3750 and 1.2831 at
M = 5).
- **The rule (#1027).** A truncated problem can have zeros that its next harmonics do not confirm (the two low-ω M = 5
  zeros of #1026 had |F₇/F₅| 0.63–0.68 and no M = 7 zero). A zero counts when |F₅/F₃| and |F₇/F₅| are under about
  0.2–0.3 and its shift shrinks from M 3 → 5 to M 5 → 7.
- **Where S₁'s next zeros were expected.** The two-endpoint law (STOKES_LINES.md) gives zeros x = A² spaced by about 5.4
  in Re x (x₀ 7.394, x₁ 12.755 + 1.116i at ω∞), and Im x_j falls with ω at 7.7 (x₀) to 11 (x₁) per unit, so x₂ ≈ 18 and
  x₃ ≈ 23 would turn real near ω/ω∞ 1.12–1.3. The Borel–Padé sums disagree beyond |x| ≈ 16, so this was a forecast.
  Z1 has x = 19.0 and Z2 x = 24.4.

| | Z1 | Z2 |
|---|---|---|
| M = 3 (A, ω/ω∞) | 4.324200, 1.126256 | 5.003616, 1.403651 |
| M = 5 | 4.361740, 1.195529 | 4.944905, 1.281204 |
| M = 7 | 4.359122, 1.185592 | 4.935217, 1.266926 |
| \|F₅/F₃\|, \|F₇/F₅\| | 0.097, 0.096 | 0.106, 0.106 |
| shift M 3 → 5, M 5 → 7 | 0.079, 0.010 | 0.136, 0.017 |

- **Method.** `solver/inner_stokes/third_zero.py` wraps `m7_wind.py`: r₁ of a solve at fixed (A, ω/ω∞) whose inner
  harmonics are tuned, ξ₁ 0.12. `locate` is Newton on r₁, then Broyden. At M = 3 it runs at 128 bits, Taylor order 20
  and local tolerance 1e-22, where r₁ equals the 256-bit order-30 value to 7 digits in a quarter of the time.
- **Known good points.** `locate` at M = 5, started from the known second zero's M = 3 place (3.770595, 1.128593) with
  M = 3's Jacobian, ends within 6×10⁻¹¹ of its stored M = 5 zero (3.661910241, 1.102974183).
- **Z1 at M = 7** (256 bits, order 30). `locate` at ξ₁ 0.12 and 0.10 ends on full Newton steps (`m7_zero_mp.py`) of
  2×10⁻¹³ and 1.4×10⁻¹⁰. With the step added, the two radii agree to 5×10⁻¹⁹.
- **Z2 at M = 7.** `locate` stalled or diverged here, so a tune alternated with one full step instead. At ξ₁ 0.10 the
  second tuned point has a full step of 3×10⁻¹¹. At the same (A, ω) and ξ₁ 0.12 the step is again 3×10⁻¹¹ and lands
  4×10⁻²¹ away: a second evaluation of that point, not a second search. `third_zero.py verdict` applies the rule to
  both zeros and writes `data/third_zero_zeros.csv`.
- **A false pass to avoid.** `m7_zero_mp.py`'s full step is falsely small where the inner harmonics are not tuned: at
  M = 7, points 10⁻⁴ from the zero gave steps of 10⁻¹⁰. Its step is read only at a tuned point, and `verdict` exits 4 on
  a record whose inner Newton step is above 10⁻²⁰.
- **The count at M = 3** over A 3.9–5.5 × ω/ω∞ 0.95–1.5: 1135 points, all with a value. A cell is CLEAR (winding 0,
  largest boundary phase step ≤ 60°), ZERO (winding ≠ 0, steps < 170°), REFINE (split in four) or INCOMPLETE (a corner
  missing, or its harmonics moved over 10⁻³). Of the area 0.88, CLEAR is 98.83%, ZERO 1.14% (2 cells, around Z1 and Z2)
  and REFINE 0.04% (4 cells at the depth limit, A 4.9875–5.0125 × ω/ω∞ 1.3875–1.40625, beside Z2). The cells are
  `data/third_zero_cells.csv` and the points `data/third_zero_points.csv`.
- **Checks.** A planted zero is counted in its cell, and leaving it out of the check fails the run; dropping every third
  point gives INCOMPLETE cells; an unreadable record gets no value. `third_zero_checks.sh` runs them and their
  mutations.

**The third zero of S₁ against the solves (#1326).** S₁, with every harmonic, has a real zero where the third echoing
solution was solved (numerical evidence, conditional on Conjecture 1). σ₀…σ₂₂ were computed at ω/ω∞ = 1.18, 1.19 and
1.20 (K 45, J 1250, 1280 bits; raw `I1326-win2-s1zeros/step4/k45/data`).

| | ω/ω∞ | A | x = A² |
|---|---|---|---|
| S₁, 23 coefficients | 1.18690 ± 0.00082 | 4.3651 ± 0.0021 | 19.054 ± 0.018 |
| the solves' D = ∞ limit | 1.186670 | 4.365166 | 19.0547 |
| 7 harmonics (Z1) | 1.185592 | 4.359122 | 19.0019 |

- **The plain sums decide nothing.** #203's quadratic Hermite–Padé sums give Im x₁ with a half-range of 0.45 at ω/ω∞ =
  1.19 with 23 coefficients. Their medians cross at 1.1835, but not all shifts by the half-ranges cross.
- **Differential approximants** (Guttmann and Joyce 1972, PADE_FAR_END.md's references) continue F in their place,
  second order, with #203's other rules (`solver/independent_second_zero/third_zero.py --method da`). Their half-range
  in Im x₁ is 0.010.
- **The estimator was changed after the plain result was known**, at 17 coefficients. It was then tested on planted
  families only, before it read data: #203's Kummer family, the arc family of #214, and the arc family made non-D-finite
  (F → 0.95 F/(1 − 0.05 F)). With the Kummer and arc families refitted to the 23 coefficients, all three place a zero
  planted at 1.187 within 1.7×10⁻⁴, on ten seeds at 10⁻¹² noise, and none shows a crossing when it is planted at 1.23.
  A zero shifted by 0.005 fails. Noise of 10⁻⁶ fails too, on the Kummer family by one seed of three only.
- **With the number of coefficients** the crossing is 1.1852 ± 0.0022 (20), 1.1856 ± 0.0025 (21), 1.1870 ± 0.0016 (22)
  and 1.1869 ± 0.0008 (23). Below 20 the ± is not defined. Each ± is over approximant choices, not an error bound.
- **The fourth zero** (x ≈ 24.4, ω/ω∞ ≈ 1.27) is out of reach of these data. On the stored nodes near 1.10 only 3 to 17
  of 52 plain sums are admitted, and their median depends on the start. A planted fourth zero needs nodes 1.26, 1.27,
  1.28 and 35 coefficients (K 69) with the plain sums. Differential approximants were not tried on it.

![The third zero of S₁ against the frequency](../solver/independent_second_zero/third_zero.svg)

**A fifth zero? (#1326).** At M = 5 yes, at (A, ω/ω∞) = (5.455003, 1.362651), as numerical evidence. At M = 7 it is
not confirmed: no M = 7 tune finished, so #1027's rule is not applied and the zero is not counted as a fifth echoing
solution. There |F₅/F₃| is 0.108 (Z1 0.097, Z2 0.106) and Δ* = 1.6439/(ω/ω∞) = 1.2064 (M = 5).
- **Known answer.** `locate` at M = 5 (160 bits), started 0.05 in A and 0.02 in ω/ω∞ from the stored Z2 zero, ends
  within 9×10⁻⁹ and 1.3×10⁻⁸ of it (bar 10⁻⁶) in 8 iterations. With one iteration it does not locate (exit 1).
- **The zero at M = 5** (`locate`, 160 bits, ξ₁ 0.12): ends on a step of 1.2×10⁻⁹ with |r₁| 1.1×10⁻³² and winds +1 in
  its cell. My forecast was A 5.449–5.466, ω/ω∞ 1.360–1.367; the grid's bilinear zero (5.4656, 1.3424) was 0.02 off in
  ω/ω∞, since r₁ there is near the 128-bit floor of the grid's numerics.
- **The count at M = 5**, A 5.1–5.8 × ω/ω∞ 1.22–1.47 (area 0.175; 128 bits, order 18, tolerance 10⁻²⁴, which gives
  r₁ to 7 digits of the 160-bit run): 174 points, 173 with a value, 125 leaf cells. Of the area CLEAR is 88.4%,
  ZERO 2.9% (A 5.4–5.5 × 1.32–1.37, winding +1, largest step 145°, the one cell holding the zero), REFINE 3.0% (17
  cells at depth 2, mostly beside the zero and along A 5.4 and 5.6–5.65) and INCOMPLETE 5.7% (two cells at A 5.1–5.3,
  ω/ω∞ 1.22–1.27, where the harmonics at (5.2, 1.22) moved 10⁻³). So no second zero lies in the CLEAR part;
  the other 11.6% is not excluded. Files `data/fifth_zero_cells.csv`, `data/fifth_zero_points.csv`; checks
  `fifth_zero_checks.sh`: a planted zero (5.25, 1.32) is counted, `--mutate=noplant` fails (exit 1), dropping every
  third point gives INCOMPLETE cells, unreadable records have no value, `--mutate=blind` fails (exit 1).
- **M = 7 not reached.** A tune from the M = 5 harmonics plus Z2's M 5 → 7 shifts spent 4900 s in its first evaluation
  (arc step 3.7×10⁻⁶ at t 0.02); from harmonics extrapolated linearly in A from Z1 and Z2, the step fell to 1.6×10⁻⁵ at
  t 0.70 after 3500 s. Z2's evaluations take 280 s. Near the fifth zero the untuned ray meets a singularity before t =
  1, so the tune needs a start within about 10⁻⁴ in the harmonics, i.e. continuation in small A steps from Z2.
  Extrapolating the M 5 → 7 shifts of Z1 (−0.0026, −0.0100) and Z2 (−0.0097, −0.0143) in (A, ω/ω∞) gives a forecast
  (5.44, 1.344) at M = 7, Δ* ≈ 1.223; this is a forecast only. The sixth zero was not tried.
- **The ladder** (`zero_ladder.py`, `data/zero_ladder.csv`; x = A²; fits by `la.lstsq`). At M = 5 the steps are Δx 6.02,
  5.62, 5.43, 5.30 and Δω/ω∞ 0.1037, 0.0926, 0.0857, 0.0814 (M = 7: Δx 6.06, 5.54, 5.35; Δω 0.098, 0.088, 0.081). Fits
  of x, ω/ω∞ and Δ against k (P2, P3, LN: a + bk + c ln(k + 1)) with each zero left out; the worst error of each fit, in
  mean spacings, against a bar of 10⁻² set before the fifth zero's data:

  | quantity | M = 5: P2 | P3 | LN | M = 7: P2 | LN |
  |---|---|---|---|---|---|
  | x = A² | 0.047 | 0.027 | 0.016 | 0.059 | 0.010 |
  | ω/ω∞ | 0.069 | 0.018 | 0.070 | 0.037 | 0.069 |
  | Δ | 0.201 | 0.071 | 0.201 | 0.115 | 0.159 |

  No fit meets the bar. LN for x comes closest: 0.0158 at M = 5 and 0.0102 at M = 7, with three parameters on five and
  four zeros. A planted cubic in k is found (`--plant`, exit 0). A fit x_k + c ln x_k = a + bk (the two-endpoint form)
  does no better (0.1 spacings at best, c = 0). Fit forecasts of the fifth zero from the first four at M = 5 (made after
  `locate` had printed its iterates): P2 (5.434, 1.357), P3 (5.469, 1.364), LN (5.459, 1.365); actual (5.455, 1.3627).
  `--mutate=point` (zero 2 moved 1e-3) changes the scores by 1×10⁻⁴ to 6×10⁻² and exits 1; 10⁻³ is far under the bar, so
  only the change shows it.
- **Scaling (conjecture, by hand).** The O(1) heat system of FIRST_ORDER.md §1, Y_t = cS, S_t = (cY)_s,
  c_s = cY²/4, is form invariant under s → s/α², Y → αY, S → α²S, c → γc, t → t/(αγ) for any γ. The gauge γ is the
  time reparametrization, so it is not fixed by the equations: γ = 1 gives ω ∝ A and γ ∝ A gives ω ∝ A². The data
  are closer to ω/ω∞ affine in x = A² (slope dω/dx 0.0161, 0.0158, 0.0152 at M = 7; 0.0172, 0.0165, 0.0158, 0.0154 at
  M = 5, falling slowly) than to ω ∝ A (ω/A 0.368, 0.299, 0.272, 0.257). The spacing in x is about 5.3 and still
  falling, and Δ_k falls like 1/ω_k. This gives no spacing and no limit problem; it is not proved.
- **Limits.** The CLEAR claim holds for the grid's 128-bit numerics and the box above only. The fifth zero's position
  at M = 7, its |F₇/F₅| and its shifts are not known; `data/third_zero_zeros.csv` has no Z3 rows, since `verdict` needs
  two M = 7 zero records.

**Is there anything off the ladder? (#1326).** No zero off the ladder shows in what could be counted (numerical
evidence). At M = 3 the two areas below hold solution 2 and one zero outside the table of solutions 1–4, (A, ω/ω∞) =
(5.689113, 1.653483). At M = 5 a box around that place holds no zero, and the fifth zero lies lower, so it is most
likely solution 5 seen at M = 3 (a judgment). Of the second area 28%, all at A above 6.01, is not resolved.

| area, A × ω/ω∞ | M | ξ₁ | winding 0 | holds a zero | not resolved |
|---|---|---|---|---|---|
| 1.65–3.95 × 1.05–1.80 | 3 | 0.12 | 99.71% | 0.29%: solution 2 | 0 |
| 5.45–7.05 × 1.00–2.20 | 3 | 0.15 | 71.73% | 0.26%: (5.689113, 1.653483) | 28.01% |
| 5.43–5.49 × 1.335–1.395 | 5 | 0.12 | | winding 1: the fifth zero | 0 |
| 5.57–5.81 × 1.53–1.77 | 5 | 0.10 | all 32 cells | none | 0 |

- **Open in the second area** (0.54 of its 1.92). Nothing below A 6.01. Above it: 0.24 is the corner A ≥ 6.45,
  ω/ω∞ ≥ 1.8, where the path to ξ₁ 0.15 runs into a singularity; 0.20 more at ω/ω∞ ≥ 1.65, where tunes fail; and 0.09
  below 1.65, mostly midpoints not computed before the time cap.
- **At M = 5** the tunes are at fixed (A, ω/ω∞), with no walk from M = 3. The first box is a known truth: the fifth
  zero, (5.455003, 1.362651), in raw `I1326-dh370/`. The second holds a move of 0.1 in A and in ω/ω∞ from the M = 3
  place. ω/ω∞ 1.395–1.53 between the boxes is not counted, nor is M = 7 there.
- **Radius.** A zero does not depend on ξ₁ (the new one agrees to 10⁻⁹ at 0.12 and 0.15), but the sheet S₃ = 0 away
  from zeros does at large A. The largest difference of the tuned (B₃, C₃) between ξ₁ 0.12 and 0.15:

| A | 5.45 | 6.05 | 6.45 | 7.05 |
|---|---|---|---|---|
| difference | 1.7×10⁻⁵ | 9.7×10⁻⁵ | 7.4×10⁻⁴ | 6.3×10⁻⁴ |

- **Method.** `solver/inner_stokes/gap_count.py`: `third_zero.py`'s tuned r₁, each cell's winding read from every tuned
  point on its edges (winding 0 with phase steps at most 60°, a zero with steps at most 120°). M = 5: `gap_count_m5.py`.
  Tables `data/gap_count_cells.csv`, `gap_count_zeros.csv`, `gap_count_m5.csv`; points raw `I1326-win2-gap/`.
- **Checks.** A box around solution 2 returns its stored zero to 2×10⁻⁶ and counts a planted zero; leaving the plant
  out, moving the box or moving the stored zero fails. Re-tunes at 192 bits move r₁ by at most 3×10⁻¹⁴ of itself.

## What we can give them

| field | their open item | our pilot (agreement between runs) | next step, cost |
|---|---|---|---|
| wave maps, d = 3 (Bizoń–Chmaj–Tabor 2000) | threshold profile f₁ and its unstable mode known to 6–7 digits, mode count not proved | λ₁ = 6.33362532561945580975120280364780688460159137952 and f₁′(0) = 21.75741418187837883369727765489414698471872536097 (60 vs 80 digits, 3e-51) | certify f₁ and "one unstable mode" in a box: 3–5 days |
| Newtonian collapse (Larson–Penston, Hunter) | sonic points and the Newtonian critical exponent known to 4–5 digits; Hunter A not constructed rigorously | LP y* = 2.341117280580046198337387733076470394181338481704335123 (55 digits); Hunter A mode σ = 9.463694623877225257764499895497857251 and γ = 1/σ = 0.1056669767721546924500599639405601958 (35 digits) | certify Hunter A and its mode: 1–2 weeks; Yahil family in γ: done, see "Larson–Penston to Yahil" below |
| implosion (BCG 2025) | selected r⁽ⁿ⁾(γ) known only as brackets | r⁽³⁾(7/5) = 1.0794043933145569197958924 (25 digits; their figure's 1.079404), r⁽⁵⁾(7/5) = 1.1169976688685912479609 (22) | r⁽ⁿ⁾(γ) table and the odd-n map: done, see "Implosion" below; radial mode counts of r⁽³⁾ and r⁽⁵⁾: done; a certified 10⁻²⁰ enclosure: days |
| self-gravitating Brownian particles (Chavanis–Sire 2004) | microcanonical α_max(D) known to 7 digits at D = 3 and to second order in 1/D | α_max(3) = 2.20973303559222629520713658705 (130 to 210 bits, 3e-36); the 1/D coefficients 1/2 and 11/16 confirmed, a₃ to a₁₃ by Cauchy sums; a₁ to a₁₄ rational by a perturbation hierarchy (a₁ to a₃ exact, the rest identified), dyadic up to a₆ only; Keller–Segel profiles at D = 3, z = 1814.357885871210126270700 and 167280.6751533805806219463 | α_max to D ≈ 500: done; the series' radius: not established, see below; profiles toward D = 10: profile 2 to 9.993, where its branch ends at D = 10, and profile 3 to 6.0, see "Keller–Segel profiles" below; their mode counts: done, see below |
| embedded solitons (BGP 2025; Grimshaw) | inner Stokes constants known to about 4 digits | Λ = −19.968947358760960518270975287461846342544 (fifth-order KdV inner equation; Grimshaw's −19.97) and μ = 4.4985272071994845385699268397469577940511 (N = 500 vs 1000, 1e-79); the vanishing parameters ε_n of BGP's equation, n = 1–39 at γ = −1/18, to 69 digits (two runs) | done, see "Embedded solitons: the vanishing parameters ε_n" below; the link between μ and BGP's splitting constant Θ is not checked |
| DSS in explosions (Oren–Sari, Yalinewich–Sari) | analyses linear in the amplitude; stability not done | none run | a nonlinear forced DSS solver: 2–4 days; complete spectra by winding counts: a day |
| cubic wave equation blowup (Glogić–Schörkhuber 2021) | unstable modes proved at d = 7 only; λ*(d) → 2 seen numerically; its 1/d series derived here, radius 1/4 | winding counts at d = 5–12, 20, 50: one genuine instability at each; λ*(d) − 2 = 3.6771153076/d + … (section "Cubic NLW") | certified counts: 2–3 days per d |

Each pilot's controls are in its scripts and logs. They include planted solutions recovered (the explicit wave map,
the singular isothermal sphere, the canonical Brownian profile, the resonances of BCG's review, Grimshaw's constant)
and mutations that make each check fail.

**Wave maps in 3 ≤ d < 7: λ₁(d).** `wavemap_ss.py` now takes d (`--d=`) and `wavemap_scan.py` runs a list of d. At r = 1
the profile equation gives (d − 3) f′(1) = (d − 1) sin 2f(1)/2, so f′(1) fixes f(1) on the branch that holds f₀ and f₁
(at d = 3, f(1) = π/2 and f′(1) is free). At d = 5 the series in 1 − r is resonant: f(1) is a root of its solvability
condition and the coefficient g₂ of (1 − r)² is free, so that d is solved with (f′(0), f(1), g₂) as the unknowns. The
two precisions (60 digits with 210 series terms, 80 digits with 280) agree at all 24 values of d on λ₁, f₁′(0), f₁′(1)
and f₁(1) to the 55 printed digits of the shorter run (largest difference in λ₁ 4.7×10⁻⁵⁵, in f₁′(0) 4×10⁻⁵⁴, in f₁(1)
5×10⁻⁵⁵; raw `AC25-sprite2/`). This is two precisions agreeing, not an enclosure. The table below is
`data/wavemap_lambda1.csv`, which `wavemap_scan.py table` writes from the raw folder's `run80/all80.jsonl`.

| d | f₁′(0) | f₁′(1) | f₁(1) | λ₁ | λ₁ − (d − 3)/2 |
|---|---|---|---|---|---|
| 3 | 21.75741418 | -0.30566441 | 1.57079633 | 6.33362532562 | 6.3336 |
| 3.5 | 14.47032326 | -0.18771055 | 1.6083738 | 4.86908976633 | 4.6191 |
| 4 | 10.99529915 | -0.10653521 | 1.60633799 | 3.99883171727 | 3.4988 |
| 4.5 | 9.027989097 | -0.046214157 | 1.59060758 | 3.41804268795 | 2.668 |
| 5 | 7.821192701 | 0 | 1.57079633 | 3 | 2 |
| 5.5 | 7.080709513 | 0.034969359 | 1.55136401 | 2.68140837883 | 1.4314 |
| 6 | 6.715075334 | 0.059052163 | 1.53533531 | 2.4262392952 | 0.92624 |
| 6.5 | 6.884573646 | 0.0685232 | 1.52713519 | 2.21025885192 | 0.46026 |
| 6.75 | 7.570880208 | 0.062156528 | 1.53021492 | 2.109319257 | 0.23432 |
| 6.875 | 8.619176277 | 0.05124042 | 1.53697367 | 2.05792265114 | 0.12042 |
| 6.9375 | 10.00142393 | 0.040154855 | 1.54415471 | 2.03081869768 | 0.062069 |
| 6.96875 | 11.73447126 | 0.030512826 | 1.55050212 | 2.01635492445 | 0.03198 |
| 6.984375 | 13.85884436 | 0.022724227 | 1.55566431 | 2.00863112589 | 0.016444 |
| 6.9921875 | 16.43253308 | 0.016693616 | 1.55967359 | 2.00452519583 | 0.0084314 |

- **Controls, every d and both precisions.** The explicit f₀ = 2 arctan(r/√(d − 2)) is recovered from a perturbed start
  (f₀′(0) = 2/√(d − 2), f₀′(1) = 2√(d − 2)/(d − 1); at d = 5 also f₀(1) = π/3 and g₂ with f(1) an unknown), and the left
  solution at λ = 1 equals r f′(r)/f′(0) (the time-translation mode). `--mutate=coef` breaks the f₀ control at every d
  tried (3, 3.5, 4, 5, 6, 6.5), and moves λ₁(5) from 3 to 2.96.
- **d = 3 against the pilot.** At the pilot's settings the script reproduces the pilot's 47 printed decimals of λ₁, and
  the unmodified script prints the same digits. The 60-against-80-digit difference at the pilot's series lengths (170
  and 240) is 1.9×10⁻⁵⁰ in λ₁ and 5.4×10⁻⁵⁰ in f₁′(0), not the 3×10⁻⁵¹ in the table above; the matching point's series
  length limits it (0.5¹⁷⁰ ≈ 7×10⁻⁵²).
- **d = 5.** λ₁ = 3 to 75 digits and f₁′(1) = 0 to 2×10⁻⁸¹, as the reflected gauge mode of [BBM17] requires. The d = 5
  row of matter/SIGMA.md (7.821194 and 3.0000002) is the mean of its solves at D = 6 ± 10⁻³, off the resonance; this
  solver's mean at d = 4.999 and 5.001 is 7.8211936 and 3.00000019, while the exact solve gives f₁′(0) = 7.8211927.
- **Published values.** Every f₁ row of [BCT00] and [BBM17] (d = 3, 4, 5, 6) and the flat-space rows of matter/SIGMA.md
  §5 (d = 6.125 to 6.875, an independent shooting code) agree to the digits quoted, apart from [BCT00]'s f₁′(0) =
  21.757413 (listed below) and the d = 5 row above. A double-precision shooting code that shares only the equations
  (`wavemap_ode_check.py`) agrees on λ₁ to 7×10⁻¹³–3×10⁻¹¹ at d = 3.25, 3.5, 4 and 4.5, where nothing is published, and
  to 10⁻⁷–10⁻⁶ at d = 5.5 and 6, where its start series limits it.
- **One unstable mode.** The winding of W times the cone series' pole factor, over Re λ ∈ [0.25, 14] and |Im λ| ≤ 7 at
  30 digits, is 2 for f₁ (the gauge mode and λ₁) at d = 3, 4, 4.5, 5, 6, 6.5, 6.875 and 6.9375, and 1 for f₀ at d = 3,
  4, 4.5, 5, 6.
- **The end of the branch.** λ₁ falls monotonically from 6.3336 at d = 3 and meets the pole λ = (d − 3)/2 of the cone
  series at d = 7: λ₁ − (d − 3)/2 stays within 8% of 7 − d over the last six d, and f₁′(0) grows from 7.57 at d = 6.75
  to 16.4 at 6.9921875. That fits [BBM17]'s conjecture that f₀ is the only solution for d ≥ 7 and matter/SIGMA.md §5
  (flat f₁ ends at d = 7 with λ → 2), but only up to d = 6.99. `wavemap_ss.py` stops short of d = 7, which needs the
  next resonance.
- **A certified enclosure of f′(0) at d = 3.** `solver/proof/wavemap_f1_enclose.py` (python-flint balls, 512 bits,
  400 and 1300 series terms at r = 0 and r = 1) applies a Krawczyk test to the matching conditions at r = 0.062, with
  bounded series tails. It certifies, trusting python-flint 0.9.0 and FLINT 3.6.0, that a solution analytic at both ends
  with f(1) = π/2 exists with f′(0) in [21.7574141818783788336972776548941469786138,
  21.7574141818783788336972776548941469903648] (width 1.2×10⁻³⁵), and so is not f₀. It does not show that this zero is
  unique, even in the box, or that it is f₁; its docstring lists what is assumed. The same code encloses f₀'s
  f′(0) = 2, in its own layout (match at r = 0.5) and in f₁'s. Each of its checks has a mutation that makes it fail.
  A separate mpmath shooting code, which shares only the equation (60 digits, series at both ends, matched at
  r = 0.5), puts f′(0) inside the interval, at 10⁻⁶⁰ from the 80-digit value above.
  - **Independent review.** An agent that had not seen the code derived the equation, both recursions and every bound
    term again, and found no defect fatal to the claim. Its own non-rigorous series code (Newton at r = 0.05, 400
    bits) lands inside the interval, 2×10⁻⁴⁷ from the stored value. Its fixes are in the code:
    - the FLINT version and an overall pass flag are in the output;
    - range guards on the radii;
    - an absolute floor in the fixed-point identity check, which had failed f₀ in f₁'s layout falsely;
    - a width check that could not fail was dropped.

- **Commands** (from the repository root; the raw folder holds the logs).
  `python3 solver/harmony/magnetism/wavemap_ss.py 80 280 --d=4.5` prints the f₀ control and the d = 4.5 row. A sweep is
  a 30-digit pass for starts, `wavemap_scan.py scan 30 80 seeds.jsonl <d list> --only=f1`, then
  `wavemap_scan.py scan 80 280 out.jsonl <d list> --seed=seeds.jsonl`; `wavemap_scan.py compare A.jsonl B.jsonl` and
  `published A.jsonl` print the two-precision and published-value checks, and `--wind` on `wavemap_ss.py` the mode
  count.

**Wave maps at large d: the spectrum of f₀ and its 1/d series.** Scripts in `solver/harmony/magnetism/`:
`wavemap_spectrum.py` (the ℓ = 0 eigenvalues of f₀ at finite d, its own Frobenius series in r²), `wavemap_hierarchy.py`
(the series in 1/d), `wavemap_symbolic.py`, `wavemap_closed.py`, `wavemap_compare.py` and `wavemap_tail.py`; tables
`data/wavemap_spectrum.csv` and `data/wavemap_hierarchy_lambda_k.csv`; raw `AC65b-sprite1/`. Numerical evidence.

- **The scaling.** With r² = (d − 2)y, δ = 1/(d − 2) and v = √y h(y), the mode equation of f₀ is exactly linear in δ
  (sympy): 4y(δ − y)h″ + (2 + 8δ − (4λ + 10)y)h′ − [(λ + 1)(λ + 2) − 8(1 + δ)/(1 + y)²]h = 0. At δ = 0 it has the
  irregular singular point y = 0 of the cubic wave equation's hierarchy, with the potential 8/(1 + y)² in place of
  24/(1 + 3y)². Each order is fixed by the same condition: h_k analytic at y = 0.
- **The limits.** At d = ∞ the eigenvalues are λ = 1 (the time translation, exact at every d), −0.5935915879794926,
  −2.3335545120114527, −4.1008121606555887, −5 and −5.9075804681. The value −5 is exact, with eigenfunction (1 + y)²,
  and its first correction is exact too: λ = −5 − 16/(5d) + … (sympy).
- **The series agree with the finite-d spectrum.** The λ_k to k = 40 sum to the Frobenius eigenvalues at 61 pairs of
  branch and d = 4 to 100, to 10⁻¹⁵ at d = 4 and 10⁻⁷³ at d = 100, and at d = −100.5 to −7.5. The Frobenius values agree
  with Biernat and Bizoń's table (arXiv:1409.8214, read through a text extraction) at d = 3 to 8 to its six printed
  decimals. A separate solver derived from the PDE in r (`indep_wavemap.py` in the raw folder) gives the same
  eigenvalues to 10⁻⁵¹ at d = 4, 20 and 100.
- **Radius.** For the two stable modes nearest 0 the series in 1/d has radius 1/2: the singularity is d = 2, where f₀
  degenerates. The third and fourth modes have nearer singularities: they merge at d = −5.465 ± 0.005 (a square-root
  point, found directly by the finite-d solver, the ± its scan step), and the fourth's series also has a complex pair
  at |1/d| = 0.125. So at d = 3, 4 and 5 their series diverge. The radii are spreads over estimators with planted
  controls, not bounds. The graph below draws each series where it converges, with the finite-d eigenvalues
  (`plot_wavemap_spectrum.py`).
- **Open.** The order-0 eigenvalues below −5 were listed but their series not computed, and complex zeros were scanned
  only in −8 ≤ Re λ ≤ 4, |Im λ| ≤ 4. Costin, Donninger and Glogić prove mode stability of f₀ for d ≥ 4
  (arXiv:1604.00303, "Mode stability of self-similar wave maps in higher dimensions"; only its abstract was read).

![The ℓ = 0 spectrum of f₀ against 1/d, with the 1/d series of four branches](../solver/harmony/magnetism/data/wavemap_spectrum.svg)

### Brownian α_max(D) to D = 500, and its 1/D series

Scripts in `solver/harmony/brownian/`: `sweep_D.py` (real D), `sweep_circle.py` (complex D), `radius.py`,
`check_alpha3.py`, `cmp_sweeps.py`; for the Cauchy coefficients `sweep_cnode.py`, `series_center.py`, `make_outputs.py`,
`dyadic_check.py` and `series_reexpand.py`; for the exact coefficients `large_d_symbolic.py`, `large_d_hierarchy.py`,
`large_d_pslq.py`, `identify_rational.py` and `check_series_realD.py`; for the singularity `sing.py`,
`analyze_center.py` and `darboux_fit.py`; for negative D `sweep_path.py`, `pole_detour.py` and `check_path.py`. All
values are numerical evidence. Raw output is in the raw-data folders `AC22-sprite1/`, `AC22b-sprite1/` and
`AC22c-sprite1/`; their `final/` folders hold every analysis log and the controls with their exit codes.

**α_max(D).** 44 values for D = 4–500 at 130 bits (11–20 s each; D = 500 takes 17 s), 32 at 210 bits (D = 5–300) and
20 at 300 bits (D = 5–28). At 130 bits α_max(100) = 2.00506846255318559736748799497, α_max(200) =
2.00251715389175589078524201687, α_max(300) = 2.00167429582940146757742201648 and α_max(500) =
2.00100274793938462032971708292. The ± is the largest difference between runs, an estimator range: 130 against 210
bits 8.0×10⁻³⁶ (30 values), 210 against 300 bits 4.8×10⁻⁵⁰ (16 values, the 210-bit file keeps 50 digits), matching at
x = √D against 0.9√D 9.2×10⁻³⁶ (44 values), the pilot's 17 values against these 1.3×10⁻³⁵. α_max(3) =
2.20973303559222629520713658705 at 130 and 210 bits (3.1×10⁻³⁶ apart), the pilot's 30 digits.

One change made the pilot's code reach D = 500. Its inward start data S(X) = A X^{-α}(1 + c₁/X² + d₁ X^{-α}) has d₁ ∝
A, so A ↦ S(x_m) folds once D A X^{-α}/α is O(1), at D ≳ 150, and the Newton step leaves the branch (D = 200: crash, D
= 500: no end). Dropping the d₁ term (`nl = 0`, now the default) leaves a map that is monotone in A; the transverse
error still decays, as the agreement of the two matches shows. The Taylor order N and the match point (`xmfac`) are
now arguments, N = 40 at 300 bits.

**Series.** Fits of α_max − 2 = Σ aₖ u^k, u = 1/D, by weighted least squares on the real-D values and on complex D =
e^{iθ}/r (r = 0.05, θ ≤ 67.5°; beyond that the Newton step wanders onto other roots, and at D = −10 the α = 2 outward
integration blows up, where the leading-order profile has a real pole at x = 3.9), give

| k | range over three designs | spread |
|---|---|---|
| 1 | 0.49999999999 to 0.50000000001 | 9×10⁻¹² |
| 2 | 0.68749999500 to 0.68750000703 | 1.2×10⁻⁸ |
| 3 | −0.2500015 to −0.2499989 | 1.5×10⁻⁶ |
| 4 | −3.79799 to −3.79766 | 3×10⁻⁴ |
| 5 | 4.520 to 4.547 | 0.03 |
| 6 | 79.8 to 81.3 | 1.5 |
| 7 | −231 to −165 | 65 |
| 8 | −4800 to −2600 | 2200 |

The three designs are K = 22 on real D with weights 1/σ, with equal weights, and with equal weights plus the r = 0.05
arc. (The r = 0.1 circle lies on the singularity found below, and its fits, a₆ ≈ 103, a₇ ≈ −700, were not used.) The
spread is not an error bar of the coefficient. a₁ and a₂ agree with SC02's 1/2 and 11/16 to 1.3×10⁻¹¹ and 7×10⁻⁹ in
all three. The fit of `fit_dinf.py` on the longer file gives a₁ and a₂ to 7×10⁻¹¹ and 5×10⁻⁸ at K = 12, but its pilot
criterion (|a₁ − 1/2| < 10⁻⁹) fails at K ≤ 10, where truncation at D = 8 dominates. a₃ ≈ −1/4 and a₄ ≈ −3.798 as in
the pilot, and a₅ ≈ 4.5; a₆ and beyond are not resolved.

**Radius.** The coefficients grow by a factor of 2–50 per order and alternate in sign, so the radius of the series in u
is near 0.1, not the 0.29 and 0.67 that the pilot's planted series assumed. `radius.py` reads the nearest pole of the
Padé approximant of f′/f (a branch point becomes a pole; poles at zeros of f are dropped by their residue). At K = 26
all three designs give the same nearest pole, u = −0.0998 to −0.1012 (real, residue 0.07–0.10, Padé orders 23–25), a
radius of 0.100–0.101. At K = 20–24 the nearest poles are at −0.104 to −0.115, and at K = 30 near −0.097 ± 0.016i (|u|
0.093–0.099). The readings put the nearest singularity of α_max(D) near D = −10 on the negative real axis, where the α =
2 outward integration also fails. These spreads are estimator ranges, not enclosures. The estimator's planted test (same
points, same weights, noise of the data's size) is mixed. For a conjugate pair of square-root branch points at ρ = 0.10
it returns ρ to 0.4–4.3% (K = 26, 28); for a single branch point at u = −ρ it reads 12–14% high, which fails the 10%
criterion. That criterion was itself chosen while exploring (5%, then 15%, then 10%), on planted runs of earlier data.
With 130-bit data and the arc to 67.5° alone (ρ planted 0.31) it returns ρ to 0.1–0.8%, and its mutation (ρ planted 1.5
times larger) fails as it must. So the estimator is checked for a conjugate pair but fails for a single branch point,
and the radius is not established. Its readings at K = 26 are 0.100–0.101, and if the singularity is a single branch
point they read about 13% high. Locating the branch point directly (a root of d²α/dz² in complex D near θ = π) or
real-axis data at higher precision would settle it.

**Coefficients by Cauchy sums.** `sweep_cnode.py` solves α_max at 33 complex D on each of three circles in u = 1/D (64
points with their conjugates) that stay in Re D > 0: centre c = 0.05, 0.07 and 0.10, radius 0.04, 0.06 and 0.08, at 160
bits. `series_center.py` gives the Taylor coefficients about each centre, and the three agree in value to 7×10⁻²⁴.
Re-expanded to u = 0 they give a₁ to a₁₃ (`solver/harmony/brownian/data/alpha_max_series.csv`); a₁₄ and beyond are not
resolved. The stated error adds the propagated noise, an aliasing estimate and the re-expansion's truncation; it is an
estimate, not an enclosure.

| k | aₖ | stated error |
|---|---|---|
| 1 | 0.49999999999999999999673 | 2.8×10⁻²¹ |
| 2 | 0.687500000000000001961 | 1.7×10⁻¹⁸ |
| 3 | −0.25000000000000077 | 6.4×10⁻¹⁶ |
| 4 | −3.7978515624997764 | 1.8×10⁻¹³ |
| 5 | 4.534912109324117 | 4.1×10⁻¹¹ |
| 6 | 80.53988648408 | 7.5×10⁻⁹ |
| 7 | −199.3795905627 | 1.2×10⁻⁶ |
| 8 | −3500.991199979 | 1.5×10⁻⁴ |

They lie inside the ranges of the fits above. a₁ and a₂ agree with SC02's 1/2 and 11/16.

**Exact coefficients, and the dyadic rule fails at k = 7.** A perturbation hierarchy gives the aₖ without the Cauchy
sums. With x = √D ξ, S = σ(w)/D, w = ξ² and ε = 1/D, order 0 is σ₀ = 2z/(1 + (z − 1)w). Every later order is a
first-order equation with a turning point at w = 1. Regularity there, with no (y − y₁) ln(y − y₁) term, fixes αₖ(z) and
takes the place of the decay at infinity. The maximum over z is then a series in ε (`large_d_symbolic.py`,
`large_d_hierarchy.py`).

- **a₁ to a₃ exactly.** In sympy a₁ = 1/2, a₂ = 11/16 and a₃ = −1/4. The ln 2 and ln² 2 terms of α₃(4) cancel only at
  the maximum over z, and z* = 4 + (41/2 − 6 ln 2)/D + … .
- **a₄ = −3889/1024, conditionally.** It follows from two constants that PSLQ identifies in ℚ[ln 2]
  (`large_d_pslq.py`).
- **a₁ to a₁₄ as rationals.** The hierarchy in ball arithmetic (900 terms, 900 bits) gives a₁ to a₁₄. Two runs on
  different contours in z differ by 5×10⁻⁵⁷ (k = 1) to 2.9×10⁻³⁴ (k = 14), an estimator range. Continued fractions
  identify each as a rational with a smooth denominator (`solver/harmony/brownian/data/alpha_max_rational.csv`). This is
  an identification, not a proof.
- **The rule 2^(2k+3) holds for k ≤ 6 only.** a₇ = −52266163/2¹⁸ is an odd multiple of 2⁻¹⁸. From
  a₈ = −73421111141/(2²²·5) on, the denominators carry 5, 7 and 11.
- **Three routes agree on a₇.** The hierarchy is the first. The second is a circle of 65 complex-D solves at 256 bits
  (centre 0.05, radius 0.04), which gives a₇ = −199.3795890808105305 ± 9.9×10⁻¹⁵ (`series_reexpand.py`). That is
  3.9×10⁸ stated errors from the nearest 2⁻¹⁷ point. The third uses only the stored real-D values from D = 100 to 500,
  with a₁ to a₆ held fixed and an exact solve at 11 values of D. It gives a₇ to 3×10⁻¹⁴ of the rational, while each
  2⁻¹⁷ point is 3.8×10⁻⁶ away (review check, raw `AC22c-sprite1/mac_rerun/indep_a7.log`). The sum of a₁ to a₁₄ meets
  α_max(D) at D = 100 to 500 to within the next term (`check_series_realD.py`).
- **Not explained.** Why the aₖ are rational is not known. α₃(z) at z = 3 is not in ℚ[ln 3], so the rationality does not
  follow from a log-polynomial form of αₖ(z). That the formal hierarchy is the asymptotic series of the true α_max is
  supported by the three routes, not proved.

**Radius, from the Cauchy coefficients.** The estimator (`sing.py`, differential approximants with a cluster rule)
recovers planted single poles, square roots, 3/2 powers and logarithms at the data's noise in 19 of 19 cases on full
circles and 53 of 56 on the circles about c > 0. The three failures are a 3/2-power pair near the negative axis. At the
settings it passes, it finds no cluster in the real coefficients at any order K, at all three centres. The strongest
feature at looser settings is a cluster of zeros on the negative real u axis that moves toward u = 0 as K grows: from
−0.100 to −0.131 at K = 28 (the reading above) to −0.025 to −0.034 at K = 60, at every centre, while a planted square
root at −0.10 stays at −0.1000. The two-step ratios aₖ/aₖ₋₂ for k = 6 to 14 (−21, −44, −64, −86, −114) grow about
linearly in k. Both fit a series with a zero radius, one that diverges factorially. They do not prove it, and a planted
set of poles accumulating at u = 0 shows the same creep but not the same exponents. So the pole at u = −0.100 read above
is not supported, and the radius is not established. A complex pair near |u| = 0.095, arg ±2.0–2.1 rad, appears at the
looser settings only.

**Negative D is out of reach of this shooting.** Its centre series divides by 2j + D, so D = −2j is a resonance
(the step at D = −10 is j = 5). The second mode x^|D| amplifies round-off by (x_m/x₁)^|D|. The outward solution has a
real pole (x = 4.80 for the explicit profile at D = −21) and strings of poles in the complex x plane. `check_path.py`
reproduces the explicit profile at D = −21 to 5×10⁻⁴⁸ at 256 bits on a path around its pole, and its `--mutate=geom`
fails; generic solutions are not meromorphic there, so the detour does not carry over.

### Keller–Segel profiles from D = 3 toward D = 10

Scripts in `solver/harmony/brownian/`: `ks_continue.py` (continuation in D), `ks_winding.py` (zero count),
`ks_gauge_nodes.py` (sign changes of the time-shift mode), `ks_det.py` (mode counts), `ks_arc.py` (continuation in ln z)
and `ks_eig_scan.py` (modes along it). Raw output is in the raw-data folders `AC23-sprite1/`, `AC23b-sprite1/` and
`AC23c-sprite1/`. All values are numerical evidence.

**D = 3.** `ks_profile2.py` gives the three crossings of α = 2 at 110 and 150 bits with the same 25 digits: z = 6,
1814.357885871210126270700 and 167280.6751533805806219463. The first is the explicit profile S₀ = 4/(D − 2 + x²), with
z = 2D/(D − 2) at every D > 2 (checked symbolically, `AC23-sprite1/explicit_profile.py`).

**Continuation.** `ks_continue.py` steps D by 0.1 or 0.25 from D = 3 and solves each step at 110 and 150 bits, with a
linear predictor in (ln z, A). `data/ks_continuation.csv` holds 35 steps of profile 2, to D = 9.75, and 30 of profile
3, to D = 6.0. The two precisions agree to 4.1×10⁻²⁶ relative up to D = 9, and to 1.6×10⁻²⁵, 9.3×10⁻²⁵ and 1.9×10⁻²³
at D = 9.25, 9.5 and 9.75, where the fixed outer radii (X = 13 and 14) no longer suffice. z is not monotone in D.
Profile 2 falls from 1814.36 to a minimum near D = 6.0 (173.82) and then rises, to 11095.33 at D = 9.75. Profile 3
falls from 167280.68 to a minimum near D = 5.9 (4038.12). No fold in D appeared on these ranges. The step to D = 10
has no root to land on ("Profile 2 past D = 9.75" below), and profile 3's first step needs a step of 0.1 or less.
X and the match point are fixed, and α(z) was not scanned past D = 3, so these are the branches reached by
continuation, not shown to be the second and third crossings at every D.

**Modes.** The linearization about a profile S₀, with a perturbation e^{λτ}ψ, is

```math
\psi'' + \frac{D+1}{x}\psi' + (S_0 - 1)\,x\,\psi' + (2DS_0 + xS_0' - 2 - 2\lambda)\,\psi = 0 ,
```

and the time-shift mode ψ_g = 2S₀ + xS₀′ solves it at λ = 1 (checked symbolically for the explicit profile,
`AC23-sprite1/linearization_check.py`; its control at λ = 1.3 leaves a residual). `ks_winding.py` counts the zeros of
an analytic function by the argument principle with the alias rule of notes/MODE_COUNT.md. It passes its planted-zero
test (12 cases), and both of its mutations miscount (`--controls`). If the operator is self-adjoint in the weighted L²
that its form suggests (argued, not checked), the sign changes of ψ_g count the eigenvalues above 1. `ks_gauge_nodes.py`
finds 0, 1 and 2 for the three profiles at D = 3.

**Mode counts.** `ks_det.py` builds the determinant Δ(λ) = w(x_m) W[ψ_out, ψ_in\](x_m), entire in λ. ψ_out is regular at
0, ψ_in is recessive at infinity (started at X = 13 from X^(−2−2λ)), and the weight w = x^(D+1) exp(∫₀ˣ (S₀ − 1)t dt)
makes Δ independent of the match point x_m. Its zeros are the eigenvalues, and they are real: multiplying the equation
by wψ̄ and integrating gives 2λ∫w|ψ|² = −∫w|ψ′|² + ∫wV|ψ|², with V = 2DS₀ + xS₀′ − 2. The winding of Δ in the
rectangle (0, Λ) × (−Y, Y), with Λ above the largest eigenvalue (ψ_out(x; Λ) has no zero), counts the eigenvalues with
Re λ > 0, the time-shift mode λ = 1 included:

| profile | D | eigenvalues with Re λ > 0 | count | above the time-shift mode |
|---|---|---|---|---|
| explicit | 3, 4, 6, 8 | 1 | 1 | 0 |
| 2 | 3 | 1, 77.06377088 | 2 | 1 |
| 2 | 3.5, 4, 5, 6, 7, 8, 9.75 | 1 and one more, falling from 27.78 to 2.118 | 2 | 1 |
| 3 | 3 | 1, 46.50390958, 7018.581262 | 3 | 2 |
| 3 | 4, 6 | 1 and two more | 3 | 2 |

At D = 3 the counts above the time-shift mode equal the sign changes of ψ_g. In every row the count equals the number of
zeros of ψ_out(x; 0), the Sturm count if the operator is self-adjoint. The checks of `ks_det.py check`: λ = 1 is a zero
of Δ to 6×10⁻¹⁴ of its size on a circle of radius 0.1 about 1, and `--mutate=dim` (D for D + 1 in ψ's equation) loses
it; three match points and a 150-bit table agree to 2.3×10⁻¹⁴, and an independent 128-bit implementation in complex
balls to 1.4×10⁻¹⁴ (1.2×10⁻¹⁰ near 7018.58, where the double-precision path loses digits). Planted zeros raise the count
by the number planted, and every winding is within 3.2×10⁻¹⁴ of its integer. Profile 2's next eigenvalue below 1 rises
with D: −0.4826 at D = 3.5, −0.1907 at D = 8 and −0.0471 at D = 9.75. The counts and the real zeros found are in
`data/ks_modes.csv` (`ks_det.py csv`).

**Profile 2 past D = 9.75.** Along profile 2, z → ∞ and A → 2 as D → 10: the profile approaches the singular solution
S = 2/x², which solves the equation at α = 2 in every D. So a Newton step at fixed D past 9.75 has no root to land on,
and it runs z up until the Jacobian is singular at working precision. `ks_arc.py` continues the branch in u = ln z with
(A, D) as the unknowns, at two precisions of a ladder (110 to 300 bits) whose outer radius grows with the precision. It
reaches D = 9.993, at z = 5.8×10¹³, where the two precisions agree to 7×10⁻³⁶ (`data/ks_continuation_ext.csv`, 13 rows
from D = 9.775). D increases along the branch at every row, with dD/d ln z falling from 0.095 to 7×10⁻⁴, so there is no
fold. The Jacobian has rank 2 at every row, so there is no branch point.

Why the branch ends at D = 10: the linearization about 2/x² at small x, x²ψ″ + (D + 3)xψ′ + (4D − 4)ψ = 0, has the
exponents −(D + 2)/2 ± ½√((D − 2)(D − 10)), complex below D = 10 and real above. If the crossing of α = 2 sits at a
fixed phase of that oscillation, then ln z ≈ π/√(2(10 − D)), so 1/√(10 − D) = (√2/π) ln z. The rows with ln z ≥ 24 give
the slope 0.4497, against √2/π = 0.4502, and a fit with the end point free puts it at D = 10.00001 to 10.00020 over fit
windows (a spread, not an error bar). At D = 10, 10.5 and 11, α(z) − 2 is positive at every ln z scanned (6 to 38 at D =
10, 1 to 22 above), so no other crossing appears there. This is an argument with numerical support, not a proof, and
whether earlier work on this equation gives the same end point was not checked.

The eigenvalue below 1 rises to 0 and reaches it only at D = 10, where the branch ends: λ = −0.0471, −0.01168, −0.002465
and −0.001733 at D = 9.75, 9.95, 9.99 and 9.993. λ/(10 − D) is −0.2475 at D = 9.993, and polynomial fits in 10 − D give
the slope dλ/dD = 0.2496 to 0.2500 at D = 10. At all 14 D from 9.75 to 9.993 the count with Re λ > 0 stays 2: λ = 1 and
one more, falling from 2.118 to 2.0035 (`data/ks_eig_D.csv`, `ks_eig_scan.py`). The checks of `ks_det.py check` pass at
each D: λ = 1 is a zero of Δ to 9×10⁻¹⁴ of its size, and `--mutate=dim` loses it. The tables need a step tolerance that
grows with z, 2^−(62 + ⌈1.7 log₂ z⌉): with 2⁻⁶² fixed, the match-point check fails at D = 9.95 (3×10⁻⁸).

## Implosion: the selected r⁽ⁿ⁾(γ) and the odd-n conjecture

BCG's review (arXiv:2301.10101, Sec. 3) gives three claims for r in (r_n, r_{n+1}), where k(r_j) = j is the ratio of
the two eigenvalues at the sonic point P_s: (1) the solution left of P_s tends to P_∞; (2) at r = r_n + ε the solution
right of P_s meets D_W = 0; (3) at r = r_{n+1} − ε it meets D_Z = 0. Their list is for γ > 1 and n = 3, which their
Sec. 4 treats with computer assistance. Their footnote 1 reads "We believe this is true for all γ>1 and every odd n."
(Read in an HTML extraction of the review, not in its PDF.) A switch of the right solution from D_W to D_Z inside
(r_n, r_{n+1}) is then the selected r⁽ⁿ⁾(γ), the value at which it reaches P_0.

`solver/harmony/implosion/implosion_table.py` (shooting by `shoot_mp.py`) computes both: the resonances r_j from the
closed-form Jacobian at P_s (`check`: planted), r⁽ⁿ⁾(γ) at two precisions (`table`), and the three claims on a grid in
each interval (`map`). Table: A is dps 32, Taylor order 26, series length 20 + 10n, bisection to 10⁻²⁶; B is dps 40,
order 32, series length 30 + 10n, bisection to 10⁻³², started from A's bracket padded by four widths and required to
reproduce A's two end classes. Map: 13 points of each interval for the left branch (0.01 … 0.99 of its length) and ε =
0.01, 0.02, 0.05 of its length for claims 2 and 3.

**Controls (all can fail).**

- `kres_planted.py` (the review's r₂, r₃, r₄ at γ = 5/3 as closed forms, and r_j(7/5), j = 2…12) passes and reproduces
  the pilot's log line by line; its `--mutate=alpha` fails (13 checks).
- `implosion_table.py check` recomputes k(r) and r_j from the analytic Jacobian, a second implementation: it matches
  the closed form k = (r − 2 − √(2r − 2))/(r − 2 + √(2r − 2)) of γ = 5/3 to 3×10⁻³⁹, r₂, r₃, r₄ to 10⁻⁴⁰, and the
  pilot's r_j(7/5) to its 24 digits; `--mutate=alpha` fails 7 checks, and the mutated model gives no D_W/D_Z switch.
- r⁽³⁾(7/5): the first-step command of the pilot reproduces its dps 30 bracket bit for bit, and both brackets of the
  table contain the pilot's dps 45 bracket.
- `float64_check.py`: shoot_pilot's float64 DOP853 integrator, a separate transcription, classifies D_W at r − 10⁻⁶
  and D_Z at r + 10⁻⁶ at 30 of 40 entries (n = 3: 9/9, n = 5: 9/9, n = 7: 8/9, n = 9: 4/9, n = 11: 0/4). Where it
  finds a switch of its own, that switch differs from the table's value by at most 6.2e-08 at n = 3, 3.2e-07 at n = 5,
  3.6e-07 at n = 7, 1.2e-06 at n = 9, 6.7e-07 at n = 11. At the other entries it finds none within ±2×10⁻³ or
  classifies erratically, so it is a check to about 10⁻⁶ at small n only. Shifting r by 10⁻⁵ makes it fail except
  where its classification is erratic.

**r⁽ⁿ⁾(γ).** Each entry has B inside A. The digits quoted are those on which A widened by its step tolerance 10⁻²⁸ and
B (four ends) round to the same decimal. The table is `solver/harmony/implosion/data/implosion_rn.csv`. That is
the agreement of two precisions of one code, a numerical bracket, not an enclosure. A and B share the equations,
the series start and the classification rule.

| γ | n | (r_n, r_{n+1}) | r⁽ⁿ⁾(γ) | digits |
|---|---|---|---|---|
| 11/10 | 3 | (1.02169440, 1.03007618) | 1.024996844324111984458987 | 24 |
| 11/10 | 5 | (1.03610304, 1.04057168) | 1.0381879996523044691356388 | 25 |
| 11/10 | 7 | (1.04399306, 1.04668656) | 1.0453323922920090620642747 | 25 |
| 11/10 | 9 | (1.04885700, 1.05064030) | 1.0497745758076838154644905 | 25 |
| 6/5 | 3 | (1.04019870, 1.05507573) | 1.0459106534910080327121355 | 25 |
| 6/5 | 5 | (1.06554193, 1.07317325) | 1.0689571543500385004306024 | 25 |
| 6/5 | 7 | (1.07893925, 1.08342994) | 1.0810622732315602020219822 | 25 |
| 6/5 | 9 | (1.08701631, 1.08994071) | 1.0884388056752848540106587 | 25 |
| 6/5 | 11 | (1.09236723, 1.09441050) | 1.0933786579230734119246529 ‡ | 25 |
| 4/3 | 3 | (1.06115771, 1.08288039) | 1.0692442120857793580582313 | 25 |
| 4/3 | 5 | (1.09790820, 1.10874406) | 1.1025401899580052359228659 | 25 |
| 4/3 | 7 | (1.11686834, 1.12316086) | 1.1196891523847513023184651 | 25 |
| 4/3 | 9 | (1.12816594, 1.13223502) | 1.1300346023538097917979182 | 25 |
| 7/5 | 3 | (1.07037437, 1.09497496) | 1.0794043933145569197958924 | 25 |
| 7/5 | 5 | (1.11190008, 1.12406443) | 1.1169976688685912479609151 | 25 |
| 7/5 | 7 | (1.13316681, 1.14020844) | 1.1362531835109244534257136 | 25 |
| 7/5 | 9 | (1.14580544, 1.15035405) | 1.1478447710191719302645015 | 25 |
| 7/5 | 11 | (1.15411935, 1.15728485) | 1.155558092986298914368201 | 24 |
| 3/2 | 3 | (1.08291572, 1.11132741) | 1.0931427622213403909247511 | 25 |
| 3/2 | 5 | (1.13075500, 1.14467201) | 1.1364324308793314399876475 | 25 |
| 3/2 | 7 | (1.15506752, 1.16310251) | 1.158484976917198729510614 | 24 |
| 3/2 | 9 | (1.16948703, 1.17467587) | 1.17174049919356471228534061 | 26 |
| 5/3 | 3 | (1.10102051, 1.13475637) | 1.1128161486280118546600385 | 25 |
| 5/3 | 5 | (1.15767078, 1.17403517) | 1.1640933290415680794411181 | 25 |
| 5/3 | 7 | (1.18624360, 1.19567768) | 1.1900883879303196600348452 | 25 |
| 5/3 | 9 | (1.20317673, 1.20927602) | 1.2057093594892715478905615 | 25 |
| 5/3 | 11 | (1.21433156, 1.21858880) | 1.2161192272923918587085216 | 25 |
| 2 | 3 | (1.12958482, 1.17138821) | 1.1435173461805835495906794 | 25 |
| 2 | 5 | (1.19958618, 1.21967738) | 1.2070010729187119353341133 ‡ | 25 |
| 2 | 7 | (1.23466378, 1.24625554) | 1.2390819427903212340405035 | 25 |
| 2 | 9 | (1.25548407, 1.26300436) | 1.2583960465897039411589557 ‡ | 25 |
| 2 | 11 | (1.26925093, 1.27452293) | 1.2713117055438134018383300 ‡ | 25 |
| 3 | 3 | (1.18195816, 1.23779607) | 1.1988767862668778666567262 | 25 |
| 3 | 5 | (1.27521135, 1.30184475) | 1.2839461804682259953242442 | 25 |
| 3 | 7 | (1.32173728, 1.33715891) | 1.3269132161604204848660518 | 25 |
| 3 | 9 | (1.34946933, 1.35952915) | 1.35288269400111652071430831 ‡ | 26 |
| 5 | 3 | (1.22948716, 1.29739410) | 1.2481585826274308156717772 | 25 |
| 5 | 5 | (1.34270828, 1.37492643) | 1.3520880860465706776257499 | 25 |
| 5 | 7 | (1.39898342, 1.41763240) | 1.404486843017764474750591 | 24 |
| 5 | 9 | (1.43251794, 1.44467998) | 1.43612657905423192880394694 | 26 |

‡ With A at dps 32 (step tolerance 10⁻²⁸), B fell outside A's bracket widened by that tolerance at γ = 3, n = 9 (by
5.78e-28), γ = 2, n = 9 (by 4.34e-28), γ = 2, n = 11 (by 2.6e-27), γ = 6/5, n = 11 (by 1.97e-27). These entries are
from the pair A′ at dps 36 and B′ at dps 44 (`--strong`), where B′ lies inside A′. The dps 40 bracket B of the first
pair overlaps B′ in all four (midpoints differ by 0.8×10⁻³³ to 3.3×10⁻³³) and also lies inside A′. At γ = 2, n = 5
the first pair's B lay 1.66×10⁻³⁰ above A, inside the widened bracket but not inside A, so that entry is from the
stronger pair as well.

The same at γ = 7/5 for even n, where claim 1 fails (below), so these are right-branch switches only:

| γ | n | (r_n, r_{n+1}) | right-branch switch | digits |
|---|---|---|---|---|
| 7/5 | 2 | (1.03421079, 1.07037437) | 1.0445449284417083749762676 | 25 |
| 7/5 | 4 | (1.09497496, 1.11190008) | 1.1017587384608973893968107 | 25 |
| 7/5 | 6 | (1.12406443, 1.13316681) | 1.1279828160305540101553287 | 25 |
| 7/5 | 8 | (1.14020844, 1.14580544) | 1.142693529857956765300168 | 24 |

**The reach of the table.** Each entry is the first D_W to D_Z switch on a grid of 12 points of the interval,
bisected; a second pair of switches between grid points would be missed, and no enclosure is given (a certified
enclosure is the next step). The map's claims are checked on a grid of points, not for every r. Odd n = 3 to 9 are
tabulated at 9 values of γ (11/10 to 5), and n = 11 at γ = 6/5, 7/5, 5/3 and 2.

**The map** (numerical evidence). One cell is one (γ, n). P: the left branch tends to P_∞ at all 13 grid points (claim
1); Z (W): it meets D_Z (D_W) first at all of them; x: mixed. A `!` would mark a failure of claim 2 or 3, and none
occurs.

| γ | n = 2 | n = 3 | n = 4 | n = 5 | n = 6 | n = 7 | n = 8 | n = 9 | n = 10 | n = 11 |
|---|---|---|---|---|---|---|---|---|---|---|
| 11/10 | x | P | Z | P | Z | P | Z | P | Z | P |
| 6/5 | x | P | Z | P | Z | P | Z | P | Z | P |
| 4/3 | x | P | Z | P | Z | P | Z | P | Z | P |
| 7/5 | x | P | Z | P | Z | P | Z | P | Z | P |
| 3/2 | x | P | Z | P | Z | P | Z | P | Z | P |
| 5/3 | x | P | Z | P | Z | P | Z | P | Z | P |
| 2 | x | P | Z | P | Z | P | Z | P | Z | P |
| 3 | x | P | Z | P | Z | P | Z | P | Z | P |
| 5 | x | P | Z | P | Z | P | Z | P | Z | P |

In all 90 cells claims 2 and 3 hold at every ε tried, for both parities. Claim 1 holds at all 13 grid points in 45 of
45 odd-n cells (n = 3, 5, …, 11) and in 0 of 45 even-n cells. For even n ≥ 4 the left branch meets D_Z first at every
grid point. For n = 2 it meets D_W at the first one or two points and D_Z after. So in these runs the parity enters
through claim 1 alone. The right branch also switches from D_W to D_Z in the even intervals tried (second table
above), but there the left branch does not reach P_∞.

**Reproduce** (from `solver/harmony/implosion`; raw output in the raw-data repository, folders `AC20-sprite4/` and
`AC20-mac/`, the stronger pair at γ = 2, n = 5):

- `nice -n 10 python3 -I implosion_table.py check` prints PLANTED PASS in a second; with `--mutate=alpha` it exits 1.
- `nice -n 10 python3 -I implosion_table.py table --gammas 7/5 --ns 3 --out /tmp/t.jsonl` takes 5 minutes and prints
  quoted 1.0794043933145569197958924.
- `nice -n 10 python3 -I implosion_table.py map --gammas 7/5 --ns 3,4 --out /tmp/m.jsonl` takes 20 seconds; `report
  --out /tmp/t.jsonl --out /tmp/m.jsonl` prints the tables.
- With the raw-data repository cloned beside the checkout, `R=../../../../choptuik-large-d-raw; python3 -I
  implosion_table.py report --out $R/AC20-sprite4/table.jsonl --out $R/AC20-sprite4/table_extra.jsonl --out
  $R/AC20-sprite4/table_strong.jsonl --out $R/AC20-mac/strong_2_5.jsonl --out $R/AC20-sprite4/map.jsonl --csv
  data/implosion_rn.csv` rebuilds both tables and the CSV and prints `table entries 40, OK 40`.

### Radial unstable modes of r⁽³⁾ and r⁽⁵⁾ at γ = 7/5

Perturb the profile by e^{λs} f(ξ), s = −log(−t), in the similarity variable ξ = x/(−t)^q with q = 1/r (so λ = 1 is
the time translation). An eigenvalue is a λ for which the solution regular at the centre is smooth through the sonic
point ξ_s = 1. In the Riemann variables U ± Σ the linear system has one sonic point, where q ξ + U − αΣ vanishes; there
the other solution behaves like (ξ_s − ξ)^κ(λ), κ(λ) = κ(0) − λ/b′, and κ(0) equals the saddle ratio k(r) of
`shoot_mp.py` to 4.5×10⁻⁴⁰. `euler_radial_E.py` builds E(λ), the Wronskian of the centre-regular solution and the
smooth sonic solution normalized by 1/Γ(−κ(λ)), which makes E entire. `euler_radial_derive.py` checks the equations in
sympy against the Euler equations, with three mutations that fail; `euler_radial_checks.py` checks the profile, the
exact modes and the counts. Raw output is in the raw-data folder `AC75-sprite3/`. Radial sector (ℓ = 0) only;
numerical evidence.

- **Exact modes.** The time translation λ = 1 and the rescaling λ = 0 are zeros of E to 2.5×10⁻²⁴ of its size, the
  floor set by the 25-digit r⁽³⁾ (the zeros move by −3.8 and −3.5 per unit of r). Three mutations of the operator (a
  coupling scaled by 1.05, q − 1 shifted by 0.01, a sign flipped) move both zeros, and the planted counts about them
  drop from 1 to 0.
- **Counts.** The winding of E on the boxes 0.02 < Re λ < 6, |Im λ| < 6 and 0.1 < Re λ < 10, |Im λ| < 10, at two
  resolutions (K = 60 and 80 orders, match points 0.5 and 0.6, 240 and 300 bits), each at two sample spacings:

  | profile | count | zeros with Re λ > 0 | other real zeros |
  |---|---|---|---|
  | r⁽³⁾ | 2 | 1, 0.7271690447665714680 | 0, −0.2768154630788 |
  | r⁽⁵⁾ | 4 | 1, 0.8694101370163740, 0.6720240342738997, 0.4560279661217915 | 0, −0.19946, −0.38832, −0.58115 |

  So r⁽³⁾ has one radial unstable mode besides the time translation and r⁽⁵⁾ has three. All zeros found are real, and
  a box to |Im λ| = 14 also counts 2 for r⁽³⁾. Zeros beyond these boxes are not excluded.
- **Cross-checks.** A Chebyshev collocation eigenvalue solve that shares only the profile (`euler_radial_colloc.py`)
  gives 1 and 0.72717 for r⁽³⁾ to 7 digits. Solving for r so that the centre-regular profile reaches the smooth sonic
  point gives r⁽³⁾ = 1.07940439331455691979589243735 at both resolutions, inside the 25-digit bracket of
  `data/implosion_rn.csv`. The NLW winding code (`solver/harmony/nlw/nlw_checks.py check`) reproduces the proved count
  of cubic NLW at d = 7 first.
- **A certified connection at r ≈ 1.0794, conditional.** `solver/proof/implosion_r_enclose.py` (python-flint 0.9.0 /
  FLINT 3.6.0 balls, 1024 bits) proves that some r in an interval of width 5.5×10⁻⁵⁹ has a connection from the sonic
  point's analytic slow branch to the saddle at infinity. The interval rounds to the table's 25 digits. It uses two
  analytic invariant curves, each a polynomial plus a tail fixed by a contraction, and a Krawczyk test with a bounded
  perturbation.
  - The code was reviewed independently. The review found no error in the result, but bounds whose mistakes would have
    gone unseen. The fixes make `enclose` itself check each bound: the eigenvalue order at both ends, the contraction's
    radius, a series of twice the length against the tail bound and the remainder bound, a planted Krawczyk zero, and
    the Jacobian against differences. Every mutation the review found silent or passing with a wrong interval now
    fails `enclose`, or leaves a still-valid interval. A second review read the fixes and found no error.
  - The interval is unchanged by the fixes, bit for bit, and the Mac and the sprite give the same output file.
  - Certified given the model as coded, the equations' closed forms and the ball arithmetic (assumptions A4–A6 in the
    file); the continuity of the matching function (A2) is argued there. That the connection is the selected r⁽³⁾ is
    conditional on two open assumptions: that r⁽³⁾ is this connection (shoot_mp's classification switches across it at
    ±10⁻³²) and that the scan's interval holds one switch.
- **Against Biasi.** Biasi (CNSNS 103 (2021) 106014, arXiv:2104.05728v2, Table 1) lists for d = 3, ℓ = 2/(γ − 1) = 5
  the smooth solution r₂ = 1.079404 (±3×10⁻⁶) and its first unstable smooth mode Ω₁ = 0.78491 (±10⁻⁵). His time is
  (T − t) = T e^(−rτ), so Ω = rλ: r⁽³⁾ · 0.7271690448 = 0.784909, inside his error. His r₂ is r⁽³⁾ here (the same
  value); his index runs one below. He states that r_n has at least n − 1 unstable smooth modes for d ≥ 3, so at least
  1 for r⁽³⁾ and 3 for r⁽⁵⁾, which the counts meet. He gives no Ω_j beyond Ω₁ as numbers and treats radial
  perturbations only.
- **Not done.** A far-field condition beyond the leading exponent, which both solutions share. The non-radial sectors
  are in the next section.

`euler_radial_tables.py counts` and `roots` write `data/implosion_radial_counts.csv` and
`data/implosion_radial_roots_n3.csv`, `_n5.csv`.

### Non-radial unstable modes of r⁽³⁾ and r⁽⁵⁾ at γ = 7/5

Perturbations e^{λs} Y_ℓ of angular number ℓ ≥ 1 split into the sound-speed part, the velocity's radial part, its
gradient part and its curl (axial) part. The axial part decouples and obeys one first-order equation along the flow
lines, which has no singular point besides the centre. It is smooth at the centre only for
λ = q − 1 − v₀ − (ℓ + 2k)(q + v₀), with v₀ = (q − 1)/(3α) the centre value of U/ξ; the largest of these is −0.7548, so
there is no growing axial mode. The other three parts form a closed 3 × 3 system, not the 2 × 2 system of the radial
sector. Its determinant E_ℓ(λ) = det[V_c, V₁, V₂]/Γ(−κ(λ)) pairs the centre-regular solution with the two smooth
solutions at the sonic point, and the 1/Γ factor makes it entire as in the radial case. `euler_nonradial_derive.py`
checks the equations in sympy for symbolic ℓ, and against the Cartesian vector Euler equations for ℓ = 1–4; three
mutations fail. `euler_nonradial_checks.py check` finds the two exact ℓ = 1 modes, the spatial translation λ = q and
the Galilean boost λ = q − 1, as zeros of E₁ to 4×10⁻²⁵ and 7×10⁻²⁵, the floor of the 25-digit r⁽³⁾. Three mutations
move both zeros and drop the planted counts from 1 to 0. Two float64 integrations of the original variables reproduce
the solutions to 2×10⁻¹² from the series starts. Raw output is in the raw-data folders `AC75b-sprite3/` and
`AC75c-sprite3/`; numerical evidence.

The winding of E_ℓ counts its zeros with 0.003 < Re λ < 6. The boxes reach |Im λ| = 6 for every ℓ; for ℓ = 1, 3 and 6
they were widened to |Im λ| = 40, and the counts did not change. They were run at both resolutions of the radial
counts for ℓ ≤ 6 and for ℓ = 7, 12, 16, 24 and 40, and at the first only for the other ℓ:

| ℓ | count | zeros with Re λ > 0 |
|---|---|---|
| 1 | 2 | the translation q = 0.9264368444, and 0.7188230980035892 |
| 2 | 2 | 0.6807988612912 ± 0.1191924154258i |
| 3 | 2 | 0.5238566331571 ± 0.2269374326244i |
| 4 | 2 | 0.3588567674427 ± 0.3176724277613i |
| 5 | 2 | 0.1892637576097 ± 0.4040532267821i |
| 6 | 2 | 0.0170877703225 ± 0.4890842728330i |
| 7–64 | 0 | |

The ± here joins a complex-conjugate pair; it is not an error. The pair moves left as ℓ grows, to −0.1565 and −0.3310
in real part at ℓ = 7 and 8. ℓ = 1 has one unstable mode besides the translation, and ℓ = 2–6 one complex pair each.
The real-axis scan missed the pairs, which have no sign change there: only the count found them. Counted with the
2ℓ + 1 copies of each ℓ, that makes 94 unstable directions besides the time translation and the three spatial
translations, an arithmetic sum over the sampled ℓ.

`euler_nonradial_pair.py` follows the pair of ℓ = 2–8 by secant to ℓ = 64 (`data/implosion_nonradial_pair_l.csv`, two
resolutions agreeing to 22 digits up to ℓ = 28 and to 10⁻¹² up to ℓ = 57). Its real part falls at every step and
becomes linear in ℓ: Re λ_ℓ = −0.1765 ℓ + 1.09 + O(1/ℓ) and Im λ_ℓ = 0.0842 ℓ − 0.014 + O(1/ℓ), crossing zero between
ℓ = 6 and 7. The slopes are Richardson extrapolations of the steps, with a spread over fit choices of 3×10⁻⁵. Boxes
reaching further left hold more pairs at large ℓ, all stable: one more at ℓ = 24 and three more at ℓ = 40, none with
Re λ > −0.5.

**r⁽⁵⁾.** The same code with the profile r⁽⁵⁾ (`--n 5`) finds no growing axial mode: the largest smooth axial rate is
−0.651. The counts of the 3 × 3 system in the same boxes, with |Im λ| up to 14 for ℓ = 1, 3 and 6, are:

| ℓ | count | zeros with Re λ > 0 |
|---|---|---|
| 1 | 4 | the translation q = 0.8952570161; 0.4534314921, 0.6640299909, 0.8482466923 |
| 2 | 4 | 0.4665299172, 0.7138945117; 0.6166508811 ± 0.1474382805i |
| 3 | 4 | 0.4478731984, 0.5459489687; 0.4513852672 ± 0.3293465145i |
| 4 | 4 | 0.2967134642 ± 0.4812954028i; 0.3708248681 ± 0.0829365914i |
| 5 | 4 | 0.1383981293 ± 0.6225192781i; 0.2338239479 ± 0.1318691572i |
| 6 | 2 | 0.0904561513 ± 0.1722345812i |
| 7–40 | 0 | |

The two pairs of ℓ = 4 and 5 cross Re λ = 0 between ℓ = 5 and 6 and between 6 and 7, and then fall linearly to ℓ = 24.
The zeros were located on a grid of windings and match the counts. The translation λ = q and the boost λ = q − 1
are zeros of E₁ at the floor of the 25-digit r⁽⁵⁾ (zero tests 1.8×10⁻²⁵ and 1.3×10⁻²⁶). With the four radial zeros,
the 2ℓ + 1 copies make 170 unstable directions of r⁽⁵⁾, of which four are the time and space translations, again an
arithmetic sum over the sampled ℓ. The counts of both profiles are in `data/implosion_nonradial_counts_r3r5.csv`
(`euler_nonradial_counts_csv.py`).

**A second implementation.** `nr2/` solves the same problem with nothing of `euler_nonradial_*.py`. It has its own
sympy derivation from the Euler equations in spherical coordinates, checked symbolically on the exact translation
λ = q and boost λ = q − 1 at ℓ = 1, and its own profile integration from the sonic point. It discretizes by Chebyshev
collocation with the sonic point on an interior node, keeps the eigenvalues that agree over six resolutions and
domains, and polishes each by Newton's method in 192-bit arb. It shares with the first code the values of r⁽ⁿ⁾, the
sonic-point series (`shoot_mp.manifold`) and the choice of variables. For ℓ = 1 to 10 it finds 12 eigenvalues with
Re λ > 0 for r⁽³⁾ and 22 for r⁽⁵⁾ (conjugates and the translation counted), the same counts per ℓ as the windings, and
the values agree to 12 to 17 digits (`nr2/nr2_csv.py` writes `data/implosion_nonradial_nr2.csv` and exits 1 at a
difference of 10⁻⁸). Its converged spectra hold no eigenvalue with Re λ > 0 and |Im λ| between 0.63 and 50. On the
radial code's domain, which ends at the sonic point, collocation gives spurious unstable eigenvalues at ℓ ≥ 1 that move
with the resolution (for r⁽⁵⁾ none at N = 201, dozens at N = 351 and 401); with the sonic point inside the domain
none appear up to N = 401.

**The ℓ = 1 branch at L = 0.** With L = ℓ(ℓ + 1) as a real parameter, the ℓ = 1 zero 0.7188 of r⁽³⁾ continues to
2q − 1 = 0.852874 at L = 0 (q = 1/r; to 4×10⁻³⁷ at N′ = 201), not to the radial 0.7272. At L = 0 the polar system is
block triangular. Its spectrum is the radial spectrum plus the tangential eigenvalues 2q − 1 − 2j(q + v₀) (0.85287,
−0.75479, −2.36245, …), whose centre exponent is −1 + 2j.

- **Two branches.** The ℓ = 1 zero lies on the branch that leaves the tangential j = 0 eigenvalue. The radial 0.7272
  lies on another branch, which reaches the boost q − 1 at ℓ = 1.
- **Both are simple real branches.** The nearest other converged eigenvalue stays 0.124 and 0.070 away. First-order
  perturbation theory at L = 0 gives their slopes to 2×10⁻⁶ and 2×10⁻⁷.
- **Two codes agree.** nr2's collocation (`nr2/lpath.py`, polished in arb at N′ = 151 and 201, which agree to 9×10⁻¹³
  on A and 1.2×10⁻¹¹ on B) and the first code's E at real L agree along both paths to 5×10⁻¹⁴ and 9×10⁻¹³. A Mac rerun
  of the N′ = 151 paths agrees with the first run to 6×10⁻²² (tables `data/implosion_lpath_A.csv` and
  `implosion_lpath_B.csv`, from `lpath_tables.py`; raw `AC75e-sprite3`).
- **A trap.** A tracker that follows the collocation spectrum by eigenvector overlap changes at L = 0.31 to a spurious
  eigenvalue that moves with the resolution, and it ends at 0.9516.
- **Limits.** The earlier reading 0.8528 was the value at L ≈ 10⁻⁴. The same 2q − 1 holds at L = 0 for r⁽⁵⁾, whose
  path was not followed. A non-integer ℓ is a device for the continuation, with no physical meaning between integers.
  Numerical evidence.

The counts for ℓ = 17–64 of r⁽³⁾ (with 20, 24, 32 and 40 from the runs above) and ℓ = 17–40 of r⁽⁵⁾ come from 204
boxes: [0.003, 6] × [−6, 6] at both resolutions (K 60 and 80, ξₘ 0.5 and 0.6) and [0.003, 6] × [−14, 14] at the first.
Every count is 0, every winding is 0 to the 9 decimals stored, the largest phase step is 0.60, and the 68 pairs of
resolutions agree (`data/implosion_nonradial_counts_l17_64.csv`, from `euler_nonradial_tables.py` on raw
`AC75d-dh370/counts`). Numerical evidence.

Not established: ℓ > 64 for r⁽³⁾ and ℓ > 40 for r⁽⁵⁾, which rest on the pair's smooth trajectory; zeros beyond the
boxes for ℓ > 10, in particular for r⁽⁵⁾ past |Im λ| = 14, where two settings of E disagree completely at |Im λ| = 40
(cause not found); zeros with 0 < Re λ < 0.003; the far-field condition, as in the radial case; and solutions of
finite regularity, which exist in the strip 0 < Re λ < q − 1 − v₀ (0.049 for r⁽³⁾, 0.070 for r⁽⁵⁾). Past ℓ = 10 the
windings, the locator and the pair following share E_ℓ, with no second implementation. The counts are in
`data/implosion_nonradial_counts.csv` (`euler_nonradial_tables.py`), and the roots, axial eigenvalues and resonances in
`data/implosion_nonradial_numbers.csv`.

## Cubic NLW: unstable modes of the self-similar blowup at d = 5–12 and as d → ∞

The cubic wave equation (∂ₜ² − Δ)u = u³ in d ≥ 5 space dimensions has an explicit self-similar blowup,
u* = U(|x|/(T − t))/(T − t) with U(ρ) = 2√(2(d − 1)(d − 4))/(d − 4 + 3ρ²). Glogić and Schörkhuber prove its spectrum at
d = 7 only (Adv. Math. 390 (2021) 107930, arXiv:1810.07681, Props. 4.1, 4.2 and 5.3). In Re λ ≥ 0 its eigenvalues are:

- 0, the Lorentz boosts;
- 1, the time and space translations;
- λ* = 3, the one genuine instability.

So the blowup is stable with co-dimension one modulo symmetries. For other d, Glogić, Maliborski and Schörkhuber
computed λ*(d) to 5 digits and saw it approach 2 (Nonlinearity 33 (2020), arXiv:1905.13739); nothing is proved there.

`solver/harmony/nlw/` counts the modes of each angular momentum ℓ by the winding of a connection function E(λ). E is the
Wronskian of the Frobenius solutions at ρ = 0 and ρ = 1 of the radial (Heun) equation. It is divided by Γ(1 − s), with s
= (d − 3)/2 − λ, so that it is entire and also vanishes at the resonant eigenvalues, where a plain Wronskian misses the
ℓ = 1 modes. Its zeros in Re λ ≥ 0 are the eigenvalues. The results are numerical evidence: floating point at 40 to 110
digits, not certified (raw `AC76-sprite3`, bfe2a93cb).

- **d = 7 reproduces the proved sets.** The counts are ℓ = 0: {1, 3}, ℓ = 1: {0, 1}, and none for ℓ = 2 to 6. The four
  proved eigenfunctions match to 4×10⁻⁴¹ (`nlw_checks.py check`; `--mutate=coef` and `--mutate=sign` make it fail).
- **The same count at every other d tested.** At d = 5, 6 and 8 to 12 (ℓ ≤ 5), d = 20 (ℓ ≤ 2) and d = 50 (ℓ ≤ 1), the
  counts in Re λ > 0.02 are ℓ = 0: 2, ℓ = 1: 1, and none above, at two contours and two resolutions. With the d space
  translations that is d + 2 modes: one genuine instability besides the symmetry modes. The boxes reach |λ| ≈ 42.
- **λ*(d) is real.** At d = 5 to 12 it is 4.3721349686, 3.3952423458, 3, 2.7819974065, 2.6429561127, 2.5462774203,
  2.4750549950 and 2.4203579806. These match the published 5 digits at d = 5–9 (read through a summary of the paper,
  *unverified* against its PDF) and an independent float64 Chebyshev collocation (`nlw_cheb.py`) to 1e-7 at d ≤ 9.
- **The collocation spectrum misleads from d = 10 up.** It shows complex "unstable" eigenvalues whose number grows with
  its resolution (4, 7 and 12 at d = 12 for 60, 90 and 130 points), while E has no zeros there. They are artifacts, so a
  collocation spectrum is not a mode count for this problem.
- **λ*(d) → 2.** From 14 values at d = 20 to 400, λ*(d) = 2 + 3.6771153076/d + 11.74131595/d² + …; the limit is 2 to
  within 1.1×10⁻¹⁴ over fits with 10 to 12 terms (a spread over fit choices). The same fit recovers a planted limit to
  5×10⁻¹¹ (`nlw_largeD.py planted`).

Why the limit is 2 is inferred, not proved. In y = |x|²/d the radial Laplacian is 2∂_y + (4y/d)∂_y², so at d = ∞ the
equation becomes u_tt − 2u_y = u³, whose profile is the limit of U. That equation is invariant under translation in y.
Since y scales as (T − t)², the translation has weight 2, and ∂_y u* grows as e^{2τ}. Its profile, (1 + 3ρ²/d)⁻² ≈ 1 −
6ρ²/d, is what the computed eigenfunction approaches (d·(f*/f*(0) − 1) = −5.99 at ρ = 1, d = 400). `nlw_dinf_check.py`
checks the limit equation, its profile and the weight symbolically (`--mutate=weight` fails). The weight 2 belongs to
no symmetry of the finite-d equation, whose symmetries have weights 0 and 1. The two problems live in different
regions (ρ ≤ 1 against ρ² ~ d). The series below links them by an argument, not a proof: at order 0 the eigenvalue of
the ρ ≤ 1 problem is selected by analyticity at y = 0, and that condition also selects the translation mode of the
limit equation.

**The 1/d series, derived.** With y = ρ²/d and ε = 1/d, the ℓ = 0 eigenvalue problem is, exactly (sympy residual 0),
4y(ε − y)g″ + (2 − (4λ + 10)y)g′ − [(λ + 1)(λ + 2) − V]g = 0, with V = 24(1 − ε)(1 − 4ε)/(1 + 3y − 4ε)².

- **Order 0.** g₀ = (1 + 3y)⁻² solves it at λ₀ = 2, and g₀ is U² up to a constant, the y-translation mode. y = 0 is an
  irregular singular point of the order-0 operator. Its power-series solution diverges like Γ(n + λ + 1/2)·2ⁿ unless a
  Stokes constant S₀(λ) vanishes, so the eigenvalues at d = ∞ are the zeros of S₀. On [−5, 6] they are 2, 1 (the time
  translation), −0.55593, −2.13344 and −3.76974. The negative ones agree with the d = ∞ row of Glogić, Maliborski and
  Schörkhuber, who also give λ = 2 there (read through a text extraction, *unverified* against the PDF).
- **Order k.** Each λₖ is fixed by the same condition: gₖ must be analytic at y = 0, which is a sum over a Hankel
  loop, J[g₀Rₖ] = 0. With λ₁ changed by 10⁻⁶, the coefficients of g₁ grow like Γ(n + 5/2)·2ⁿ instead of 3ⁿ. That this
  condition gives the eigenvalue at every order is an argument, not a theorem.
- **λ₁ in closed form.** λ₁ = 11 − 3√6·e^{3/2}/(√π·erfi(√(3/2))) = 3.6771153075887936…, equal to the hierarchy's value
  to 190 digits and inside the fit's spread. No closed form of λ₂ = 11.7413159456… was found (PSLQ over stated bases).
- **Radius 1/4.** λ₀ to λ₄₀ (`data/nlw_hierarchy_lambda_k.csv`, from `nlw_hierarchy.py`) are all positive, λₖ₊₁/λₖ → 4
  and λₖ ~ C·4ᵏ/√k (numerical, k ≤ 40). So the series converges for d > 4, and near d = 4, where U degenerates, λ*(d)
  grows like (1 − 4/d)^(−1/2).
- **Against the windings.** Summed to k = 40 with a geometric tail, the series meets the stored λ*(d) to 5×10⁻⁷ at
  d = 5, 7×10⁻¹¹ at d = 6, 7×10⁻¹⁴ at d = 7 (the proved 3), 2×10⁻³³ at d = 20, and to 60 digits from d = 100 on (review
  check, raw `AC65-sprite1/mac_rerun/indep_sum.log`). The hierarchy shares only the radial equation and the profile with
  the winding code.
- **Checks.** `nlw_symbolic.py` checks the scaling, order 0, orders 1 to 3 and λ₁, and four mutations make it fail.
  `nlw_hierarchy.py planted` reproduces a planted exact series to 124 digits, and four mutations make it fail.
  `nlw_series_compare.py` fails with λ₁ × 1.01, and `nlw_tail_check.py` gives 3 at d = 7 to 4×10⁻²¹ with a fitted tail.
  A Mac rerun reproduces the λₖ table byte for byte (raw `AC65-sprite1/`).

From `solver/harmony/nlw`, `python3 -I nlw_checks.py check --fast`, `nlw_largeD.py planted` and `nlw_dinf_check.py` run
in about 4 minutes and print `ALL CHECKS PASS`, `PLANTED FIT PASS` and `ALL D=INFINITY CHECKS PASS`.
`python3 -I nlw_table.py ../../../../choptuik-large-d-raw/AC76-sprite3` writes the counts and λ*(d) to
`data/nlw_counts.csv` and `data/nlw_lambda_star.csv`, after checking that every count is the nearest integer to its
winding and the same at both contours (`--mutate=count` makes it fail).

## Yang–Mills in odd d: explicit profiles as a test of the 1/D tools

Equivariant Yang–Mills in d dimensions, φ_tt = φ_rr + (d − 3)/r φ_r + (d − 2)/r² φ(1 − φ²), has self-similar profiles
u(y), y = r/(T − t). Bizoń, Glogić and Wasserman (arXiv:2602.00345) give them in odd d as roots of explicit polynomials.
Two are in closed form: with s = ±√((d − 4)/(3(d − 2))), u±(1) = (3s − 1)(2s + 1)/(1 + s), and z± = u±(1)². Scripts:
`solver/harmony/magnetism/ym_ss.py` and `ym_largeD.py`; raw `AC19-sprite3`. Shooting values and fits are numerical
evidence; the algebra is exact (sympy).

- **The transcription in `ym_explicit_roots.py` is right.** A shooting solve gives three smooth profiles at each odd d
  = 11 to 21, at 50 and 70 digits. It uses Taylor series at y = 0 and 1 and solves for the light-cone value, without
  taking it from a polynomial. Two of the profiles match the closed form z± to about 10⁻⁷¹, and the script's formula to
  its 40 digits.
- **z± are the roots of an explicit quadratic,** q_d(z) = (d − 1)²(d − 2)²z² − 2(d − 2)(d³ − 16d² + 89d − 146)z +
  (d − 5)²(d − 10)². It reduces to the paper's printed quadratic factors at d = 9 to 15. It divides the polynomial P_m
  from our own recursion at y = 1 for every odd d = 9 to 45.
- **The exact 1/d series.** d(1 − z±) = (12 ∓ 4√3) + (−36 ± 24√3)/d + (−60 ± 34√3)/d² − 36/d³ + …, in ℚ(√3) to order 60.
  The limits 12 ∓ 4√3 are 5.0717967697… and 18.9282032303…. The nearest singularity in 1/d is a square-root branch point
  at 1/4, that is d = 4, the energy-critical dimension. The cubic wave equation's λ*(d) has the same radius of
  convergence (section "Cubic NLW").
- **Our fit machinery, blind.** `hp/dinf_budget.grid` and `hp/dd_fits_mp.fit` ran on the 496 values at odd d = 11 to
  1001 alone, with planted_dinf's noise. Without noise the degree-22 fits give c₀ to c₃ within 4×10⁻²⁷, 1.2×10⁻²³,
  1.7×10⁻²⁰ and 1.3×10⁻¹⁷ of the exact values. With noise 10⁻¹⁶ they give the limit within 1.2×10⁻¹⁵. Without noise,
  every fit used lies on one side of the exact limit, so the fits' range is no error bar there.
- **The radius estimator fails on this window.** `sing.py` needs about 30 accurate Taylor coefficients. Fits on d ≤ 1001
  give only 9 (no noise) or 5 (noise 10⁻¹⁶), and on the first 9 exact coefficients the estimator also misses 1/4. So the
  failure comes from the window, not from the fits.

## Larson–Penston to Yahil: the self-similar collapse family in γ

The Larson–Penston solution of isothermal collapse (γ = 1) continues in the polytropic index to the Yahil family, P =
Kρ^γ, for 1 ≤ γ < 4/3. Guo, Hadžić, Jang and Schrecker prove the family exists there (ARMA 246 (2022),
arXiv:2107.12056). `solver/harmony/larson_penston/yahil_*.py` traces it with the method of `lp_core.py` (arb Taylor
series, two-sided shooting at the sonic point) generalized to γ. The equations are derived in sympy from the
Euler–Poisson system and reduce to `lp_core`'s at γ = 1 (`yahil_derive.py`, whose controls show each of five mutated
coefficients). The results are numerical evidence (two precisions agreeing), not enclosures (raw `AC29-sprite4`,
c6560f3e3).

- **The isothermal end reproduces the pilot.** At γ = 1 the γ-code gives the Larson–Penston y* and ρ₀ to all 55 and 53
  digits of the pilot (`yahil_planted.py`, at 384 bits; its controls show a pressure or gravity coefficient off by
  10⁻⁶).
- **Two precisions agree along the family.** 73 points on the grid γ = 1 + m/2²⁰ up to 4/3 − γ = 2.2×10⁻⁶ were solved at
  256 bits with series order 64 and again at 384 bits with order 96. They agree to at least 53.6 digits at every point
  (`yahil_compare.py`; a shift of 10⁻²⁵ in one point makes it fail). A float64 shooting code that shares only the
  derivation (scipy, `yahil_float_check.py`) agrees to 3×10⁻⁹ at seven γ from 1.156 to 1.328.
- **The family reaches 4/3.** The continuation does not fail before 4/3; it ends at 4/3 − γ = 3.2×10⁻⁷ because the grid
  has no finer point. For γ > 4/3 the sonic relations give a negative density, so there is no sonic point.
- **The approach to 4/3 is slow.** From γ = 1 to 4/3 − γ = 2.2×10⁻⁶ the sonic point y_s rises from 2.3411 to 3.6623, the
  central density 2πGτ²ρ_c from 0.8329 to 47.12, and w_s falls from 0.4271 to 0.0502. Power-law fits through three of
  the last 16 points give y_s → 3.763 (3.762 to 3.765) and the central density → 51.3 (51.0 to 52.1), spreads over fit
  choices. They do not exclude a slower, logarithmic approach.
- **The sonic point changes type at γ ≈ 1.13341.** Below it the sonic point is a node, where many C¹ solutions pass and
  the code selects the analytic one; above it the sonic point is a saddle. The Larson–Penston slope keeps the larger
  eigenvalue throughout, so its Taylor series meets no resonance. So for γ < 1.1334 this is the analytic continuation of
  Larson–Penston, not the only C¹ solution, and the float64 check, which bisects on the sonic crossing, holds only above
  it.

`yahil_table.py` writes `solver/harmony/larson_penston/data/yahil_family.csv` (y_s, w_s, the sonic and central densities
and the sonic slope at each γ). From that folder, with the raw-data repository cloned beside the checkout,
`R=../../../../choptuik-large-d-raw/AC29-sprite4; python3 -I yahil_table.py $R/raw/A256_all.jsonl --digits 25 --csv
data/yahil_family.csv` rebuilds it, and `python3 -I yahil_compare.py $R/raw/A256_all.jsonl $R/raw/B384_all.jsonl --tol
1e-20` prints `worst difference 2.71e-54 (tolerance 1e-20) over 73 points: PASS`. y_s and the central density are not
compared with Yahil's own tables, whose normalization was not matched.

### Other regular solutions through the sonic point

`sonic_scan.py` scans the sonic point for solutions that are analytic through it and regular at the centre. For each
w_s on a grid and each real root of the sonic slope quadratic, it takes the analytic series at the sonic point, steps
inward, and measures the regularity defect d against the centre's one-parameter regular family; a regular solution has
d = 0. Sign changes of d are bisected, valleys of |d| with no sign change are followed by golden section, and resonant
sonic points (where the two slope eigenvalues are in an integer ratio) are tested for compatibility and scanned in their
free coefficient. Raw output is in the raw-data folder `AC30-sprite2/`; `data/sonic_solutions.csv` lists every solution
found (`sonic_scan.py solutions`). Numerical evidence, no enclosure.

- **γ = 1, y_s from 0.10 to 24.** Besides Larson–Penston (y_s = 2.3411172805800461983) and the homogeneous solution
  ρ = w = 1/3 (y_s = 3, at a resonant sonic point), there are five regular solutions on the other slope root:

  | member | y_s | central density 2πGτ²ρ_c | sonic point |
  |---|---|---|---|
  | A | 0.73907275734887182806 | 865.24 | saddle |
  | B | 1.10244220100349576873 | 3.79×10⁴ | node |
  | C | 0.97133395234496671031 | 6.13×10⁶ | saddle |
  | D | 1.00896690563465362491 | 6.43×10⁸ | node |
  | E | 0.99728622180014650504 | 7.65×10¹⁰ | saddle |

  A is the Hunter A of "What we can give them" (its stored y_s agrees to 5×10⁻²⁹). y_s − 1 alternates in sign and
  shrinks by a factor of about 0.3 per member, toward the sonic point y_s = 1 of the singular isothermal sphere, and the
  central density grows by 44 to 160 per member. They are presumably the Hunter family that the review names
  (REVIEW_GHMG25.md, VII A); B to E were not matched with the literature's labels. Members past E lie in a zone near y_s
  = 1 that the scan cannot classify. Regular solutions sit on saddles (A, C, E) and on nodes (B, D, Larson–Penston), so
  at γ = 1 the type of the sonic point does not decide whether one exists.
- **γ = 1.25, y_s from 1.0 to 12.1.** Larson–Penston's continuation (y_s = 2.95197370650735925718, the stored value to
  2×10⁻²⁰), a regular solution of low central density (0.00919) at y_s = 8.836280761708889719 (two-sided shooting; the
  scan's golden section is 2.3×10⁻¹⁵ away), and the homogeneous solution at y_s = 11.694888773190049392, where d has a
  double zero and no sign change. No second family appeared in this window.
- **Checks.** Larson–Penston and Hunter A are found to 7×10⁻²⁸ and 5×10⁻²⁹ of their stored values; the homogeneous
  solution is found at y_s = 3 with its free coefficient 0. A changed pressure coefficient p_S moves the homogeneous
  solution to 3√p_S, and a blind scan found it at 2.25 and 4.2 (p_S = 0.5625 and 1.96). The mutations (a slope off by
  10⁻³, p_S off by 10⁻⁶, one root only, a coarser grid, the breakdown sign set to +1) each lose a solution they must
  lose. A float64 integration outward from the centre (scipy, sharing only the equations) meets the sonic series of
  each solution to 2×10⁻¹³. The y_s at γ = 1 are bisection brackets of about 10⁻²⁸, numerical, not enclosures.

### Relativistic Hunter A and B, p = kρ

Self-similar collapse of a perfect fluid with p = kρ in general relativity. `solver/matter/fluid_css.py` writes the
spherically symmetric self-similar equations and checks them in sympy against G_μν = 8πT_μν and ∇_μT^μν = 0. Five
mutations of the equations each fail. `fluid_css_solve.py` finds a solution that is regular at the centre and analytic
through the sonic point, from series at both ends (128-bit arb), and `fluid_css_modes.py` finds its linear modes by
Chebyshev collocation. `fluid_css_det.py` counts the modes a second way, by a determinant, and
`fluid_css_comoving.py` derives the mode equations again in another gauge. Raw output is in the raw-data folders
`AC78-sprite2/`, `AC78b-sprite2/`, `AC78c-sprite2/` and `AC78d-sprite2/`; numerical evidence.

- **Evans–Coleman first.** At k = 1/3 the code gives the Evans–Coleman critical solution (Evans and Coleman, PRL 72,
  1782, 1994) and one growing mode, κ = 2.81055254883 (collocation N = 60 and 100 agree to 5×10⁻¹⁴). Koike, Hara and
  Adachi's 2.81055255 (PRL 74, 5170, 1995) agrees in all nine digits printed, and 1/κ = 0.355801922 against their β =
  0.35580192. The time translation κ = 1 comes out to 10⁻⁹.
- **Hunter A and B** exist at every k tried, 10⁻⁴ to 0.1 (18 values for A, 14 for B), in
  `solver/matter/data/fluid_css_hunterA.csv` and `fluid_css_hunterB.csv` (`fluid_css_tables.py`), to 22 digits. A sits
  on a saddle of the sonic point and B on a node. Hunter A is the Evans–Coleman solution continued down in k: from
  k = 1/3 in six steps it lands at k = 0.1 and 0.05 on the independently found Hunter A, with z_s equal to 30 digits.
- **The Newtonian limit.** Fits in k (mpmath, with a planted control) recover the Newtonian numbers as k → 0. Hunter A's
  z_s/√k tends to 0.7390727573488718281162 ± 2.0×10⁻¹⁹, against the Newtonian y_s 0.73907275734887182806 (5×10⁻²⁰
  apart), and its central density R₀ to twice the Newtonian one, to 5×10⁻¹⁵. The ± is the spread over fit choices. The
  approach is linear in k, with slope −0.388 for z_s/√k. R₀ converges much more slowly: it is 27% below its limit at
  k = 0.01. Hunter B's z_s/√k tends to its Newtonian value to 6×10⁻¹⁸.
- **Modes.** Hunter A has one growing mode besides the time translation at every k: κ = 8.74868715 at k = 0.01, so 1/κ =
  0.114303, against Maison's 0.1143 (PLB 366, 82, 1996). Hunter B has two, 47.1369 and 5.0197 at k = 0.01. As k → 0, A's
  κ tends to the Newtonian σ = 9.4636946 (to 4×10⁻⁹) and B's two to 5.48799 and 57.3887 from `larson_penston/pert.py`
  (to 1×10⁻⁵ and 2×10⁻⁵). The determinant's zeros at k = 0.001 to 0.02 give the same three limits, to 1×10⁻⁷, 3×10⁻⁷
  and 1×10⁻⁶ (`fluid_css_limit_det.py`, with a planted control). Along the Evans–Coleman branch κ falls from 5.334 at
  k = 0.1 to 1.4633 at k = 0.75 and 1.2259859493 at k = 0.888, so 1/κ = 0.815670 against Maison's 0.8157
  (`solver/matter/data/fluid_css_ec_branch.csv`).
- **Counts by a determinant.** At the sonic point the solutions analytic there form a three-dimensional family, so the
  mode condition is a bordered 5×5 determinant W(κ), built by shooting: a Frobenius series at the centre and a Taylor
  series from the sonic point. `fluid_css_count.py` counts its zeros by the argument principle on rectangles covering
  −0.3 < Re κ < 64, |Im κ| < 24, at two resolutions (`solver/matter/data/fluid_css_mode_counts.csv`). Hunter A has the
  time translation and one growing mode at k = 0.01, 0.05 and 0.1, Hunter B two growing modes, and Evans–Coleman at
  k = 1/3 one. No complex pair has Re κ > 0.02. The zeros agree between the two resolutions to 2×10⁻¹⁰ and with the
  collocation to 6×10⁻⁸ (relative). Hunter B at k = 0.1 also has a decaying real mode, κ = −0.1133138555.
- **The extra collocation eigenvalue is spurious.** None of 23 such eigenvalues (N = 80 to 200) lies within 0.1 of a
  zero of W (`fluid_css_spurious.py`, `solver/matter/data/fluid_css_spurious.csv`). A 24th, 4.969 for B at k = 0.01 and
  N = 80, is the mode 5.0197 on a coarse grid.
- **The Evans–Coleman branch past k = 0.8.** `fluid_css_ec_cont.py` follows it by pseudo-arclength in k, z_s/√k and
  ln R₀. It was lost at 0.8 because the scan aimed at z_s/√k = 1.028. The branch is at 1.02459 there, after a maximum
  of 1.024631 near k = 0.7925, and the starting values whose trajectory reaches the centre span only 5×10⁻⁴ at
  k = 0.75. At k* = 0.889624 the two real slopes at the sonic point cross, and the first pole of W from a sonic
  resonance reaches κ = 0. k* is a fit to the last points, not a bracket. The branch goes on through k* on the other
  slope and was solved to k = 0.9, with one growing mode at every k.
- **A second derivation of the mode equations.** `fluid_css_comoving.py` derives them again in the comoving gauge, where
  the fluid is at rest. Its unknowns are the areal radius, the density, U = D_tR, the Misner–Sharp mass and the lapse;
  the radial label is the rest mass inside, and t is the centre's proper time. The Einstein tensor, the stress tensor,
  the divergence, the linearization and the Chebyshev collocation are all its own (sympy). It shares only the stored
  background, which it checks against its own background equations to 10⁻⁹ or better. Its growing modes agree with the
  zeros of W to 10⁻¹¹ (relative): 2.8105525488 for Evans–Coleman, 8.7486871516 for A at k = 0.01, and 5.0197405196 and
  47.1368926396 for B. The time translation κ = 1 is again the only gauge mode. Changing one sign or factor of the
  derivation moves a growing mode by 2×10⁻³ to 46% (`fluid_css_comoving_controls.sh`, 39 runs, each with its expected
  exit).
- **Hunter B folds at k = 0.10718.** Followed up from k = 0.1 by `fluid_css_ec_cont.py`, the B branch turns back at
  k_max = 0.107176 (z_s/√k = 1.12013, R₀ = 585), turns again at k_min = 0.056038 and rises again
  (`solver/matter/data/fluid_css_b_branch.csv`). Its sonic point stays a node. The two slopes meet at k* ≈ 0.1061 on the
  way back (estimates 0.10609 to 0.10615), and there, as for Evans–Coleman, the first sonic-resonance pole of W reaches
  κ = 0. So this branch has no solution above k = 0.1072, which accounts for the failed search at k = 0.12 and 0.15. At
  k = 0.104 two B solutions coexist, with R₀ = 753 and 534. The folds and k* are estimates from the records, not
  brackets.
- **A mode crosses zero at each fold.** B's decaying mode, −0.1133 at k = 0.1, rises to −0.0184 at k = 0.1070 and is
  +0.0186 at the same k on the way back. Its κ² is linear in k, with its zero at k = 0.10718, the fold. A second real
  mode crosses zero at the second fold. The growing modes, the time translation included, number 3 up to the first
  fold, 4 between the folds (κ = 0.0812, 1, 2.128 and 9.310 at k = 0.104), and 5 past the second
  (`solver/matter/data/fluid_css_b_modes.csv`, `fluid_css_b_modes_csv.py`; one box −0.3 < Re κ < 14, |Im κ| < 7, two
  resolutions). At a fold in k the branch's tangent solves the linear problem at κ = 0, so a real mode through zero is
  expected there: the counts and the continuation agree.
- **The third leg ends on the original B branch, at the 2:1 resonance of the sonic slopes.** From k* on the way back,
  the branch leaves the sonic point along the slope λ₁, while the original B branch leaves along λ₀. Along the third
  leg the ratio λ₀/λ₁ rises to 2.
  - The first continuation stalled at k = 0.0783 because of the integrator's fixed minimum step (2×10⁻⁴), not because
    of the branch. The radius of the sonic series is about 19|ε|, with ε = 2λ₁ − λ₀, and it fell below that step. With
    a smaller minimum step the leg goes on to k = 0.0847297 (`fluid_css_b_stall.py`).
  - At ratio 2 a solution analytic along λ₁ would need a d² ln|d| term, d the distance from the sonic point. Its
    coefficient N does not vanish: it is positive along the whole leg and 0.028 at its end (derived, and checked by
    substitution into the equations, `fluid_css_b_resonance.py`). So the leg cannot pass ratio 2 as an analytic family.
  - The ratio touches 2 without crossing it: ε = −c(k₀ − k)². The leg runs into the original B branch there. Its
    z_s/√k and ln R₀ differ from that branch's by amounts linear in k₀ − k, and its state away from the sonic point
    tends to the original branch's. The two meet at k₀ = 0.0847683, z_s/√k = 1.115283, R₀ = 1695. Four estimates agree
    within 5×10⁻⁸: the touch along the leg, the zero of ε on the original branch, and the zeros of the two differences.
    These are estimates from the records, not brackets; the last record is 3.9×10⁻⁵ short of k₀.
  - So the branch from the original B through both folds closes into a loop at k₀, on the λ₁ slope from k* to k₀
    (`solver/matter/data/fluid_css_b_resonance_track.csv`, `fluid_css_b_leg3_tables.py`). The graph below shows the
    three legs and the slope ratio (`solver/matter/plot_fluid_css_b_loop.py`).
  - Along the leg the count of growing modes stays 5 at k = 0.060 to 0.078, in a box −0.3 < Re κ < 20. The largest
    mode passes κ = 14 near k = 0.063 (13.62 at k = 0.060, 14.64 at 0.078), so the earlier box misses it there. The
    determinant's accuracy check against the other resolution fails from k = 0.064 on, for a reason not found, so
    these counts are flagged. The two resolutions' zeros agree to 10⁻⁹, and the comoving collocation gives the same
    modes to 8 digits (`solver/matter/data/fluid_css_b_leg3_counts.csv`).
  - The smallest growing mode falls toward 0 at the junction: κ = 0.0428 at k = 0.064, 0.0269 at 0.078 and 0.0040 at
    0.084 (real zeros of W; the winding count fails at 0.083 and 0.084).
- **Limits.** The counts are numerical evidence: float64 determinants, sampled by the rules of notes/MODE_COUNT.md and
  checked by two resolutions. The determinant, the collocation and the comoving derivation share only the background.
  Open on the B branch: whether solutions on the λ₁ slope exist past k₀, why the determinant's accuracy check fails on
  the third leg, and whether the small mode is the zero mode of the junction. Its 128-bit records with R₀ above 1000 are
  good to about 10⁻⁸ in z_s/√k. The solutions were looked for only in windows of z_s/√k, and the series in k is assumed
  to have no k ln k term below about 0.02.

![Hunter's B branch: three legs that close into a loop at k₀, and the ratio of the sonic slopes along the third leg](../solver/matter/data/fluid_css_b_loop.svg)

## Embedded solitons: the vanishing parameters ε_n

**What ε_n is.** BGP (Baldomá–Guardia–Pelinovsky, arXiv:2412.01563) study ε² u'''' + (1 − ε²) u'' − u + u² + 2γ u³ = 0
for γ in (−1/9, 0). The origin is a saddle-center (eigenvalues ±1 and ±i/ε). A homoclinic orbit to the origin exists
exactly where the oscillation in the tail vanishes. Those values of ε are the ε_n. Their Theorem 1.1 gives ε_n =
α/(nπ) [1 + O(1/(n log n))] with α = arccosh(1/√(1 + 9γ)), so the ε_n accumulate at 0 like 1/n. Their splitting is
−4Θ/(√|γ| ε³) e^(−π/ε) (sin(α/ε) + O(1/|log ε|)). They give no value of Θ and no ε_n.

Malomed, Wagenknecht, Champneys and Pearce (arXiv:nlin/0505012) study a different system, the χ(2) normal form v'' = 2v
+ 2vw, w'' = −εw − v² (origin: eigenvalues ±√2 and ±i√ε). Their law ε_n = 3.27 n^(−6/5) (Bohr–Sommerfeld, their Eq. 37)
and their regression 6·10⁻⁵ + 2.8247 n^(−6/5) on 50 ≤ n ≤ 140 (Eq. 38) are for that system. Neither number belongs to
BGP's equation. Recomputed from their Eqs. 28–37, the Bohr–Sommerfeld constant is 3.278 (3.274 with their rounded
0.373).

**Method** (`solver/harmony/stokes/embedded_eps_n.py`; python-flint arb used as high-precision floats, so no
enclosure). The decaying solution without oscillation is the one-dimensional stable manifold of the origin, a
convergent series in s ∝ e^(−x). Start inside its radius, march back with a Taylor integrator to the k-th critical
point of u (BGP) or v (normal form), and read the second symmetry condition there (u''' = 0, or w' = 0). The roots in
ε of that value are the ε_n. The two runs per root differ in bits (BGP: π/ε/ln 2 + 220 against + 380), series length,
step size and start point. BGP's steps are capped at a few ε: a step h sums terms of size e^(h/ε), and the run without
the cap (h ≤ 0.9) agreed to 33 digits at n = 39 against 69 at n = 1. A scan for sign changes runs first, the roots are
numbered in order, and α/ε_n − nπ varies smoothly with n (no root is skipped). The inner constants of `kdv5_inner.py`
are not used: they would enter the amplitude of the splitting, not its zeros. The link between μ and Θ was not
checked.

**BGP, γ = −1/18** (α = ln(1 + √2) = 0.88137358701954302523…). Two-run agreement ≥ 69.5 digits for all 39 roots.

| n | ε_n (first 40 digits) | α/ε_n − nπ |
|---|---|---|
| 1 | 0.2169460235347149686232436369614340047214 | 0.921047 |
| 2 | 0.1287730351496009398085947169460672369903 | 0.561210 |
| 3 | 0.0897828902010004684914598985173233741363 | 0.391943 |
| 10 | 0.0279485414239251463424354679115467927430 | 0.119658 |
| 20 | 0.0140141918009234824521763764938827299550 | 0.059650 |
| 39 | 0.0071917948941028513281075592133583356070 | 0.030545 |

The prefactor of the 1/n law is n ε_n → 0.2805499(2), against α/π = 0.28054992617. The ± is the spread of the fits for
n ≥ 15 over correction families (n⁻², n⁻⁴, n⁻⁶ or n⁻¹, n⁻², n⁻³), 2·10⁻⁷. The two even-power families agree to 4·10⁻⁸,
and α/π lies inside the spread. It is not a rigorous bound. Plain power corrections fit the data only to 10⁻⁹–10⁻⁷
although the data are exact to 10⁻⁶⁹, so the correction series is not a power series in 1/n². The phase is α/ε_n = nπ
+ 4.24 ε_n + …, with no constant: for n ≥ 15 the fitted constant is between −3.5·10⁻⁵ and +1.8·10⁻⁵. At γ = −1/12 (24
roots, two-run agreement ≥ 68.9 digits) n ε_n → 0.419201(1) against α/π = 0.41920071828. BGP's O(1/(n log n)) is not
seen: the relative correction is about 0.38/n².

**χ(2) normal form** (k = 2…145, two-run agreement ≥ 55.3 digits). Here k is the index, counted from the tail, of the
critical point of v at which the even solution is centred (v has k − 1 zeros for x > 0). The main branch is the root
of smallest ε for each k, and k = 1 has none. Their text does not say whether their n is k, k − 1 or another offset.
The limit does not depend on it.

| k | ε_k (first 40 digits) | ε_k k^(6/5) | ε_k (k − 1)^(6/5) |
|---|---|---|---|
| 2 | 2.0596289035827287204032565415461180422659 | 4.7318 | 2.0596 |
| 3 | 1.0034330614873932001362722335829359320445 | 3.7500 | 2.3053 |
| 10 | 0.1861148376178069159271434358457541436409 | 2.9497 | 2.5994 |
| 50 | 0.0253587520024156919110288275631385038070 | 2.7726 | 2.7062 |
| 100 | 0.0109686943730833145847768434813932656856 | 2.7552 | 2.7222 |
| 145 | 0.0070103935558144468608846112101802147402 | 2.7503 | 2.7276 |

| quantity | value |
|---|---|
| Bohr–Sommerfeld prefactor, their Eq. 37 | 3.27 |
| their regression, Eq. 38 (n from 50 to 140) | 2.8247 (with 6·10⁻⁵) |
| our limit C of ε_n n^(6/5), corrections n^(−0.8, −1, −1.2, −1.4), k ≥ 60 | 2.7424 |
| spread over 6 correction families, 3 windows, labels k and k − 1 | 2.739 – 2.7428 |
| best exponent on a grid, same family of fits | 1.199 |
| their regression form on our values, n = k, 50 ≤ n ≤ 140 | c₀ = −8.9·10⁻⁵, C = 2.779 |
| same, n = k − 1 | c₀ = +8.3·10⁻⁵, C = 2.701 |

The exponent 6/5 is confirmed: the best p is 1.199, and p = 1.1 or 1.3 leaves residuals 100× larger. The prefactor is
2.742 ± 0.003, where the ± is the spread over correction families and windows, calibrated on a planted law (other
families miss the planted truth by up to 3·10⁻³). It is neither 3.27 (19% high) nor 2.8247 (3% high). No integer
offset of n reproduces their pair (c₀, C) on our values, and the regression constant changes sign between n = k and n
= k − 1. The sequences ε_k k^(6/5) (falling) and ε_k (k − 1)^(6/5) (rising) approach the same limit, with a leading
correction of order 1/k.

**Controls (all can fail).** `embedded_eps_n.py selftest` has residual, forced-Taylor, explicit-homoclinic and
series-against-march checks. The explicit homoclinic is the ε → 0 orbit u₀ = 3/(√(1 + 9γ) cosh x + 1). Each of four
planted bugs in the series or the integrator (two per system) makes at least one of them fail. A scipy DOP853
integrator started on the same stable-manifold series agrees with the arb marcher on the symmetry value (BGP n ≤ 3,
normal form k ≤ 6) and disagrees when γ or ε is changed by 10⁻³. The two-run agreement fails (4 digits) when the
second run has BGP's nonlinear terms scaled by 1.0001 or the normal form's ε scaled by 1.0001, and fails (0 to 11
digits) when its series is cut to 12 terms. `fit_eps_laws.py selftest` recovers planted laws (prefactor, exponent) and
refuses a wrong exponent or a wrong family.

**Reproduce** (from `solver/harmony/stokes`, 4 processes): `python3 embedded_eps_n.py selftest`;
`python3 embedded_eps_n.py bgp --gamma=-1/18 --nmax=39 --procs=4 --out=bgp.json` (6–8 min);
`python3 fit_eps_laws.py bgp bgp.json`; `python3 fit_eps_laws.py selftest`. The normal form:
`python3 embedded_eps_n.py normalscan --nmax=145 --procs=4 --dl=0.02 --emax=0.6 --emin=0.0058 --out=scan_a.json` (about
2 min), the same with `--nmax=6 --emax=3.0 --emin=0.45 --out=scan_b.json` for k = 2–4, then
`python3 embedded_eps_n.py normal --scan=scan_a.json,scan_b.json --ns=$(seq -s, 2 90) --procs=4 --out=normal_a.json` and
the same with `--ns=$(seq -s, 91 145) --out=normal_b.json` (11 and 13 min), then
`python3 fit_eps_laws.py normal normal_a.json normal_b.json`. `embedded_eps_n.py csv` on those result files writes
`data/embedded_eps_n.csv`, every ε_n with both runs; raw output is in the raw-data folder `AC24-sprite4/`.

## Corrections to our own work that this found

- **paper/math, Borel density:** the endpoint exponent is β − 2, not β − 1 (fixed, 7550f49).
- **paper/math, σ₂₂ and the tail bound:** σ₂₂ exceeds the calibrated tail bound by 2.7%, which `entire_cert_K22.log`
  already showed (recorded, 7550f49).
- **DINF_ANALYTIC §5a, the resonance bracket:** it cannot work for C(n, s) (corrected, 907e0b3).
- **DINF_ANALYTIC §5a, details:** the details are corrected with this note. They are the author order of
  arXiv:1707.03792, the γ of r₃ = 6 − 2√6 (it is 5/3), the 10,000 Taylor pairs, and that 1.079404 is r⁽³⁾(7/5).
- **Open: SIGMA.md §5.** It says λ = 3 at d = 5 has no explanation. Biernat–Bizoń–Maliborski (arXiv:1608.07707) explain
  it as the reflected gauge mode. The identity is checked symbolically in `solver/harmony/magnetism/explicit_checks.py`.
- **ECHO_ANALOGUES.md, C.2 and the shape law:** recorded there ("C.2 on flat space, and a finite limit for the
  shape"). Test C.2 cannot pass on the flat D = ∞ background (Proposition 2, LARGE_D.md), and the failed shape law also
  fits a finite limit, 1 − P1 = 0.00227 + 0.254/D on the three states with D ≥ 40; three points cannot decide.
- **Open: the ratio law.** It drifts past k ≈ 12: |κ_est| is 1.70, 1.81 and 1.93 at k = 12, 16 and 21. So 1.675 is an
  effective type at intermediate k.

## In the literature, reported, not resolved

- Bizoń–Chmaj–Tabor print f₁′(0) = 21.757413; ours ends …414.
- Lou–Shen give the Larson–Penston sonic point as about 2.33; ours, and Maeda–Harada's, give 2.3411.
- Maeda–Harada's LP Q₀ = 0.5101; ours is 0.510315.
- Hirschmann–Eardley's κ_c ≈ 0.0754; ours is 0.075733 at D = 4.
- Bizoń–Glogić–Wasserman print the cubic factor of P₅ (their (13e), arXiv v3) with 285837 z³. Our recursion gives
  265837 z³, and the d = 15 shooting puts the third profile 1.5×10⁻⁴¹ from a root of that cubic and 4.9×10⁻³ from a
  root of the printed one.
- The 2007 review's statement that Hirschmann and Eardley's DSS cycle "smoothly shrinks" with κ conflicts with
  Choptuik's solution existing at every κ.
- Malomed et al.'s accumulation prefactor 3.27 against their fitted 2.8247. Both are for the χ(2) normal form, not
  BGP's equation. Our ε_n of the normal form give 2.742 ± 0.003 (section on embedded solitons).

## Decisions for Nathan

- Which demonstrations to finish, from the cost column above.
- Whether to share any result with its authors. That is a public action and his call. Drafts on request.
