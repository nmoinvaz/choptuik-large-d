# A law for the list of echoing solutions at D = ∞ (#1326)

At D = ∞ there are many echoing solutions. Number them n = 1, 2, 3, … by their frequency ω, where Δ = 2π/ω is the echo
period. A is the size of the first harmonic at the center. This note asks which law ω and A follow, and tests an answer
by forecasts written down before the solves.

**State, 2026-12-26 11:40 UTC. No law is proved. The idea of a balance holds as far as solutions are solved, up to 100.
Both of its versions were tested at marks written before the solves, and both failed. With constants from 15 to 50 a
plain quadratic in √(n + 1) misses 100 by less than either.**

- **Solved:** 1 to 50 and every fifth from 55 to 100, with none left out up to 50 by the count of the turns of the
  phase. From 21 on the last step in M moves ω by at most 1.1×10⁻⁴ (at 65).
- **The idea of the law:** a solution is smooth only when two exponentially small disturbances cancel. The first starts
  where the center's curve is a zigzag of null lines, at s = −s₀. Their phase against each other grows by 2π from one
  solution to the next, and their sizes must be equal. This makes A² and ω² grow by about 4 and about 1.9 per solution
  for large n.
- **Two versions** differ in where the second disturbance starts: at the next zigzag (*zigzag form*) or at infinity
  (*tail form*). Each has two conditions with three fitted constants each, for the slowly changing remainder.
- **The mark at 20 was passed,** ω 7.955 ± 0.030 and A 10.029 ± 0.030, fixed at 19:21 UTC: it lies at 7.9626 and
  10.0384.
- **The marks at 30, 40 and 50** are half the distance between the two versions, both fitted to 2 to 20. The results are
  in the table below.
- **What the comparison depends on:** the way the remainder is written. The derivation does not fix it.
- **A reason for the failure, found after it:** both forms assume that the tail's own factor holds only logarithms and
  powers. A formal calculation at the first order in the size of the center gives a resonance of three waves instead.
  The factor's logarithm grows like √ω at that order and turns once per 21.8 in ω ("The tail's own factor, worked out").
  Two independent computations agree with it. At the solutions the higher orders count too. The second is derived in
  [TAIL_RESONANCES.md](TAIL_RESONANCES.md), and the terms of their series grow at the solutions up to the order 15. So
  this is a reason and not yet a law.
- **What is measured in the place of the two fitted remainders:** solves on both sides of a solution read the tail's own
  factor and the source's amplitude 𝒦 apart ("The two parts apart, next to the solutions"). At solutions 12, 16, 20 and
  28 the angle of 𝒦 is −1/4 of a turn to within 0.01 with the source taken out of the tail's side. So there the phase
  condition needs no fitted constant beyond the angle of the tail's factor. The forecast that this holds at every
  solution failed at 3 and 8. The size of 𝒦 is not explained: ln abs(𝒦) grows from 3.5 at 8 to 5.0 at 28.

![The list of solutions and the misses of the forecasts](../solver/inner_conv/data/ladder_law.svg)

The commands below run from the repository's root. OUT stands for a folder of states, unpacked from the archives of
`I1326-law-mm5` (solutions 1 to 17) and `I1326-law2-mm5` (from 18 on) in the raw-data repository.

## The two forms

S = ω²s is the scaled time, 2πC(S) the length of one period of the center's curve, C∞ = C(∞), L₂ = ⟨F²⟩/2 with F = dφ/d
ln|t| on the center. k is the curve's shape number, taken from L₂/ω², and ℓ = ln(2ω/artanh k). The derivation below
explains each term.

**Zigzag form** (`ladder_law.py`, 18:51 UTC). Φ is the action between the zigzags at S = −S₀ and S₁ = −S₀ + iπ/(2B), on
a path above S = 0:

```math
\Phi=-\omega^2\!\int_{-S_0}^{S_1}\!\frac{C^2}{4S^2}\,dS,\qquad
\mathrm{Re}\,\Phi-\omega(\pi-\arg s_1)=p,\qquad
\mathrm{Im}\,\Phi-\omega\ln\Bigl|\frac{s_1}{s_0}\Bigr|=2\pi n+q.
```

p and q are the remainders, each c₀ + c₁ ln ω + c₂ ln|s₁/s₀|.

**Tail form** (`ladder_law_tail.py`, 19:40 UTC, a new hypothesis made after solutions up to 14 had been seen). E(k) is
the action from −S₀ to infinity:

```math
L_2+\frac1\pi\Bigl[\arg\Gamma(1+i\omega)+\omega\ln\frac{2\,\mathrm{artanh}\,k}{\omega^2}\Bigr]-\frac12=2n+p,\qquad
\omega^2\,\mathrm{Re}\,E(k)+\frac{\pi\omega}{2}=q,
```

with p and q quadratic in ℓ.

| limit for n → ∞, nothing fitted | zigzag form | tail form |
|---|---|---|
| shape number k | 0.02726 | 0.02752 |
| step of ω² | 1.932 | 1.895 |
| step of A² | 4.008 | 3.915 |
| step of ⟨F²⟩/2 | 2.048 | 2 |

The approach is slow: from 15 to 16 ω² still grows by 2.40. **The rivals** carry no idea at all: A² and ω² as quadratics
(six constants) or cubics (eight) in √(n + 1).

## The verdict

**Both forms failed, and a plain fit does better.** Quadratics in √(n + 1), fitted to the solutions 15 to 50 with six
constants and no idea behind them, miss solution 100 by less than either form does, in ω and in A taken together. All
forecasts come close in the echo period, the number a reader looks at first, because it changes slowly with n:

| n | Δ solved | zigzag form | tail form | plain quadratics |
|---|---|---|---|---|
| 75 | 0.462308 | 0.462259 (−0.010%) | 0.461994 (−0.068%) | 0.462343 (+0.008%) |
| 100 | 0.407594 | 0.407495 (−0.024%) | 0.407126 (−0.115%) | 0.407674 (+0.020%) |

The marks were written before the solves: half the distance between the two forms, 30 to 50 from fits to 2 to 20, and 75
and 100 from fits to 15 to 50 with the remainder in ln k. Each number is the forecast minus the solved value
(`ladder_law_tail.py verdict`, `data/ladder_law_verdict.csv`). All forecasts here have six fitted constants.

| n | fitted to | zigzag form: ω | A | tail form: ω | A | plain quadratics: ω | A | mark: ω | A |
|---|---|---|---|---|---|---|---|---|---|
| 30 | 2 to 20 | +0.0018 | −0.0038 | +0.0092 | +0.0028 | +0.0058 | −0.0108 | 0.0037 | 0.0033 |
| 40 | 2 to 20 | +0.0042 | −0.0064 | +0.0167 | +0.0042 | +0.0114 | −0.0221 | 0.0062 | 0.0053 |
| 50 | 2 to 20 | +0.0069 | −0.0085 | +0.0236 | +0.0048 | +0.0171 | −0.0340 | 0.0083 | 0.0067 |
| 75 | 15 to 50 | +0.0014 | −0.0043 | +0.0092 | +0.0010 | −0.0010 | −0.0011 | 0.0039 | 0.0027 |
| 100 | 15 to 50 | +0.0037 | −0.0076 | +0.0177 | +0.0005 | −0.0030 | −0.0027 | 0.0070 | 0.0040 |

- **No form passes at any mark.** The zigzag form is inside the mark in ω only and the tail form in A only, five times
  out of five. A form had to pass at 75 and at 100 to be confirmed, so both have failed.
- **Where the forms do better:** with constants from 2 to 20, carried to 30, 40 and 50, they beat the quadratics in A,
  and the zigzag form in ω too.
- **What stands** is the balance of two sources, a formal argument, with its limits for n → ∞: steps of about 1.9 in ω²
  and about 4 in A². The solved steps are still above them and fall: 2.191 and 4.357 between 45 and 50, 2.137 and 4.286
  between 70 and 75, 2.105 and 4.245 between 95 and 100 per solution.
- **What is missing** is the amplitude of the source at −s₀. Both forms replace it by a fitted remainder, and that
  remainder does the work between 50 and 100. No further form is fitted here.

## The solutions 1 to 11

`data/ladder_law_solutions.csv`, made by `python3 solver/inner_conv/ladder_climb.py solutions OUT1 OUT2` (*numerical
evidence*). M is the number of harmonics, J the power at which the series is cut, a the scale of its variable. 1 to 5
were solved at M = 17, 21, 25, 33, 41 and 49, the others at 25, 33 and 41. **No row rests on one M.**

| n | Δ | A | M | J | a | last step in M | J + 30 | residual | verdict |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1.643893745125357513722869 | 2.719205 | 17–49 | 70 | 0.0744 | 1.0×10⁻³⁵ | 0 | 6.6×10⁻¹⁵ | good |
| 2 | 1.496022781007737448646148 | 3.668511 | 17–49 | 70 | 0.0473 | 1.1×10⁻²⁷ | −2.6×10⁻³¹ | 6.0×10⁻¹⁵ | good |
| 3 | 1.3852986176814631453 | 4.365165 | 17–49 | 70 | 0.0355 | −7.7×10⁻²² | 3.6×10⁻²² | 1.5×10⁻¹⁴ | good |
| 4 | 1.2986142107235 | 4.939748 | 17–49 | 70 | 0.0287 | −1.5×10⁻¹⁸ | 3.2×10⁻¹⁵ | 2.0×10⁻¹⁴ | good |
| 5 | 1.228212336369 | 5.439356 | 17–49 | 80 | 0.0242 | 2.7×10⁻¹⁶ | 5.6×10⁻¹⁵ | 1.6×10⁻¹⁴ | good |
| 6 | 1.169417644 | 5.887071 | 25–41 | 90 | 0.0210 | −2.6×10⁻¹⁰ | −1.3×10⁻¹⁴ | 1.8×10⁻¹⁴ | good |
| 7 | 1.11925190 | 6.296178 | 25–41 | 98 | 0.0186 | 1.0×10⁻⁹ | −1.3×10⁻¹³ | 2.5×10⁻¹⁴ | good |
| 8 | 1.0757192 | 6.675133 | 25–41 | 90 | 0.0205 | 2.5×10⁻⁸ | −2.1×10⁻¹¹ | 7.3×10⁻¹⁴ | good |
| 9 | 1.0374245 | 7.029710 | 25–41 | 97 | 0.0187 | −4.6×10⁻⁸ | −9.3×10⁻¹² | 3.7×10⁻¹⁴ | good |
| 10 | 1.003357 | 7.364050 | 25–41 | 104 | 0.0171 | −3.5×10⁻⁷ | 3.1×10⁻¹⁰ | 6.0×10⁻¹⁴ | good |
| 11 | 0.972766 | 7.681246 | 25–41 | 110 | 0.0158 | −8.6×10⁻⁸ | 3.1×10⁻⁹ | 5.5×10⁻¹⁴ | good |

- *Last step in M* is the change of Δ from the last but one M to the last. *J + 30* is the change when 30 powers are
  added, at the same M for 1 to 5 and at M 25 for 6 to 11. Changing a by a factor 0.8 as well gives the same digits.
- Δ is printed to the decimals that stand: as far as both changes and the size of the growing part (next section) allow.
  These are observed changes, no bounds.
- *Residual* is the largest residual in the equations of `conv_v.py`, an older solver in float64 that shares no code
  with this one. From 70 on it is judged as told under "The residual from 70 on".
- Against the certified periods: Δ₁ differs by 4.1×10⁻²⁵ from [A_all.md](../proof/A_all.md), and Δ₂ by 3.9×10⁻²¹ from
  [A_all_second_nk.md](../proof/A_all_second_nk.md), inside its ±8.5×10⁻²¹.

## How high J must be

A solution is a zero of g, the first harmonic of the power J + 1. g is a growing part, which vanishes at a solution, and
a part that stays bounded. Only where the growing part is far larger does a zero mark a solution. A solve at too small a
J converges to a wrong root: it gave a false solution 11 at ω 6.397, where the right one is at 6.459.

**The first rule was too weak.** It took the smallest J with J ln(2a) + ln J! + πω/2 ≥ 40. That counts how fast the
powers grow and leaves out how small the coefficient in front is. Measured halfway between two solutions, ln|g| is below
this size by 11 at n = 4, 23 at n = 9 and 41 at n = 16. So the solves became weaker with n: 30 powers more moved ω by
2×10⁻⁶ at 14, 1.6×10⁻⁵ at 15 and 7.9×10⁻⁵ at 16 (M 25, `data/ladder_law_rungs.csv`).

**The rule now** is measured: ln|g| = (J ln(2a) + ln J! + πω/2 + 15.573 − 1.016ω²)/1.2543, with J the smallest that
makes it 12. The three constants were fitted to held solves at n = 3 to 10 with M 9. It was then checked on solutions
outside the fit, with M 17 (`data/ladder_law_growth.csv`, `ladder_climb.py growth`):

| n | J | ln\|g\| measured | by the rule | off by | allowed |
|---|---|---|---|---|---|
| 12 | 112 | 12.66 | 12.08 | +0.58 | 4 |
| 14 | 129 | 11.45 | 12.35 | −0.90 | 4 |
| 16 | 146 | 12.79 | 12.83 | −0.04 | 4 |
| 20 | 178 | 12.54 | 12.21 | +0.33 | 4 |
| 25 | 218 | 17.31 | 12.07 | +5.24 | 4: fails |
| 30 | 258 | 23.73 | 12.43 | +11.30 | 4: fails |
| 40 | 336 | 31.76 | 12.20 | +19.56 | 4: fails |

**The rule fails from 25 on.** The growing part is larger there than the rule says, which would be harmless. But the
step in J grows all the same: 20 powers more move ω by 1×10⁻⁷ at 30 and by 2×10⁻⁵ at 40. The solution's sensitivity
explains this: it grows by about 7 per solution (table in the section on the solver), and it multiplies the first power
left out. So from 34 on the solves use more powers than the rule asks for: 20 more up to 40, n − 25 more from 41 on.
Each is checked by another 20.

**What it means for the error** (`ladder_climb.py jerror`). Over solutions 2 to 16 the change of Δ with 30 powers more
follows e^(−ln|g| − 10.2) through 26 decades. It was e^(−ln|g| − 7.4) at most. `ladder_climb.py solutions` caps the
printed decimals by that size and refuses to write a table when a row has fewer than 6 of them.

**The map's cap was found by trying.** The scale a is given as r = a/(4S₀/ω²). At r = 1 the harmonics stop falling. r =
0.8 was chosen on solutions 8 to 11: r = 0.65 needs a much larger J, and r = 1 leaves the last harmonic at 4% of the
first. The walk keeps r ≤ 0.84, a margin set by hand. No argument gives either number.

**The refused solution 17** had two causes. The walk from 16 gave ω 7.4695, 0.2 of a step below the forecast, and its
guard refused it. First, J came from the first rule, so g was mostly its bounded part, and the walk's step control drove
r up to 0.94. Second, the walk used M 17, which is too few at n = 17: with r = 0.72 and J = 155 it still gives 7.4813. A
jump from 16 at M 25 with J from the rule now gives 7.5031, 0.02 of a step from its start.

## The solutions from 12 on

**How each was found.** `ladder_climb.py leap` starts from the four solutions below: every number of the start is a
cubic in 1/ω² through them, and the point (A, ω) comes from cubics in √(n + 1) through all solutions below. No condition
of either form enters the start or the solve. One Newton solve follows, with nothing held. It is refused when it lands
on a solution already listed or more than 0.2 of a step from its start.

**None is left out, by the turns of the phase.** The phase of the zigzag form, divided by 2π, is n plus a slowly
changing remainder. `leap` takes the remainder from the eight solutions below and reads off the number of the new one.
The numbers came out within 0.0003 of the integer. A start one solution too high, on purpose (`leap OUT 20 41 --off=1`),
gave 21.015 and was refused. Solution 22 was also reached directly from 16 to 20, without 21
(`leap OUT 22 57 --near=16,17,18,19,20`). It is the root of the climb: the number came out as 22.0002, and ω differs by
3×10⁻⁸, which is the effect of 25 more powers (both rows are in `data/ladder_law_rungs.csv`).

From 55 on only every fifth solution was solved, so the remainder is taken from the five below at that spacing. Tested
on the solutions 26 to 50, all solved one by one, this gives numbers within 0.014 of the integer
(`ladder_climb.py numbers`, `data/ladder_law_numbers.csv`). With the state of the next solution in its place it is one
off and refused in all 24 cases (`--off=1`). So the solution called 75 is the 25th after 50, as far as the phase tells.

`data/ladder_law_rungs.csv`, made by `ladder_climb.py rungs`, has every step. The steps here are changes of ω: in M by 8
harmonics each, in J by about 20 powers at the M given.

| n | ω | A | M | J | last two steps in M | step in J |
|---|---|---|---|---|---|---|
| 12 | 6.64832678 | 7.98367692 | 57 | 120 | 1.4×10⁻⁷, −2.8×10⁻¹⁰ | −3.0×10⁻¹⁰ (J 140, M 41) |
| 13 | 6.83071683 | 8.27321896 | 57 | 128 | −1.0×10⁻⁷, 3.3×10⁻⁹ | 1.0×10⁻⁸ (J 148, M 41) |
| 14 | 7.00695162 | 8.55138351 | 57 | 137 | −9.1×10⁻⁷, 7.3×10⁻⁹ | 7.0×10⁻⁹ (J 157, M 41) |
| 15 | 7.17761676 | 8.81940840 | 57 | 145 | −1.2×10⁻⁶, −2.1×10⁻⁸ | −1.2×10⁻⁹ (J 165, M 25) |
| 16 | 7.34321074 | 9.07832264 | 57 | 153 | 3.8×10⁻⁷, −7.7×10⁻⁸ | −1.8×10⁻⁸ (J 171, M 25) |
| 17 | 7.50416199 | 9.32899258 | 57 | 161 | 4.0×10⁻⁶, −4.4×10⁻⁸ | −2.5×10⁻⁸ (J 181, M 25) |
| 18 | 7.66084190 | 9.57215567 | 57 | 169 | 7.4×10⁻⁶, 1.9×10⁻⁷ | −5.7×10⁻⁹ (J 189, M 33) |
| 19 | 7.81357488 | 9.80844581 | 57 | 177 | 7.8×10⁻⁶, 5.1×10⁻⁷ | 4.3×10⁻⁸ (J 197, M 33) |
| 20 | 7.96264637 | 10.03841261 | 57 | 185 | 2.8×10⁻⁶, 5.7×10⁻⁷ | 7.2×10⁻⁸ (J 205, M 41) |
| 25 | 8.66103111 | 11.10836512 | 65 | 226 | −3.0×10⁻⁶, −2.6×10⁻⁷ | −1.9×10⁻⁹ (J 246, M 49) |
| 30 | 9.29646620 | 12.07329351 | 65 | 265 | 1.5×10⁻⁵, 1.3×10⁻⁶ | −1.2×10⁻⁷ (J 285, M 49) |
| 35 | 9.88348509 | 12.95907804 | 65 | 324 | −6.4×10⁻⁶, −3.3×10⁻⁶ | 1.8×10⁻¹³ (J 344, M 49) |
| 40 | 10.43176050 | 13.78245642 | 73 | 363 | −4.3×10⁻⁶, 3.6×10⁻⁷ | −1.4×10⁻¹² (J 383, M 49) |
| 45 | 10.94811619 | 14.55499003 | 65 | 402 | −4.5×10⁻⁵, 1.6×10⁻⁵ | 4.5×10⁻¹² (J 422, M 49) |
| 50 | 11.43758772 | 15.28506700 | 73 | 445 | 2.7×10⁻⁵, −2.0×10⁻⁶ | 4.0×10⁻¹³ (J 465, M 49) |
| 55 | 11.90400607 | 15.97899277 | 65 | 489 | −7.0×10⁻⁶ | −5.2×10⁻¹⁴ (J 509, M 57) |
| 60 | 12.35034885 | 16.64165203 | 65 | 532 | −7.3×10⁻⁵ | 5.3×10⁻¹⁵ (J 552, M 57) |
| 65 | 12.77901739 | 17.27690902 | 65 | 575 | −1.1×10⁻⁴ | 0 (J 595, M 57) |
| 70 | 13.19198593 | 17.88790189 | 65 | 618 | −9.1×10⁻⁵ | 0 (J 638, M 57) |
| 75 | 13.59092015 | 18.47725080 | 81 | 661 | 4.0×10⁻⁵, −9.7×10⁻⁶ | 0 (J 681, M 57) |
| 80 | 13.97709139 | 19.04706451 | 81 | 704 | 7.5×10⁻⁶, −1.5×10⁻⁵ | 0 (J 724, M 57) |
| 85 | 14.35169954 | 19.59918909 | 73 | 746 | 1.6×10⁻⁴, −5.3×10⁻⁵ | 0 (J 766, M 57) |
| 90 | 14.71570772 | 20.13513849 | 81 | 789 | 2.7×10⁻³, 7.8×10⁻⁶ | 0 (J 809, M 57) |
| 95 | 15.07000019 | 20.65629400 | 81 | 831 | 2.9×10⁻⁵ | 0 (J 851, M 73) |
| 100 | 15.41530421 | 21.16380903 | 89 | 874 | 4.8×10⁻⁵, −7.5×10⁻⁶ | 0 (J 894, M 73) |

`data/ladder_law_solutions.csv` holds a row for each solution. A row whose last step in M or in J was not solved cannot
enter it: `ladder_climb.py solutions` then writes no table.

**The residual from 70 on.** The residual in the equations of `conv_v.py` has to be below 10⁻¹². That code works in
double precision, with terms that grow with n, and from 70 on its rounding alone passes 10⁻¹². So from there the same
equations are evaluated with 250 bits, from all digits of the state (`ladder_law_residual.py residual OUT n ...`,
`data/ladder_law_residual.csv`). The limit stays 10⁻¹². The evaluation shares no code with the solver:

| n | M | J | residual in double precision | with 250 bits |
|---|---|---|---|---|
| 70 | 65 | 618 | 1.7×10⁻¹² | 3.6×10⁻⁴⁴ |
| 75 | 81 | 661 | 8.1×10⁻¹³ | 2.1×10⁻⁶⁶ |
| 80 | 81 | 704 | 4.5×10⁻¹² | 1.8×10⁻⁶³ |
| 85 | 73 | 746 | 5.0×10⁻¹² | 2.3×10⁻⁵⁰ |
| 90 | 81 | 789 | 2.7×10⁻¹² | 5.0×10⁻⁵⁰ |
| 95 | 81 | 831 | 2.2×10⁻¹¹ | 2.8×10⁻⁵⁶ |
| 100 | 89 | 874 | 2.9×10⁻¹¹ | 2.6×10⁻⁵¹ |

- *Checked against `conv_v.py`:* with one number of solution 12 moved by 10⁻⁶ of itself both give the same residual,
  4.5×10⁻⁶, to 10⁻⁹ (`check OUT 12`). A sign turned in the equations fails this (`--mutate=sign`), and an error of 10⁻¹¹
  in one number is seen (`--mutate=plant`).
- *Before this* the residual in double precision was taken at five phases and the part common to all was kept, which
  passed 70 to 95 and failed at 100, because five samples of a rounding error that grows with n leave a common part by
  chance.

**The cut in M is the largest error from 45 on.** M 41 is too few from 20 on (3×10⁻⁵ in ω). Later steps in M, from
`data/ladder_law_rungs.csv` as change of ω and of A:

| n | 57 to 65: ω | A | 65 to 73: ω | A | 73 to 81: ω | A | 81 to 89: ω | A |
|---|---|---|---|---|---|---|---|---|
| 40 | −4.3×10⁻⁶ | −5.9×10⁻⁶ | 3.6×10⁻⁷ | −4.7×10⁻⁷ |  |  |  |  |
| 45 | 1.6×10⁻⁵ | −5.1×10⁻⁷ |  |  |  |  |  |  |
| 50 | 2.7×10⁻⁵ | 1.9×10⁻⁵ | −2.0×10⁻⁶ | 2.0×10⁻⁶ |  |  |  |  |
| 55 | −7.0×10⁻⁶ | 2.7×10⁻⁵ |  |  |  |  |  |  |
| 60 | −7.3×10⁻⁵ | −3.8×10⁻⁶ |  |  |  |  |  |  |
| 65 | −1.1×10⁻⁴ | −5.1×10⁻⁵ |  |  |  |  |  |  |
| 70 | −9.1×10⁻⁵ | −1.0×10⁻⁴ |  |  |  |  |  |  |
| 75 | 1.6×10⁻⁵ | −1.2×10⁻⁴ | 4.0×10⁻⁵ | 3.1×10⁻⁵ | −9.7×10⁻⁶ | −2.5×10⁻⁷ |  |  |
| 80 | 2.7×10⁻⁴ | −3.7×10⁻⁵ | 7.5×10⁻⁶ | 4.0×10⁻⁵ | −1.5×10⁻⁵ | −7.7×10⁻⁶ |  |  |
| 85 | 1.6×10⁻⁴ | 2.5×10⁻⁴ | −5.3×10⁻⁵ | 2.2×10⁻⁵ |  |  |  |  |
| 90 |  |  |  |  | 7.8×10⁻⁶ | −1.2×10⁻⁵ |  |  |
| 95 |  |  |  |  | 2.9×10⁻⁵ | −2.4×10⁻⁶ |  |  |
| 100 |  |  |  |  | 4.8×10⁻⁵ | 1.4×10⁻⁵ | −7.5×10⁻⁶ | 2.8×10⁻⁶ |

*The size of a step swings with n and grows.* The step in ω from 57 to 65 changes sign near 27, 33, 42, 54 and 74. Its
largest values are 1×10⁻⁶ near 30, 6×10⁻⁶ near 38, 3×10⁻⁵ near 49, 1×10⁻⁴ near 65, and it is 2.7×10⁻⁴ at 80. So 57
harmonics, enough at 50, are too few from about 80 on. At 90 the step from 57 to 73 is 2.7×10⁻³. The last step in M is a
size and not a bound: where the step happens to pass through zero it says nothing. The digits of 55 to 70 stand to about
10⁻⁴ in ω and in A.

*What the solutions from 75 on carry.* The rows in the tables are those with the most harmonics. The error is taken as
the larger of the last two steps in M from 65 up. At 90 there is only one such step:

| n | M in the tables | steps used | ω | A | Δ |
|---|---|---|---|---|---|
| 75 | 81 | 65 to 73 to 81 | 4.0×10⁻⁵ | 3.1×10⁻⁵ | 1.4×10⁻⁶ |
| 80 | 81 | 65 to 73 to 81 | 1.5×10⁻⁵ | 4.0×10⁻⁵ | 4.9×10⁻⁷ |
| 85 | 73 | 65 to 73 | 5.3×10⁻⁵ | 2.2×10⁻⁵ | 1.6×10⁻⁶ |
| 90 | 81 | 73 to 81 | 7.8×10⁻⁶ | 1.2×10⁻⁵ | 2.3×10⁻⁷ |
| 95 | 81 | 73 to 81 | 2.9×10⁻⁵ | 2.4×10⁻⁶ | 8.0×10⁻⁷ |
| 100 | 89 | 73 to 81 to 89 | 4.8×10⁻⁵ | 1.4×10⁻⁵ | 1.3×10⁻⁶ |

## The solver, and how many digits it needs

`ladder_newton.cpp` of 645e0ec79 solves the linear system of a Newton step by running the powers upward. There is one
part for each harmonic at power 0, and they grow at different speeds.

**The first solver** let them grow and kept enough digits for the largest. The parts grew like e^(πMω/2 + 12), as the
solver of commit 18cc38bde prints:

| n | M | largest number in a part |
|---|---|---|
| 9 | 25 | 4.7×10⁹³ |
| 16 | 25 | 2.9×10¹²⁴ |
| 20 | 25 | 3.1×10¹⁴⁰ |
| 20 | 33 | 1.3×10¹⁶⁷ |
| 20 | 49 | 2.0×10²¹¹ |
| 3 | 81 | 1.7×10¹⁹⁰ |

It needed a word of 64 bits for each 19 decades, before and after the point. The run of solution 20 at M 49 stopped with
exit 1 for this reason: 12 words hold 2×10²³⁰, and the numbers of the next power passed that. Until 20:10 UTC it also
wrote its last iterate when it stopped that way. No row of a table came from such a run: `ladder_climb.py` takes a file
over only at exit 0, and since then the solver writes nothing unless it converges and the equations hold to 10⁻¹².

**The solver now** combines the parts whenever one passes 2¹²⁴, so that the fast ones are scaled down and taken out of
the slow ones. No number passes 2¹⁹⁰, at any M and n. What is left is the solution's own sensitivity, measured by one
Newton step with an error of 10⁻³⁰ in every equation (`ladder_climb.py noise`, `data/ladder_law_noise.csv`):

| n | M | J | an error in the equations moves the solution by this factor |
|---|---|---|---|
| 5 | 49 | 80 | 5.8×10¹ |
| 9 | 41 | 97 | 2.5×10⁴ |
| 16 | 57 | 153 | 3.7×10¹⁰ |
| 20 | 57 | 185 | 2.1×10¹³ |
| 25 | 65 | 226 | 1.7×10¹⁷ |
| 30 | 65 | 265 | 4.2×10²¹ |
| 35 | 65 | 304 | 2.2×10²⁵ |
| 40 | 73 | 343 | 2.7×10²⁹ |

The factor grows by 5 to 7 per solution. FL is the number of words after the point: FL = 4 keeps 77 decimals, FL = 5
keeps 96, FL = 6 keeps 115. How many are needed is measured by solving one state with two builds from the same moved
start, down to a step of 10⁻³⁰ (`ladder_climb.py words`, `data/ladder_law_words.csv`):

| n | M | J | FL | ω apart | a coefficient apart, at most | factor on an error |
|---|---|---|---|---|---|---|
| 50 | 49 | 445 | 4 and 6 | 5.5×10⁻³⁹ | 7.1×10⁻³⁷ | 5.8×10³⁶ |

At 50 the rounding of FL = 4 moves ω by 6×10⁻³⁹, which is 10⁻⁷⁷ times the factor. At 75 the steps of FL = 4 stop falling
at 10⁻¹⁸, 10²¹ times higher, which is a factor of 6.8 per solution. The solver then asks for more words, since a step
must be below 10⁻²⁰. FL = 4 serves up to 67, FL = 5 up to 90 and FL = 6 to 100.

**When the solver stops.** Until 01:47 UTC on 26 December it stopped when |R| was below 10⁻¹² and the next step,
estimated from the last two, was small. The estimate can fail. At 55 (M 57, J 509) |R| was 1.3×10⁻¹⁴, and the next step
was still 5×10⁻⁵. That state was wrong by 7×10⁻⁶ in ω and 3×10⁻⁵ in A, and it was found because its step in J was as
large as its step in M. A disturbance put in at a middle power reaches the last one with a larger factor than one put in
at the center, so a small |R| does not bound the error. Now only a step that was taken counts, and it must be below
10⁻²⁰. `LADDER_GUESS=1` brings the old rule back as a control.

Every state accepted by the old rule is solved on with the new one (`ladder_climb.py polish`,
`data/ladder_law_polish.csv`). This is how far they were off:

| moved in ω or A by | states | which |
|---|---|---|
| 10⁻⁹ or more | 1 | 55 Jup (7e-06, -3e-05) |
| 10⁻¹² to 10⁻⁹ | 0 |  |
| less than 10⁻¹² | 26 |  |

**Old against new** (`ladder_climb.py compare`): the same solution at the same M and J, with both solvers, differs by

| n | M | J | ω | largest difference of a coefficient |
|---|---|---|---|---|
| 9 | 25 | 97 | 2.9×10⁻²⁴ | 2.9×10⁻²¹ |
| 20 | 25 | 185 | 3.4×10⁻³² | 5.4×10⁻²⁹ |
| 3 | 81 | 130 | 3.4×10⁻⁴¹ | 4.8×10⁻³² |
| 25 | 57 | 226 | 2.1×10⁻⁵⁸ | 2.0×10⁻³⁹ |

These are the distances at which Newton's method had stopped. The last row compares the new solver before and after its
sums became products of matrices.

## The forecasts and their scores

A score counts only when its forecast was committed before the solve was read, and only at a state whose last steps in M
and J are below a tenth of the distance between the two smallest misses. The last column of the tables is about the
steps only. The solves use no condition of either form: each starts from the solutions below it.

| forecast | committed (UTC) | commit | solutions seen by then | used for |
|---|---|---|---|---|
| 8 and 9 from 1 to 7 | 18:51 | 881043630 | 1 to 7 | withdrawn as a test |
| 12 to 40 from 1 to 7 (`ladder_law_far_forecast.csv`) | 19:11 | 89b641ad1 | 1 to 12 | the pass mark at 20 |
| tail form as a new hypothesis | 19:40 | fc881464c | 1 to 14 | 15 and up |
| 10 to 60 from 2 to 9 (`ladder_law_forms_forecast_2_9.csv`) | 20:27 | 1fe90c583 | 1 to 14 | 15 and up |
| 15 to 25 from 2 to 14 (`ladder_law_forms_forecast_2_14.csv`) | 20:36 | 838b812dd | 1 to 14 | 15 and up |
| 21 to 100 from 2 to 20 (`ladder_law_forms_forecast_2_20.csv`) | 22:15 | 46529ac31 | 1 to 20 | 21 and up |
| 31 to 100 from 15 to 30 (`ladder_law_next_forecast_15_30.csv`) | 22:59 | 79c9e7b8b | 1 to 34 | 35 and up |
| 51 to 100 from 15 to 50 (`ladder_law_next_forecast_15_50.csv`) | 00:45, 26 Dec | d72761d45 | 1 to 50 | 51 and up |
| zigzag form with one amplitude (`ladder_law_amplitude_2_9.csv`) | 21:08 | 3774d3f1d | 1 to 16 | 17 and up |

The first one is no test: plain cubics give solution 8 as well as the law does.

**Forecast minus solved ω, fitted to solutions 2 to 9** (`ladder_law_tail.py score 2_9`; the number is how many
constants a form has; 12 to 14 had been seen before):

| n | last step in M | step in J | zigzag, 6 | tail, 6 | quadratics, 6 | cubics, 8 | tail, 4 | steps small |
|---|---|---|---|---|---|---|---|---|
| 12 | −2.8×10⁻¹⁰ | −3.0×10⁻¹⁰ | −0.00069 | +0.00205 | +0.00387 | −0.00228 | +0.00918 | yes |
| 13 | 3.3×10⁻⁹ | 1.0×10⁻⁸ | −0.00082 | +0.00281 | +0.00535 | −0.00367 | +0.01102 | yes |
| 14 | 7.3×10⁻⁹ | 7.0×10⁻⁹ | −0.00092 | +0.00363 | +0.00696 | −0.00541 | +0.01282 | yes |
| 15 | −2.1×10⁻⁸ | −1.2×10⁻⁹ | −0.00100 | +0.00449 | +0.00868 | −0.00750 | +0.01457 | yes |
| 16 | −7.7×10⁻⁸ | −1.8×10⁻⁸ | −0.00105 | +0.00539 | +0.01048 | −0.00994 | +0.01628 | yes |
| 17 | −4.4×10⁻⁸ | −2.5×10⁻⁸ | −0.00108 | +0.00632 | +0.01236 | −0.01271 | +0.01794 | yes |
| 18 | 1.9×10⁻⁷ | −5.7×10⁻⁹ | −0.00109 | +0.00726 | +0.01430 | −0.01583 | +0.01956 | yes |
| 19 | 5.1×10⁻⁷ | 4.3×10⁻⁸ | −0.00107 | +0.00822 | +0.01628 | −0.01928 | +0.02114 | yes |
| 20 | 5.7×10⁻⁷ | 7.2×10⁻⁸ | −0.00104 | +0.00919 | +0.01831 | −0.02304 | +0.02268 | yes |
| 25 | −2.6×10⁻⁷ | −1.9×10⁻⁹ | −0.00059 | +0.01404 | +0.02885 | −0.04642 | +0.02979 | yes |

**The same, fitted to solutions 2 to 14** (`ladder_law_tail.py score 2_14`):

| n | last step in M | step in J | zigzag, 6 | tail, 6 | quadratics, 6 | cubics, 8 | tail, 4 | steps small |
|---|---|---|---|---|---|---|---|---|
| 15 | −2.1×10⁻⁸ | −1.2×10⁻⁹ | −0.00010 | +0.00162 | +0.00145 | −0.00060 | +0.00736 | yes |
| 16 | −7.7×10⁻⁸ | −1.8×10⁻⁸ | −0.00007 | +0.00231 | +0.00216 | −0.00113 | +0.00900 | yes |
| 17 | −4.4×10⁻⁸ | −2.5×10⁻⁸ | −0.00003 | +0.00304 | +0.00293 | −0.00182 | +0.01061 | yes |
| 18 | 1.9×10⁻⁷ | −5.7×10⁻⁹ | +0.00003 | +0.00381 | +0.00375 | −0.00266 | +0.01219 | yes |
| 19 | 5.1×10⁻⁷ | 4.3×10⁻⁸ | +0.00011 | +0.00461 | +0.00462 | −0.00365 | +0.01375 | yes |
| 20 | 5.7×10⁻⁷ | 7.2×10⁻⁸ | +0.00020 | +0.00543 | +0.00552 | −0.00480 | +0.01527 | yes |
| 25 | −2.6×10⁻⁷ | −1.9×10⁻⁹ | +0.00088 | +0.00971 | +0.01047 | −0.01275 | +0.02239 | yes |

**The same, fitted to solutions 2 to 20** (`ladder_law_tail.py score 2_20`):

| n | last step in M | step in J | zigzag, 6 | tail, 6 | quadratics, 6 | cubics, 8 | tail, 4 | steps small |
|---|---|---|---|---|---|---|---|---|
| 25 | −2.6×10⁻⁷ | −1.9×10⁻⁹ | +0.00085 | +0.00537 | +0.00317 | −0.00273 | +0.01507 | yes |
| 30 | 1.3×10⁻⁶ | −1.2×10⁻⁷ | +0.00182 | +0.00915 | +0.00579 | −0.00694 | +0.02147 | yes |
| 35 | −3.3×10⁻⁶ | 1.8×10⁻¹³ | +0.00297 | +0.01295 | +0.00858 | −0.01287 | +0.02727 | yes |
| 40 | 3.6×10⁻⁷ | −1.4×10⁻¹² | +0.00423 | +0.01665 | +0.01143 | −0.02038 | +0.03255 | yes |
| 45 | 1.6×10⁻⁵ | 4.5×10⁻¹² | +0.00556 | +0.02020 | +0.01428 | −0.02933 | +0.03736 | yes |
| 50 | −2.0×10⁻⁶ | 4.0×10⁻¹³ | +0.00694 | +0.02357 | +0.01708 | −0.03957 | +0.04175 | yes |
| 55 | −7.0×10⁻⁶ | −5.2×10⁻¹⁴ | +0.00832 | +0.02674 | +0.01982 | −0.05101 | +0.04578 | yes |
| 60 | −7.3×10⁻⁵ | 5.3×10⁻¹⁵ | +0.00973 | +0.02976 | +0.02249 | −0.06350 | +0.04951 | yes |
| 65 | −1.1×10⁻⁴ | 0 | +0.01115 | +0.03262 | +0.02510 | −0.07696 | +0.05296 | yes |
| 70 | −9.1×10⁻⁵ | 0 | +0.01255 | +0.03530 | +0.02763 | −0.09133 | +0.05616 | yes |
| 75 | 4.0×10⁻⁵ | 0 | +0.01387 | +0.03777 | +0.03001 | −0.10660 | +0.05907 | yes |
| 80 | 2.7×10⁻⁴ | 0 | +0.01522 | +0.04015 | +0.03236 | −0.12259 | +0.06182 | yes |
| 85 | – | 0 | +0.01665 | +0.04248 | +0.03474 | −0.13919 | +0.06449 | no |
| 90 | – | 0 | +0.02054 | +0.04718 | +0.03952 | −0.15398 | +0.06947 | no |

**What the order of the forms depends on** (`ladder_law_tail.py bases`, `data/ladder_law_bases.csv`). Miss of ω at
solution 20, all fitted to 2 to 9:

| remainder of each condition | zigzag form | tail form |
|---|---|---|
| 1, ln ω, ln\|s₁/s₀\| (used by the zigzag form) | +0.0035 | +0.0268 |
| 1, ℓ, ℓ² (used by the tail form) | −0.0004 | +0.0314 |
| 1, 1/ω, 1/ω² | −0.0259 | +0.0050 |
| 1, ℓ (four constants in all) | −0.0193 | +0.0513 |

With logarithms in both, the zigzag form misses less by a factor of 3 to 7. With powers of 1/ω the tail form misses
less. Logarithms are what the derivation asks for, but it does not fix the remainder, so this is no decision.

**Conditions made wrong on purpose** do worse, so the terms without a free number matter. At 20 the zigzag form misses
by −0.026 or −0.037 without ln|s₁/s₀|, by −0.047 or −0.056 without its term in ω, and by −0.004 or −0.006 with 1% of ω²
added to the size. The tail form misses by +0.021 or +0.027 without arg Γ.

**The limit of the phase.** The phase of the zigzag form, with nothing fitted, must grow by 2π per solution in the end.
The step minus 2π falls from 0.168 at n = 4 to 0.093 at n = 20. The far forecast had it fall faster, to 0.072 at 20,
0.052 at 30 and 0.041 at 40.

**Solution 20 passed.** The mark, written 19:21 UTC: ω within 0.03 of 7.955 and A within 0.03 of 10.029, half the
distance to the nearest rival, with a solve error below a tenth of that, and the phase step minus 2π falling with n and
below 0.1 from n = 20 on. Solved: ω 7.962646, A 10.038413, last steps 6×10⁻⁷ in M and 7×10⁻⁸ in J, phase step 2π +
0.093. This confirms the common idea and the size of its limits. It does not separate the two forms.

**The marks for 30, 40 and 50, written 22:13 UTC before 21 was solved.** Both forms were fitted to 2 to 20 with three
constants per condition (`ladder_law_forms_forecast_2_20.csv`, 21 to 100). `ladder_law_remainders_2_20.csv` holds the
same with five ways to write the remainder.

| n | zigzag form: ω | A | tail form: ω | A | half their distance: ω | A |
|---|---|---|---|---|---|---|
| 30 | 9.29829 | 12.06949 | 9.30562 | 12.07610 | 0.0037 | 0.0033 |
| 40 | 10.43599 | 13.77608 | 10.44841 | 13.78662 | 0.0062 | 0.0053 |
| 50 | 11.44452 | 15.27657 | 11.46115 | 15.28987 | 0.0083 | 0.0067 |

- *A form passes at n* when ω and A lie within the last two columns of its forecast. The last steps in M and J must be
  below a tenth of that.
- *The forms are separated* when at 30, 40 and 50 every zigzag remainder with three constants misses ω by less than
  every tail remainder with three constants, or the other way round. Anything else leaves them open.
- The two forecasts already differ by 0.0023 in ω at 21. That is more than a thousand times the last step in M at 20. So
  from 21 on the solves can tell them apart. What limits the verdict is the way the remainder is written, and no longer
  the solves.

**Results at the marks** (`ladder_law_tail.py marks`, `data/ladder_law_marks.csv`):

| n | solved: ω | A | zigzag form minus solved: ω | A | tail form minus solved: ω | A | mark: ω | A | zigzag form inside for | tail form inside for |
|---|---|---|---|---|---|---|---|---|---|---|
| 30 | 9.29647 | 12.07329 | +0.0018 | −0.0038 | +0.0092 | +0.0028 | 0.0037 | 0.0033 | ω | A |
| 40 | 10.43176 | 13.78246 | +0.0042 | −0.0064 | +0.0167 | +0.0042 | 0.0062 | 0.0053 | ω | A |
| 50 | 11.43759 | 15.28507 | +0.0069 | −0.0085 | +0.0236 | +0.0048 | 0.0083 | 0.0067 | ω | A |

- **At 30, 40 and 50 neither form passes.** The zigzag form is inside the mark for ω and outside it for A, the tail form
  the other way round.
- At all three the zigzag form is the nearest of the five forms in ω and the tail form in A.
- **By the written rule the two are not separated.** It asks that at 30, 40 and 50 every zigzag remainder with three
  constants misses ω by less than every tail remainder does. This holds at 40 (0.0059 at most against 0.0090 at least)
  and at 50 (0.0070 against 0.0144). At 30 it fails by a little: 0.0045 against 0.0039.
- So the later solutions lean to the zigzag form, whichever way the remainder is written. That is a reading after the
  fact and not a passed test.
- All misses change smoothly with n and are far above the steps of the solves. So the forms are not exact with these
  remainders.

Miss of ω with each way to write the remainder, all fitted to 2 to 20 (`ladder_law_tail.py remainders --last=20`):

| remainder | zigzag, n = 30 | zigzag, n = 40 | zigzag, n = 50 | zigzag, n = 60 | zigzag, n = 70 | zigzag, n = 80 | zigzag, n = 90 | zigzag, n = 100 | tail, n = 30 | tail, n = 40 | tail, n = 50 | tail, n = 60 | tail, n = 70 | tail, n = 80 | tail, n = 90 | tail, n = 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1, ℓ, ℓ² | +0.0008 | +0.0027 | +0.0049 | +0.0074 | +0.0100 | +0.0125 | +0.0150 | +0.0173 | +0.0092 | +0.0166 | +0.0236 | +0.0298 | +0.0353 | +0.0402 | +0.0445 | +0.0483 |
| 1, ln ω, ln\|s₁/s₀\| | +0.0018 | +0.0042 | +0.0069 | +0.0097 | +0.0125 | +0.0152 | +0.0178 | +0.0203 | +0.0075 | +0.0141 | +0.0204 | +0.0261 | +0.0313 | +0.0359 | +0.0400 | +0.0437 |
| 1, ln ω, ℓ | +0.0018 | +0.0043 | +0.0070 | +0.0098 | +0.0126 | +0.0153 | +0.0179 | +0.0204 | +0.0075 | +0.0141 | +0.0204 | +0.0262 | +0.0313 | +0.0359 | +0.0401 | +0.0438 |
| 1, 1/ω, 1/ω² | −0.0044 | −0.0059 | −0.0063 | −0.0061 | −0.0053 | −0.0044 | −0.0032 | −0.0019 | +0.0039 | +0.0090 | +0.0144 | +0.0195 | +0.0243 | +0.0286 | +0.0326 | +0.0362 |
| 1, ℓ (two constants) | −0.0079 | −0.0088 | −0.0083 | −0.0070 | −0.0054 | −0.0035 | −0.0016 | +0.0004 | +0.0215 | +0.0325 | +0.0418 | +0.0495 | +0.0562 | +0.0618 | +0.0668 | +0.0711 |

**The next constants, and a new forecast (written 22:55, committed 22:59 UTC, when 31 to 34 were solved too).** The
misses of the forms fitted to 2 to 20 grow smoothly from 21 on. Two changes remove most of them: leave out the low
solutions, and write the remainder as 1, ln ω, (ln ω)². Fitted to 10 to 20 this way, the zigzag form misses solution 30
by 1×10⁻⁴ in ω and 3×10⁻⁵ in A, and the tail form by 3×10⁻⁵ and 3.5×10⁻⁴. This was seen after 30 was solved, so it is no
test.

Fitted to 15 to 30, the zigzag form has

```math
p=-13.266+17.417\ln\omega-3.247(\ln\omega)^2,\qquad q/2\pi=-0.699-0.570\ln\omega+0.328(\ln\omega)^2 .
```

From one window of solutions to another these numbers move by about 1% for p and more for q. A cube of ln ω changes them
all. So they are a good description between 10 and 31 and no derived constants. The forecast
(`ladder_law_tail.py next --write`):

| n | | solved | zigzag, 6 | zigzag, 8 | tail, 6 | tail, 8 | quadratics, 6 | cubics, 8 |
|---|---|---|---|---|---|---|---|---|
| 40 | ω | 10.43176 | 10.43207 | 10.43188 | 10.43205 | 10.43183 | 10.43168 | 10.43167 |
| 40 | A | 13.78246 | 13.78256 | 13.78243 | 13.78212 | 13.78231 | 13.78199 | 13.78263 |
| 50 | ω | 11.43759 | 11.43851 | 11.43801 | 11.43838 | 11.43782 | 11.43725 | 11.43723 |
| 50 | A | 15.28507 | 15.28540 | 15.28508 | 15.28408 | 15.28458 | 15.28382 | 15.28576 |
| 75 | ω | 13.59092 | 13.59425 | 13.59275 | 13.59330 | 13.59167 | 13.58912 | 13.58902 |
| 75 | A | 18.47725 | 18.47862 | 18.47765 | 18.47354 | 18.47507 | 18.47321 | 18.48110 |
| 100 | ω | 15.41530 | 15.42153 | 15.41899 | 15.41911 | 15.41637 | 15.41099 | 15.41079 |
| 100 | A | 21.16381 | 21.16662 | 21.16496 | 21.15630 | 21.15894 | 21.15646 | 21.17319 |

- With enough constants and only the later solutions, both forms and even plain quadratics agree at 40 and 50 to 10⁻³.
  **So 40 and 50 can no longer tell the forms apart this way. Only the far solutions can.**
- *Marks for this forecast at 75 and 100:* a form passes when ω and A lie within half the distance to the other form of
  the same size (at 100: 0.0012 and 0.0052 around the forms with six constants).

**The forecast for 75 and 100 from 15 to 50 (committed 00:45 UTC, 26 December, before 51 was solved;**
`ladder_law_tail.py next --first=15 --last=50 --write`). The remainder of each of the two conditions is written in three
ways:

- 1, ln ω, (ln ω)²: six constants in all.
- 1, ln ω, (ln ω)², (ln ω)³: eight.
- 1, ln k, (ln k)²: six, *by shape*. The derivation says that the tail's factor of order 1 depends on k and not on ω
  (step 5), which speaks for this one.

| n | remainder | zigzag form: ω | A | tail form: ω | A | mark: ω | A |
|---|---|---|---|---|---|---|---|
| 75 | ln ω, six | 13.59262 | 18.47802 | 13.59193 | 18.47529 | 0.0003 | 0.0014 |
| 75 | ln ω, eight | 13.59137 | 18.47734 | 13.59095 | 18.47640 | 0.0002 | 0.0005 |
| 75 | by shape, six | 13.59235 | 18.47292 | 13.60015 | 18.47826 | 0.0039 | 0.0027 |
| 75 | quadratics in √(n + 1) | 13.58989 | 18.47612 | | | | |
| 75 | cubics in √(n + 1) | 13.59066 | 18.47793 | | | | |
| 100 | ln ω, six | 15.41927 | 21.16581 | 15.41723 | 21.15877 | 0.0010 | 0.0035 |
| 100 | ln ω, eight | 15.41653 | 21.16431 | 15.41514 | 21.16125 | 0.0007 | 0.0015 |
| 100 | by shape, six | 15.41905 | 21.15622 | 15.43302 | 21.16428 | 0.0070 | 0.0040 |
| 100 | quadratics in √(n + 1) | 15.41226 | 21.16114 | | | | |
| 100 | cubics in √(n + 1) | 15.41443 | 21.16616 | | | | |

- *Marks:* a form passes at n when ω and A both lie within half the distance to the other form with the same kind of
  remainder, the last two columns.
- *Which row decides* (written 01:00 UTC, 26 December, before 75 was started): the one *by shape*. It is the only one in
  which the forms are further apart than the change that two more constants make. A form is confirmed when it passes
  there at 75 and at 100. When both forms miss, both have failed, as at 30, 40 and 50. The rows in ln ω are reported and
  decide nothing.
- *What it can decide:* by shape, the forms are 0.014 apart in ω at 100, far above any error of a solve. In powers of ln
  ω they are 0.002 apart, no more than the change from six constants to eight. So with those a pass says little about
  which form is right.
- None of the fits is exact: the root mean square of what is left is 10⁻³ with ln ω and six constants, 2×10⁻⁴ with eight
  and up to 1.5×10⁻² by shape.

**The score against this forecast** (`ladder_law_tail.py marks --of=15_50`, `data/ladder_law_marks_15_50.csv`):

| n | remainder | zigzag form minus solved: ω | A | tail form minus solved: ω | A | mark: ω | A | zigzag form inside for | tail form inside for |
|---|---|---|---|---|---|---|---|---|---|
| 75 | ln ω, six | +0.0017 | +0.0008 | +0.0010 | −0.0020 | 0.0003 | 0.0014 | A | none |
| 75 | ln ω, eight | +0.0004 | +0.0001 | +0.0000 | −0.0008 | 0.0002 | 0.0005 | A | ω |
| 75 | **by shape, six** | +0.0014 | −0.0043 | +0.0092 | +0.0010 | 0.0039 | 0.0027 | ω | A |
| 100 | ln ω, six | +0.0040 | +0.0020 | +0.0019 | −0.0050 | 0.0010 | 0.0035 | A | none |
| 100 | ln ω, eight | +0.0012 | +0.0005 | −0.0002 | −0.0026 | 0.0007 | 0.0015 | A | ω |
| 100 | **by shape, six** | +0.0037 | −0.0076 | +0.0177 | +0.0005 | 0.0070 | 0.0040 | ω | A |

**At 75 and at 100 both forms miss** (table in "The verdict"). The row that decides is "by shape". The steps in M are at
most 4×10⁻⁵ at 75 and at most 4.8e-05 in ω and 1.4e-05 in A at 100, far below the marks. The rows in ln ω miss as well,
and there the plain fits do as well: the quadratics miss 100 by −0.0030 in ω and −0.0027 in A, the zigzag form with ln ω
by +0.0040 and +0.0020, the tail form by +0.0020 and −0.0050 (`ladder_law_tail.py next --last=50`).

**A remainder with a term linear in ω** (`next --first=15 --last=50 --linear --write`). It was chosen because the slopes
below fall linearly in ω. In the tail form the size remainder of 15 to 50 is then fitted with a root mean square of
4.4×10⁻⁴, against 2.8×10⁻³ with (ln ω)² and as many constants. No derivation gives such a term. The file was written at
02:25 UTC, 26 December. Solution 75 had been seen in a log before the commit, so only 100 is a test. It passes when it
is nearer to solution 100, in ω and in A, than every other row with six constants of the forecast above.

| n | form | ω | A | ω minus solved | A minus solved |
|---|---|---|---|---|---|
| 75 | zigzag | 13.59133 | 18.47849 | +0.00041 | +0.00124 |
| 75 | tail | 13.58955 | 18.47499 | −0.00137 | −0.00226 |
| 100 | zigzag | 15.41638 | 21.16691 | +0.00107 | +0.00310 |
| 100 | tail | 15.41184 | 21.15810 | −0.00346 | −0.00571 |

## Is every solution on the list, and no other

The solutions are the zeros of g at given A and ω, all other harmonics solved. The number of zeros inside a loop is the
winding number of g along it. The loop around solution n is one cell: its phase in the tail form runs from half a step
below n to half a step above, its size within ±2 of the solution's. Neighboring cells share a side, so they cover a
strip along the curve without a gap.

`ladder_climb.py count`, `data/ladder_law_count.csv`: at M 13 the winding number is −1 around each of the solutions 1 to
9. The argument of g never turns by more than 0.88 between two points, and |g| is above 400 on every loop, so the
bounded part cannot matter there. A loop around 3 and 4 together gives −2, as it must. So each cell holds one solution
and none is missing between 1 and 9 (*numerical evidence*, at M 13). Nothing outside the strip was searched.

**Above 9 the list is checked by the turns of the phase and by the numbers of the leaps only,** apart from the count at
30. Both take the slowly changing remainder of the phase from the solutions already on the list. So they show that none
is skipped along the curve, and they say nothing about zeros away from it.

*Further up more harmonics are needed.* Around 30 with 25 harmonics the winding number is 0. The cut is the cause and
not the list: with 25 harmonics solution 30 lies at ω 9.150, which is 0.147 below its place and outside its cell. With
33 harmonics it is off by 8×10⁻⁵ and with 41 by 1.1×10⁻⁴. With 33 harmonics the winding number around 30 is −1, with
steps of at most 0.84 in the argument and |g| above 290. So that cell holds one solution too. The program exits 1 when a
count differs from the known solutions.

## The derivation, step by step

*Proved* means by hand below, or by the file named. *Assumed* means used without a proof. Nothing here is a proof of the
law.

**The problem.** At D = ∞ the center is a curve in the plane with metric dX² − dT² that moves with its curvature κ. This
picture is taken from idea 1 of [NEW_MATH.md](NEW_MATH.md) (*checked symbolically*,
`solver/newmath/curve_flow_check.py`). It is the mean curvature flow in the Minkowski plane [1]. With s = r²/(2n) as the
time of the motion and φ the rapidity of the tangent, φ_s = κ_l, κ = φ_l and κ_s = κ_ll − κ³, where l is the length
along the curve and l = t at s = 0. Echoing means that κt depends on S = ω²s/t² and has period 2π in ϑ = ω ln|t|. The
solution is smooth when its power series in s converges. The series in general diverges, and its Borel sums on the two
sides of the line S > 0 differ by exponentially small terms, one complex amplitude S_ν for each odd harmonic ν.
Convergence means that all S_ν vanish. S₁ = 0 is two real conditions, for A and ω. *Assumed:* the conditions for ν ≥ 3
are met by small changes of the center's higher harmonics, one complex number each.

**Step 1, the center for large ω.** For ω → ∞ only the derivative in ϑ is left of t∂_t = ω∂_ϑ − 2S∂_S. Then

```math
\frac{\kappa^2t^2}{\omega^2}=a(S)-B\cosh 2\varphi,\qquad a=B\coth 2B(S+S_0)
```

solves the motion for every constant B (*proved* by insertion). It is Halldórsson's exact solution sin y = e^(−t) sin x
[1, Theorem 11.1], which he calls in some sense the Minkowski analogue of the Euclidean Grim Reaper wave; it starts at
his t = 0 from the triangle wave. The oscillaton of Rozali and Way's limit equations, their Eq. (2.9) [2], is the same
curve (`curve_flow_check.py`, C8). No paper read for this work links the two, which is a statement about the reading and
not a claim of priority. At S = −S₀ the curve is a zigzag of null lines, and at S₁ = −S₀ + iπ/(2B) the same zigzag moved
by half a period. Let 2πC(S) be the length of a period. C(0) = 1 fixes B, so one number is left, the shape number k =
B/a(0) = tanh 2BS₀. *Assumed:* the true center tends to this form. Measured on the solutions, κ² misses it by 0.68% at n
= 2 and 0.48% at n = 7.

**Step 2, a small disturbance for large ω.** A normal displacement f obeys f_s = f_ll − κ²f. Put f = t e^(iνϑ − W) with
W = ω²w₀ + ωw₁ + … .

- Order ω⁴: −w₀′ = (2Sw₀′ − ∂_ϑw₁)²/c² with c = ∂l/∂t. Take the root, multiply by c and average over a period. This
  gives w₀′ = −C²/(4S²).
- Order ω³ gives in the same way the mean of w₁, −iν ln S, for every C.

So a disturbance is e^(ω²∫C²/(4S²)dS) S^(iνω) times a factor without ω in the exponent (*proved* as a formal expansion).
Near S = 0, c_s = cκ² averaged over a period gives C² = 1 + 4(L₂/ω²)S + …, with L₂ = ⟨F²⟩/2. The integral therefore has
a simple pole's residue L₂/ω² at S = 0. On the half circle above S = 0, from S < 0 to S > 0, it gains exactly −iπL₂/ω².
This is why ⟨F²⟩/2 and no other number of the center sets the phase.

**Step 3, the tail (the Kummer step).** For S ≫ 1 the rapidity is small: φ ≈ αe^(−2BS) cos ϑ with α = e^(−2BS₀), and C²
→ C∞² = 1/(2B). There the motion is the heat equation on a line, φ_s = φ_tt/C∞². Put x = C∞²t²/(4s) = C∞²ω²/(4S).

1. Start from |t|^(iω) at s = 0. Each power of s takes two derivatives, so the term s^m carries iω(iω − 1)…(iω − 2m +
   1)/(C∞^(2m) m!). In x,

```math
\varphi=|t|^{i\omega}\sum_{m\ge0}a_mx^{-m},\qquad
a_m=\frac{(b)_m(b+\frac12)_m}{m!},\qquad b=-\frac{i\omega}2,\qquad (b)_m=b(b+1)\cdots(b+m-1).
```

2. This is the asymptotic series of z^b U(b, ½, z) at z = −x, with U Kummer's second function (DLMF 13.7.3). It
   diverges, since a_m grows like m!.
3. All a_m x^(−m) have nearly the same phase for x > 0, so x > 0 is the line on which the Borel sums from the two sides
   differ. The difference is

```math
\Delta\varphi=\pm\,|t|^{i\omega}\,\frac{2\pi i}{\Gamma(b)\Gamma(b+\frac12)}\,x^{b}e^{-x}\,U(\tfrac12-b,\tfrac12,x),
\qquad \Gamma(b)\Gamma(b+\tfrac12)=2^{1+i\omega}\sqrt\pi\;\Gamma(-i\omega).
```

 By hand: (b)_m(b + ½)_m/m! = Γ(m + 2b − ½)(1 + O(1/m))/(Γ(b)Γ(b + ½)). Write Γ(m + β) = ∫₀^∞ y^(m+β−1)e^(−y)dy with β =
 2b − ½ = −½ − iω. The sum over m is ∫y^(β−1)e^(−y)/(1 − y/x)dy, and passing the pole y = x on the two sides differs by
 2πi x^β e^(−x). That is the formula's leading term, as U(½ − b, ½, x) → x^(b−½).
4. 1/Γ(−iω) has no zero for ω > 0, so **the tail alone never satisfies S₁ = 0.** An echoing solution needs a second
   source of the same size.

Items 1 to 4 are *proved* for the heat equation: item 3 is the connection formula of U (DLMF 13.2.41).
`ladder_law_tail.py check` compares its two sides (they agree to 10⁻²⁰) and the a_m with their growth (3×10⁻⁷), and
`--mutate=gamma`, a Γ(+iω) in place of Γ(−iω), fails both. *Assumed when the forms were made:* the true center's tail
adds to the jump only a factor that depends on ω and k through logarithms and powers. **This is wrong at the first order
in α²:** the factor's logarithm holds a term of the size √ω ("The tail's own factor, worked out", below). The nonlinear
terms at S of order 1/B are not small against 1, only against ω.

For S ≪ 1/B the jump continues as step 2 says: e^(−x) and x^(−iω) are its two factors for C = C∞. *Assumed:* the terms
that step 2 leaves out stay bounded on the way from S = ∞ to S → 0.

**Step 4, the zigzag at −S₀.** Step 2 fails where S + S₀ is about S₀/ω. The disturbance born there has some amplitude 𝒦.
In the variable ω(S + S₀)/S₀ the equations hold one number only, ℓ = ln(2ω/artanh k), from C² ≈ (2y/π²) ln²(4/(By)) at y
= S + S₀. So 𝒦 = 𝒦(ℓ). *Assumed:* 𝒦 ≠ 0, and ln 𝒦 grows like a power of ℓ.

**Step 5, the balance.** S₁ = 0 when tail and zigzag cancel. Divide the tail's part by the zigzag's, both at small S >
0, and let E(k) be the integral of C²/(4S²) from −S₀ to S along a path above 0, plus C∞²/(4S), for S → ∞. The ratio is

```math
\exp\Bigl[-\omega^2E(k)+i\omega\ln\frac{2S_0e^{i\pi}}{C_\infty^2\omega^2}\Bigr]\,
\frac1{\Gamma(-i\omega)}\times\bigl(\text{powers of }\omega,\,k\text{ and }\mathcal K(\ell)\bigr),
\qquad \frac{2S_0}{C_\infty^2}=4BS_0=2\,\mathrm{artanh}\,k .
```

Its phase grows by 2π from one solution to the next and its size is 1. With Im E = −πL₂/ω² (step 2), arg Γ(−iω) = π/2 −
arg Γ(1 + iω) and |Γ(−iω)|⁻² = ω sinh(πω)/π,

```math
\pi L_2+\omega\ln\frac{2\,\mathrm{artanh}\,k}{\omega^2}+\arg\Gamma(1+i\omega)=2\pi n+O(\ln^p\omega),\qquad
\omega^2\,\mathrm{Re}\,E(k)+\frac{\pi\omega}2=O(\ln^p\omega).
```

These are the two conditions of the second form. The second says that Re E(k) → 0, so k tends to a fixed number k∞ =
0.02752, and then the first says that ω² grows by 2/(L₂/ω²) = 1.895 from one solution to the next.

**The tail's part with no free number.** g is the first harmonic of the power J + 1. The tail's part of it is the
integral of the jump of step 3 over S, with φ turned into κt. That is one more power of x, so x^(½ − iω)e^(−x), and near
S = 0 step 2 continues it. At small A the equations are linear and g follows from a recursion. There g is the tail's
part times e^S, to 5×10⁻⁴ in size and 10⁻³ of a turn (`ladder_law_tail.py check`; `--mutate=power` and `--mutate=turn`
fail it).

*Corrected at 07:50 UTC, 26 December.* Until then the program had x^(−3/2) in the place of x^(1/2), and the turn x^(iω)
with the wrong sign. It showed when ln|g/tail| at A = 0.05 went from 16.5 to 20.0 between 150 and 737 powers, where it
must not move. The runs below are the same ones, read a second time with the right part. No solve was repeated. The two
forms, their forecasts and the marks do not use this part of the program.

**The two parts seen apart.** Hold ω at the value of solution 9 and put A anywhere. The equations then have a solution
whose jump has some amplitude g. `ladder_law_tail.py across` divides g by the tail's part, at J 150 and M 17:

| A | k | ln of abs(g/tail) | turns of g/tail | size condition | which part leads |
|---|---|---|---|---|---|
| 4.75 | 0.2051 | −2.12 | 0.06 | −13.21 | tail |
| 5.25 | 0.1607 | −2.35 | 0.01 | −13.24 | tail |
| 5.75 | 0.1253 | −2.81 | −0.05 | −12.59 | tail |
| 6.25 | 0.0975 | −3.69 | −0.06 | −11.16 | tail |
| 6.75 | 0.0756 | −4.37 | 0.03 | −8.90 | tail |
| 7.25 | 0.0585 | −1.48 | 0.14 | −5.70 | zigzag |
| 7.50 | 0.0514 | 0.43 | 0.07 | −3.74 | zigzag |
| 7.75 | 0.0452 | 2.17 | −0.01 | −1.50 | zigzag |
| 8.00 | 0.0396 | 3.80 | −0.13 | 1.00 | zigzag |
| 8.25 | 0.0348 | 6.18 | −0.34 | 3.79 | zigzag |
| 8.50 | 0.0305 | 9.10 | −0.31 | 6.87 | zigzag |
| 8.75 | 0.0268 | 13.22 | −0.19 | 10.26 | zigzag |
| 9.00 | 0.0234 | 17.90 | −0.17 | 13.96 | zigzag |
| 9.25 | 0.0205 | 22.32 | −0.18 | 17.99 | zigzag |

- *Below the solution's A, 7.030, the tail's part leads.* g/tail keeps its phase within 0.07 of a turn, while |g| itself
  moves by e³⁰. Its size falls from e^(−2.1) to e^(−4.4).
- *Above it the source leads.* The ratio grows by e²³·⁸ and the size condition ω² Re E + πω/2 by 23.7. So the second
  part has the derived size, and the solution lies where the two are equal.
- *Status:* numerical evidence at one ω. The two forms differ by less than 2% here, so this does not choose between
  them.

**The tail's own factor, worked out** (`ladder_law_resonance.py`). Step 3 takes the tail's equation as linear, and
assumes that the rest of the center adds only logarithms and powers of ω and k. At the first order in the size of the
center, α² = (1 − k)/(1 + k) with the shape number k, that assumption is wrong. The factor's logarithm grows like √ω,
and it turns with ω.

*Derived* (a formal calculation by hand, first order in α² only).

1. In flat coordinates y_s = y_xx/(1 − y_x²), so the slope u = y_x = tanh φ obeys u_s = u_xx + ⅓(u³)_xx + … .
2. The data (x + i0)^(±iω) at s = 0 are a sum of waves e^(iqx − q²s) with wave numbers q > 0 and weights q^(−1 ∓ iω).
   Each wave alone gives step 3. The cubic term joins three waves into q = q₁ + q₂ + q₃, with the denominator q² − q₁² −
   q₂² − q₃².
3. The denominator vanishes on a curve, where the three waves are in resonance. There the weights turn like
   (q₁q₂/|q₃|)^(∓iω). This is stationary at one point, (q₁, q₂, q₃) = (⅔, ⅔, −⅓)q, where q₁q₂/|q₃| = 4q/3. The sizes
   e^(±πω) of the weights cancel. The pole's residue gives

```math
\ln(\text{tail's own factor})=\alpha^2\rho(\omega)+O(\alpha^4),\qquad
\rho(\omega)=\frac{27}{16}\sqrt{\frac{\pi\omega}3}\;e^{i(\omega\ln\frac43+\frac\pi4)}\,H(\omega)+\rho_0(\omega),
```

```math
H(\omega)=\frac2{\sqrt\pi}\int_0^\infty e^{-x^2}h\Bigl(-\frac{ix^2}\omega\Bigr)dx,\qquad
h(t)=\frac{e^{t/2}}{16\,(e^{-t}-\frac34)^2}\sqrt{\frac t{1-e^{-t}}},\qquad H=1-\frac{35i}{8\omega}+\dots
```

 H is the rest of the residue integral. ρ₀ stands for the other parts of the integral over the waves, which are not
 worked out. The derivation says only that they have no stationary point, so ρ₀ should not turn with ω.

*Checked.* ρ is computed without the formula, from the third order in A of the equations' own recursion (`table`,
`data/ladder_law_resonance.csv`). "Leading" is the formula with H = 1 and ρ₀ = 0:

| ω | ρ | residue with H | difference | leading term | abs(ρ/leading) |
|---|---|---|---|---|---|
| 2 | 0.40 + 0.56i | 0.93 + 0.84i | −0.53 − 0.28i | 0.51 + 2.39i | 0.282 |
| 4 | −0.36 + 2.03i | 0.33 + 2.31i | −0.69 − 0.28i | −1.23 + 3.23i | 0.598 |
| 6 | −2.37 + 2.59i | −1.60 + 2.83i | −0.77 − 0.24i | −3.42 + 2.49i | 0.831 |
| 8 | −4.51 + 1.41i | −3.68 + 1.65i | −0.82 − 0.24i | −4.88 + 0.27i | 0.966 |
| 10 | −5.48 − 1.12i | −4.63 − 0.94i | −0.85 − 0.18i | −4.74 − 2.72i | 1.024 |
| 12 | −4.55 − 4.03i | −3.67 − 3.88i | −0.88 − 0.16i | −2.73 − 5.32i | 1.016 |
| 14 | −1.81 − 5.98i | −0.90 − 5.83i | −0.90 − 0.15i | 0.65 − 6.43i | 0.967 |
| 16 | 1.86 − 5.92i | 2.76 − 5.78i | −0.91 − 0.14i | 4.32 − 5.39i | 0.898 |
| 18 | 5.03 − 3.60i | 5.94 − 3.48i | −0.91 − 0.12i | 6.96 − 2.30i | 0.844 |
| 20 | 6.40 + 0.35i | 7.31 + 0.46i | −0.91 − 0.11i | 7.47 + 1.95i | 0.830 |
| 22 | 5.22 + 4.58i | 6.15 + 4.70i | −0.93 − 0.12i | 5.46 + 5.98i | 0.857 |
| 24 | 1.69 + 7.59i | 2.64 + 7.69i | −0.95 − 0.11i | 1.38 + 8.35i | 0.919 |
| 26 | −3.08 + 8.14i | −2.16 + 8.23i | −0.93 − 0.09i | −3.52 + 8.07i | 0.989 |
| 28 | −7.54 + 5.81i | −6.61 + 5.91i | −0.93 − 0.10i | −7.62 + 5.04i | 1.042 |

- *The leading term alone is not sharp here.* From ω 6 to 28 its size is off by up to 17% and its angle by up to 0.4,
  and more below. The first correction in H is 4.4/ω, and ρ₀ is near −0.9. So the ratio to it can reach 1 only as slowly
  as 0.5/√ω.
- *With H the difference is smooth.* From ω 8 to 28 it goes from −0.82 − 0.24i to −0.93 − 0.10i, while ρ itself makes
  almost one full turn with a size up to 9.5. It does not turn, as the derivation says. Its value for large ω is
  derived in [TAIL_RESONANCES.md](TAIL_RESONANCES.md): −1 + 1/24 = −0.958.
- *Free fits* (`fits`, `data/ladder_law_resonance_fits.csv`). The first two rows fit abs(ρ) = c√ω + c₀ and arg ρ = rω +
  p. That fit does not come nearer to the formula in the upper half, but it is no test in this range: on the exact
  residue itself it gives c = 1.98 and 1.90 in the place of 1.727. The last kind fits ρ = c·(residue/1.7269) + c₀ with
  the turn r and the phase p free, and gives the formula's c to 0.3%, its r to 0.5% and its p to 0.024:

| fitted | range of ω | c | c₀ | turn r | phase p |
|---|---|---|---|---|---|
| ρ, size and turn | 2 to 28 | 1.9374 | −1.40 | 0.29756 | 0.402 |
| the exact residue, size and turn | 2 to 28 | 1.9830 | −1.57 | 0.30380 | 0.254 |
| ρ against the residue | 2 to 28 | 1.7269 | −0.84 − 0.17i | 0.28897 | 0.762 |
| ρ, size and turn | 16 to 28 | 2.6824 | −5.14 | 0.31537 | 0.010 |
| the exact residue, size and turn | 16 to 28 | 1.9024 | −1.19 | 0.29469 | 0.449 |
| ρ against the residue | 16 to 28 | 1.7324 | −0.94 − 0.13i | 0.28694 | 0.803 |
| **the formula** |  | 1.7269 |  | 0.28768 | 0.785 |

- `check` tests the three waves, and that the difference does not depend on ω. `--mutate=ratio` (3/2 for 4/3), `size`
  (the residue doubled) and `cubic` (a term left out of the recursion) fail it by a factor of 20 and more.

*The second order* is derived in [TAIL_RESONANCES.md](TAIL_RESONANCES.md). There it is the factor itself that keeps the
size √ω at the orders α² to α⁶. Its logarithm does so at the first order only.

*Not worked out here.* The solutions have α² between 0.91 and 0.94, and there α²ρ has a size of 4 to 6. So the first
order alone says nothing about the factor's value at a solution. The orders α⁴ and up count, and each has a resonance of
its own, of five, seven, … waves.

- *For the law.* If the sum of all orders is of the size √ω, then k∞ and the mean step 1.895 of ω² stay. The O(ln^p ω)
  in the two conditions becomes O(√ω), with a part that turns once when ω grows by 2π/ln(4/3) = 21.8.
- *For the two forms.* Their remainders are polynomials in ln ω or in ln k. No such polynomial can follow the first
  order. That is a reason for their failure **only if the higher orders do not cancel it**, and this is not shown.

*For a proof that the list never ends* the resonance changes the places of the solutions and not their number for large
ω, as long as the sum of all orders is o(ω²). The section on the proof says why. For the complex field, which has one
harmonic, the proof is in [LADDER_ENDLESS.md](../proof/LADDER_ENDLESS.md).

*A test, written at 08:40 UTC before it was run* (commit 0d3930ac9). `fixed` solves the whole equations at ω = 12, 16
and 20, up from small A at fixed k. The formula and the recursion say that the tail's size falls with α at ω 12, and
rises at 16 and 20. Expected at k = 0.9 (α² = 0.053), as ln of the size and in turns: −0.24 and −0.033 at ω 12, 0.09 and
−0.050 at 16, 0.33 and 0.005 at 20. It is refuted if one of the three differs from its value by more than a quarter of
abs(α²ρ), as a complex logarithm.

*Result: 12 and 16 pass, 20 passes only with the linear equations' own value.* The factor is what is left of g after the
tail's part and the value that the linear equations give at the same powers. The forecast's text took e^S for that
value. At ω 20 the powers read the solution at S = 0.32, and there e^S is off by 0.0066 of a turn (`small`,
`data/ladder_law_small_alpha.csv`):

| ω | k | α² | ln(factor)/α², solved | ρ | miss | miss with e^S |
|---|---|---|---|---|---|---|
| 8 | 0.95 | 0.026 | −4.49 + 1.31i | −4.51 + 1.41i | 0.02 | 0.01 |
| 8 | 0.9 | 0.053 | −4.55 + 1.16i | −4.51 + 1.41i | 0.05 | 0.04 |
| 8 | 0.8 | 0.111 | −4.64 + 0.80i | −4.51 + 1.41i | 0.13 | 0.13 |
| 8 | 0.6 | 0.250 | −4.48 + 0.01i | −4.51 + 1.41i | 0.30 | 0.29 |
| 12 | 0.95 | 0.026 | −4.12 − 4.02i | −4.55 − 4.03i | 0.07 | 0.07 |
| 12 | 0.9 | 0.053 | −3.89 − 3.95i | −4.55 − 4.03i | 0.11 | 0.10 |
| 12 | 0.8 | 0.111 | −3.50 − 3.76i | −4.55 − 4.03i | 0.18 | 0.17 |
| 12 | 0.7 | 0.176 | −3.20 − 3.54i | −4.55 − 4.03i | 0.24 | 0.23 |
| 12 | 0.6 | 0.250 | −2.98 − 3.32i | −4.55 − 4.03i | 0.28 | 0.27 |
| 16 | 0.95 | 0.026 | 1.89 − 5.71i | 1.86 − 5.92i | 0.03 | 0.09 |
| 16 | 0.9 | 0.053 | 1.65 − 5.47i | 1.86 − 5.92i | 0.08 | 0.07 |
| 16 | 0.8 | 0.111 | 1.24 − 5.05i | 1.86 − 5.92i | 0.17 | 0.17 |
| 16 | 0.7 | 0.176 | 0.89 − 4.70i | 1.86 − 5.92i | 0.25 | 0.26 |
| 16 | 0.6 | 0.250 | 0.61 − 4.41i | 1.86 − 5.92i | 0.32 | 0.33 |
| 20 | 0.95 | 0.026 | 6.69 − 0.40i | 6.40 + 0.35i | 0.13 | 0.37 |
| 20 | 0.9 | 0.053 | 6.46 − 0.91i | 6.40 + 0.35i | 0.20 | 0.33 |
| 20 | 0.8 | 0.111 | 5.88 − 1.71i | 6.40 + 0.35i | 0.33 | 0.41 |
| 20 | 0.7 | 0.176 | 5.28 − 2.22i | 6.40 + 0.35i | 0.44 | 0.50 |
| 20 | 0.6 | 0.250 | 4.55 − 2.63i | 6.40 + 0.35i | 0.55 | 0.62 |

- *By the rule as committed,* with e^S, the misses at k = 0.9 are 0.10, 0.07 and 0.33. So ω 20 is above the limit of
  0.25. With the linear equations' own value they are 0.11, 0.08 and 0.20. That value was put in after the run.
- *For α → 0 the whole equations give ρ* to 3% at ω 8, 12 and 16 and to 8% at 20, from k = 0.99. They share no step with
  the recursion except the equations.
- *The higher orders are not small.* At α² = 0.25 they already change the size or the turn by a third to a half of the
  first order.

**Which partner it is.** For k well above the solutions' values the second source alone sets g. Its two candidates
differ in size and in phase. `ladder_law_tail.py fixed` solves with ω and k held, and `partner` compares g over the
tail's part with the zigzag's part at S₁ (step 6) over the tail's part (`data/ladder_law_partner.csv`):

| k | from ω | to ω | turns of g/tail | turns of the zigzag's part/tail | ln abs(g/tail) at the end | ln of the zigzag's part/tail there |
|---|---|---|---|---|---|---|
| 0.9 | 8 | 12 | −0.04 | −2.82 | −0.05 | 8.42 |
| 0.9 | 12 | 16 | −0.02 | −3.19 | 0.31 | 8.80 |
| 0.7 | 8 | 12 | −0.11 | −0.63 | −0.41 | 1.50 |
| 0.7 | 12 | 16 | −0.04 | −0.47 | 0.38 | 1.13 |
| 0.5 | 8 | 12 | −0.15 | −0.56 | −0.78 | 1.23 |
| 0.5 | 12 | 16 | −0.06 | −0.38 | 0.34 | 1.26 |
| 0.3 | 8 | 12 | −0.19 | −0.56 | −1.22 | 1.16 |

- **The second source is the tail.** From ω = 8 to 12 and from 12 to 16 g turns against the tail's part by at most 0.19
  of a turn, where the zigzag's part would turn by 0.38 to 3.2. For k = 0.8 and up the zigzag's part is also larger than
  g by a factor e² to e²⁹.
- **Next to solution 20** the size alone decides. There g is e^(−3.7) of the tail's part (below). The zigzag at S₁ has
  the same shape as the one at −S₀, so its part would carry the same amplitude, e^(4.6), and e^(0.5) from the exponents.
- *The tail's part carries a factor of its own,* the τ of the next paragraphs. Step 5 took it for a number of order 1.
- *A sign was wrong in the versions before 09:30 UTC, 26 December.* The zigzag's phase over the tail's had the sign of ω
  ln abs(t), and g that of −ω ln abs(t). With the sign put right the older runs at ω = 4, 6 and 8 no longer separate the
  two phases at k from 0.3 to 0.5: g turned by up to 0.24 where the zigzag's part turns by 0.32. The runs at 12 and 16
  do.

**A mixture of both partners fails.** With a free weight of the tail (`ladder_law_tail.py weight`,
`data/ladder_law_weight.csv`) the phase asks for 0.31 to 0.36 in eight of nine fits, when its remainder is written in
powers of ln ω. In powers of ln k it asks for 0.70 to 1.51, and the size asks for a negative weight in 15 of 18 fits. A
real mixture would have one weight for all. So this weight is a fitted number, and no law.

**The assumption of step 1, tested.** The solver's c is the length density of the curve, so each solved state gives the
true C(S) (`ladder_law_center.py along`). This is ω² times the change of the action ∫C²/(4S²)dS when the closed form
with the same L₂/ω² is replaced by the solved center:

| n | ω | S from −0.75S₀ to 0 | 0 to S₀ | above S₀ |
|---|---|---|---|---|
| 5 | 5.12 | +0.409 | +0.096 | −0.195 |
| 10 | 6.26 | +0.650 | +0.102 | −0.293 |
| 20 | 7.96 | +0.661 | +0.102 | −0.362 |
| 30 | 9.30 | +0.659 | +0.099 | −0.396 |
| 40 | 10.43 | +0.654 | +0.096 | −0.421 |
| 50 | 11.44 | +0.648 | +0.094 | −0.441 |
| 60 | 12.35 | +0.644 | +0.091 | −0.456 |
| 70 | 13.19 | +0.638 | +0.089 | −0.470 |
| 75 | 13.59 | +0.635 | +0.087 | −0.475 |
| 80 | 13.98 | +0.632 | +0.086 | −0.481 |
| 90 | 14.72 | +0.626 | +0.084 | −0.491 |
| 100 | 15.42 | +0.622 | +0.082 | −0.500 |

The action is changed by numbers below 0.7 that hardly move while ω² grows by a factor of 4 from 10 to 70. So the center
misses the closed form by order 1/ω², and no term of order ω in the two conditions comes from there. Below −0.75S₀ this
was not measured. *Status:* numerical evidence for S between −0.75S₀ and 18.

**The remainders do not settle.** If a form is right to the order it claims, the slope of its remainder in ln ω tends to
a constant. Between solutions five apart (`ladder_law_center.py slopes`):

| n | ω | zigzag, size | phase | tail, size | phase | all zigzags, size | phase |
|---|---|---|---|---|---|---|---|
| 10 to 15 | 6.72 | 5.08 | 4.23 | 4.49 | −2.60 | 5.64 | 3.79 |
| 15 to 20 | 7.57 | 4.28 | 4.76 | 3.51 | −2.85 | 4.72 | 4.35 |
| 20 to 25 | 8.31 | 3.68 | 5.15 | 2.73 | −3.02 | 3.98 | 4.84 |
| 25 to 30 | 8.98 | 3.17 | 5.46 | 2.05 | −3.13 | 3.35 | 5.29 |
| 30 to 35 | 9.59 | 2.71 | 5.71 | 1.44 | −3.19 | 2.76 | 5.70 |
| 35 to 40 | 10.16 | 2.30 | 5.90 | 0.87 | −3.21 | 2.21 | 6.09 |
| 40 to 45 | 10.69 | 1.92 | 6.06 | 0.34 | −3.19 | 1.68 | 6.44 |
| 45 to 50 | 11.19 | 1.57 | 6.19 | −0.16 | −3.14 | 1.15 | 6.77 |
| 50 to 55 | 11.67 | 1.24 | 6.30 | −0.64 | −3.05 | 0.62 | 7.07 |
| 55 to 60 | 12.13 | 0.91 | 6.38 | −1.12 | −2.94 | 0.06 | 7.35 |
| 60 to 65 | 12.56 | 0.61 | 6.42 | −1.58 | −2.82 | −0.51 | 7.57 |
| 65 to 70 | 12.99 | 0.34 | 6.44 | −2.00 | −2.69 | −1.11 | 7.75 |
| 70 to 75 | 13.39 | 0.11 | 6.51 | −2.38 | −2.47 | −1.71 | 7.95 |
| 75 to 80 | 13.78 | −0.18 | 6.50 | −2.81 | −2.30 | −2.45 | 8.02 |
| 80 to 85 | 14.16 | −0.43 | 6.52 | −3.20 | −2.07 | −3.22 | 8.07 |
| 85 to 90 | 14.53 | −0.65 | 6.45 | −3.57 | −1.90 | −4.07 | 7.93 |
| 90 to 95 | 14.89 | −0.87 | 6.47 | −3.94 | −1.63 | −5.03 | 7.74 |
| 95 to 100 | 15.24 | −1.10 | 6.45 | −4.31 | −1.35 | −6.14 | 7.33 |

The slope of the size falls steadily with ω in each form, by 0.6 to 1.2 per unit of ω, and it passes through zero in the
tail form near ω = 11. The third pair of columns takes the sum over all zigzags S_m = −S₀ + iπm/(2B), with the signs
(−1)^m of the half periods, as the partner. It drifts in the same way. **So no choice of partner is what is missing.**
Common to all three is the source at −S₀, whose amplitude 𝒦(ℓ) step 4 only assumes.

*Conjecture:* 𝒦 causes the drift. The reason given for it was an estimate by hand, a term L²/(24(S + S₀)) in −d ln f/dS
with L = ln(4/(B(S + S₀))), which would make ln 𝒦 a cubic in ℓ. **That estimate was wrong.** The next order of step 2 is
worked out below, and on the solved centers it is 11 to 180 times smaller. The conjecture is left without a reason. Its
test stays as it was written.

*What would refute it* (`ladder_law_center.py cause`, written 02:52 UTC, 26 December, before 80 to 100 were solved). If
𝒦 is the cause, the size remainder must go on as a cubic in ℓ. If a term of order ω is missing in the exponent, it must
go on as 1, ln ω, ω. Both are fitted to solutions 30 to 50, where they agree to 10⁻⁴. The conjecture is refuted if at
100 the remainder lies nearer to the second in both forms, and supported if it lies nearer to the first in both.
Otherwise, or if the last step in M moves it by more than a quarter of the distance, nothing is decided. Solution 75 had
been solved at M 57 before this was written, so it does not count.

| n | form | cubic in ℓ | with ω | halfway | solved |
|---|---|---|---|---|---|
| 75 | zigzag | 10.0061 | 9.9928 | 9.9994 | 9.9993 |
| 75 | tail | 8.6587 | 8.6497 | 8.6542 | 8.6457 |
| 100 | zigzag | 9.9448 | 9.8947 | 9.9197 | 9.9207 |
| 100 | tail | 8.2548 | 8.2139 | 8.2343 | 8.2014 |

*Result at 100: nothing is decided.* The remainder of the zigzag form lies nearer to the first, that of the tail form
nearer to the second. This tests the cubic and not 𝒦(ℓ) itself: a free function of ℓ can follow any single curve.

*A test off the list, written at 03:02 UTC before it was run.* At fixed ω and k far below the solution's, the source at
−S₀ leads. Then ln|g/tail| less the size condition is ln 𝒦, read at small S. It is measured at ω = 4, 5 and 6 for k from
0.05 down to 0.012, so ℓ reaches from 5.1 past the 6.8 of solution 100. Step 4 allows ln 𝒦 = p ln ω + f(ℓ) with one
number p. It is refuted if the distance between the curves of two ω changes with ℓ by more than 0.5 and by more than
twice the change from J 160 to 240. If it holds, f(ℓ) can be compared with the cubic.

*Result: undecided, because the measurement is too coarse* (`ladder_law_tail.py offlist`,
`data/ladder_law_off_list.csv`). The rule allows a change of 0.5, or of twice the change from J 160 to 240. That change
reaches 1.55, so only a change above 3.11 could have refuted the form. The three pairs of ω give 0.63, 0.32 and 0.03.
These are the values with the corrected tail. With the wrong one the result was the same, undecided.

| ω | values | ℓ | ln 𝒦 | mean |
|---|---|---|---|---|
| 4 | 12 | 5.07 to 6.50 | 1.27 to 2.82 | 2.26 |
| 5 | 7 | 5.30 to 6.12 | 2.04 to 3.54 | 2.96 |
| 6 | 4 | 5.48 to 5.70 | 3.04 to 4.15 | 3.65 |

- The rows reach less far than planned. At ω 6 only k = 0.05 and 0.04 can be read, at ω 5 only down to 0.03 or 0.022.
  For smaller k the peak that gives S jumps above 0.5, and such rows never counted.
- *ln 𝒦 grows with ω here,* by more than its scatter from ω 4 to 6. No trend with ℓ shows beyond the scatter.
- With 25 harmonics in the place of 17, at ω 5 and J 240, ln 𝒦 moves by at most 0.02.

*Status:* the slopes are numerical evidence, their cause is not known.

**The next order of step 2, on the solved centers** (`ladder_law_source.py order`, `data/ladder_law_next_order.csv`).
Write −d ln f/dS = ω²v₀ + ωv₁ + v₂ + … . The mean of each v over a period follows, order by order, from averages of the
center's own c and its derivatives. On the solved centers of 20, 50 and 75 this gives the rate of ln f per unit of ln y
at order 1, y = S + S₀:

| y/S₀ | rate at 20 | at 50 | at 75 | the estimate by hand, 20 to 75 |
|---|---|---|---|---|
| 0.5 | −0.126 | −0.116 | −0.113 | 1.4 to 1.6 |
| 0.3 | −0.087 | −0.079 | −0.077 | 1.7 to 1.8 |
| 0.2 | −0.064 | −0.055 | −0.053 | 1.9 to 2.1 |
| 0.1 | −0.039 | −0.030 | −0.026 | 2.3 to 2.5 |
| 0.05 | −0.024 | −0.019 | −0.016 | 2.7 to 3.0 |

With these three orders the mean of the equation over a period must vanish up to terms of order 1/ω. In units of ω²
there is 0.80 left at 20, 0.57 at 50 and 0.48 at 75, at y = 0.5S₀, which falls like 1/ω. `check --mutate=next_order`
puts an estimate made by hand in its place and fails.

**The source is not at −S₀ but next to it** (`ladder_law_source.py points`, `data/ladder_law_source.csv`). The solved
center is smooth at S = −S₀. It is singular at a pair of points −S₀ + S₀Y/ω, one above and one below the real line:

| n | ω | Y | spread | abs(Y·L) | added to the size | zigzag size left | tail size left |
|---|---|---|---|---|---|---|---|
| 20 | 7.96 | −1.16 ± 1.52i | 0.29 | 13.21 | 2.26 | 6.64 | 6.12 |
| 30 | 9.30 | −1.06 ± 1.35i | 0.09 | 12.48 | 2.54 | 6.89 | 6.22 |
| 40 | 10.43 | −0.96 ± 1.37i | 0.03 | 12.49 | 2.79 | 6.93 | 6.10 |
| 50 | 11.44 | −0.97 ± 1.25i | 0.04 | 12.10 | 2.84 | 7.04 | 6.06 |
| 60 | 12.35 | −0.88 ± 1.27i | 0.03 | 12.02 | 3.04 | 6.93 | 5.80 |
| 70 | 13.19 | −0.85 ± 1.26i | 0.03 | 11.98 | 3.15 | 6.84 | 5.56 |
| 75 | 13.59 | −0.90 ± 1.22i | 0.04 | 12.00 | 3.10 | 6.90 | 5.55 |
| 80 | 13.98 | −0.86 ± 1.22i | 0.03 | 11.88 | 3.18 | 6.82 | 5.39 |
| 90 | 14.72 | −0.83 ± 1.20i | 0.03 | 11.80 | 3.26 | 6.71 | 5.13 |
| 100 | 15.42 | −0.82 ± 1.20i | 0.04 | 11.81 | 3.33 | 6.59 | 4.87 |

- *The distance is S₀/ω divided by a logarithm.* Near −S₀ the exponent of a disturbance is y²ω²L²/(4π²S₀²) in leading
  order, with y = S + S₀, L = ln(4/(By)) and C² = 2yL²/π². In units of Y it is Y²L²/(4π²). Step 2 must fail where this
  is of order 1, and there the center is singular: abs(Y·L) falls slowly from 12.5 at solution 30 to 11.8 at 100, so the
  exponent there falls from 4.0 to 3.5 in size.
- *So 𝒦 has no power of ℓ in its exponent, to leading order.* If Y·L stays bounded for ℓ → ∞, as these numbers suggest,
  the action up to it is bounded, and ln 𝒦 can grow only like ln ℓ. This is a formal argument on top of numbers. It
  speaks against the cubic of the conjecture above.
- The spread is the change between two ranges of powers. Below solution 20 the powers do not give the points well.
- *Its cost in size* is the change of the size condition when the action starts at the upper point and not at −S₀. It
  grows by about 1.8 per unit of ln ω and removes no drift: without it the size remainder of the tail form still goes
  from 6.1 at 20 through 6.2 at 45 to 4.9 at 100.
- *Status:* numerical evidence, solutions 20 to 100. Step 4 can now be stated with the true points, but 𝒦 itself has not
  been measured.

**One amplitude for both zigzags.** At S₁ + y with y of order |S₁|/ω the equations of step 4 are the same with −S₁ in
the place of S₀. So the zigzag at S₁ has the amplitude 𝒦(ℓ₁) of the same function at ℓ₁ = ln(ω/(BS₀ − iπ/2)), where ℓ =
ln(ω/(BS₀)), and the remainder of the zigzag form is ln 𝒦(ℓ₁) − ln 𝒦(ℓ). *Status:* a formal scaling argument. 𝒦 is one
function of one variable. It could be computed once, from the late terms of the inner equations' own series in 1/y, at
real ℓ and at ℓ₁. Then neither form would need a fitted remainder of its own beyond powers of ω. This was not done, see
the open question below.

**The two parts apart, next to the solutions** (`parts`, `data/ladder_law_parts.csv` and
`data/ladder_law_parts_at_solutions.csv`). The size and phase conditions fix the balance only up to two unknown numbers,
the tail's own factor τ and the source's amplitude 𝒦. Both can be measured at the ω of a solution, from solves with the
shape held. A little below the solution's ℓ the tail leads, and g over the tail's part is τ. A little above it the
source leads, and g gives 𝒦.

*The tail's side.* τ is a straight line in α² within its spread, so it can be taken to the solution's own shape. There g
= 0, and the balance −τ = 𝒦·exp(size and phase conditions) gives 𝒦:

| n | ω | ℓ | ln abs(τ) | turns of τ | ln abs(𝒦) | turns of 𝒦 | ln abs(𝒦), source taken out | turns | ln abs(𝒦) from above | turns |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 4.5356 | 4.317 | −2.34 | 0.266 | 2.84 | −0.072 | – | – | 3.46 | −0.091 |
| 5 | 5.1157 | 4.747 | −2.52 | 0.074 | 3.66 | −0.225 | – | – | 1.97 | −0.543 |
| 8 | 5.8409 | 5.126 | −3.40 | −0.034 | 3.63 | −0.286 | 3.52 | −0.232 | 3.56 | −0.191 |
| 12 | 6.6483 | 5.437 | −3.91 | −0.043 | 3.79 | −0.245 | 3.98 | −0.241 | 3.95 | −0.249 |
| 16 | 7.3432 | 5.647 | −3.78 | −0.071 | 4.33 | −0.231 | 4.32 | −0.244 | 4.32 | −0.240 |
| 20 | 7.9626 | 5.804 | −3.75 | −0.127 | 4.63 | −0.250 | 4.62 | −0.248 | 4.62 | −0.252 |
| 28 | 9.0488 | 6.033 | −3.73 | −0.187 | 4.98 | −0.247 | 4.99 | −0.248 | – | – |

These ln abs(τ) and ln abs(𝒦) are readings at S/S0 = 0.16 to 0.69 (the solves hold J 400, 28 at J 480), not values at
S/S0 = 0: a reading moves with S/S0 by an amount of order 0.3 to 0.9. Taken to S/S0 = 0 with the mode factor A
(notes/SQRTLAW.md), ln abs(τ) at 8, 12, 16, 20 and 28 is −3.72, −4.00, −4.13, −4.15 and −4.15 from these solves and
−3.69, −3.95, −4.08, −4.14 and −4.14 from the tangent readings (with the terms in ω of 𝒦 and τ), and the 𝒦 columns
move with it by the same amount. The two differ by +0.04 to +0.055 at 8, 12 and 16, which the line in α² through two
rows can miss, and not beyond 0.011 at 20 and 28. Which is right is undecided (notes/ARMS_APART.md).

At solutions 12 and 20 the angle of 𝒦 is a quarter turn backward: 𝒦 = −i·abs(𝒦). There the phase condition needs no
constant beyond the angle of τ:

```math
\tfrac12\bigl(\text{phase condition}\bigr)=n-\tfrac54+\frac{\arg\tau}{2\pi}.
```

*A test of the balance itself, written at 09:17 UTC before the solves on the other side were run* (commit 98471866f). If
g is the sum of two parts that vary smoothly in ℓ, then 𝒦 read from above must meet this 𝒦 at the solution. At ω =
7.9626 the shape is held at ℓ = 5.9, 6.0 and 6.1, and at ω = 6.6483 at ℓ = 5.54, 5.64 and 5.74. A straight line through
the three values of ln 𝒦 is taken to the solution's ℓ. The balance is refuted there if it misses ln|𝒦| = 4.634 or 3.788
by more than 0.2, or the angle −0.004 or 0.160 turns by more than 0.03.

*Result: the size passes at both, the angle fails as written and passes with the sign put right.* The angles −0.004 and
0.160 of the rule were made with the wrong sign of the phase condition. The conditions of step 5 use the angle ω ln
abs(t), and the solver's harmonics use −ω ln abs(t), as `late` does. So the source over the tail turns by +1/2 of the
phase condition, in turns. The linear equations fix this sign without any of these solves: with the other one the
source's own phase would contain the tail's Γ(1 + iω) twice (`check`, `--mutate=sign`). With the right sign:

| | ω = 7.9626: ln abs(𝒦) | turns of 𝒦 | ω = 6.6483: ln abs(𝒦) | turns of 𝒦 |
|---|---|---|---|---|
| from the tail's side and g = 0 | 4.63 | −0.250 | 3.79 | −0.245 |
| from above, first ℓ (5.9; 5.54) | 4.63 | −0.253 | 3.98 | −0.251 |
| from above, second ℓ (6.0; 5.64) | 4.63 | −0.254 | 4.02 | −0.251 |
| from above, third ℓ (6.1; 5.74) | no solve | | 4.03 | −0.254 |
| from above, taken to the solution | 4.62 | −0.252 | 3.95 | −0.249 |

The solve at ℓ = 6.1 above solution 20 did not converge. So g is the sum of two parts there. The two ways agree at the
solutions to 0.17 and 0.01 in ln of the size, and to 0.004 and 0.002 of a turn.

- *What −1/4 suggests.* The inner problem at −S₀ (below) has real coefficients, and a jump of a real series is i times a
  real number. This is an argument and not a derivation: the solves gave the number first.
- *What stays unexplained is the size.* ln abs(𝒦) grows from 3.95 to 4.62 between these two solutions, mostly with ω: at
  one ω it moves by at most 0.04 when ℓ grows by 0.1. No formula for it is given here.

*A forecast from the quarter turn, written at 09:31 UTC before any of these solves was read* (commit fd38ff962). It
assumes that arg 𝒦 is exactly −1/4 of a turn at every solution, with no drift. Two values fixed that number, those at 12
and 20. The value −0.225 at 5 was seen before too, and it is off by 0.025. If −1/4 holds, the angle of τ is 5/4 of a
turn more than what is left of the phase condition. That gives 0.087 of a turn at solution 3, 0.003 at 8, −0.090 at 16,
−0.189 at 28 and −0.240 at 36. It is refuted if one of them is off by more than 0.03.

*Result: it fails as committed. It misses at 3 and 8 and passes at 16 and 28. 36 was not read.* Two solves were tried
for the second shape at 36. The one at ℓ = 6.067 (M 41, J 550) did not converge. The one at 5.897, chosen in its place
at 10:22 UTC, was still running at 11:40, the end fixed for it. One shape gives no line in α², so 36 has no value.

| n | turns of τ, forecast | read | off | within 0.03 | with the source taken out | off |
|---|---|---|---|---|---|---|
| 3 | 0.087 | 0.266 | 0.178 | **no** | – | – |
| 8 | 0.003 | −0.034 | −0.036 | **no** | 0.021 | 0.018 |
| 16 | −0.090 | −0.071 | 0.019 | yes | −0.085 | 0.006 |
| 28 | −0.189 | −0.187 | 0.003 | yes | −0.187 | 0.002 |

- *What was wrong at small ω.* A little below the solution's ℓ the source is not yet small. At the nearest shape used
  the source's part has 0.76 of the size of the tail's at solution 3, 0.27 at 8, 0.06 at 16 and 0.02 at 20, by the size
  condition. The last two columns take it out: 𝒦 is held fixed over the shapes below the solution, and the reading is
  repeated until 𝒦 stands. This was done after the forecast was scored. At 3 and 5 it does not converge.
- *A new statement, made after the runs.* With the source taken out, the angle of 𝒦 is −0.232 at 8, −0.241 at 12, −0.244
  at 16 and −0.248 at 20 and 28. It drifts toward −1/4 as ω grows and is not −1/4 at every solution.
- *Both sides agree on the size.* With the source taken out, ln abs(𝒦) from below and from above differ by at most 0.04
  at 8, 12, 16 and 20.

*A second forecast, for the size, written at 09:38 UTC before a value of 𝒦 at 28 or 36 was read.* The source starts at
its own singular point next to −S₀, and the way from there to −S₀ adds 2.26 to ln abs(𝒦) at solution 20, 2.51 at 28 and
2.65 at 36 (`ladder_law_source.csv`, between its rows). If the amplitude at that point is one number for all solutions,
it is 4.62 − 2.26 = 2.36, and ln abs(𝒦) is 4.87 at 28 and 5.01 at 36. If 𝒦 goes like a power of ω instead, the values at
12 and 20 give ω^3.7, so 5.09 at 28 and 5.46 at 36. Each is refuted if the value at 36 is off by more than 0.22, half
the distance between the two.

*Result: undecided.* The value at 36 decides, and it was not read. At 28 the size is 4.98 from the tail's side and 4.98
at the one shape above the solution (ℓ = 6.133). This is halfway between 4.87 and 5.09, so it favors neither.

*What is still unexplained:*

- The size of the source: ln abs(𝒦) grows from 3.5 at solution 8 to 5.0 at 28, and no formula for it is given.
- Why the angle of 𝒦 tends to −1/4 of a turn. The real coefficients of the inner problem are an argument for it and not
  a derivation.
- Solutions 3 and 5. Taking the source out of the shapes below them does not converge, so there 𝒦 is known only from
  readings that mix the two parts.

**Open question: the amplitude of the source at −S₀.** *A formal argument, not checked, and not carried out.* It could
give 𝒦(ℓ) without a fitted constant.

**1. The inner problem.** Near −S₀ put S = −S₀ + S₀Y/ω, κt = ω(ω/S₀)^(1/2) Q and c = (S₀/ω)^(1/2) G. Then t∂_t = ω(∂_ϑ +
2∂_Y) = ωD, and for ω → ∞ at fixed Y

```math
G_Y=GQ^2,\qquad Q_Y=(G^{-1}D)^2Q-Q^3 .
```

Neither ω nor S₀ is left. The one number enters where the solution meets the center's curve: Q² → 1/(2Y) − b cosh 2φ for
large Y, with b = e^(−ℓ).

**2. The amplitude.** The series of this one solution in powers of 1/Y diverges. 𝒦(ℓ) is its jump across arg Y = ±π/2,
where a disturbance goes like exp(Y²L²/(4π²) − iνY) with L = ln(4/(bY)). The coefficients of the series contain
logarithms of Y, so it needs a solver of its own.

**3. The power of ω, counted by hand.** The displacement keeps its size on the way out (the rate per ln y goes to 0 for
y → 0 in `ladder_law_next_order.csv`), and both sources arrive with ω^(−1/2). So the balance should hold no factor ω^p.

**4. The number that would test it.** From solution 50 to 100 the size remainder of the tail form goes from −8.90 to
−8.20. It is the logarithm of the tail's own factor less ln|𝒦|. If the tail's factor stays, ln|𝒦| must change by −0.70
from ℓ = 6.405 to 6.818. Its phase must change by −0.72, in radians.

**5. What speaks against it in this range.** The rows off the list, at ω 4 to 6, give ln 𝒦 of 1.3 to 4.1, growing with
ω. With a tail's factor of e^(−3) to e^(−4) the solutions need 4 to 5.5. So the corrections in 1/ω are not small at
these ω. Between 50 and 100 they could change ln 𝒦 by as much as the −0.70 itself.

*A cheaper test of the same step, written at 07:23 UTC before it was run* (`ladder_law_tail.py settle` and `settled`).
ln 𝒦 is measured off the list at one ℓ = 6.8 and at three ω: 7.96, 10.00 and 11.90, those of solutions 20, 36 and 55. If
𝒦 depends on ℓ alone for large ω, the three values must settle.

- *Why ℓ = 6.8.* The source can be read only where it leads the tail, below the ω of the solution with the same ℓ. At ℓ
  = 6.4 that is 11.4, at 6.8 it is 15.3.
- *The reading.* ln 𝒦 is ln|g/tail| less the size condition. Every power j of one solve reads the solution at its own
  place S, as long as its coefficient is above e²⁰. The value is the mean over one period π/ω of ln S about S = 0.5S₀,
  since the harmonics above the first leave a ripple S^(2iω) in g.
- *The error e* is the largest difference between three such means at ω 7.96: the one used, one about 0.3S₀, and one
  with 8 more harmonics.

| ω | M | J | used for |
|---|---|---|---|
| 7.96 | 33 | 610 | the value |
| 7.96 | 33 | 1080 | e, about 0.3S₀ |
| 7.96 | 41 | 610 | e |
| 10.00 | 41 | 900 | the value |
| 11.90 | 49 | 1160 | the value |

*History of the rule.* First committed in 6373c16f3 at 07:24 UTC. The powers and the reading were changed in 73a4baf5a
at 08:01, before any value was read. The limits and the cases below never changed. Two reasons:

- The first list had 15 solves with J from 388 to 870. Its first solve stopped, since it needed numbers up to e¹⁵⁰ and
  the solver's words hold e¹¹⁶. Now ln|g| is kept near 75, and one solve gives the whole period.
- While this was looked into, the tail's part in the program turned out to be wrong ("The tail's part with no free
  number", above).

*A third reading, added in 2d85f9576 at 08:18 UTC, also before any value was read.* g is not the amplitude of the first
harmonic alone. A disturbance carries the factor e^P(ϑ), with P = ωC/(2S)∫(c − C)dϑ from step 2. The solver's last power
holds a first harmonic only, so g mixes the amplitudes of all harmonics. That is the ripple. Dividing each power's row
of harmonics by e^P and taking the first harmonic undoes it, with no free number (`unmixed`).

- *Test where the tail leads* (ω 6.06, ℓ 4.1, J 480, one solve): ln|g/tail| goes up and down by 1.07 over the powers 380
  to 480. Without the mixing it only drifts, by 0.13, and its phase stays within 0.005 of a turn.
- *So this reading decides.* The rule is also applied to the mean over a period, and to the first version's mean of
  three powers near S/S₀ = 0.55, 0.50 and 0.45 (0.34, 0.31 and 0.27 for e). All three are given.
- *Expected from the mixing alone:* the mean of ln|g| over a period is too low by 0.82, 1.16 and 1.47 at the three ω. So
  the two old readings should miss 0.34 and 0.32 of the changes d₁ and d₂.

- *The rule.* Let d₁ and d₂ be the changes of ln 𝒦 from ω 7.96 to 10.00 and from there to 11.90. A correction 1/ω gives
  d₂/d₁ = 0.63, 1/ω² gives 0.51, a power of ω gives 0.77. The limit 0.2 on abs(d₂) comes from step 4: a correction 1/ω
  that changes ln 𝒦 by 0.2 from 10.00 to 11.90 changes it by 0.24 from there to solution 100, a third of the 0.70 to be
  explained.

| case | meaning |
|---|---|
| e above 0.07 and above a third of abs(d₂) | undecided: the reading is too coarse |
| abs(d₂) at most 0.2 | settled: 𝒦(ℓ) alone can be used at the solutions of the list |
| d₂/d₁ from 0 to 0.7 | settles, but the leading order alone does not hold at the solutions of the list |
| d₂/d₁ from 0.7 to 0.85 | like a power of ω: the count in step 3 is wrong |
| anything else | does not settle: step 4 is of no use in this range |

*How many digits a solve needs at ℓ = 6.8* (`digits`, `data/ladder_law_held_digits.csv`; measured at 09:09 UTC, 26
December, after the last change of the rule and before any ln 𝒦 at 6.8 was formed). One Newton step is taken from the
finished solve at ω = 7.96 with 610 powers, with and without an error of 10⁻³⁰ in every equation. The error alone moves
g by 1.4×10³⁹, and g is 4.1×10³⁹: 29.5 digits are lost. Solution 20 itself loses 29.7 with 185 powers. So the loss
belongs to ω and k, not to the number of powers. To read ln g to 10⁻³ a build must keep about 33 digits behind the
point, and 40 before it for g:

| build | digits behind the point | before it | at ℓ = 6.8 |
|---|---|---|---|
| double-double | 31 to 32 in all | | ends at its own noise; used for the way to ℓ only |
| 4 + 3 words of 64 bits | 77 | 57 | stopped by its own guard: the products need more room before the point |
| 6 + 4 words | 115 | 77 | finished once at ω 7.96 (M 33), stopped by the same guard with M 41 |
| 5 + 9 words | 96 | 173 | finished at ω 7.96 with M 41, no convergence at ω 10.00 |

*Result: undecided. The test was ended at 10:20 UTC on 26 December.* Solves at ω 7.96, 10.00 and 11.90 were tried with
the four builds of the table. Two of the five finished, both at ω 7.96, the one at ω 10.00 did not converge with any
build, the one at 11.90 was stopped on its way, and no value of ln 𝒦 at ℓ = 6.8 was read. One number was seen there: the
size of g at ω 7.96 to two digits, in the table of lost digits. The solves cannot settle the question with ω 7.96 alone.
So step 4 stays a formal argument, not checked.

**Why the remainders may not settle before solution 100.** This is reasoning and not a proof. The tail's disturbance is
linear only for S ≫ 1/(2B). Its jump is smaller than the disturbance itself only for x > πω/2, that is for S < ωC∞²/(2π)
(item 3 of step 3, with |1/Γ(−iω)| of order e^(πω/2)). With C∞² ≈ 1/(2B) the two ends are apart by a factor ω/(2π): 1.8
at solution 50, 2.2 at 75, about 2.5 at 100. Both forms need this factor to be large. By their own steps of ω² it
reaches 10 near solution 2000. So a miss at 75 or 100 refutes a form with its remainder. It does not refute the balance
of step 5 for n → ∞.

**Step 6, the zigzag at S₁, and which partner wins.** The zigzags at −S₀ + iπm/(2B) send disturbances too. Their size
against the tail's is, in the leading exponents, e^(0.0066ω² + 0.009ω) for m = 1 at k = 0.0275, with 0.0018, 0.0009 and
0.0005 in place of 0.0066 for m = 2, 3, 4. At ω = 6 the factor for m = 1 is only 1.4. For ω → ∞ it must win if its
amplitude is not zero, and the balance is then the first form: Φ(k) = −∫C²/(4S²)dS from −S₀ to S₁ replaces −E(k). Its
limits are k∞ = 0.02726 and a step of ω² of 1.932, 2% above the tail's. In the range that can be solved both partners
are of the same size, so neither form is exact there. Its amplitude is the function 𝒦 of step 4 at ℓ₁ (above), so no new
function enters.

The factor by which the zigzag at S₁ leads is 5 to 6 at solution 100 (ω near 15.4), and 10 only at ω near 18.

## What a proof that the list never ends would need

**In plain words.** Near S = 0 two exponentially small disturbances of the center arrive: one from the zigzag at −S₀,
with the amplitude 𝒦, and one from the tail at S = ∞, with a factor of its own. A center is a solution when their sum
vanishes (in the first harmonic; the higher odd ones are item 1 below). So the ratio tail/source must have the size 1,
and its angle Θ must be a fixed number plus a multiple of 2π.

- *The size condition* ties the shape number k to ω. It leaves one curve k(ω), and k(ω) → k∞.
- *The angle is what counts.* Along that curve Θ grows by exactly 2π from one solution to the next. Its leading part is
  πL₂ = 1.055πω², so Θ → ∞. By continuity it meets every multiple of 2π, so the list does not end. One more solution
  costs 1.895 in ω², on average.
- *The resonance* of the tail's own factor ("The tail's own factor, worked out", above) adds terms of the size √ω at the
  first order in α², one to Θ and one to the logarithm of the size. They turn slowly, once per 21.8 in ω. Both are small
  against ω², and their slopes are small against the slope of ω². So they move the places of the solutions. They do not
  change how many there are for large ω.
- *What could change the count* is a zero. If the tail's factor or 𝒦 vanished near the curve, Θ would not be defined
  there and could lose whole turns. A bound of their logarithms by o(ω²) excludes this.
- *Measured* at solutions 8 to 28 (numerical evidence): neither amplitude is near zero. ln of the size of the tail's
  factor is −3.5 to −3.8, and ln abs(𝒦) is 3.5 to 5.0. The angle of 𝒦 goes to −1/4 of a turn, and that of the tail's
  factor moves by −0.21 of a turn over these 20 solutions, while Θ turns 20 times.
- *So a proof needs no formula for the two amplitudes.* It needs these two bounds, for all orders in α², since α² is
  near 0.93 at the solutions and tends to 0.946. The first order alone is no bound. These are items 3 and 4 below. Item
  1 comes before them.

The count of turns around a rectangle makes this an argument that needs no curve k(ω):

Take the two sources of S₁ in the balance, P (tail, or the zigzag at S₁) and Q (zigzag at −S₀), as functions of k and ω.
Look at a long rectangle in the plane of k and ω, k₁ ≤ k ≤ k₂ around k∞ and ω_a ≤ ω ≤ ω_b.

- On the side k₁ Q is more than twice P, and on the side k₂ it is the other way round, because R′(k) ≠ 0 at k∞ (R′ =
  26.5, first form) multiplies ω².
- Along the sides the phase of P/Q moves by ω²·I(k), with I(k∞) = 3.25. So the winding number of S₁ around the rectangle
  grows like (ω_b² − ω_a²)·I/2π.
- The top and the bottom add a phase of at most ω²·abs(I(k₂) − I(k₁)) and lower orders. This is a small part of the
  sides' for a narrow rectangle. Each unit of the winding number is a zero, so the number of solutions grows without
  limit.

What this needs, in order:

1. For ω ≥ ω₀ and k near k∞ there is a center close to the separable one with S_ν = 0 for every odd ν ≥ 3, and it
   depends continuously on k and ω. *State:* **missing**, and the first obstacle: infinitely many conditions, uniformly
   in ω.
2. That center's rapidity continues to complex S up to a distance of order S₀/ω from −S₀ and S₁, and to S → ∞. *State:*
   missing; the separable part is explicit.
3. S₁ = P + Q with both exponents of step 2 of the derivation and errors of o(ω²) in ln P and ln Q. *State:* formal
   (step 2); the tail's part is proved for the heat equation (step 3). Its own factor is worked out at the first order
   in α² only, formally, and is O(√ω) there; a bound for all orders is **missing**.
4. The amplitude of the zigzag is not zero, and its logarithm is o(ω²). *State:* **missing**: a nonlinear problem with
   one parameter ℓ, the smoothing of a null zigzag.
5. No other source reaches the size of P and Q on the path used. *State:* missing; the exponents of the zigzags with m ≥
   2 are smaller.
6. R(k∞) = 0, R′(k∞) ≠ 0, I(k∞) ≠ 0. *State:* numbers of `ladder_law.py`; one-dimensional elliptic integrals, so
   interval arithmetic can certify them.
7. When every S_ν is zero the series converges, so the zero is a smooth solution. *State:* assumed: Borel summability of
   the center's series with S > 0 as its only singular line (Braaksma's theorem). The certificates of `proof/A_all.md`
   avoid it by bounding a convergent series directly, one solution at a time.

Bounds of o(ω²) suffice, which is much less than the law's own error (powers of ln ω). For each single n the winding
number of one cell, computed with interval arithmetic, would prove that a solution lies there. That proves any finite
part of the list, never the whole of it.

## What the flow says about the law

- The length of one period grows at the rate ∫κ² dl. So L₂, whose value at the solutions grows by about 2 from one to
  the next, is that growth rate at s = 0 in the units of step 2, and the action ∫C²/(4S²) dS is an integral over the
  squared length of a period.
- Both ends of the zigzag form's action are times at which the period has length 0: all its pieces are null. The law
  compares two such times.
- The area under half a period changes at the rate ∫κ dl, the difference of the largest and the smallest rapidity. This
  gives no condition on k.
- No conserved or monotone quantity was found that fixes k∞. It comes only from the equal size of the two contributions,
  Re ∫ = 0.
- Each corner of the triangle wave opens like the expanding hyperbola [1, after Theorem 11.1]. A disturbance of that
  hyperbola is the local problem behind the zigzag's amplitude, item 4 of the list above. It is not worked out here.

## Solutions above 100

### The solver

The fixed point now has 5 and 7 to 12 fraction words besides 4 and 6. `LADDER_WORDS=F,I` in the environment takes F
fraction words and I integer words (`ladder/src/main.rs` lists the sizes). Above 6 words the cosines and sines of the
harmonics come from series in big integers. The default output on solution 50 is byte for byte what it was.

The sizes 5,8 and 6,8 have 8 integer words, for the first steps from a leap. `LADDER_DRAFT=1` writes such a state once
a taken step is below the tolerance although the residual is not small enough. It is a start for a second solve, not a
solution. F + I is at most 19, the largest `Big<N>` of multidouble 10.10.0.

The parts of a step are combined before they grow past 2¹⁸⁸, whatever the number of integer words, since that growth
comes off the fraction words. More than 4 integer words serve only a large step. `check_ladder_limit.py` takes steps of
10⁷⁰ and 10¹¹² with enough words and with too few.

### Solved (`data/ladder_inf_high.csv`)

| solution | Δ | forecast | forecast off by | change with M 97 → 105 | with 20 more powers |
|---|---|---|---|---|---|
| 110 | 0.390708678795 | 0.390738 | +0.0075% | 2.1×10⁻⁹ | 3.3×10⁻²⁷ |
| 125 | 0.369000341138 | 0.369055 | +0.0148% | 5.2×10⁻⁸ | 4.7×10⁻²⁹ |

The forecast is `data/ladder_inf_beyond.csv`, stored before the solves. The changes are one step each, not bounds. The
phase of the center gives the numbers 110.002 and 125.004. On an Apple M5 Pro solution 110 took 16,000 s and its two
checks 19,200 s on 4 threads, with 6 fraction words, 4 integer words and at most 6.8 GB. Solution 125 took 22,400 s on 4
threads and 19,800 s on 8, with 7 and 4 words and at most 8.4 GB.

### How many words

The size of one Newton step is the error of the state it starts from, or of its own sums if those keep fewer words. So
the rounding floor of F fraction words is read from a state solved with at least F words. It is 10^(d − 19.27F), where d
belongs to the solution (`ladder_climb.py floor`, `data/ladder_inf_high_floor.csv`):

| n | steps measured | d |
|---|---|---|
| 75 | 5 | 59.05 to 59.63 |
| 100 | 2 | 78.86 to 79.07 |

d grows by 0.785 per solution from 75 to 100. A Newton step must be below 10⁻²⁰. With the floor kept below 10⁻²²:

| fraction words | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| up to solution | 69 | 94 | 118 | 143 | 167 | 192 | 216 | 241 | 265 |

Above 100 this extends the line through two solutions, so it is not measured there. At solution 100 (M 73, J 874) one
step takes 445 s with 6 words and 775 s with 8, on 4 threads of a shared Apple M5 Pro.

The command reads the logs of the second raw-data repository:

```sh
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
cd solver/inner_conv
python3 ladder_climb.py floor ../../../choptuik-large-d-raw2/I1326-k500-mm5/floor/floor{75,100}.log
```

## The limit of the step from the computed solutions alone

*Numerical evidence* (`step_limit.py`), without using 1.895. The solution's number is fitted as
n = ω²/step + p ω ln ω + q ω + r ln ω + s + …: 15 fits (three sets of powers, starting at solutions 5 to 30).

| list | step, median of the 15 fits | known limit |
|---|---|---|
| the 62 computed solutions | 1.970 (fits from 1.925 to 2.378) | 1.895 by the derivation |
| 6 planted lists of one fitted form and a small extra term | within 0.03% | 1.80, 1.95, 2.05 |
| 2 planted lists solving the derivation's two conditions with slow terms | 2.020, 1.969 | 1.895 |

The median of the computed list is 0.075 above 1.895. A planted list with limit 1.895 misses it by as much as 0.124, so
these fits do not tell the two apart. The accuracy of the stored ω matters too: moving each by its last change in the
data files puts the median between 1.933 and 2.012 (40 draws, not a bound). No single fit can be quoted: on those
planted lists they run from −2.2 to 7.2, and their means are 2.248 and 1.737. The median was taken as the result after
these numbers had been seen.

## Scripts, data and controls

The tables here were made with `ladder_newton.cpp` of 645e0ec79, built with `-DFL=4`, `-DFL=5` for solutions from 68 on
and `-DFL=6` from 91 on. The crate that replaced it solves by default in fixed point of 4 fraction words, and takes 6
only when the integer words overflow. The solutions from 68 on need 5 or 6, so `ladder_climb.py` and
`ladder_law_tail.py` run it in octo-double. Build it from the repository's root:

```sh
(cd solver/inner_conv/ladder && RUSTFLAGS="-C target-cpu=native" cargo build --release --locked)
```

| file in `solver/inner_conv/data/` | command in `solver/inner_conv/` |
|---|---|
| ladder_law_solutions.csv | `ladder_climb.py solutions OUT1 OUT2` |
| ladder_law_rungs.csv, ladder_law_second_a.csv | `ladder_climb.py rungs OUT ...` |
| ladder_law_noise.csv | `ladder_climb.py noise OUT 9,16,20 --exe=FILE` |
| ladder_law_words.csv | `ladder_climb.py words OUT 50 M49 FILE4 FILE6` |
| ladder_law_times.csv | `ladder_climb.py times LOG ...` with the logs of the chains, logs/logs.tar.gz of I1326-law2-mm5 in the raw-data repository |
| ladder_law_polish.csv | `ladder_climb.py polish OUT _TAGS n ... --exe=FILE` |
| ladder_law_weight.csv | `ladder_law_tail.py weight` |
| ladder_law_growth.csv | `ladder_climb.py growth OUT 12,14,16 17 12 --exe=FILE` |
| ladder_law_count.csv | `ladder_climb.py count OUT 5 5 13 0 --exe=FILE` |
| ladder_law_states.csv, ladder_law_shapes.csv | `ladder_law_tail.py states OUT` |
| ladder_law_forms_forecast.csv | `ladder_law_tail.py forms --first=2 --write` |
| ladder_law_forms_forecast_2_9.csv | `ladder_law_tail.py forms --first=2 --last=9 --to=25 --write` |
| ladder_law_forms_forecast_2_14.csv | `ladder_law_tail.py forms --first=2 --last=14 --to=25 --write` |
| ladder_law_forms_forecast_2_20.csv | `ladder_law_tail.py forms --first=2 --last=20 --to=100 --write` |
| ladder_law_remainders_2_20.csv | `ladder_law_tail.py remainders --last=20 --to=100 --write` |
| ladder_law_next_forecast_15_30.csv | `ladder_law_tail.py next --write` |
| ladder_law_next_forecast_15_50.csv | `ladder_law_tail.py next --first=15 --last=50 --write` |
| ladder_law_next_forecast_15_50_linear.csv | `ladder_law_tail.py next --first=15 --last=50 --linear --write` |
| ladder_law_marks.csv | `ladder_law_tail.py marks` |
| ladder_law_scores_2_9.csv, ladder_law_scores_2_14.csv, ladder_law_scores_2_20.csv | `ladder_law_tail.py score 2_9 (or 2_14, 2_20)` |
| ladder_law_bases.csv | `ladder_law_tail.py bases` |
| ladder_law_amplitude_2_9.csv | `ladder_law_tail.py amplitude --write` |
| ladder_law_amplitude_2_16.csv | `ladder_law_tail.py amplitude --last=16 --write` |
| ladder_law_two_parts.csv | `ladder_law_tail.py across STATE 150 7.25:9.25:0.25 --scale=0.8 --exe=FILE`, `6.75:4.75:-0.5` |
| ladder_law_partner.csv | `ladder_law_tail.py partner` |
| ladder_law_along.csv | `ladder_law_center.py along DIR` with the states of I1326-law-mm5 and I1326-law2-mm5 |
| ladder_law_cause_forecast.csv | `ladder_law_center.py cause --write` |
| ladder_law_residual.csv | `ladder_law_residual.py residual OUT 12 70 75 80 ...` |
| ladder_law_verdict.csv | `ladder_law_tail.py verdict` |
| ladder_law_settle.csv (not made, the test was ended) | `ladder_law_tail.py settle STATE 6.8 J1,J2,J3 --m=M --exe=FILE`, then `settled` |
| ladder_law_parts.csv, ladder_law_parts_at_solutions.csv | `ladder_law_tail.py parts FILES` with the solves kept by `settle --keep` |
| ladder_law_held_digits.csv | `ladder_law_tail.py digits STATES --exe=FILE` with a held solve kept by `settle --keep` and solution 20 |
| ladder_law_numbers.csv | `ladder_climb.py numbers` |
| ladder_law_source.csv, ladder_law_next_order.csv | `ladder_law_source.py points DIR`, `order DIR`, with full-digit states |
| ladder_law_off_list.csv | `ladder_law_tail.py offlist FILES` with the states of kk2 in I1326-law2-mm5 |
| ladder_law_slopes.csv | `ladder_law_center.py slopes` |
| ladder_law_resonance.csv, ladder_law_resonance_fits.csv | `ladder_law_resonance.py table`, then `fits` |
| ladder_law_fixed_unmixed.csv | `ladder_law_tail.py fixed FILE 12 600 13 75 0.99,0.95,0.9,... --exe=FILE --dd` |
| ladder_law_held.csv | `ladder_law_tail.py held DIR W J A1,A2 --exe=FILE` |
| ladder_law_centers.csv | `ladder_law.py centers DIR` |
| ladder_inf_high.csv | `ladder_climb.py high OUT LOG` with the states and the log of `I1326-k500-mm5/s110` in the second raw-data repository |
| ladder_inf_high_floor.csv | `ladder_climb.py floor LOG ...` with the floor logs of I1326-k500-mm5 in the second raw-data repository |
| ladder_law_forecast.csv | `ladder_law.py forecast --write` |
| ladder_law_far_forecast.csv | `ladder_law.py far --write` |
| ladder_inf_forecast.csv | `plot_ladder_inf.py forecast` |
| ladder_inf_center.csv | `plot_ladder_inf.py center FILES` |
| ladder_inf_beyond.csv | `plot_ladder_inf.py beyond`: a forecast of the period to solution 100,000, ω² = 1.89506 n + b √n + c with b and c fitted to solutions 50 to 100, stored before any solution above 100 was solved |
| step_limit_planted.csv | `step_limit.py planted` |
| ladder_law.svg, ladder_inf.svg | `plot_ladder_law.py, plot_ladder_inf.py` |

The files of forecasts stay as they were committed. `--write` on an existing one prints the largest difference instead,
now 4×10⁻⁵ at most, because the lower solutions were solved more accurately afterwards. It exits 1 above 10⁻⁴.

A solve is `ladder_climb.py leap OUT 21 49 --exe=FILE` (before 18 `walk` and `jump`), its steps are
`ladder_climb.py ladder OUT 21 57,65 0 --exe=FILE` and `ladder_climb.py again OUT 21 49 214 Jup --exe=FILE`.

Each check was seen to pass and, with its fault, to fail (2026-12-25, 21:32 to 21:34 UTC):

| check | exit | with the fault | exit |
|---|---|---|---|
| `step_limit.py --check` (1 Jan) | 0 | `--mutate=power`, `noise`, `list` | 1 each |
| `ladder_law.py check` | 0 | `--mutate=action`, `--mutate=shape`, `--mutate=index` | 1, 1, 1 |
| `ladder_law_resonance.py check` | 0 | `--mutate=ratio`, `cubic`, `size` | 1 each |
| `ladder_law_tail.py check` (again 26 Dec, 09:33 UTC) | 0 | `--mutate=gamma`, `path`, `action`, `partner`, `power`, `turn`, `sign` | 1 each |
| `ladder_law_center.py check DIR` | 0 | `--mutate=wrong_k`, `--mutate=period` | 1, 1 |
| `ladder_law_source.py check DIR` | 0 | `--mutate=next_order`, `digits`, `angle` | 1 each |
| `ladder_climb.py polish OUT _Jup 60`: moved by 9×10⁻²⁶ | 0 | the state of 55 at J 509 that the old stop rule had accepted: moved by 7×10⁻⁶ in ω, 3×10⁻⁵ in A | 1 |
| `ladder_climb.py residual OUT`: 1.5×10⁻¹⁴ | 0 | `LADDER_FAULT=1`, 10⁻⁶ in one product: 1.1×10⁻⁶ | 1 |
| a solve of the new solver | 0 | `LADDER_FAULT=2`, omega's weights left out of the elimination: no convergence, nothing written | 1 |
| `ladder_climb.py leap OUT 20 41` | 0 | `--off=1`, a start one solution too high: number 21.015, refused | 1 |
| `ladder_climb.py numbers` | 0 | `--off=1`, each state replaced by the next solution's | 1 |
| `ladder_law_residual.py check OUT 12` (26 Dec, 07:14 UTC) | 0 | `--mutate=plant`, one number of the state off by 10⁻¹¹ of itself; `--mutate=sign` | 1, 1 |
| `ladder_climb.py growth OUT 9 9 12`: off by 0.75, allowed 4 | 0 | `--mutate=loss`, the first rule: off by 22.85 | 1 |
| `ladder_climb.py solutions` for 1 to 11 | 0 | solution 9 at M 13 and J 70; the older solution 7 at J 80 | 1, 1 |
| `ladder_climb.py walk` | 0 | `--stay`, a start left at the solution below: refused | 1 |
| `ladder_climb.py count OUT 5 5`: −1 | 0 | a loop around two solutions: −2 | 0 |

## Reference

[1] H. P. Halldórsson, Self-similar solutions to the mean curvature flow in the Minkowski plane R^{1,1},
J. reine angew. Math. 704 (2015), 209–243, arXiv:1212.0276v2; abstract, introduction and Section 11 read here. The
curve is one of its exact solutions that are not self-similar.

[2] M. Rozali, B. Way, Gravitating scalars and critical collapse in the large D limit, JHEP 11 (2018) 106,
arXiv:1807.10283; Eq. (2.9), the oscillaton of the limit equations, read by a separate agent on #1326 and not for this
note.
