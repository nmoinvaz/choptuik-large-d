# The growth dots as tones of the echo-averaged background (#1326)

Status words as in [AGENTS.md](../AGENTS.md). L is a growth rate at D = ∞, lam' = L − 2 + iω its rate in the tone's own
frame, k the number of the echoing solution. The code is `solver/newmath/mode_tones.py` (python-flint, a state file as
argument, every control a `--mutate=`); its docstring gives each command and the CSV it writes. Every number below is in
one of those CSVs.

**Verdict.** (1) *Numerical evidence.* The averaged equation (the echo mean c0 of c, one harmonic of the tone) has the
dots as its tones. It gives every dot of solutions 2 to 12 and 15 to 0.064 to 0.154 in lam', and with the echoing part
of c added at second order to 0.005 to 0.064. The solution 20 forecast, committed before it was scored, missed the
float64 solves of nine tones by 0.0047 to 0.0147 (corrected) and 0.080 to 0.144 (averaged). (2) *Numerical evidence.*
The step of the ladder and its bend come out without a fit. The rising step in Im L is already in the averaged equation,
and the falling growth step needs the second-order term. With c0 taken from the exact curve alone (the elliptic-integral
G of the period law, no stored state) the frequency steps match the solved ones to 3.3% at solutions 6 and 10 and to
0.4% at solution 20, and the growth steps are 4 to 15% too large. (3) *Numerical evidence.* The list ends at k − 1 dots
because the averaged spectrum has nothing above the top tone, whose |lam'| u_s is 0.17 to 0.20 for every solution;
*conjecture* that this is a turning point of c0 leaving the disc of convergence. It is not derived. (4) Not done: the
WKB quantization condition (no turning point inside the series disc, section 4), the first order of dot 1's growing
miss, and the front dot, where the 2 × 2 block with its twin helps at solutions 6 and 10 and fails at solution 3.

## 1. Method

With v = u/(u + a) and θ = u d/du the averaged equation is

```math
(\lambda' + 2\theta)\chi = c_0 Q, \qquad (\lambda' + 1 + 2\theta)Q = 2 c_0 \chi_u, \qquad L = 2 + \lambda' - i\omega
```

on powers v⁰…v^J, with c0 the mean of c over the echo period. The tones are the eigenvalues that agree between J and
J − 8 (tolerance 3×10⁻³), Im lam' ≥ 0 and Re lam' > −1.5. They do not depend on a (fractions 0.5, 0.65 and 0.85 of the
series scale give the same six tones to 4 decimals at solution 6). J must grow with k: J 100 loses dots at solutions 9
and 10, J 130 does not (solutions 9 and 10 are in the table at J 130; 6 at J 110; 15 at J 145; 20 at J 260).

The second-order correction adds the harmonics ±2d, d = 1…3, of c as a coupling V between the families of the tone:
δλ = ⟨l|V(λ − H + 2idω)⁻¹V|r⟩/⟨l|r⟩. Averaging over a fast oscillation is a textbook method (Sanders, Verhulst and
Murdock, *Averaging Methods in Nonlinear Dynamical Systems*, 2nd ed., Springer 2007, Applied Mathematical Sciences 59,
ISBN 978-0-387-48916-2; the entry is checked at the publisher, the chapters are not read). This note claims no novelty
for the method; whether the closest prior treatment of an averaged mode equation exists is not recorded in
[LIT_REVIEW.md](LIT_REVIEW.md).

The solved lists give Im L in (0, ω]. The unfolding rule goes by growth: the first dot has Im L < ω, and each later one
takes the value ±im + 2mω nearest to the straight line through the two before it. It reproduces the folded swings of
chain_high.csv for solutions 12 and 15 and the hand-unfolded dots of solution 10 (`mode_tones.py check`).

## 2. Solved, averaged, corrected

Miss = |lam'_solved − lam'_tone|. Dot 1 is the lowest dot above the front. Table: `mode_tones_table.csv`; solution 20
has float64 solves for tones 10, 11, 13 to 19 only (`mode_tones_solved_20.csv`, the roots of `mode_field.py`'s
float64 pencil, block J 210, M 79, whose lowest rates are not converged).

| solution | dots | averaged miss | corrected miss | corrected, dot 1 | corrected, top dot |
|---|---|---|---|---|---|
| 2 | 1 | 0.117 | 0.0092 | 0.0092 | 0.0092 |
| 3 | 2 | 0.091 to 0.133 | 0.0114 to 0.0158 | 0.0114 | 0.0158 |
| 4 | 3 | 0.079 to 0.137 | 0.0111 to 0.0186 | 0.0186 | 0.0143 |
| 5 | 4 | 0.077 to 0.138 | 0.0115 to 0.0226 | 0.0226 | 0.0130 |
| 6 | 5 | 0.081 to 0.139 | 0.0100 to 0.0249 | 0.0249 | 0.0131 |
| 7 | 6 | 0.076 to 0.140 | 0.0081 to 0.0268 | 0.0268 | 0.0134 |
| 8 | 7 | 0.071 to 0.140 | 0.0078 to 0.0290 | 0.0290 | 0.0136 |
| 9 | 8 | 0.068 to 0.141 | 0.0068 to 0.0320 | 0.0320 | 0.0137 |
| 10 | 9 | 0.064 to 0.141 | 0.0120 to 0.0327 | 0.0327 | 0.0176 |
| 11 | 10 | 0.069 to 0.142 | 0.0061 to 0.0407 | 0.0407 | 0.0139 |
| 12 | 11 | 0.070 to 0.142 | 0.0058 to 0.0459 | 0.0459 | 0.0140 |
| 15 | 14 | 0.068 to 0.154 | 0.0054 to 0.0638 | 0.0638 | 0.0142 |
| 20 (9 tones) | 19 | 0.080 to 0.144 | 0.0047 to 0.0147 | not solved | 0.0147 |

The count of tones above the front one is k − 1 for every solution (*numerical evidence*, solutions 2 to 12 and 15; 20
has 19 tones in `mode_tones_forecast_20.csv`). Solution 15's forecast CSV was written after its solved dots were stored
in chain_high.csv, so it is not a blind test; solution 20's was committed before it was
scored.

Controls, each run as `mode_tones.py check --states=DIR --mutate=NAME` and each exiting 1 (plain: exit 0): `c1` and
`half` (c0 = 1 or half the background gives no tones), `fold` (the unfolding rule off), `recur` (a wrong series
recurrence) and `sign` (the correction's sign). The other commands carry their own: `leading --mutate=c1`,
`ends --mutate=shift`, `turning --mutate=c1`, `front --mutate=sign`, `graph --mutate=swap`.

## 3. The step of the ladder and its bend

Steps from dot j to dot j + 1, per rung, in `mode_tones_steps.csv` and `mode_tones_steps.svg`. Slope of the step per
rung (×10⁻³), over all rungs of the solution:

| solution | rungs | growth step: solved / corrected / averaged | Im L step: solved / corrected / averaged |
|---|---|---|---|
| 6 | 4 | −2.07 / −1.87 / +3.05 | 11.12 / 9.68 / 11.32 |
| 10 | 8 | −1.71 / −2.32 / +0.68 | 7.14 / 7.81 / 7.21 |
| 12 | 10 | −1.49 / −1.82 / +0.33 | 6.06 / 6.60 / 6.08 |
| 15 | 13 | −1.20 / −1.26 / +0.10 | 4.85 / 5.35 / 4.87 |

The rising frequency step is in the averaged equation, through the profile c0. The falling growth step is not: it needs
the echoing part of c at second order (*numerical evidence*).

**The elliptic route (no stored state).** For the exact center curve sin y = e^(−T) sin x the echo mean of c is
(2/π)√(1 − m) K(m), m = e^(−2T), and c0² = G(θ0 + βu)/G(θ0) with G(θ) = (4/π²)(1 − e^(−2θ))K(e^(−2θ))², θ0 = atanh of
the shape number of `ladder_law_states.csv`, β = ω²G(θ0)/2. `mode_tones.py leading` solves the averaged equation with
that c0 (`mode_tones_lead_6.csv`, `_10`, `_20`; score `mode_tones_lead_score.csv`):

| solution | Im L step vs solved | growth step vs solved | growth miss per dot |
|---|---|---|---|
| 6 | within 2.6% (1.041 to 1.076 against 1.069 to 1.085) | +13% (0.642 against 0.569 at rung 1-2) | +0.24 to +0.46 |
| 10 | within 3.3% | +8 to +12% | +0.14 to +0.48 |
| 20 | 0.4% (1.0097 against 1.0131 at 10-11; 1.0545 against 1.0504 at 17-18) | +4% | +0.32 to +0.49 |

The fall of the growth step per rung is right (−0.0018 against −0.0015 per rung at solution 20), and so is the rise of
the Im L step. The leading list lacks the top dot (one at solutions 6 and 10, two at 20), and J 170 at solution 6 and J
220 at 10 give the same lists: this is not a truncation. Solution 50 (J 480, 48 min, `mode_tones_lead_50.csv`) gives 45
tones with growth above 1.9 where the count would be 49: the top four (one to two at solutions 6 to 20) are missing from
the leading curve's list, as forecast ("fewer than 49"). Its growth step falls from 0.511 to 0.490 and its Im L step
rises from 0.968 to 1.042 along the list; there is no solved dot at solution 50 to score them against.

## 4. WKB: what fails

For χ = exp∫P du, (lam' + 2uP)² = 2c0²P gives P = [c0² − 2lam'u ± c0√(c0² − 4lam'u)]/(4u²), with turning points at
c0² = 4lam'u. For constant c0 = c∞ (c∞² = 1/G(θ0) = 3.35 at k = 10, 3.93 at k = 20) the turning point is
u_t = c∞²/(4lam'), at argument −70° to −90° and |u_t|/u_s = 5 to 17 (u_s = θ0/β, the distance to the singularity of c0
at u = −u_s). Where it fails:

* In the stored-state v-plane the roots of c0²(1 − v) = 4lam'av lie at |v| = 1.02 to 1.06, just outside the series disc.
  None is inside |v| < 0.95. No turning point is in the region the solution sees.
* With the closed-form c0² the roots of c0²(u) = 4lam'u (`mode_tones.py turning`, `mode_tones_turning.csv`) are at
  |u|/u_s = 3.3 to 25 and arguments −101° to −146°. They move off the constant-c0 estimate by tens of degrees, and c0²
  has a logarithmic branch point at u = −u_s, so every log sheet has its own turning points. Which sheet carries the
  connection for a given tone is not determined, so no quantization condition was derived, and nothing was predicted
  from it.
* The argument of the root reaches its minimum at the top tone for solutions 6, 10 and 20 (−141.8°, −143.9°, −146.4°)
  and rises again for the three rungs above it. With c0 = 1 it does not (control `--mutate=c1`, exit 1). *Numerical
  evidence* that the top tone is where the root leaves the disc; not a derivation.

The elliptic route above is the step prediction. The WKB route gives none.

## 5. Why the list ends at k − 1

The averaged spectrum with Re lam' > −4 has few eigenvalues: at solution 6, J 94, 102 and 110 give the same 12 (three
real ones, lam' = 0, two extras, and the tones from the front one to the top). The top tone is not J-limited and nothing
lies above it. The highest solved tone has |lam'| u_s between 0.172 and 0.196 for solutions 2 to 20
(`mode_tones_ends.csv`), falling slowly and monotonically with k (0.196, 0.187, 0.178, 0.175, 0.1738, 0.1728, 0.1719 at
k = 2, 3, 6, 10, 12, 15, 20). The leading curve's top tone at solution 50, which has no solved dots, is 0.1687, the
next value of the same fall (`ends --lead=`; the leading list's top is not the solved top, so this is a continuation,
not a score). `mode_tones.py ends --mutate=shift` (u_s of the next solution) fails the 12% bound (ratio
1.273 against 1.089 plain). A fixed |lam'|u_s of about 0.175 gives
N ≈ (0.175/u_s − ω)/1.04 ≈ k − 0.3. This is *numerical evidence* of the count and a *conjecture* for the reason; it was
fitted to the count's invariant, not derived, and it says nothing about why the constant is 0.175.

## 6. Why second order works, and why dot 1 gets worse

* The corrected miss is 0.07 to 0.18 of the averaged miss for middle dots and 0.09 to 0.125 for the top dots. The
  coupling |c_{±2}|/c0 at v = 0.5 saturates near 0.09 for k ≥ 5. Equal sizes fit a geometric series in the coupling
  (*conjecture*); the next order was not computed, so the small number is not identified.
* The top dot's corrected miss is 0.013 to 0.014 for every solution but 10, while dot 1's grows from 0.0092 (solution 2)
  to 0.0638 (15). The pole of dot 1's correction at the front tone's twin is at the distance 1.24, 1.19, 1.16, 1.14 from
  dot 1 for k = 6, 10, 15, 20 (averaged tones, `mode_tones.py front` machinery): it falls by 8% and the miss grows
  five-fold, so the nearest pole does not explain it. Open.

## 7. Which copy moves a dot

The harmonic 2d of c couples a tone to the copy of the ring of dots shifted by 2dω in Im L. `mode_copies.py table`
splits the second-order shift of each averaged tone by the copy it comes from (d = ±1, ±2, ±3; float64, solutions 2 to
6). Its sums give the corrected tones of `mode_tones_table.csv`, made by the other program, to 7×10⁻⁷; with
`--mutate=sign` or with too short a series (J 56 at solution 6) it exits 1. *Numerical evidence.*

| solution | the two nearest copies explain | all six explain |
|---|---|---|
| 2 | 87% | 92% |
| 3 | 77 to 79% | 87 to 88% |
| 4 | 60 to 83% | 76 to 90% |
| 5 | 50 to 82% | 70 to 91% |
| 6 | 46 to 80% | 69 to 92% |

"Explain" is 1 − |needed − pull|/|needed|, needed = the solved dot minus the averaged tone, lowest to highest over the
dots. The pulls of the two nearest copies are nearly opposite, each 7 to 48 times larger than their
sum (`mode_copies.svg`, solution 5). They cancel least at the top of the ring.

Counted from the top, the needed shift is nearly the same vector for every solution (`mode_copies_vectors.svg`, from
`mode_tones_table.csv`): 0.069 to 0.082 − (0.094 to 0.122)i
at the top dot (solutions 2 to 12 and 15). It turns down the ring and spreads: 0.032 to 0.073 − (0.085 to 0.114)i at the
second, −0.021 to 0.054 − (0.074 to 0.101)i at the fourth.

## 8. The front dot (L = 2 exactly)

The averaged front tone misses L = 2 by 0.261, 0.184 and 0.114 in lam' at k = 3, 6 and 10 (*numerical evidence*). Its
conjugate twin, shifted by 2iω through c₂, is 0.088, 0.068 and 0.061 away. The one-tone second-order sum is wrong by 0.6
to 1.1 because it contains the twin's pole (P/gap ≈ 0.9 to 1.1). Treating the two as a 2 × 2 block
(`mode_tones.py front`) gives misses 0.671 (worse), 0.113 and 0.0905; the sign control (`--mutate=sign`, miss 1.416)
exits 1, and so does the command itself at solution 3. The coupling product P is 0.089, 0.052 and 0.032 at k = 3, 6 and
10, about forty times (gap/2)², so the block's splitting √P (0.30, 0.23, 0.18) is not small against the front tone's own
distance to L = 2 (0.26, 0.18, 0.11). The block treats only the twin: the other poles of the front tone's second-order
sum are left in `rest`, and nothing shows the result is stable against them. So the miss falls by 39% at solution 6 and
21% at 10, which is the size a mirror-twin coupling can give, and it rises at solution 3. Not settled.

## 9. The states

The first 16 digits of each state's sha256 are in the logs `tab/tK.log` of the raw-data repository's folder
I1326-tones-dh170, and the states are in its `states/`. Those of solutions 8 to 11 are other files than the ones behind
`mode_field.csv` (M 25 or M 41).
