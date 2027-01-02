# The formulas of the project, in one place (#1326)

One page, one set of letters, one label per formula. Status words are those of [AGENTS.md](../AGENTS.md); "formal" is
kept where a note uses it. *Not merged* marks a source that is not in main. Nothing here is newly derived or
fitted: every formula is taken from the note named with it.

| I want | use |
|---|---|
| echo period of solution 1 at D | P1 (D ≥ 4); P2 (D 3.031 to 5×10⁴, most digits; failed its registered test); P12 (3 \< D ≤ 4) |
| echo period of solution k at D | P9 (k up to 50, D ≥ 4); P11 (toward D = 3) |
| echo period at large k or large D | P6 (D = ∞); P7 (the limit curve); P4 (solution 1) |
| critical exponent of solution 1 | C1 (D 4 to 35.8); C4 (D 3.0076 to 2000); C2 (large D) |
| growth rate of solution 1 | G5 (from D 5) |
| number of growing modes | G1 (with an echo); N5 (without) |
| growth rates of solution k at D = ∞ | G2; G3 (by hand, coarser) |
| a solution without an echo | N1 (D = ∞); N2 (every D > 3) |
| its growth rates at D = ∞ | N5 |
| where light rings end, and how many pairs | L1; L6 |
| turns of light on the stable ring | L7 |
| waves on a light ring | L2 (rate); L3 (where they stop growing); L8 (where the rings end) |
| nonspherical modes | S1 to S4 |

## Letters

| symbol | meaning | unit or normalization | other names and clashes |
|---|---|---|---|
| D | dimension of spacetime | taken as a real number | |
| n | D − 2, the dimension of the sphere |  | **clash:** in L6 n counts the small swings of a light ray in a half period; some papers in [LIT_REVIEW.md](LIT_REVIEW.md) use D − 1 or D − 3; in U1, n = D − 2 again, with time T and radius R |
| e | 1/(D − 2) | | the README and `LARGE_D.md` write ε. **Clash:** `pull_average.py` and `pull_strength.py` name two echo terms of the equations e2 and e3; they are not powers of e |
| ε | | | **clash:** 1/(D − 2) in P1 and C1; D − D_end in L3; 1 + ε is the cone's exponent in X1 |
| k | number of an echoing solution, 1 the critical one | | **clash:** `LADDER_LAW.md` also calls the *shape number* of its centre curve k (about 0.027) |
| Δ | echo period | a **full** echo, in ln(−t) or ln r | the rings (L2, L3) and `RING_MAP.md` use the **half** echo Δ/2, written T or T_h |
| ω | 2π/Δ | | |
| Δ∞, ω∞ | the values at D = ∞ | | of solution k where k appears |
| γ | critical exponent, mass ∝ (p − p*)^γ | | **clash:** γ_c is a field in `DERIVED_RATES.md` |
| λ | growth rate of a mode, e^(λτ) with τ = −ln(−t) | per unit of log scale | **clash:** rates per unit of the time of Reiterer and Trubowitz differ by a factor (F1343 corrects F1158: its rates of solution 2 at D = 4.13, 0.655, 1.036 and 1.685, are per unit of the solver's time; per unit of log scale they are 1.109, 1.753 and 2.851). λ is also a ring's multiplier in L3 |
| L | growth rate at D = ∞ (G2, G4) | as λ | **clash:** the angular number plus (D − 3)/2 (L2 to L4); ln(8/θ) in the notes on the centre's curve |
| λ' | L − 2 + iω, a rate in the tone's frame | | G2, G3 |
| l | angular number of a nonspherical disturbance | | |
| m | number of a growth dot or pair; 0 is the front |  | **clash:** a lower solution's index (N5), radial number of a wave (L3), whole number of a solution without echo (N1, N3), exponent of the period correction (P8, P9, with opposite signs), 2π²/F² in `LIMIT_CURVE_SECOND.md`, mass (L5); the mean of two rates (K1, K2); a further pair's number (L6); a tone's number (G3) |
| N | number of a solution without an echo | 1 is r² = (D − 2)/(D − 1) | **clash:** `no_echo_modes.csv` counts from 0, `no_echo_phase.csv` from 1; the solution r = 1 is number 0 in the first and 1 in the second. N = n/(2(1 − x)) in `CONNECTION_LAWS.md` is another quantity, and so is the order N in N1; −ν, the integral of G3 and N5 |
| j | count of a solution without echo | j ≈ N − (D − 2)/2 = m + 2 | **clash:** in N5 counted from 0; index of zeros (X4) |
| r | radius r/(−t) of a solution without echo on its light cone, also its drift rate |  | **clash:** the radius coordinate everywhere else; the coefficient of ln\|T\| in φ (U1); r_k = k − Φ/2π (G3) |
| Q | r²/(D − 2) |  | q = 1 − Q in N2. **Clash:** Q is a mode field in G2; q is b − a in X4 and a pole size in X5; the square of half the split of two rates (K1, K2); the second field of G2 is also Q |
| x | k/(D − 2) in the period laws | | **clash:** mean of 2(dφ/d ln r)² on a light cone (N4, X1, `MODE_TONES_FINITE_D.md`), a ring's r/(−t) (L1), x = kx/n (P9), the background's unknowns (G4) |
| u | a rescaled variable, different in every formula | | **clash:** (D + 6.6)/9.6 (P2); 1.7x/(x + 0.35) (P8); x/(x + c) (P9); ξ² (P7); outgoing coordinate (X1) |
| S | ω² times the similarity variable s | `LADDER_LAW.md` | **clash:** the angle a ray turns per half echo (L3). u, S and s of `LADDER_LAW.md` are three scalings of one variable |
| s |  |  | **clash:** √(D − 3) (P12); similarity variable (`LADDER_LAW.md`); strength of the pulsing (L6); exponent in X3; exponent of the merger (X6); half the split of two rates, √Q (K2) |
| t | time |  | **clash:** (√(r² + 8) − r)/2 (N1, N2); conformal variable of the resummation (P5); weight (1/6 − 1/k)/(1/5 − 1/6) (P14); the trace of a 2×2 block, with d its determinant (K1); the time T before the singular point in U1 |
| F | F(k/n) = Δ√n (P7) |  | **clash:** dφ/d ln\|t\| on the centre (`LADDER_LAW.md`); strength of a harmonic (L6); the equations (G4); F² averaged over an echo at the center gives J (G3, G7) |
| C | (D − 2)^(3/2) times the period step (P13) | | **clash:** 2πC(S) is a period of the centre's curve; compactness m/r (L5); C(n, s) (X3) |
| θ | | | **clash:** shape number's coordinate (P7, G3), u d/du (G2), a ray's rotation arccos(tr/2) (L3), a correction to the count (N3, N4), a phase (X5) |
| T | half an echoing period, Δ/2 (K1, K2, L2) | | **clash:** time before the singular point (U1); a sum of two rates (G5) |
| δ | frequency of a pair less the lock's own (K2) | | **clash:** the smallest n − m that locks (L6) |
| κ | coupling of a mode to its complex conjugate (K2) | | **clash:** fall of a ring's frequency with its amplitude (L6) |
| J | half the mean of F² at the center (G3, G7) | | **clash:** (n/2)Q/(1 − Q) (N4) |
| ν | the integral of the pair rule (G3) | | **clash:** a pair's frequency in the averaged background (K2); λ − 2 (N5) |
| h | half width of a lock in D (K2) | | |
| E | echo term of the count (G7) | | **clash:** E_1 in L3 |
| a₁ | first slope dL/de at e = 0 (C2, G4, S2) | | **clash:** a coefficient of the rational formula (P1), of B in P9 |
| A | amplitude of a solution at D = ∞ (P6) | | **clash:** A* in X5, the mode operator in G4 |

## P. The echo period

### P1. Solution 1, ratio of polynomials

```math
\Delta(D)=\frac{\sum_{i=0}^{8}a_i\varepsilon^i}{1+b_1\varepsilon+b_2\varepsilon^2},\qquad \varepsilon=\frac1{D-2}.
```

- Letters: a_i, b_i are numbers, [formula_coefficients.json](../solver/data/formula_coefficients.json).
- Range: solution 1, D ≥ 4. Fitted on 4 ≤ D ≤ 30.2.
- Accuracy: 4.3×10⁻⁹ on D 4.3 to 20, 10⁻⁸ on 20 to 30, 5.8×10⁻⁸ on 30.2 to 67.77 (never fitted).
- Fitted numbers: 11.
- Status: numerical evidence. The stored values are not the exact least-squares minimum (F394).
- Script: [formula_all.py](../solver/formula_all.py) `delta(D)`.
- Note, finding: [README](../README.md), [FORMULA_FORMS.md](FORMULA_FORMS.md); F394.
- Prior work: none cited for the form.

### P2. Solution 1, series on the cut

```math
\Delta=\sum_{j=0}^{56}c_j\,T_j(2\zeta-1),\qquad \zeta=u-\sqrt{u^2-1},\qquad u=\frac{D+6.6}{9.6}.
```

- Letters: T_j are Chebyshev polynomials; ζ maps the plane cut along D ∈ [−16.2, 3] to the unit disc; c_j are numbers,
  [formula_cut_refit_ns-18.2_K56_allrows.json](../hp/data/formula_cut_refit_ns-18.2_K56_allrows.json).
- Range: solution 1, 3.031 ≤ D ≤ 5×10⁴. Below D 3.02 it extrapolates and is off by 3×10⁻⁵ to 9×10⁻⁵.
- Accuracy: within 1.15 times the stored errors of 1411 points; 1.5×10⁻²³ on 118 direct solves (D 74 to 215), each left
  out of its own fit. The 1.15 is against the errors of the rows the fit used (its data commit); the later solve at D 5,
  with error 2.2×10⁻²⁰, lies 6.6×10⁻¹³ from the formula.
- Fitted numbers: 57.
- Status: numerical evidence. It failed its registered test (105 of 118 within 3 times the gap, bar 95 %). It is not a
  law and does not fix Δ(3).
- Script: [formula_cut_score.py](../hp/formula_cut_score.py) `load_formula`, `value`.
- Note, finding: [FORMULA_FORMS.md](FORMULA_FORMS.md); F777.
- Prior work: Ciulli and Fischer, Nucl. Phys. 24, 465 (1961); Frazer, Phys. Rev. 123, 2180 (1961).

### P3. Solution 1, power series in 1/D

```math
\Delta=\sum_{i=0}^{10}\frac{c_i}{D^i}.
```

- Letters: c_i are numbers (table in [FORMULA_FORMS.md](FORMULA_FORMS.md)); c0 = 1.6438931360, c1 = 10.374963996.
- Range: solution 1, fitted on 10 ≤ D ≤ 30.2.
- Accuracy: 1.6×10⁻⁸ on the fitted points. It is measured at fitted points only.
- Fitted numbers: 11.
- Status: numerical evidence.
- Script: [series_digits.py](../solver/series_digits.py) `series(c, x)`; `--check` compares the printed table.
- Note, finding: [FORMULA_FORMS.md](FORMULA_FORMS.md).
- Prior work: none cited.

### P4. Solution 1, two orders in 1/n

```math
\Delta=\Delta_\infty+\frac{\Delta_1}{n}+\frac{\Delta_2}{n^2},\qquad \Delta_\infty=1.6438937451,\;\Delta_1=10.37528,\;\Delta_2=-49.1685 .
```

- Letters: n = D − 2; Δ∞ is certified, 1.643893745125357514 ± 8.7×10⁻¹⁹.
- Range: solution 1, large D.
- Accuracy: Δ₂ lies in [−49.16867, −49.16780]; the error of the sum is the next order. At D = 1000, 10⁴ and 10⁵ the sum
  is 4.0×10⁻⁷, 9.8×10⁻¹⁰ and 8.2×10⁻¹¹ from the stored periods; at 10⁵ the printed digits of Δ1 are the limit.
- Fitted numbers: 0.
- Status: numerical evidence. `SECOND_ORDER.md` was not checked by a mathematician.
- Script: the scripts of [solver/inner_pert](../solver/inner_pert/) named in the two notes.
- Note, finding: [FIRST_ORDER.md](FIRST_ORDER.md), [SECOND_ORDER.md](SECOND_ORDER.md).
- Prior work: Ecker, Ecker and Grumiller, arXiv:2601.14358, and arXiv:2611.07007, as cited in `SECOND_ORDER.md`.

### P5. Solutions 1 to 7, series from D = ∞

```math
\omega(e)=\sum_{j\ge0}w_j\,e^j,\qquad \Delta=\frac{2\pi}{\omega},\qquad e=\frac1{D-2},
```

summed by Padé approximants in z = (t − 1)/(t + 1), t = √((e + A)/((1 − e)A)), A = −1/n_s.

- Letters: w_j come one after another from the field equations, a linear problem each; n_s is the nearest singularity.
- Range: solutions 1 to 7, from D 3.15, 4.33125, 6, 5.5, 6.25, 7.4, 9.3 up.
- Accuracy: solution 1 meets the solved period to 4×10⁻⁹ at D 4, 3×10⁻¹² at D 5, 3×10⁻²² at D 10. The spread over Padé
  orders is the stated uncertainty, not a bound. The three numbers are relative differences.
- Fitted numbers: 0.
- Status: numerical evidence.
- Script: [large_d_period.py](../solver/inner_conv/large_d_period.py) `value K D`; test table
  [large_d_period_test.csv](../solver/inner_conv/data/large_d_period_test.csv).
- Note, finding: [DERIVED_PERIOD.md](DERIVED_PERIOD.md); F1308 (solutions 1 to 4).
- Prior work: Ecker, Ecker and Grumiller, arXiv:2601.14358 (expansion in 1/(D − 1), convergence listed as open).

### P6. D = ∞, large k

```math
\omega_\infty^2\approx1.89506\,k+4.1174\sqrt k+6.9355 .
```

- Letters: 1.89506 = 8/(C²)′(0) is calculated from the centre's curve; the other two numbers are fitted to solutions 50
  to 100. The amplitude A² of solution k steps by 3.915 to 4.008 per solution in the solved states; no formula with
  constants is given for A² itself.
- Range: D = ∞, k above 50.
- Accuracy: stored as a forecast to k = 100,000, before any solution above 100 was solved. It is 8×10⁻⁷ from the stored
  forecast at k = 100 (6 decimals) and 1.4×10⁻⁵ from the solved state.
- Fitted numbers: 2.
- Status: numerical evidence.
- Script: [plot_ladder_inf.py](../solver/inner_conv/plot_ladder_inf.py) `beyond`; forecast
  [ladder_inf_beyond.csv](../solver/inner_conv/data/ladder_inf_beyond.csv).
- Note, finding: [LADDER_LAW.md](LADDER_LAW.md) (the form), [PERIOD_EVERY.md](PERIOD_EVERY.md) (the three numbers);
  F1098, F1105.
- Prior work: arXiv:1212.0276 and arXiv:1807.10283, as cited in `LADDER_LAW.md`.

### P7. The limit curve, no fitted numbers

```math
\Delta\sqrt{n}=F(k/n)\,\bigl[1+O(k^{-1/2})\bigr],\qquad n=D-2 .
```

At large x = k/n,

```math
F-16x-4\approx\frac{F^2}{4}\,e^{-(V-1)F/2-c},\qquad V=\coth V=1.199679,\qquad c=0.57165 .
```

- Letters: F(x) is fixed by two conditions, phase and size, on the exact curve of the centre.
- Range: large k and D at fixed x. F is least, 17.58, near x = 0.24; F√x → 4.564 at small x; F − 16x → 4 at large x.
- Accuracy: a limit; the miss at finite k falls like k^(−1/2). At large x the derived size of F − 16x − 4 is within 14 %
  at F = 150 and 12 % at F = 200; at F = 84 it is 0.2242 against 0.1663 ([TURNOVER.md](TURNOVER.md)).
- Fitted numbers: 0.
- Status: numerical evidence (F1214); the derivation is formal.
- Script: [limit_second.py](../solver/inner_conv/limit_second.py) `point --x`; table
  [limit_second.csv](../solver/inner_conv/data/limit_second.csv).
- Note, finding: [LIMIT_CURVE_SECOND.md](LIMIT_CURVE_SECOND.md), [TURNOVER.md](TURNOVER.md); F1211, F1214, F1254.
- Prior work: none cited.

### P8. 24 numbers on top of the calculated law

```math
\Delta=\Delta_{\rm law}\,e^{-m},\qquad m=\sum_{j=0}^{4}\sum_{i=1}^{\lfloor 6-j/2\rfloor}a_{ij}\,u^iv^j,\qquad
u=\frac{1.7x}{x+0.35},\quad v=\Bigl(\frac3k\Bigr)^{1/2},\quad x=\frac k{D-2}.
```

Form B needs no law: Δ = c₀ k^(−1/2) e^y with c₀ = 2π/√1.89506 and y a sum in the same variables.

- Letters: Δ_law is label P15; a_ij in [period_all_coef.csv](../solver/newmath/period_all_coef.csv).
- Range: k = 4 to 50 with x ≤ 0.5, and D = ∞. Also read at k = 3, 51 to 100 and, badly, 1 and 2.
- Accuracy: each solution left out of its own fit, 0.0085 % (k 4 to 50). Elsewhere 0.0056 % (4 to 11), 0.0086 % (12 to
  50), 0.037 % (51 to 100), 0.0071 % (k = 3), 0.11 % (k = 2), 2.2 % (k = 1). Solution 4 at D 5, outside the range, is
  off by 5.3 %.
- Fitted numbers: 24.
- Status: numerical evidence.
- Script: [period_all.py](../solver/newmath/period_all.py) `K D`.
- Note, finding: [PERIOD_ALL.md](PERIOD_ALL.md); F1242.
- Prior work: none cited.

### P9. Every solution, E010, E100, E030

```math
\Delta=B\,e^{m},\qquad m=\sum a_{ijl}\,u^iv^jz^l\;(i+l\ge1),\qquad
B=\sqrt{\Delta_\infty^2(1+a_1x)+(Ck/n^{3/2})^2},
```

```math
u=\frac x{x+c},\qquad v=\frac{(1/k_v+c_2/n)^p}{(1+c_2)^p},\qquad z=\frac{1+1/c_3}{1+n/c_3}.
```

- Letters: x = kx/n; kx and k_v are k or ω∞²/1.89506, chosen per form; c, c₂, c₃, p, a₁, C are the form's shape numbers;
  the correction vanishes at D = ∞.
- Range: k = 1 to 50, D ≥ 4. The fit has rows from D = 4 for solutions 1 and 3 only: from 4.13 for 2, 5 for 4, 6.25
  for 5, and higher above ([PERIOD_EVERY.md](PERIOD_EVERY.md), section 9). From k = 4 up, above x = 1.6 (k 4 to 11) or
  0.6 (k ≥ 12) the period is continued linearly in k.
- Accuracy: worst of the 3377 fitted rows: E010 0.0090 %, E100 0.0653 %, E030 0.0286 %. Of 3429 solved rows E010
  misses 32 by more than 0.01 %, all solved after the fit. 29 lie below the fitted D of their solution, the worst 8.40
  % (solution 5 at D 4). 3 lie inside it, at up to 0.0122 %. F1315 has five of the 29; solution 2 at D 4 is off by
  0.183 %.
- Fitted numbers: E010 45 coefficients and 6 shape numbers; E100 24 and 6; E030 30 and 4.
- Status: numerical evidence.
- Script: [period_every.py](../solver/newmath/period_every.py) `K D FORM`;
  [period_every_coef.csv](../solver/newmath/period_every_coef.csv).
- Note, finding: [PERIOD_EVERY.md](PERIOD_EVERY.md); F1273, F1315.
- Prior work: none cited.

### P10. The same without the table at D = ∞, E010s

```math
\omega_\infty^2=\sum_{p}b_p\,k^p,\qquad p\in\{1,\tfrac12,0,-\tfrac12,-1,-\tfrac32\},\qquad
\Delta_\infty=\frac{2\pi}{\omega_\infty},
```

then the form of P9.

- Letters: b_p = 1.8997355, 4.0317523, 7.3376883, −0.5345004, 3.5309948, −1.6570319.
- Range: k = 1 to 100 at D = ∞; finite D as P9.
- Accuracy: 0.0054 % in ω∞; 0.0096 % over the fitted rows.
- Fitted numbers: 6 for ω∞, then 45 and 6.
- Status: numerical evidence.
- Script: [period_every.py](../solver/newmath/period_every.py) `K D E010s`.
- Note, finding: [PERIOD_EVERY.md](PERIOD_EVERY.md); F1273.
- Prior work: none cited.

### P11. Toward D = 3, L35, L31, L303

The form of P9, refitted with rows below D = 4.

- Letters: as P9.
- Range: down to D 3.5 (L35), 3.1 (L31), 3.03 (L303).
- Accuracy: worst 0.036 %, 0.053 %, 0.21 % on the fitted rows; 15 %, 43 %, 34 % on the rows solved later.
- Fitted numbers: as listed per form in [period_every_forms.csv](../solver/newmath/period_every_forms.csv).
- Status: numerical evidence.
- Script: [period_every.py](../solver/newmath/period_every.py) `K D L35`.
- Note, finding: [PERIOD_EVERY.md](PERIOD_EVERY.md); F1273.
- Prior work: none cited.

### P12. Solution 1 for 3 \< D ≤ 4

```math
\Delta\approx1.752403+2.486429s+8.257623s^2-29.245836s^3+44.944706s^4-45.106964s^5+30.660868s^6
-12.653060s^7+2.349289s^8,
```

```math
\gamma\approx0.081437+0.285158s+0.634589s^2-1.439299s^3+1.261792s^4-0.547493s^5+0.097777s^6,
\qquad s=\sqrt{D-3}.
```

- Letters: s as above.
- Range: solution 1, 3 \< D ≤ 4, fitted on D 3.046 to 4. The limit at D = 3 is open.
- Accuracy: our points at D ≥ 3.04315 lie within 1.9×10⁻⁵ in Δ. Below the fitted range the solves lie under it by
  2.5×10⁻⁴ at D 3.03 and 1.2×10⁻³ at 3.02.
- Fitted numbers: 9 in Δ, 7 in γ.
- Status: numerical evidence.
- Script: [lowD_formula.py](../hp/lowD_formula.py), which needs the data of Ecker and coauthors cloned beside the
  repository.
- Note, finding: [LOWD_FIGURES.md](LOWD_FIGURES.md), [LOW_D_LIMIT.md](LOW_D_LIMIT.md); F495.
- Prior work: arXiv:1203.3766; Ecker and coauthors, arXiv:2602.10185 (their Δ ≈ 3.88 (D − 3)^0.15).

### P13. Even spacing

```math
\Delta(k+1,D)-\Delta(k,D)\approx C\,(D-2)^{-3/2} .
```

- Letters: C ≈ 15.3 at D 7 to 9, not constant (it rises toward 16).
- Range: solutions 2 and up at fixed D from 4 to 20. Solution 1 leaves the line below about D 6.
- Accuracy: the line through solutions 2 and 3 meets Δ of solutions 4 and up to 1.4 % ([PERIOD_ALL.md](PERIOD_ALL.md)
  section 8). Its steps are 3.629 at D 4, 1.848 at D 6 and 0.685 at D 10. At D 4 the next step is 3.6865, 1.6 % above
  the first (F1344). Solution 1 is off by −15.3 % at D 4. The values quoted are steps in Δ, not C.
- Fitted numbers: 1 (C); the power 3/2 has a formal argument.
- Status: numerical evidence; the power is formal.
- Script: [plot_spacing.py](../hp/plot_spacing.py) draws the steps.
- Note, finding: [EVEN_SPACING.md](EVEN_SPACING.md); F1211, F1243, F1344.
- Prior work: as tabulated in that note (Franzin and Smolić, arXiv:2101.05816; Lechner and coauthors, gr-qc/0112008;
  Bizoń and coauthors, arXiv:0905.3834; Trinh and Chapman, arXiv:1403.7182).

### P14. The pull between solutions

```math
P_k(h)=P_6(h)+t\,\bigl(P_6(h)-P_5(h)\bigr),\qquad t=\frac{1/6-1/k}{1/5-1/6},\qquad P=h^2-s^2 .
```

- Letters: P_5, P_6 are measured curves of solutions 5 and 6; h is the cubic through dots 2 to 6 run down one step; s
  the swing of dot 1.
- Range: solutions k = 7, 8, 9.
- Accuracy: 11 of 11 listed points within 0.0053 (bar 0.008); low by 0.003 to 0.008 below h = 0.45.
- Fitted numbers: 0 beyond the two measured curves.
- Status: numerical evidence.
- Script: [pair_pull.py](../solver/newmath/pair_pull.py); [pair_pull.csv](../solver/newmath/pair_pull.csv).
- Note, finding: [PAIR_PULL.md](PAIR_PULL.md); F1279, F1293.
- Prior work: none cited.

### P15. The calculated law at finite D

```math
\mathrm{Re}\,L=a_k,\qquad\mathrm{Im}\,L=2\pi\,(k+b(\omega)),
```

```math
L=\omega^2I_0-i\omega I_1+i\,\mathrm{Im}\ln\frac{\Gamma(n/2)}{\Gamma(n/2+\tfrac12+i\omega)\,2^{i\omega}\,
\Gamma(-i\omega)}+\frac{\pi\omega}2 .
```

- Letters: I_0, I_1 are integrals over the centre's curve (they depend on the shape number and ν = ω²/n); a_k and b(ω)
  are read from the solved states at D = ∞ and carried to finite D unchanged, which is assumed. This L is not the growth
  rate L of G2.
- Range: any k with a state at D = ∞, any D.
- Accuracy: worst over the stored rows: 7.0 % (k = 3), 5.6 % (4 to 11), 0.57 % (12 to 50).
- Fitted numbers: 0 at finite D; two numbers per solution are read from D = ∞.
- Status: formal at order ω; the errors are numerical evidence.
- Script: [limit_next.py](../solver/inner_conv/limit_next.py) `forecast K D`;
  [limit_miss_table.csv](../solver/inner_conv/data/limit_miss_table.csv).
- Note, finding: [LIMIT_CURVE_MISS.md](LIMIT_CURVE_MISS.md), [LIMIT_CURVE_LEFT.md](LIMIT_CURVE_LEFT.md); F1214.
- Prior work: none cited.

## C. The critical exponent

### C1. Solution 1, ratio of polynomials

```math
\gamma(D)=\frac{\tfrac12+\sum_{i=1}^{7}e_i\varepsilon^i}{1+f_1\varepsilon+f_2\varepsilon^2},\qquad
\varepsilon=\frac1{D-2}.
```

- Letters: e_i, f_i are numbers, [formula_coefficients.json](../solver/data/formula_coefficients.json). The leading ½ is
  fixed. These e_i are coefficients, not e = 1/(D − 2).
- Range: solution 1, D ≥ 4. Fitted on 4 ≤ D ≤ 30.2.
- Accuracy: 3.3×10⁻⁸ on D 4.3 to 20, 2.3×10⁻⁹ on 20 to 30, 5×10⁻⁷ on 30.2 to 35.8. γ(4) = 0.3739610.
- Fitted numbers: 9.
- Status: numerical evidence (F394).
- Script: [formula_all.py](../solver/formula_all.py) `gamma(D)`.
- Note, finding: [README](../README.md), [FORMULA_FORMS.md](FORMULA_FORMS.md); F394.
- Prior work: none cited for the form.

### C2. γ from the growing rate, series in 1/n

```math
\gamma=\frac1\lambda,\qquad\lambda=2+\frac{3.0324521676}{n}-\frac{34.381300}{n^2}+\frac{525.829}{n^3}-\dots,
\qquad\gamma=\frac12-\frac{0.7581130419}{n}+\dots
```

- Letters: λ is the one growing rate of solution 1; n = D − 2.
- Range: solution 1, large D. λ = 2 at D = ∞ is proved.
- Accuracy: the series is asymptotic; the first coefficient is certified to lie in [2.5432, 3.5217] (F1263). The terms
  shown are 1.2×10⁻⁶, 2.0×10⁻⁹ and 2×10⁻¹³ from the stored γ at D = 200, 1000 and 10⁴.
- Fitted numbers: 0 in the certified statement; the printed decimals are read by fits from stored states (F828).
- Status: numerical evidence for the decimals.
- Script: [mode_finite.py](../solver/inner_conv/mode_finite.py); solved points in
  [gamma_form_s.csv](../hp/data/gamma_form_s.csv).
- Note, finding: [GAMMA.md](../GAMMA.md), [FIRST_ORDER.md](FIRST_ORDER.md); F828, F1263, F1264.
- Prior work: Koike, Hara and Adachi, gr-qc/9503007 (γ is one over the growing rate), as cited in the
  [README](../README.md).

### C3. Solution 1, power series in 1/D

```math
\gamma=\frac12+\sum_{i=1}^{10}\frac{g_i}{D^i}.
```

- Letters: g_i are numbers (table in [FORMULA_FORMS.md](FORMULA_FORMS.md)); g1 = −0.7585419196.
- Range: solution 1, fitted on 10 ≤ D ≤ 30.2.
- Accuracy: 2.3×10⁻⁹ on the fitted points. It is measured at fitted points only.
- Fitted numbers: 10.
- Status: numerical evidence.
- Script: [series_digits.py](../solver/series_digits.py) `series(c, x)`.
- Note, finding: [FORMULA_FORMS.md](FORMULA_FORMS.md).
- Prior work: none cited.

### C4. Solution 1, series on the cut

```math
\gamma=\sum_{j=0}^{K}c_j\,T_j(2\zeta-1),\qquad \zeta=u-\sqrt{u^2-1},\qquad\gamma(\infty)=\tfrac12 .
```

- Letters: ζ as in P2, with the cut's end tried at four places. The c_j are not stored: the script computes them again.
- Range: solution 1, 155 values from D 3.0076 to 2000; the value is the median of 24 fit choices.
- Accuracy: predictions posted before their readings existed lie within their spreads: largest miss 1.2×10⁻⁵ at D 3.1,
  1.8×10⁻⁹ at D 3.0065. The ± is half the range over fit choices, not an error bar.
- Fitted numbers: K + 1, with K chosen between 6 and 44.
- Status: numerical evidence. It does not determine γ(3).
- Script: [gamma_cut_refit.py](../hp/gamma_cut_refit.py); [gamma_cut_refit.csv](../hp/data/gamma_cut_refit.csv).
- Note, finding: [GAMMA.md](../GAMMA.md) section 1.1; F817.
- Prior work: as P2.

## N. Solutions without an echo

### N1. D = ∞

```math
\frac4{t^2}+\frac{t^2}2-\frac32=2(m+2)+\beta_1t+\beta_3t^3+\dots+\beta_{2N-1}t^{2N-1}+O(t^{2N+1}),\qquad
t=\tfrac12\bigl(\sqrt{r^2+8}-r\bigr).
```

- Letters: m is the whole number of the solution (j = m + 2 in N2); β are numbers,
  [no_echo_beta.csv](../solver/newmath/no_echo_beta.csv); N is here the order of the expansion.
- Range: D = ∞, m → ∞.
- Accuracy: asymptotic; the remainder is the next odd power. In r, for β1 alone, to β7 and to β13: solution 3 is off by
  4×10⁻³, 2×10⁻⁶, 9×10⁻¹⁰, and solution 100 by 7×10⁻⁷, 2×10⁻¹⁴, 4×10⁻²².
- Fitted numbers: 0.
- Status: the theorem (that such β exist) is proved by hand (F1133); the values of β are numerical evidence.
- Script: [no_echo_phase.py](../solver/newmath/no_echo_phase.py) `formula(j, B)`.
- Note, finding: [NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md); F1120, F1133.
- Prior work: Dunham (1932) and Voros (1983), for odd powers in linear eigenvalue problems (F1150).

### N2. Every D

```math
\frac4{t^2}+\frac{t^2}2-\frac32\approx2j+\sum_{p=1,3,5,\dots}\frac{g_p(q)}{r^p},\qquad
\frac1{R^2}=\frac1{r^2}-\frac1{D-2},\quad t=\tfrac12\bigl(\sqrt{R^2+8}-R\bigr),\quad q=1-\frac{r^2}{D-2},
```

with g_1 = 0.9102721693 (1 + q) and g_3 = 0.2899656701 − 2.1603523025 q − 0.7949440485 q² − 0.1651704145 q³.

- Letters: j is the solution's count; g_5, g_7 in [no_echo_gamma_poly.csv](../solver/newmath/no_echo_gamma_poly.csv).
- Range: every real D > 3, from the low solutions up. The first solution, r² = (D − 2)/(D − 1), is exact.
- Accuracy: in r at D 4, 12, 102: j = 3 3×10⁻³, 9×10⁻³, 10⁻²; j = 4 4×10⁻⁴, 10⁻³, 2×10⁻³; j = 6 2×10⁻⁵, 9×10⁻⁵, 2×10⁻⁴;
  j = 8 3×10⁻⁶, 10⁻⁵, 3×10⁻⁵.
- Fitted numbers: 20.
- Status: numerical evidence (F1138). The whole-number case is proved by hand, not reviewed (F1139).
- Script: [no_echo_phase_D.py](../solver/newmath/no_echo_phase_D.py);
  [no_echo_formula_D.csv](../solver/newmath/no_echo_formula_D.csv).
- Note, finding: [NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md); F1138, F1139.
- Prior work: as N1.

### N3. The count at large D

```math
N=\frac{D-2}2+m+\frac34+\theta,\qquad\theta\approx\frac{b\,(1-Q/2)}{r},\qquad b=0.9102722,\qquad
Q=\frac{r^2}{D-2},\qquad N=\frac{D-2}{2(1-Q)}.
```

- Letters: m is a whole number; θ → 0 for high solutions. This N is read from r; it is not the solution's list number.
- Range: large D.
- Accuracy: the rest times r² is listed in [no_echo_rule.csv](../solver/newmath/no_echo_rule.csv).
- Fitted numbers: 0 (b is calculated).
- Status: the leading count is proved (F1038); the form of θ is a conjecture (F999).
- Script: [no_echo_phase.py](../solver/newmath/no_echo_phase.py).
- Note, finding: [NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md), [NO_ECHO_EVERY_REAL_D.md](NO_ECHO_EVERY_REAL_D.md)
  (infinitely many solutions at every real D > 3, computer-assisted); F999, F1038, F1052.
- Prior work: as cited in those notes.

### N4. The connection rule

```math
\frac{n\sqrt{2Q}}{\lambda\alpha}\left[1+\frac{\lambda}{(\lambda-\alpha)Y}-\frac{\alpha(\lambda-1)}{\lambda-\alpha}
(QY)^{-\lambda/\alpha}\,\frac{\sin\pi(J-\lambda/\alpha-\tfrac34-\theta)}{\sin\pi(J-\tfrac34-\theta)}\right],\qquad
\theta=\frac{0.91027\,(1-Q/2)}r .
```

- Letters: the ratio of the imaginary parts of a disturbance of rate λ and of the solution, beyond the light cone; α = 1
  − Q, Y = αX − 1 with X = x² there, J = (n/2)Q/(1 − Q).
- Range: large r.
- Accuracy: at Q = 0.3 the miss, over the size of the terms, is 0.0023 to 0.030 at r = 21.2 and falls like r^(−1.7) to
  r^(−2.4).
- Fitted numbers: 0.
- Status: formal, not derived.
- Script: [cone_law_rates.py](../solver/newmath/cone_law_rates.py) `converge`.
- Note, finding: [CONNECTION_LAWS.md](CONNECTION_LAWS.md) section 3.
- Prior work: Singh, and Gundlach, Hilditch and Martín-García, as cited there.

### N5. The growing modes from the solutions below

```math
\lambda_{j,m}=2+r_m\,(r_j-r_m),\qquad m=1,\dots,j .
```

The inverse is G3's integral for a straight center c² = 1 + r²u, with ν = λ − 2:

```math
N(\nu)=\frac14\Bigl[r^2-2\nu\pm r\sqrt{r^2-4\nu}\,\Bigr],\qquad N=\frac{r_m^2}2\ \text{at}\ \nu=r_m\,(r-r_m),
```

with the plus sign for r_m above r/2.

- Letters: r_j is the drift rate of solution j, counted from 0 with r_0 = 1; m is a lower solution; m = j is the
  solution's own field, of rate 2. Index 0 has no growing mode.
- Range: D = ∞, tested at indexes 2 to 20. It is not the leading order for large r: at a fixed place in the spectrum the
  miss grows with r.
- Accuracy: the 45 modes of indexes 2 to 10 are met to 0.036 in the real part, at index 15 to 0.074. Two modes form a
  complex pair at index 7 and at index 10 (imaginary parts 0.007, 0.033), which the formula does not give; at index 10
  the complex distance is 0.039. At indexes 11 to 20 the largest miss is 0.048 to 0.112, with 13 complex pairs.
- Fitted numbers: 0.
- Status: numerical evidence. The argument behind it takes the center as a straight line, which fails past r²u = −1.
- Script: [no_echo_lower.py](../solver/newmath/no_echo_lower.py) `check`.
- Note, finding: [NO_ECHO_LOWER.md](NO_ECHO_LOWER.md); F1347, F1348, F1353.
- Prior work: Clark and Pimentel, as cited there.

## G. Growing modes

### G1. The count

```math
\#\{\text{growing spherical modes of solution }k\}=2k-1 .
```

- Letters: k is the solution's number.
- Range: k = 1 to 11 at D = ∞; 2 to 5 solutions at finite D.
- Accuracy: an integer count. The gauge rates 0 and 1 are not counted.
- Fitted numbers: 0.
- Status: numerical evidence.
- Script: [modes_all_csv.py](../solver/inner_conv/modes_all_csv.py);
  [modes_by_solution.csv](../solver/inner_conv/data/modes_by_solution.csv).
- Note, finding: [MODES_6_7.md](MODES_6_7.md), [MODES_FINITE_D.md](MODES_FINITE_D.md); F1167, F1217, F1244, F1331, F1346
  (solution 1 at D = 3.8).
- Prior work: as cited there.

### G2. The echo-averaged equation

```math
(\lambda'+2\theta)\chi=c_0Q,\qquad(\lambda'+1+2\theta)Q=2c_0\chi_u,\qquad L=2+\lambda'-i\omega .
```

- Letters: χ, Q are the two fields of a disturbance, θ = u d/du, c0 the mean of the background's c over an echo. The
  growing rates are its eigenvalues.
- Range: D = ∞, solutions 2 to 12 and 15. At finite D the averaged pair does not meet.
- Accuracy: in λ': 0.064 to 0.154; with the echoing part of c at second order 0.005 to 0.064.
- Fitted numbers: 0 (c0 comes from the solved background).
- Status: numerical evidence.
- Script: [mode_tones.py](../solver/newmath/mode_tones.py);
  [mode_tones_table.csv](../solver/newmath/mode_tones_table.csv).
- Note, finding: [MODE_TONES.md](MODE_TONES.md), [MODE_TONES_FINITE_D.md](MODE_TONES_FINITE_D.md); F1235, F1266, F1269,
  F1307.
- Prior work: none cited.

### G3. The rule for the pairs

```math
-\nu(\lambda')=m+\frac12,\quad m=0,1,\dots,\qquad
\nu(\lambda')=\frac1{2\pi i}\int_{t_1}^{t_2}\frac{c_0\sqrt{c_0^2-4\lambda'u}}{2u^2}\,du .
```

```math
c_0^2=\frac{G(\theta_0+\beta u)}{G(\theta_0)},\quad G=\frac4{\pi^2}\bigl(1-e^{-2\theta}\bigr)K(e^{-2\theta})^2,\quad
\theta_0=\mathrm{atanh}(\text{shape number}),\quad\beta=\frac{\omega^2G(\theta_0)}2,\quad u_s=\frac{\theta_0}\beta .
```

The number of pairs above Im λ' = ω follows from ν at λ' = iω:

```math
-\mathrm{Re}\,\nu(i\omega)=\frac{L_2}2-\frac\omega{2\pi}\Bigl[1+\ln\frac\omega{2\theta_0}\Bigr]+N_{\rm near}+N_{\rm far},
\qquad k-1\ \text{pairs if}\ B_k+\tfrac12\lt r_k\lt B_k+\tfrac32 .
```

- Letters: −ν is the integral N of the rule; t_1, t_2 are the turning points; K the complete elliptic integral; L_2 half
  the mean of F² of the solution; N_near, N_far the parts from the two ends of the path; r_k = k − Φ/2π and
  B_k = N_near + N_far + 1/(24πω) − 1/8, with Φ = πL_2 + ω ln(2θ0/ω²) + arg Γ(1 + iω) the left side of the phase
  condition of [LADDER_LAW.md](LADDER_LAW.md).
- Range: D = ∞, the k − 1 pairs of solutions k = 2 to 20 and above; the count checked to k = 125.
- Accuracy: in position, against the averaged tones: 1.35, 1.11, 0.83, 0.25 % at solutions 6, 10, 20, 50; against solved
  rates 10.48, 8.81, 3.14 % at 6, 10, 20; against the zeros of the Stokes multiplier 0.067, 0.066, 0.064 in λ' at 6, 10,
  20. k + Re ν(iω) lies between 1.04 and 1.27 up to k = 125. When the echo of c is put back slowly (solutions 2 to 6)
      the chain's pairs stay above growth 2.1 and move by at most 0.14, but one complex pair outside the chain crosses
      growth 0.
- Fitted numbers: 0.
- Status: the rule is formal, with numerical evidence. The count k − 1 is conditional on r_k staying in the window; r_k
  is known from solves only.
- Script: [mode_rule.py](../solver/newmath/mode_rule.py).
- Note, finding: [MODE_COUNT_RULE.md](MODE_COUNT_RULE.md); F1350.
- Prior work: as cited there.

### G4. The first slope of a growing rate

```math
L=L_0+a_1e+\dots,\qquad F_x x_1=-F_e,\qquad a_1=-\frac{\psi^HA'v}{\psi^Hv},\qquad
A'=\partial_eA+\partial_xA\cdot x_1 .
```

- Letters: x is the background's unknowns at D = ∞ (not k/n); F the equations; A the mode operator; v, ψ its right and
  left eigenvectors.
- Range: solutions 1 to 7.
- Accuracy: 38 of 40 slopes of solutions 2 to 6 pass the bar against fits of solves; two of solution 5 miss by about 1
  %. Solutions 7 and 8 agree within 0.1 %.
- Fitted numbers: 0.
- Status: proved for a simple rate of the truncated system; the values are numerical evidence.
- Script: [dot_slope.py](../solver/newmath/dot_slope.py);
  [dot_slope_compare.csv](../solver/newmath/dot_slope_compare.csv).
- Note, finding: [DOT_SLOPE.md](DOT_SLOPE.md); F1264.
- Prior work: none cited.

### G5. Rates as series in e

```math
\lambda(e)=\sum_j\lambda^{(j)}e^j,\qquad T=\lambda_1+\lambda_2,\quad P=\lambda_1\lambda_2,\qquad
\text{the pair meets where }4P-T^2=0 .
```

- Letters: the coefficients come order by order from the linearized equations, then are resummed; λ_1, λ_2 are the two
  rates of a pair.
- Range: solution 1 from D 5; the meeting pairs of solutions 2 to 7.
- Accuracy: γ = 1/λ of solution 1 to 1.5×10⁻¹³ from D 10 and 3×10⁻¹⁰ at D 5; near D 3 it is off by 1.5×10⁻².
- Fitted numbers: 0.
- Status: numerical evidence.
- Script: [large_d_rates.py](../solver/inner_conv/large_d_rates.py);
  [large_d_rates_gamma_test.csv](../solver/inner_conv/data/large_d_rates_gamma_test.csv).
- Note, finding: [DERIVED_RATES.md](DERIVED_RATES.md).
- Prior work: as [DERIVED_PERIOD.md](DERIVED_PERIOD.md).

### G6. The gauge rate

```math
\lambda_g=1+\langle c_1\rangle=1-(n-1)\langle a_h^2-1\rangle=\frac{4\pi\mu}\Delta=
1-\frac{7.4165644}{n}+\frac{107.5086}{n^2}-\frac{1530}{n^3}+\dots
```

The horizon poles lie at λ = n/2 − λ_g (p + 1) − i (2q + 1) ω, p and q whole numbers from 0 (kk and j in the note).

- Letters: a_h is the metric function at the horizon, μ the exponent of the echo there.
- Range: solution 1; 0.61 at D 4, 0.90 at D 61.
- Accuracy: the zero of det M sits at 1 + ⟨c1⟩ to 1.1×10⁻¹⁶ at D 30.07 and 4.9×10⁻¹¹ at D 61.03. The series in 1/n is
  1.3×10⁻⁵ and 1.1×10⁻⁵ from the stored rates at D = 202 and 209.
- Fitted numbers: 0 in the identity; the three decimals of the 1/n series are a fit over D 20 to 245.
- Status: numerical evidence.
- Script: [modecount_check.py](../hp/modecount_check.py).
- Note, finding: [MODE_COUNT.md](MODE_COUNT.md); F111, F145, F881.
- Prior work: arXiv:2504.10590 and arXiv:2507.07636, as cited there.

### G7. The count against the center's mean

```math
0.70\le(2k-1)-(J+E)\le1.86,\qquad J=\frac{\langle F^2\rangle}2,\qquad
E=\frac{\omega\ln(2\theta_0/\omega^2)+\arg\Gamma(1+i\omega)}\pi .
```

- Letters: 2k − 1 is the number of growing modes (G1); F = dφ/d ln|t| on the center, ⟨·⟩ its mean over an echo; J + E =
  Φ/π of G3.
- Range: D = ∞, echoing solutions k = 1 to 125: 0.697 at k = 1, 1.863 at k = 125. Without an echo the count is the
  number less 1 ([no_echo_lower_modes.csv](../solver/newmath/no_echo_lower_modes.csv)), J = r²/2 and E = 0: the
  difference goes from −0.50 at number 1 to −0.01 at number 9. It keeps rising, to +0.005 at number 10.
- Accuracy: bounds on the difference, not a formula for it; the difference has no limit found.
- Fitted numbers: 0.
- Status: numerical evidence.
- Script: [formulas.py](../solver/newmath/formulas.py), from
  [ladder_law_states.csv](../solver/inner_conv/data/ladder_law_states.csv) and
  [mode_rule_constant.csv](../solver/newmath/mode_rule_constant.csv).
- Note, finding: [MODE_COUNT_RULE.md](MODE_COUNT_RULE.md) section 5 (r_k); no note states the bounds.
- Prior work: as cited there.

## L. Light rings

### L1. Where a pair of rings ends

```math
x_{\rm stable,\,unstable}\approx x_c\mp c\,\sqrt{D_{\rm end}-D},\qquad
\text{half echoes near the end}\propto(D-D_{\rm end})^{-1/4}\quad(D>D_{\rm end}).
```

- Letters: x = r/(−t) of the ring; x_c, c, D_end are read from the solved rings.
- Range: solution 1, D_end = 3.4627 (3.46246 to 3.46284). Solution 2's two pairs end at 3.7412 and 3.3383.
- Accuracy: the exponent was found as −0.270 (range −0.322 to −0.227).
- Fitted numbers: D_end, x_c, c.
- Status: the merger and end of solution 1's rings is certified on a stored field (F1318, D 3.462656); the exponents are
  numerical evidence.
- Script: [ring_end.py](../solver/newmath/ring_end.py); [ring_end_pairs.csv](../solver/newmath/ring_end_pairs.csv).
- Note, finding: [RING_END.md](RING_END.md), [RING_END_PROOF.md](../proof/RING_END_PROOF.md); F1301, F1306, F1318,
  F1333.
- Prior work: as cited there.

### L2. Rate of waves with l lobes, from the complex ring

```math
\lambda=\frac{D-2}2-\frac{L\,|\mathrm{Im}\,\varphi|+|\mathrm{Im}\,w|/2}{T},\qquad L=l+\frac{D-3}2,\qquad
2\cos w=\mathrm{tr},\quad T=\Delta/2 .
```

- Letters: φ is the angle the complex ring turns per half echo, tr the trace of its return map.
- Range: solution 1, D just above the end of the rings.
- Accuracy: the end of growth is high by 0.0066 in D at 8 lobes, 0.0001 at 128.
- Fitted numbers: 0.
- Status: numerical evidence.
- Script: [ring_map.py](../solver/newmath/ring_map.py); [ring_map_rates.csv](../solver/newmath/ring_map_rates.csv).
- Note, finding: [RING_MAP.md](RING_MAP.md); F1305.
- Prior work: none cited.

### L3. Where waves with l lobes stop growing

```math
\ln|\lambda_{\rm w}|-\frac{nT_h}2=-L\,\varepsilon^{3/2}P(-\varepsilon)-\Bigl(m+\frac12\Bigr)|\mathrm{Im}\,\theta|,
\qquad\mathrm{tr}_c=2-\varepsilon E_1(-\varepsilon)+i\sqrt\varepsilon\,Q(-\varepsilon).
```

- Letters: λ_w is the multiplier per half echo, T_h the half echo, ε = D − D_end, θ = arccos(tr/2), m the wave's radial
  number; P, E_1, Q are read from the two rings below the merger.
- Range: solution 1, l = 8 to 128. Solved, the waves stop at D 3.551 (l = 2), 3.521 (8), 3.504 (16), 3.491 (32), 3.482
  (64), 3.476 (128); solution 2's at 4.61, 4.19, 4.00, 3.90, 3.84 (l = 2 to 32), tending to 3.760 against its ring end
  3.7412.
- Accuracy: the D of the stop is off by 13.4 % to 2.1 % of its distance from the end, l = 8 to 128.
- Fitted numbers: 0 beyond the rings' data.
- Status: numerical evidence.
- Script: [ring_end_waves.py](../solver/newmath/ring_end_waves.py) `predict`, whose period curve comes from walk files
  that are not in the repository; [ring_end_waves.csv](../solver/newmath/ring_end_waves.csv),
  [ring_end_waves_ends.csv](../solver/newmath/ring_end_waves_ends.csv).
- Note, finding: [RING_END.md](RING_END.md), [WAVES_HIGHER.md](WAVES_HIGHER.md); F1275, F1296.
- Prior work: none cited.

### L4. Phase and rate of a wave from linearized rays

```math
\mathrm{Im}\,\lambda\equiv\frac{L\varphi+\Theta/2}T\pmod{2\pi/T},\qquad\mathrm{Re}\,\lambda\to\frac D2-1,\qquad
L=l+\frac{D-3}2 .
```

- Letters: φ is the angle the ring turns per half echo T, Θ the rotation of the linearized flow.
- Range: waves trapped by a stable ring, large l.
- Accuracy: at l = 64 the rate is within 0.003 of D/2 − 1.
- Fitted numbers: 0.
- Status: numerical evidence.
- Script: [ring_waves.py](../solver/newmath/ring_waves.py);
  [ring_waves_rates.csv](../solver/newmath/ring_waves_rates.csv).
- Note, finding: [RING_WAVES.md](RING_WAVES.md), [RING_WAVES_SECOND.md](RING_WAVES_SECOND.md).
- Prior work: none cited.

### L5. Largest compactness at a ring

```math
C_{\max}=\frac{2(D-1)}{(2D-3)^2},\qquad C=\frac mr .
```

- Letters: m is the mass inside radius r.
- Range: any D; a static estimate.
- Accuracy: compared with collapse thresholds in the note; a ring comes close to the black-hole threshold without
  setting it (F1322).
- Fitted numbers: 0.
- Status: derived by hand for the static case.
- Script: [ring_threshold.py](../solver/newmath/ring_threshold.py);
  [ring_threshold_hod.csv](../solver/newmath/ring_threshold_hod.csv).
- Note, finding: [RING_THRESHOLD.md](RING_THRESHOLD.md); F1322.
- Prior work: Ianniccari and coauthors, arXiv:2404.02801; Hod, arXiv:2409.07517.

### L6. Further pairs as resonances

```math
\#\{\text{pairs of rings}\}=1+\#\{m\ge1:\ n-m>\delta_m\},\qquad
\delta_m\simeq3\Bigl(\frac{\kappa F_m^2}4\Bigr)^{1/3} .
```

```math
n-m=3\Bigl(\frac{\kappa s^2F_m^2}4\Bigr)^{1/3},\qquad|w|=\Bigl(\frac{sF_m}{2\kappa}\Bigr)^{1/3}
\qquad\text{(where a pair ends)} .
```

- Letters: n counts the small swings a ray makes about the stable ring in a half period of the averaged background; m is
  a pair's whole number; κ the fall of the ring's frequency with amplitude; F_m the strength of harmonic m; s the
  strength of the pulsing; w the distance from the averaged ring.
- Range: the further pairs (m ≥ 1) of solutions 1 to 4. The pair m = 0 is no resonance: it is the 1 of the count, and
  its end moves like s².
- Accuracy: δ_m is above n − m by 25, 32, 21 % at full strength (ends low by 0.036 to 0.048 in D) and by about 1 % at s
  = 0.001. The end moves like s^(2/3), measured 0.660 to 0.662. Six pairs' rotation numbers go to whole numbers within
  2.2×10⁻⁴. Solution 4, predicted before the search: its last pair was put at D 4.04 and found at 3.9275.
- Fitted numbers: 0.
- Status: formal (F1349 files it as numerical evidence), exact for weak pulsing; 21 to 32 % high at full strength. The
  note's two tests set beforehand on the approach and on the size fail as written.
- Script: [ring_resonance.py](../solver/newmath/ring_resonance.py).
- Note, finding: [RING_RESONANCES.md](RING_RESONANCES.md); F1349.
- Prior work: as cited there.

### L7. Turns of light against the wait

```math
N=\alpha(D)\,L+\beta(D) .
```

- Letters: N counts the turns of the ray on the stable light ring in half a period; L is the wait, the part of half a
  period in ln r with |g| > 0.9 on the past light cone (g as in U2).
- Range: solutions 1 to 3 at D 3.2 and 3.3, 1 to 4 at D 3.4, 2 to 4 at D 3.6.
- Accuracy: within 0.061 turns. α = 0.869, 0.656, 0.558, 0.448 and β = 1.351, 1.168, 1.017, 0.780 at these four D.
- Fitted numbers: 2 per D. The exact static solution and U3 do not give α: light circles in the first at every radius,
  and U3 has no light ring.
- Status: numerical evidence.
- Script: [ring_static.py](../solver/newmath/ring_static.py) `turns`.
- Note, finding: [RING_STATIC.md](RING_STATIC.md); F1359, F1360.
- Prior work: none cited.

### L8. Waves at the end of the light rings

```math
\frac n2-\mathrm{Re}\,\lambda=\frac{b^{2/5}}{T_h}\,L^{-1/5}\,|\mathrm{Im}\,e_0(\alpha)|,\qquad\alpha=a\,b^{-3/5}L^{4/5}\varepsilon,\qquad
h=\frac{P^2}2+\frac{X^3}3+\alpha X .
```

- Letters: e_0 is the lowest resonance of the quantum cubic oscillator h, |Im e_0(0)| = 0.28894; a = 7.70 and b = 16.58
  come from P and Q of L3; L = l + (D − 3)/2; ε = D − D_end; T_h the half echo.
- Range: solution 1, l = 16 to 256, D 3.4575 to 3.5. At the end itself Re λ = n/2 − 0.522 L^(−1/5): every l grows there.
- Accuracy: the solved rates lie on one curve in these variables within 3.9 % for L^(4/5) ε ≥ −0.1. The loss at the end
  is 11 to 5 % above the formula, l = 16 to 256, and falls toward it. At D 3.45 the points leave the curve by 38 %.
- Fitted numbers: 0 beyond the rings' data.
- Status: formal; numerical evidence.
- Script: [at_ring_end.py](../solver/newmath/at_ring_end.py) `forecast`, `collapse`.
- Note, finding: [RINGS_MERGE_WAVES.md](RINGS_MERGE_WAVES.md); F1365, F1366.
- Prior work: none cited.

## S. Nonspherical modes

The onset of growth of test waves has no formula: scalar waves grow below D ≈ 3.97, 3.67, 3.60, 3.555, 3.535 for
l = 2, 3, 4, 6, 8 (F1310, F1328), vector waves below D ≈ 3.52 ([SCALAR_WAVES.md](SCALAR_WAVES.md),
[VECTOR_WAVES.md](VECTOR_WAVES.md)).

### S1. Tensor type at D = ∞

```math
\lambda_{\rm tensor}=\lambda_{\rm sph}-2-l .
```

- Letters: λ_sph runs over the spherical rates of the same solution.
- Range: D = ∞, l ≥ 2.
- Accuracy: exact in the limit; no tensor wave of solutions 1 to 5 grows. The stored rates of solutions 1 and 2 at l = 2
  and 3 meet the identity to 4×10⁻⁸.
- Fitted numbers: 0.
- Status: proved (the identity); the absence of growth is numerical evidence.
- Script: [mode_tensor.py](../solver/inner_conv/mode_tensor.py);
  [mode_tensor.csv](../solver/inner_conv/data/mode_tensor.csv).
- Note, finding: [A_all_modes_tensor.md](../proof/A_all_modes_tensor.md),
  [A_all_modes_shift.md](../proof/A_all_modes_shift.md); F1108.
- Prior work: Kodama and Ishibashi, hep-th/0305147; Porto Veronese and Gundlach, arXiv:2209.08404.

### S2. Scalar type of solutions 1 and 2 near D = ∞

```math
\lambda\approx2-l-\frac{a_1\,(l-1)}{D-2},\qquad a_1=3.0324521676\ \text{(solution 1)},\qquad a_1=-0.47266\
\text{(solution 2)}.
```

- Letters: a_1 is the first slope of the growing spherical rate of 2; for solution 1 it is the coefficient of C2.
- Range: solution 1, l = 2, 3, 4, 6, D = 200 to 10⁴. Solution 2, l = 2 at D = 502 to 10⁴, l = 3 at D = 2002 and 10⁴.
- Accuracy: solution 1 at D = 10⁴: (λ − (2 − l))(D − 2) is −3.05, −6.12, −9.2, −15.5 for l = 2, 3, 4, 6, off by 0.6 to
  2.2 % of the correction; at l = 2 the limit is −3.0325 (spread over fits 5×10⁻⁴). Solution 2: lines in the data give
  the limits 0.4720 (l = 2) and 0.9448 (l = 3) against 0.4727 and 0.9453. Its l = 2 mode grows above D of about 600, at
  4.4×10⁻⁵ at D = 10⁴.
- Fitted numbers: 0.
- Status: conditional for solution 1's coefficient at l = 2 ([L2_MODE.md](L2_MODE.md)); numerical evidence for l = 3, 4,
  6 and for solution 2 (one program, float64).
- Script: [mode_scalar.py](../solver/inner_conv/mode_scalar.py),
  [mode_scalar_zero.py](../solver/inner_conv/mode_scalar_zero.py);
  [mode_scalar.csv](../solver/inner_conv/data/mode_scalar.csv),
  [mode_scalar_zero.csv](../solver/inner_conv/data/mode_scalar_zero.csv).
- Note, finding: [A_all_modes_scalar.md](../proof/A_all_modes_scalar.md) sections 4 and 5a,
  [L2_MODE.md](L2_MODE.md) section 9; F1203, F1342.
- Prior work: Martín-García and Gundlach, gr-qc/9809059.

### S3. Test-field modes are spherical modes, D = ∞

```math
\lambda_{\rm sph}=\lambda_{\rm test}+2,\qquad\lambda_{\rm sph}\ne1,2\pmod{i\omega}.
```

- Letters: λ_test are the rates of one linear test field on the fixed background.
- Range: D = ∞, any echoing solution.
- Accuracy: exact; solution 2's pair agrees to 1.3×10⁻⁸.
- Fitted numbers: 0.
- Status: proved (F1096, corrected by F1108), with a second review.
- Script: [mode_shift_check.py](../solver/inner_conv/mode_shift_check.py).
- Note, finding: [A_all_modes_shift.md](../proof/A_all_modes_shift.md); F1096, F1108.
- Prior work: as cited there.

### S4. Vector type at D = ∞

```math
\lambda_{\rm vector}=\lambda_{\rm sph}-1-l .
```

- Letters: as S1.
- Range: D = ∞, l ≥ 2.
- Accuracy: exact in the limit; the first solution's rightmost vector rate is 1 − l, and lies below it at finite D. The
  stored rates of solutions 1 and 2 at l = 2 and 3 meet the identity to 2×10⁻⁸.
- Fitted numbers: 0.
- Status: proved from the tensor pair, not reviewed; that nothing grows is numerical evidence.
- Script: [mode_vector.py](../solver/inner_conv/mode_vector.py);
  [mode_vector.csv](../solver/inner_conv/data/mode_vector.csv).
- Note, finding: [A_all_modes_vector.md](../proof/A_all_modes_vector.md).
- Prior work: Kodama and Ishibashi, hep-th/0305147; Martín-García and Gundlach, gr-qc/9809059.

## K. Two modes that lock to the echoing period

### K1. The two rates of a pair

```math
\lambda_\pm=m\pm\sqrt Q,\qquad m=\frac{\ln d}{2T},\qquad
Q=\frac1{T^2}\,\mathrm{arccosh}^2\Bigl(\frac{\varepsilon\,t}{2\sqrt d}\Bigr).
```

- Letters: T is half an echoing period; t and d the trace and determinant of the real 2×2 block of the two modes over T,
  with the scalar field's reversal of sign taken out; ε = +1 where the shape is back after T, −1 where it is reversed.
  arccosh²(1 + w) = 2w − w²/3 + 4w³/45 − …, so m and Q are analytic in D, also where Q passes 0.
- Range: two partner modes that stay apart from all others, on a range of D where the background is analytic. Q > 0 is a
  lock: two real rates.
- Accuracy: exact; against the eigenvalues of 1962 random blocks, 772 of them locked, 5×10⁻¹⁴. On the l = 2 modes of
  solution 1 a cubic in D for Q through the points outside a lock gives the split inside to 2.2, 4.3 and 2.5 % at the
  locks near D = 4.86, 6 and 32; farther in it drifts to 4.5 % at D = 38 and 7.4 % at D = 40. The degree and the limit
  of 5 % were chosen after the numbers were seen.
- Fitted numbers: 0.
- Status: proved (by hand); the cubic's test is numerical evidence.
- Script: [locked_pairs.py](../solver/newmath/locked_pairs.py) `check`, `data`;
  [locked_pairs.csv](../solver/newmath/locked_pairs.csv).
- Note, finding: [LOCKED_PAIRS.md](LOCKED_PAIRS.md) sections 1 and 4; F1345.
- Prior work: Floquet theory; Hill's discriminant, DLMF 28.29.

### K2. Weak pulsing: the split is an ellipse

```math
Q=\kappa^2-\delta^2,\qquad\frac{s^2}{\kappa^2}+\frac{(D-D_0)^2}{h^2}=1,\qquad
\frac{(D-D_0)^2}{h^2}-\frac{f^2}{\kappa^2}=1,\qquad h=\frac\kappa{|\delta'|} .
```

- Letters: δ is the frequency of the pair in the averaged background less the lock's, δ = δ'(D − D_0) near the lock; κ
  the coupling of the mode to its complex conjugate by one harmonic of the pulsing; s = √Q the half split inside the
  lock, f = √(−Q) the frequency less the lock's outside.
- Range: weak pulsing, near a lock.
- Accuracy: on x″ + 2gx′ + (a + 2q cos 2τ)x = 0, where the law reads Q = (q/2)² − (√(a − g²) − 1)², the miss is 2.3,
  4.6, 9.5 % of κ² at q = 0.02, 0.04, 0.08. The ellipse was not set against solves; κ is read from the rates, not
  computed from the background.
- Fitted numbers: 0 in the law; κ, D_0 and δ' of a solution's lock are not computed.
- Status: formal (first order in the pulsing).
- Script: [locked_pairs.py](../solver/newmath/locked_pairs.py) `check`.
- Note, finding: [LOCKED_PAIRS.md](LOCKED_PAIRS.md) section 2; F1345.
- Prior work: Floquet theory.

## U. The uniform collapse

### U1. The closed form (*not merged*, `wip/i1331-cutpick`)

```math
a=|T|^{1/(n+1)},\qquad\varphi=r\ln|T|,\quad r^2=\frac n{n+1},\qquad(\nabla R)^2=1-\frac{R^2}{(n+1)^2T^2} .
```

```math
R_{\rm cone}=2^{-1-1/n}\,\frac{n+1}n\,|T_c|,\qquad\text{a mismatch grows like}\ |T|^{-n/(n+1)} .
```

- Letters: n = D − 2; the metric is −dT² + a² dX², flat and homogeneous; R is the areal radius; φ is normalized by Ric =
  dφ dφ; R_cone is where the past light cone of the singular point crosses the outgoing cone of the center's time T_c.
  At that point R/|T| = (n + 1)/n.
- Range: D > 3, the stay of a run after its last echo.
- Accuracy: one run at D = 12 meets it to 5×10⁻⁶, 5×10⁻⁵ and 10⁻⁴. No note or table records the three numbers.
- Fitted numbers: 0.
- Status: derived by hand; the match with the run is numerical evidence, under test.
- Script: `solver/matter/one_strength_plateau.py` `profile` on the branch.
- Note, finding: none on the branch states the closed form; the script's docstring does.
- Prior work: none cited.

### U2. The reversal on the past light cone

```math
\frac{dg}{d\tau}=(1-g^2)(s+g),\qquad w=2\,\mathrm{arcoth}\sqrt{D-1},\qquad g=\sqrt2\,\frac{d\phi}{d\ln r},\ \tau=-\ln r,\ s=\sqrt{D-1} .
```

- Letters: φ is normalized by Ric = 2n dφ dφ; w is the integral of 1 − g² over one reversal. An echoing solution has the
  period Δ = 2w(1 + 2J/n), J as in G3.
- Range: exact for the solution U3 at any D > 3; the echoing solutions 3 and up come close at D 3.2 to 5.5.
- Accuracy: solution 4 has w within 1.5×10⁻³ from D 3.35 to 5.5. Whether high solutions tend to it is open: from D 3.4
  to 5 the extrapolation misses by up to 6.4×10⁻⁴.
- Fitted numbers: 0.
- Status: proved for U3; numerical evidence for the echoing solutions.
- Script: [reversal.py](../solver/newmath/reversal.py).
- Note, finding: [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md); F1357, F1358.
- Prior work: as U3.

### U3. The exact solutions with 2κ² = 1/(D − 1)

```math
ds^2=r^2\Bigl[\frac{d\theta^2-d\chi^2}{(n-1)y^2}+d\Omega_n^2\Bigr],\quad r^n=y^ny'e^{s\theta},\quad y'^2=\frac{y^2}{n+1}-\frac1{n-1}-\frac c{y^{n-1}} .
```

The reversal is the limit c → −2/((n − 1)(n + 1)): rⁿ = cosh χ e^(sθ), φ = −(θ + s ln cosh χ)/(√2 n). Kol published the
reversal in 2005 for every D (arXiv:hep-th/0502033, Eq. (3.10)).

- Letters: c is the one constant; κ = dφ/d ln(scale); c = 0 is the uniform collapse U1.
- Range: any D > 3.
- Fitted numbers: 0.
- Status: proved by substitution.
- Script: [reversal.py](../solver/newmath/reversal.py) `exact`, `family`.
- Note, finding: [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md); F1357.
- Prior work: Brady, Phys. Rev. D 51, 4168 (1995), has the system at D = 4, 4πκ² = 1/3; Hayward and Zhao for the static
  solution, as cited in the note.

### U4. The field on the light cone from the period

```math
2A=\frac\Delta2-\frac1{s-1}\ln\frac{2s}{s+1}-\frac1{s+1}\ln\frac{2s}{s-1},\qquad s=\sqrt{D-1} .
```

- Letters: A is the largest |√2 φ| on the past light cone, φ as in U2; Δ the period.
- Range: solutions 3 and 4, D 4 to 5.3.
- Accuracy: within 6×10⁻⁴ at 20 states; −3.2×10⁻³ for solution 3 at D 6.
- Fitted numbers: 0.
- Status: formal (a chain of the reversals U3); numerical evidence.
- Script: [reversal_chain.py](../solver/newmath/reversal_chain.py) `cone`.
- Note, finding: [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) section 8; F1363.
- Prior work: as U3.

### U5. The core at one moment

```math
F=\sqrt2\,\frac{d\phi}{d\ln T},\qquad y=F\,(q_u+q_v)-q_uq_v,\qquad
\frac{dq_u}{d\ln r}=-\frac n2q_v-\Bigl(y+\frac n2-1\Bigr)q_u .
```

- Letters: T is the proper time left at the center; q_u and q_v are √2 r ∂φ/∂r along the two light rays through a point;
  y = (n − 1)(1/|∇r|² − 1). The equation of q_v is in the note.
- Meaning: near the center a higher echoing solution is, at each moment, the regular self-similar solution of the rate F
  of that moment. F is not constant within a rest.
- Range: solutions 2 to 5, D 3.5 to 6, from the center to half the depth of the light cone, the middle of a rest.
- Accuracy: 0.014 to 0.060 (rms in q, which is of order 1), falling about like one over the period.
- Fitted numbers: 0, but F(T) is read from the solution: no law for it is known, so the period does not follow.
- Status: the self-similar solution is checked symbolically; numerical evidence for the echoing solutions.
- Script: [reversal_core.py](../solver/newmath/reversal_core.py) `core`.
- Note, finding: [REVERSAL_CORE.md](REVERSAL_CORE.md); F1368.
- Prior work: Brady, Phys. Rev. D 51, 4168 (1995), at D = 4; Zhao, arXiv:1503.00666, in D dimensions.

### U6. Gravity at rest

```math
\frac{2m}{r^{n-1}}=\frac1{D-2}\ \text{at rest},\qquad\frac2{(D-2)(D-1)}\ \text{in the middle of a reversal},\qquad
\frac{dC}{d\tau}=C\,(n-1+g^2)-g^2 .
```

- Letters: C = 2m/r^(n−1) on the past light cone, 1 at a horizon; g and τ as in U2.
- Range: exact for the static solution, the reversal U3 and any solution's light cone, in this order.
- Accuracy: solutions 3 and up rest within 2 % of it at 80 of 81 states up to D 6, solution 3 at D 6 within 2.1 %.
- Fitted numbers: 0.
- Status: checked symbolically; numerical evidence for the echoing solutions.
- Script: [reversal_switch.py](../solver/newmath/reversal_switch.py) `exact`, `rest`.
- Note, finding: [REVERSAL_SWITCH.md](REVERSAL_SWITCH.md); F1371.
- Prior work: the static solution as in U3.

### U7. The largest rate of the field from D and the period

```math
\int_{-g_1}^{g_1}\frac{dg}{(1-g^2)(s+g)}=\frac\Delta2 .
```

- Letters: g₁ is the largest |g| on the past light cone; s = √(D − 1). The law U2 is that of a magnet with one easy axis
  in a field s times its anisotropy field; here the field switches sides every half period.
- Range: solution 1 at D 3.2 to 4; solutions 3 and up at D 3.2 to 6. It fails for solution 1 above: 0.14 too high at
  D 8, 0.57 at D 60.
- Accuracy: 0.06 for solution 1, 0.005 for solutions 3 and up.
- Fitted numbers: 0.
- Status: numerical evidence; the magnet's law is checked symbolically.
- Script: [reversal_switch.py](../solver/newmath/reversal_switch.py) `swing`, `high`.
- Note, finding: [REVERSAL_SWITCH.md](REVERSAL_SWITCH.md); F1370.
- Prior work: for the magnet Ya. B. Bazaliy, arXiv:1106.4002, Appendix D.

### U8. The size at the center from the period

```math
\arg H^{(1)}_\mu(mb)+\pi\mu=2\pi\,(k+c),\qquad\mu=\frac{n\Delta}{4w_0},\quad m^2=2-\frac n4,\quad w_0=2\,\mathrm{arcoth}\sqrt{D-1} .
```

- Letters: k is the solution's number; b is the core's distance from the fixed point of the boost U4, read from the
  largest |√2 φ| at the center; c depends on D alone.
- Meaning: one relation between the period and the center. A second one is needed for the period itself.
- Range: solutions 2 to 5, D 3.3 to 5.4.
- Accuracy: neighboring solutions differ by one turn to 0.022 of a turn; by 0.044 up to D 7.5, where a rule without
  theory does better.
- Fitted numbers: 1 per D (c = 0.31 at D 4, 0.43 at D 5). That a solution adds a full turn, not a half, was chosen after
  the first count.
- Status: numerical evidence; the formal argument has a gap (what passing a reversal does to the wave).
- Script: [period_closure.py](../solver/newmath/period_closure.py) `rule`.
- Note, finding: [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md); F1374.
- Prior work: none cited.

### U9. The tilt left during a rest

```math
1-|g|=A\,e^{-2(s+1)\tau}+B\,e^{2(s-1)\tau},\qquad P=\frac{g'}{1-g^2}-g=\pm s\tanh2s(\tau-\tau_0) .
```

- Letters: as in U2; τ runs through one rest on the past light cone; A and B are the tails of the exact reversal before
  and after it, half a period apart; P is the push, ±s in one exact reversal.
- Range: solutions 3 and 4, D 3.2 to 8, where 1 − |g| is below 0.02.
- Accuracy: 21 % and 18 % (mean rms); 13 % and 11 % with the wave of U8 added, whose strength is fitted per state.
  Solution 5: 52 % and 29 %.
- Fitted numbers: 0, or 1 per state with the wave.
- Status: checked symbolically for two tails; numerical evidence for the solutions.
- Script: [reversal_push.py](../solver/newmath/reversal_push.py) `tilt`, `exact`.
- Note, finding: [REVERSAL_PUSH.md](REVERSAL_PUSH.md); F1377.
- Prior work: as U2.

## X. Everything else

### X1. Exponent at the Cauchy horizon and at every light cone

```math
1+\varepsilon=\frac{D-2}{2\,(1-x)},\qquad z=\frac{(D-2)/2-\lambda}{1-x}.
```

- Letters: the field near the cone is a smooth part plus a part of size y^(1+ε), y the distance to it; x is the mean
  over an echo of 2(dφ/d ln r)² on the cone; z the same exponent for a disturbance of rate λ, fixed only up to multiples
  of iω.
- Range: D below 6 − 4x for the first; any D for the second.
- Accuracy: exact.
- Fitted numbers: 0.
- Status: proved (F1226, F1233).
- Script: [cone_law.py](../solver/newmath/cone_law.py) `exponent`.
- Note, finding: [CAUCHY_HORIZON.md](CAUCHY_HORIZON.md), [CONNECTION_LAWS.md](CONNECTION_LAWS.md).
- Prior work: Singh, arXiv:2402.00062 (test waves at D = 4); Gundlach, Hilditch and Martín-García.

### X2. Wave amplitude on the horizon

```math
\frac{|P|}{|m_1|}=\frac{|\sin(\pi n/2)|}{\sqrt{\sin^2(\pi n/2)+\sinh^2(\pi\omega)}}\to2\,|\sin(\pi n/2)|\,e^{-\pi\omega},
\qquad\text{size}\approx0.437\,e^{-2\pi^2/\Delta}.
```

- Letters: P is the wave that reaches the horizon, m_1 the wave sent; the first formula is for a free wave.
- Range: the first is exact for a free wave (the `free` column of horizon_wave.csv is it times m_1); the second is for
  solved solutions with Δ > 2.5.
- Accuracy: the size formula is off by −23 % to +15 %.
- Fitted numbers: 0 in the first, 1 in the second (0.437).
- Status: the first proved by hand; the second numerical evidence (F1201). No rule for the true wave was found (F1294).
- Script: [horizon_wave.py](../solver/cauchy/horizon_wave.py);
  [horizon_wave.csv](../solver/cauchy/data/horizon_wave.csv).
- Note, finding: [HORIZON_WAVE.md](HORIZON_WAVE.md), [HORIZON_RULE.md](HORIZON_RULE.md); F1201, F1228, F1294.
- Prior work: as cited there.

### X3. The light-cone coefficient without gravity

```math
C(n,s)=\frac{\Gamma\bigl(\frac{n+1}2\bigr)\,\Gamma\bigl(s+1-\frac n2\bigr)}
{\Gamma\bigl(\frac{1+s}2\bigr)\,\Gamma\bigl(\frac{2+s}2\bigr)}.
```

- Letters: n = D − 2, s the complex exponent of the source.
- Range: any D.
- Accuracy: exact; checked to 10⁻⁴⁰ for n = 18 to 1000.
- Fitted numbers: 0.
- Status: proved by hand (Proposition 2 of [LARGE_D.md](../LARGE_D.md)).
- Script: the checks named in [LARGE_D.md](../LARGE_D.md).
- Note, finding: [LARGE_D.md](../LARGE_D.md).
- Prior work: as cited for Proposition 2 there.

### X4. Zeros from two endpoints

```math
S_1(x)\simeq C_\kappa e^{\kappa x}x^{-a}+C_\zeta e^{\zeta x}x^{-b},\qquad
\Lambda x_j+q\ln x_j=L+2\pi ij,\qquad\Lambda=\kappa-\zeta,\quad q=b-a .
```

- Letters: S_1 is the transform, x_j its zeros, κ and ζ the two endpoints, L a constant.
- Range: large \|x\|.
- Accuracy: too low to place a zero: it misses the zero of a realistic planted function by 0.50, against a fixed bound
  of 0.15.
- Fitted numbers: the constants of the two ends are fitted on the zeros found.
- Status: numerical evidence; failed its fixed test as a predictor.
- Script: the `solver/inner_stokes` scripts named in the note.
- Note, finding: [STOKES_LINES.md](STOKES_LINES.md).
- Prior work: as cited there.

### X5. A one-pole profile

```math
\tilde\beta=A^*\,\mathrm{Re}\,\frac1{e^{-i\theta}+w\,e^{i\theta}} .
```

- Letters: β̃ is the profile at D = ∞, θ its phase, w a small number, A* its size.
- Range: D = ∞, solution 1.
- Accuracy: with the paper's constants it is low by 3.8 % at the fifth harmonic, 8.1 % at the seventh, 39 % at the
  nineteenth.
- Fitted numbers: 3 (A*, size and phase of w).
- Status: numerical evidence.
- Script: the scripts of [solver/eeg_profile](../solver/eeg_profile/).
- Note, finding: [EEG_PROFILE.md](EEG_PROFILE.md); F528, F764.
- Prior work: the formula is Eq. (16) of arXiv:2611.07007.

### X6. Exponents of the critical merger

```math
s^2+(D-2)\,s+2(D-2)=0,\qquad s_+=-2-\frac4n-\frac{16}{n^2}-\frac{80}{n^3}+O(n^{-4}),\qquad
D=\infty:\;s=\ell(\ell+1)-2 .
```

- Letters: s is the exponent of a disturbance of the cone in the merger of black strings; ℓ a Legendre degree.
- Range: any D.
- Accuracy: exact.
- Fitted numbers: 0.
- Status: checked symbolically.
- Script: the checks of [KOL_MERGER.md](KOL_MERGER.md).
- Note, finding: [KOL_MERGER.md](KOL_MERGER.md).
- Prior work: Kol, hep-th/0502033; Emparan and Suzuki, as cited there.

## What follows from what

Read a row as: the first formula, the second, how they are tied. "Same leading terms" does not mean that one gives the
other. A pair of labels that is not listed has no relation recorded here.

| from | to | relation | where shown |
|---|---|---|---|
| U3 | U2 | derived by hand (proved): U2 is what the null rays of the limit member meet | REVERSAL_FORMULA.md section 3 |
| U3 | U4 | formal: half an echo as a boost by w | REVERSAL_FORMULA.md section 8 |
| U3 | U1 | derived by hand (proved): U1 is the member c = 0 | REVERSAL_FORMULA.md section 2 |
| U2 | P7 | same leading terms: w → 2/√n for large n | REVERSAL_FORMULA.md section 3 |
| P1 | P4 | same leading terms: Δ∞ to 4×10⁻⁶ | FORMULA_FORMS.md |
| P3 | P4 | seen in numbers only: a fit of c0, c1 against Δ∞, Δ1 | FORMULA_FORMS.md, FIRST_ORDER.md |
| P5 | P4 | derived by hand: the same w1, w2, in P4 at 1, 3 or 5 harmonics | DERIVED_PERIOD.md section 6 |
| P7 | P6 | derived by hand (formal): F√x → π√((C²)′(0)/2) = 4.564 = 2π/√1.89506 | LIMIT_CURVE_SECOND.md section 3 |
| P7 | P13 | derived by hand (formal): far out F = 4 + 16x, so the step tends to 16 (D − 2)^(−3/2) | EVEN_SPACING.md section 7; F1214 |
| P15 | P8 | same leading terms: P8's correction vanishes at D = ∞ and multiplies P15 elsewhere | PERIOD_ALL.md |
| P9 | P10 | same leading terms: one form, with the table at D = ∞ or six numbers for it | PERIOD_EVERY.md |
| C2 | C3 | seen in numbers only: first coefficient −0.758113 against −0.758542 | GAMMA.md, FORMULA_FORMS.md |
| C2 | G4 | derived by hand: a1 of solution 1 is C2's coefficient; two codes give 3.0324522 and 3.032452 | DERIVED_RATES.md |
| C2 | G5 | derived by hand: γ = 1/λ, with λ summed from G5's coefficients | DERIVED_RATES.md |
| C2 | S2 | derived by hand (conditional): c2 = −a1 by a solvability identity | L2_MODE.md section 9 |
| G1 | G3 | derived by hand (formal, conditional on r_k): k − 1 pairs | MODE_COUNT_RULE.md |
| G2 | G3 | derived by hand (formal): the pairs are the zeros of the Stokes multiplier of G2 | MODE_COUNT_RULE.md |
| G1 | G7 | seen in numbers only: bounds on 2k − 1 − (J + E) | formulas.py |
| N1 | N5 | suggested by hand: the levels r_m²/2 are the phase rule; the argument fails past r²u = −1 | NO_ECHO_LOWER.md sections 1, 6 |
| G3 | N5 | the same integral for a straight center, which the true center is not | NO_ECHO_LOWER.md sections 1, 6 |
| N5 | G1 | seen in numbers only: one mode for each lower solution without an echo, a pair with one; the count only | NO_ECHO_LOWER.md section 4 |
| S1 | S4 | derived by hand: the vector identity follows from the tensor pair | A_all_modes_vector.md |
| S3 | S1 | derived by hand (proved): both are shifts of the spherical rates at D = ∞ | A_all_modes_shift.md |
| K1 | G5 | derived by hand: G5's 4P − T² is −4Q | LOCKED_PAIRS.md section 5 |
| K1 | K2 | derived by hand (formal): Q to first order in the pulsing | LOCKED_PAIRS.md section 2 |
| K1 | L6 | same leading terms: both are locks to a period; in L6 the strength enters as a power 2/3 | LOCKED_PAIRS.md section 5 |
| K1 | L1 | same leading terms only in that a square root changes sign; L1's merger is a fold, not a lock | LOCKED_PAIRS.md section 5 |
| L1 | L3 | derived by hand (formal): L3 carries the rings below the merger past it | RING_END.md |
| L2 | L4 | same leading terms: below the merger L2 gives D/2 − 1, L4's limit | RING_MAP.md section 4 |
| X1 | N4 | derived by hand (formal): the power (QY)^(−λ/α) is the cone exponent | CONNECTION_LAWS.md |
| N2 | N1 | same leading terms: at D = ∞, q = 1 | NO_ECHO_FORMULA.md |
| N3 | N4 | same leading terms: the same θ | CONNECTION_LAWS.md, NO_ECHO_LARGE_D.md |
| G2 | G5 | **refuted**: the averaged pair meeting at finite D; it does not meet | MODE_TONES_FINITE_D.md |
| onset from 1/[l (l + D − 3)] | test-wave onsets | **refuted**: 3.627 to 3.526 against 3.673 to 3.535 | WHY_TWO_LOBES.md |
| rules R and R/2 | X2 | **refuted** | HORIZON_RULE.md; F1294 |
| higher-order averaging | L6 | **refuted**: no order up to four gives the three ends within 0.33 | RING_RESONANCES.md |
| quadratic map of a ray | L1 | **refuted**: +31 %, +32 % against a 15 % bar | F1301 |
| zigzag and tail forms of the period law | solved periods | **refuted** at solutions 30 to 100 | LADDER_LAW.md; F1098 |

## Disagreements found

Both numbers are given. None is decided here.

| what | one value | the other |
|---|---|---|
| coefficient of 1/D in Δ of solution 1 | 10.37528 (10.375281 to 10.375285), derived, [SECOND_ORDER.md](SECOND_ORDER.md) | 10.374963996, the fit P3; other fits 10.37469 to 10.37525, [FORMULA_FORMS.md](FORMULA_FORMS.md) |
| coefficient of 1/D in γ of solution 1 | −0.7581130419, [GAMMA.md](../GAMMA.md) | −0.7585419196, the fit C3 |
| Δ at D = ∞ | 1.643893745125357514, certified | 1.6438931360 (the fit P3) and 1.6438975180 (the form of P1), [FORMULA_FORMS.md](FORMULA_FORMS.md) |

All three rows set fits against a derived or certified value.

## Failed and withdrawn

Do not try these again as they are.

| formula | why |
|---|---|
| period from the zigzag form or the tail form of the law in `LADDER_LAW.md` | both fail their marks at solutions 30 to 100: Δ(75) solved 0.462308, zigzag 0.462259, tail 0.461994; F1098 gives a reason |
| 29 and 49 term series on the cut (`formula_cut.py`) | superseded by P2; the 49 term one is kept only as a comparison |
| onset of growth from 1/[l (l + D − 3)] (`WHY_TWO_LOBES.md`) | gives D 3.627, 3.573, 3.539, 3.526 where the solves give 3.673, 3.604, 3.555, 3.535 |
| the averaged pair of G2 meeting at finite D | it does not meet ([MODE_TONES_FINITE_D.md](MODE_TONES_FINITE_D.md)) |
| the rules R and R/2 for the horizon wave (`HORIZON_RULE.md`) | refuted (F1294) |
| averaging the pulsing away at higher order to get the whole numbers of L6 | no order up to four brings the three ends within 0.33 |
| loss of ring radius as the cause of L1's end | it is an identity, B_α − B_a = 1, and cannot decide |
| the quadratic map for how long a ray stays above the end of L1 | misses its 15 % bar, +31 % and +32 % (F1301) |
| the forecast that gave the ray the whole push at once | 31 % short (F1306) |
| the next order of N5 from g(y) and the exponents | the planted control moves by 1.4 to 2.4 times the prediction ([NO_ECHO_LOWER.md](NO_ECHO_LOWER.md) section 6) |
| N5 at finite D as (1 − r²/n)(k + 1) | misses by up to 0.11 at D = 12 and 22 (section 8 there) |
| N5 with an echo, any lower solution | misses by 6 and more ([ECHO_LOWER.md](ECHO_LOWER.md)) |
