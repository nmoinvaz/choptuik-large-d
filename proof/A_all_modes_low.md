# A_all_modes_low: do tensor and vector modes of solution 1 grow below D = 200? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/inner_conv/mode_wave_grid.py` (with `mode_tensor.py`,
`mode_vector.py`), table `solver/inner_conv/data/mode_wave_grid.csv`. Logs and small states: raw folder `I1335-low/`
(README.md). Nothing here is reviewed. Older notes: [tensor](A_all_modes_tensor.md), [vector](A_all_modes_vector.md),
[scalar](A_all_modes_scalar.md).

**Verdict.** From D = 150 down to D = 45.05 no tensor or vector mode of solution 1 grows, for l = 2, 3, 4, 6
(*numerical evidence*). The tensor rate is −l to within 4×10⁻⁶ at l = 2 for D from 150 to 50 and shows no trend toward
0 (D = 45.05: −1.99994, not converged, section 2). The vector rate is below 1 − l and moves away as D falls: l = 2
gives −1.0150, −1.0275, −1.0492, −1.0901, −1.1108 at D = 150, 100, 70, 50, 45.05, against −1.0100 at D = 200. For l ≥
3 the stars of section 2 (changes above 10⁻³) begin between D = 60 and 50. At l = 4 and 6 the rightmost vector
eigenvalue becomes a complex pair, at D ≈ 70 and 100 (Im 0.26 and 0.38 at those D, Re −3.41 and −5.40); no tensor pair
does. Solution 2 at D = 10000, 2002: only the spherical-type 0.207 survives, at −l + 0.207 (section 3). **Below D = 45
nothing is computed.** Both methods tried fail there (section 4), so D = 4 to 45 stays open, including D = 5 for
gravitational waves.

## 1. States and checks (series route, `conv.py go` states, J = 46, M = 17, ρ = 0.05)
States for D = 150, 100, 70, 50, 45.05 are the given ones; 67.74, 60.01, 55 were made by `conv.py go` from D = 70.
Periods against `hp/data/solutions_all_D.csv` (`deltacheck.csv`; the table is read by a line through its four nearest
rows, whose own error is about 10⁻⁶ at D = 45): ≤ 1.1×10⁻⁷ for D ≥ 55, −4.8×10⁻⁷ at 50, −5.6×10⁻⁶ at 45.05, −2.3×10⁻⁴
at 40.02.

| check | result | control, exit 1 |
|---|---|---|
| `zero` (l = 0, odd class: λ = 0 and the eigenvector is the field), 8 states | λ ≤ 3.4×10⁻⁹ for D ≥ 55, 3.5×10⁻⁸ (50), 4.4×10⁻⁷ (45.05); 1 − cos ≤ 3×10⁻¹¹ | `--mutate=parity` at D = 70 |
| `resid` (eigenvector into the covariant equation) l = 2, D = 150 to 60 | tensor ≤ 5.7×10⁻¹², vector ≤ 1.5×10⁻¹⁰ | `--mutate=angular`: 0.96, 6.9×10⁻³ |
| a set to 1 (`controls --which=a1`: E = 0 in the operator, true b in `resid`) | | 3.1×10⁻⁵ against 3.2×10⁻¹², D = 70 |
| vector friction n − 1 (`controls --which=nfriction`, flat b) | | b = 0.0048772 against 0.0048780 |
| `count` l = 2, size (30, 13), D = 100, 70, 60.01 (`step1_count*.log`) | tensor 0 right of −0.1; vector +1 right of −1.5, 0 right of −0.5 | `--want=1` at −0.5 |
| `count` l = 2, D = 45.05 | same, except +6 right of −1.5 (vector: unconverged at this size) | |

## 2. Rates (rightmost eigenvalue, even class; * = changes by more than 10⁻³ under J − 8 or M − 4)
The table `data/mode_wave_grid.csv` gives both classes; they agree to the printed digits (the odd class is the even
one plus iω). The change between sizes is not an error bar: all sizes share the background and the machine's rounding.

| tensor l | D 150 | D 100 | D 70 | D 67.74 | D 60.01 | D 55 | D 50 | D 45.05 |
|---|---|---|---|---|---|---|---|---|
| 2 | −2.000001 | −2.000002 | −2.000003 | −2.000004 | −2.000004 | −2.000003 | −2.000001 | −1.99994* |
| 3 | −3.000001 | −3.000003 | −3.000007 | −3.000007 | −3.000007 | −3.000005 | −2.99998* | −2.9998* |
| 4 | −4.000002 | −4.000006 | −4.000012 | −4.000012 | −4.000013 | −4.000009 | −3.9999* | −3.998* |

| vector l | D 150 | D 100 | D 70 | D 67.74 | D 60.01 | D 55 | D 50 | D 45.05 |
|---|---|---|---|---|---|---|---|---|
| 2 | −1.0150 | −1.0275 | −1.0492 | −1.0520 | −1.0643 | −1.0753 | −1.0901 | −1.1108* |
| 3 | −2.0411 | −2.0833 | −2.1747 | −2.1895 | −2.2707 | −2.418* | −2.404* | −2.387* |
| 4 | −3.0811 | −3.1893 | −3.4088 | −3.4038 | −3.384 | −3.370* | −3.354* | −3.336* |

l = 6 is in the CSV (tensor −6.000006 to −6.00003 for D ≥ 67.74, starred below; vector −5.24 at D = 150, −5.30 to
−5.40 below). The vector l ≥ 3 rows are a complex pair when the odd-class eigenvalue is off the real axis: l = 4 from
D = 70 (Im 0.26 at 70, 0.58 at 45.05), l = 6 from D = 100 (0.38 to 0.98), l = 3 from D = 55 (0.08, starred). l = 2
stays real. The rates move away from −l (tensor) and 1 − l (vector) by the amounts above; no entry is within 0.9 of 0.

## 3. Solution 2 (D = 10000 and 2002; `s2_*.csv`, J = 46, M = 21)
| type, l | D 10000 | D 2002 |
|---|---|---|
| tensor 2 | −1.792331 ± 1.189i | −1.789573 ± 1.195i |
| vector 2 | −0.792671 ± 1.188i | −0.791272 ± 1.189i |
| tensor 3 | −2.792171 ± 1.190i | −2.788776 ± 1.202i |
| vector 3 | −1.792691 ± 1.189i | −1.791372 ± 1.195i |
Imaginary parts are of the odd class. The D = ∞ values are −1.793023 and −0.793024; the shifts are 7×10⁻⁴ and 3.5×10⁻⁴
at D = 10000, 3.4×10⁻³ and 1.8×10⁻³ at D = 2002 (changes under J − 8, M − 4: ≤ 5×10⁻⁵). Re λ is below 0 for every l ≥
2.

## 4. Below D = 45: why there is no rate
- **Series route.** States made by `conv.py go` below 45 have the wrong period (`deltacheck.csv`: −2.3×10⁻⁴ at 40.02,
  −1.4×10⁻² at 36, −0.13 at 30.07, −0.30 at 21) and fail `zero` (`zerocheck_below45.csv`: λ = 2×10⁻⁶ at 40.02 with 1 −
  cos 4×10⁻⁸, 2.5×10⁻⁴ at 36, 0.047 at 32, 0.066 at 30.07). M = 23 states, made by stepping down from 45.05, are off
  by 1.1×10⁻⁵ (42), 1.2×10⁻⁴ (39), 2.3×10⁻³ (36). A lift in M at fixed D = 30 does not converge. The harmonic series
  needs more harmonics than the homotopy reaches.
- **Grid in x² (`mode_wave_grid.py`, Chebyshev nodes, no condition at x = 1).** `flat` passes (the first four −l − k
  to 4×10⁻⁵ at Nq = 6 for n ≤ 8 and Nq = 4 for n = 65.74; `--mutate=parity` exit 1). `flat --nq=14` fails: rounding
  destroys the flat eigenvalues at larger Nq. At D = 67.74 `zero` finds ψ = 1 (λ = 6×10⁻⁹, Nq 4) but not the field
  (nearest eigenvalue 1.78 and −1.89 at Nq 4, 6). At D = 10 neither Nq 14 nor 18 finds it. `mp_monodromy` at D = 10,
  Nq 18, 256 bits: rightmost Floquet exponents +4.08 ± 0.66i, +3.84 ± 2.09i, so the truncation itself has unstable
  spurious modes. The second-order form (`--second`, coefficient 4q(q − c²) zero at the cone) removes them at D = 10
  for Nq ≥ 14 (rightmost Re 0, the ψ = 1 copies) but the field zero drifts (nearest 0: 0.0024, 0.060, −0.16, −0.47 at
  Nq 10, 12, 14, 16) and at D = 67.74 spurious Re λ grows with Nq (1.3 to 7.1). `lowD_scan.log` (second-order form, Nq
  12, 14, 16, Mp 12): at D = 10 the l = 2 tensor mode that should sit at −2 comes out at −1.25 to −1.44. At D = 8, 6,
  5, 4 eigenvalues with Re λ from +0.1 to +1.8 appear (Im 1 to 17) for l = 0 and 2, both types, and the field zero is
  off by 0.01 to 0.3. I do not read them as growing modes: their values move with Nq, the exact zeros fail, and the
  first-order grid at D = 10 showed spurious +4 in the 256-bit run. Nothing is established there. The grid gave no
  rate. A grid with characteristic variables, or shooting in x per harmonic, would be the next try.
- Martín-García and Gundlach (D = 4) and Porto Veronese and Gundlach (D = 5) find decay; I did not reproduce either.

## 5. What to change in the older notes (not done here)
(a) Tensor note section 7 says the series cannot supply D = 5: `conv.py go` states reach D = 45 here. The harmonic
count stops them before the radius does (0.077 at D = 67.74, 0.126 at D = 13). (b) Scalar note: its l = 1 control
fails at D = 50 and 45.05 on states for which tensor `zero` passes (3.5×10⁻⁸, 4.4×10⁻⁷), so the cause is not the
states alone. (c) Vector note section 5 can add D = 150 to 45.05; the complex pairs at l ≥ 4 are not in its D ≥ 200
table.

## 6. Commands (from `solver/inner_conv`; `S` = states folder, `first_<D>.npz`)
    mode_wave_grid.py ladder --type=tensor|vector --states=S --Ds=150,100,70,67.74,60.01,55,50,45.05 --out=FILE   (one type per process)
    mode_wave_grid.py zerocheck --states=S --Ds=... --tol=1e-5 --out=FILE;   merge --parts=T,V --zero=Z --states=S --csv=data/mode_wave_grid.csv;   md CSV
    mode_wave_grid.py flat [--mutate=parity];  controls --which=a1|nfriction;  deltacheck --files=...;  scan | mp_monodromy | zero | bgcheck STATE --nq= ...
float64 except `mp_monodromy` (python-flint, 256 bits); no 80-bit longdouble.
