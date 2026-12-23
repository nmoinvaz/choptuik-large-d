# H2 at M = 3: a second implementation, written blind (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code `solver/proof/j1_h2_second.py` (python-flint 0.9.0, FLINT
3.6.0, ball arithmetic), checked against `b5_system.py` and `n0_inner.py`. Part 1 (the derivation, with the source line of every row) is
in the report of the run, not in this note. Status words as in [AGENTS.md](../AGENTS.md). Compared with
[J1_M3.md](J1_M3.md)'s `j1_h2_M3.py` (double precision) only; the first certificate was not opened until this was committed.

## Verdict

- **H2 closes at ln n = 82 with 4 targets at pad 10⁻¹²** (bar: at most 6): B5(1)'s edge anchor Z = 0.0026 (s₀ = 0.00248), then paths
  to the real targets 0.0030, 0.0036, 0.0045, 0.0055, the last bridge reaching u\* = 0.00855. ln n = 89: 3 targets, 100: 2
  (J1_M3.md 2: 4, 3, 2). *Conditional* (below), enclosed in ball arithmetic by one implementation.
- **The majorant along γ′ agrees with J1_M3 1 where it can be compared.** E_vol and Σx_Φ at the five targets (table below) are 0.1 to
  0.8 in ln lower than the sampled values (12.58 to 18.85) and 0.4 to 0.9 times the sampled sums (1.7×10⁷ to 9.2×10⁹), because the
  gains are local to the path and c is the smallest that stays in D (0.005 to 0.23), not 0.95 of it.
- **Two lines of F′ do not carry to M = 3.** (H8)(i) on the sector up to u\* is not supplied: B8(3)'s arc mode reaches |z| ≤ n^{−0.4}
  (B3_scope 15.1) and its full mode closes only for ln n ≥ 180 with ρ_max = 0.0035 (B3_scope 14.1). I replace it by continuation of
  Y_out along γ′ (*conjecture*). (H8)(ii)'s δ = (1, 200, 10, 20) is M = 1's, borrowed (B3_scope 15.4, A4). Lemma Π and J1_lemma 3's
  label bound hold at M = 3 (13 and 4 × 4); this majorant needs the first only through its dimension, 13 not 7.
- **Controls** (exit 1 each, `check --M=3 --actual=… --bridge --mutate=`): `sign`, `dropP`, `cells`, `c003`. At M = 1, u\* = 0.0092,
  c = 0.03 the bound is 4.7 to 1.2×10³ times the actual |Z¹| of `n0_inner.py`; at M = 3 20 to 3×10⁷ at 0.0081.

## 1. What is enclosed

Lemma S's series at M = 3 over the box x̂ ± 10⁻⁹ (N = 44, ball parameters) and its tube, the centre's ρ = 339.11 times 5781
(J1_tube_box.md 2; not rerun). Every cell of the sector, of γ′ and of the real axis is in D (arb test, r_p = 0.110; the largest
U₀|z|/(cos θ + sin θ) is 0.9993, the real segment U₀u\* = 0.99930). Jacobian blocks of z G⁰ by forward AD in ball arithmetic over each
cell and a state ball of radius 10⁻²⁰ (10⁻¹² on the real axis); the field is the exact M-model of B5_inner 1 (`field_exact`, equal to
`b5_system.Model.f_eps` to 10⁻⁵⁴). R_Φ is not Lemma 3's formula: it is ∂_τ of the exact Φ-rate, with S/(2z²) taken from the series
(equal to `b5_system`'s (f_ε − f₀)z/ε to 10⁻¹⁴). The majorant is a Metzler system in the arclength, solved cell by cell by a matrix
exponential (not an upper sum of Volterra integrals). B5(1)'s start is built from the sector sups at Z = 0.0020935: Perron 0.8537,
b + Lx < x checked in arb (x_Φ = 5.27×10⁴, 1.53×10⁴, 1.51×10⁴, 5.10×10⁴ for μ = −3, −1, 1, 3). 𝒢 = J_F(0) has eigenvalues
2.2370 ± 11.2786i, 2.2176 ± 3.8876i (enclosed, gap 7.39, δ = 0.01937, ‖V‖‖V⁻¹‖ = 2.323).

## 2. The majorant at the five targets (ln n = 82)

| target | 0.0045 | 0.006 | 0.0072 | 0.0081 | 0.00855 |
|---|---|---|---|---|---|
| c | 0.005 | 0.0339 | 0.1349 | 0.2013 | 0.2301 |
| E_vol | 12.47 | 13.95 | 16.18 | 17.84 | 18.60 |
| Σ x_Φ | 1.57×10⁷ | 6.74×10⁷ | 6.36×10⁸ | 3.39×10⁹ | 7.30×10⁹ |
| max x_P, max x_C | 1.57×10³, 19.6 | 6.73×10³, 28.1 | 4.69×10⁴, 56.2 | 2.35×10⁵, 172 | 5.07×10⁵, 338 |

Forecast of E_vol (12.5, 14.5, 17.0, 19.0, 19.2) and of Σx_Φ (1×10⁷, 6×10⁷, 8×10⁸, 5×10⁹, 6×10⁹) written before the first run: every
sum within a factor 1.6, E_vol 0.0 to 1.2 too high, targets 3 to 5 against 4, time 15 to 40 min a target against 15 s.
Sups over the path cells at 0.00855: γ_FP 80.2, γ_FF 12.0, γ_FC 98.2, γ_CP 1.42, γ_CC 3.87, γ_Cϑ 0.51, R_Φ 61.0, R_C 3.85, T_F 4.47;
over the sector Z = 0.0020935: 80.3, 11.9, 93.4, 1.39, 3.79, 0.50, 66.8, 3.79, 3.99.

## 3. The bridge and the chain

Real axis in the label frame (variables ã, e^{1/(2z)}|W_P|, e^{1/(2z)}|W_C|), the damping 1/(2z²) kept exactly, cells of relative
width 0.4 %, the Jacobian enclosed over the pad ball (no L_J). Reach of each anchor at ln n = 82, pad 10⁻¹²:

| anchor | B5 0.00248 | 0.0030 | 0.0036 | 0.0045 | 0.0055 |
|---|---|---|---|---|---|
| reaches | 0.00311 | 0.00389 | 0.00494 | 0.00673 | 0.00855 (u\*) |

## 4. Controls, and what was run

`check --M=3 --actual=inner_M3.json --bridge`: exit 0. Mutations exit 1: `sign` (fast rate), `dropP` (Φ ← P entries), `cells` (every second
tile), `c003` (c = 0.03 to 0.00855: U₀|z|/(cos + sin) > 1). `cells` and `dropP` are caught only by the check against a Volterra
trapezoid on the exact geometry (ODE / Volterra 1.0013 to 1.0494 at M = 3, 1.0008 to 1.0272 at M = 1), not by the bound against the actual Z¹.
The b-mode Lipschitz term is 3×10⁻²¹ against x_ϑ ≥ 20.4 and 2εx ≤ 3×10⁻²⁹ ≤ r_w = 10⁻²⁰.

## 5. Comparison with the first certificate

(to be written after the comparison)
