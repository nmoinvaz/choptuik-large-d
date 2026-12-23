# H2 at M = 3: a second implementation, written blind (#364)

Written by Claude (Anthropic) for t5, under Nathan Moinvaziri's direction. Code `solver/proof/j1_h2_second.py`
(python-flint 0.9.0, FLINT 3.6.0, ball arithmetic), checked against `b5_system.py` and `n0_inner.py`. Status words as in
[AGENTS.md](../AGENTS.md). Compared with [J1_M3.md](J1_M3.md)'s `j1_h2_M3.py` (double precision) only; the first
certificate was not opened until this was committed.

## Verdict

- **H2 closes at ln n = 82 with 4 targets at pad 10⁻¹²** (bar: at most 6): B5(1)'s edge anchor Z = 0.0026 (s₀ =
  0.00248), then paths to the real targets 0.0030, 0.0036, 0.0045, 0.0055, the last bridge reaching u\* = 0.00855. ln n
  = 89: 3 targets, 100: 2 (J1_M3.md 2: 4, 3, 2). *Conditional* (below), enclosed in ball arithmetic by one
  implementation.
- **The majorant agrees with the first certificate** to 0.03 in E_vol and 3.5 % in Σx_Φ at equal c (§5); at the smallest
  c in D it is 0.1 to 0.8 in ln below J1_M3 1's sampled values (table).
- **Two lines of F′ do not carry to M = 3.** (H8)(i) on the sector up to u\* is not supplied: B8(3)'s arc mode reaches
  |z| ≤ n^{−0.4} (B3_scope 15.1) and its full mode closes only for ln n ≥ 180 with ρ_max = 0.0035 (B3_scope 14.1). I
  replace it by continuation of Y_out along γ′ (*conjecture*). (H8)(ii)'s δ = (1, 200, 10, 20) is M = 1's, borrowed
  (B3_scope 15.4, A4); it covers B8(3)'s certified values (10⁻⁶, 200, 3.727, 7.455) from ln n = 66 on (B3_scope 15).
  Lemma Π and J1_lemma 3's label bound hold at M = 3 (13 and 4 × 4); this majorant does not use Π.

## 1. What is enclosed

Lemma S's series over the box x̂ ± 10⁻⁹ (N = 44, ball parameters) and its tube, the centre's ρ = 339.11 times 5781
(J1_tube_box.md 2, not rerun). Every cell of the sector, of γ′ and of the real axis is in D (arb test, r_p = 0.110;
largest U₀|z|/(cos θ + sin θ) 0.9993, the real segment U₀u\* = 0.99930). Jacobians of z G⁰ by forward AD over each cell
and a state ball of radius 10⁻²⁰ (10⁻¹² on the real axis), for the exact M-model of B5_inner 1 (`field_exact` equals
`b5_system.Model.f_eps` to 10⁻⁵⁴). R_Φ is ∂_τ of the exact Φ-rate with S/(2z²) from the series, not Lemma 3's formula
(equal to `b5_system`'s (f_ε − f₀)z/ε to 10⁻¹⁴). The majorant is a Metzler system in the arclength, solved per cell by a
matrix exponential. B5(1)'s start from the sector sups at Z = 0.0020935: Perron 0.8537, b + Lx < x checked in arb, x_Φ =
5.27, 1.53, 1.51, 5.10×10⁴ (μ = −3 to 3). 𝒢 = J_F(0): eigenvalues 2.2370 ± 11.2786i, 2.2176 ± 3.8876i (enclosed, gap
7.39, δ = 0.01937, ‖V‖‖V⁻¹‖ = 2.323).

## 2. The majorant at the five targets (ln n = 82)

| target | 0.0045 | 0.006 | 0.0072 | 0.0081 | 0.00855 |
|---|---|---|---|---|---|
| c | 0.005 | 0.0339 | 0.1349 | 0.2013 | 0.2301 |
| E_vol | 12.47 | 13.95 | 16.18 | 17.84 | 18.60 |
| Σ x_Φ | 1.57×10⁷ | 6.74×10⁷ | 6.36×10⁸ | 3.39×10⁹ | 7.30×10⁹ |
| max x_P, max x_C | 1.57×10³, 19.6 | 6.73×10³, 28.1 | 4.69×10⁴, 56.2 | 2.35×10⁵, 172 | 5.07×10⁵, 338 |

Forecast of E_vol (12.5, 14.5, 17.0, 19.0, 19.2) and of Σx_Φ (1×10⁷, 6×10⁷, 8×10⁸, 5×10⁹, 6×10⁹) written before the
first run: every sum within a factor 1.6, E_vol 0.0 to 1.2 too high, targets 3 to 5 against 4, time 15 to 40 min a
target against 15 s. Sups over the path cells at 0.00855: γ_FP 80.2, γ_FF 12.0, γ_FC 98.2, γ_CP 1.42, γ_CC 3.87, γ_Cϑ
0.51, R_Φ 61.0, R_C 3.85, T_F 4.47; over the sector Z = 0.0020935: 80.3, 11.9, 93.4, 1.39, 3.79, 0.50, 66.8, 3.79, 3.99.

## 3. The bridge
Real axis in the label frame (ã, e^{1/(2z)}|W_P|, e^{1/(2z)}|W_C|), damping 1/(2z²) kept exactly, cells of relative
width 0.4 %, the Jacobian enclosed over the pad ball (no L_J). Reach at ln n = 82, pad 10⁻¹²: B5 anchor 0.00248 →
0.00311; targets 0.0030 → 0.00389, 0.0036 → 0.00494, 0.0045 → 0.00673, 0.0055 → 0.00855 (u\*).

## 4. Controls, and what was run

`check --M=3 --actual=inner_M3.json --bridge` exits 0; `--mutate=sign` (fast rate), `dropP` (Φ ← P), `cells` (every
second tile), `c003` (c = 0.03 to 0.00855: U₀|z|/(cos + sin) > 1) exit 1. `cells` and `dropP` are caught only by the
check against a Volterra trapezoid on the exact geometry (ODE / Volterra 1.0013 to 1.0494 at M = 3, 1.0008 to 1.0272 at
M = 1), not by the bound against the actual Z¹. The b-mode Lipschitz term is 3×10⁻²¹ against x_ϑ ≥ 20.4; 2εx ≤ 3×10⁻²⁹ ≤
r_w = 10⁻²⁰.

## 5. Comparison with the first certificate (`j1_h2_path_M3.py`, J1_h2_M3_cert.md; opened after the commit of §§1 to 4)

At the first certificate's c (0.01, 0.0612, 0.1672, 0.2339, 0.2339), mine / theirs: E_vol 12.534 / 12.518, 14.292 /
14.273, 16.764 / 16.736, 18.521 / 18.488, 18.681 / 18.651; Σx_Φ 1.66 / 1.72×10⁷, 9.58 / 9.76×10⁷, 1.153 / 1.162×10⁹,
6.74 / 6.76×10⁹, 7.90 / 7.95×10⁹. Both are upper sums of their cell width: mine at 0.004 gives 18.681, 18.642, 18.622 at
widths 0.004, 0.002, 0.001 (limit 18.60); theirs gives a limit 18.62. The 3 % of Σx_Φ at 0.0045 is their start: x_Φ =
5.44×10⁴ against my 5.27×10⁴ (Perron 0.8537).

| constant (path sup, at 0.00855) | γ_ΦP | γ_ΦΦ | γ_ΦC | γ_CP | γ_CC | γ_Cϑ | R_Φ | R_C | T_F |
|---|---|---|---|---|---|---|---|---|---|
| this code | 80.2 | 12.0 | 98.2 | 1.42 | 3.87 | 0.51 | 61.0 | 3.85 | 4.47 |
| first certificate | 80.3 | 12.0 | 98.7 | 1.43 | 3.87 | 0.515 | 64.0 | 3.85 | 4.47 |

Real-axis sups from the 0.0027 anchor (mine / theirs): R_Φ 46.2 / 47.8, R_C 3.55 / 3.60, T_F 2.93 / 3.13. Chain, pad
10⁻¹² (anchor Z; targets): ln n = 82 mine 0.0026; 0.0030, 0.0036, 0.0045, 0.0055 (4) against 0.0027; 0.0030, 0.0036,
0.0045, 0.0058 (4); 89 mine 3 against 4; 100 mine 2 against 2; mine at 70: 6. With their pad read as x′ε/z ≤ pad (my pad
2.5×10⁻¹⁵) mine is still 4 at 82.

Findings (upper bounds differ by the cell width; the only value below a sampled one is 3):
1. **R_Φ, path sup, 61.0 against 64.0:** both are wrapped by the cell width (mine 5 times finer); the pointwise maximum
   on the sector at Z = 0.0027 is 54.3, J1_M3's sampled value, reproduced. Neither is wrong.
2. **x_ϑ at the target: 40.6 against 67.3.** They take T_F as a sup over the path; the b-mode integral of B_chain 17.3
   counts only the last window, so mine takes the end cell's (2.4 against 4.3). Both are valid, mine is right where it
   is used (the C row per cell).
3. **At the same c both E_vol at 0.0072 to 0.00855 are 0.1 to 0.2 below J1_M3's sampled 16.88, 18.67, 18.85.** The
   sampled sups run over the sector |z| ≤ t, which leaves D near arg z = α; the path stays inside, so the sampled value
   was not a bound on the path.
4. **(H8)(i):** their §5 lists it as an input of B8(3). B8(3) gives only the arc mode |z| ≤ n^{−0.4} (B3_scope 15.1) and
   its full mode closes at ln n ≥ 180 (14.1). Mine flags it; this is the line that is not proved at M = 3 (both
   programs).
5. **Lemma Π** is listed as assumed and used by them; neither majorant uses it (absolute values along γ′). It holds at M
   = 3 with 13 for 7.
6. **Rows one lacks.** They have J_max (not read, §6) and G_max 63.6, vt_lip 6850; mine has none of J_max (the Jacobian
   is enclosed over the ball) and G ≤ 100, Λ_ϑ = 752 checked per cell. Their pad needs L_J (J1_lemma 3), mine encloses
   the Jacobian over the pad ball (so 3 targets at 89 against their 4). They lack a forecast written before the run
   (their note says so); mine was.

*Certified* by both programs, given lemma S(3) with the tube of J1_tube_box.md (5781×, not rerun), Braaksma's theorem
and the borrowed δ: γ′ ⊂ D, the constants of the table, B5(1)(3)'s x⁰ at Z₀ (to 3 %), the majorant at the five targets
(to 0.03 in ln), and H2 at ln n = 82 with 4 targets at pad 10⁻¹². *Conjecture* (neither proves it): (H8)(i) on γ′ at M =
3.
