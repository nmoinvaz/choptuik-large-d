# Echoing solutions at much higher frequency? (#1326)

**Answer.** Numerical evidence at D = ∞, M = 3, ξ₁ 0.12, not a proof. A winding count of r₁ finds no zero in A 0.25–7.05
× ω/ω∞ 2.55–3.55 (areas 7, 8, 9: 918 points, every cell CLEAR). Below A = 0.25, r₁/A is a series in A² whose first term
outweighs the rest for A < A₀(ω/ω∞) = 0.64, 0.76, 1.03, 1.44, 2.20 at ω/ω∞ = 0.5, 1, 2, 3, 4 (stated geometric tail,
tested on held-out nodes), so no zero lies under the grids at those ω. The solver stops at ω/ω∞ 4.4 (A = 0.25) and 3.95
(A = 1.05). Open: ω/ω∞ above 3.55 at A ≥ 0.25; A above 7.05 at 2.55–3.55, where section 4 forecasts the next zeros (A
6.4–10.4 at 3.55); A < 0.25 between the sampled ω; M > 3. The steps were never stopped by a singularity (section 1).

## 1. The slow arcs are the integrator's rate rule, not a singularity (`hf_arc_sing.py`, `path_check.py`)
- **Where.** (0.75, 2.65), first evaluation, start 1×10⁻⁵ off in B₃: 20514 steps, 1391 s, all at t > 0.82 (ξ within 0.02
  of the real axis). D grows from 0.05 (t 0.7) to 28 (t 0.95), A₀ (the linearization's row-sum norm) to 4.8×10⁴, and the
  rule A₀h ≤ `NUM_RATE` = 2 cuts h to 4×10⁻⁵ while the Taylor rule for the columns allows 4×10⁻³. The trajectory alone
  crosses the arc in 95 steps. With `--num_rate=200` the evaluation takes 291 steps and the tune 89 s (1468 s), r₁ equal
  to 25 digits.
- **Higher ω.** From ω/ω∞ 2.85 a start 10⁻⁵ off gives D 10³–10⁵ and A₀ 10⁷–10¹³: rate 200 and 1e9 hit the 360 s limit at
  (0.35, 2.85) and (0.85, 3.05); with the rule off Newton diverges (|g| 3.5×10⁵ → 2×10⁶, (0.35, 3.05), `e6/`). The start
  must be good: `hf_points.py` predicts B₃/A³, C₃/A³ by Hermite interpolation of the records' values and tilts (in A²,
  or log in ω), 10⁻¹²–10⁻¹⁴ relative, and each point takes 2–4 evaluations to ω/ω∞ 3.55. The first Newton step is
  6×10⁻¹⁴ at (0.25, 3.7) and 2×10⁻¹⁸ at 4.5, where Newton stops contracting (|g| 3.6×10⁶ → 5.4×10⁶; the first evaluation
  is the same at 256 bits): the wall.
- **Singularities of tuned solutions** (Taylor ratios, N = 40, an estimate of order ~30, not a pole): ξ_s about
  0.12−0.14i, 0.137–0.168 from the arc's end at six points of A 0.25–1.65, ω/ω∞ 1.05–2.85; it comes 0.019 closer from
  ω/ω∞ 2.05 to 2.65 at A 0.75. Untuned traces give no usable estimate (`diag/`).
- **Path independence** (r₁ at the stored p_tuned, |Δr₁|/|r₁|, points (0.75, 2.05) and (1.25, 1.95)): start radius 0.06
  → 2×10⁻¹⁸, 0.09 → 3×10⁻¹⁴; start angle π/4 and 3π/8 → at most 3×10⁻²³ and 9×10⁻²²; arc 0.10 plus real leg → 5×10⁻²³;
  rate rule off → 0. The arc at 0.08 differs by 1×10⁻⁶ and 3×10⁻⁴ at 128 bits and by 1×10⁻²¹ at 256 (order 30, first
  point); 0.07 gives 3×10⁻⁵ at 256 and 6×10⁻²³ at 512 bits: precision, no singularity between 0.07 and 0.12. The arc
  through the lower half plane gives −r₁ (|Δr₁|/|r₁| = 2).

## 2. The count (`gap_count.py`, `hf_points.py`, `gap_loop.sh`; data/gap_count_cells.csv)
| area | A × ω/ω∞ | points | leaves | CLEAR | ZERO | box winding | sheet residual (bar 5e-3) |
|---|---|---|---|---|---|---|---|
| 7 | 0.25–1.65 × 2.55–3.55 | 211 | 140 | 100% | 0 | 0 | 6.6e-7 |
| 8 | 1.65–3.95 × 2.55–3.55 | 310 | 230 | 100% | 0 | 0 | 6.7e-6 |
| 9 | 3.95–7.05 × 2.55–3.55 | 397 | 310 | 100% | 0 | 0 | 4.2e-4 |

Points are the base grid (0.1 × 0.1) and the plant check's midpoints; areas share their edge columns. 21 earlier points
agree to 1×10⁻¹⁹; 15 points re-tuned at 192 bits agree to 4×10⁻⁶ (A = 7.05) or double precision. Points that hit the CPU
limit (7, 4, 3 in areas 7–9) had starts from one or two nodes on one side and converged from nodes on both sides.

## 3. Small A (`hf_series.py series`; data/hf_series.csv)
r₁/A = s₀ + s₁A² + …, interpolated on the six lowest nodes A ≤ 0.5 without A = 0.25 (held out; at ω/ω∞ 2.55–3.55 a point
of the counted grids). A₀ solves |s₀| = Σ|s_k|A^{2k} (k ≥ 1, six terms) plus a tail of ratio q = max|s_k/s_{k−1}|,
assumed; the test is the held-out error against that tail's bound (nodes with qA² ≥ 1 do not count). s₀, s₁ move under
10⁻⁹ with a 7th node.

| ω/ω∞ | \|s₀\| | q = \|s₁/s₀\| | A₀ | rel. error at A = 0.25 | worst held-out | \|r₁/A − s₀\|/\|s₀\| near A₀ |
|---|---|---|---|---|---|---|
| 0.5 | 1.24e-14 | 1.70 | 0.64 | 6e-11 | 1.6e-4 | 0.47 |
| 1 | 1.91e-13 | 1.20 | 0.76 | 1e-11 | 8.7e-4 | 0.55 |
| 2 | 7.36e-11 | 0.65 | 1.03 | 5e-13 | 1.5e-3 | 0.48 |
| 2.55 | 2.26e-9 | 0.45 | 1.24 | 8e-14 | 2.8e-3 | 0.51 |
| 3 | 3.94e-8 | 0.33 | 1.44 | 2e-14 | 1.6e-3 | 0.47 |
| 3.55 | 1.38e-6 | 0.22 | 1.78 | 3e-15 | 1.1e-4 | 0.40 |
| 4 | 2.65e-5 | 0.15 | 2.20 | 5e-16 | 5.6e-8 | 0.14 |

The last column is read at the node nearest A₀ (A = 1.0 at ω/ω∞ 4). The ratios fall with k, so q is generous. ω/ω∞ 6:
not reached.

## 4. Large ω (`hf_series.py wscan`, `collapse`, `band`; data/hf_wscan_A*.csv, hf_collapse.csv)
- **r₁ at A = 1** (ω/ω∞ 2, 2.5, 3, 3.5, 4): |r₁| = 4.0e-11, 1.05e-9, 2.85e-8, 7.98e-7, 2.29e-5; phase 297°, 162°, 10°,
  202°, 21°. d ln|r₁|/dω rises from 5.3 (0.65) to 6.65 (4.3) at A = 0.25 and is 6.2–6.7 at A = 1; the phase turns 743° →
  333° per unit ω. Smooth and monotone, no feature.
- **Observation** (not a law): R = (r₁/A)(A, ω)/(r₁/A)(0.25, ω) is nearly a function of x = A² e^{−λω}: rms misfit
  5×10⁻³ in ln|R| and 1.4×10⁻² rad (181 points, ω/ω∞ 2.55–3.55, λ = 0.7); λ = 0.6 gives 2.5×10⁻² and 6.5×10⁻² at ω/ω∞
  1.05–2.55. A power A² ω^κ fits worse and its κ drifts (−1, −2.25). x_c = |s₀/s₁| runs 0.59, 0.83, 1.55, 2.23, 3.05,
  4.6, 6.9 at ω/ω∞ 0.5–4.
- **Forecast** (`band`): the four ladder zeros sit at A²/x_c = 8.8, 15.8, 20.8, 23.4. The same band is A 4.4–7.2 at ω/ω∞
  2.55, 5.3–8.6 at 3.05, 6.4–10.4 at 3.55, 7.8–12.7 at 4. Area 9 covers the first up to A 7.05 of 7.2. Left for a count:
  A 7–10.4 at 3.55 and above.

## 5. Controls (run once; `final_controls.txt` of the raw folder)
| control | exit |
|---|---|
| `gap_count.py selftest` / `--mutate=corners`; `hf_points.py selftest --seed=GRID` (GRID: its docstring) / `--mutate=predictor` | 0 / 1 |
| `gap_count.py cells --dir=D` (areas 7–9) / `--mutate=sheet` | 0 / 1 |
| `gap_count.py plant --dir=D --gaps=7,8,9` / `--mutate=noplant`; `noise --dir=D` (15 points) / `--mutate=noise` | 0 / 1 |
| `path_check.py compare`: 14 paths 0; ρ 0.08 at 128 bits 1; `--differ=1e-3` (lower arc) ×2 0; `--mutate=shift` ×2 1 | see left |
| `hf_series.py series --w=` 0.5, 1, 2, 2.55, 3, 3.05, 3.55, 4 / `--w=2 --mutate=bound` | 0 / 1 |
