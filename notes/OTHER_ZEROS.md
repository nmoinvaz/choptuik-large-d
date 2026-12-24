# Is there a zero of the selection rule off the ladder? (#1326)

**Answer.** None is confirmed, in what could be counted. This is numerical evidence at D = ∞, not a proof. The ladder is
the family of solutions 1, 2, 3, … in [HARMONY.md](HARMONY.md). At M = 3, eleven areas that no earlier count had covered
were searched for zeros of the tuned r₁(A, ω). 85.7% of their area has winding 0, and besides solution 1 three kinds of
zero show.

- **Solution 2**, at (A, ω/ω∞) = (3.7706, 1.1286) in area 1.
- **(5.689113, 1.653483)** in area 2. It is most likely solution 5 seen with 3 harmonics (a judgment, section 2).
- **A chain of low-frequency zeros** in area 10. They fail the test of more harmonics (section 3).

The rest, 14.3%, is not resolved. All of it is in areas 2, 6, 10 and 11: A above 6.01, or ω/ω∞ below 1.1.

## 1. The areas, M = 3

| area | A × ω/ω∞ | ξ₁ | winding 0 | holds a zero | not resolved |
|---|---|---|---|---|---|
| 1 | 1.65–3.95 × 1.05–1.80 | 0.12 | 99.71% | 0.29%: solution 2 | 0 |
| 2 | 5.45–7.05 × 1.00–2.20 | 0.15 | 71.73% | 0.26%: (5.689113, 1.653483) | 28.01% |
| 3 | 0.25–1.65 × 1.05–2.55 | 0.12 | 100% | none | 0 |
| 4 | 1.65–3.95 × 1.80–2.50 | 0.12 | 100% | none | 0 |
| 5 | 3.95–5.55 × 1.45–2.45 | 0.12 | 100% | none | 0 |
| 6 | 3.95–5.55 × 0.30–1.10 | 0.12 | 31.74% | none located | 68.26% |
| 7 | 0.25–1.65 × 2.55–3.55 | 0.12 | 100% | none | 0 |
| 8 | 1.65–3.95 × 2.55–3.55 | 0.12 | 100% | none | 0 |
| 9 | 3.95–7.05 × 2.55–3.55 | 0.12 | 100% | none | 0 |
| 10 | 5.55–7.15 × 0.30–1.10 | 0.15 | 43.73% | two located, section 3 | 56.27% |
| 11 | 2.45–3.95 × 0.30–1.10 | 0.12 | 45.83% | solution 1, in a cell without a value | 54.17% |

Areas 7 to 9, and what is known below A 0.25 and above ω/ω∞ 3.55, are in [HIGH_FREQUENCY.md](HIGH_FREQUENCY.md).

"Not resolved" is of two kinds in the table of cells:

- INCOMPLETE (12.6% of all areas): a corner of the cell has no value, because the tune failed or was not run.
- REFINE (1.7%): the phase of r₁ turns too fast along an edge to be read. In areas 6 and 10, 26 of these cells
  show a winding of ±1. Each rests on a step of 179° to 180°, where r₁ changes sign, so it may be a zero or not. The
  two located zeros of area 10 were such cells until their edges were bisected.

- **Area 2** (0.54 of its 1.92 open). Nothing below A 6.01. Above it: 0.24 is the corner A ≥ 6.45,
  ω/ω∞ ≥ 1.8, where the path to ξ₁ 0.15 runs into a singularity; 0.20 more at ω/ω∞ ≥ 1.65, where tunes fail; and 0.09
  below 1.65, mostly midpoints not computed before the time cap.

## 2. Around the zero of area 2

At M = 5 a box around (5.689113, 1.653483) holds no zero, and the fifth zero lies lower:

| area, A × ω/ω∞ | M | ξ₁ | result |
|---|---|---|---|
| 5.43–5.49 × 1.335–1.395 | 5 | 0.12 | winding 1: the fifth zero |
| 5.57–5.81 × 1.53–1.77 | 5 | 0.10 | winding 0 in all 32 cells |

- **At M = 5** the tunes are at fixed (A, ω/ω∞), with no walk from M = 3. The first box is a known truth: the fifth
  zero, (5.455003, 1.362651), in raw `I1326-dh370/`. The second holds a move of 0.1 in A and in ω/ω∞ from the M = 3
  place. ω/ω∞ 1.395–1.53 between the boxes is not counted, nor is M = 7 there.
- **Radius.** A zero does not depend on ξ₁ (the new one agrees to 10⁻⁹ at 0.12 and 0.15), but the sheet S₃ = 0 away
  from zeros does at large A. The largest difference of the tuned (B₃, C₃) between ξ₁ 0.12 and 0.15:

| A | 5.45 | 6.05 | 6.45 | 7.05 |
|---|---|---|---|---|
| difference | 1.7×10⁻⁵ | 9.7×10⁻⁵ | 7.4×10⁻⁴ | 6.3×10⁻⁴ |

## 3. The low-frequency zeros

`solver/inner_stokes/data/low_zeros_by_M.csv` has them, each solved at ξ₁ 0.15 and 0.12.

- **They form a chain.** Along one curve r₁ is almost a real function, and each sign change of its small part is a zero.
  The windings alternate. For A 6.0 to 7.3 a line scan shows 9 sign changes at M = 3 and 8 at M = 5. Located so far:
  A = 6.281668, 6.435873, 6.731574 and 7.012253 at M = 3 (ω/ω∞ 0.474 to 0.502), and A = 6.793307, 6.944117 and
  7.091649 at M = 5 (ω/ω∞ 0.507 to 0.521).
- **They do not converge in the harmonics.** At M = 5 every tuned point of the box A 6.0–7.3 × ω/ω∞ 0.4525–0.5525 has
  \|F₅/F₃\| between 0.34 and 0.43, above the bar of 0.3, so M = 7 was not run. The box winds 0.
- **Not paired.** Which M = 5 zero continues which M = 3 zero is not known, since they lie closer to each other than any
  shift.
- **x1**, the low zero at (3.446218, 0.347607) for M = 3, leads Newton at M = 5 to (3.533922, 0.271899) with \|F₅/F₃\|
  0.402. It fails the same bar.

## 4. Method and checks

- **Method.** `solver/inner_stokes/gap_count.py`: `third_zero.py`'s tuned r₁, each cell's winding read from every tuned
  point on its edges (winding 0 with phase steps at most 60°, a zero with steps at most 120°). M = 5: `gap_count_m5.py`.
- **Tables** in `solver/inner_stokes/data/`: `gap_count_cells.csv`, `gap_count_zeros.csv`, `gap_count_m5.csv`. The
  header of `gap_count.py` gives the raw folder of each area and the command that rebuilds the first.
- **Known answers.** A box around solution 2 returns its stored zero to 2×10⁻⁶ and counts a planted zero. Leaving the
  plant out, moving the box or moving the stored zero fails.
- **Precision.** Re-tunes at 192 bits move r₁ by at most 3×10⁻¹⁴ of itself in areas 1 and 2, and by 7×10⁻¹¹ in area 10.
- **Sheet test.** The largest residual over the 11 areas is 2.2×10⁻³, against a bar of 5×10⁻³.
