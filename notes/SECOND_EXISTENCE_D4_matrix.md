# SECOND_EXISTENCE_D4_matrix: the matrix step for solution 2 at D = 4, 280 groups (#1326)

Branch wip/i1326-exmat. The note before this one is [SECOND_EXISTENCE_D4.md](SECOND_EXISTENCE_D4.md) (its review:
[SECOND_EXISTENCE_D4_review.md](SECOND_EXISTENCE_D4_review.md)). Program: `solver/rt/cone_matrix.py` (its docstring
lists the commands). Raw output: `I1326-exmat-dh610/` of the raw-data repository choptuik-large-d-raw2, commit 900cb5f5
(the 280 group matrices, 5.1 GB, stay on the machine; their SHA-256 are in the folder). Times are UTC, read from
`date -u`; the run was 2027-01-01, 09:22 to 15:40.

**Verdict.** The matrix step ran: the approximate inverse of the shooting matrix of the half echo, its norm S, Z1 and
the closing test 4 S² K₂ ε ≤ 1 exist for 280 groups. With K₂ = 2L/ρ alone the test holds (1.7×10⁻³, 2.7×10⁻² with S's
margin), but that is 1% of K₂. With the part of K₂ from the change of T (section 7 of SECOND_EXISTENCE_PROOF_STEPS.md)
**the test fails with the enclosed b**: 4 S² K₂ ε is 3.5 with S float and 57 with S plus its margin. With the estimated
b it is 0.14 and 2.3. So it does not close. The entries also carry classes (section 4): K₂ and L are float64 estimates,
and the evaluation noise of the linearized operator B is in no bound (section 5). *Numerical evidence*, not a
certificate.

## 1. Cost

One substep at full size, timed on three windows (i7-12700, one thread each, beside other jobs), and the run itself.

| part | n_c 500 | n_c 550 (used) |
|---|---|---|
| one substep: Taylor order, matrix products | 36 to 37, 750 to 774 | 38, 799 |
| one substep, CPU seconds (windows 0, 140, 270) | 82, 46, 48 | 59, 84, 65 |
| peak memory of a group | 0.71 GB | 0.86 GB |
| relative error bound of a substep's columns | 1.4×10⁻⁹ | 4.1×10⁻⁹ |
| all 280 windows × 4 substeps, from the pilot (CPU h, windows 0, 140, 270) | 28.9, 15.1, 15.6 | 22.6, 30.8, 24.7 |

| part of the run | measured | memory |
|---|---|---|
| 280 group propagators (10 processes, about 4 h wall, 09:49 to 13:50 UTC) | 39.8 CPU h (372 to 1027 s each) | 0.86 GB per process |
| products P(c, 0), P(G, b) | 22 s | F and B 2.6 GB each on disk |
| sweep of S, one column b per task, 10 processes | 1066 s wall | not measured |
| S's rounding margin | under 1 min | not measured |
| Δ(G, b) and Z1, 10 BLAS threads | 2463 s wall | the groups' maps 5.1 GB, X = Δ-plus-P chains 2.6 GB on disk |
| ball (`cone_ball.py`, 280 groups) | see `ball_s2_g280.log` | |

Total CPU about 50 h, under the 90 to 500 h of the review and far under the 500 h stop. The assembly (sweep, Δ) scales
as G², so 140 groups cost about a quarter of it, and the propagators' CPU is about the same as at 280 (same windows).
The 140-group case was not run. `data/exist2_matrix_cost.csv` has every group's time (`cone_matrix.py cost`).

## 2. Known case

`cone_linear.py` on solution 1 with 35 groups: S = 3.068×10⁴ at n_c 200, k₁ 120 and 3.150×10⁴ at n_c 400, k₁ 300 (Z1
2.6×10⁻⁶), the 3.1×10⁴ of the table of SECOND_EXISTENCE_D4.md. `cone_ball.py`, same case: L = 590.2 (group 1), ρ = 10⁻⁴,
K₂ = 1.18×10⁷ (as in `data/exist2_ball.csv`). The table says L is 410 to 490: **a discrepancy in the note** (not fixed
here).

## 3. Solution 2, 280 groups

The matrices are those of the certified orbit's windows (`cone_matrix.py orbit`), not of the float64 orbit: the two
differ by 5.5×10⁻⁷ in the windows at 35 nodes (the note says about 10⁻⁹ for the float orbit: **a discrepancy, not
investigated**) and by 8.9×10⁻⁹ in T. Each window's joint is continuous to 3.6×10⁻¹⁵.

| quantity | value | what it is |
|---|---|---|
| multipliers of J U(G, 0) | 64392.244, 878.336, 72.443, 3.6857, 1.0000 | within 1.3×10⁻⁶ of the float64 orbit's |
| largest bound of a group map's rounding and Taylor tail (`maxD`) | 2.95×10⁻¹¹ (tails at most 7×10⁻¹⁸) | bound with a margin |
| S, float64 sums (worst group c = 253, smallest over c 1.50×10⁵) | 5.199×10⁵ | estimate |
| rounding margin of S's sums | 7.4×10⁵ at the worst c | bound with a margin |
| S plus the margin | 2.079×10⁶ | bound with a margin |
| ‖A‖ of the bordered inverse on degrees ≤ 400 | 45.1 | |
| Z1, composed with A (rounding, inverse residual, rows above k₁) | 7.2×10⁻⁴ | bound with a margin |
| Z1, absolute values first | 0.126 | bound with a margin |
| the cut at n_c, the tail above k₁ | 4.5×10⁻¹⁰, 2.6×10⁻⁵ | estimates |
| residual of the orbit (q plus W, largest window) | 1.23×10⁻²⁶ | ball arithmetic |
| ε = residual × group length × L | 3.76×10⁻²⁵ | estimate (L) |
| ρ, L, K₂ = 2L/ρ (without the T part) | 3.16×10⁻⁶, 6.57×10³, 4.15×10⁹ | estimates |
| c_D, c_conv (`exgaps_tpart.py`) | 2.075×10⁷, 3.017×10³ | estimates (float64, closed-form tail) |
| b estimated (ln L/τ_g), b enclosed (`exrig_tpart.py`) | 1.887×10³, 2.121469×10⁵ | estimate; bound, conditional on the reading of Lemma 2 and 3 |
| K₂ with the T part, b estimated, b enclosed | 3.516×10¹¹, 8.686×10¹² | estimates (L) |
| 4 S² K₂ ε, 2L/ρ only: S float, S plus the margin | 1.7×10⁻³, 2.7×10⁻² | estimate |
| 4 S² K₂ ε with the T part, b estimated: S float, S plus the margin | 0.143, 2.29 | estimate |
| 4 S² K₂ ε with the T part, b enclosed: S float, S plus the margin | 3.53, 56.5 | estimate: **fails** |
| 2 S ε against ρ | 1.6×10⁻¹⁸ against 3.2×10⁻⁶ | estimate |

`data/exist2_matrix_S.csv` has S by c, `data/exist2_matrix_close.csv` the test's rows with their classes. S is the table
of `cone_linear.py`'s definition: the sum over b of the column sums of K(c, b) = P(c, 0) A J P(G, b) − [1 ≤ b ≤ c] P(c,
b), weighted, maximum over c.

**Composition.** The bound of |V(G, b) − P(G, b)| is Δ(G, b) = Σ_a (|P(G, a+1)| + Δ(G, a+1)) E′_a |P(a, b)|
(`delta_recursion`); the first version of `z1` had left Δ out of the sum, as `cone_linear.py` does (found by the review
of SECOND_EXISTENCE_PROOF_STEPS.md section 6). Inside a group `cone_cert_linear.compose` has the term. Planted data
(`ztest`): the recursion holds in every entry of 40 random draws, and the versions without Δ (`--mutate=first`) and with
the bound applied from the wrong side (`swap`) miss.

## 4. What each number is

| class | entries |
|---|---|
| ball arithmetic | the orbit's residual 1.23×10⁻²⁶ and its defect tables (cone_defect.py), T |
| bound with a margin (float64, first order, no directed rounding) | the group maps' rounding and Taylor tails (`maxD`), S's rounding margin, Z1's rounding, composed, inverse-residual and rows parts, Δ(G, b) |
| estimate | S (float sums), L, ρ, K₂, ε (through L), the cut at n_c, the tail above k₁, the bound of the node-count noise (section 5), the closing numbers |

Only the first two may enter the closing test; **the test as printed uses estimates** (L, K₂), so it cannot be closed
with admissible entries alone. The margins stand for first order: second-order terms in u are left out, and the
recursion of Δ rounds up by 1 + 4γ only.

## 5. What is not covered

- **Noise of B.** On group 275, the maps made with 8, 14 and 20 time nodes differ by 1.9, 1.9 and 1.5×10⁻⁷ in the norm
  (`interp.json`), 151 times the group's bound (1.29×10⁻⁹): the difference does not fall with more nodes, so it is not
  an interpolation defect and is taken to be the float64 evaluation of DN on the coefficient functions, amplified by the
  weights (a reading of one group, not separated further). If every group's bound were that much larger, Z1 (composed)
  would be 0.109 and Z1 (absolute values first) 19. Both are *estimates* (one group, scaling linear), and S and the
  inverse A carry the same noise untested. `cone_matrix.py interp` makes the numbers (`--mutate=same` exits 1).
- The float64 coefficients of the orbit and of DN need certified arithmetic. The interpolation of B in the time is
  estimated, not bounded.
- L is measured on E_η*, not on E_η_m. The third term of the T part (X₂, 10⁻⁹ of K₂ in the note's table) is left out.
  The test fails with the enclosed b by a factor of 3.5 (S float) or 57 (S plus the margin); it passes with S float only
  for b below b = 5.5×10⁴ (this S and ε), and with S plus the margin for no b, since c_D alone puts K₂ at 2.8×10¹¹ (1.8
  at the margin). A tighter S margin and a tighter b are both needed.
- S is formed from the stored maps P, not from the exact maps V; the difference is bounded by Δ(c, b) for every c and b,
  which is not done.
- The approximate inverse A is float64; the bound of its residual is in Z1, its size is not certified.
- The cut at n_c and the tail above k₁ come from the float64 comparison flow, not from Statement 2's certified tails.
- The equivalence of the flow and the field equations, the count of growing modes, and the certified ball (Lemma 21) are
  the notes' other steps.
- Discrepancy: the certified windows differ from the float64 orbit by 5.5×10⁻⁷ at 35 nodes, more than the note's 10⁻⁹
  for that orbit.

## 6. Controls

| check | clean | control | exit of the control |
|---|---|---|---|
| `check` (windows against the float orbit) | 0 | `--mutate=shift` | 1 |
| `gcheck` (group map at n_c 100 against its own halved-step run, entrywise bound) | 0 | `--mutate=smallbound`, `order` | 1, 1 |
| `stest` (sweep against the definition and 80-bit sums) | 0 | `--mutate=dropsub`, `nomargin` | 1, 1 |
| `ztest` (Δ on planted data) | 0 | `--mutate=first`, `swap` | 1, 1 |
| `mult` (multipliers) | 0 | `--mutate=dropgroup` | 1 |
| `scheck` (S at four groups from the definition, at most 9×10⁻¹² apart) | 0 | `--mutate=halved` | 1 |
| `interp` | 0 (finding: 151) | `--mutate=same` | 1 |
| `close` (exits 1: the test fails with b enclosed; the output lists each reason) | 1, reason: the test only | a group left out (`mult_dropgroup.json`), `--mutate=orbit` (the float orbit's 5.5×10⁻⁷ for ε), `--mutate=halved`, `--mutate=nottpart` (drops 2c_T L) | 1 each, each adds its own reason: multipliers; 2Sε > ρ; S against its definition; K₂ against the note's table |

`stest` needs an 80-bit `np.longdouble` (x86) and stops with a message on an ARM Mac.
