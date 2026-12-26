# Theorem B(3) as one chain: one command, one page (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction; not checked by a mathematician.
Status words as in [AGENTS.md](../AGENTS.md). Code in `solver/proof/`: `b3_chain.sh`, `b3_chain_map.py` (writes
`b3_chain_map.csv`), `b3_chain_check.py`, `b3_chain_room.py`; python-flint 0.9.0. No chain for B(3) existed (notes and
scripts searched); M = 1's is `b1_ustar_chain.sh`, [B1_ustar.md](B1_ustar.md).

## Verdict

- **`bash b3_chain.sh OUT RAW` runs the 58 links of Theorem B(3) at u\* = 0.00855** on the chain with path targets
  0.0033, 0.0048 and u\* itself, then 15 checks and controls: 22 min on 4 processes (the links' own times add to 1.12
  h). Each link runs in `OUT/run`, which holds the chain's own records and links to the scripts, `data/` and the sibling
  code, so a program that opens a record by a hard-coded name finds the chain's or fails, and `trace` fails on a file a
  link opens that the map does not list. 48 of the 51 records compared (8045 numbers) equal the stored ones to every
  digit; the other three differ for stated causes: `close` 1.5×10⁻¹², `start` 7×10⁻⁷ (§4), `b7cx` 1.8×10⁻⁶ (its stored
  record predates fcdec207).
- **The map** `b3_chain_map.csv` has 168 rows, one per record a link reads or writes, with program, arguments, ln n₀,
  box, tube factor, u\*, r_p and rays taken from the JSON files. `b3_chain_check.py check` finds on today's records **no
  unexplained mismatch, three waived and one note** (§4), on the chain's own none. Controls exit 1 (§6): a record of a
  smaller tube, of a larger ln n₀, of another u\*, one no link writes, a stored number moved by 10⁻⁶, and three more.
- **ln n₀ = 101.2 is B7's degree step with the exact constant σ** ([B3_hyps.md](B3_hyps.md) 2 and 5, reviewed in
  [B3_hyps_review.md](B3_hyps_review.md)). `b7_M3.py`'s own row-sum test gives 102.5, but it drops the flow's tail (§3).
  `b3_chain_check.py check` passes for every bound down to 100 and fails at 99.5: some records are made at ln n = 100.
  ln C_E = 87.46 = 58.5 (u\*) + 5.9 + 1.2 + 21.9 (x_Φ(u\*)).
- **None of the three largest terms is the one-harmonic work** that took ln n₀ from 89.75 to 62.5 (§5).

## 1. Theorem B(3) and its hypotheses, at one place

**Theorem B(3)** (*conditional*). For n ≥ n₀ exactly one p_n in X(3) = Theorem A(3)'s tilted box (10⁻¹⁰ outer, 4×10⁻¹⁶
inner) solves the outer selection condition at D = n + 2 with three harmonics, and |p_n − p\*|_∞ ≤ C₇/n. At u\* =
0.00855 on this chain ln n₀ = 101.2, ln C₇ = 77.3 (the degree test with the exact constant σ, the tail and ℓ̃ with the
rest of B3_hyps.md 5; B7's row-sum test gives 102.15 and 77.17); on the J1 chain (last path target 0.0058) 128.4, 103.6.
Existence and the bound use real p; uniqueness uses κ ≤ 1.0001 (measured 1.0000073); the degree step alone gives
existence.

| | hypothesis | who proves it | readers |
|---|---|---|---|
| H1 | Braaksma's theorem | **nobody**: cited, named | – |
| H2 | Theorem A(3) with its covering of lemma 6b₁(3) and lemma 6a(3) | A_M.md 6.2, A_lemmas_M.md 6 to 7, *certified* | 2 reviews |
| H3 | lemma S(3) and its tube over the real box and the polydisc | J1_tube_box.md, B7_M3_complex.md 1, *certified* | 1 program, point runs |
| H4 | B8(3), (H8)(ii), LC(3); A2 (factor 1.04 for η, room 10⁶) and A4 (δ(ln n) ≤ δ_ref from 66) | B3_scope 15, 16, *certified*; LC(3)'s uniqueness for every n ≥ e¹⁵: [LC3_uniq.md](LC3_uniq.md), *certified* to e²⁰¹, *proved* beyond; A2, A4 B3_hyps.md 4, *certified* at five n, monotone beyond argued | 2 programs; LC: no second closure |
| H5 | the J-arc | J_arc.md, *certified* | 2 readers (F950); five helper routines not read line by line |
| H6 | H2 on the chain (J1(3)); lemma L(3) with its tail | J1_h2_M3_cert.md, J1_flow_M3.md, *certified*; the tail by hand | 2 programs each |
| H7 | (M) at M = 3; (S1)'s n₁ and (N) | J1_close_M3.md 1 d; B3_hyps.md 3: (S1) *certified*, (N) *proved* by hand given LC(3)'s uniqueness at every n (H4) | 3 (author, review, B3_hyps_review.md) |
| H8 | Lemma P(3), Ẽ, ℓ̃ | B7_M3.md 4, *certified*; ℓ̃'s rest: B3_hyps.md 5, *certified* (4.49×10⁻⁶ with the tail) | review repeats χ, C_E, ℓ̃₀; ψ_P, ψ_C bounds twice |
| H9 | antisymmetry A1 of k and A2 of L(Ψ_out), real p | B3_hyps.md 1, *proved* (given H1 and B3_scope 17.6) | 2 (author, B3_hyps_review.md) |
| H10 | the degree step with the exact constant σ | B3_hyps.md 2, *proved*, σ_min ≥ 0.8119 in balls (two programs) | 3 |
| H11 | κ over the polydisc | B7_M3_complex.md, *certified* | float64 points |

## 2. The links (ids of `b3_chain.sh`; each is one or more rows of the map)

| link | statement at u\* = 0.00855 | file | status | ln n |
|---|---|---|---|---|
| A1, A2 | one simple zero of J_D in X(3); margins 0.9946, 0.9971, 0.7783, 0.7781 | A_M.md 6.2 | *certified* | all |
| S0 to S2 | lemma S(3): r_p = 0.110, contraction 0.9936; tube ×5781 (box 1e-9), ×16080 (polydisc 2e-9) | J1_tube_box.md | *certified* | all |
| B1 to B3b | LC(3): d₀ = 2.38×10⁷, θ_LC = 0.0476; (H8)(ii): δ_Φ = 198.8 at 66, 182.1 at 82 | B3_scope 15, 16 | *certified* | 66 |
| JA1 to JA4 | J-arc: θ = 0.01456, ‖Λ⁻¹‖ = 5.69×10⁻¹⁵ at 82, monotone to 100 | J_arc.md | *certified* | 73 |
| J1 to J3 | H5's constants on (0, u\*]; label flow ‖R̃‖ 0.578 (0.737 with the tail), ‖(I+R̃)⁻¹‖ 1.112 (1.237) | J1_flow_M3.md | *certified* | all |
| J4 to J11 | H2 along γ′ to 0.0033, 0.0048, u\* (c = 0.01, 0.01, 0.2339), anchor Z = 0.0026; region (M); J1's closing, ρ = 0.00498 | J1_h2_M3_cert.md, J1_close_M3.md | *certified* | 100 |
| P1 to P3 | Lemma P(3): χ over the polydisc 10 × X(3) | B7_M3.md 4 | *certified* | all |
| P4, B7 | Ẽ: C_E = e^{87.46}; ℓ̃ ≤ 2.57×10⁻⁶, 6.55×10⁻⁶; B7: Krawczyk 100.7, degree 102.5, C₇ = e^{77.55} | B7_M3.md 4 | *conditional* | 102.5 |
| RV1 to RV3 | the same with the exact constant σ and the tail: Krawczyk 100.60, degree 101.55 | B7_M3_review.md | *conditional* | 101.6 |
| RV3, new ℓ̃ | the same with ℓ̃'s rest and the tail from Lemma L's formulas (4.49×10⁻⁶): Krawczyk 100.18, degree 101.18, C₇ = e^{77.3} | B3_hyps.md 5, B3_hyps_review.md 7 | *conditional* | 101.2 |
| C1 to C13, K1 | the label side over \|Re\|, \|Im\| ≤ 2×10⁻⁹: κ = 1.0000073 | B7_M3_complex.md | *certified* | 100 |

## 3. What sets ln n₀ and C₇ (`b3_chain_room.py`, from the records; its 102.5 is the row-sum test's)

ln n₀ = ln C_E + the margin of B7's degree test. ln C_E = 87.457 = 58.480 (1/(2u\*)) + 5.890 ((1 − μ_hi) ln u\*, μ_hi =
2.237) + 1.200 (ln 2‖V⁻¹‖) + 21.887 (ln x_F(u\*) = ln 3.20×10⁹: H2's growth along γ′, E_vol = 18.65 at c = 0.2339). The
margin 15.032 = 0.336 (ln‖V‖) − 11.936 (ln N_ℓ) + 0.507 (ln‖V⁻¹‖) + 1.421 (−ln(1 − ρ_R), ρ_R = 0.7586) + 24.703 (−ln
m_∂, m_∂ = 1.87×10⁻¹¹ = 10⁻¹⁰ × 0.9946/‖Y₀‖₁, ‖Y₀‖₁ = 5.32). Sum 102.49, on the grid 102.5. ln C₇ = 77.550 = ln C_E + ln
N_ℓ + 0.106 (ln‖(I+R̃)⁻¹‖) + 0.251 (−ln(1 − ‖E‖)) + 1.672 (ln|T|w·max‖Y_i‖₁/w_i); the tail adds 0.16.

**The test that sets 102.5 does not hold as coded.** `b7_M3.py` takes ρ_R = 0.7586 from the flow from z_s = 5.04×10⁻⁴
without its tail (‖R̃‖ 0.578, with it 0.737); with the tail the row-sum test fails (ρ₊ = 1.049), and a flow from z₁ =
10⁻⁴ gives ρ₊ = 0.867 and ln n₀ = 103.15 (B7_M3_review.md 3). The exact constant σ (H10, one reader) gives 101.65; here,
with b7_M3's ℓ̃, 101.55. So **102.5 stood only with H10**; H10 is proved (B3_hyps.md 2), and with the ℓ̃ of B3_hyps.md 5
(tail included, 4.49×10⁻⁶) the degree test gives ln n₀ = 101.2 (RV3 scan 101.18, continuous value 101.165), Krawczyk
alone 100.2. H2's chain at pad 10⁻¹² has stage need/pad 0.873 at ln n = 100 (∝ e^{−ln n}: 99.9); region (M) puts the
last path at 0.988 of D's edge.

## 4. Mismatches in today's records (`b3_chain_check.py check`, rules R1 to R10; today's map is `b3_chain_map.csv`)

| # | mismatch | weakens? | why not |
|---|---|---|---|
| 1 | R2: `close` of the complex run reads the J-arc record over `uniq` (real) | no | J-arc over \|Re\|,\|Im\| ≤ 2×10⁻⁹: θ 0.9999999999, ‖Λ⁻¹‖ 1.0000000000, h_H 1.0000000054 of it; the chain's close with the complex record differs from the stored by 1.5×10⁻¹² (ρ 0.004982) |
| 2 | R2: `start` of the complex run reads (H8)(ii) over `uniq` | no | (H8)(ii) over 1.5×10⁻⁹: δ_Φ at most 1.000001 × the record read, all four deltas within (1, 200, 10, 20); the chain's start over 2×10⁻⁹: δ_Φ 7×10⁻⁷ higher, its Z rows equal |
| 3 | R8: B7's stored result is at κ = 1, the notes measure 1.0000081 (here 1.0000073) | no | the κ = 1.0001 record has the same ln n₀ 102.5, Krawczyk 100.7, ln C₇; the chain runs B7 at 1.0001 |
| 4 | R9 note: `b8m3_h8.py` copies ρ_S, w_min, k from lemma S at r_p = 0.1, box 1e-6 | no | the arc lies in D(0.1) ⊂ D(0.110), the solution with the series Y_N at 0 is one function, 1e-6 holds 2e-9 |

R10 finds hazards, no wrong record: `j1_close_M3.py h2` drops `--box` and `--tubefac`; `b7_M3.py ell`, `b7` build the
real tube and `E`, `chainrec` open the real records by name (the complex run uses `h2cx`, `b7cx`, `chainreccx`). Also:
`close` cannot read the J-arc certificate (KeyError `theta`) and reads the older record, equal to it to 10⁻¹⁵, so H5's
certificate is read by no link; `b8m3_h8.py --json` writes {meta, records} where `start --h8` reads a list (link B3b);
A(3)'s box rerun has the same sets, only the sha256 of `fixed_point_M.py` in its header differs (24f3… against 1f19…).

## 5. The room (`b3_chain_room.py`; records only, no run)

| term | ln | what sets it | to reach 90 (−12.50) alone | the one-harmonic work? |
|---|---|---|---|---|
| 1/(2u\*) | 58.48 | u\* is 0.9993 of lemma S(3)'s edge r_p²/√2 = 0.008556 (r_p = 0.110, contraction 0.9936; 1.098 at 0.115, B3_scope 17.5) | u\* 0.01087 (+27 %), r_p ≥ 0.124, where lemma S(3) fails | no: M = 1's gain (u\* 0.0092 → 0.0136, −17.6) lifted B8's full mode, G5 and (M) at r_p = 0.139, contraction 0.93; B(3) has those lifts |
| ln x_F(u\*) | 21.89 | H2's growth E_vol = 18.65 along γ′ at c = 0.2339, 0.9993 of D | ×2.7×10⁵ less (to 1.2×10⁴; M = 1: 2.8×10⁴) | in kind, not in size: the exact flow to u\* is what moved the path target here (128.4 → 102.5); E7's per-panel R_Φ gave 1.2 |
| −ln m_∂ | 24.70 | A(3)'s outer box 10⁻¹⁰ over ‖Y₀‖₁ = 5.32; ln N_ℓ = −11.94 offsets it | box 2.7×10⁻⁵ | M = 1's h lever (10⁻⁹ → 10⁻⁸ gains 2.30), but A(3) at 10⁻⁹ fails in its inner rows |

M = 3 against M = 1 (chain C, ln n₀ 64.8): 1/(2u\*) +20.0, ln x_F +11.6, −ln m_∂ +0.3. **The link that stops ln n₀ from
falling below 101.2 is B7's degree step** (H10); behind it Krawczyk (100.2) and H2's chain, whose records start at ln n
= 100 (need/pad 0.873: 99.9). None of the three needs chains B to E7's work.

## 6. Run it, and the controls

From `solver/proof`: `bash b3_chain.sh OUT RAW` (RAW: the raw-data repository, for the complex records), then
`python3 b3_chain_map.py --raw=RAW --csv=b3_chain_map.csv`. Not recomputed: Theorem A(3)'s covering of lemma 6b₁(3) (183
discs, 3.5 h) and lemma 6a(3)'s hull (about 1 h), read by no link; the 85 min label flow from z₁ = 10⁻⁴ behind the tail
check. Controls (exit 1, links V8 to V15): the segment record of tube ×1000 (R3), ln n₀ = 120 (R1), u\* = 0.0045 (R4), a
read no link writes (R6), `--box` given to `h2` (R10), a read undeclared (trace), κ = 1.000001, norm_R × (1 + 10⁻⁶)
(compare).
