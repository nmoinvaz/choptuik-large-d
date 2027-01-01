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

- **Noise of B.** On group 275 of the first run (float64 DN, cut 1e-13 of the coefficients), the maps made with 8, 14
  and 20 time nodes differ by 1.9, 1.9 and 1.5×10⁻⁷ in the norm, 151 times the group's bound (1.29×10⁻⁹). **The cause is
  the cut, not rounding.** DN in double-double (`cone_dd.py`, `group --dd`) with the cut 1e-13 gives the same 144 times
  the bound; with the cut at 1e-30 the three maps differ by 3.2, 3.7 and 1.3×10⁻¹⁰, 0.29 times the bound. So the
  coefficients between the float64 noise floor and 1e-13 flipped in and out of the cut from one node count to the next,
  and the weights (up to e^{0.22·80}) magnified each flip. Group 100 (norm 3.3) is already below its bound in float64
  (0.44 times), so the 151 is specific to group 275. The test is `interp --expect below` on the dd files and
  `--expect above` on the float64 ones (exit 1 when the other holds), a planted `--mutate=same` exits 1 (*numerical
  evidence*, two groups). The cut at 1e-13 also moves the map by 1.37×10⁻⁶ from the map at 1e-30 (group 275): that is in
  no bound, and it is why the chain was made again (section 7). Float64 B against double-double B at the same x differ
  by 3×10⁻⁵ (cut 1e-13): the rounding of the 81-dimensional solves of the cone functions; the constants and x are
  float64 taken as exact. B at the cut 1e-30 is smooth in the time to 2 to 3×10⁻⁷, a floor that does not fall with more
  nodes and whose cause is not separated (x's float64 collocation noise, amplified, is the candidate).
- The float64 coefficients of the orbit and of DN need certified arithmetic. The interpolation of B in the time is
  estimated, not bounded.
- L is measured on E_η*, not on E_η_m. The third term of the T part (X₂, 10⁻⁹ of K₂ in the note's table) is left out.
  The test fails with the enclosed b by a factor of 3.5 (S float) or 57 (S plus the margin); it passes with S float only
  for b below b = 5.5×10⁴ (this S and ε), and with S plus the margin for no b, since c_D alone puts K₂ at 2.8×10¹¹ (1.8
  at the margin). A tighter S margin and a tighter b are both needed.
- S is the table of degrees ≤ k₁ only. What the closing test needs beyond it is section 8: the degrees above k₁, the ψ
  column, the T row and a factor 1/(1 − 𝒵). They are measured inside the n_c coefficients (0.33% of S at the worst
  block); the degrees above n_c and the defect 𝒵 there are *not covered*.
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
| `interp` | 0 (finding: 151, float64 DN, `--expect above`) and 0 (0.29, dd cut 1e-30, `--expect below`) | `--mutate=same`; the dd files of cut 1e-13 under `--expect below` | 1; 1 |
| `nodes` (maps with 8 nodes against 14 in a relative bar of 1e-8) | 0 (groups 8, 9, 83, 252: at most 3.0×10⁻¹⁰) | `--mutate=scale` (1 + 10⁻⁶ on one map), 2 nodes under `--expect above` | 1; 0 (1.0×10⁻⁵ and 1.5×10⁻⁵ miss the bar, as they should) |
| `close` (exits 1: the test fails with b enclosed; the output lists each reason) | 1, reason: the test only | a group left out (`mult_dropgroup.json`), `--mutate=orbit` (the float orbit's 5.5×10⁻⁷ for ε), `--mutate=halved`, `--mutate=nottpart` (drops 2c_T L) | 1 each, each adds its own reason: multipliers; 2Sε > ρ; S against its definition; K₂ against the note's table |

`stest` needs an 80-bit `np.longdouble` (x86) and stops with a message on an ARM Mac.

## 7. The matrices of the second run, and S in double-double

**Which matrices.** Sections 3 and 4 hold for the first run: DN in float64, the cut 1e-13, 14 time nodes. The second run
makes every group again with DN in double-double (`cone_dd.py`), the cut 1e-30 and 8 time nodes (groups 0 to 11 have 14:
they were made first, and the two node counts agree, below). Its chains (`cone_matrix_dd.py chain`), its Z1 and its S
are new; a number of section 3 is replaced only where this section gives the new one. The first run's S (5.199×10⁵)
holds for the first run's matrices only: the cut moves a group map by 1.4×10⁻⁶ (group 275), which no bound of section 3
contains.

**Nodes.** The maps of groups 8, 9, 83 and 252 (83 has the steepest kernel: the largest weighted norm of the first run's
maps, 3.37; 252 gives the largest part of the worst row of the first run's S, c = 253) made with 8 and with 14 time
nodes differ by at most 3.0×10⁻¹⁰ of their norm (`cone_matrix.py nodes`, bar 1×10⁻⁸; the norms change by at most
4×10⁻¹¹). Group 252 at 2, 3, 4, 8, 14 and 20 nodes, against the 20-node map: 4 nodes differ by 5.1×10⁻⁹ (9.7×10⁻⁹ in the
norm, 7.6 times the group's rounding bound D, so the node count is what sets it), 8, 14 nodes by 5.4×10⁻¹¹ and 1.3×10⁻¹⁰
(0.08 and 0.20 times D). Below about 10⁻¹⁰ the difference does not fall with more nodes and is under D, which is
consistent with the float64 rounding of the group recurrences that D bounds, and was not separated further. The cut is
not what sets either number: the cut 1e-24 gives the map of the cut 1e-30 bit for bit at 4 and at 8 nodes, and the cut
1e-16 moves the 4-node map by 3.2×10⁻⁹ (so the cut acts, the control for the zero). Two nodes miss the bar by 10⁴
(1.0×10⁻⁵, 1.5×10⁻⁵ on groups 8 and 83); 3 and 4 nodes pass it. *Numerical evidence* from four groups: **S rests on 8
nodes and on this comparison, a computed number, not an enclosure. The quadrature error of B in the time is an estimate
until it has a bound: an open step of the proof** (it joins the others of section 5).

**Rounding of S's sums.** The chains and the sweep's products run in double-double (`md.dd_matmul` with `fast=True`):
the operands of the group maps, A, J and the weights are float64 taken as exact. The documented error constant of the
fast mode (21 2⁻¹⁰⁶ for 64 terms) is false as a bound (30.9 2⁻¹⁰⁶ was seen). `cone_matrix_dd.py` uses 128 2⁻¹⁰⁶ of Σ|x_i
y_i| per entry. The proved bound is 88 2⁻¹⁰⁶ for up to 2²⁴ terms (theorem `fastDot_53`, in the Lean proof of the branch
proof/fast-dot of multidouble: **proved, in a branch not released yet**), for pairs with |lo| ≤ 2⁻⁵³ |hi| and no
underflow, so 128 is covered. The conditions, each checked: (1) the chains are normalized pairs
(`cone_matrix_dd.py normcheck`: largest |lo|/|hi| is exactly 2⁻⁵³, the edge of the condition; `--mutate=unnorm` exits
1); (2) the matrix |A||B| that multiplies the constant is formed from the leading parts in float64, and its own rounding
is the 2500 u term that `margin` keeps. The default mode (each entry the exact sum rounded once) would give 2⁻¹⁰⁴; a run
in it costs about 100 CPU hours and was not made.

## 8. The inverse on the whole space: an inequality of ours

The bound of the note's step 8 quotes Hernanz's (45) to (47), `‖𝒮‖ ≤ max_c (Λ^lo_c + Λ^hi_c)/(1 − ε^hi)`. His text is
not in this repository and was not read here, so this section does not use his form. It states an inequality of our own,
proves it, and says which of its terms the code supplies. It differs in form from the quoted one in two ways: the high
part is the same table taken over the input degrees above k₁ (a sum of columns, not a majorant), and the factor is 1/(1
− 𝒵), with 𝒵 the defect of the approximate inverse *after* the propagation by P(c, 0), not a quantity of the high part
alone.

**Setting.** 𝓛 is the derivative of the shooting map on X^G × ℝ: (𝓛x)_c = U(c, c−1) x_{c−1} − x_c, (𝓛x)_0 = J U(G, G−1)
x_{G−1} − x_0 + vT, and ψ x_0 for the phase row. P(c, b) is the product of the group maps U from b to c, Q_0 = I and Q_b
= J P(G, b) for b ≥ 1. ℳ is the bordered cycle operator [[J P(G, 0) − I, v], [ψ, 0]], A an approximate inverse of it:
A_K, the inverse of ℳ on the degrees ≤ K and the border, and −I on every degree above K. 𝓐 is the operator the table
forms: (𝓐r)_c = P(c, 0) A_x(Σ_b Q_b r_b, r_ψ) − Σ_{1≤b≤c} P(c, b) r_b, and its T component A_T(Σ_b Q_b r_b, r_ψ). The
right sides r_b are bounded on E_η*, so their coefficient j is at most km_j, in the coordinates of the norm.

**Inequality.** Let 𝒵 = max(max_c ‖P(c, 0)(I − Aℳ)_x‖, ‖(I − Aℳ)_T‖), the norms of an operator on the pair (x_0, T)
being its largest column sum over x_0 plus the column of T. If ℳ is invertible and 𝒵 < 1, then 𝓛 is invertible and

```math
\|\mathcal S\| \le \frac{\max\big(\max_c (\Lambda^{lo}_c + \Lambda^{hi}_c + \Psi_c),\ \Lambda_T\big)}{1 - \mathcal Z},
```

with Λ^lo_c (Λ^hi_c) = Σ_b of the norm of the block (c, b) of 𝓐 on the right sides of degree ≤ K (> K), Ψ_c the norm of
its ψ column, and Λ_T = |A_TT| + Σ_b of the norm of the T row of 𝓐 on the block b.

**Proof.** (1) Eliminating x_1, …, x_{G−1} from 𝓛x = r gives x_c = P(c, 0) x_0 − Σ_{1≤b≤c} P(c, b) r_b and Σ_b Q_b r_b =
ℳ(x_0, T) (with the ψ row), so for r = 𝓛x, (𝓐𝓛x)_c = x_c − P(c, 0)(I − Aℳ)_x (x_0, T) and the T component is T − (I −
Aℳ)_T (x_0, T). (2) So I − 𝓐𝓛 has norm at most 𝒵 on X^G × ℝ, 𝒮 = (𝓐𝓛)⁻¹𝓐 and ‖𝒮‖ ≤ ‖𝓐‖/(1 − 𝒵) by the Neumann series.
(3) ‖𝓐‖ is at most the largest row, and a row's norm is at most the sum of the norms of its blocks, split by the input
degree and the ψ column (triangle inequality). The invertibility of ℳ is the one the note's step 8 takes from Z₁ < 1.
*Proved* by hand given those hypotheses; the lines are checked by `xtest` on a small case, where the sums equal the
inverse of the whole shooting matrix to 2×10⁻¹⁴, and `--mutate=nopsi` and `--mutate=noT` exit 1.

**What the code supplies (K = k₁ = 400, n_c = 550 coefficients; first-run matrices, float64, four blocks, `extra`).**

| term | value | note |
|---|---|---|
| Λ^lo_c, the sweep's S | 5.199×10⁵ at c = 253 | the table of `ssum`; 1.558×10⁵ at c = 0 |
| Λ^hi_c, degrees 400 to 550 | 1.710×10³ at c = 253; 1.72 to 1.73×10³ elsewhere | 0.33% of S at 253, 1.1% at c = 0 |
| Ψ_c | 3.3 to 7.0 | 1.4×10⁻⁵ of S |
| Λ_T | 6.62×10² | the same for every c |
| 𝒵 inside n_c | 5.6×10⁻⁴ at c = 279, 2.4×10⁻⁴ at 253, 8.7×10⁻⁹ at 0 | float64 rounding of A times the chain's gain; the columns above k₁ give 4.5×10⁻⁹ at most |
| 4S²K₂ε with them | 56.7, against 56.5 | b enclosed, S plus margin |

The table over all inputs with the inverse of the whole n_c matrix (`all`) equals the `ext` table (A_400 with −I above)
to 10⁻¹⁰, so the −I on the degrees 400 to 550 costs nothing. 𝒵 is dominated by the rounding of the float64 A, which a
refined A (double-double) removes; it grows with c because P(c, 0) does, so the largest block is not the worst one for 𝒵
(c = 279 against 253).

**What covers the degrees above n_c: nothing yet.** Three quantities are left:

1. The inputs above n_c in Λ^hi: Σ_{j>n_c} km_j ‖𝓐_{cb} e_j‖ needs a bound of the columns of P(c, b) and of P(c, 0) Q_b
   above n_c.
2. The columns above n_c of I − Aℳ times P(c, 0) in 𝒵: the tail of Z₁ (2.55×10⁻⁵, float64 comparison flow, an estimate)
   covers the cycle map's columns, but not their product with P(c, 0), whose columns above n_c are not computed; with
   the chain's gain 3.6×10⁵ the crude product is 9, so it needs a tail bound made through the chain.
3. The rows above n_c of ℳ (`outside`, 4.5×10⁻¹⁰, float64 comparison flow) times P(c, 0).

Each needs the comparison flow (`cone_tail.py`, Statement 2) run along the groups, not around the cycle. Until it is,
the closing test with these parts is a number of the degrees inside n_c, *numerical evidence*, and the proof of the
inequality above is conditional on 1 to 3.
