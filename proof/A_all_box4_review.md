# Review of the box certificate for D = 200 to 299.6 (#361, problem P10)

Under review: `data/nk_box4.json` and its 55 rows of `data/nk_box_nodes.csv`, section 7 of [A_all.md](A_all.md),
`nk_box.py`, `nk_point.py`, `nk_fixed.py` (equal to the run's frozen copy, commit 127a62bd8) and `nk_box_record.py`.
Inputs: the raw-data folder `I361-box4-win2`, read only. The method was reviewed for the first three ranges
([A_all_box_review.md](A_all_box_review.md)) and is not repeated. My code: `solver/inner_conv/review_box4.py` and
`review_box4_fields.py`; every number below comes from a run of it.

## Verdict

**The claim stands for every real D in [200, 299.6]: one solution within 7.1×10⁻¹³ of the center polynomial.** I found
no wrong bound. Where I computed a bound myself, the program's number is never smaller than mine. What I could not
reproduce needs the inverses `X.npy`, which are not stored: the 5148 near columns at the nodes (0.8261), the ellipse
bound B behind the interpolation and the constant C. For each I give how much slack the verdict has.

Slack: Z = 0.9589 would still close with the near columns' ε about 4 times larger, or with C up to 5.8×10¹⁰ (10.2 times
its value). Nothing fails near D = 200, so there is no D down to which only a part stands.

Findings, ranked (none is a wrong bound; none changes the verdict):

| # | kind | finding |
|---|---|---|
| 1 | gap in the argument | The join at e = 21/6250 uses the third range's polynomial rebuilt from recomputed centers. Its ω coefficients differ from the certified ones in `nk_box3.json` by up to 2.3×10⁻¹⁸, and Y of the certified one is not stored. The join has room for 6.0×10⁻¹¹; the difference is not bounded from files. |
| 2 | wording | A_all.md section 7 says the 2% margin on q "is measured by `nk_box.py margin` (running; no result yet)". There is no margin log for range 4. The code asserts that E's ball has radius below 10⁻⁹ (`nk_point.py` line 73; line 184 allows 10⁻² in the moved frames), and q rises by less than 0.1% on such a ball (below), so the 2% is ample. |
| 3 | wording | Section 7 has no paragraph for range 4 (text proposed in `REPORT.md` of raw folder `I361-box4-review-sprite`). |

## The join, written from section 7 before nk_box.py's join was opened

sup over [a, b] of |f| ≤ (max over nodes of |f(eᵢ)| + ε)/cos(πd/2N) + ε, ε = 2Bϱ^(−d)/(ϱ−1), d < N (Trefethen Thm 8.2
for the tail, Ehlich and Zeller for the factor), with the factor lowered by dN·2⁻³⁰ for nodes rounded to 2⁻³⁰ **in s**,
and τ added at the nodes and once more on the box. `review_box4.py join`, python-flint at 200 bits, B from the stored
sample 27:

| part | at the nodes | ϱ, d | ε | factor | mine | program's log |
|---|---|---|---|---|---|---|
| near columns and ω | 0.8263 (with τ) | 5, 18 | 4.6×10⁻³ | 1.148 | 0.9589 | 0.9589 |
| X′F, τ of each node | 5.54×10⁻¹⁵ | 5, 37 | 8.2×10⁻¹⁷ | 2.034 | 1.253×10⁻¹⁴ | |
| X′F, the largest τ_F for every node | | 5, 37 | 8.2×10⁻¹⁷ | 2.034 | 1.460×10⁻¹⁴ | 1.46×10⁻¹⁴ |

The program takes the larger τ_F (9.7×10⁻¹⁶, at nodes 24 to 30; it is 10⁻²¹ to 10⁻²⁶ at the others) for every node. No
program number is below mine. The rounding is of s (`node` in `nk_box.py`), so the first review's condition holds. R
only needs to stay below about 1.5×10⁻¹³ (it is 10 times lower), so τ_F is not delicate. The near columns are the
delicate part (Z has 4%). `join` exits 1 for `--mutate=nofactor` (the factor 1: mine 0.8265), `dropnode` and `endpoint`.
The rounding term (`--mutate=cosround`) moves Z by 2×10⁻⁶, below what the check resolves: exit 0, not detectable.

## What the samples hold between the nodes

`review_box4.py cover`: the cells between the midpoints of neighboring nodes, in exact fractions of s, with nodes as the
program rounds them (checked against its float64 value), are inside the 55 neighborhoods. The half width gᵢ of each is
read back from the sample (its `e` is the upper end eᵢ + deᵢ). The smallest gᵢ/(distance to the far edge of the cell) −
1 is 1.00×10⁻⁹, the margin the program asks for. The lowest s reached is −1.0012, so both ends of the box are covered.
`--mutate=gap` (0.99 of the distance), `dropnode` and `endpoint` exit 1.

| part | how it is served between the nodes |
|---|---|
| near columns, ω column, X′F | interpolated: the values at the node only, then the ellipse bound B (above) |
| high powers (j ≥ J+2) | maximum over nodes; fields' norms raised for the neighborhood (`grow`), ω lowered, e raised |
| high harmonics | the same, and \|X′A\| enlarged to the box value |
| τ, C | maximum over nodes of values built from the raised norms |

## The high harmonics, 0.9499 of Z's limit

On paper. Take the unit column h with j ≤ J+1, μ ≥ M₂+2. Then Kh = A_e(G·Id + c·δZ), δZ = B(W·Id + c·h), and d solves d
= H(Y₁h + Z₁δZ + R₁d), so ‖d‖ ≤ d₀‖h‖. Paths that move the harmonic by at most s in all (s ≤ M₂+1−M, so they end outside
the block, weight 1) have μ′ ≥ M₂+2−s at A and B, so |iμ′ω| ≥ x := (M₂+2−s)ω. With t = 2p+1, A·B ≤ (t+1)/(t²+x²) ≤
1/(2x) + 1/x² (t/(t²+x²) ≤ 1/2x), and A alone is at most 1/x. Split A_e = 1/(2p+1+iμω) + e(2p+1)/(2p+1+iμω):

- the first part gives (1/2x + 1/x²)(‖c‖²/ρ + d₀‖c‖‖W‖/2) + d₀ρ‖G‖/(2x) ("first" below);
- the second is at most e·min(1, (2p+1)/x) per path. A path that rose q powers has 2p+1 ≤ 2J+3+2q, and q ≤
  y^q/(exp(1)·ln y), so the sum is at most e·min(Op, ((2J+3)Op + 2Op_y/(exp(1)·ln y))/x) ("e-part"; e is 1/(D−2));
- paths that move more than s carry e^(−σs)·Op_σ·‖A_e‖, and those that end in the block have moved at least M₂+2−M:
  e^(−σ(M₂+2−M))·Op_σ·|X′A| ("rest"). Op = ‖c‖²/ρ + d₀β, β = (‖c‖‖W‖+ρ‖G‖)/2, q = ‖Z₁‖‖W‖/2 + ‖R₁‖, d₀ =
  (‖Y₁‖+‖Z₁‖‖c‖/ρ)/(1−q); the weights x^j, e^(σ|μ|) replace ρ by ρx. Every choice of s, σ, y gives a bound; the smallest
  is taken.

My code (`review_box4_fields.py`: the fields of section 1 order by order in the power, python-flint at 110 bits, window
j ≤ 130, |μ| ≤ 90; norms in float64, raised by 10⁻⁹): at the node and at both ends of its neighborhood, for nodes 0–4,
10, 20, 30, 40, 48 and 54 (`review_box4.py wide`, 33 points), my bound is below the program's value at that node, for
the high harmonics and for the high powers.

| node (D at the node) | my wide | program's | my high powers | program's |
|---|---|---|---|---|
| 0 (200.01) | 0.9186 | 0.9488 | 0.6862 | 0.6959 |
| 2 (200.34), the program's largest 0.9499 | 0.9174, at the lower end 0.9168, upper 0.9180 | 0.9499 | 0.6857 | 0.6957 |
| 10 (205.96) | 0.8976 (ends 0.8956, 0.8996) | 0.9402 | 0.6778 | 0.6889 |
| 48 (294.60) | 0.7044 (ends 0.7032, 0.7055) | 0.7352 | 0.5926 | 0.5948 |
| 54, the last (299.59) | 0.6974 (ends 0.6974, 0.6976) | 0.6999 | 0.5893 | 0.5905 |

My norms of the fields at node 0 equal the program's `n` to 4 digits (Y₁ 12.632, Z₁ 0.01715, R₁ 0.01025, q 0.1203, Op
231). So 0.9499 is
an upper bound at the nodes and at the ends of the neighborhoods I tried. It does not rest on the maximum alone: the
value falls with D, and the node values are above mine by 3% at D = 200 and 0.3% at the last node. The smallest ratio is
at the last node. My values use the stored X′A of the sample (X′ is not here) and the norms of the truncated window.

## The center

`review_box4.py centres`: the polynomial equals each of the 12 solved centers to 2.6×10⁻³² in the norm of section 2, and
each center's D is exactly 2 + 1/e of its node. `center`: F of the equations of section 1 at the polynomial, 200 bits,
window j < 135, |μ| ≤ 90 (harmonics at the edge hold 2×10⁻¹⁸ of it, powers ≥ 120 hold 10⁻²⁶):

| e | 1/198 (D 200) | s = 0.93 (D 202.35) | s = 0.3 (D 226.27) | s = −0.77 (D 283.34) |
|---|---|---|---|---|
| \|F\| | 8.73×10⁻¹⁶ | 8.66×10⁻¹⁶ | 7.99×10⁻¹⁶ | 6.96×10⁻¹⁶ |

All are below the program's X′F at its nodes (5.54×10⁻¹⁵) and on the box (1.46×10⁻¹⁴); |F| and |X′F| are different
quantities (X′F ≈ F′⁻¹F). `--mutate=omega` (ω moved by 10⁻⁹) exits 1. **Not done:** the 10 columns of 1 − AF′ (needs
X.npy).

## The end

`review_box4.py end`: with my Z = 0.9589 and R, and the program's C = 5.66×10⁹ (one number from its log, not
reproduced), R + (Z−1)r + Cr²/2 = −1.15×10⁻¹⁴ (r = 6.10×10⁻¹³) or −1.32×10⁻¹⁴ (the program's R, r = 7.11×10⁻¹³), Z + Cr
= 0.9624 or 0.9629; both hold for every C below 6.7×10¹⁰ or 5.8×10¹⁰. As a floor on C I took second differences of cZ
along 5 directions (e = 1/198, t = 10⁻³, python-flint): |X′A|·|G″| = 1.7×10⁶ to 5.0×10⁶, three orders below C, so
nothing there exceeds it (`curv`; a lower estimate, not a bound). Δ(200) = 1.695088752462 ± 5.2×10⁻¹³, Δ(6292/21) =
1.678214217364 ± 8.1×10⁻¹³: the claimed values. `delta` (D read with `dd_parts.D_exact`, Δ with `total`): 224 rows of
`delta_all.csv` have D in [200, 6292/21] (the program's 225 add its single-D certificate), none outside 2πr/(ω(ω−r)) +
err, largest ratio 5.7×10⁻⁷. The join at e = 21/6250 (`join34`, my sums of the two polynomials' coefficients at s = ∓1):
centers 3.45×10⁻²⁰ apart, radii 2.45×10⁻¹² and 7.11×10⁻¹³, one zero of range 3 within (1−Z)/C = 6.0×10⁻¹¹: one solution
on both (see finding 1). The radius in which that zero is unique is range 3's r = 2.45×10⁻¹², not (1−Z)/C, since C holds
on the ball of r only ([A_all.md](A_all.md) 7; r_max in [A_all_box_second.md](A_all_box_second.md) 10). The sum of the
distance and 7.11×10⁻¹³ is below it. `end --mutate=end`, `delta --mutate=csvshift` and `endpoint`,
`join34 --mutate=shift`: exit 1.

## nk_box_record.py

`--check` exits 0 and `--check --mutate=z` exits 1. `review_box4.py record` reads the samples and the logs by my own
code: the 55 rows, Z, C, radius, the two controls (Z 22773 and 331978) and the three sha256 equal the record, the logs
and the frozen code (`--mutate=row`: exit 1).

## Planted faults, all with exit 1

A factor of the join left out (`join --mutate=nofactor`), one node dropped (`join` and `cover --mutate=dropnode`), the
high-harmonic bound of a wrong node (`wide --mutate=wrongnode`: node i+20), the end of the box moved by 10⁻⁹
(`join`, `cover`, `delta --mutate=endpoint`), and also `cover --mutate=gap`, `centres --mutate=centre`.

## The 2% on q (finding 2)

`nk_point.py` asserts q < 0.9 and ε < 10⁻⁹ (line 73), and ε < 10⁻² for the moved frames of the weighted norms (line
184). On the ball, ‖c‖ grows by e^(ρxε/2), ‖Z‖ by at most ‖W‖(e^(ρxε/2)−1)/ρx and ‖R₁‖ by e₁ρx(2ε+‖δP‖).
`review_box4.py margin2`, with my own weighted norms at nodes 0 and 54 (σ up to 0.85, x up to 1.7), ε = 10⁻²: q rises by
at most a factor 1.00092. `margin` (node norms, ε = 10⁻⁹): 1 + 10⁻¹². The author's `margin` on node 0 (1 process, 4.5 GB
cap) was not finished after 18 minutes; I stopped it.

## Afterwards (2026-12-25, not by the reviewer)

1. **Finding 1 is closed.** The certified center of the third range was still on the machine that made it. Its ten
   coefficients of ω equal those of `nk_box3.json`, and the rebuilt center is within 3.0×10⁻¹⁷ of it everywhere on that
   range. `join34` with the certified center gives centers 1.42×10⁻¹⁷ apart and one solution on both boxes (exit 0;
   `--mutate=shift`, exit 1). The certified center is now in the raw-data folder `I361-box4-mm5`.
2. **Finding 2.** Line 73 of `nk_point.py` also asserts that the constant on the whole ball is at most the constant it
   used, so range 4 does not rest on `margin`. A run of `margin` was stopped after nodes 0 to 3, where the largest rise
   is 1.00000104.
3. **Finding 3** is done: A_all.md section 7 has the paragraph.
4. **What needed the inverses.** Samples 0, 2, 27 and 54 were made again on arm64 with inverses computed there. Every
   printed number is the same, the ellipse bound B (made at node 27) among them. The near columns at the other 51 nodes
   have one run. `nk_box.py join` computes C from the samples and the center polynomial.
