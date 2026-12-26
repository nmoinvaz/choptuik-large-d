# Review of the box certificate for D = 175 to 200 (#361, problem P2)

Under review: `data/nk_box5.json`, its 61 rows of `data/nk_box_nodes.csv`, "The fifth box" of section 7 of
[A_all.md](A_all.md), and the run's inputs. The method and the programs (`nk_box.py`, `nk_point.py`, `nk_fixed.py` at
127a62bd8) were reviewed for ranges 1 to 4 ([A_all_box_review.md](A_all_box_review.md),
[A_all_box4_review.md](A_all_box4_review.md)) and are not repeated. My code is `solver/inner_conv/review_box5.py`; the
fields of section 1 come from `review_box4_fields.py`; the two bounds that decide the verdict are mine.

## Verdict

**The claim stands for every real D in [175, 200]: one solution within 6.03×10⁻¹³ of the center polynomial.** I found no
wrong bound. Where I computed a bound myself, the program's number is never smaller than mine. Nothing fails near D =
175, so there is no D down to which only a part stands.

My forecast (forecast.md, before any run) named two places: the step to the box, which takes one ellipse bound from the
middle sample for the whole range, and the high harmonics beyond M₂ = 161. Neither failed.

What I could not reproduce needs the inverses `X.npy`, which are not stored: the near columns at the 61 nodes (0.9076,
set by the column j = J+1, |μ| = 1) and the ellipse bounds B behind the step to the box. Evidence for both is below.

The real room is smaller than 1 − Z = 3.7%. Lemma 2 needs Z + Cr < 1 with r = 2R/(1−Z), that is (1−Z)² > 2CR, so with
the program's C and R it holds only up to Z = 0.9857. The nodes' near columns could be 0.9295 instead of 0.9076.

| what | program's | room before the verdict fails |
|---|---|---|
| ellipse bounds B (both, best ϱ and d taken again) | 2.63×10¹⁰ at ϱ = 10 | 419 times larger |
| τ of the near columns (tV) | 2.1×10⁻⁴ | 54 times larger |
| τ of X′F (tF) | 8.7×10⁻²¹ | 3.4×10⁶ times larger |
| C | 9.01×10⁹ | 6.9 times larger (to 6.2×10¹⁰) |

Findings, ranked (none is a wrong bound; none changes the verdict):

| # | kind | finding |
|---|---|---|
| 1 | gap in the argument | The near columns at the nodes and B were not reproduced: they need X′ and `X.npy` is not stored. Range 4 remade four samples on arm64; range 5 has one run of each. |
| 2 | gap in the argument | The tree's `nk_point.py` (sha256 f8bd206b17cbe5af) is not the run's (653ff95e8380b9cb); 127a62bd8 is on wip branches only. The record's hashes match `git show 127a62bd8:...`; a join with the tree's files refuses the samples (the tag hashes them). |
| 3 | wording | A_all.md says "31 stored solutions … and the single certificate at D = 200" (the log has 32 rows). On this tree `nk_box_compare.py` has 33: it adds the certificate at D = 175 (difference 1.9×10⁻¹³, allowed 6.2×10⁻¹³). |
| 4 | wording | Section 7 says range 4 needs no `margin` run for the 2% on q; range 5 was made by the same version (127a62bd8). "The run of this range has no independent review yet" is out of date. |

## From nodes to box, derived again from section 7

sup |f| ≤ (max over nodes of |f(eᵢ)| + τ + ε)/cos(πd/2N) + ε + τ, ε = 2Bϱ⁻ᵈ/(ϱ−1), with the cosine lowered by dN·2⁻³⁰
for the rounded nodes (`join`, python-flint at 200 bits, B from sample 30, the nodes' own value and τ at the largest).

| part | at the nodes | ϱ, d | ε | factor | mine | program's log |
|---|---|---|---|---|---|---|
| near columns and ω | 0.9076 | 10, 13 | 5.8×10⁻⁴ | 1.0588 | 0.9626 | 0.9626 |
| X′F | 8.797×10⁻¹⁵ | 10, 26 | 2.5×10⁻¹⁷ | 1.2753 | 1.128×10⁻¹⁴ | 1.13×10⁻¹⁴ |

`--mutate=nofactor` (mine 0.9080), `dropnode`, `endpoint` exit 1; `cosround` (a term below 10⁻⁶ of Z) exits 0, as in
range 4.

Evidence for the node values without X′. The single-D certificate at D = 175 (`data/nk_runs.csv`, an exact inverse of
its own) has near columns 0.9076, high powers 0.7392 and C = 8.97×10⁹: the box's node 0 (D = 175.004) has 0.9076, 0.7392
and the box's C is 9.01×10⁹. At D = 200 the nodes of range 4 (0.8261 at D = 199.96) and of range 5 (0.8262 at D =
199.98) come from two different polynomials X′ and agree to 1.2×10⁻⁴. For B, `ellipse` takes my own Op at the real tip
of the ellipse (D = 139.8 at ϱ = 10): 238.9, against 232.9 at the node. B implies 669 there: 2.8 times above what I see.

## The high harmonics beyond M₂ = 161 and the high powers

Written from section 6: x = (M₂+2−s)ω, A·B ≤ 1/(2x) + 1/x², the part e(2p+1)/(2p+1+iμω) of A_e at most e·min(1,
(2p+1)/x) with a rise of q powers bounded by y^q/(e·ln y), and the rest e^(−σs)Op_σ plus |X′A|e^(−σ(M₂+2−M))Op_σ; the
smallest over s, σ, y. My fields (`wide`: j ≤ 130, |μ| ≤ 90, 110 bits, norms raised by 10⁻⁹), at the node and at both
ends of its neighborhood, nodes 0 to 4, 10, 20, 30, 45, 60 (30 points):

| node (D) | my wide | program's | my high powers | program's |
|---|---|---|---|---|
| 0 (175.0) | 0.7897 | 0.8481 | 0.7278 | 0.7392 |
| 1 (175.03), the program's largest | 0.7896 | 0.8482 | 0.7277 | 0.7392 |
| 30 (186.7) | 0.7465 | 0.8118 | 0.7070 | 0.7190 |
| 60 (200.0), the smallest ratio | 0.7061 | 0.7300 | 0.6862 | 0.6958 |

Mine is below the program's at all 30 points (largest ratio 0.9674, at node 60). The program's norms (Y, c, W, Z, G, E,
P, Y1, Z1, R1) are 0 to 0.7% above mine (the raise for the neighborhood), never below. `--mutate=wrongnode` (node i+20's
value) exits 1.

## τ (`tau`, `tauweights`)

tV is the float64 rounding of X′ times F′, 20·K·2.3×10⁻¹⁶·Σ‖X_m‖·(2+Op): from the printed ‖X_m‖ (two digits) and Op from
each sample's n it is 0.9821 of the stored value at every one of the 61 nodes, so the part from freezing H is below 10⁻⁴
of it (mine: 6×10⁻¹⁴ against 2.1×10⁻⁴). tF is the part from freezing H alone: my value (section 7's formulas, node
norms) equals the stored one to three digits at nodes 0 to 4, 10, 20, 30, 45, 60 (6.2×10⁻²¹ to 8.7×10⁻²¹).

The weight, 1.25 (the log: weights 1.25 and 1.15), matters for tF. With the weights 1.15 and below only, Td would be
5.6×10⁻¹³ instead of 6.9×10⁻²¹ (x^(−(N−J)), N − J = 224) and tF 5.2×10⁻¹⁰ at node 0, which is 1.8×10⁴ times the room
(2.9×10⁻¹⁴). So the box depends on the weight 1.25 contracting, with q = 0.45 for the node's own norms against 1 for the
raised ones. Every tF of the 61 samples is below 9×10⁻²¹, so every sample got it. `--mutate=tauF` (tF of sample 17 times
10⁴) exits 1 in `tau` and `tauweights`, `tauV` in `tau`.

## Cover, center, end

`cover`: the 61 neighborhoods, in exact fractions of s with the nodes as the program rounds them, contain the cells
between midpoints; the smallest gᵢ/need − 1 is 1.00×10⁻⁹, the margin asked; the lowest s is −1.00099. The stored ω lower
bound is below ω of the polynomial at both ends of every neighborhood (smallest ω/w0 − 1 = 2.2×10⁻¹¹).

`centres`: the polynomial equals each of the 10 solved centers to 2.5×10⁻³² in the norm of section 2, and each center's
D is 2 + 1/e of its node. `center`: F of section 1 at the polynomial (200 bits, j < 135, |μ| ≤ 90):

| e | 1/173 (D 175) | 1/198 (D 200) | s = 0.37 (D 182.17) | s = −0.61 (D 194.57) |
|---|---|---|---|---|
| total of F | 9.73×10⁻¹⁶ | 8.73×10⁻¹⁶ | 9.40×10⁻¹⁶ | 8.92×10⁻¹⁶ |

All are below the program's X′F at its nodes (8.8×10⁻¹⁵); `--mutate=omega` (ω moved by 10⁻⁹) exits 1. At D = 200 F
equals range 4's (8.73×10⁻¹⁶). `curv`: second differences of cZ along 5 directions at D = 175, times |X′A| = 6.3×10⁵:
2.4×10⁶ to 6.9×10⁶, three orders below C (a lower estimate, not a bound).

`end`: with my Z = 0.9626, R = 1.128×10⁻¹⁴ and the program's C: r = 6.03×10⁻¹³, R + (Z−1)r + Cr²/2 = −9.64×10⁻¹⁵, Z + Cr
= 0.9680. Δ(175) = 1.702296195606 ± 4.68×10⁻¹³ and Δ(200) = 1.695088752462 ± 4.72×10⁻¹³, as claimed. `delta`
(`dd_parts.D_exact` and `total`): the 31 rows of `hp/data/delta_all.csv` with D in [175, 200] all lie within
2πr/(ω(ω−r)) + err, the largest at 1.6×10⁻⁸ of what is allowed. `join45`, my sums of the two polynomials at s = −1 and s
= +1: the centers are 4.12×10⁻²⁵ apart and my sum of that and r₅ is below range 4's radius 7.11×10⁻¹³, so the ball of
range 5 lies in the ball in which range 4's zero is unique, and the two are one branch (`--mutate=shift`: exit 1).

## The light cone

`cone_range.py run --sub=32` on box 5 (32 intervals, 100 bits, exit 0): the largest m = 1.5178, the largest e·m² =
0.013273 on e in [0.005758, 0.005780] (D 175.0 to 175.7), so e·m² < ρ holds on the whole range, ρ/(e·m²) ≥ 3.017, and
Y(0, 1) ≥ 2.731 in modulus. The three rows are appended to `data/cone_range.csv` (boxes 1 to 4 unchanged).
`review_cone_range.py box --only=first,last` gives e·m² = 0.0116879 and 0.0132729, below the first program's.

## The record, and the planted faults

`review_box5.py record` reads the samples and the logs by my own code: the 61 rows, Z, C, radius, near, high, wide, τ,
the 10 coefficients of ω, the two controls (Z 12502 and 208637, not closing) and the three sha256 equal the record, the
logs and `git show 127a62bd8` (0 differences); `nk_box_record.py --check` exits 0. Planted faults, all exit 1: a factor
of the join left out (`join --mutate=nofactor`), one node dropped (`join`, `cover --mutate=dropnode`), the bound of a
wrong node (`wide --mutate=wrongnode`), the end point moved by 10⁻⁹ (`join`, `cover`, `delta --mutate=endpoint`), tF of
one sample times 10⁴ (`tau`, `tauweights --mutate=tauF`), `cover --mutate=gap`, `centres --mutate=centre`,
`end --mutate=end`, `delta --mutate=csvshift`, `join45 --mutate=shift`, `center --mutate=omega`, `record --mutate=row`.
