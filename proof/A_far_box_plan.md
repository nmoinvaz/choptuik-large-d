# What would certify D from 100 to 175 in the weighted norm: a measured plan (#89)

Status word of every number: *numerical evidence* (float64, no balls). Code:
[far_box_plan.py](../solver/inner_conv/far_box_plan.py), table
[far_box_plan.csv](../solver/inner_conv/data/far_box_plan.csv). It imports `far_weighted`, `far_weighted_whole`,
`far_weighted_quad` and `conv.py` and edits none of them.

## Verdict
**Do it, as one box over e in [1/173, 1/98] (D 100 to 175), after two repairs of the block program.** As it stands the
box needs 41 nodes of the section at J 90, M 29, M2 158, Lm 216, N1 140: **94 h on 20 threads and 62 GB** (3.9 days,
peak 37 GiB), against 12 days for 61 nodes of 4.7 h. Levers, cumulative (section 6): tails, the x 1.2 enclosure and D2
once per box 73 h; a float product with a bound for b_N 65 h; FFT products in the section 30 h; a strip of 0.32 for 0.19
18 h.

- **One box beats two or four:** the terms of X′ fall 12, 9, 7 as the width halves, but the nodes (41, 60, 88) multiply.
  The sizes fall slowly with D (M2 158 at D 100, 128 at D 175), so splitting saves no work.
- **From D 130 only** is 41 h as run (30 nodes, J 60, M 21, M2 144), 14 h repaired. D 100 to 130 would stay open and
  costs 53 h more to add: not the better plan.
- **The strip sets the cost, not a†.** M2 follows b_Q = a† √2 Op_σ e^(−σ(M2+1−M)): a† enters as a logarithm. It falls 8
  times from D 100 to 175 and saves 30 harmonics; σ 0.19 for 0.32 costs 44 (D 100) to 46 (D 175).
- **Missing:** the box test and the field bounds on the ellipse in this norm, and the two repairs: days of compute, a
  long review. **A fixed X′ is hopeless:** half width 6.4×10⁻¹⁰ in e at D 150, 3×10⁶ boxes (section 2).

## 1. How the constants vary with D (`constants`, `perstate`, `table`)
Centres at M 33, J 90 by `conv.py` from the stored D 100 centre. a, a†, b_N, c, d_N: `far_weighted_whole` on a section
with M2 = M + 24; dH, D2 (ν₁ = M2 + 2), K Z̃₂ (K sharp 89.96): from the state; b_Q: Lemma D1. **S**: the certified strip
(σ ≤ 0.19) with the losses of the D 100 run (a + a†·4.06×10⁻¹⁰, b_N + a†·3.93×10⁻¹⁰, d_N + 0.0103); **F**: the float64
strip (σ ≤ 0.6). A row: the cheapest (J, M, M2) with Z ≤ 0.8 of a grid (J 45 to 90, M 17 to 33; D 175: J ≤ 75, M ≤ 25).

| D | J, M, M2 (S) | a† | b = (b_N, b_Q) | c | d = (d_N, D2, dH) | λ | Z | K Z̃₂ | allowed R | M2 (F) |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 90, 29, 158 | 8.90e7 | .708 (.580, .406) | .0707 | .730 (.391, .083, .611) | .93 | .796 | 7674 | 7.1e-15 | 114 |
| 115 | 60, 33, 162 | 4.51e7 | .670 (.640, .199) | .0778 | .730 (.274, .071, .673) | .86 | .797 | 6736 | 1.5e-14 | 98 |
| 130 | 60, 21, 144 | 2.74e7 | .668 (.571, .347) | .0741 | .735 (.366, .085, .632) | .85 | .798 | 6078 | 2.6e-14 | 98 |
| 150 | 60, 17, 132 | 1.69e7 | 1.015 (.511, .877) | .0703 | .710 (.384, .092, .590) | 1.28 | .800 | 5457 | 6.8e-14 | 86 |
| 175 | 60, 17, 128 | 1.09e7 | 1.228 (.461, 1.138) | .0666 | .664 (.360, .089, .551) | 1.60 | .771 | 4923 | 1.8e-13 | 82 |

Allowed R = (1 − Z)²/(2 a† K Z̃₂ G²). **Check at D 100** (`check100`, exit 0): the section with M2 57 gives a†
8.9002035×10⁷, b_N 0.5447284, c 0.0706996, d_N 0.3523992; blk_full3.json `float` (M2 167) differs by −1.6×10⁻¹⁰,
+6×10⁻¹⁴, −3.3×10⁻⁷, −6×10⁻¹². `a` is the float product's rounding (2.4×10⁻⁷ against 2.1×10⁻⁷). `--mutate=noweight`
exits 1. J is set by b_N (D 100: J 75 gives b_N 0.61, J 60 gives 1.83) and dH (0.611 at J 90); M by d_N (0.38 at M 29,
0.47 at M 17); M2 by b_Q, that is by σ. From D 150 λ > 1, so b may exceed 1.

## 2. How wide a box can be (`diffs`, `width`, `escan`, `decay`)
Differences in e (block J 60, M 21; X′ the inverse at the centre; the first is linear from Δe 10⁻⁹ to 10⁻⁵):
‖X′ΔA‖/Δe is 2.68×10⁹, 9.66×10⁸, 5.15×10⁸, 3.36×10⁸ at D 100, 125, 150, 175: 30.1, 30.3, 30.6, 30.8 times a†. The second
difference ‖X′Δ²A‖/h² is 4.3×10⁹, 9.0×10⁸, 6.0×10⁸ at D 100, 150, 175. The near columns hardly move: ‖X′ΔV_N‖/Δe is 99,
35, 34, 33. The centre has ‖x′‖ 28 to 30 and ‖x″‖ 620 to 710.

**(i) Constant X′, centre linear** (D 150, J 75, M 17, M2q 130; `width`, 4 nodes, R from x″ = 690): the test closes at
half width w = 1.0×10⁻¹¹ (a 0.012, Z 0.797), at **6.4×10⁻¹⁰** (a 0.345, Z 0.861, allowed R 4.6×10⁻¹⁴ against R
1.2×10⁻¹⁵: the answer, ΔD 1.4×10⁻⁵ each side) and **fails at 1.28×10⁻⁹** (a 0.684, Z 0.990, allowed 2.8×10⁻¹⁶ against
2.0×10⁻¹⁵). What fails is a = 5.4×10⁸·w; R = w²x″/4 is 7×10⁻¹⁷.

**(ii) Terms for a ≤ 0.05** (`escan`: Chebyshev coefficients in e from N nodes per piece, equal e widths, block J 45, M
17 on a centre J 45, M 21; degree from the interpolant against the true A at four held-out points; ρ from a log-linear
fit above the float64 floor of the centre, 10⁻¹³):

| pieces | N | terms of X′ | terms of centre (tail ≤ 10⁻¹⁴) | ρ of X′ | ρ of X′V_N | ρ of centre |
|---|---|---|---|---|---|---|
| 1 | 17 | 12 | 9 | 7.3 | 4.6 | 63 |
| 2 | 11 | 9 | 7 | 11 to 13 | 5.2 to 5.5 | 79 to 129 |
| 4 | 9 | 7 | 7 | 20 to 24 | 7.9 to 8.7 | 257 to 269 |

The coefficients of X′ fall by 0.14 per degree on one piece. With block J 60, M 21 on a centre J 60, M 25 one piece
again needs 12 terms (ρ of X′ 7.2).

## 3. What a node costs (blk_full3.json: 4 h 43 min on 6 threads, 41.9 GiB)
| step | s | % | at every node? | after sharing or repair |
|---|---|---|---|---|
| section V̂ (dense Toeplitz products) | 12862 | 75.7 | yes: the node's fields | strip 0.32: /4; FFT products: /3.8 |
| b_N: exact product X′V_N, Gram test | 2532 | 14.9 | yes | float product with a bound: about 1/25 |
| d_N (Gram test) and c | 883 | 5.2 | degree 2 in e: about 8 nodes of 41 | 1/5 |
| a (exact 3095³ product), float norms, a†, tails | 721 | 4.2 | yes (a† amplifies rounding); tails once | once |
| not in the 4.7 h: D2 2937, x 1.2 1629, x 1.02 and centre constants (assumed 1629, 600), refine 732, defect 280 | 7800 | | D2, x 1.2, constants once | |

The section is compute bound: about 30 products of 3×10¹³ flops at 7×10¹⁰ flop/s. One product by a 2-D FFT instead
(141 powers, 226 harmonics, 48 columns, one thread, numpy; three runs) takes 1.15 to 1.27 s against 4.9 to 5.0 s; its
rounding is relative to norms, not moduli: a new review. A node on 20 threads (efficiency 0.8): 1.49 h of block, 2.30 h
in all at the D 100 sizes; 0.56 h and 1.37 h at D 130.

## 4. From nodes to every e in a box (matrix norms)
**Claim.** Let P(s) = Σ_{k ≤ d} A_k T_k(s) with complex matrices A_k, N > d, s_i the zeros of T_N. Then the maximum over
|s| ≤ 1 of ‖P(s)‖₂ is at most max_i ‖P(s_i)‖₂ / cos(πd/2N). If f is analytic with ‖f‖₂ ≤ B in the ellipse of sum of half axes
ϱ, then sup ‖f‖ ≤ (max_i ‖f(s_i)‖ + ε)/cos(πd/2N) + ε with ε = 2Bϱ^(−d)/(ϱ − 1), as `nk_box.py` has it for scalars.

**Proof.** For unit u, v, φ(s) = u*P(s)v is a complex polynomial of degree ≤ d. For real θ, Re(e^(iθ)φ) is a real
polynomial of degree ≤ d, so Ehlich and Zeller (1964) *(unverified: not read; the planted cases agree)* give
|Re(e^(iθ)φ(s))| ≤ max_i |φ(s_i)|/cos(πd/2N). Choose θ with e^(iθ)φ(s) = |φ(s)|. Now |φ(s_i)| ≤ ‖P(s_i)‖₂ and ‖P(s)‖₂ is
the supremum of |φ(s)| over u, v. For f: ‖f_k‖ ≤ 2Bϱ^(−k) (Cauchy on the ellipse, valid for Banach values), so f = p_d +
r with ‖r‖ ≤ ε on [−1, 1] and ‖p_d(s_i)‖ ≤ ‖f(s_i)‖ + ε. Apply the first part to p_d and add ε. ∎

**Test** (`ellipse`, exit 0). 240 random complex 4×3 matrix polynomials: the true maximum is at most 0.929 of the bound.
Planted: the real polynomial of degree d with |p(s_i)| ≤ 1 that is largest between nodes (a linear programme) times a
rank-one matrix of norm 3. Node maximum 3.000; true maximum (bound, factor) at d, N = 5, 9: 4.372 (4.667, 1.556); 14,
40: 3.489 (3.519, 1.173); 20, 61: 3.428 (3.447, 1.149); 60, 61: 10.739 (116.5, 38.8). It exceeds the node maximum by 46,
16, 14, 258 %: **the version without the factor fails** (`--mutate=nofactor`, exit 1); at d 14 it is 0.992 of the bound.

## 5. A small box that closes (D 147.5 to 152.5; `box`)
e in [1/150.5, 1/145.5], width 2.3×10⁻⁴, N 13 nodes, block J 75, M 17, centre J 75, M 21, b_Q at M2 130, D2 0.094. X′(e)
and the centre: Chebyshev series of the node values cut after K terms; the sup is section 4, B and ϱ from the
coefficient norms of 1 − X′A, X′V_N, c, d_N. R: the centre's tail (clean coefficients, then the fitted ratio) plus
1.9×10⁻¹⁶ and λ·3.4×10⁻¹⁶, the D 100 values after refining with F in 200 bits (a float64 centre: 4.6×10⁻¹³).

| K | a | a† | b_N | b_Q | c | d_N | Z | λ | allowed R | R | room |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.304 | 1.90e7 | .461 | 1.42 | .0690 | .400 | .855 | 2.71 | 4.4e-14 | 1.6e-12 | 0.03: **no** |
| 5 | 0.011 | 2.01e7 | .461 | 1.50 | .0690 | .400 | .8045 | 1.98 | 6.9e-14 | 2.1e-15 | 33 |
| 6 | 0.009 | 2.16e7 | .462 | 1.61 | .0690 | .400 | .8122 | 2.09 | 6.0e-14 | 9.1e-16 | **66** |

**It closes from K 5; at K 6 the room is 66 on R and 0.19 on Z.** K 3 fails (a 25.8, R 1.8×10⁻⁹); `--mutate=inverse0`
and `center` exit 1. The ellipse factor 1/cos(π(K−1)/2N) on a† is 1.13, 1.22, 1.34 at K 5, 6, 7, so K 7 leaves less
(52); b_N, c, d_N need degree 2 (1.03).

## 6. The plan (20 threads, 62 GB; N = ⌈π(K − 1)/(2 arccos(1/1.1))⌉ keeps a† within 10 %)
K is the larger of the terms of X′ and of the centre (section 2). A box uses the sizes of the grid D at its lower end
(S). Hours = nodes × node + once per box. Check of the rule on the upper half, D 127.1 to 175 (`box`, N 30, J 60, M 21,
M2q 144): K 9 closes with Z 0.825 and room 35 on R, K 8 with room 30; memory is V, the dense rows of d_N and the Gram
embedding, scaled to 41.9 GiB at the run.

| boxes | D | K, N each | J, M, M2, Lm, N1 | GiB | as run | tails once | + float b_N + FFT | strip 0.32, all |
|---|---|---|---|---|---|---|---|---|
| 1 | 100 to 175 | 12, 41 | 90, 29, 158, 216, 140 | 37 | **94** | 73 | 30 | 18 |
| 2 | 100 to 127, 127 to 175 | 9, 30 | as above; 60, 21, 144, 202, 110 | 37 | 110 | 79 | 36 | 24 |
| 4 | 100 to 112, 112 to 127, 127 to 147, 147 to 175 | 7, 22 | 90, 29, 158 and J 60 for the rest | 37 | 144 | 99 | 48 | 33 |
| 1 | 130 to 175 | 9, 30 | 60, 21, 144, 202, 110 | 15 | 41 | 26 | 14 | 10 |

Not done: the box test in balls; the centre at M 73 at each node; R in float64; full-size sections (b_N, d_N, a† at M2 =
M + 24 equal them to 10⁻⁹ at D 100); the repairs. Box 5 of A_all.md used 61 nodes at K 10, this rule gives 33: with
bounds as loose, every hour above is 1.5 to 1.8 times larger.
