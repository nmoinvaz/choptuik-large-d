# What would certify D from 100 to 175 in the weighted norm: a measured plan (#89)

Status word of every number: *numerical evidence* (float64, no balls; times are read from the logs of the D = 100 run or measured on a
sprite). Code: [far_box_plan.py](../solver/inner_conv/far_box_plan.py) (imports `far_weighted.Fields`, `far_weighted_whole`
(`Mats`, `Whole`, `lam_test`), `far_weighted_quad` (`z2_star`, `cmd_phiabs`) and `conv.py`; edits none of them). Table:
[far_box_plan.csv](../solver/inner_conv/data/far_box_plan.csv). Notation of [A_far_weighted_block.md](A_far_weighted_block.md).

## Verdict

**Do it, as one box over e in [1/173, 1/98] (D 100 to 175), after two repairs of the block program.** With the program as it is
the box needs 41 nodes of the section at J 90, M 29, M2 158, Lm 216, N1 140. On 20 threads and 62 GB that is 94 h (3.9 days; peak
37 GiB), against 12 days for 61 nodes of 4.7 h. The table of section 6 gives the price of each lever.

| lever | hours, one box |
|---|---|
| none (the D 100 program at 41 nodes, 20 threads) | 94 |
| tails, the x 1.2 enclosure and D2 once per box | 73 |
| + float product with a bound for b_N | 65 |
| + FFT products in the section (3.7 times on one product) | 30 |
| + a strip of 0.32 in place of 0.19 (new enclosure) | 18 |

- **One box beats 2 or 4.** Halving the width cuts the terms of X′ from 12 to 9 to 7, but the nodes per box fall less than the
  boxes grow: 41, 60 and 88 nodes. The sizes shrink only slowly with D (M2 158 at D 100, 128 at D 175), so splitting saves no work.
- **From D 130 only** is 41 h as run (30 nodes, J 60, M 21, M2 144), 14 h with the two repairs. It is not the better plan: it leaves
  D 100 to 130 open for 53 h more.
- **The strip decides the cost,** not a†. M2 is set by b_Q = a† √2 Op_σ e^(−σ(M2+1−M)): a† enters through its logarithm, so a† falling
  8 times from D 100 to 175 saves 30 harmonics, while σ 0.19 against 0.32 costs 44 (D 100) to 46 (D 175).
- **What is new in code:** the box test in this norm (`nk_box.py` is l1), its bounds of the fields on the ellipse (the `grow` of
  nk_point.py), and the two repairs. None of it exists. The compute is days; the review is the long part.
- **A fixed X′ is hopeless.** With a constant X′ and a linear centre the widest box has half width 6.4×10⁻¹⁰ in e (D 150), 3×10⁶
  boxes. X′(e) and the centre must be polynomials of degree 11 and 8 on one box.

## 1. How the constants vary with D (float64, `grid`, `perstate`, `table`)

Constants at a state (centre at M 33 and J 90, solved by `conv.py` from the stored D 100 centre): a, a†, b_N, c, d_N from
`far_weighted_whole` on a section with M2 = M + 24; dH, D2 (ν₁ = M2 + 2, log-linear in ν₁), K Z̃₂ (K sharp 89.96) from the state; b_Q
from Lemma D1 at σ ≤ 0.19. S is the certified strip with the D 100 losses (a + a†·4.06×10⁻¹⁰, b_N + a†·3.93×10⁻¹⁰, d_N + 0.0103),
F the float64 strip (σ ≤ 0.6, no losses). Each row is the cheapest (J, M, M2) of a grid (J 45 to 90, M 17 to 33; D 175 has J ≤ 75 and
M ≤ 25) with Z ≤ 0.8 by the cost laws of section 3. *Allowed* is (1 − Z)²/(2 a† K Z̃₂ G²) for R.

| D | J, M, M2 (S) | a† | b = (b_N, b_Q) | c | d = (d_N, D2, dH) | λ | Z | K Z̃₂ | allowed R | M2 (F) |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 90, 29, 158 | 8.90e7 | .708 (.580, .406) | .0707 | .730 (.391, .083, .611) | .93 | .7963 | 7674 | 7.1e-15 | 114 |
| 115 | 60, 33, 162 | 4.51e7 | .670 (.640, .199) | .0778 | .730 (.274, .071, .673) | .86 | .7972 | 6736 | 1.5e-14 | 98 |
| 130 | 60, 21, 144 | 2.74e7 | .668 (.571, .347) | .0741 | .735 (.366, .085, .632) | .85 | .7982 | 6078 | 2.6e-14 | 98 |
| 150 | 60, 17, 132 | 1.69e7 | 1.015 (.511, .877) | .0703 | .710 (.384, .092, .590) | 1.28 | .7998 | 5457 | 6.8e-14 | 86 |
| 175 | 60, 17, 128 | 1.09e7 | 1.228 (.461, 1.138) | .0666 | .664 (.360, .089, .551) | 1.60 | .7708 | 4923 | 1.8e-13 | 82 |

- **Check at D 100** (`check100`, exit 0): the section with M2 57 gives a† 8.9002035e7, b_N 0.54472840, c 0.07069960, d_N 0.35239920
  against the `float` of blk_full3.json (M2 167): TBD1. `a` is 2.4×10⁻⁷ against 2.1×10⁻⁷: it is the rounding of the float product and
  differs by 13 %; both are far below 1. `--mutate=noweight` exits 1. The table's D 100 row (Z 0.796, M2 158) agrees with the run
  (Z 0.7635 at M 33, M2 167).
- **J** is set by b_N (the first power above the block leaks: at D 100, J 75 gives b_N 0.61, J 60 gives 1.83) and by dH (0.611 at
  J 90, 0.59 at J 60 and D 150). **M** is set by d_N (0.39 at M 29, 0.47 at M 17, D 100). **M2** is set by b_Q, that is by σ.
- λ rises above 1 from D 150: b may then exceed 1, and Z = λc + d binds. G² = 2(1 + 1/λ²) there.

## 2. How wide a box can be (`diffs`, `width`, `escan`, `decay`)

**First and second differences** (block J 60, M 21, centre J 60, M 25; X′ the inverse at the centre; *e* the variable; per unit e
and e²; the first difference is linear from Δe 10⁻⁹ to 10⁻⁵, the second is read at h = 10⁻⁵):

| D | a† | ‖X′ΔA‖/Δe | per a† | ‖X′Δ²A‖/h² | ‖X′ΔV_N‖/Δe | ‖X′Δ²V_N‖/h² |
|---|---|---|---|---|---|---|
| 100 | 8.90e7 | 2.68e9 | 30.1 | 4.3e9 | 99 | 204 |
| 125 | 3.19e7 | 9.66e8 | 30.3 | 1.6e9 | 35 | 207 |
| 150 | 1.69e7 | 5.15e8 | 30.6 | 9.0e8 | 34 | 211 |
| 175 | 1.09e7 | 3.36e8 | 30.8 | 6.0e8 | 33 | 213 |

The block moves with ‖∂A/∂e‖ ≈ 30 a†⁻¹-aligned: X′ times that is 30 a†. The near columns hardly move. The centre's x′ is 28 to 30
and x″ is 620 to 710 in the weighted block norm.

**(i) Constant X′, centre linear in e** (D 150, J 75, M 17, M2q 130; `width`, nodes at 4 Chebyshev points, R from x″ = 690): the test
passes for half widths 10⁻¹¹ to 6.4×10⁻¹⁰ and fails at 1.28×10⁻⁹.

| half width w | a | Z | allowed R | R | closes |
|---|---|---|---|---|---|
| 1.0e-11 | 0.012 | 0.797 | 8.3e-14 | 7.8e-16 | yes |
| 1.6e-10 | 0.092 | 0.809 | 7.7e-14 | 8.4e-16 | yes |
| 6.4e-10 | 0.345 | 0.861 | 4.6e-14 | 1.2e-15 | yes (**answer**) |
| 1.28e-9 | 0.684 | 0.990 | 2.8e-16 | 2.0e-15 | **no** |

The answer is 6.4×10⁻¹⁰ (ΔD 1.4×10⁻⁵ either side). What fails first is a = 1.3×10⁹·w, the first difference of the table; R is
w²x″/4 ≈ 10⁻¹⁷ and plays no part.

**(ii) Degree for a ≤ 0.05** (`escan`: Chebyshev coefficients in e of X′, the block A, the columns X′V_N and the centre from N nodes of
each piece, block J 45, M 17 on a centre J 45, M 21, equal e widths, four held-out points each; degree measured by the interpolant
against the true A at the held-out points; ρ from a log-linear fit above the float64 floor):

| pieces | N | terms of X′ (a ≤ 0.05) | terms of centre (tail ≤ 10⁻¹⁴) | ρ of X′ | ρ of X′V_N | ρ of centre |
|---|---|---|---|---|---|---|
| 1 | 17 | 12 | 9 | 7.3 | 4.6 | 63 |
| 2 | 11 | 9 | 7 to 9 | 11 to 13 | 5.2 to 5.5 | 79 to 129 |
| 4 | 9 | 7 | 7 | 20 to 24 | 7.9 to 8.7 | 257 to 269 |

The coefficients of X′ fall by 0.14 per degree on one piece. TBD2 (the same piece with J 60, M 21). The float64 solve of the centre
puts a floor of 10⁻¹³ on its coefficients: below it the tail is extrapolated by the fitted ratio.

## 3. What a node costs (blk_full3.json, 4 h 43 min on 6 threads, 41.9 GiB)

| step | s | % | repeated at every node? | after sharing or repair |
|---|---|---|---|---|
| section V̂ (nk_point.Matrices, dense Toeplitz products) | 12862 | 75.7 | yes: the node's fields | strip 0.32: /4; FFT products: /3.7 (measured, one product) |
| b_N: exact product X′V_N, Gram test | 2532 | 14.9 | yes | float product plus a bound γ‖\|X′\|‖‖\|V\|‖: about 1/25 |
| d_N (Gram test of 29440) and c | 883 | 5.2 | degree 2 in e: about 11 nodes of 41 | 1/4 |
| a (exact 3095³ product) | 488 | 2.9 | yes (a† amplifies rounding) | none |
| float norms, a†, tails ("rest") | 233 | 1.4 | tails: once per box | once |
| not in the 4.7 h: D2 (certified) 2937, enclosure x 1.2 1629, enclosure 1.02 about 1629, centre refine 732, defect 280 | 7200 | | D2 and x 1.2: once per box | |

The section is dense BLAS: 41.9 GiB and 12862 s match the flop count 2·Lo²·N1²/2 per product, 30 products per column set. A product of
the sweep by a 2-D FFT instead (141 powers, 226 harmonics, 48 columns, one thread, numpy) takes 1.4 s against 5.0 s (`fftbench`). Its
rounding bound is not the one of the note (relative to the moduli): it would be relative to norms, and needs a new review.
Per node at 20 threads (efficiency 0.8): D 100 sizes 1.49 h of block, 2.30 h with the rest; D 130 sizes 0.56 h and 1.37 h.

## 4. From nodes to every e in a box (matrix norms)

**Claim.** Let P(s) = Σ_{k ≤ d} A_k T_k(s) with complex matrices A_k, N > d, s_i the zeros of T_N. Then

```math
\max_{|s|\le 1}\|P(s)\|_2 \le \frac{\max_i \|P(s_i)\|_2}{\cos(\pi d/2N)} .
```

If f is analytic with ‖f‖₂ ≤ B in the ellipse of sum of half axes ϱ, then sup ‖f‖ ≤ (max_i ‖f(s_i)‖ + ε)/cos(πd/2N) + ε with
ε = 2Bϱ^(−d)/(ϱ − 1) (nk_box.py's inequality, now for the 2-norm).

**Proof.** For unit vectors u, v put φ(s) = u*P(s)v, a complex polynomial of degree ≤ d. For a real θ, Re(e^(iθ)φ) is a real
polynomial of degree ≤ d, so Ehlich and Zeller (1964) *(unverified: not read; the planted cases below agree)* give
|Re(e^(iθ)φ(s))| ≤ max_i |Re(e^(iθ)φ(s_i))|/cos(πd/2N) ≤ max_i |φ(s_i)|/cos(πd/2N). Taking θ with e^(iθ)φ(s) = |φ(s)|
gives the bound for |φ(s)|. Now |φ(s_i)| ≤ ‖P(s_i)‖₂, and ‖P(s)‖₂ is the supremum of |φ(s)| over u, v. For f: its Chebyshev
coefficients satisfy ‖f_k‖ ≤ 2Bϱ^(−k) (Cauchy on the ellipse, valid for values in a Banach space), so f = p_d + r with ‖r‖ ≤ ε on
[−1, 1] and ‖p_d(s_i)‖ ≤ ‖f(s_i)‖ + ε. Apply the first part to p_d and add ε. ∎

**Test** (`far_box_plan.py ellipse`, exit 0). 240 random complex 4×3 matrix polynomials: the true maximum is at most 0.929 of the bound.
Planted: the polynomial of degree d that is largest at a point between nodes with |p(s_i)| ≤ 1 (a linear programme), times a rank-one
complex matrix of norm 3. The version without the factor fails (`--mutate=nofactor`, exit 1):

| d, N | node maximum | true maximum | bound | factor |
|---|---|---|---|---|
| 5, 9 | 3.000 | 4.372 | 4.667 | 1.556 |
| 14, 40 | 3.000 | 3.489 | 3.519 | 1.173 |
| 20, 61 | 3.000 | 3.428 | 3.447 | 1.149 |
| 60, 61 | 3.000 | 10.739 | 116.5 | 38.84 |

At d 14 the true maximum is 0.992 of the bound: the factor is nearly sharp. A pole at 1.6 with ϱ = 2.8, d 8, N 24 passes with ε.

## 5. A small box that closes (D 147.5 to 152.5, `box`)

e in [1/150.5, 1/145.5], width 2.3×10⁻⁴, N 13 Chebyshev nodes, block J 75, M 17 (n 1369), centre J 75, M 21, b_Q at M2 130 (σ 0.19), D2
0.094. X′(e) and the centre are the Chebyshev series of the node values cut after K terms. The sup over the box uses section 4 with B
and ϱ read from the coefficient norms of the N-node interpolant of 1 − X′A, X′V_N, c and d_N. R is the centre's tail after K
terms (clean coefficients, then their fitted ratio) plus 1.9×10⁻¹⁶ and λ·3.4×10⁻¹⁶ (the D 100 values of a centre refined with F in 200 bits:
float64 cannot see R below 4×10⁻¹³).

| K | a | a† | b_N | b_Q | c | d_N | Z | λ | allowed R | R | room | closes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 25.8 | 1.83e7 | .460 | 1.37 | .0690 | .400 | 25.8 | 144 | 0 | 1.8e-9 | 0 | no |
| 4 | 0.304 | 1.90e7 | .461 | 1.42 | .0690 | .400 | .855 | 2.71 | 4.4e-14 | 1.6e-12 | 0.03 | no |
| 5 | 0.011 | 2.01e7 | .461 | 1.50 | .0690 | .400 | .8045 | 1.98 | 6.9e-14 | 2.1e-15 | 33 | yes |
| 6 | 0.009 | 2.16e7 | .462 | 1.61 | .0690 | .400 | .8122 | 2.09 | 6.0e-14 | 9.1e-16 | 66 | yes |
| 7 | 0.010 | 2.37e7 | .463 | 1.77 | .0690 | .400 | .8234 | 2.25 | 5.0e-14 | 9.6e-16 | 52 | yes |

**It closes from K 5 with a room of 33 to 66 on R** and 1 − Z = 0.19. Z at the nodes is 0.797. The ellipse costs 0.01 of Z and 4 % in
a† at K 6 (ratio 1/cos(5π/26) = 1.22 on a†, none on b_N, c, d_N: degree 2, factor 1.03). The held-out points lie below the node
maximum for a and b_N. K 3 and 4 fail through a and R: the control. `a` includes a† 4.06×10⁻¹⁰ of the section's error. Not computed
here: the bounds of the fields and of c, d_N on the ellipse in balls; the centre at M 73.

## 6. The plan (20 threads, 62 GB; peak GiB from V, the dense rows of d_N and the Gram embedding scaled to 41.9)

Nodes N = ⌈π(K − 1)/(2 arccos(1/1.1))⌉ for a† within 10 %. K is the larger of the terms of X′ and of the centre in section 2 (12, 9, 7).
Sizes of a box are those of the grid D at its lower end (S). Hours = N × node + once per box.

| boxes | D | K, N | J, M, M2, Lm, N1 | GiB | h as run | h shared tails | h + float b_N + FFT | h with strip 0.32 |
|---|---|---|---|---|---|---|---|---|
| 1 | 100 to 175 | 12, 41 | 90, 29, 158, 216, 140 | 37 | **94** | 73 | 30 | 18 |
| 2 | 100 to 127 and 127 to 175 | 9, 30 each | 90, 29, 158, 216, 140 and 60, 21, 144, 202, 110 | 37 | 110 | 79 | 36 | 24 |
| 4 | 100 to 112, 112 to 127, 127 to 147, 147 to 175 | 7, 22 each | 90/60/60/60 | 37 | 144 | 99 | 49 | 33 |
| 1 | 130 to 175 | 9, 30 | 60, 21, 144, 202, 110 | 15 | 41 | 26 | 14 | 10 |

## What this does not show

The box test in balls: B on the ellipse from the fields, which `grow` supplies for l1 only; the centre at M 73 on each node (a node's
centre costs 732 s with F in 200 bits); R below 4×10⁻¹³ in float64; the full-size section on a sprite (sections use M2 = M + 24);
the FFT and float-product repairs are not written. Sizes come from a grid of 20 sections per D; the optimum may lie between them.
Raw output: `~/outfarbox/logs` of the run; to be copied to the raw-data repository.
