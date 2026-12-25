# A_all_modes_s2_review: an independent check of the second solution's growing modes (#361, #1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. It reviews "The second solution" of
[A_all_modes_second.md](A_all_modes_second.md). Code: `solver/inner_conv/mode_s2_check.py`. It shares with
`mode_second.py` only the stored center (`centre_36_big.json`, and `inf130.json` for the first solution); the equations
were re-derived (§2) and the code is new.

**Verdict.** The count of five *stands*, as *numerical evidence* for the Hill block of powers j ≤ 60 to 80 and harmonics
|μ| ≤ 31 to 45. I found it again without an eigenvalue routine and without float64: det S(λ) of a Taylor recursion in
the radius, in ball arithmetic. Its zeros in the strip are 0, 1, 2 and 2.206976486157 ± 1.187381881067 i, and a winding
count on −0.1 ≤ Re λ ≤ 5, |Im λ| ≤ ω gives 5.00000 (the first solution: 3.00000). `--tj` is an exact similarity and 0.7
does not enter the count or the pair; the miss of the bar of 1e-6 without it (1.3e-5) is float64's, since the exact
block has 0, 1, 2 to 4e-17. I found no wrong number in the note (I compared its tables with `data/second_modes_all.csv`
and reran `tail`). It is not a certificate (§5).

| # | rank | finding |
|---|---|---|
| 1 | gap | The count rested on float64 `eigvals` of blocks whose eigenvalue conditions run from 2.7e7 (the modes, with `--tj`) to 4e13 (without), with no resolvent bound (`resolvent`, `quotient`, `blocks`, `floquet` were not run for this solution). §3 closes it for the block (60, 31) on Re λ ≤ 5. |
| 2 | gap | No bound on Re λ for the infinite operator. The note's abscissa +14.41 is for the J = 80 block. |
| 3 | gap | Powers j > 80 and harmonics beyond the center's 121 are not bounded (the note says so; §5). |
| 4 | wording | "the blocks above cut beyond that" (far part): `blocks` and `floquet` did not run on the second solution. |
| 5 | wording | "chosen from the condition numbers": it was chosen after the first runs missed the bar. The bar was kept, which is right. §1. |
| 6 | wording | "0.004 above" the finite-D range reads as a disagreement. It is not (§4): the range is a spread of extrapolations that rises with their order. |
| 7 | wording | "float64's floor" is right, and the exact value of the next eigenvalue, −1.126154891307 ± 3.939185411618 i, is stable to 3e-14 (§3). |

## 1. The option `--tj`

*Is it a similarity?* Yes. `cmd_spectrum` forms Ls′ = D⁻¹ Ls D with D = diag(T^j), j the power of the row or column, on
the truncated matrix itself (`Ls *= d[None, :]; Ls /= d[:, None]`). Then det(zI − Ls′) = det(D⁻¹(zI − Ls)D) = det(zI −
Ls) for every T > 0, so the eigenvalues of the truncated matrix are unchanged and only rounding changes. Nothing else in
the option moves the count: `s = s*d` maps the eigenvectors back, `strip_eigs` and the bar do not read T, and `cond_rho`
only reports. It changes the float64 error because the QR backward error is about ε|Ls′| in norm, and Ls′[i, k] = T^(j_k
− j_i) Ls[i, k] reaches 0.7⁻⁶⁰ = 2e9 below the diagonal (the numbers below are the evidence; I did not test this
mechanism).

*Does the answer depend on 0.7?* No. `float64` (the exact zeros of §3 against the note's CSV) gives the float64 error of
the worst of the five eigenvalues above the line: 1.3e-5 (T = 1) and 3.1e-7 (T = 0.7) at (60, 31), 7.3e-6 and 2.5e-7 at
(40, 21). So the 3e-7 is float64's, and the center's own error (residual 6e-15) is not in it. 0.7 was picked after the
first runs missed the bar, from the condition numbers; the bar 1e-6 was kept. The note's runs at T = 0.65 to 0.8 agree,
and my arithmetic has no T.

## 2. My program

The linearization is re-derived from ∂ₛŶ = cẐ, ∂ₛẐ = 2∂_R(cŶ), c = exp(¼∫Ŷ²) with Ŷ = e^τ Y, Ẑ = e^{2τ} Z, u = R e^{2τ}:
a mode e^{λτ}(h, k) has δc = c·I(Yh), I f = ½∫₀^u f, so (λ + 2T + 1 + ω∂_θ)h = G I(Yh) + c k and (λ + 2T + 2 + ω∂_θ)k =
2∂_u(W I(Yh) + c h), as in §1 of the note. In scaled coefficients the first gives k_j from h_0..h_j and k_0..k_(j−1),
the second gives h_(j+1) from k_j and h_0..h_j. So h_(J+1) = S_J(λ) h_0 for a start h_0 on the odd |μ| ≤ M, S_J a
polynomial matrix in λ. The conditions h_(J+1) = 0 and "an eigenvalue of the block (J, M)" are the same (the block's
k-equation at j = J uses h_(J+1) = 0), with no cut of the intermediate product (the θ form of `spectrum`) and the fields
kept to |μ| ≤ 150 (the note: 215; fc = 215 gives the same (40, 21) pair and mode 0 to 21 digits). So det S_J has
2(J+1)(M+1) zeros, the block's eigenvalues. Its poles lie at Re λ ≤ −1.

Arithmetic: python-flint balls, 320 bits (512 at (80, 31): `det` gives the ball of det S there a relative radius 2.8 at
384 bits and 1.5e-33 at 512). The fields c, W, Z, G come from the center's double-double Y in the same arithmetic.
`check` (exit 0): the recursion from the exact h_0 of modes 0, 1 and 2 reproduces their closed forms to 1e-10 at M = 31
(the cut), and for the second solution at (J, M) = (10, 95) to 4e-23, 4e-26 and 5e-25 (all three, so the equations and
the time change of mode 2 are confirmed); the center satisfies (2j+1+iμω)Y = G to 4.6e-32 for j ≤ 10 in my fields; det
S(λ̄) = conj det S(λ) to 1e-62. Shared with the note: the center, ρ, ω, the self-similar system (I did not re-derive it
from the Einstein–scalar equations), the truncation (powers ≤ J, odd |μ| ≤ M), so I confirm the eigenvalues of the same
matrix and not the infinite operator. Not shared: the arithmetic, the eigenvalue routine, the code and the count. The
Newton step is d log det S/dλ from central differences; the count is (1/2πi)∮ d log det S dλ by Gauss–Legendre on 96
nodes of the upper half boundary, the lower half by the reflection (count = Im ∫ f dλ / π), and the power sums Σλᵢᵏ give
the zeros with no starting values.

## 3. Results (exact arithmetic, the stored center; the ± of the note's table is not used)

| block (J, M) | bits | mode 0 | mode 1 | mode 2 | pair | next eigenvalue |
|---|---|---|---|---|---|---|
| 40, 21 | 320 | +9.44624e-6 | +1.348886e-5 | +1.05786e-7 | 2.206976677789 ± 1.187381915336 i | |
| 60, 31 | 320 | −3.4e-17 | +7.8e-18 | −2e-19 | 2.206976486157476 ± 1.187381881067320 i | −1.126154891307188 ± 3.939185411618 i |
| 60, 45 | 320 | | | | 2.206976486157476 ± 1.187381881067320 i | −1.126154891307177 ± 3.939185411618 i |
| 80, 31 | 512 | | | | 2.206976486157476 ± 1.187381881067320 i | −1.126154891307162 ± 3.939185411618 i |

Mode errors are the distance from 0, 1, 2. The first solution at (40, 21): 3.6e-15, −7.7e-16, 2.9e-17. At (40, 21) the
error is the cut, as the note says, and my values agree with the note's float64 ones with `--tj` to 3e-7. The pair moves
by 1.4e-19 from M = 31 to 45 and by 1.2e-20 from J = 60 to 80 (the note's float64 says 3e-9). The next eigenvalue is
converged in the block: it moves by 3e-14 between sizes. Taking ω as the float64 of its text, as `mode_second.py` does,
moves the (40, 21) zeros by at most 3.2e-16.

*Smaller blocks give more.* On −0.1 ≤ Re λ ≤ 4 (`count --re=4 --prec=320 --fc=150 --gl=8`) the block at (30, 21) has 11
zeros and the one at (34, 21) 7 (7.07 by the quadrature, so a zero lies near the contour). At (40, 21) and (46, 25)
there are 5.00000, the five above. So the cut has to reach power 40 before the count means anything, and the count alone
does not say what a longer block adds. That is what a bound on the tail is for.

*Count.* On −0.1 ≤ Re λ ≤ 5, |Im λ| ≤ ω at (60, 31): **5.00000** (96 nodes; the five zeros above reproduce the contour
integral's power sums k = 0..6 to 2e-5 (`moments`), so there is no sixth; a list with 2.2 for 2.20698 fails it). On 5 ≤
Re λ ≤ 15: **0**, the power sums all below 1e-6, relative radius 1.7e-32. With the note's abscissa +14.41 (I reran
`tail`: the same numbers) no eigenvalue of this block lies right of 15, up to its sampling of 48 values of θ. So the
block has exactly five in Re λ ≥ −0.1. The power sums give 0, 1, 2 and 2.20698 ± 1.18738 i from the integral alone. The
determinant's largest relative ball radius on the contour is 1.8e-23.

*The eigenvector of the pair* (`vector`, (60, 31)): max |h_j| / max |h_0| is 2.7e-2, 6.3e-4, 1.5e-5, 3.6e-7, 8.2e-9,
1.0e-10 at j = 10, 20, 30, 40, 50, 60, and |h_0| at |μ| = 31 is 1e-15 of its peak. A factor 0.04 per ten powers, with no
growth near the cut.

## 4. The pair against the other computations

`limit` (reads `hp/data/second_solution_low_modes.csv` and `solver/inner_pert/data/growth_count.csv`):

| series | values | step |
|---|---|---|
| finite D, polynomial in 1/(D−2) through the k largest D, Im at D = ∞, k = 1..4 | 0.8877, 1.15490, 1.17769, 1.18344 | +0.2672, +0.0228, +0.0058 |
| inner problem, distance of M = 3, 5, 7 from the pair here | 0.2310, 0.0363, 0.0050 | ratios 0.16, 0.14 |

The inner problem is a truncation: M = 3, 5, 7 approach 2.20698 + 1.18738 i by a factor 0.15 each, so M = 7 is 0.005
away (M = 9, by that factor, 0.0007). The finite-D range is no error bar. Each fit uses one point more than the one
before, the increments have one sign, and the pair here is 0.0039 beyond the cubic. The finite-D data (D = 50 to 80, a
row of it "circles only", the D = 80 row an estimate) cannot resolve that. So the all-harmonic value is the better one;
the two do not disagree. The pair's real part 2.206976 lies in 2.201 to 2.214.

## 5. Not covered

*How large can Re λ be.* My count stops at 15. For the J = 80 block the note's numerical abscissa +14.41 (far part, J₀ =
0) bounds every eigenvalue of that block, since Re λ ≤ the numerical abscissa of −D + C(θ) at the worst θ. For the
infinite operator nothing bounds it. *The far part.* The abscissa is +4.51 at J₀ = 20 and −5.63 at 30: the part beyond
power 30 loses norm by itself in the balanced ℓ², but the bound is for the block to J = 80, not the tail. The pair's
eigenvector is 1e-10 of h_0 at j = 60 and the zeros move by 1e-20 from J = 60 to 80, which says the cut is harmless for
this block and bounds nothing beyond it. *What a proof needs:* (1) an enclosure of the center in a norm that holds ∂_u
and ∂_θ, with the center's fixed-point existence (a residual 6e-15 is not an enclosure); (2) a Schur-test bound of the
operator beyond power J and harmonic M from those enclosures, and a bound on Re λ for the whole operator, so the contour
closes; (3) the count by the argument principle on that contour for det S_J in ball arithmetic, with the step between
nodes bounded (Rouché on
|det S|, or Taylor models), not a quadrature as here; the arithmetic cost is met (320 bits, 40 s a determinant); (4) a
Rouché step from the block to the whole operator on the same contour; (5) the Gohberg–Sigal link of the note's Lemma 1
and the multiplicity of each root (small contours). The third solution has no D = ∞ center.

## 6. Planted faults (each exit 1; `--mutate=`)

| `--mutate=` | `check`, first solution (10, 31) | `zeros --expect=0,1,2`, first (30, 21) | `count --claim=3 --re=3`, first (30, 21) |
|---|---|---|---|
| `omega` (ω + 1e-3) | 1: mode 2 off by 7e-2 | 1: 4.6e-4, 2.7e-3, 1.7e-3 | |
| `scale` (G·(1 + 1e-3)) | 1: 7e-2 | 1: 2.2e-4, 4.1e-5, 4.3e-4 | |
| `drop` (no c h) | 1: 18 | 1: 0.81, 0.79, 0.38 | 1: count 1 |
| `rho` (ρ·(1 + 1e-6)) | 1: 4e-5 | 1: 2.5e-6, 1.5e-6, 7.0e-6 | |
| `swap` (μ → −μ of Y_1) | 1: 79 | | 1: count 1 |
| `prec` (24 bits) | 1: det S ball radius 2.8 | | |
| `line` (line at 0.5) | | | 1: count 2 |
| `claim` (claim + 1) | | | 1: count 3, claim 4 |

The unmutated commands exit 0. `moments` with 2.2 for 2.20698 in the list of the count of §3 exits 1 (difference 6.4).

## 7. Commands (from the root; CENTRE is `I361-second-dh370/s2/centre_36_big.json`, FIRST is `I361-modes/center/inf130.json` of the raw-data repository)

    python3 solver/inner_conv/mode_s2_check.py FIRST check --J=10 --M=31 --prec=256 --fc=100
    python3 solver/inner_conv/mode_s2_check.py CENTRE zeros --J=60 --M=31 --prec=320 --fc=150 --start=0.003,1.003,2.003,2.2+1.19i
    python3 solver/inner_conv/mode_s2_check.py CENTRE count --J=60 --M=31 --prec=320 --fc=150 --re=5 --gl=8 --procs=4 --claim=5 --polish=0
    python3 solver/inner_conv/mode_s2_check.py CENTRE zeros --J=80 --M=31 --prec=512 --fc=150 --start=2.20698+1.18739i
    python3 solver/inner_conv/mode_s2_check.py CENTRE det --J=80 --M=31 --prec=512 --fc=150 --lam=2.20698,1.18739
    python3 solver/inner_conv/mode_s2_check.py CENTRE vector --J=60 --M=31 --prec=640 --fc=150 --lam=RE,IM
    python3 solver/inner_conv/mode_s2_check.py limit --pair=2.2069765,1.1873819
    python3 solver/inner_conv/mode_s2_check.py float64 --J=60 --M=31 --exact=-3.4e-17,1.0,2.0,2.206976486157476+1.187381881067320i
