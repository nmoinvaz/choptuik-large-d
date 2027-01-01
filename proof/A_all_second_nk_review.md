# Review of the double-double block of `nk_second.py` (#361, section 8 of A_all_second_nk.md)

Scope: the `--dd` path (the block in double-double, its inverse refined, R = I − A·DF bounded), not the window, far and
Y0 parts, `nk_point.py` or the join. Status words as in [AGENTS.md](../AGENTS.md). Code:
`solver/inner_conv/review_second_dd.py`. The program was changed for findings 1 and 2 after the review; the tables below
are from before.

## Verdict

**No defect that makes the block class too small was found.** An independent DF, built here in ball arithmetic from the
equations of [A_all.md](A_all.md) §2, agrees with the program's R on every column at blocks (30, 21, 20), (45, 21, 20)
and (60, 31, 30) (sampled at the last two), and the program's value is at or above it by at most its rounding part. The
real form, the column norms and the rounding bound hold on paper with the constants below (*proved* by hand, *checked*
by the script at those sizes). `compare` has since been run at the full block too (n = 16464, 43 columns, section 3),
with the same outcome. The second implementation is *numerical evidence*. Three findings, none changes a number of §8.

## Findings

1. **Medium: `check_dd` does not look at the omega column, the gauge row or a μ = 0 column.** It recomputes
   `rng.choice(nrep, 3)` columns of R (seeded 1) and the worst one. At the full block those three are c, Y, c (reps
   4238, 3918, 6255 of 8283), none with ν = 0. A wrong sign of the omega column of DF, and a gauge row 1 for 2, passed
   `block` and `check_dd` at (30, 21, 20) and were seen only by `compare` (section 4). The column of R of omega is in
   the block class, and a wrong DF there gives a wrong class by |A| ≈ 10¹⁴. The code of §8 has neither fault: `compare`
   reads the omega column, the gauge row and ν = 0 columns of all three blocks as right. The fix is in the
   program now; `faults --oldsample` puts the old sample back into the copies, and both faults pass again:
   ```diff
        def sample(s):
   -        rng = np.random.default_rng(1); return [int(x) for x in rng.choice(s.C.nrep, 3, replace=False)]
   +        rng = np.random.default_rng(1); C = s.C; pick = [int(x) for x in rng.choice(C.nrep, 3, replace=False)]
   +        return sorted(set(pick + [0, int(np.where(C.rep_b < 0)[0][0]), C.nrep - 1]))   # Y(0,1), a ν = 0 column, omega
   ```
2. **Info: the two-sum term of R's bound is 16U² where the worst case is 32U²** (section 1, row 2): below 10⁻¹⁵ against
   a rounding part of 2.5×10⁻⁶ and a margin of 0.37. The program has 32 now.
3. **Info: no check shows a rounding constant that is wrong by less than 10³** (section 4): at every size tried the
   bound exceeds the measured error of R by 6×10³ to 1.5×10⁴. This leaves the verdict untouched: the measured error is
   10⁻¹² against a margin of 0.37, and the block class is the leave 0.395322 plus a rounding part of 2.5×10⁻⁶.

## 1. The rounding bound on paper

R = I − A·DF with A = A_h + A_l (float64, |A_l| ≤ U|A_h|), DF = D_h + D_l (normalized, checked), U = 2⁻⁵³, n = 16464.
`Left` splits A_h = X0 + X1 + X_r with β bits over each row's largest entry, and D_h the same by columns: Z0, Z1,
remainder. A part is an integer k·2^(e−β) with |k| ≤ 2^β, so X0Z0, X0Z1, X1Z0 are sums of n integers of size 2^(2β)
times one power of two: exact in any order, FMA or extended accumulation when 2β + ⌈log2 n⌉ ≤ 53. β = (53 − ⌈log2 n⌉)//2
− 1 = 18 and 36 + 14.0 = 50, three bits to spare (for the DF products inner size E.nr = 20402, 36 + 14.3 = 50.3). The
script's `split` checks this against int64 products at n = 16464 (exit 0; `--mutate=beta` takes β 4 larger and exits 1).

| piece | my bound (entrywise, before column sums) | code | |
|---|---|---|---|
| rounded product X_s·part_s, s = 0, 1, r | γ(n+4) \|X_s\|\|part_s\|: n−1 sums, 1 rounding of `r + Zl`, ≤ 3 adds into `lo` | `gam(n + 8) a @ \|z\|` | code larger |
| `lo` accumulation of the two-sum errors e₁, e₂ (the last two_sum is exact) | 4U(\|e₁\| + \|e₂\|) ≤ 32U² (\|X0\| + \|X1\|)\|D_h\| (\|Z_i\| ≤ 2\|D_h\| for a part on a coarse grid) | 16U² (sum of the three parts)\|D_h\| | **code half of mine on X0** |
| A_l D_h | γ(n)\|A_l\|\|D_h\|; A_l D_l ≤ U\|A_l\|\|D_h\| dropped | (gam(n+8) + 2U) wl @ \|D_h\|, once (i0 = 0) | code larger |
| 1 − hi, − lo, − t | ≤ 3U\|R\| entry by entry | 4U colR + 8U Σ\|R real\| | code larger |
| norm of the computed R | hypot arguments U(\|x\| + \|z\|), sum n·U = 1.8×10⁻¹² | INF = 1 + 10⁻⁹ and 8U Σ | code larger |

Real column sums S of the a and b columns bound the complex norm (section 2): for a pair column the norm is at most S,
for a μ = 0 column at most 2S (`Coords.bound`), and S ≤ 2√2 times the norm of R. A·ΔDF is the second source:

| piece | my bound | code | |
|---|---|---|---|
| DF = X·Z, eight products (five exact) | γ(m+8) Σ_s \|X_s\|\|part_s\| ≤ γ(m+8) (max_t \|X_s,it\|)(Σ_t \|part_s,tk\|), m = E.nr | `form[k]` = gm · Xabs[k] ⊗ sc[k] | equal |
| ~10 double-double steps per entry (add, mul by α, β, weights, DF = I − G) | each ≤ 4·2⁻¹⁰⁶ of its operands; measured add 1.4, mul 3.3 (`md`) | EPS_OP·8 = 2⁻⁹⁵ with row maxima of \|g\| and \|entry\| + 1 | code larger by 2⁹ |
| arb → double-double, 700 bits | 2⁻¹⁰⁶ relative, ball radius ≤ 2⁻²⁰⁰ (asserted) | in the same term | equal |
| contraction with A | Σ_i (column sum of \|A\|)_i r_i t_k | `a_abs @ r` (rows of A_h and A_l) | equal |

At (30, 21, 20) the worst column has err 1.08×10⁻⁷: product rounding 8.6×10⁻⁹, the third DF product (X_r part) times |A|
9.9×10⁻⁸. Every constant in the code is at or above mine except row 2 (finding 2). `rounding` (n = 200, β forced to 6,
exact fmpz products) gives measured error / bound 1.6×10⁻² entry by entry (exit 0): the bound holds with 60 times to
spare on positive data.

## 2. The real form

DF commutes with σ: x(j, μ) ↦ conj x(j, −μ), ω ↦ conj ω. F is built from σ-equivariant operations (conj α(j, −μ, ω̄) =
α(j, μ, ω), the same for β, and σ(fg) = σf σg), so F(σx) = σF(x); at σx₀ = x₀ (the centre, asserted) DF σ = σ DF. DF is
complex linear, so V = Fix σ is a real form: x = u + iv with u = (x + σx)/2, v = (x − σx)/(2i) in V, and DF V ⊂ V. In
the basis f_a = e₊ + e₋, f_b = i(e₊ − e₋) (μ > 0), e(j, 0), e_ω the coordinates are x(j, ±μ) = a ± ib, and DF is the
real matrix T of DF|V, acting on complex (a, b) by the same T. The weights are real and equal at ±μ, so they are
diagonal in this basis. A real T is the real form of a complex operator with the same operator norm; the column norms
are exact, with no factor: e₊ = (f_a − i f_b)/2, so with columns t_a, t_b of T,

- x₊ = ½[(t_a,a + t_b,b) + i(t_a,b − t_b,a)] and x₋ = ½[(t_a,a − t_b,b) − i(t_a,b + t_b,a)] at a pair row: the two hypot
  sums of `Coords.norms`; at a μ = 0 or omega row ½|t_a − i t_b|; e₋ swaps the two hypots, so the norms are equal;
- e(j, 0) = f: x± = t_a,a ± i t_a,b, so 2·hypot at pair rows and |t_a,r| at μ = 0 rows (the "twice" of `out[~p]`);
- omega: a real column, a single row; the gauge row Y(0, 1) + Y(0, −1) = 2a is the entry 2.0 in the real column of Y(0,
  1).

`compare` does this without the program's formulas: it builds the complex DF, applies U⁻¹ D U, and finds the largest
imaginary part 4.7×10⁻⁹⁰ (midpoint plus radius); the symmetry DF(x₊) = conj DF(x₋) holds to 0 on the sampled entries;
the norms of e₊ and e₋ of R agree to 0, and the program's v is 0.999999999 of the column norm of A found here
(the INF factor). `--mutate=kappa` (weights of c doubled in the second DF), `omegacol` and `dfentry` each exit 1.

## 3. A second implementation of the block class

`compare` forms DF at `centre48_ns.json` (ρ 1/48, J 131, M 121; the §7 centre, not the full-block `polish` one) with
python-flint at 400 bits, in complex coordinates, from the equations F_Y = Y − A(cB(cY)), F_c = c − 1 − C(Y²c)/4, F_ω =
Y(0,1) + Y(0,−1) and their derivatives in Y, c and ω (own code: Kronecker products with `acb_poly`, own α, β, B′). A is
the program's own refined inverse (A_h + A_l, exact in ball arithmetic); R = I − A·V is formed in `arb_mat` (largest
radius 10⁻⁷⁶) and normed as in section 2.

| block | n | columns | R norm, mine (max) | program's R + err minus mine (max) | min err / \|R − mine\| | program's class | mine |
|---|---|---|---|---|---|---|---|
| (30, 21, 20) | 1334 | all 683 | 1.09e-11 | 1.08e-7 | 6.2e3 | 1.215818621 | 1.215818580 |
| (45, 21, 20) | 1979 | 113 | 1.60e-11 | 1.35e-7 | 6.8e3 | 0.843659717 | 0.843659667 |
| (60, 31, 30) | 3844 | 78 (edges, ν = 0, worst, random) | 1.49e-11 | 7.80e-7 | 1.6e4 | 0.644886161 | 0.644885882 |
| (100, 81, 80), after the review | 16464 | 43 (edges, ν = 0, ω, worst, random) | 1.85e-11 | 2.46e-6 | 7.5e4 | 0.395321526 | 0.395320922 |
| ρ 1/36, (30, 21, 20) | 1334 | 73 | 2.8e-15 | 1.47e-10 | 1.5e4 | 2.423289434 | 2.423289434 |

"Mine" is my R norm plus the program's `leave` (shared); the program's class is its largest column. The program is at
or above mine in every column, by at most its rounding part. At (60, 31, 30) they are §8's 0.6449 and 7.8×10⁻⁷. The full
block was run by a separate agent on x86 with the program after its fixes and at the centre of `polish`: 5600 s, 15.7
GB, largest imaginary part 3.4×10⁻⁹⁰, largest |R − mine| 4.4×10⁻¹². The forecast, written first, had the class to six
digits and the slack (10⁴ to 10⁶) right, and the largest difference (10⁻¹¹ to 10⁻¹⁰) too large.
`chunks` (DD_BLOCK 48, ROWS 200 against 512, 4096): DF agrees to 5×10⁻²⁷ of the column maximum (hi not bit for bit:
the BLAS orders the rounded products by shape); `colR` to 4×10⁻¹².

## 4. Faults (copy of `nk_second.py`, block (30, 21, 20); `faults`)

Each row is one plausible slip. "block" is the exit of the copy's `block` (check_dd and rounding < 0.01); "compare" is
this script's.

| fault | block | check_dd | compare | min err/\|R − mine\| |
|---|---|---|---|---|
| a split part (X_r) dropped | 1 | FAILS 3.6e4 | 1 | 2e-7 |
| gam(n + 8) at n = 1 | 0 | passes | 0 | **45** (6.2e3 without) |
| column sums of A over rows | 0 | passes | 0 | 6.2e3 |
| μ = 0 column counted once in `bound` | 0 | passes | 0 | 3.1e3 |
| μ = 0 column counted once in the norm of R and A | 0 | passes | **1** | 5.5e3 |
| second part of A out of the column sums of \|A\|, or of v (two faults) | 0 | passes | 0 | 6.2e3 |
| DF's error term not contracted with \|A\| | 0 | passes | 0 | 6.2e3 |
| A_l D_h rounding, or the two-sum term, left out; EPS_OP 2⁻¹²⁰ (three faults) | 0 | passes | 0 | 6.2e3 |
| β without the log term (inexact "exact" products) | 0 | passes | 0 | 1.2e4 |
| a wrong DF: 1/2 of the c rows taken as 1/4 | 1 | FAILS | 1 | |
| a wrong DF: (δc)Z left out of the Y rows | 1 | FAILS 1e18 | 1 | |
| gauge row 1 for 2 | **0** | **passes** | 1 | |
| omega column of DF with the wrong sign | **0** | **passes** | 1 | |
| the last two, with the sampler fix of finding 1 | 1 | FAILS 5.9e8, 1.1e9 | 1 | |

Shown by the program: the split part and both wrong DFs. Shown by nothing it prints: ten faults in rounding constants
(some rows above hold several) and two in DF (gauge row, omega column). The ten are harmless: they change err by at most
10³ while the measured error is 10⁻¹² against a margin of 0.37, so a constant matters only when wrong by about 10¹¹.
With the fix of finding 1 the unfixed copy still passes (`block`, exit 0) and the two DF faults fail `check_dd`.
`compare` fires on the two DF faults and on `mu0_norm`. The `beta_nolog` slip is silent (the cause was not looked into);
nothing at run time asserts 2β + ⌈log2 n⌉ ≤ 53, which holds at n = 16464 (section 1).

## 5. What the claim rests on after this review

On IEEE binary64 with round to nearest and no flush to zero; on a BLAS that forms each entry of a float64 product as a
sum of products in some order (any order, FMA or wider accumulation are fine for the exact products, since every partial
sum is a multiple of a power of two below 2⁵³; γ(n+8) covers the rounded ones for any summation tree), and not Strassen
or a reduced-precision kernel; OpenBLAS 0.3.34 (numpy 2.5, here) and Accelerate are classical; threads that split the
inner dimension only change the tree. On python-flint/FLINT (arb balls at 700 bits for α, β, ρ and the centre's
products; the `acb_poly` convolutions and the radii assertion) and on multidouble's `two_sum`, `two_prod` (exact, tested
on 3000 pairs), `dd_add` (≤ 1.4·2⁻¹⁰⁶ of the operands) and `dd_matvec` (2.6×10⁻³² of the absolute sum), through `md`.
Not checked here: the window, far and Y0 parts, `nk_point.py`, `nk_fixed.py`, `nk_cert.py`. The review adds to §8: DF is
the derivative of A_all.md §2 (second implementation); the real form and the rounding bound hold as in sections 1 and 2.
