# Review of three changes behind the second solution's box runs (#361, P10 and P12)

Reviewed: `nk_point.py` at `1b30b671c` against `b58842676` (rows left out, `c0550ab92`; moduli in real numbers,
`40933f462`), the bound of the second derivative of `1dde7ce1c`, and `nk_box_join_curv.py` (`b1c6f0733`) with
[A_all_second_box.md](A_all_second_box.md). Not reviewed: the method ([A_all.md](A_all.md)). My code is
`solver/inner_conv/box_code_review.py`; `selftest` runs every check below and its mutation. Numbers are from the logs
of raw folder `I361-box-code-review-sprite` (`selftest.log`, `diffs.log`).

## 1. Verdict

**The 27 runs may go on.** I found no wrong bound in A, B or C. The findings, ranked:

| # | rank | where | what |
|---|---|---|---|
| 1 | gap in the argument | `nk_box.py poly`, Lemma 2 of A_all.md | X′ must commute with the reflection to the bit; no line checks it (point 9) |
| 2 | gap in the argument | A_all.md §4, "Second derivative" | two lines of proof; the recursion for E and c and the slots are missing (point 4) |
| 3 | gap in the argument | `nk_box_join_curv.py` | `--source=FILE` is not pinned; `nk_cert.py` and `conv.py` are not in the tag (point 7) |
| 4 | wording | `c0550ab92`, `nk_point_rows_check.py` | "every bit" is wrong for one entry of `weighted` (the w column), and the check fails against `b58842676` at D = ∞ (point 3); "only B lowers a power" is half of the proof (point 1) |
| 5 | wording | A_all_second_box.md §7 | the planted box of the row for `nk_box_join_curv.py` is in no committed script (point 8) |
| 6 | wording | A_all.md §3 and §4 | C_note 1.001e12 is below S″ 1.8e12; both are bounds (point 6) |

Findings 1 and 3 cost one command each, no new samples; no finding changes a number of a run. Diffs are in `REPORT.md`
of that raw folder. Not done: `nk_curvature_check.py` (it needs a raw state I do not have), a run at D = 20002, a real
X′ (`reflect` runs on random matrices).

## 2. A: rows left out, moduli in real numbers

**Point 1.** *Claim:* for a piece of columns from power j0, every array of the chain is zero below row lo = max(j0 − 1,
0). *Proof.* `unit` fills rows ≥ j0. `mul`, the factors H and a, and the fields (powers ≥ 0) keep or raise a row, `I`
and `propagate` raise it by one, and B alone lowers it, by one. In `rest`, B acts on `unit` (so S_Z is in rows ≥ j0 −
1) and on mul(Y, dc) with dc in rows ≥ lo + 1. So dZ is in rows ≥ j0 − 1, and so are Z1·dZ, R1·d, the next d (the first
is in rows ≥ j0, the next reach j0 − 1 through Z1·dZ) and P. The w column has j0 = None, so lo = 0 (line 115). With
`--cut`, `propagate` takes dc[m] from cd[m − 1] and a sum over l ≥ 1, dc is zero in rows ≤ lo, and the divisor m + lo
is the true power. `box_code_review.py rows` forms every array on whole arrays and takes the lowest nonzero row, minus
(j0 − 1): 0 for `unit`, B, `mul` and the result, 1 for I and `propagate`, at e = 0, e = 1e-4 and `--cut=9 --chain=1`.
`--mutate=low` (bound j0) finds 18 arrays below; it exits 1.

**Point 2.** `gamma` counts the products of one entry's sum, and rows left out only remove terms, so the count is an
upper bound. The chain in real numbers is the old one with imaginary parts that were exactly 0: same operations, same
bits (point 3). Its own rounding is not in the count, it is under the 4 of 4(k + 4) and the 1.01: against the chain in
80-bit numbers (`moduli`, x86 only) it is off by 2.0e-15 relative, against the 1 % of the 1.01; `--mutate=round` exits
1. numpy's matmul needs no extra: any order, with or without fused multiply-add, is within γ_n of the sum of the
moduli. `nk_point_errv_check.py --chunk=2`: the true error of V against 128-bit balls is 3.5e-4 of γ·weighted;
`--mutate=tight` exits 1.

**Point 3.** `nk_point_rows_check.py` against whole arrays: every bit equal at D = ∞, D = 20002 and `--cut=9`;
`--mutate=low` exits 1. Against `b58842676` it is equal at J 14, M 9, e = 1/10000 and **fails at D = ∞, J 14, M 9**
(`moduli_random`, 2e-16). My `compare`: V, steps and remainder are equal, and every column of `weighted` but w's. One
column is a gemv in numpy, and gemv rounds differently in real and in complex numbers (a 7 × 60 × 60 by 60 × 1 matmul:
42194 of 84000 entries differ; with 12 columns none). The runs do not use that entry (zw takes errV[−1] only with
`--cut --chain=1`). So "keep every bit" is wrong for it; no bound moves.

## 3. B: the smaller bound of the second derivative

**Point 4, proof.** Write each field as the sum of its multilinear parts in y = (δY, δω), each part a map that takes a
different argument in each slot, not the homogeneous polynomial. *Claim:* the part of degree k of X′K(x₀ + y) is a sum
of such maps whose norms add up to at most s_k, the coefficient of S(t) = |X′A| k(t) G(t) that `grow` builds. *Proof.*
P = (Y² + e u Z²)/2 and uE(P − E) are products, ‖fg‖ ≤ ‖f‖‖g‖, ‖u‖ = ρ, ‖H‖ ≤ 1, so E_k is H times a sum of products of
lower parts, plus L E_k with L the linearization at E₀, ‖L‖ ≤ q < 1 (asserted): E_k = Σ Lⁿ(…) and the norms add. c = c₀
exp(IδE), ‖I‖ ≤ ρ/2, has parts c₀ (IδE)ⁿ/n! of norm at most the coefficients of exp(ρd/2). W = cY, G = cZ are products.
B(ω + δω) = Σ Bₙ δωⁿ with ‖Bₙf‖ ≤ ω⁻ⁿ‖Bf‖, since |iμ/(a + iμω)| ≤ 1/ω for a ≥ 0 (A the same). Each step replaces (P −
E) by (P + E) and ‖B‖ by 1/ρ, so it is a majorant, and S(t) = S(t, t) of the two variables sums their classes. ∎ D² of
the part of degree k at |y| ≤ r is a sum of k(k − 1) placements of h and k in the slots: at most k(k − 1)s_k
r^(k−2)|h||k|, and k(k − 1)r^(k−2)(t − r)² ≤ 2tᵏ is the j = 2 term of (r + (t − r))ᵏ. So S″(r) ≤ 2(S(t) − S(0) −
tS′(0))/(t − r)². *Upper against lower:* any series with no negative coefficient obeys the inequality, and the program
takes S(0) and S′(0) from the same n as `grow` (upper values of the fields), 1e-12 low; the series of a sample's
enlarged norms (n, e + de, ω − w₁) dominates that of every e′ and center in its gap coefficient by coefficient. *Same
series:* `series` finds slope / s₁ = 1 − 1e-12 and `grow` above my series at t = 0.02 to 2 by 6.6e-8 to 1.6e-6.

**Point 5, my series.** `series`: python-flint balls (200 bits), Picard steps on series in t, written from the
equations and not from `grow`, with my own fields at the center of `centre_36_m131.json` (|Y| 19.856, |c| 1.6998, |Z|
182.75, |G| 187.31, |E| 120.69, ω 4.199926), |X′A| = 1.249e9, r = 2.23e-16:

| e | S″(r), my series | `Point.curvature` | ratio | Cauchy's estimate |
|---|---|---|---|---|
| 0 | 1.8204e12 | 1.8395e12 | 1.0105 | 1.1985e13 |
| 1e-4 | 1.8784e12 | 1.8992e12 | 1.0111 | 1.2751e13 |

The program is above mine, as it must be; its Cauchy value is the 1.20e13 of A_all.md §3, so my norms are its norms.
**Point 6, second differences.** `diffs`: K by FFT convolutions of my own, second differences at x₀ + y (|y| 1e-16,
0.05, 0.2), random h, k and every pair of single modes (j < 2, |μ| ≤ 5, ω), X′ = 1 (|X′A| = 0.2316). The largest is
4.72 against 341 (72 times, e = 0; 75 at e = 1e-4; 180 and 218 at |y| = 0.2). Per class the series' own bound is 4.5
(ω, ω), 23 (Y, ω) and 52 (Y, Y) times it; with positive coefficients and ω = 0.5 (no cancellation) 11.5, 7.0 and 5.4.
Never below; `--mutate=low` and `--mutate=class` exit 1. C_note of A_all.md §3 (1.001e12) is below S″: it takes the
separate variables (the largest class, 8.0e11 here), S(t, t) their sum. Room, not an error. C is not binding at Z =
0.94: the join needs (1 − Z)² > 2CR, so C could be 8 times larger.

## 4. C: the join

**Point 7.** `nodes` compares the syntax trees of `nk_point.py` at the two commits: 64 definitions equal,
`Point.curvature` changed, `slope` added (`--a=b58842676` exits 1). The wrapper puts those two in the namespace and
nothing else. The tag hashes nk_box.py, nk_point.py, nk_fixed.py, poly.json (the center), X.npy (the inverse), the box
and the options, so samples of other code or another center are refused (planted wrong tag: exit 1). Not covered:
`nk_cert.py` (U = 2⁻⁵³, in every γ), `conv.py`, and `--source=FILE`, whose sha256 is only printed. The theorem rests on
the commit's code, so this is a hole in the bookkeeping: another `nk_cert.py` makes samples with the same tag.

**Point 8.** `plant` writes 27 samples with the numbers of the note's §4 and my norms: Z 0.774; Cauchy's C 1.317e13 and
the new 1.962e12 both close; the majorant's second difference is 0.991 of C. Faults: a near column 1.0 gives Z = 1.089,
exit 1; norms ×10 give C = ∞, exit 1; a wrong tag, exit 1; `--mutate=curv` (C/2) gives 1.98, exit 1. The wrapper's
check is a necessary condition of C ≥ S″(0); at r = 2e-16 that is C ≥ S″(r).

**Point 9.** For each e: Lemma 2 with x₀ = x̄(e), X′ = X′(e).

| hypothesis | line |
|---|---|
| x̄(e) real, finite | `nk_box.py` 101–104 (`p.real`); J ≤ J_c, M ≤ M_c asserted nowhere (the command has them) |
| \|X′F\| ≤ R on the box | `nk_point.py` 331; `nk_box.py` 142 (tF), 161–167 (`between`) |
| Z over near, w, j > J + 1, \|μ\| > M₂ | `nk_point.py` 349, 353–354, 356, 363; `nk_box.py` 142, 167 |
| columns μ < 0 equal those μ > 0 | **no line**: X′ must commute with the reflection (`poly`, line 90) |
| C on the ball, every e | `nk_box.py` 126–128, 143 (n of the gap), 170 (max over samples) |
| closing inequalities, r | `nk_box.py` 169, 171 |
| analytic in the ellipse; nodes; samples agree | `nk_box.py` 120, 150–156, 42, 160 (N, i, tag) |

Lemma 2's proof does not use the reflection, but the near columns are bounded for μ > 0 only. `np.tensordot` forms X′'s
coefficients from inverses that are symmetric to the bit. `reflect` (K = 9, n + 1 = 1933 and 2003): 0 of 3.4e7 entries
differ on this OpenBLAS; `--mutate=asym` exits 1. Another BLAS may differ in a last bit: one ulp of every entry is at
most 2·|X′|·1.1e-16·(2 + Op) = 7e-3 in Z, against a margin of 0.03. `xsym DIR J M` checks a run.

## 5. D: the settings

**Point 10.** `--xsum=small`: |T_k| ≤ 1, T₀ = 1 give (K + 2)u|X_k| per term in the order of the sum and u|X₀|; what is
left out, the rounding of the float X′, is in τ (`nk_box.py` 53–58, 142; `nk_box_xsum_check.py`: error 3.3e-6, bound
2.3e-5; `--mutate=tight` exits 1). `--errv=weighted`: the monotone-chain lemma (A_all_second_box.md §2) lets the chain
with the most steps of any piece bound every column's own. Left out and bounded elsewhere: the rounding of a, b, h and
the fields (errf's 1e-13, `mt.err`), the iteration's end (`mt.rem · back`), and the w column (zw on γ·Op, line 354).
`--M2=161`: columns with |μ| > M₂ are not in V; `wide` (`nk_point.py` 363, `land`, `beyond`) bounds them by e^(−σs), s
≥ M₂ + 2 − M (A_all.md §6). `--M2=55` is for `inverse` only: any X′ is allowed, the bounds are those of the final X′.
The 9 points in e fix the degree 8 of x̄ and X′ and add no error: R and Z between the 27 samples come from `between`
(`nk_box.py` 161–166), Ehlich–Zeller's 1/cos(πd/2N) and ε = 2Bϱ⁻ᵈ/(ϱ − 1) with B of the middle sample's ellipses; the
far columns from norms raised halfway to the neighbors; H's freeze above N from τ.
