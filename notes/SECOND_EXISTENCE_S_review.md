# SECOND_EXISTENCE_S_review: a second program for the sweep of S, and where its rounding margin comes from (#1326)

Branch wip/i1326-srev, from origin/main at 9d7c33639. Program: `solver/rt/s_review.py` (ball arithmetic with
python-flint 0.9.0, double-double with multidouble 7.2.0, and float64), with none of the code of the sweep in
`cone_matrix.py`. Logs, commands, the forecast and the outputs: the raw-data repository, folder `I1326-srev-dh370`.
Times are UTC, read from `date -u`; started 2027-01-01 21:07. The note under review is
[SECOND_EXISTENCE_D4_matrix.md](SECOND_EXISTENCE_D4_matrix.md) (its raw folder `I1326-exmat-dh610`); the proof it serves
is [SECOND_EXISTENCE_PROOF_STEPS.md](SECOND_EXISTENCE_PROOF_STEPS.md), sections 6 and 8, and `proof/EXISTENCE_CONE.md`,
section 4.

The group maps are the first set (r1, 4 nodes) of the sweep on dh610, 560 files, 5.1 GB. The SHA-256 of the 280 `.npz`
files equals the list of that run (`groups_npz_sha256.txt`, no difference), and the checksum over all 560 files is
`eb0e8da61e58a5c0` on both machines. The final set (r5, 8 nodes) was not used.

## 1. Verdict

Nothing in the sweep was found wrong. My program gives the same S_c as theirs, to the rounding of their float64, at
three groups: c = 253 (the largest S_c), c = 13 (the smallest) and c = 145 (the end of a window file). Balls were used
at the reduced size only (nc 150, k₁ 100, n = 302; every one of the 280 b and the three c). At full size (nc 550, k₁
400, n = 1102) my check is float64 for all b and the three c, and double-double for c = 13 (all b) and for c = 145 and
253 on the five b of section 3.3. A ball run at full size did not fit the machine (section 3.2).

| step | verdict |
|---|---|
| S1 the derivation of K(c, b) and of the bordered inverse | agrees with the code |
| S2 the norm (sup on E_η_a → ℓ¹_η\*) | the code's norm is not my hand norm; it is the one the proof needs; the wording of the proof steps, section 8, does not say it |
| S3 the x block only | the T row of the inverse and the ψ column are in no S_c (section 3.1) |
| S4 Λ^hi and 1/(1 − ε^hi) | not in `cmd_close`; the proof's bound has them (section 3.1) |
| S5 the sum at the pilot size | exact (ball) S_c within 1.7×10⁻⁸ of their float64 S_c; every (c, b) within 2.4×10⁻⁷ |
| S6 the sum at full size | my float64 within 1.7×10⁻⁸ of theirs at the three c; double-double at c = 13 within 1.4×10⁻⁹ |
| S7 the rounding margin | 0.4 of S (c = 253 at the pilot), 1.4 of S at full size: larger than the float error by 10⁵ to 2×10⁷; about 64 bits make it 10⁻³ of S (section 4) |
| S8 the double-double bound | held on one product, error at 0.50 of the bound (section 5) |
| planted errors | one norm weight: exit 1; one group left out: exit 1 (section 6) |
| the error of the stored maps against the exact maps (Δ) | not checked; shared input |

Status: *numerical evidence* for the equality of the sums (the pilot balls enclose the sum of the stored maps, not the
true operator); *certified* only for the pilot-size ball values, trusting python-flint's balls and the shared inputs of
section 2.3. It is not a certificate of S at full size.

## 2. What has to be shown (written before reading the code)

From `SECOND_EXISTENCE_PROOF_STEPS.md` 6 and 8, written at 21:10 in `hand.md` of the raw folder. The closing test is
4 S² K₂ ε ≤ 1 with S ≥ ‖DF(z̄)⁻¹‖, on X^G × ℝ with X = ℓ¹ on the Chebyshev coefficients, weights e^(m η\*), η\* = 0.215.
Eliminating the unknowns of a group gives, with U(c, b) the linearized flow from group b to group c,

```
K(c, 0) = U(c, 0) A_xx
K(c, b) = U(c, 0) A_xx J U(G, b) − [1 ≤ b ≤ c] U(c, b)         (b ≥ 1)
```

and A_xx is the x block of the inverse of the bordered matrix [[J U(G, 0) − I, v], [ψ, 0]].

| | what has to hold |
|---|---|
| H1 | S bounds max over c of Σ_b ‖K(c, b)‖ in the norm of the proof, built from the true U |
| H2 | the T row and the ψ column are part of ‖DF⁻¹‖ |
| H3 | the difference between the stored maps and the true ones (Δ) and the part above n_c are bounded separately |
| H4 | the rounding of the sweep is bounded, in the direction of an upper bound |

I expected these differences before reading the code: the T row or the ψ column missing (0.3 then), Δ and the outside
part not in S (certain), the rounding one of three parts only, and the weights of the norm unclear.

## 3. Step by step

### 3.1 Comparison with the code

Read after the above: `cone_matrix.py` (`sweep_b`, `margin`, `cmd_ssum`, `cmd_close`) and the S block of
`cone_linear.py`.

- K(c, b) is formed as in section 2. Agrees.
- The code's S_c is Σ_b Σ_j km_j Σ_i |K(c, b)_ij|, with km = [1, 1 + e^(−2 η\* m)] for a coefficient m. That is a sum
  over the input columns, weighted, of the ℓ¹ column sums: the norm from the right sides, bounded on E_η_a, to ℓ¹_η\*.
  My hand norm was ℓ¹ → ℓ¹ (a maximum over columns), which is smaller. The code's norm is the one Hernanz (45) to (47)
  uses. The proof steps, section 8, write "F: X^G × ℝ → X^G × ℝ", which does not say it.
- `A[:-1, :-1]` is used, so the T row and the ψ column of the inverse are in no S_c. `cmd_close` takes S = max_c S_c.
- The proof's bound is ‖𝒮‖ ≤ max_c (Λ^lo_c + Λ^hi_c) / (1 − ε^hi). The code has Λ^lo only. Neither Λ^hi, ε^hi nor the T
  row is named in the "What is not covered" list of the matrix note.
- The margin is first order in u: γ(n) with n = 551 and 2500 u terms, with no second-order terms and no directed
  rounding.

These are not faults of the sums: they belong to the test as a whole. They are in section 7.

### 3.2 My program and its sizes

`s_review.py` takes the stored group maps, rescales them to η\* coordinates, forms the chains, the bordered inverse and
K(c, b) from section 2, and sums with the weights. Backends: `F64`, `DD` (double-double, with the weighted sum returned
as hi and lo) and `ARB` (balls at 400 bits; 200 bits was too few: the chain of absolute values grows by about 2²¹⁹ and
the radii passed the values).

| size | nc | k₁ | n | used for | time |
|---|---|---|---|---|---|
| pilot | 150 | 100 | 302 | balls, float64, double-double; every b; c = 13, 145, 253 | 6444 s (balls, 2 procs), 2686 s (dd) |
| full | 550 | 400 | 1102 | float64 all b, three c (1866 s); dd c = 13 all b (4035 s); dd c = 145, 253 at five b | see 3.3 |

The pilot maps come from their `cone_matrix.py group` on the same orbit, 280 groups at 4 to 10 s each. A ball run at
full size: the chain step would take about 18 s and the 280 ball matrices P(G, b) would need about 18 GB, above the 8 GB
of this task. That is the reason for the split.

The three groups were fixed at 21:36 from the pilot table, before my runs, and not changed: the largest S_c (c = 253),
the smallest (c = 13, at both sizes) and 145, the last group of the first window file. The contributions at full size
are spread over all b: 246 of the 280 b carry 90% of S_253, and the largest single b (near c − 1) carries 0.6%. So no
few b represent the sum; the double-double check at c = 145 and 253 is a sample of b, not the sum.

### 3.3 Results

Pilot, relative error against the ball value (the exact sum of the stored maps; ball radius over S in the last column):

| c | S exact | their float64 | mine float64 | mine double-double | ball radius / S |
|---|---|---|---|---|---|
| 13 | 142005.644546912 | −1.03×10⁻⁹ | −1.19×10⁻⁹ | < 10⁻¹⁶ | 6.3×10⁻⁶⁰ |
| 145 | 345054.743775048 | +1.23×10⁻⁹ | +4.4×10⁻¹¹ | < 10⁻¹⁶ | 1.5×10⁻⁵⁷ |
| 253 | 511921.163697777 | +1.70×10⁻⁸ | +6.5×10⁻¹⁰ | < 10⁻¹⁶ | 2.2×10⁻⁵⁶ |

The error of "their float64" is the error of the sum of the exact maps, read from `S.csv` of their pilot sweep. The
per-(c, b) comparison `cmp` passes at 10⁻⁶ for the balls (worst 2.36×10⁻⁷, group-by-group) and for my float64 (worst
2.23×10⁻⁷). My criterion (ii) of 10⁻⁹ between the two float64 programs was not met: their float64 error at c = 253 is
1.7×10⁻⁸, and it is theirs, not mine (the ball value is in between). Two float64 programs of the same definition
disagree by that much, which is the rounding the margin has to cover.

Where their error comes from, at the pilot size, with their inverse A read from `A.npy` into my sweep (`--afile`):

| c | my float64 with my A, against theirs | my float64 with their A, against theirs |
|---|---|---|
| 13 | −3.2×10⁻¹⁰ | +1.8×10⁻¹² |
| 145 | −1.3×10⁻⁹ | −5.2×10⁻¹⁰ |
| 253 | −1.6×10⁻⁸ | −1.8×10⁻⁸ |

So at c = 13 their float64 error is that of A (their A differs from the exact one by a relative Frobenius norm of
1.9×10⁻⁹, after the scaling), and at c = 253 it is that of the sweep itself, with cancellation between terms of far
larger size (section 4).

Full size (r1), sum over all 280 b:

| c | their S_float | mine float64 | mine float64 / theirs − 1 | their margin | margin / S |
|---|---|---|---|---|---|
| 13 | 150223.4718 | 150223.471974 | +1.16×10⁻⁹ | 27.1536 | 1.81×10⁻⁴ |
| 145 | 353458.9615 | 353458.961249 | −7.09×10⁻¹⁰ | 35252.5 | 0.0997 |
| 253 | 519876.6054 | 519876.596370 | −1.74×10⁻⁸ | 737545 | 1.419 |

My double-double sum at c = 13, all 280 b, is 150223.472011833. Against it, my float64 is off by −2.53×10⁻¹⁰ (per b: a
median of 2.6×10⁻¹⁰ and a maximum of 3.9×10⁻¹⁰, the same sign for every b, which is the error of A, not a random
walk) and their float64 by −1.41×10⁻⁹, which is 2.1×10⁻⁴ in S. Their margin at c = 13 is 27.15: 1.3×10⁵ times that
error.

Full size, double-double against my float64 on five b (contribution of column b to S_c; `ev/dd550_sel_vs_f64.txt`):

| c | b = 0 | b = 50 | b = 100 | b = 200 | b = 252 |
|---|---|---|---|---|---|
| 13 | −2.73×10⁻¹⁰ | −3.08×10⁻¹⁰ | −2.58×10⁻¹⁰ | −2.57×10⁻¹⁰ | −2.57×10⁻¹⁰ |
| 145 | −2.55×10⁻¹⁰ | −1.23×10⁻¹⁰ | −6.95×10⁻¹¹ | +7.67×10⁻¹¹ | −5.97×10⁻¹¹ |
| 253 | −9.87×10⁻¹⁰ | −1.77×10⁻⁸ | −2.15×10⁻⁹ | −4.14×10⁻¹⁰ | −3.69×10⁻¹⁰ |

These are relative errors of my float64 contributions. At c = 13 they are the same for every b (the error of A). At c =
145 and 253 they change sign and size with b, as rounding does: at c = 253, b = 50 the float64 contribution is off by
1.8×10⁻⁸, as large as the whole error of their S_253. The five b are a sample (1 in 56), so this table does not give S
at c = 145 or 253 in double-double. Times: 1718 s for the inverse, 3027 s for the left factors, then b = 0 to 252 in
6211 s in total (one process).

## 4. Where the large margin comes from

The margin of their code is first order: margin ≈ 1.3×10⁶ u Q_c, with Q_c the sum over the same terms as S_c but with
the absolute value of every factor (`cone_matrix.margin`; I split it term by term in `s_review.py mparts`, which
reproduces their margin at the three c). For the pilot:

| c | S_c | Q_c / S_c | largest term over S_c | margin / S_c | margin / (u Q_c) |
|---|---|---|---|---|---|
| 13 | 1.4201×10⁵ | 3.64×10⁵ | 5.19×10⁻⁵ (right chain) | 5.24×10⁻⁵ | 1.30×10⁶ |
| 145 | 3.4505×10⁵ | 1.95×10⁸ | 2.77×10⁻² (right chain) | 2.80×10⁻² | 1.30×10⁶ |
| 253 | 5.1192×10⁵ | 2.75×10⁹ | 0.391 (right chain) | 0.395 | 1.30×10⁶ |

Here u = 2⁻⁵³ and the right chain is a₁ Dv of their code (A J P(G, b) in my notation). The margin is three factors:

| factor | value | from |
|---|---|---|
| the cancellation Q_c / S_c | 3.6×10⁵ (c = 13) to 2.75×10⁹ (c = 253) | the sweep: the absolute-value products are far larger than the signed sum |
| the constant of the bound | 1.3×10⁶ (pilot) = 280 × 302 × 15; at full size 280 × 1102 × 15 = 4.6×10⁶ | G n times a fixed count of operations, a worst case over all orderings |
| u | 1.1×10⁻¹⁶ | float64 |

Their margin / S at the pilot against full size, at c = 13, 145, 253: 5.24×10⁻⁵ → 1.81×10⁻⁴, 0.028 → 0.0997, 0.395 →
1.419. The ratios 3.45, 3.56 and 3.59 are the ratio of the sizes n, 1102 / 302 = 3.65. So the size enters once, through
γ(n) (a linear factor), and not through more cancellation.

So the answer to "where does the large margin come from":

1. The cancellation is the largest factor (up to 2.75×10⁹): the bound is taken over absolute values, and the signed sums
   at c = 253 are 10⁹ times smaller than the terms.
2. The bound used is the second: a worst-case propagation of 1.3×10⁶ roundings of size u, against an actual error that
   is random. Their float64 sum is off by 5×10⁻² (c = 253: 1.7×10⁻⁸ against u Q_c / S_c = 3.05×10⁻⁷) of u Q_c, while the
   bound is 1.3×10⁶ of it. Margin over the actual float64 error: 5.1×10⁴ at c = 13, 2.3×10⁷ at c = 145 and 253.
3. The size of the matrices is the smallest: a factor 3.65 from γ(n).

### 4.1 What precision is enough

The margin is linear in u. At full size the margin is 1.419 S at c = 253, the worst. For a margin of 10⁻³ S:

```
u ≤ 2⁻⁵³ × 10⁻³ / 1.419 = 7.8×10⁻²⁰ = 2⁻⁶³·⁵
```

So 64 bits of mantissa with their bound (their formula, u replaced). Any double-double (2⁻¹⁰⁶) gives a margin of 2×10⁻²⁰
S (c = 13) to 1.6×10⁻¹⁶ S (c = 253) at full size with the same formula. The proved double-double bound (|computed −
exact| ≤ 2⁻¹⁰⁶ |sum| + 2⁻¹⁴³ Σ|x y| per entry, for blocks of at most 127 columns) does not carry the factor n, so it is
smaller still; the weaker factor 2⁻⁵³ on Q_c is the upper bound I use.

The margin is therefore not a cost of the problem: it is the cost of summing 280 × 1102 terms at 53 bits with a
worst-case bound. In double-double the margin is negligible.

## 5. The double-double bound, checked once

`s_review.py ddcheck` takes one product of the pilot at c = 253, b = 0: P(c, 0)[:, idx] = U_{c−1} P(c−1, 0)[:, idx], 302
× 302 times 302 × 202, forms it in exact arithmetic (3000-bit balls) and against `dd_matmul` in blocks of at most 127
columns, with the bound 2⁻¹⁰⁶ |sum| + 2⁻¹⁴³ M (1 + 2⁻⁴¹), M = |A_hi| |B_hi| in float64.

| quantity | value |
|---|---|
| largest error / bound | 0.498 |
| largest relative error of an entry | 6.1×10⁻³³ |
| control `--mutate=dropsum` (the second term dropped) | exit 1, ratio 5.8×10¹⁰ |
| control `--mutate=ddperturb` (lo perturbed by 2⁻⁹⁵ of hi) | exit 1, ratio 2.0×10³ |

The forecast (1 to 10% of the bound) was wrong: 50% of the bound, so the bound is tight for this product. The check is
of the library's rounding on one product; it is not a proof of my sums. The status sentence allowed for the library: the
rounding error of each entry is bounded by a theorem checked in Lean, for a model of the algorithm that was compared
with the code by reading and by tests. The Lean definitions are taken to be the Rust code; loops, transposes and
padding, the equality of the SIMD lanes with the scalar code, the absence of under- and overflow, and the compiler and
the CPU are not checked by me.

## 6. Planted errors

Run on the pilot, float64, b ∈ {0, 1, 50, 99, 100, 101, 150, 200}, tolerance 10⁻⁶ per (c, b) against their table
(`ev/controls.txt`):

| control | change of S_c over the 8 b (c = 13, 145, 253) | worst (c, b) | exit |
|---|---|---|---|
| `--mutate=weight`: km₀ = 2 instead of 1 | +9.4×10⁻², +1.75×10⁻¹, +2.67×10⁻¹ | 2.82×10⁻¹ | 1 |
| `--mutate=dropgroup`: U₁₀₀ replaced by the identity in every chain | +1.96×10⁻², +3.41×10⁻², +1.88×10⁻² | 3.73×10⁻² | 1 |

The clean runs exit 0 (ball: worst 2.36×10⁻⁷; float64: 2.23×10⁻⁷). The forecast was that both change S_c by more than
10⁻⁴ (right) and the weight error by under 5% (wrong: +27% of the sum over those b at c = 253).

## 7. What is confirmed by a second program, and what is not

Confirmed by a second program with none of the same code:

- L (the Lipschitz constant of the flow's derivative on 280 groups), by `SECOND_EXISTENCE_L_review.md`, at the four
  groups 261, 260, 135 and 146 (not at the other 276).
- The sweep of S from the stored maps, by this note, at the three groups c = 13, 145 and 253 (balls at the pilot size;
  float64 and double-double at full size, section 3.3).

Not confirmed by a second program: ε; K₂ with c_D, c_conv, b and X₂; δ; the profile of 1/χ; the error Δ of the stored
group maps against the exact flow; the T row, the ψ column, Λ^hi and 1/(1 − ε^hi) of the proof's bound for S, which are
not in the sum (section 3.1). The sum itself is confirmed for three of 280 values of c.

## 8. Shared with their code

- The group maps U_a, at the pilot size made by their `cone_matrix.py group`, at full size read from their r1 set.
- The end vectors v_c and ψ (`tangent_class`, `end_vectors`).
- The weights (`cone_matrix.weights`: the scaling, J, km). My program re-derives their use, not their values.

My sweep and theirs do not share the chain, the bordered inverse, the block sums or the margin formula (I re-derived
the margin terms from their code and reproduce their margin).

## 9. Not covered

- The error Δ between the stored maps and the exact flow, and the part of the image above n_c.
- The T row, the ψ column, Λ^hi and ε^hi of the proof's bound (section 3.1).
- A ball run at full size, and double-double for every b at c = 145 and 253.
- The other 277 values of c.
- The final set (r5, 8 nodes).
- Their inverse A as a float64 matrix with its own error (its residual is in Z1, not in S).

## 10. Forecast, scored

Written 21:13 (`forecast.md` in the raw folder), before any run.

| # | forecast | outcome |
|---|---|---|
| 1 | norm sup → ℓ¹_η\*, 0.95; T row and ψ column not in S, 0.7; Δ not in S | all three found (and Λ^hi, ε^hi, not forecast) |
| 2 | S pilot / S full 0.8 | 0.985 (c = 253) |
| 3 | float64 error of S against the exact sum 10⁻¹¹ | 10⁻⁹ to 1.7×10⁻⁸ (theirs), wrong by 2 to 3 orders |
| 4 | margin over the float64 error at least 10⁶, 0.8 | 2.3×10⁷ at c = 145 and 253, 5×10⁴ at c = 13 |
| 5 | Q_c / S_c at c = 253, 10⁹ to 10¹⁴ | 2.75×10⁹ |
| 6 | margin / (u Q_c) between 10² and 10⁴ | 1.3×10⁶ (wrong) |
| 7 | margin from cancellation 0.7, bound 0.2, size 0.1 | cancellation and bound together; size 3.65 |
| 8 | 64 to 70 bits | 64 bits (their formula) |
| 9 | both planted errors change S_c above 10⁻⁶, exit 1 | yes, both |
| 10 | T row and ψ column change S by under 1%, 0.5 | not run |
| 11 | group maps 15 s per group at nc 150 | 4 to 10 s |
| 12 | a discrepancy found, 0.5 | yes (section 3.1) |
| – | dd bound error 1 to 10% of the bound | 50% |

## 11. Commands

From the worktree root, with the venv of the task (`OPENBLAS_NUM_THREADS=1`):

```
python solver/rt/s_review.py prep ...                    # orbit and end vectors for a size
python solver/rt/s_review.py run --gdir G --vec V --be f64 --c 13,145,253 --out DIR
python solver/rt/s_review.py cmp --out DIR --theirs SWEEPDIR --be f64 --tol 1e-6     # exit 1 on a miss
python solver/rt/s_review.py ddcheck ...                 # --mutate=dropsum, --mutate=ddperturb exit 1
python solver/rt/s_review.py mparts --cdir C --sdir S --vec V --c 253
```

The exact arguments and the controls are in `ev/controls.sh` and `ev/dd550.sh` of the raw folder.
