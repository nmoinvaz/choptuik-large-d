# Review of A_all_truncation.md section 9.2, of the merge of nk_point.py, and tests of the --cut code (#361, P2 and P6)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, an independent reading. Status words as in
[AGENTS.md](../AGENTS.md). Follows [A_all_truncation_review.md](A_all_truncation_review.md). Code:
`solver/inner_conv/trunc_cut_check2.py`, `trunc_cut_faults2.py`, `merge_rounding_check.py`, `trunc_cut_zero_compare.py`.
Logs and inputs: the folder `I361-cutrev-sprite/` of the raw-data repository (placed by t5); log names below.

## Verdict
**Section 9.2 stands.** Every row of the table that I reran (M = 1 to 13) closes with the same Z and the same Δ_M to 22
digits, and the zeros of M = 1, 3, 5, 7 agree with Theorem A(M) in every coordinate (A, ω/ω∞, B_ν, C_ν), not in ω
alone. Four sentences are wrong or badly explained (points 1, 5, 6, 7), none changes a number. The merge of
127a62bd8 lost no error term: one term (the matrices' rounding) is smaller by a factor 8 to 61 and is checked against an
80-bit chain, one (the same term in `high` and `wide`) is dropped because those columns have no matrix entries. The
overflow of `cut_exponential` is now a refusal (exit 2), `remV` was already gone. The seven faulty copies that
`trunc_cut_check.py` passed are caught by `trunc_cut_check2.py`; five more faults it cannot see are listed with their size.

| # | point | verdict |
|---|---|---|
| 1 | "F_M maps every Y into the harmonics \|μ\| ≤ M" | wrong as written: K_M does, F_M = 1 − K_M keeps Y's own; the consequence is right |
| 2 | the block, A, X′ and the norm keep the subspace S_M | right |
| 3 | uniqueness in the whole ball | right; one sentence missing, and the restriction is needed (columns above M reach 2.08) |
| 4 | `--cut` with M₂ = M leaves out the columns above M and nothing else | right: every printed line equal at M₂ = M and 2M + 3 |
| 5 | the controls `beyond`, `shift`, `inverse` | right; `beyond` with M₂ = M crashes (empty `min`), it needs M₂ ≥ M + 3: badly explained |
| 6 | the table's commands and radii | badly explained: no command is given; Z, Δ, ω reproduce, the radii do not (mine 1.2 to 65 times smaller) |
| 7 | the comparison with Theorem A | unit right; the M = 3 enclosure is the ±10⁻¹⁰ box, not the theorem's; "same zero" was shown by ω alone |
| 8 | merge: `Matrices` in pieces, `m_it`, `rem` | right |
| 9 | merge: `err` split into `errf` and `errV` | right; D = ∞ term 61 times, finite D 8 times smaller, tested |
| 10 | merge: `high`, `wide` without the matrices' rounding | right (1e-4); not said in the code |
| 11 | merge: `land` in `wide` | right; `wide` 34159 → 17628 (D = ∞); `landing_check.py` passes |
| 12 | merge: the guard of `wide` is M₂ ≥ CUT | right, it is 9.2's claim |
| 13 | `remV`; `tail(K)` overflow (review point 9) | `remV` gone already; overflow fixed |
| 14 | `trunc_review_faults.py` on the merged file | two of 16 patterns match nothing (`cut_wide_guard`, `cut_dc_leibniz`) |
| 15 | the seven faults the last review found | all caught; see section 3 |

## 1. Section 9.2

**Points 1 to 3, the subspace.** K_M = AΠ(cZ) maps every Y into S_M, the harmonics |μ| ≤ M (the last product is cut at
M + 1 and the harmonics are odd). F_M = (Y − K_M(Y), phase row) keeps Y's own harmonics above M, so the sentence in 9.2
is wrong for F_M. What holds is enough: F_M(Y) = 0 gives Y = K_M(Y) ∈ S_M, and F_M maps S_M into S_M. The block has
harmonics up to min(M_b, CUT) (`main`), A is diagonal, X′ is the block inverse and 1 elsewhere, the norm is the ℓ¹ sum.
All keep S_M. A zero of F_M in the whole ball lies in S_M, so uniqueness in S_M is uniqueness in the ball: *proved*. The
restriction is not cosmetic: with the columns above M (`--mutate=beyond`, M = 11, M₂ = 25) the largest is 2.0801 at j =
15, μ = 13, as 9.2 says (`cut_M11_beyond25.log`: DOES NOT CLOSE, exit 1). Reading from `nk_point.py` at HEAD: `Zc[:-1][|mc| > CUT] = 0` (line 301), `wide = 0`
for M₂ ≥ CUT (310), `leave = 0` since Lm = CUT + 1 (92, 295).

**Point 4, M₂ = M.** M₂ enters through the columns formed, `wide`, and the weights `sgc`, `sgf`, `xsc`, which multiply
`leave` = 0 or serve `wide`. X′ comes from columns of the block. Runs at M₂ = M and 2M + 3 give the same lines: M = 7 (22
lines, Z = 0.6854) and M = 13 (24 lines, Z = 0.7594), the label |μ| > M₂ aside (`cut_M7_t/_m17.log`, `cut_M13_t/_m29.log`).

**Point 5, controls.** `shift` at M = 7: exit 1 (Z + C r = 2.1×10⁷); `inverse`: exit 1 (1.3157); `beyond` at M₂ = 11 stops
with ValueError (`range(4, M2 + 2 − M)` empty), at M₂ = 25 it closes nothing as above. The note should give M₂ with the control.

**Point 6, the table.** `nk_point.py START inf 60 M --Jc=130 --Mc=M --cut=M --M2=M --rho=41/1024 --goal=1e-30 --dN=70`, START =
`conv.py zero first 70 0.0402 5,7,…,M` (`zero first1` for M = 1, `first` for 3), M₂ = M (the CSV's M ≤ 11 rows came from the
file of 35f2d8cbf, which stops at M₂ = M, so M₂ ≥ 2M + 2). The note's `--goal=1e-20` with the default `--dN` gives r = 1.1×10⁻¹⁸ at M = 1; the CSV's 2×10⁻²⁴ needs a smaller goal and `--dN=70`.

| M | Z mine / CSV | Δ_M (same in both) | r mine / CSV |
|---|---|---|---|
| 1 | 0.3896 / 0.3896 | 2.11570967241159569399 | 1.8e-24 / 2.1e-24 |
| 3 | 0.5469 / 0.5469 | 1.61863798793393623080 | 5.8e-24 / 2.2e-23 |
| 5 | 0.6162 / 0.6162 | 1.64516315261322920402 | 1.8e-23 / 5.6e-22 |
| 7 | 0.6854 / 0.6854 | 1.64385172789109846781 | 5.1e-23 / 2.3e-21 |
| 9 | 0.724 / 0.724 | 1.64389466342629385186 | 1.3e-22 / 3e-21 |
| 11 | 0.7462 / 0.7462 | 1.64389373729017072256 | 2.8e-22 / 1.1e-20 |
| 13 | 0.7594 / 0.7594 | 1.64389374485069749860 | 5.5e-22 / 3.6e-20 |

The CSV's `code` column has three file hashes (bf3ee92e4a03 for M ≤ 11, f84429f3ca1b, 4cd505537a56), none the merged file.

**Point 7, Theorem A.** The unit ω∞ = 2π/1.64389375 is the constant "of the solvers" (A_lemmas_M.md), not the full solution's
ω (3×10⁻⁹ away: `--mutate=unit` exits 1). The M = 3 row of `theorem_A_frequencies.csv` is the ±10⁻¹⁰ box of the point
certificate (PROOF.md §4); A_M.md line 631 gives [1.01560309485744, 1.01560309485803], which also holds the value (1.0156030948577333).
The two proofs share the equations (proved equal, review 1 point 1), python-flint 0.9.0, and the start values: `conv.py`'s
`ZEROS` are ten digits of Theorem A's zeros, Newton moves them 10⁻¹⁰. They share no program and no method. `trunc_cut_zero_compare.py`
reads A = −Im Y₍₀,₁₎, B_ν = −Im Y₍₀,ν₎, C_ν = Re Y₍₀,ν₎ from the centers: all 20 coordinates of M = 1, 3, 5, 7 lie in Theorem A's
enclosures (A at M = 7: 2.71923774123696315 in [..696, ..697]; B₇ 0.000474221876922253351 in [..253, ..254]), exit 0;
`--mutate=conj` exits 1. So the zeros are the same: *numerical evidence* on the M-system's side, *certified* for Theorem A(M)
only *assuming Braaksma's theorem* (as A_lemmas_M.md says), and the link is as in A_stokes_link.md, *conditional*.

## 2. The merge, 35f2d8cbf to 127a62bd8
The diff changes `Matrices` (`sweep` in pieces of 12 powers, `weighted`, `dt`) and the error terms and `wide` of `bounds`. R, X′A,
`cut`, the sums of `Zc`, `Norms`, `Exact`, `curvature` are unchanged. Bounds, line by line:

| line | before | after | lost? |
|---|---|---|---|
| `rem`, `m_it` | one loop over all columns | one per piece; `s.rem`, `s.m_it` are the largest of the pieces | no: each piece stops at rem < tol or 12 steps |
| `err` | XA(\|Op′ − Op\| + Op(1e-13 + 2\|Δw\|/w + g4(len jr)(2m + 6)) + rem·back + remV) | `errf` = the same without the g4 term and `remV`; `errV` per column | the g4 term is `errV` |
| `errV`, (b) cut | — | XA Op g4(len jr)(2m + 6) | the same number |
| `errV`, (a) D = ∞ | — | gam·Σ over rows of wt·(moduli of the chain), gam = g4(len o + N1 + 2)(12) | smaller, section below |
| `errV`, (c) finite D | — | gam XA Op, gam = g4(len o + N1 + 2)(2m + 12) | smaller, section below |
| `Zc` (columns) | cut + err | cut + `errf` + `errV[col]` | no |
| `zw` | g4(len jr)(2m + 6) | (b) the same; (a), (c) gam as above | smaller |
| `high`, `wide` | + err | + `errf` | the matrices' rounding: those columns are not formed |
| `wide`'s landing | XA·moved(M₂ + 2 − M) | Σₘ aw[m]·moved(M₂ + 2 − m) | different, both valid |
| `wide` guard | M₂ ≥ 2 CUT + 2 | M₂ ≥ CUT (2 CUT + 2 under `beyond`) | 9.2's subspace |

The rounding of an entry is a nested sum, its errors add: (len o + N1 + 2) terms, not (N1 + 1) len o. That justifies gam. The check
is `merge_rounding_check.py`: the same chain in float64 and in 80-bit `np.longdouble` from the same operands (x86-64 Linux; it stops with
exit 2 elsewhere), column sums with the weights of `bounds`:

| case | largest actual / new term | / old term | column of w, actual / term | exit |
|---|---|---|---|---|
| (a) D = ∞, no cut | 4.3×10⁻⁴ | 7.0×10⁻⁶ | 1.7×10⁻⁷ | 0 |
| (b) `--cut=9` | 4.6×10⁻⁶ | 4.6×10⁻⁶ (same) | 2.4×10⁻⁸ | 0 |
| (c) D = 1000 | 2.5×10⁻⁵ | 3.2×10⁻⁶ | 9.5×10⁻⁸ | 0 |

`--mutate=gam` (the new term / 10⁶) exits 1 on (a). The terms are 2300, 2×10⁵ and 4×10⁴ times above the actual rounding.

**Runs before and after** (`p2/*.log`; block 24, 3; center 44, 9; M₂ and the cut as in the names; D = 1000 with M_c = 3, dL 30):

| case | lines equal | the differences, and why |
|---|---|---|
| (a) D = ∞, M₂ = 21 and 15 | R, X′A, Op, q, cuts, errors, block, next-to-it, w | Newton's printed Δ in the 16th digit (the pieces change the BLAS sums); `j > 25`: 227.4297 → 227.4296 (the dropped term, ≈ 2.5×10⁻⁵); `\|μ\| > M₂`: 34158.9 → 17628.3 and 474758.8 → 278521.5 (`land`; the second is Z) |
| (b) `--cut=9`, M₂ = 21 | all but `j > 25` 21.8965 → 21.8964 | the dropped term |
| (b) M₂ = 15, 9 | the same | `wide` 1.28×10⁷, 3.5×10⁷ → 0: Z 1.28×10⁷ → 54412.6 (the columns above CUT are not needed) |
| (c) D = 1000, M₂ = 15, 21 | R, X′A, Op, q, E within, cuts | Newton's Δ differs at 10⁻⁹ from step 1 (iteration counts per piece), equal at step 14; errors 1.3×10⁻³ → 1.2×10⁻³, block 1.9015 → 1.9014, `j > 25` 1.3120 → 1.3119; `wide` 157215 → 80847 |

`land`: the second solution's `landing_check.py` passes (inf130 center, J 10, M 5, M₂ 15: largest ratio 1.1×10⁻³; `--mutate=land` exits 1),
and its `rounding_check.py` gives 4.3×10⁻⁴, as case (a) above. The new sum is not always below the old term
(each term is below it, there are (M + 1)/2): both are valid, since a column's mass in the rows of harmonic m is at most moved(M₂ + 2 − m).
The overflow: `cut_exponential` now raises `Refused` (an `AssertionError`, so `Exact` still steps down to a lower weight) for x = ρ|E|/2 ≥ 38,
and `main` prints it and exits 2; x = 37 runs, 38.5 refuses (the factorial of K + 1 > 170 overflows from 38 on). M = 7 after the change prints
the same 22 lines (`cut_M7_before_fix.log`, `cut_M7_after.log`).

## 3. Tests that can fail
TBD
