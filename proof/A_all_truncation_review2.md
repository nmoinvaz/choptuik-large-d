# Review of A_all_truncation.md section 9.2, of the merge of nk_point.py, and tests of the --cut code (#361, P2 and P6)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, an independent reading. Status words as in
[AGENTS.md](../AGENTS.md). Follows [A_all_truncation_review.md](A_all_truncation_review.md). Code:
`solver/inner_conv/trunc_cut_check2.py`, `trunc_cut_faults2.py`, `merge_rounding_check.py`, `trunc_cut_zero_compare.py`,
`trunc_cut_propagator.py`.
Logs and inputs: the folder `I361-cutrev-sprite/` of the raw-data repository (placed by t5); log names below.

## Verdict
**Section 9.2 stands.** Every row of the table that I reran (M = 1 to 13) closes with the same Z and the same Δ_M to 20
digits, and the zeros of M = 1, 3, 5, 7 agree with Theorem A(M) in every coordinate (A, ω/ω∞, B_ν, C_ν), not in ω alone.
Four sentences are wrong or badly explained (points 1, 5, 6, 7), none changes a number. The merge of 127a62bd8 lost no
error term: one term (the matrices' rounding) is smaller by a factor 8 to 61 and is checked against an 80-bit chain, one
(the same term in `high` and `wide`) is dropped because those columns have no matrix entries. The overflow of
`cut_exponential` is now a refusal (exit 2), `remV` was already gone. The seven faulty copies that `trunc_cut_check.py`
passed are caught by `trunc_cut_check2.py`; nine more faults it cannot see are listed with their size.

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

**Points 1 to 3, the subspace.** K_M = AΠ(cZ) maps every Y into S_M, the harmonics |μ| ≤ M (the last product is cut at M
+ 1 and the harmonics are odd). F_M = (Y − K_M(Y), phase row) keeps Y's own harmonics above M, so the sentence in 9.2 is
wrong for F_M. What holds is enough: F_M(Y) = 0 gives Y = K_M(Y) ∈ S_M, and F_M maps S_M into S_M. The block has
harmonics up to min(M_b, CUT) (`main`), A is diagonal, X′ is the block inverse and 1 elsewhere, the norm is the ℓ¹ sum.
All keep S_M. A zero of F_M in the whole ball lies in S_M, so uniqueness in S_M is uniqueness in the ball: *proved*. The
restriction is not cosmetic: with the columns above M (`--mutate=beyond`, M = 11, M₂ = 25) the largest is 2.0801 at j =
15, μ = 13, as 9.2 says (`cut_M11_beyond25.log`: DOES NOT CLOSE, exit 1). Reading from `nk_point.py` at HEAD:
`Zc[:-1][|mc| > CUT] = 0` (line 301), `wide = 0` for M₂ ≥ CUT (314), `leave = 0` since Lm = CUT + 1 (96, 299).

**Point 4, M₂ = M.** M₂ enters through the columns formed, `wide`, and the weights `sgc`, `sgf`, `xsc`, which multiply
`leave` = 0 or serve `wide`. X′ comes from columns of the block. Runs at M₂ = M and 2M + 3 give the same lines: M = 7
(22 lines, Z = 0.6854) and M = 13 (24 lines, Z = 0.7594), the label |μ| > M₂ aside (`cut_M7_t/_m17.log`,
`cut_M13_t/_m29.log`).

**Point 5, controls.** `shift` at M = 7: exit 1 (Z + C r = 2.1×10⁷); `inverse`: exit 1 (1.3157); `beyond` at M₂ = 11
stops with ValueError (`range(4, M2 + 2 − M)` empty), at M₂ = 25 it closes nothing as above. The note should give M₂
with the control.

**Point 6, the table.** `nk_point.py START inf 60 M --Jc=130 --Mc=M --cut=M --M2=M --rho=41/1024 --goal=1e-30 --dN=70`,
START = `conv.py zero first 70 0.0402 5,7,…,M` (`zero first1` for M = 1, `first` for 3), M₂ = M (the CSV's M ≤ 11 rows
came from the file of 35f2d8cbf, which stops at M₂ = M, so M₂ ≥ 2M + 2). The note's `--goal=1e-20` with the default
`--dN` gives r = 1.1×10⁻¹⁸ at M = 1; the CSV's 2×10⁻²⁴ needs a smaller goal and `--dN=70`.

| M | Z mine / CSV | Δ_M (same in both) | r mine / CSV |
|---|---|---|---|
| 1 | 0.3896 / 0.3896 | 2.11570967241159569399 | 1.8e-24 / 2.1e-24 |
| 3 | 0.5469 / 0.5469 | 1.61863798793393623080 | 5.8e-24 / 2.2e-23 |
| 5 | 0.6162 / 0.6162 | 1.64516315261322920402 | 1.8e-23 / 5.6e-22 |
| 7 | 0.6854 / 0.6854 | 1.64385172789109846781 | 5.1e-23 / 2.3e-21 |
| 9 | 0.724 / 0.724 | 1.64389466342629385186 | 1.3e-22 / 3e-21 |
| 11 | 0.7462 / 0.7462 | 1.64389373729017072256 | 2.8e-22 / 1.1e-20 |
| 13 | 0.7594 / 0.7594 | 1.64389374485069749860 | 5.5e-22 / 3.6e-20 |

The CSV's `code` column has three file hashes (bf3ee92e4a03 for M ≤ 11, f84429f3ca1b, 4cd505537a56), none the merged
file.

**Point 7, Theorem A.** The unit ω∞ = 2π/1.64389375 is the constant "of the solvers" (A_lemmas_M.md), not the full
solution's ω (3×10⁻⁹ away: `--mutate=unit` exits 1). The M = 3 row of `theorem_A_frequencies.csv` is the ±10⁻¹⁰ box of
the point certificate (PROOF.md §4); A_M.md line 631 gives [1.01560309485744, 1.01560309485803], which also holds the
value (1.0156030948577333). The two proofs share the equations (proved equal, review 1 point 1), python-flint 0.9.0, and
the start values: `conv.py`'s `ZEROS` are ten digits of Theorem A's zeros, Newton moves them 10⁻¹⁰. They share no
program and no method. `trunc_cut_zero_compare.py` reads A = −Im Y₍₀,₁₎, B_ν = −Im Y₍₀,ν₎, C_ν = Re Y₍₀,ν₎ from the
centers: all 20 coordinates of M = 1, 3, 5, 7 lie in Theorem A's enclosures (A at M = 7: 2.71923774123696315 in [..696,
..697]; B₇ 0.000474221876922253351 in [..253, ..254]), exit 0; `--mutate=conj` exits 1. So the zeros are the same:
*numerical evidence* on the M-system's side, *certified* for Theorem A(M) only *assuming Braaksma's theorem* (as
A_lemmas_M.md says), and the link is as in A_stokes_link.md, *conditional*.

## 2. The merge, 35f2d8cbf to 127a62bd8
The diff changes `Matrices` (`sweep` in pieces of 12 powers, `weighted`, `dt`) and the error terms and `wide` of
`bounds`. R, X′A, `cut`, the sums of `Zc`, `Norms`, `Exact`, `curvature` are unchanged. Bounds, line by line:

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

The rounding of an entry is a nested sum, its errors add: (len o + N1 + 2) terms, not (N1 + 1) len o. That justifies
gam. The check is `merge_rounding_check.py`: the same chain in float64 and in 80-bit `np.longdouble` from the same
operands (x86-64 Linux; it stops with exit 2 elsewhere), column sums with the weights of `bounds`:

| case | largest actual / new term | / old term | column of w, actual / term | exit |
|---|---|---|---|---|
| (a) D = ∞, no cut | 4.3×10⁻⁴ | 7.0×10⁻⁶ | 1.7×10⁻⁷ | 0 |
| (b) `--cut=9` | 4.6×10⁻⁶ | 4.6×10⁻⁶ (same) | 2.4×10⁻⁸ | 0 |
| (c) D = 1000 | 2.5×10⁻⁵ | 3.2×10⁻⁶ | 9.5×10⁻⁸ | 0 |

`--mutate=gam` (the new term / 10⁶) exits 1 on (a). The terms are 2300, 2×10⁵ and 4×10⁴ times above the actual rounding.

**Runs before and after** (`p2/*.log`; block 24, 3; center 44, 9; M₂ and the cut as in the names; D = 1000 with M_c = 3,
dL 30):

| case | lines equal | the differences, and why |
|---|---|---|
| (a) D = ∞, M₂ = 21 and 15 | R, X′A, Op, q, cuts, errors, block, next-to-it, w | Newton's printed Δ in the 16th digit (the pieces change the BLAS sums); `j > 25`: 227.4297 → 227.4296 (the dropped term, ≈ 2.5×10⁻⁵); `\|μ\| > M₂`: 34158.9 → 17628.3 and 474758.8 → 278521.5 (`land`; the second is Z) |
| (b) `--cut=9`, M₂ = 21 | all but `j > 25` 21.8965 → 21.8964 | the dropped term |
| (b) M₂ = 15, 9 | the same | `wide` 1.28×10⁷, 3.5×10⁷ → 0: Z 1.28×10⁷ → 54412.6 (the columns above CUT are not needed) |
| (c) D = 1000, M₂ = 15, 21 | R, X′A, Op, q, E within, cuts | Newton's Δ differs at 10⁻⁹ from step 1 (iteration counts per piece), equal at step 14; errors 1.3×10⁻³ → 1.2×10⁻³, block 1.9015 → 1.9014, `j > 25` 1.3120 → 1.3119; `wide` 157215 → 80847 |

`land`: the second solution's `landing_check.py` passes (inf130 center, J 10, M 5, M₂ 15: largest ratio 1.1×10⁻³;
`--mutate=land` exits 1), and its `rounding_check.py` gives 4.3×10⁻⁴, as case (a) above. The new sum is not always below
the old term (each term is below it, there are (M + 1)/2): both are valid, since a column's mass in the rows of harmonic
m is at most moved(M₂ + 2 − m). The overflow: `cut_exponential` now raises `Refused` (an `AssertionError`, so `Exact`
still steps down to a lower weight) for x = ρ|E|/2 ≥ 38, and `main` prints it and exits 2; x = 37 runs, 38.5 refuses
(the factorial of K + 1 > 170 overflows from 38 on). M = 7 after the change prints the same 22 lines
(`cut_M7_before_fix.log`, `cut_M7_after.log`).

## 3. Tests that can fail
`trunc_cut_check2.py` forms the M-system and its derivative with its own code (`Ref`: 2-D convolutions of [power,
harmonic], every product cut at M + 1) and compares; `trunc_cut_faults2.py` runs it on faulty copies of this folder (one
changed line of `nk_point.py` each).

**Planted truth first** (Part B, CUT = 1, 3 s): B1 `cut_exponential` for an E of power 0 whose Picard series is
(ρT/2)ᵏe₀/k! (x = 12.7): the difference of the series, 2.3×10⁻³³, is within its remainder, 6.3×10⁻²⁷, which is below
10⁻²⁵. B2 my E, c, W, Z, Φ against plain loops in balls: 2.7×10⁻¹⁶. B3 my tangent against central differences: 7×10⁻¹⁰.
B4 the program's fields at the same Y: 2.6×10⁻¹⁶; the remainders of W and G are what their factors give. B5 Norms and
Lemma D there. B7 x = 45 is refused with a message, x = 37 runs. Controls, each exit 1: `--mutate=refc` (my c without
the 1/2), `refpi` (my cut one harmonic low), `plantedtruth` (wrong closed form), `bounds` (the program's z, high, wide,
zw times 10⁻³), `nopropref`.

**The center** (Part A, `--cut=11`, block 24, 3, M₂ = 7, so the columns of harmonic 9 and 11 are beyond the box and
`wide` is computed; exit 0, about 2 minutes): A1 the fields and the matrices' 104 columns equal mine to 5×10⁻¹⁶. A2
every column of 1 − X′F′, summed over every row and power up to 44, is at most its printed bound: the largest ratio is
0.99976 (z is tight). A3 the columns of power J + 2 … J + 8: 0.9813 against `high` 1.667. A4 harmonic 9, 11: 16.5
against `wide` 4.3×10⁷ (all of it the landing term). The column of w: 0.3622 against 0.3916. A5 Norms against my sums at
three weights, to 10⁻⁷; Lemma D: |Π(Y dc)|/(ρ/2) is at most 13.2 against n[W] = 60.2, |Π(Z dc)| at most 93.8 against
n[G] = 420.5, and n[W], n[G] are e^(ρ|E|/2)|c||Y|, |c||Z| as the docstring says. A6 the remainders of E, W, G are what
their factors give (9.3×10⁻²⁴, 3.9×10⁻¹¹, 1.7×10⁻⁹) while what Π drops from Y²/2 is 5.0×10⁻². A7 R is at least half my
residual. At the real block (J 60, M_b 11, M₂ 11, `check2_A_tight.log`) z reaches 0.694 of its bound, `high` 0.4125 of
0.5701, the column of w 2.7×10⁻¹² of 2.5×10⁻⁵, and R is 9.730×10⁻¹⁰ against my residual 9.710×10⁻¹⁰.

**The faulty copies** (`faults2_final2/`; clean exit 0, `clean_round` 0). The first seven are those of the last review's
point 11.

| fault (one line) | exit | seen by |
|---|---|---|
| `E_nopi`, `W_nopi`, `G_nopi`: not projected | 1 | A6: remainder 5.0×10⁻², 1.8×10⁻², 0.26 against 9×10⁻²⁴, 4×10⁻¹¹, 2×10⁻⁹ |
| `exp_steps`: Picard series stopped at 10⁻³ | 1 | B1 (remainder), A1 (c differs 2×10⁻⁸) |
| `no_propagator`, `G_norm`, `W_norm`: Norms | 1 | A5's formula: n[W], n[G] at 0.33, 0.22, 0.22 of e^(ρ\|E\|/2)\|c\|\|Y\| |
| `wide_guard`: `wide` = 0 from M₂ ≥ CUT − 4 | 1 | A4: the columns of harmonic 9, 11 reach 16.5 > 0 |
| `pi_low`, `no_TE`, `prop_scale`, `box_low`, `dc_leibniz`, `exp_nopi` | 1 | A1, A2, B1, B4 (entries differ 0.007 to 1.1) |
| `high_c2`: no c²/ρ in `high` | 1 | A3: 0.9813 > 0.5114 |
| `col_tail`: no tail beyond the box in z | 1 | A2: 32 of 104 columns above their bound |
| `col_errV`: no rounding term in z | 1 | `merge_rounding_check.py`: actual / term = ∞ (`trunc_cut_check2.py` cannot: the term is 10⁻⁷ of z) |
| `high_back`: no d₀·back term in `high` | 0 | `high` 1.667 → 1.156 against actual 0.9813: the term is 0.511 (31%), margin 1.18 |
| `high_J`: 1/(J + 30) for 1/(J + 3) | 0 | `high` 1.412 (−15%), margin 1.44 |
| `wide_land`: no landing term | 0 | `wide` 4.3×10⁷ → 242.5, actual 16.5: the factor is 1.8×10⁵, the margin 14.7 |
| `wide_Af`, `zw_G`: a piece with no effect | 0 | `wide` and zw unchanged at four digits |
| `R_AG`: R without the remainder of G | 0 | R 2.8×10⁻³ → 9.7×10⁻¹²: the remainder (1.7×10⁻⁹ × X′) is a bound the exact value never nears |
| `curv_k`, `Mb`, `leave` | 0 | C is not formed here; M_b ≤ M and Lm ≥ CUT + 1 always hold |

The three Norms faults pass the true test of Lemma D: |Π(Z dc)| is 93.8, not above even ‖G‖ (93.8 in both), and a search
(`trunc_cut_propagator.py`, exit 0, `--mutate=ratio` exit 1) finds |Π(Y dc)| above |c||Y| only for x = ρ|E|/2 ≥ 90
(1.013 at x = 96, 1.045 at x = 150; at most 0.9983 below 38, where the program refuses). The propagator is a sufficient
device that no value of the system shows to be necessary: A5 checks that it is there, as the proof of Lemma D has it,
not that it is needed. The old `trunc_cut_check.py` passes the seven faults of the first lines of the table on their
copies (exit 0; largest difference 1.9×10⁻⁸, 4.4×10⁻⁷ for `exp_steps`, against its limit 10⁻⁶).

## Changes proposed to the note
1. 9.2, first paragraph: "K_M maps every Y into the harmonics |μ| ≤ M, so a zero of F_M lies in that subspace and F_M
   maps it into itself; uniqueness in it is uniqueness in the ball".
2. 9.2: the command of point 6 and the START line; `--mutate=beyond` needs `--M2=2M+3`.
3. `theorem_A_frequencies.csv`, M = 3: [1.01560309485744, 1.01560309485803] (A_M.md line 631); add the 20 coordinates of
   `trunc_cut_zero_compare.py`.
4. Section 9, "Tests" and "What `trunc_cut_check.py` does not test": `trunc_cut_check2.py` tests `State`'s W, G,
   `Norms`, `high`, `wide`; what it cannot see is the last rows above.
5. `trunc_review_faults.py`: the patterns of `cut_wide_guard` and `cut_dc_leibniz` no longer match the merged file.
