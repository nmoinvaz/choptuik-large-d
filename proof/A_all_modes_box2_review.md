# Review of the second box of A_all_modes_box: the lines for D from 10018/9 to 2002 (#361, P13)

Reviewed: the records of raw folder I361-modebox2a-mm5 (`lines/`, `center/`), `mode_box.py` as run (sha256
c69e7c2db6dc), `sub_box.py`, and [A_all_modes_box.md](A_all_modes_box.md) Lemma 1 with [A_all.md](A_all.md) section 7.
My own code is `solver/inner_conv/mode_box2_check.py`. I did not make the runs.

## Verdict

**The two lines hold on the records, and I found no fault in the argument or in a bound. The claim is not yet
*certified* as worded.** Three points stand between it and that word. None is a fault in the lines.

1. **The range.** The box ends at e = 9/10000, that is D = 10018/9 = 1113.111…. D = 1113.11 has e = 9.000090×10⁻⁴,
   outside it. The programs print "1113.11" because they round down. Write D ≥ 1113.12, or D ≥ 10018/9.
2. **The code.** The records were made with `mode_box.py` c69e7c2db6dc. The file in main differs (section 1): its
   `tails` sums the series to 5 terms, and with the stored XA that leaves columns above 1 on 49 of the 70 pieces (an
   estimate, not a rerun). The run's version is a bound. It has to be committed to main, and the note has to name its
   hash.
3. **The join.** That this box's solution at e = 1/2000 is the first box's is shown here for ω only (2.9×10⁻¹⁸ apart,
   radii 6.1×10⁻¹³ and 3.35×10⁻¹¹). The Y part needs `nk_box_join.py` with the first box's `poly.json`, which is in none
   of the files I was given (section 2).

With 1 to 3 closed the claim is *certified* for spherical perturbations (odd harmonics), with this trusted code:
`nk_box.py`, `nk_point.py` and `nk_fixed.py` (the center, radius 1.31×10⁻¹⁴, `join41.log`); `mode_box.py` (`fields`,
`run`, `sides`) with `mode_path.py`; python-flint 0.9.0 and FLINT 3.6.0 for the balls; float64 only where the program
bounds its rounding. Named results: Gohberg and Sigal for Lemma 1, Theorem M, the D = ∞ count of A_all_modes.md.

**All three are closed since** (not by the reviewer):

1. The note states D ≥ 10018/9, the papers D ≥ 1114.
2. The run's `tails` is in main. The commit before the last one of `mode_box.py` is the run's file, c69e7c2db6dc, and
   the last one only puts the summand 10⁻¹⁵ back, as section 1 advises.
3. `nk_box_join.py` on the first box's `poly.json` and this box's center: 1.49×10⁻¹⁷ apart, exit 0, and with
   `--mutate=shift` exit 1 (`data/mode_box_joins.csv`).

## What I reran

Exit codes are the programs'. P is the box's polynomials written for [1/2000, 9/10000]; F is `f2a.npz`.

| command | exit | decisive line |
|---|---|---|
| `mode_path.py F` on both lines; with `--mutate=drop`, `short` | 0 0; 1 1; 1 1 | 53 pieces, 0.9657 (Re −0.1); 17, 0.9491 (Re 1.5) |
| `mode_box.py check F 30 17`; with `--mutate=energy`, `half` | 0; 1; 1 | 1.4e-15 at λ = 0 and 1; 3.5e-4 and 1.3e-1 |
| `mode_box.py sides F 60 31`, run's and main's code, both lines | 0 0 0 0 | 0.2648, 0.4174 and 0.2503, 0.3819 as in the logs |
| `mode_box_review.py cover` (section 3), both lines; with `--mutate=drop` | 0 0; 1 1 | to Im 3.830, ω up to 3.810141; gaps at 1.7564 and 1.7320 |
| `cover` with a second center, then with `--mutate=far` | 0; 1 | distance 1.0e-8 against a radius of 2e-14 |
| `mode_box2_check.py review back P`; with `--mutate=box` | 0; 1 | residuals 3.0e-15 at most; 1.7e-2 with the first box's map |
| `review node P`; with `--mutate=noE` | 0; 1 | 2.1e-16 at 6 λ and 2 e; 2.0e-1 |
| `review norms P R --J=30`, 9 pieces; with `--mutate=noE` | 0; 1 | worst 0.174%; 97.3% |
| `review count P --a=-0.1 --want=3`, `--a=1.5 --want=1`, at e = 1/2000, 1/1500, 9/10000 | 0 × 6 | 3 and 1 at every e |
| `count` at 1/1500 with `--want=2`; with `--mutate=noE` | 1; 1 | FAIL want 2; count 1 |
| `mode_box2_check.py poly` (section 2); with `--mutate=shift`, `drop`, `bigr` | 0; 1 1 1 | 1.67e-32; 5.7e-11 with `shift` |
| `omega`; with `--mutate=shift` | 0; 1 | 2.9e-18 at 1/2000, 7.6e-18 over the box |
| `fields`; with `--mutate=shift` | 0; 1 | 2.2e-14 at 12 nodes; 2.4e-5 |
| `kbound`; with `--mutate=low`, `w` | 0; 1 1 | section 1 |
| `tails --terms=run`; with `--terms=5` | 0; 1 | largest column 0.9657; 2.06 |

## 1. The two differences of `mode_box.py`

**The number of terms (run: n with q^(n+1) < 1e-16, n ≥ 5; main: 5).** The run's version is a bound. The series of E's
equation is Σ Qᵏ D₀ with ‖Q‖ ≤ q and ‖D₀‖ ≤ (1 − q)d₀, so what follows the n-th term weighs at most q^(n+1) d₀, and
`back` carries it to K. It is added to every tail T(k), whatever the shift, which is the worst case. Here n is 9 or 10
(q up to 0.0260). It is also needed. The paths into the block weigh the tails by χ, and the χ(m) − χ(m+2) sum to XA, up
to 3.0×10⁷ on Re −0.1. Main's rest, d₀ back q⁶, is 5.5×10⁻⁸ at most, so it moves a column by up to 1.10.

**The summand +1e-15 in k (main only).** k bounds 1/|a + iμω′| ≤ k/|a + iμω| for |ω′ − ω| ≤ R. With |a + iμω| ≥ |μ|ω the
ratio is at most 1/(1 − R/ω_min), and the factor 1.01 covers ω_min against ω at the center. In exact fractions at R =
2×10⁻¹⁴ and the program's ω_min = 3.800628 the need is k − 1 = 5.2623×10⁻¹⁵. The run's float64 k − 1 is 5.3291×10⁻¹⁵:
**a bound, by 6.7×10⁻¹⁷ (1.3% of k − 1)**. That margin is the rounding, not the 1.01: k moves in steps of 2.2×10⁻¹⁶ (4%
of k − 1). Had it rounded the other way, by the 3.3×10⁻¹⁶ of the two operations, the fields of moved_by (a series in R
and k − 1 with nonnegative coefficients) would be at most 5.3% larger. A column reads the fields' errors only through
`errors` (at most 2.2×10⁻³), so the worst effect is 6.5×10⁻⁶. Main's +1e-15 adds at most 4.1×10⁻⁴. Against 1 − 0.9657 =
0.0343 these are 0.02% and 1.2%. Main's summand is the safer choice and should stay.

## 2. The sub-box and the join

`mode_box2_check.py poly` reads both `poly.json` with mpmath (80 digits) and forms Y, Ê and ω from the Chebyshev series
of [1/2000, 13/10000] and of [1/2000, 9/10000] at 7 values of e. The largest difference in the norm of the certificate,
sum |Y| over the stored entries (they hold ρʲ already) plus |ω|, is **1.67×10⁻³² (Ê 2.8×10⁻³⁴, ω 4.1×10⁻⁴⁵)**, below
1×10⁻³⁰. So 1.31×10⁻¹⁴ + 1.67×10⁻³² is below the 2×10⁻¹⁴ of the fields. `f2a.npz` is made from this polynomial: its
ω and Y at the 12 nodes of y are within 2.2×10⁻¹⁴ of it (float64 interpolation), and 2.4×10⁻⁵ with y moved by 10⁻³.

`sub_box.py` reports 2.1×10⁻³³, my 2.09×10⁻³³ in its norm, where Y is weighted by ρʲ a second time. It also leaves Ê out
of the maximum (`... if name == "Y" else worst`). Both are harmless here and should be fixed.

**The join** (A_all.md section 7, `nk_box_join.py`): the zero at the common e is one if |c₁ − c₂| plus the smaller
radius is at most the larger. I could check ω only. ω(1/2000) = 3.8101406025179 at the first box, the older second box
and this one; this one differs by 2.9×10⁻¹⁸ from the first and 2.85×10⁻¹⁸ from the older, and over the whole box by
7.6×10⁻¹⁸ from the older. The radii are 6.14×10⁻¹³, 3.35×10⁻¹¹ and 1.31×10⁻¹⁴. Δ(2002) agrees (1.649069145382 ± 2.9e-13
and 1.64906914538203 ± 9.6e-15). That is necessary, not sufficient. **Open:** run
`nk_box_join.py data/nk_box1.json box1/poly.json <record of box2p> box2p/poly.json`. The record has to be written:
`data/nk_box2.json` is the older certificate (radius 3.35×10⁻¹¹, box [1/2000, 13/10000]).

## 3. The lines

`mode_box_review.py cover` cannot be run on this box as its docstring says. **(a)** `--cert=join41.log` dies with a
KeyError: the regex wants "from D to infinity". **(b)** `--cert=data/nk_box2.json` is refused: its radius is above the
fields' 2e-14 and its box is [1/2000, 13/10000]. **(c)** `Center.at` takes x = (e − 1/4000)/(1/4000), the first box's
map, and `back` and `node` loop over e of that box. I wrote `mode_box2_check.py cert` (the log as a json for the
sub-box, radius 1.31e-14 from the Z line, since the CLOSES line rounds it to 1.3e-14) and `review`, which runs the
reviewer's file with that map and those e lists replaced. The `far` mutation does nothing with one field file; the table
has it with a second center.

`norms --J=30` at e = 7/10000, the center of the fields, at 9 pieces: the three with the largest columns (0.9657 at Im
1.1994: +0.013%; 0.9615 at 3.6154: +0.052%; 0.9563 at 3.0440: −0.037%), four more of Re −0.1 (Im 0.063, 2.221, 3.5567
and 3.8195, where X is largest, 4.3×10⁸) and two of Re 1.5 (−0.001%, −0.002%). **The worst is 0.174%** (at 3.8195). The
program's block has J 60, this one J 30.

## 4. The edges

`sides` again from `f2a.npz`: **b = 94.4**, |K| ≤ 0.9751 for Re λ ≥ 94.4 (my arithmetic from the file's norms gives
0.97513; the bound first falls below 1 at 91.48, and the program steps b by 1.05). 1 − K is Fredholm for Re λ ≥ −0.1 by
two numbers: the columns beyond the powers 151 and the harmonics 201 have norms below **0.2648 and 0.4174** (Re 1.5:
0.2503, 0.3819). Both are below 1, so 1 − K is invertible plus finite rank. The four numbers equal the run's logs.
Main's code gives the same: `sides` takes the tails with no XA, and main's larger rest, 5.5×10⁻⁸, is below the digits.

## 5. A direct count

`count` winds det(1 − K) round the rectangle of one period, in float64, from Y and ω of the center. It is evidence, not
a bound. Its right edge is Re λ = 90, and the bound of `sides` starts at 91.48.

The count is **3 at a = −0.1 and 1 at a = 1.5** at e = 1/2000, 1/1500 and 9/10000, as it must be.

## What I share with the code under review

| mine | shares with the program |
|---|---|
| `poly`, `omega`, `cert` | the file format of `nk_point.pack` and the certificates' numbers; no code |
| `kbound`, `tails`, `fields` | the formulas of section 4 of the note, written again; the records and `f2a.npz` |
| `review` (back, node, norms, count) | `mode_box_review.py`, written from Y and ω of the center and A_all.md section 1; `node` imports `mode_box.Node` |

So the count and the norms are independent of the columns of `mode_box.py`, but share the equations and the center.

## What the two lines do not cover

- Modes with Re λ < −0.1, non-spherical perturbations, complex D, and e outside [1/2000, 9/10000] (D below 1113.111).
- Anything between the lines. Lemma 1 compares counts: 3 and 1 at e = 1/2000, so the same on the whole box.
- Even harmonics, which are the odd ones at λ + iω, and Im λ > ω, by the period and the mirror.
- The rounding of the independent norms and count. `mode_box.py` bounds its own.

**Left open in the note:** `fields` reads no certificate (R = 2e-14 is typed; I read 1.31e-14 from the log), and the
note still says 43 pieces, 0.9661 and 17, 0.7552, which are the first box's numbers.

**I would withdraw the claim if:** the join of Y fails or the two zeros are two (the counts at 1/2000 would belong to
different solutions); a rerun with the committed code gives a column of 1 or more; `count` gives other than 3 or 1 at an
e of the box, or a determinant has a zero on a line; the code of `join41.log` does not reproduce the radius 1.31×10⁻¹⁴
(the log names no commit, the `data/nk_box*.json` records do); or the first box's lines are withdrawn.

## Proposed sentences for A_all_modes_box.md

> **The second box.** For every real D ≥ 10018/9 = 1113.11… (1/2000 ≤ e ≤ 9/10000) the solution has exactly one growing
> spherical mode (*certified*). At e = 1/2000 the count is 3 and 1 by the first box. Lemma 1 holds on any interval of e
> where K is continuous, so the counts hold on the box if its solution at e = 1/2000 is the first box's, which
> `nk_box_join.py` shows (boxes 1 and 2). The lines Re λ = −0.1 and 1.5 are complete by 53 pieces (0.9657) and 17
> (0.9491), made with `mode_box.py` sha256 c69e7c2db6dc from the polynomials of [1/2000, 13/10000] written for the
> smaller box (they differ by 1.7×10⁻³², `mode_box2_check.py poly`), with the certificate's radius 1.31×10⁻¹⁴ below the
> 2×10⁻¹⁴ of the fields.
