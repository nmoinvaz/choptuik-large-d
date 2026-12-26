# Review of section 16 of the second box certificate, D from 200 to 240.1 (#361, P2)

Under review: section 16 of [A_all_box_second.md](A_all_box_second.md), `solver/inner_conv/nk_box_second_wide.py`
(sha256 8c0554ed, which made the three records) and the records of raw folder I361-361d200. My scripts, in
`solver/inner_conv`: `nk_box_second_d200_check.py` (assembly, Z₂ again, stored Δ, Lemma 10), `_sample.py` (point checks,
scan, interpolation, Lemma 1's enclosure), `_disc.py` (M on the complex disc) and `_groups.py` (the grouping). They
share no code with the program; the fixed-point fields and the column recursion are those of `nk_box_low_check.py` of
the earlier review. Logs, `forecast.md` and `REPORT.md` (with the diffs to the note): raw folder I361-d200rev-sprite.

## Verdict

**The claim stands for every real D ≥ 200**: all 52 intervals close, the ends touch from 0 to 1/198, and every join
holds. I found no wrong bound and no interval that fails. I found five gaps in the argument (none moves a number) and
seven wordings, ranked in section 8. Not done: no interval was run again (5.2 GB, two hours), and Lemma 1 and 3 on the
complex disc were tested at 15 points per disc, not recomputed. (1 − Z)² is 2.2 (top), 3.4 and 5.2 times 2Z₂Y₀.

## 1. Forecast (scored)

I named the grouped `near()` (an index slip) and a use of the old d elsewhere. Neither is wrong (sections 3 and 5). I
expected the column (J + 1, 1) at 0.93 to 0.99 of its bound; it is at 0.85 (random e) and 0.877 (end).

## 2. Lemma 10, proved again

For Re e ≥ 0 and p ≥ 0, with 1 + e₁(2p+2) = (1 + (2p+1)e)/(1 − e): |1 + (2p+1)e|² ≥ 1 + 2(2p+1)Re e + (2p+1)²|e|² ≥ 1 +
2 Re e + |e|² ≥ |1 − e|², and |1 + (2p+1)e| ≥ Re(1 + (2p+1)e) ≥ 1. So both multipliers are at most 1. R ≤ m puts the
disc in Re e ≥ 0, which is all that is used; m + R < 1 keeps 1 − e ≠ 0. The note's proof is the same condition.
`lemma10` finds the largest multipliers 0.9919 to 0.99991 on the six discs (p ≤ 500, 2001 points of each circle), and
1295 when the disc is made to cross Re e < 0 (`--mutate=left`, exit 1).

## 3. Every use of d, κ and 2J + 4 (nk_box_second.py unless said)

| line | quantity | applies on |
|---|---|---|
| 637-647 `consts` | real: d = 1, κ = 1/(1−b); disc: d = 1/(1−ε₁(2·level+2)), level = J+1, that is ε₁(2J+4) | wide:42-52 replaces the disc branch only |
| 420-426 `enclose` | d on E's right side, κ on ‖δ_E‖ (Lemma 1) | 656, 657, 660 real; 668 disc, level J+1 |
| 437-446 `colbound` | d in k and g (Lemma 3) | 670, 671 disc (M_h, M_ω); 686-690 real (dlow, dall, Cp) |
| 462 `lost_solve`, 866 `far_j` | no d (it is 1: the real interval) | real, 784, 855, 869 |
| 253-267 `factors` | exact D at a real node; D = 1 in the absolute recursion | real |
| 914 `second` | b, b₁, no d | real |

The old d stood for ‖𝒟‖ on powers p ≤ J + 1 only, and the disc is used at level J + 1 only (668-671, Lemma 4's rows p ≤
J), so no power above J + 1 and no neglected term hides behind it; κ is the second inequality of Lemma 10. `Wide.consts`
refuses R > m, m + R ≥ 1 and R ≤ h with exact fractions; the program then uses r = float(R/h), 10⁻¹⁶ off, which cannot
reach R = m (m − R ≥ 3.4×10⁻⁴).

## 4. The hypotheses at the new settings

| lemma | condition | here | where checked |
|---|---|---|---|
| 1 | a x with rhs(x) ≤ x in three tries (q up to ≈ 0.916) | real ρ: q 0.42; ρ′ = 1.1ρ: 0.900 (top); disc closes | `enclose`; `lemma1q` |
| 2 | q < 1 for ω's variation on [−1, 1] | q = 8.4×10⁻⁴ | not tested (a division); true |
| 3 | g < 1 | disc and real | `colbound` |
| 4 | q < 1 on the disc; no vanishing denominator | q ≤ 0.0247; Lemma 10 | `bounds`, Lemma 10 |
| 5 | r > 1 | r = 28.2 | `Wide.consts` |
| 6 | J_w, L | 176-186, 151 | `lost_solve`; Lemma 6 in the columns of section 6 |
| 9 | Cauchy radii < ω̲ − r∗ | 2.0 < 3.70 | `Wide.second` |
| 10 | joins | exact | `cover`; section 5 |

The interpolation first. Let g(t) = P DΦ(x̄(t))h be analytic on |t| ≤ r = 28.2 with ‖g‖ ≤ M (Lemma 4), g = Σ gₖtᵏ, ‖gₖ‖
≤ M r⁻ᵏ. The degree-8 interpolant I₈ at 9 Chebyshev nodes keeps the terms to degree 8, so g − I₈g = τ − I₈τ, τ = Σ_{k≥9}
gₖtᵏ, and on [−1, 1] ‖g − I₈g‖ ≤ (1 + Λ₉) M r⁻⁹/(1 − 1/r), Λ₉ = 2.3694 (code: `r ** -(PD+1) / (1-1/r)`, lebesgue on
`cheb(PD+1)`). The inverse A_B(t) is any polynomial (degree 7, 8 nodes): it enters through a† = Σᵢ colsum|Aᵢ| =
1.6-2.1×10⁷ and through the product Eₖ, k = 0..15 (PD + PA + 1 terms, as coded), with the rounding terms scaled by absD
and v. For the top interval (1 + Λ)τ = 3.72×10⁻¹¹, a†(1 + Λ)τ = 7.75×10⁻⁴ of Z. `interp` finds the true error at t = −1,
0.37, 1 for 20 columns at most 0.9×10⁻⁴ of that bound on the top interval (1.1×10⁻⁴ on the first). Z₂ again from the
centre, ε_all and a†: the three new records and one old within 1.0×10⁻⁶ (the program's own factor); Lemma 7's Z_far_j
within 2×10⁻¹².

## 5. Grouping and assembly

`_groups.py`, J = 12, M = 9, ν₁ = 21 on a copy of the centre cut at J_c = 30, M_c = 41 (the full centre's defects do not
fit in 3.5 GB), groups of 1, 5 and all: 155 columns, five parts each (block, rounding, interp, node, tail), against
`near()`. Tail, interp and node are identical bit for bit; block and rounding differ by at most 0.3 % of the program's
rounding allowance (column 81, 4×10⁻¹⁰); all-at-once is identical. `--mutate=skip` (a group left out) exits 1.
`_check.py cover`, from the 52 records, the 8 centres and no import: each record's [a, b] is the k-th of its cut
(fractions), the centre's sha256, Z = max of its three parts, the top column's five parts add to Z_near, Y₀ = Σ parts,
the radius test in exact fractions and arb (r_min above its root, r_max below (1−Z)/Z₂), the discs (Lemma 10's three
conditions on the new records), the ends touching from 0 to 1/198 (the last end is 1/198, D = 200) and 51 joins from my
own exact evaluation of each centre cut at its record's degree: the program's distances to 6×10⁻⁶ relative, and
1.06×10⁻¹⁸ at 21/5000. The 49 older records carry code hash 7c2be774, the three new 8c0554ed. `delta`: 266 stored
rows with D ≥ 200 (52 above e = 21/5000, D = 200 included) inside the enclosures, the new ones within 0.012 of radius +
row error.

## 6. My own numbers (three random e, none a node; `_sample.py sample`, `scan`)

| interval | e (D) | t | ‖F‖ | (J+1, 1): norm / bound | Δ = 2π/ω | ω against the first program's box |
|---|---|---|---|---|---|---|
| [21/5000, 3329/742500], J 72 | 4.30926×10⁻³ (234.058) | −0.229 | 2.8×10⁻²³ | 0.7834 / 0.9152 = 0.856 | 1.687721046366 | 1.7×10⁻¹⁶ |
| [3329/742500, 7079/1485000], J 76 | 4.75342×10⁻³ (212.375) | +0.904 | 2.6×10⁻²³ | 0.7909 / 0.9036 = 0.875 | 1.692141615727 | 0.9×10⁻¹⁶ |
| [7079/1485000, 1/198], J 80 | 4.78886×10⁻³ (210.818) | −0.846 | 2.6×10⁻²³ | 0.7609 / 0.8973 = 0.848 | 1.692493644856 | 2.0×10⁻¹⁶ |

All 20 columns of each are below their bounds (the others are at most 0.12 of Z, apart from the far ones at 0.7 to 0.8).
At the six end points (t = ±1) the same: (J + 1, 1) at 0.844 to 0.877, and at t = +1 its block part is 0.99998 of the
program's Σ|Eₖ|, so my inverse and the program's agree. The two sides of each inner end give the same ω (1.1×10⁻¹⁸
apart) and at e = 1/198 Δ = 1.695088752462, the stored D = 200 row 1.695088752462196. "The first program's box" is
`data/nk_box4.json`, a different certificate (`nk_box.py`): ω agrees to 2.2×10⁻¹⁶ at all nine points (its radius
7×10⁻¹³).

The residual is 10⁻⁹ of Y₀: Y₀ is Lemma 1's error bound for the slaved fields (true error 0.1 to 5 % of eps_low,
`fielderr`). `scan` at the upper end of each interval takes every column the program bounds (5.3 to 5.8 thousand: near q
≤ J + 1, ν ≤ 91 and ω; far powers q = J + 2..J + 40; far harmonics ν = 93..129): the largest near column is (J + 1, 1)
at 0.8755, 0.8769 and 0.8773 of Z_near, then (J + 1, 3) and (J + 1, 5) as in the record's `near_top`; far powers 0.83 of
Z_far_j, far harmonics 0.76 to 0.77 of Z_far_mu. `fielderr`: the true slaved fields against the stored polynomials are
0.1 to 10 % of eps_low and eps_all at t = −1, 0.3, 1 on each interval. `disc`: ‖P DΦ h‖ for 21 columns at 15 points of
each disc (|t| = 1, 10, r), largest 0.058 of M, and
|E − Ē| on the circle |t| = r is 1.6 to 1.8×10⁻¹¹ against the records' 2.6 to 2.7×10⁻¹⁰ (Lemma 1 on the disc, a factor 15 to 17). M is
loose, and a real point at the pole of the multiplier (e = −0.01236, ×1000) stays below it: this tests the algebra of M,
not Lemma 10.

## 7. Planted faults (each exits 1)

| fault | script | decisive line |
|---|---|---|
| one record's Z raised to 1.0001 | `cover --mutate=Z` | the top column's parts do not give Z_near; the radius test fails |
| an interval left out | `cover --mutate=gap` | gap or overlap at 53/17000 |
| one centre moved 10⁻¹¹ in ω | `cover --mutate=join` | join at 53/17000: 1.0×10⁻¹¹ apart, NOT SHOWN |
| an end point off by 10⁻¹² | `cover --mutate=endpoint` | a, b are not the k-th of cut; gap or overlap |
| the last disc with R = 2m | `cover --mutate=disc` | Lemma 10's disc condition fails |
| Lemma 10's circle across Re e = 0 | `lemma10 --mutate=left` | multiplier 1295 |
| my Z₂ 10 % off; Δ × (1 + 10⁻⁸); CSV Z × 1.0001 | `z2`, `delta --mutate=shift`, `csv --mutate=stale` | DIFFERS; OUTSIDE; DIFFERS |
| a group of harmonics left out | `_groups.py --mutate=skip` | block, tail, Z differ by 10⁵ to 10⁶ allowances |
| a column of the chunked block zeroed | `_sample.py selftest --mutate=drop` | the chunked block DIFFERS |
| A = 1; the nodes of A moved by 2 | `sample --mutate=noinv`, `--mutate=stale` | a value is above the bound |
| interpolant × 1.001; M × 0.04 | `interp --mutate=drop`, `disc --mutate=bound` | ABOVE the bound (1.9×10⁸; 1.45) |

## 8. Findings, ranked

**Wrong bound:** none.

**Gap in the argument** (none moves a number; at the settings used each is covered by margin):

1. `lebesgue` takes Markov's inequality for Λ = Σ|ℓᵢ|, which is not a polynomial. Λ₉ = 2.36944 against 2.36186 on 4×10⁶
   points (`lebesgue`): safe by 0.3 %, and Λ enters Z at 10⁻⁶. Same in sections 12 to 15.
2. The records of the three new intervals name base_sha256 18a11536, which is the CRLF form of `nk_box_second.py`
   a3dba206 (checked by conversion); `cover` pins no base hash, and `ACCEPTED` holds a 16-character prefix,
   a3dba206414672ad, that no record of the 52 carries. Two of the three repeats of the table were made with earlier
   files (c3ad7950, ad18eb8b).
3. `run_interval`'s cache test omits KDEG, PA and group: a changed `--pa` returns a stale record without `--redo`.
4. The controls ran on [83/70000, 13/10000] at J = 60, PA = 3: no mutation of the author's set reaches PA = 7 or J ≥ 72.
   Mine (`noinv`, `stale` on the top interval, `skip`) do and exit 1.
5. Section 11 names Apple Accelerate; the new records are x86-64 Windows with OpenBLAS (γₙ holds for any conventional
   product).

**Wording:** (1) section 2, "For complex arguments they are those of section 7": add Lemma 10. (2) Lemma 4's condition
ε₁(2J + 4) < 1 and the old d of the complex-t paragraph in section 7: point to section 16. (3) Section 15's "Where it
stops" (e_r ≈ 0.0043, "no setting of it") is superseded: say so. (4) Section 16, "only adds terms to A_B": A_B is a new
interpolant at 8 nodes. (5) The status line, "not reviewed" in section 16's verdict: now reviewed once. (6) The CSV
lacks KDEG, PA and group, which `cover` needs; they are in the records. (7) `lowdiag.py` in the raw folder sets KDEG = 8
and its log is degree 7.
