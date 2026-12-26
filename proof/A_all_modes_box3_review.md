# Review of the third and fourth boxes of A_all_modes_box: D from 10026/13 to 10018/9 (#361, P13)

Reviewed: the records of `~/inmb3` (a copy of raw folder I361-modebox2b-mm5), `mode_box.py` as run (sha256 c69e7c2db6dc,
commit a3856dd72; main's head 6fd2e45c0 adds only the `+1e-15` of k), `mode_drive.py`, `mode_path.py`,
[A_all_modes_box.md](A_all_modes_box.md) Lemma 1. Boxes in e = 1/(D − 2): b1 = [9/10000, 11/10000] (D 911.09 to
10018/9), b2 = [11/10000, 13/10000] (D 771.23 to 10022/11). I did not make the runs. My code is the option `path` of
`mode_box2_check.py`.

**Since closed.** The C^∞ modes below D = 10018/9: Theorem E holds down to D = 10026/13
([A_all_modes_energy.md](A_all_modes_energy.md) sections 6 and 7). `sub_box.py` and both diffs of section 1 are in.

## Verdict

**For b1 and for b2 the two lines hold on the records, and I found no fault in a bound.** Both boxes are *certified* in
the sense of section 6 of the note: for every real D ≥ 10026/13 the operator K has three modes with Re λ > −0.1 (λ = 0,
λ = 1, one real λ > 1.5) and one with Re λ > 1.5. The counts at e = 9/10000 are the second box's, for the same solution:
one center (radius 1.31×10⁻¹⁴, `join41.log`) covers [1/2000, 13/10000], and `poly` puts the polynomials of b1 and b2
2.3×10⁻³² and 1.5×10⁻³² from it. Trusted code: `nk_box.py`, `nk_point.py`, `nk_fixed.py` (the center); `sub_box.py` (not
in main, open point 3); `mode_box.py` c69e7c2db6dc (`fields`, `run`, `sides`) with `mode_path.py`; python-flint 0.9.0,
FLINT 3.6.0; float64 only where the program bounds its rounding. `mode_drive.py` only chooses radii and is not trusted.
**b1 alone:** the same, 57 pieces (0.9668) and 18 (0.9680). **b2 alone:** 61 pieces (0.9657) and 19 (0.9526).

**"Exactly one growing mode" for the C^∞ modes is not certified below D = 10018/9.** Theorem E of
[A_all_modes_energy.md](A_all_modes_energy.md) and its inputs (smooth, disc, `data/mode_energy.csv`,
`data/cone_range.csv`) are stated for D ≥ 10018/9, and its bound on max|c_x| grows with e: rerun it to e = 13/10000.

## What I reran

Exit codes are the programs'; the mutations' follow the first ones. F is `f2b*.npz`, P the box's `poly_b*.json`, R its
records, C its certificate as a json (`mode_box2_check.py cert join41.log`, radius 1.31e-14).

| command | exit | decisive line |
|---|---|---|
| `mode_path.py F R`, 4 lines; `--mutate=drop`, `short` | 0 ×4; 1 ×8 | b1 57, 0.9668 and 18, 0.9680; b2 61, 0.9657 and 19, 0.9526 |
| `mode_drive.py test`; `--mutate=old` | 0; 1 | the old rule 13 and 13 discs, this one 11 and 1 |
| `mode_box2_check.py path F R --re --code` (new), 4 lines; `hash`, `box`, `bigr`, `code`, `drop`, `short` | 0 ×4; 1 ×24 | one hash, box, code; r ≤ 0.13 |
| `review back P`, `node P`, `norms P R --J=30` (36 pieces), both boxes; `box`, `noE` | 0 ×8; 1 ×8 | 3.8×10⁻¹⁵; 2.1×10⁻¹⁶; worst 0.340% |
| `mode_box_review.py cover P R --fields=F --cert=C`, 4 lines; `drop`; C of radius 3×10⁻¹⁴ or of another box | 0 ×4; 1 ×6 | to Im 3.830; "not covered" |
| `poly` against the certified center (7 e), `fields F P`, both boxes; `shift`, `drop`, `bigr` | 0 ×4; 1 ×8 | 2.3×10⁻³², 1.5×10⁻³²; 2.2×10⁻¹⁴ |
| `kbound` (`low`, `w`) and `tails --terms=run` (`--terms=5`), both boxes | 0 ×4; 1 ×6 | k − 1 +1.14%, +1.02%; 5 terms: 55 of 75, 61 of 80 ≥ 1 |
| `mode_box.py sides F J 31` (run's code and main's, 4 lines), `check F 30 17`; `energy`, `half` | 0 ×10; 1 ×4 | the logs' numbers; 1.7×10⁻¹⁵ |
| `review count --a=-0.1 --want=3`, `--a=1.5 --want=1`, e = 9, 10, 11 (b1), 11, 12, 13 (b2) ×10⁻⁴ | 0 ×12 | 3.000000 and 1.000000 |
| `count --want=2`; `noE`; `--b=100` (b1, 9/10000), `--b=110` (b2, 13/10000) | 1 1; 0 0 | FAIL want 2; count 1; 3.000000 |
| `mode_box_review.py weights F` (a = −0.1, 1.5); `tight` | 0 ×4; 1 ×2 | needed 2.5536, La 2.6078 (−2.08%) |

`cover` is run directly (it does not use the center's map). Its `far` needs a second center of the same box with a
larger radius; there is one, so I did not run it. B2_COMPLETE (20:06 UTC) preceded every b2 run on line −0.1.

## 1. mode_drive.py and mode_path.py

**mode_drive.py.** A b2 record, a wrong fields hash, J 60, M2 71 and another code, planted in `mm5_b1_m01_3_k005.jsonl`,
each stop it with "a disc of another run" (exit 1). It does not check N1 or the box string. Its first-gap rule is
stricter than `mode_path.py`'s (a disc counts to `to`, not to l + r), and with the last disc removed it reopens at that
disc's start. b1's line −0.1 has M2 91 on all 57 records (J 72, N1 90, one code); the M2 71 records belong to line 1.5.
**One gap:** `Radius.next` may return 2% above `s.most`,
and `mode_box.py` caps only the radii after the first. For left/2 = 0.1326 it returns 0.1326, where the aliasing weight
1.3 needs r ≤ 0.13 (1/(0.9 − r) = 1.3031). No record has r above 0.13 (largest 0.12999999523), so no line is hit.

```diff
-        return left / 2 / max(1, math.ceil(left / 2 / s.r - 0.02))
+        return min(left / 2 / max(1, math.ceil(left / 2 / s.r - 0.02)), s.most)
```

**mode_path.py** refuses one b2 record among b1's ("pieces of another box"). It accepts, with exit 0: one record with a
wrong fields hash; every file but one with a wrong hash; a file with another code, J 30, M2 11 and radius 1e-15 in its
box string; one record with r = 0.19. It needs one record with the file's hash, one pair of box ends and `re`, and reads
no `box`, `code` or `r` (note section 5). All four lines pass the strict `path`, so the verdict does not depend on it.

```diff
-    assert any(v["fields"] == s.sha for v in rec), "FIELDS.npz made none of the pieces"
+    assert all((v["fields"], v["box"]) in {(f.sha, f.box) for f in fs} for v in rec), "a piece of a field file or box not given"
+    assert all(v["r"] <= 0.13 * (1 + 1e-6) for v in rec), "a disc wider than the 0.13 that the aliasing weight 1.3 covers"
+    assert len({v["code"] for v in rec}) == 1, "pieces of different programs"
```

with `fs = [Fields(f, 10, 5) for f in args if f.endswith(".npz")]`, records from the other arguments. It refuses all
five plants and passes the clean line; I did not run it on a line of two field files.

## 2. The independent operator
`norms` rebuilds the block at the box's center e with J 30 (the program has 72 and 84). It agrees with the records' X
within 0.34% at 36 pieces, among them the three of largest column per line (b1 at Im 3.4327, 2.9788, 3.2889; b2 at
3.2498, 3.6799, 3.5216) and the largest X (4.7×10⁸, 5.1×10⁸). At the box ends the exact norm is 3.3% to 3.96% from the
record's X: X is the center's and the columns cover the box through their polynomial in y, so this is the e-dependence,
no bound. The ends rest on the program alone; my evidence there is `count` (smallest log|det| −7.75 to −7.86).

## 3. The edges and what changed at lower D
`sides` gives the logs' numbers for both codes. 1 − K is Fredholm for Re λ ≥ −0.1: the columns beyond the powers 151 and
harmonics 201 are below 0.2768 and 0.4690 on b1, 0.2891 and 0.5222 on b2. |K| <
1 from b = 99.1 and 104.1 (the printed |K|, 0.9814 and 0.9927, only reflects the step of 1.05 in b). `count` with the
edge at 100 and 110 still gives 3 (default 90).

| quantity | second box (D 1113 to 2002) | b1 | b2 |
|---|---|---|---|
| largest column, Re −0.1 and 1.5 | 0.9657, 0.9491 | 0.9668, 0.9680 | 0.9657, 0.9526 |
| margin to 1 on Re 1.5 | 0.0509 | 0.0320 (−37%) | 0.0474 |
| largest X (block inverse), Re −0.1 | 4.28×10⁸ | 4.75×10⁸ | 5.09×10⁸ |
| largest ‖X′A‖, Re −0.1 | 3.0×10⁷ | 1.72×10⁷ | 1.84×10⁷ |
| lowest ω | 3.8006 | 3.7959 | 3.7912 |
| k − 1 above the need | +1.3% | +1.14% | +1.02% |
| b; Fredholm columns, Re −0.1 | 94.4; 0.2648, 0.4174 | 99.1; 0.2768, 0.4690 | 104.1; 0.2891, 0.5222 |
| J; fields' Ny, Kf; La margin of `weights` | 60; 9, 12; 1.46% | 72; 12, 16; 2.08% | 84; 12, 16; 2.08% |

Shrunk: the Re 1.5 column on b1, the factor k (a bound by rounding alone, −0.16 and −0.12 points of k − 1 per box, so a
lower box may fail it), and the harmonic cut of the edge (0.4174 to 0.5222). The 5-term tails add 1.99 and 5.68 to a
column, so the run's rule is needed more here. No constant or list of e in `mode_box.py` belongs to the old box (no e, D
or Ny appears as a number; J and M2 are arguments; Jf = 150 and Mf = 201 stay above N1 + 2 = 104). The second box's
numbers are from the note, its review and `data/mode_box2_left.csv`. Main's `+1e-15` adds at most 2.44×10⁻⁴, 2.61×10⁻⁴
to a column.

## What I share with the code under review
`path`, `poly`, `fields`, `kbound`, `tails`: file formats, the note's section 4 formulas (written again), the records.
`review`, `cover`, `weights`: `mode_box_review.py`, built from Y and ω of the center; `node` imports `mode_box.Node`.
All share the equations of A_all.md section 1 and the center, so a fault there stays hidden. I recomputed no disc.

## Open points

1. The two diffs of section 1. 2. The C^∞ modes below 10018/9. 3. `sub_box.py` is in no commit of main (it is in the raw
   folder); `poly` shares no code with it, but the note should name it. 4. Not covered: Re λ < −0.1,
   non-spherical modes, complex D, D below 771.23, the region between the lines (Lemma 1 compares counts), even
   harmonics. **I would withdraw the claim if:** a rerun of a disc gives a column of 1 or more; `count` gives other than
   3 or 1 at an e of a box, or a determinant vanishes on a line; `join41.log` does not reproduce its radius or box; or
   the second box's lines are withdrawn.

## Proposed section 7 for A_all_modes_box.md

> **7. The third and fourth boxes: D from 10026/13 to 10018/9.** For every real D ≥ 10026/13 = 771.23… the solution has
> exactly one growing spherical mode among those that K counts (*certified*), on the boxes [9/10000, 11/10000] and
> [11/10000, 13/10000] of e. At e = 9/10000 the counts are 3 and 1 by section 6, for the same solution: one center
> (radius 1.31×10⁻¹⁴, `join41.log`) covers [1/2000, 13/10000], and the polynomials of both boxes lie 2.3×10⁻³² and
> 1.5×10⁻³² from it (`mode_box2_check.py poly`). Lemma 1 holds on each box, so its counts are those of its left end. The
> lines Re λ = −0.1 and 1.5 are covered by 57 and 18 pieces (0.9668, 0.9680) on the first box and 61 and 19 (0.9657,
> 0.9526) on the second, made with `mode_box.py` sha256 c69e7c2db6dc at J 72 and 84, M 31, from fields of radius
> 2×10⁻¹⁴. Below D = 10018/9 the C^∞ modes are not covered, since Theorem E is not rerun there.
