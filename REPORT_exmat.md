# REPORT: #1326 matrix step for solution 2 at D = 4, 280 groups

Branch wip/i1326-exmat, tip of the work f92477027 (this report is a last commit on top, `REPORT_exmat.md`). Raw:
choptuik-large-d-raw2 `I1326-exmat-dh610/`, commits 900cb5f5 and 5c663ba8 (logs of the rerun checks). Run 2027-01-01
09:22 to about 15:45 UTC, dh610-fedora.

## Verdict

**The closing test fails with the enclosed b.** (Corrected after t5's review: the first version of this report tested K₂
= 2L/ρ only, 1% of K₂.) With the part of K₂ from the change of T (notes/SECOND_EXISTENCE_PROOF_STEPS.md section 7),
recomputed by `cone_matrix.py close`:

| 4 S² K₂ ε | S float (5.199×10⁵) | S plus margin (2.079×10⁶) |
|---|---|---|
| 2L/ρ only (K₂ 4.15×10⁹) | 1.7×10⁻³ | 2.7×10⁻² |
| T part, b estimated 1.887×10³ (K₂ 3.516×10¹¹) | 0.143 | 2.29 |
| T part, b enclosed 2.121469×10⁵ (K₂ 8.686×10¹²) | 3.53 | 56.5 |

Z1 = 7.2×10⁻⁴ (composed). The test also rests on float64 estimates (L, K₂, cut, tail), and the evaluation noise of B
(151 times the bound on group 275) is in no bound. Status: *numerical evidence*; no sentence says the solution is
proved.

## Commits (wip/i1326-exmat)

```
f92477027 notes: correct the cost table and the noise paragraph of the matrix note
81fd3306c notes: add SECOND_EXISTENCE_D4_matrix, the matrix step at 280 groups
d5053c648 rt: add the matrix step's tables and the node-count noise check
20d25e643 rt: bound the half-echo product by the proof's composition
afb525dfe rt: add the cost table and the longdouble stop to cone_matrix.py
8633683d0 rt: add mult, scheck and close to cone_matrix.py
bcdfe96fa rt: add the chain, S sweep and Z1 parts to cone_matrix.py
4a936e766 rt: add cone_matrix.py, certified orbit windows and group propagators
```

## Stages

1. **Cost.** Substep at n_c 550: 59 to 84 s, order 38, 0.86 GB; forecast for all windows 22.6 to 30.8 CPU h. Run: groups
   39.8 CPU h (about 4 h on 10 processes, 09:49 to 13:50), sweep 1066 s wall, Δ and Z1 2463 s wall on 10 threads. Far
   under 500 h. 140 groups not run.
2. **Known case.** Solution 1, 35 groups: S 3.07×10⁴ (n_c 200) and 3.15×10⁴ (n_c 400), as the note's 3.1×10⁴; L = 590,
   the note says 410 to 490.
3. **Matrix step.** 280 groups, each in its own file; a stop loses at most one group; the sweep writes one file per
   column and restarts.
4. **Classes.** Section 4 of notes/SECOND_EXISTENCE_D4_matrix.md.
5. **Closing test with controls** (below).
6. **Missing for a proof:** section 5 of the same note (noise of B, certified evaluation of the orbit coefficients and
   DN, time interpolation of B, L on E_η* and the T part of K₂, S from V instead of P, the certified inverse A, the cut
   at n_c and the tail, the flow/field equivalence, the mode count, Lemma 21's ball).

## Commands, exit codes, decisive lines

All from `solver/rt` with `/home/nathan/Source/venv-1236/bin/python cone_matrix.py`, `--nc 550 --G 280 --k1 400` unless
noted.

| command | exit | decisive line |
|---|---|---|
| `orbit` then `check` | 0 | joints 3.55e-15, T differs 8.93e-09, PASS |
| `check --mutate=shift` | 1 | |
| `gcheck --nc 100` (rerun 15:43 UTC, logs in raw `logs/rerun/`) | 0 | largest difference over the bound -1.5e-17, 0 entries over; `--mutate=smallbound` 1 (28372 entries over), `order` 1 |
| 280 × `group` | 0 | largest maxD 2.95e-11, tails ≤ 7e-18 |
| `chain` | 0 | 22 s, largest \|P(G,0)\| 3.586e+05 |
| `mult` | 0 | 64392.244 878.336 72.443 3.6857 1.0, 1.25e-06 from the float orbit; `--mutate=dropgroup` 1 (5.0e-02) |
| `sweep --procs 10` | 0 | 280 columns, 1066 s |
| `ssum` | 0 | S_float 5.199e5, S_plus_margin 2.079e6, worst c 253 |
| `scheck` | 0 | four groups by the definition, ≤ 9.2e-12 apart; `--mutate=halved` 1 |
| `stest` | 0 | sweep against the definition 1.47e-16; margin 4.6e-8 covers the 9.1e-13 error; `dropsub` 1, `nomargin` 1 |
| `ztest` | 0 | entries of \|V − P\| above the bound: 0; `first` 1, `swap` 1 |
| `z1` | 0 | composed 7.222e-04, absolute first 0.1259, 2463 s |
| `interp` (group 275, 8/14/20 nodes) | 0 | differences 1.5 to 1.9e-7, 151 times D; `--mutate=same` 1 |
| `close --tlog tpart_plain2.log` | 1 | 4 S²K₂ε = 56.5 with the T part, b enclosed, S + margin; reason printed |
| `close` with `mult_dropgroup.json` / `--mutate=orbit` / `--mutate=halved` / `--mutate=nottpart` | 1 each | each adds its own reason: multipliers; 2Sε > ρ; S vs definition; K₂ against the note's table |
| `cost` | 0 | 285 rows |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, `check_la_sites.py` | 0 each | |
| `check_numbers.py --selftest` | 0 | |

## Not done

- The 140-group run (forecast: fails); not run, so not scored.
- A bound for the evaluation noise of B; certified arithmetic for the orbit coefficients and DN; a bound for the time
  interpolation of B.
- S from the exact maps V (needs Δ(c, b) for all c, b); a certified A; directed rounding; second-order terms of the
  margins.
- K₂'s T part; L on E_η*; the comparison-flow tail replaced by certified tails; the mode count.
- Investigating the 5.5×10⁻⁷ difference of the certified windows and the float orbit.
- The 280 group matrices (5.1 GB) and the chain products are not in the raw repository (it is at 3.9 GB); hashes are.

## Wrong or uncertain in the notes

1. SECOND_EXISTENCE_D4.md table (line 88): L for 35 groups "410 to 490"; `cone_ball.py` and `data/exist2_ball.csv` give
   590.2.
2. The same note: the float64 orbit "about 10⁻⁹"; the certified windows differ from it by 5.45×10⁻⁷ at 35 nodes (T by
   8.9×10⁻⁹).
3. `cone_linear.py` leaves Δ out of its composition sum (found by wip/i1326-exgaps); `cone_matrix.py z1` has it
   (`delta_recursion`, planted test `ztest`). Its S table is unaffected (the matrices P); the Z1 of `cone_linear.py` at
   280 groups was never made, so the size of the missing term there is not known.
4. F1419 says Z1 3e-4 and a ball of 5.6×10⁻⁷; the first is 7.2×10⁻⁴ composed here (same order), the second is the
   140-group ball (280 groups: 3.16×10⁻⁶).
5. Task and notes do not mention `solver/proof/cone_cert_*.py` (group propagators with rounding bounds); I found them
   late and reused them.
6. `ball.log` of an earlier session says no ball closes at ρ = 10⁻⁵ for 35 groups, while the note says it closes there;
   the rerun at 10⁻⁴ passes (`ball_s1_g35.log`); the 10⁻⁵ case was not re-verified. The FAIL at 10⁻⁵ for 35 groups seen
   in an earlier session was not re-verified.

## Relations and findings

- R228 (existence of solution 2 at D = 4): **sharpens**. New wording: "All constants computed for solution 2 at D 4 with
  280 groups close with float64 New wording: "Solution 2 at D 4 with 280 groups: S 5.2×10⁵ and Z1 7.2×10⁻⁴, but 4 S² K₂
  ε is 3.5 (S float) and 57 (S plus its margin) once K₂ has the part from the change of T, with the enclosed b; with the
  estimated b 0.14 and 2.3. The closing test fails. L and K₂ are float64 estimates, and the evaluation noise of B is in
  no bound. No existence is proved."
- F1419: **sharpens** (its closing claim needs the T part): confirms the order of Z1 and sharpens its cost (about 50 CPU
  h, not 90).
- New rows without id: (a) the evaluation noise of B on the weighted norm does not shrink with more time nodes (maps
  differ by 151 times the bound on group 275); (b) S's first-order rounding margin is 1.4 times S at 280 groups; (c)
  `cone_linear.py`'s composition misses Δ.

## Proposed findings row (status word included)

Solution 2, 280 groups: Z1 (composed) 7.2e-4 and S 5.2e5, but the closing test 4 S^2 K2 eps FAILS once K2 has the
change-of-T part: 3.5 (S float) and 57 (S plus margin) with the enclosed b, 0.14 and 2.3 with the estimated b. B's
float64 evaluation noise (151 times a group bound) is in no bound. Numerical evidence.

## Proposed issue comment

The matrix step ran for solution 2 with 280 groups (branch wip/i1326-exmat, raw I1326-exmat-dh610 at 5c663ba8;
notes/SECOND_EXISTENCE_D4_matrix.md). S = 5.2×10⁵, Z1 = 7.2×10⁻⁴ (composed). With the T part of K₂, 4 S² K₂ ε = 3.5 (S
float) and 57 (S plus margin) with the enclosed b: the closing test FAILS; with the estimated b it is 0.14 and 2.3. L
and K₂ are float64 estimates, and the evaluation noise of B (151 times the bound on group 275) is in no bound: scaled
in, Z1 is 0.109 composed. Numerical evidence; nothing is proved. Discrepancies in the notes: L for 35 groups (590, not
410 to 490) and the float orbit's distance from the certified one (5.5×10⁻⁷).
