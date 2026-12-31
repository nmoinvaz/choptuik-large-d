# #1331 round 5: the narrowed critical point of solution 2's data does not follow solution 1, it ends on the uniform collapse

Bars missed: the mode count of the uniform collapse (not made), a bisection on another grid (not made), floor ×1.05 and
J 120 controls (floor control's dd bisection found no change of side, J 120 not started), the exponent on four decades
of b (b not narrowed), the line of five starts, and D 8 (no start here).

## Result (numerical evidence)

The three points asked after the first verdict (notes/WHICH_SOLUTION.md, 12.8):

1. **Growing modes of the uniform collapse at D = 12: not counted.** No linearization was made and no literature on the
   mode count was read. The runs show one rate, .909 = n/(n + 1). Two families (a, c), tuned in one number each, give no
   cap of the leaving size as the bracket narrows (3.2 to 3.6 decades), which is what one tuned direction looks like,
   not a count. Open.
2. **Does the time on it grow like ln(1/\|p − p*\|)? Yes, on both sides.** c: slope 1.16 ± .07 below (4 runs, ± is the
   leave-one-out half range) and 1.06 ± .04 above (4 runs); a: 1.04 and 1.09 from two points per side. Closed form
   1/λ = 1.10. The fade end stays on it too, and it forms no horizon. Since (1) is open, two critical solutions at
   D = 12 are not claimed.
3. **Grid: partly.** The runs match the exact uniform collapse to 2e-7 (c fade end) at the closest approach, 3e-6 (c
   collapse end) and 2e-6 (a fade end), and the rate is .9091 against .90909. s_leave keeps falling as |p − p*| falls
   over 3.2 decades, with no floor. A run at J 60 with the same p fades after the same four peaks (fourth peak .06600
   against .06593): p* moves with J, so a stay on another grid needs its own bisection, **not done**.

- **Half echoes on solution 1: zero**, for the critical runs of a, b and c. No peak is at .0545 and no echo at 2.3892.
  Solution 1's own data hold both for 16 half echoes (r53: 20 peaks fade end, 19 collapse end).
- **Shared before parting: 3 half echoes (4 peaks) of solution 2's own echo**, period 2.9026, half period 1.4513.
  They part at the 5th peak:

| pair | width | run folder | shared peaks | fifth peak, fade end | fifth peak, collapse end |
|---|---|---|---|---|---|
| b | 8.5e-17 | `r52` | .07666 .07521 .06969 .06476 | .03488 | .41481 |
| c, old | 9.4e-14 | `r55` | .07658 .07486 .06969 .06593 | .03802 | .40012 |
| c, narrowed | 4.6e-17 | `r62` | .07658 .07486 .06969 .06593 | .03802 | .41148 |
| a, old | 1.1e-10 | `r55` | .07659 .07486 .06969 .06686 | .04207 | .41277 |
| a, narrowed | 5.4e-14 | `r62` | .07659 .07486 .06969 .06686 | .04207 | .40989 |

- **What the narrowed critical run does after the parting:** it stays on the uniform collapse (flat FRW, a =
  |T|^(1/(n+1)), rc = 1/√(2(n+1)) = .213201, b = .513168). Narrowing lengthened the stay: c from 2 decades of s to 5 (rc
  within 1.2 %, `r62/table_c.txt`), a from 1 decade to 5 (`r62/table_a.txt`, `r62/table_a_old.txt`). The growth rate of
  the difference of the two ends is .909 = n/(n+1) on both.
- **Exponent of the leaving size, c, 4 runs per side:** 1.1625 ± .0651 below (3.20 decades) and 1.0587 ± .0446 above
  (3.38 decades); ± is the leave-one-out half range, a spread over runs, not an enclosure (forecast 1.10 ± .03). The
  1.10 forecast was inside .06 above (-.041) and missed it by .002 below (+.062). a, two points per side: 1.04 and 1.09,
  no error bar.
- **Open:** floor ×1.05 (threshold moves from −1.36e-9 to about −3.1347e-6 in float64; dd bisection stopped twice, `fix:
  no change of side`), J 120, b narrowed, the line of starts between solution 1 and b, D 8.

## Commits (branch wip/i1331-cutpick, tip below)

114dfba32 and aadead674 (side rule, audit), cd3aa9b9d, 97987fd9d, 03c9504da (notes sections 8 to 10), c8e499a1f,
4dc6a6d00, dbcc5d118, a406b865b (final-outcome side, q auto, run tables), 08302c098, cdfd3b43c, 4a4d2e3e3 (tuned table,
dropped again), 888291414 (jump test), 66dffaea9 (plateau at equal s), 8dbd0428b (uniform collapse in closed form),
0bf5c12f2 (leaving size), 289abbda4 (LIT_REVIEW addendum), 52776c788 (notes section 12 and the verdict), c48374d23 (the
three questions and the four-run fit) (slope script and the ladder), 7d2b672f0 (J 100 run), d692b7bd0 (SOFTWARE.md
count), and this report on top. Raw: `I1331-cutpick-dh370` in the second raw repository, commit 74364ef7 (the report
copy there is the draft of this one).

## Commands and exit codes

| command | rc | decisive line |
|---|---|---|
| `one_strength.py fix` on b, c, a (r47 to r49), then c and a narrowed (r58) | 0 | widths 8.5e-17 (b, 07:09), 4.6e-17 (c, 12:09), 5.4e-14 (a, 12:26) |
| `scripts/r4_trace.sh` ends of the pairs (r50, r52, r55, r62) | 0 | table above |
| `one_strength_plateau.py table r62/s2_c_lo.npz r62/s2_c_hi.npz` | 0 | rows 1e-6 to 1e-10 have rc .21335 to .21277 |
| `one_strength_plateau.py table r62/s2_a_lo.npz r62/s2_a_hi.npz` | 0 | rows 1e-6 to 1e-10 have rc .21519 to .21084 |
| `one_strength_exponent.py fit r62/pstar_c.txt ...` | 0 | below 1.1625 (± .0651, 4 runs, 3.20 decades); above 1.0587 (± .0446, 4 runs, 3.38 decades) |
| `one_strength_slope.py slope r62/exponent_c.txt` | 0 | slope 1.168 and 1.054 (two points per side, before the ladder) |
| `scripts/checks.sh r63` (`one_strength.py check`, plain and three mutations) | 0, 1, 1, 1 | plain passes, floor, drop, noise exit 1 |
| selftests and mutations of `one_strength_jump.py`, `_plateau.py`, `_exponent.py`, `_slope.py`, `one_strength.py sidecheck` | 0 and 1 | `r63/selftests.log` |
| `check_csv_makers.py` and `--mutate=plant`, `stale`, `gone` | 0, 1, 1, 1 | 1096 tracked CSVs |
| `check_la_sites.py` (in `solver/proof`) | 0 | 3215 sites exempt |
| `wrap_prose.py --since origin/main` | 1 | AGENTS.md has 1 over-long line, not mine; `notes/WHICH_SOLUTION.md` and this report are clean |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py write` and `check` | 0 | 0 broken links, check: pass |

## Not done

- A finer-grid test of the stay: it needs its own bisection at that J (about 13 halvings, a J 60 run to s = 3e-12 took 6
  min). The same p at J 60 fades after the four shared peaks (`r64/table_J60.txt`). The same p at J 100 also fades,
  after the same four peaks and a fifth of .03991 (`r64/table_J100.txt`).
- The growing modes of the uniform collapse at D = 12. No linearization, no literature read. Open.
- Floor ×1.05 and J 120 controls. Floor ×1.05 moves the threshold, so a same-p control is invalid (all ends fade after
  4 peaks, `r56`, `r59`); its dd bisection returned `no change of side` twice (`r60`, rc 1, 12:01 and 13:27 UTC).
- The exponent on four decades or more on b. b was not narrowed. The fits on c cover 3.2 and 3.4 decades.
- The line of five starts (`scripts/mixbase.py`, selftest passes, no runs).
- D 8: no D 8 start exists in this folder, so the forecast (r .92582, rate .85714) was not tested.

## Wrong in the notes

- `notes/WHICH_SOLUTION.md` kept an old Summary, "the method does not decide the question", whose bullets rested on void
  bisections (section 10). It is replaced by the verdict above. F1332 ends with "The question of F1326 is open", which
  this round answers only for solution 2's data.
- `wrap_prose.py --since origin/main` flags AGENTS.md (1 prose line over 120 at this base, 0 at origin/main): not mine.
- `no_echo_every_D.py`, pointed to earlier, is not the file for the D 8 check.

## Proposed findings row (successor to F1332; numerical evidence)

```
Data started near solution 2 at D = 12 (a, b, c, tuned to 4.6e-17 to 5.4e-14): the critical run's ends share 3 half echoes of solution 2's echo (2.9026), part at the 5th peak, then stay 5 decades of s on the uniform collapse (rc .2132, b .5132), not on solution 1 (16 half echoes held by its own data). The stay's time grows as ln(1/|p-p*|), slope 1.16 and 1.06 vs 1.10. Modes not counted.
```
Status: *numerical evidence*.


## Proposed issue comment

On solution 2's data (a, b, c, D = 12) the tuned critical run follows solution 2's echo for 3 half echoes and then the
uniform collapse for five decades of s. It stays on solution 1 for zero half echoes. Solution 1's own data hold 16 half
echoes. The time on the uniform collapse grows with ln(1/|p − p*|) on both sides (slope 1.16 and 1.06, closed form
1.10). Open: the number of growing modes of the uniform collapse (so two critical solutions at D = 12 are not claimed),
a bisection on another grid, floor ×1.05 and J 120 controls, b narrowed, the line of starts. Branch wip/i1331-cutpick
d692b7bd0 (this report on top), notes/WHICH_SOLUTION.md section 12.
