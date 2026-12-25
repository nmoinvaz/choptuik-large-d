# #361 range 4: every real D from 200 to 299.6 (desktop-pc, 24-25 December 2026)

## Verdict

`nk_box.py join` closes on [21/6250, 1/198] of e = 1/(D - 2): one solution for every real D from 200 to 6292/21 = 299.6,
and it is the third range's solution. Z = 0.9589, C = 5.66e9, r = 7.11e-13. Certified, by one program below D 240.1,
not reviewed. The smallest D covered by a range is 200.

Single dimensions close further down: D = 175 (Z 0.9476) and D = 150 (Z 0.9575, J 84). These are points, not a box.

## The box from D 200 down to 175 is running

| item | value |
|---|---|
| unit | `runner5.py`, pid 43856 (started by WMI, outside any session) |
| logs | `D:/choptuik-361box5-out/logs/runner5.log`; at the end `logs/b5-step5.log` |
| expected end | about 00:00 UTC on 26 December (23:00 to 01:00) |
| setting | [1/198, 1/173], N 61, dN 170, K 10, J 76, M 31, M2 141, d1 28; 61 samples, 4 controls, 8 processes |
| stop rule | a sample with Z over 0.99, over 7800 s or a nonzero exit ends the run; the reason is in `logs/STOPPED` |
| after the last sample | `step5.sh`: join, both controls, record, cover with range 4, compare; each with its control's rc |

- N and dN come from the probe: the ellipse bounds are finite up to R = 10 and give 0.9626 on the box at N 61
  (0.9917 at N 49). tau at the middle node, dN 170: tau_F 8.7e-21.
- The forecast is `forecast.md`, in raw folder I361-box5-win2 with the scripts: Z 0.963 +- 0.008, r 1.1e-12 (x/ 2),
  Delta(175) 1.702296195606 and Delta(200) 1.695088752462, each +- 5e-13.
- **Memory.** A sample held 3.2 GB two minutes in; the peak may reach 4.3 GB, so 8 of them may need 34 GB, over the
  brief's 32 (53 GB were free). `echo 7 > queue/procs.txt` holds it at 7 from the next start.
- The stop rule's Z was tried on range 4's samples: nothing above its bar, and with the bar at 0.9 it fires.

## Numbers (from data/nk_box4.json and the logs in raw folder I361-box4-win2)

| quantity | value |
|---|---|
| Delta(200) | 1.695088752462 +- 5.3e-13 |
| Delta(6292/21) | 1.678214217364 +- 8.1e-13 |
| join to range 3 at e = 21/6250 | centers 3.45e-20 apart, only one zero within 6.00e-11 |
| full solver and section 6 | 225 rows, 0 outside |
| second program, D 240.1 to 299.6 | 22 shared interval parts meet, no gap, omega differs by at most 2.6e-25 |
| controls | center Z 22773, inverse0 Z 331978, both exit 1 |

## Text for section 7 of proof/A_all.md (not committed, by t5's order)

**The fourth box, [21/6250, 1/198], every D from 200 to 6292/21 = 299.6.** K = 12, J 76, M 31, center 130, 71, M₂ 131,
matrices to the power J + 28, N₀ = 300 and 55 nodes; the inverses at the 12 nodes were made with M₂ 33
(`data/nk_box4.json`; the bounds at its nodes are the rows of `data/nk_box_nodes.csv` with box 4). N₀ is 300 and not
240: the τ of X′F has to be smaller here, and at N₀ = 240 the box does not close.

| part | at the nodes | on the box |
|---|---|---|
| near columns and ω | 0.8261 | 0.9589 |
| high powers | 0.6959 | 0.6959 |
| high harmonics | 0.9499 | 0.9499 |
| X′F | 5.54×10⁻¹⁵ | 1.46×10⁻¹⁴ |

C = 5.66×10⁹ and r = 7.11×10⁻¹³, so Δ(200) = 1.695088752462 ± 5.3×10⁻¹³ and Δ(6292/21) = 1.678214217364 ± 8.1×10⁻¹³
(exit 0). The run used `nk_box.py` and `nk_point.py` at 127a62bd8. Since 93c1f3b11 they bound the high harmonics by the
rows they land in (A_all_second_review.md, section 2; link it when pasting) and assert E's contraction constant on its
whole ball. The commands are in `nk_box_record.py`'s docstring. *Status:* certified by one program below D 240.1, not
reviewed.

*E on its ball.* For this box the program's own assert carries the claim, not `nk_box.py margin`: every `State` in
`nk_point.py` computes the constant on the whole ball and asserts that it is at most q (with 1 + 10⁻⁹), and `Exact`
drops a weight whose state fails. So every ball the samples used has it. `margin` measures how far under: at 10 of the
55 nodes (0 to 3, 16, 27, 32, 38, 41, 54) the largest rise is 1.00082305, and the program asserts at every node that it
is below 1.02.

*Controls:* `--mutate=center` gives Z = 22773 and `--mutate=inverse0` Z = 331978 (both exit 1).

*One branch, and the comparisons.* At D = 299.6 its center is 3.5×10⁻²⁰ from that of the third box, whose zero is the
only one within 6.0×10⁻¹¹. So it is the same branch (`nk_box_join.py`, exit 0; `--mutate=shift`, exit 1). The third
box's polynomial was rebuilt for this from its centers, computed again; its ω coefficients agree with
`data/nk_box3.json` to within 4×10⁻¹⁸. The 224 rows of the full solver in the box, and section 6's certificate at D =
200, agree within r plus their errors (`nk_box_compare.py`, exit 0; `--mutate=shift`, exit 1). From D 240.1 to 299.6 the
second program (`nk_box_second.py`) certifies too: its ω and this one differ by at most 2.6×10⁻²⁵ there, far inside both
radii, so the enclosures of Δ meet at every D they share.

## Ranges 1 to 3 and "*E on its ball*" (a correction to "the assert carries it for all four")

The records of ranges 1 to 3 were made with `nk_point.py` at 6efbc32e1 and 93c1f3b11, which have no such assert. For
them `nk_box.py margin` carries the claim: its states run at a version that asserts, over all the weights `nk_point.py`
may take. t5 gave their largest rises as 1.00003, 1.00008 and 1.0004; I did not see those logs. Proposed text in place
of "(running; no result yet)" in that paragraph:

> `State` in `nk_point.py` computes the constant on the whole ball and asserts that it is at most q, so since 83eee7bdd
> every ball in use has it, and range 4's samples ran with the assert. The samples of ranges 1 to 3 predate it;
> `nk_box.py margin` gives their largest rises, 1.00003, 1.00008 and 1.0004.

**The assert can fail.** A copy of the frozen code with q / 1.02 in the assert stops node 0 with `AssertionError` (exit
1, `assertq.log`). It printed q₁ = 0.12119626084846222 against q/1.02 = 0.12119626084846225: at that first state the
ball is so small that the true rise is below float64, and it fired through the assert's 1 + 10⁻⁹. So the test shows the
line can raise, not that it has caught a rise. A weight whose state fails does not stop a sample: `Exact` catches the
`AssertionError` and drops the weight.

## What it took

- The first gate failed twice. At the default `dN` 30, tau was 25. At the third range's `dN` 110, tau_F at the middle
  node was 5.2e-11 and X'F on the box 1.4e-10, against the 1.5e-13 Lemma 2 allows. tau_F falls 38-fold per 20 of `dN`,
  down to 9.2e-16 at 170, with no floor. My forecast F6 had left tau_F out.
- N = 41 nodes do not close (1.086 on the box): the E equation's bound is finite only up to ellipse 5 on this width.
- M2 is 131, not the 141 of the D = 200 point, for cost. High harmonics 0.9499 at D = 200 is what M2 sets.
- 59 jobs, mean 50 min, largest 3442 s and 3.84 GB, on up to 8 processes, 04:59 to 11:40 UTC.
- The point D = 200 alone: J 76, M 31, M2 141, Z = 0.8447, Delta 1.6950887524622 +- 3.70e-14 (`pts/d200.json`,
  `logs/cert200.log`); the old program gave Z 0.8856. Forecast F2 was in on every part but high powers (out by 0.001).

## Points below D = 200 (not a box)

| D | J, M2, d1, dN | block | next to block | high powers | \|mu\| > M2 | omega | Z | R | C | r | time | GB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 200 | 76, 141, 28, 30 | 0.1337 | 0.8261 | 0.6957 | 0.8447 | 9.6e-3 | 0.8447 | 5.54e-15 | 5.57e9 | 7.13e-14 | 3221 s | 4.18 |
| 175 | 76, 141, 28, 30 | 0.1436 | 0.9076 | 0.7392 | 0.9476 | 1.1e-2 | 0.9476 | 8.80e-15 | 8.97e9 | 3.36e-13 | 3957 s | 4.18 |
| 150 | 84, 171, 28, 30 | 0.1562 | 0.9575 | 0.7645 | 0.9089 | 2.0e-2 | 0.9575 | 1.72e-14 | 1.70e10 | 8.09e-13 | 7148 s | 6.56 |

M = 31, centre 130, 71. No bound refused. Delta = 1.6950887524622 +- 3.7e-14, 1.702296195606 +- 3.5e-13 and
1.711867026614 +- 4.7e-13; each agrees with the full solver's row (`pts_compare.py`, exit 0; `--mutate=shift`, exit 1).
What grows toward lower D is the column next to the block: its power cut goes 0.12, 0.19, 0.24, and J 84 does not stop
it. The other parts have room or are set by M2.

`nk_low_points.csv` (`pts_csv.py`, also in the raw folder):

```
D,J,M,M2,d1,dN,block,near,high,wide,omega,Z,C,r,Delta,seconds,GB
175,76,31,141,28,30,0.1436,0.9076,0.7392,0.9476,1.1e-02,0.9476,8.97e+09,3.36e-13,1.702296195606 +- 3.45e-13,3957,4.18
150,84,31,171,28,30,0.1562,0.9575,0.7645,0.9089,2.0e-02,0.9575,1.70e+10,8.09e-13,1.711867026614 +- 4.63e-13,7148,6.56
```

Records: `points_below_200.tar.xz` (`pts/d175.json`, `pts/d150.json`) with `pt175.log` and `pt150.log`, in raw folder
I361-box4-win2.

**Forecasts.** F2 (D = 200) was in but for high powers by 0.001. F5 (D = 175, 150) had the closing right and the column
next to the block too low (0.875 and 0.90 for 0.908 and 0.958). F6 missed tau_F. F8 was in but for Z + C r by 0.0002.
F11 put the rise at 1.001: the nodes near D = 200 give 1.000001, those toward 299.6 up to 1.0005.

## Commits (wip/i361-box4; raw folder I361-box4-win2)

| commit | what |
|---|---|
| d2e6d68c8 | `nk_box_record.py`: write a box certificate's record from its run |
| 1296602f5 | `nk_box_record.py`: the commands that made range 4, in its docstring |
| 79c120652 | `data/nk_box4.json` and the 55 rows of `data/nk_box_nodes.csv` |
| d2ab2db24 | SOFTWARE.md: the folder's script count |

Base 127a62bd8. Nothing was rebased; the report is a last commit of its own.

## Commands, exit codes, decisive lines

Run from OUT/code, the frozen copy of solver/inner_conv at 127a62bd8; full command lines are in `queue/jobs.jsonl`.

| command | exit | line |
|---|---|---|
| `nk_point.py` centers of the 12 nodes of range 4 | 0 (12) | `goal=1e-27` |
| `nk_box.py inverse`, 12 nodes; `poly` | 0 | `Chebyshev coefficients` |
| `nk_box.py sample ... 55 i`, 55 nodes and 4 control ends | 0 (59) | logs `box4b-s55-*` |
| `gate.py` on samples 0 and 27 | 0 | `Z 0.9589 ... Z + C r = 0.9628`, `PASS` |
| `gate.py ... spoil` | 1 | `DOES NOT PASS` |
| `nk_box.py margin ... --procs=4` | 1, killed | nodes 0 to 3, then stopped on t5's order |
| `margin_nodes.py`, nodes 16, 27, 32, 38, 41, 54 | stopped by me | `largest rise 1.00082305` (node 32) |
| assert with q / 1.02, `sample ... 55 0` | 1 | `AssertionError` |
| `nk_box.py join` | 0 | `CLOSES: every real D from 200 to 6292/21` |
| `nk_box.py join --mutate=center` | 1 | `DOES NOT CLOSE` |
| `nk_box.py join --mutate=inverse0` | 1 | `DOES NOT CLOSE` |
| `nk_box_join.py` range 3, range 4 | 0 | `one solution on both boxes` |
| `nk_box_join.py ... --mutate=shift` | 1 | `NOT SHOWN` |
| `nk_box_compare.py data/nk_box4.json` | 0 | `225 rows, 0 outside` |
| `nk_box_compare.py ... --mutate=shift` | 1 | `225 rows, 225 outside` |
| `meet.py` | 0 | `0 where the enclosures do not meet, no gap` |
| `meet.py --mutate=shift` | 1 | `22 where the enclosures do not meet` |
| `nk_box_probe.py spot` | 0 | `PASSES: nothing above its bound` |
| `nk_box_probe.py spot --mutate=half` | 1 | |
| `nk_point.py` at D 200, 175, 150 | 0 | `CLOSES: D 150 J 84 ...` |
| `pts_compare.py`; `--mutate=shift` | 0; 1 | `0 outside or missing`; `3 outside or missing` |
| `nk_box_record.py 4 ... --check` | 0 | `are what ... gives` |
| `nk_box_record.py 4 ... --check --mutate=z` | 1 | `ARE NOT` |
| `wrap_prose.py --since origin/wip/i361-convergent` | 0 | `0 of 215 files gained prose lines` |
| `proof_status_lint.py` | 0 | `0 lines listed` |
| `check_links.py` | 0 | `0 broken` |
| `make_doc_index.py write`, `check` | 0 | `check: pass` |
| `solver/proof/check_la_sites.py` | 0 | `0 left` |
| `check_csv_makers.py` | **1** | two CSVs of the base, see below |

## Not done

- No closed box below D 200 yet: the one from 200 to 175 is running (above).
- The text above is not in proof/A_all.md. No review.
- `X.npy` (1.17 GB) is not stored; its sha256 is. Running the join again needs it rebuilt bit for bit.
- The third range's polynomial the join used is rebuilt, not the run's own file.
- `nk_box.py margin` on range 4 did not run to its verdict: 55 CPU-min a node, about 50 core-hours in all. t5 stopped it
  and took the assert. Its `--mutate=tight` was not run.

## Found wrong or stale (not edited)

- proof/A_all.md section 7, "*E on its ball*": says `nk_box.py margin` is running with no result. `State` has asserted
  q on the whole ball since 83eee7bdd, so this run checked it at every node.
- `plot_ranges.py`'s footnote says the runs were on Apple M5 Pro and Linux x86; range 4 ran on Windows.
- `check_csv_makers.py` fails at the base 127a62bd8 on `theorem_A_frequencies.csv` and `trunc_cut.csv`, which I did not
  add; later commits on wip/i361-convergent name them.
- Section 15 of proof/A_all_box_second.md is on wip/i361-box-lower2 and not on wip/i361-convergent, so the text above
  does not link to it.

## Proposed findings row

> `nk_box.py` certifies the first echoing solution for every real D from 200 to 299.6 (Z 0.9589, r 7.1e-13, 55 nodes, J
> 76, N0 300), one branch with the range above; Delta agrees with 224 solver rows, and on 240.1 to 299.6 with the second
> program's boxes. D = 175 and 150 close as points. *Certified*, by one program below 240.1, not reviewed.

## Proposed issue comment

> The proof for a range of dimensions now reaches D = 200: every real D from 200 to 299.6 (certified by one program
> below D 240.1, not reviewed).
>
> | scenario | result |
> |---|---|
> | every real D in [200, 299.6] | one solution within 7.1e-13 of the center polynomial |
> | at D = 299.6 | the same solution as the range above |
> | D = 240.1 to 299.6 | the second program's enclosures of Delta meet these |
> | D = 175, D = 150 | certified as single dimensions |
> | faulty center or inverse | does not close |
