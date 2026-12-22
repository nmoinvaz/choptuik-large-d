# REPORT #1326 slope run (dh610-fedora, finished 2026-12-23 00:00 UTC, start about 21:24 UTC 22 Dec)

## Verdict

The second solution's 1/n slope in the M-harmonic truncation is **Δ₁ = 17.9907 at M = 3 and 16.2714 at M = 5** (ω₁ = −53.2788, −46.0244). Status: numerical evidence, truncated at M. No M = 7 value exists, because no M = 7 second zero does (#1272 stalled). The two values lie on either side of the 16.90 ± 0.18 that Δ(1291) = 1.509092157645 and Δ* = 1.49603 ± 0.00014 ask of Δ₁ (16.84 + 0.06 from the 1/n² term at the known solution's Δ₂/Δ₁ = −4.74), as the known solution's M = 3 and 5 values (9.886, 10.402) lie on either side of 10.375. That is consistent with a match and does not confirm one.

Branch `wip/i1326-slope`, tip 2e973dd4 before this report's commit.

## Commits

| hash | title |
|---|---|
| ed257066 | inner_pert: add first_order_mp.py, omega_1 at 256 bits in one shot |
| e55fb811 | inner_pert: add --inttol and --N to first_order_mp.py |
| f85ff536 | inner_pert: add collect and a sign-flip start control to first_order_mp.py |
| 9a3038e7 | notes: add the second solution's Δ₁ from the 256-bit solve (FIRST_ORDER.md §9, the CSV, the ξ₁ 0.175 double solve) |
| 2e973dd4 | docs: refresh SOFTWARE.md folder list for first_order_mp.py (make_doc_index.py write; one file count, 38 → 39) |

SOFTWARE.md is outside the files the task names; `make_doc_index.py check` fails without that one-number change.

## Commands, exit codes, decisive lines

All from `solver/inner_pert/` with `~/Source/venv-1274/bin/python`, one process, nice 19, one BLAS thread. Machine load about 24 throughout.

| command | exit | decisive line |
|---|---|---|
| `first_order_mp.py check --M=3 --rho=0.12` (known zero) | 0 | ω₁ −23.70893498, 5.0e-9 from the stored value; PASS |
| `first_order_mp.py check --M=5 --rho=0.12 --p=<mp known zero>` | 0 | ω₁ −24.14877109, 1.1e-6 from the stored value; PASS; 1438 s |
| `check --M=3 --mutate=drop` / `coupling` / `q1y` / `q1c` / `start` | 1, 1, 1, 1, 1 | relative differences 1.0, 0.81, 3.3, 0.64, 1.5e13; FAIL each (queue3.log; `start` reran alone: first version crashed, now flips the ε start column's sign) |
| unmutated `check --M=3` | 0 | PASS |
| `m7_zero_mp.py run --M=3 --rho=0.12 --p=<hier x> --max_iters=4 --modes=full` | 0 | \|g\| 2.7e-20 → 2.8e-48; first step moved p by 2.8e-8 |
| `first_order_mp.py point --M=3` second zero, refined p, ρ 0.12 and 0.2 | 0 | Δ₁ 17.99067942364055, same at both radii to 1e-28 |
| `first_order_mp.py point --M=5` second zero, ρ 0.12 / ρ 0.2 / 384 bits with tol 1e-40, N 36 | 0 | Δ₁ 16.27141006454734 in all three, identical to 28 digits; 488, 504, 922 s |
| `first_order_hier.py 5 --xi1=0.175 --omega-only --x=<zero>` (double) | 0 | ω₁ −45.76998, Δ₁ 16.18; deflated r_H 6.4e3 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 155 files gained prose lines over 120 (first run: 1, my lines, rewrapped) |
| `proof_status_lint.py` | 0 | 52 results in the reference |
| `check_links.py` | 0 | 1665 links, 0 broken |
| `make_doc_index.py check` | 0 | pass (after `write`; first run exit 1, SOFTWARE.md count) |
| `solver/proof/check_la_sites.py` | 0 | 1613 sites, 0 left |

The queue logs' "rc" column (queue1.log, queue2.log) is wrong: `echo "$(date) rc $?"` reports the date substitution's status. Exit codes above come from queue3.log and direct runs.

## What the double-precision solve loses (step 2)

At ξ₁ 0.19, second zero against known zero (raw `I1326-win2/inputs/fo5_xi0.19.json`, stored `data/first_order_hier_M5_xi0.19.json`):

| quantity | known | second |
|---|---|---|
| pass-1 r_H of the 1/n direction | 2.0e11 | 3.2e17 |
| r_H after deflation | 5.7e-3 | 3.3e3 (7.3e3 at ξ₁ 0.175) |
| last Schur correction | (−4.8e4, 8.7e4) | (−1.3e8, 1.7e8) |
| ω₁ error against the 256-bit value | 9.4e-6 | 8.6e-3 (ξ₁ 0.19), −5.5e-3 (ξ₁ 0.175) |

Three digits fewer than the known zero's five. A pass-1 r_H of 3e17 costs a one-shot solve about 17 digits before the answer, so 77 digits (256 bits) are plenty and 384 bits changed nothing to 28 digits. The double zero's own error matters as much: p off by 3e-8 moved the M = 3 Δ₁ from 17.99 to 18.27.

## Not done

- M = 7: no second zero exists.
- A second implementation of the first-order selection, independent of `certify_M_*`. The cross-check is hier.py (double) at M = 3 (17.99) and the stored known-zero values; the ε jet and the forcing share the Taylor integrator with the base system.
- The known zero at ξ₁ 0.175 in double precision (the digits-lost table uses ξ₁ 0.19 for both).
- `check_numbers.py --selftest` (timed out at 280 s under the load; not in the task's list).
- The multiprecision JSON and logs are in `~/Source/out-1326s/runs/` on dh610, not in the raw repository. Seven records are summarized in `solver/inner_pert/data/first_order_mp_second.csv`.
- The Δ(D) forecast was not scored: I did not look at the walk. forecast.md has the forecast and the score of the rest.

## Wrong or unclear in the notes

1. The task asked for M = 7 "if a solve takes under 40 min"; none can run (#1272). Nothing in FIRST_ORDER.md says this.
2. Nothing in the notes warns that a double-precision hier.py zero is too coarse for ω₁: at M = 3 the zero (x at ξ₁ 0.2) is off by about 3e-8, which moves Δ₁ by 1.5%. Any ω₁ from a double zero needs the multiprecision refinement first.
3. FIRST_ORDER.md §5 does not give the second zero's r_H or its lost digits; §9 now does.

## Proposed findings row (≤400 characters)

#1326: second echoing solution, Δ₁ = 17.9907 (M = 3) and 16.2714 (M = 5) from a 256-bit one-shot first-order solve (`first_order_mp.py`), radius and precision independent to 1e-28; brackets the 16.90 ± 0.18 that Δ(1291) asks. No M = 7 (no zero). Double precision loses 3 digits more than at the known zero. Numerical evidence, truncated at M.

## Proposed issue comment

Δ₁ of the second solution from the D = ∞ first-order inner equations, 256-bit one-shot solve (branch wip/i1326-slope, `solver/inner_pert/first_order_mp.py`, FIRST_ORDER.md §9):

| M | Δ₁ | ω₁ |
|---|---|---|
| 3 | 17.9907 | −53.2788 |
| 5 | 16.2714 | −46.0244 |

Radius (0.12, 0.2) and precision (256, 384 bits) agree to 1e-28. The known zero reproduces the stored double values (5e-9 at M = 3, 1e-6 at M = 5); five mutations of the equations fail the check. Δ(1291) and Δ* = 1.49603 ± 0.00014 ask for 16.90 ± 0.18; the M = 3 and 5 values lie on either side, as the known solution's do. There is no M = 7 value (no M = 7 second zero). Numerical evidence, truncated at M.
