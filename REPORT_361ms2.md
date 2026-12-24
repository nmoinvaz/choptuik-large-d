# REPORT: the growing modes of the second echoing solution at D = infinity, every harmonic (#361, #1326)

## Verdict

At D = infinity with every harmonic, the second solution has five eigenvalues with Re λ ≥ −0.1 in the strip |Im λ| ≤ ω:
0, 1, 2 and the pair 2.206976 ± 1.187382 i, the same count at blocks (60, 31), (60, 45) and (80, 45), with 0, 1, 2
within 3.1e-7 of exact. This holds only with the new option `--tj=0.7`: the program as it was misses the 1e-6 bar at
every size (errors about 1e-5) on float64 conditioning. Numerical evidence, not a certificate.

## Commits (`wip/i361-modes-s2`, on `origin/wip/i361-convergent` 2f93a182b)

| commit | what |
|---|---|
| 395932622 | `mode_second: add condition numbers and a radial scaling to spectrum` (`--cond`, `--tj`) |
| d087453d4 | `mode_second: add --ulp to move the fields by one unit in the last place` |
| 95aa08104 | `second_modes_csv: table the modes of the two echoing solutions` (script, CSV, SOFTWARE.md's file count) |
| 70b6a49bd | `proof: count the second solution's modes with every harmonic (#361)` |
| last | this report, for t5 to drop |

Without the new options, `spectrum` gives the same JSON and log as before (compared on the first solution at (40, 21)).

Raw: `I361-modes3-surface/` of the raw-data repository, pushed to its main (AGENTS.md's rule; the task did not ask).

## Acceptance

| criterion | verdict | number |
|---|---|---|
| same count at three block sizes | pass | 5 at (60,31), (60,45), (80,45); also 5 at (40,21) and without `--tj` |
| 0, 1, 2 within 1e-6, program as it was | **fail** | 1.3e-5, 9.5e-6, 1.0e-5 at those three sizes |
| 0, 1, 2 within 1e-6, `--tj=0.7` | pass | 3.1e-7, 2.8e-7, 2.9e-7 ((40,21): 1.3e-5, the cut) |
| change between the last two sizes | | at most 5.1e-8 above the line; the pair 3e-9 |
| condition numbers (with `--tj=0.7`, (80,45)) | | 0: 2.7e7, 1: 1.1e7, 2: 1.8e6, pair: 5.9e5 |
| next eigenvalue and margin | | −1.126 ± 3.939 i (conjugates differ by 3e-3), margin 1.03 |
| far part | partly | abscissa +4.51 at J0 = 20, −5.63 at 30, −17.19 at 40; first solution −5.52 at 20 |
| control: first solution | pass | 0, 1, 2 within 6.7e-10, count 3, at (40,21), (60,31), (60,45) |
| mutations exit 1 | pass | omega, scale, drop, line, claim 4, claim 6 |

The ± on the pair is the last digit shown; the runs agree to 1e-8 across `--tj` 0.65 to 0.8 and 1-ulp changes of the
fields. It is no enclosure. The 3e-7 on mode 0 is float64's floor, 3 times under the bar; across those variants it is
2.0e-7 to 4.2e-7.

## Commands and exit codes

All at (J, M) = (40,21), (60,31), (60,45), (80,45) unless said; `runs.tsv` in the raw folder has every command.

| command | exit | decisive line |
|---|---|---|
| `check`, `centre_36_big.json` | 0 | centre residual 6.0e-15, closed forms 7.4e-13, 1.3e-12, 2.4e-12 |
| `check`, `centre_36.json` | 1 | centre residual 1.965e-10 (bar 1e-11) |
| `check`, `inf130.json` | 0 | PASS check |
| second `spectrum --claim=5`, no `--tj` | 1 1 1 1 | errors above 1e-6, count 5 |
| second `spectrum --claim=5 --tj=0.7` | 1 0 0 0 | count 5 |
| first `spectrum` at (40,21), (60,31), (60,45) | 0 0 0 | count 3 |
| `tail --J=80`, second / first | 1 / 0 | J0 = 20: +4.51 / −5.52 |
| `floquet --J=40` and `52 --N=48 --K=36 --NU=70 --ld=0` | 1 1 | multipliers printed, then `LinAlgError` in the certificate part |
| (60,31) `--tj=0.7 --mutate=omega\|scale\|drop\|line` | 1 1 1 1 | omega, scale: modes off by up to 3.3e-3; drop, line: count 4 |
| (60,31) `--tj=0.7 --claim=4` / `6` | 1 / 1 | count 5 |
| `check --mutate=omega\|scale\|drop` | 1 1 1 | closed-form residuals 2e-4 to 11 |
| (60,31) `--tj=` 0.65, 0.75, 0.8; `--tj=0.7 --ulp=1\|2\|3` | all 0 | mode 0: 2.0e-7 to 4.2e-7 |
| `second_modes_csv.py DIR`, `--check` | 0, 0 | PASS |
| `second_modes_csv.py DIR --mutate=count\|mode\|pair` | 1 1 1 | FAIL |
| `wrap_prose.py --since`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_la_sites.py`, `check_csv_makers.py` | all 0 | |
| `check_numbers.py --selftest` | **1** | `quadform_cut_compare`: one leaf of `cut_compare.json` differs |

`floquet --J=52` (no cut in the harmonic) gives 2.00000000, 0.99999997, 0.00000044, 2.20697649 ± 1.18738188 i, next
−1.1262 − 3.9407 i, which is the block's answer.

## Against the other computations (disagreements included)

- Inner problem, M = 7: 2.2101 ± 1.1835 i; here −0.0031 and +0.0039 from it. Its pair moved by 0.03 from M = 5 to 7.
- Finite-D limit: 2.201 to 2.214 ± 1.174 i to 1.183 i. Real part inside; **imaginary part 1.18738 is 0.004 above it**.
  That range is a spread over fits. `second_modes_limit.py`'s own test (widened by 0.026) was not rerun with this value.
- The inner problem's real rate 1.998 is the exact 2.

## What is not done

- No certificate: `floquet`'s bound needs x86 Linux's 80-bit long double.
- The infinite tail is not bounded, in j or in the harmonic.
- Third solution (Δ 1.3853): no D = ∞ centre with every harmonic was found (searched `solver/inner_conv/data` and the
  raw repository's file names), so its modes were not counted.
- The diagnostics behind the choice of 0.7 printed to the console only; their scripts are in the raw folder's `diag/`.

## Wrong or out of date in the task or the notes

- The task names `centre_36.json`; it fails `check` (65 harmonics). `centre_36_big.json` was used.
- The task points to "ECHO tables" in SECOND_SOLUTION.md; that file has none. The block size came from the centre's
  decay.
- GAMMA.md says "no box was counted at M = 7, so further growing modes there are not excluded": true of the M = 7 inner
  problem; the count here finds none besides the five.
- `check_numbers.py --selftest` fails on `solver/quadform/data/cut_compare.json`, which this branch does not touch. It
  was not rerun on a clean base.

## Proposed diff for notes/SECOND_SOLUTION.md section 5

`SECOND_SOLUTION.proposed.diff` beside this file (`git apply --check` passes):

```diff
 - It is not critical, as far as these counts go: it has three growing modes at D 55 and 65 (section 3), and three at D =
-  ∞ at M = 3 and 5, against one for the known solution (GAMMA.md, "The count at the second zero"). So it should not be
-  the threshold of a one-parameter family. The same three rates are found at M = 7, where no box was counted. At D 1291
-  a scan of the real axis finds one real growing rate, 1.99956, and at D 2000 it is 1.99973 (GAMMA.md 1.3). Such a scan
-  cannot see the pair.
+  ∞, against one for the known solution. At D = ∞ with every harmonic they are 2 and 2.206976 ± 1.187382i
+  ([A_all_modes_second.md](../proof/A_all_modes_second.md), "The second solution"; numerical evidence). So it should
+  not be the threshold of a one-parameter family. At D 1291 a scan of the real axis finds one real growing rate,
+  1.99956, and at D 2000 it is 1.99973 (GAMMA.md 1.3). Such a scan cannot see the pair.
```

## Proposed findings row

> Numerical evidence: at D = infinity with every harmonic the second echoing solution has 5 eigenvalues with Re >= -0.1:
> 0, 1, 2 and 2.206976 +- 1.187382i, at blocks (60,31) to (80,45); next -1.126 +- 3.939i. Float64 needs the block at
> radius rho/0.7 to hold 0, 1, 2 within 3e-7 (unscaled 1e-5). #361

## Proposed issue comment

The second solution has three growing modes at D = infinity with every harmonic: 2 and the pair 2.206976 ± 1.187382 i,
besides the two time shifts. The count of 5 (Re λ ≥ −0.1) is the same at three block sizes, but the 1e-6 bar on 0, 1, 2
holds only with the block's coefficients at radius ρ/0.7; unscaled, float64 leaves 1e-5. Numerical evidence.

(Then the Acceptance table, the raw folder, and:)

**Failed or disagrees:** the program as it was misses 1e-6; `centre_36.json` fails `check`; the pair's imaginary part is
0.004 above the finite-D fit range; `check_numbers.py --selftest` fails in `cut_compare.json` (untouched files).

## Recommended tasks

1. **Certify the second solution's mode count.** What: `floquet`'s quotient on x86 with the pair kept outside the circle
   beside the three exact modes (the present code requires the quotient to have none outside). Why: the count here is
   float64 evidence. Accept: exit 0 at two J with the contraction below 1, and the mutations exit 1. Needs: x86 Linux.
2. **A finite-D limit of the pair good to 0.002.** What: the pair at more and higher D. Why: the fits spread by 0.01 and
   miss the D = ∞ imaginary part by 0.004. Accept: a limit whose spread is under 0.002 holds 2.20698 ± 1.18738 i, or
   the disagreement is reported. Needs: octo-double mode counts at higher D.
3. **A D = ∞ centre with every harmonic for the third solution, then the same count.** Why: its modes at D = ∞ are
   unknown. Accept: `check` passes on the centre, then three block sizes agree. Needs: the centre.
