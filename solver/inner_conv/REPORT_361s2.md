# REPORT_361s2: the second echoing solution at D = ∞ closes at ρ = 1/36 (#361)

Date 2026-12-24, machine dh370-fedora, branch `wip/i361-second-solution` (from `wip/i361-convergent` 71f0e2202).

## Verdict

`nk_point.py` closes the second solution at D = ∞, every harmonic, at ρ = 1/36, J 90, M 41, M2 161, centre box
130 × 121, cuts dN 80, dL 130. Not reviewed: "closes", not "certified", until your review.

Both enclosures of Δ, each ± the radius r of the Newton–Kantorovich ball that holds the one zero (no fit spread):

| solution | Δ = 2π/ω |
|---|---|
| second (this run) | [1.496022781007737 ± 5.22×10⁻¹⁶] |
| first (proof/A_all_second.md §9) | [1.64389374512536 ± 8.93×10⁻¹⁵] |

They are disjoint, so the equations have at least two echoing solutions at D = ∞ within the claim of §1 (each in its
own ball, every harmonic, ℓ¹ norm with ρ^j weights).

## Commits (wip/i361-second-solution)

| commit | what |
|---|---|
| 86ddc28d2 | wide column weighed by landing harmonic, columns built in pieces |
| b39fa6a1a | V's rounding bounded by the moduli chain and nested-sum count; run36c ran at this commit |
| 346e01466 | `rounding_check.py` (80-bit products), `Matrices.dt` attribute |
| 50d3e3ea2 | `landing_check.py`, `land`/`aw` exposed in `bounds` output |
| 73700b98a | notes §12 |
| 6fcf0cf5a | the two whole-run controls in §12 |
| (last) | this report |

## Runs (python-flint 0.9.0, FLINT 3.6.0, numpy float64, OpenBLAS 4 threads, `nice -n 10`, unit MemoryMax 12G)

| run | command (from `solver/inner_conv`) | exit | decisive line |
|---|---|---|---|
| centre | `nk_point.py … --centre=1` (ρ 1/36, box 130 × 121) | 0 | \|F\| 3.0e-30, Δ 1.4960227810077376 (`s2/centre_36_big.log`) |
| closing | `nk_point.py s2/centre_36_big.json inf 90 41 --Jc=130 --Mc=121 --rho=1/36 --M2=161 --dN=80 --dL=130` | 0 | CLOSES, r 2.06e-16, R 3.58e-17, Z 0.6519, Z + Cr 0.6544 (`s2/run36c.log`, 43 min, 7.3 GB) |
| `--mutate=shift` (same, from archive of 346e01466) | same | 1 | R 2.89, DOES NOT CLOSE (`s2/ctl_shift.log`) |
| `--mutate=inverse` | same | 1 | Z 1.9556, Z + Cr 5.74, DOES NOT CLOSE (`s2/ctl_inverse.log`) |
| `rounding_check.py centre_32.json 1/32 12 11 31` | | 0 | PASS, error/bound 3.8e-4 |
| same `--mutate=gam` | | 1 | FAIL, 3.8e+02 |
| `landing_check.py centre_32.json 1/32 12 11 31` | | 0 | PASS, 9.0e-5 |
| same `--mutate=land` | | 1 | FAIL, 90 |

Lints from the root, all exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `solver/proof/check_la_sites.py`, `check_csv_makers.py`.

## Why the first attempts failed and what changed

Run 36b (same setup, older code) had Z 33.04 and R 2.8e-12. Four bound terms were coarse at ‖X′‖ = 6×10¹⁰; the
notes' §12 has them: the V rounding as one sum over len(jr) terms (now nested-sum K = len(o) + N1 + 2, 12 ops), its
weighting by the largest weight instead of by column (`Matrices.weighted`), a V-rounding term carried by columns that
never use V (`high`, `wide`), and the wide column's single weight (now landing weights). R fell by taking the cuts
dN 80, dL 130.
The window is ρ 1/36: the block's near-null singular pair grows ‖X′‖ as ρ falls, and the tail bounds grow as ρ rises.
`mode_cert.py` was not needed.

## Not done and caveats

* The rounding model is that of §8 (any summation order of a product, standard γ_k), not a property of numpy's matmul.
* `landing_check.py` tests `land` at ρ 1/32, M2 31, block 12 × 11, not on the closing configuration.
* The controls ran from an archive of 346e01466; V is bit-identical to b39fa6a1a at 2 threads, not checked at 4.
* No second implementation of the closing; `nk_second.py` was not run (the memory of `nk_point.py` sufficed).
* The closing is for the centre file `s2/centre_36_big.json` (a double centre), which is in the scratch folder, not the
  raw-data repository.
* No other ρ was run to the end.

## Proposed findings row (≤ 400 chars)

Closes (not reviewed): the second echoing solution at D = ∞, Δ ∈ [1.496022781007737 ± 5.22e-16], disjoint from the first
([1.64389374512536 ± 8.93e-15]), at ρ 1/36, J 90, M 41, M2 161, dN 80, dL 130; Z 0.6519, R 3.58e-17; shift and inverse
controls fail; code b39fa6a1a, wip/i361-second-solution.

## Proposed issue comment (not posted)

The second echoing solution at D = ∞ closes with `nk_point.py` at ρ = 1/36: one zero within 2.1e-16 of the centre,
Δ ∈ [1.496022781007737 ± 5.22e-16], disjoint from the first solution's [1.64389374512536 ± 8.93e-15]. The terms of the
bound that failed before were rounding terms of the float matrix and a single weight for the wide column. Two controls
(ω shifted, X′ scaled) end DOES NOT CLOSE. Notes: proof/A_all_second.md §12 on `wip/i361-second-solution`.
