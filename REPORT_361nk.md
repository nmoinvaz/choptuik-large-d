# REPORT #361: a second, blind closing of the echoing solution at D = ∞

Agent: dh370-fedora. Branch `wip/i361-nk-second`, worktree `/home/nathan/Source/choptuik-361nk`. Clock: started
2026-12-24 06:49 UTC, finished 09:30 UTC. python-flint 0.9.0, FLINT 3.6.0, numpy/scipy of `venv-1326m`.

## Verdict

My certificate **closes** (not "certified" before t5's review). It was written and run before `nk_cert.py` was opened.
There is exactly one zero of F(Y, c, ω) in the ball of radius r_min = 1.4962×10⁻¹⁴ to 1.2589×10⁻¹⁰ of the exact
centre (any r in that window), it is real, and the zero of the original problem (c the exponential) is unique within
r_orig = 4.4245×10⁻¹². Δ = 2π/ω ∈ [1.64389374512536 ± 8.93×10⁻¹⁵] (the ± is the rigorous enclosure at r_min, not a
spread over fit choices), midpoint 1.6438937451253575, as expected.

`nk_cert.py` run afterwards closes too (Δ = [1.6438937451 ± 3.64×10⁻¹¹]). The two enclosures overlap: its interval
contains mine. I found no bound of it that is wrong; the passages that are only asserted are in §11 of the notes.

The second solution (Δ = 1.4960…) is not done.

## Commits (all on `wip/i361-nk-second`, tip before the report commit 2f5d67b68)

| hash | title |
|---|---|
| 4419cfa91 | inner_conv: add float operators and block derivative of the (Y,c,w) system |
| 024c1a9c9 | inner_conv: add exact 2D convolution and omega column to nk_second |
| 72a2e37b2 | inner_conv: add exact residual and block polish of the nk_second center |
| d04a6d57d | inner_conv: add column bounds and radii polynomial of nk_second |
| d22f54851 | inner_conv: add driver, probe and rigorous float derivative in nk_second |
| e945d7e81 | inner_conv: check the omega column and worst columns in nk_second probe |
| 4bee7a39b | inner_conv: add notes of the blind closing of the echoing solution |
| b396eee31 | inner_conv: compare the blind closing with nk_cert and escape table bars |
| 2f5d67b68 | inner_conv: record the state of the second solution in the blind notes |

Files: `solver/inner_conv/nk_second.py`, `proof/A_all_second.md`, and the folder list of `SOFTWARE.md`
(`make_doc_index.py write`).

## Commands

Run from the worktree with `OPENBLAS_NUM_THREADS=4`, under `nice -n 10`. Outputs in `/home/nathan/Source/out-361nk`.

| command | exit | decisive line |
|---|---|---|
| `nk_second.py verify --centre centre_361.json --probe 8` | 0 | Z 0.7243, Y0 4.03e-15, window [1.496e-14, 1.259e-10], probe passes (largest 0.9975); 183 s (`final.log`) |
| `… --mutate=cexp --probe 2` | 1 | Y0 = 1.2e3 (`mut_cexp.log`) |
| `… --mutate=wshift --probe 2` | 1 | Y0 = 1.8e-3 (`mut_wshift.log`) |
| `… --mutate=ainv --probe 2` | 1 | Z = 680 (`mut_ainv.log`) |
| `… --mutate=tail --probe 2` | 1 | Z = 5 (`mut_tail.log`) |
| `… --mutate=tabs --probe 2` | 1 | probe FAILS, largest ratio 1.98 (`mut_tabs.log`) |
| `… --mutate=tailw --probe 2` | 1 | probe FAILS at the ω column (`mut_tailw.log`) |
| `nk_cert.py first21.npz 80 45 --M2=105 --d1=16 --rho=37/1024` | 0 | `CLOSES … Delta = [1.6438937451 +/- 3.64e-11]`; 492 s, peak 11.5 GB (`ref_nk/row1.log`) |
| `conv.py zero second 46 0.0361 5,…,21` | 0 | Δ 1.4960227814, radius estimate 0.0430 at M 21 (`ref_nk/second_start.log`) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 195 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 52 results in the reference |
| `check_links.py` | 0 | 1835 links checked, 0 broken, 0 split table rows |
| `make_doc_index.py write` / `check` | 0 / 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 0 | 314 tracked CSVs |

Forecast and its score: `forecast.md` (times over-forecast by about 2.5x, all results as forecast).

## Probe

measured/bound of the column bounds against the exact derivative, on random columns (ratio < 1 passes):

| class | columns | range |
|---|---|---|
| block | 19 | 0.001 to 0.961 |
| window | 48 | 0.642 to 0.998 |
| far j | 16 | 0.119 to 0.776 |
| far μ | 16 | 0.045 to 0.946 |
| ω column | 1 | 1.000 |

## What is not done

* The second solution. Its start has a falling radius estimate (0.0460 to 0.0430 for M 15 to 21, against 0.0693 for the
  first), so ρ = 5/128 is likely too large and the block, κ and windows need retuning.
* Only ρ = 5/128 and one block were run.
* The probe is a test, not a proof. The BLAS rounding model (§8) uses margins (4e-15, 1e-9), not a derived constant.
* The far-μ parity profile is a max over 4 columns; it overestimates, so it is safe.

## Wrong or doubtful in the notes

* `nk_cert.py`: nothing shown wrong. Only prose-justified: the `back` and `cut` terms (lines 148–163), margins 1e-14,
  1.001 and 1 + 1e-10 (lines 129–130, 163), the complex-product constant in `g4` (line 133). In §11 of the notes.
* My own: `check_links.py` had flagged two unescaped bars in a table (fixed in b396eee31).
* Rule note: I once ran two verify jobs at once (2 × 4 threads) before killing one, and the `nk_cert.py` run peaked at
  11.5 GB, above the 9 GB cap. Both were noticed after the fact; neither was repeated.
* `fd` is not installed on this machine.

## Proposed findings row

`inner_conv: #361 blind second closing of the echoing solution at D = ∞ (nk_second.py, ρ = 5/128): closes, Z 0.724, Δ = 1.64389374512536 ± 8.9e-15; overlaps nk_cert's ± 3.6e-11; second solution not done (radius shrinks with M)`

## Proposed issue comment

A second certificate, written without reading `nk_cert.py`, closes the echoing solution at D = ∞ with every power and
harmonic: one zero in a ball around an exact centre, real, unique for the original (c = exp) problem, Δ = 2π/ω ∈
[1.64389374512536 ± 8.9×10⁻¹⁵] (rigorous enclosure). It uses ρ = 5/128 and c as a polynomial unknown. Six controls
(wrong exponent, ω moved, wrong inverse, planted tail, halved tables, wrong ω tail) each fail, and a probe of the column
bounds against the exact derivative passes (ratio below 1). `nk_cert.py` run afterwards closes with Δ = [1.6438937451 ±
3.6×10⁻¹¹], which contains it. Notes: `proof/A_all_second.md`, branch `wip/i361-nk-second`. The second solution is not
done: the start's radius estimate shrinks with M, so ρ needs to go below 5/128.
