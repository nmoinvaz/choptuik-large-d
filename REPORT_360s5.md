# REPORT: Theorem A(5) at the second echoing solution's zero (#360, #1326)

Machine dh170-fedora, branch `wip/i360-echo-m5` (made from `origin/wip/base-echo-m5`), raw folder
`I360-dh170/echo_zeros_M5/`. Start about 23:15 UTC 23 Dec. Finished by the cap, 21:15 UTC 24 Dec; times below are from
`date -u` or file mtimes.

## Verdict

At (A, ω/ω∞) = (3.661910241, 1.102974183), M = 5, the parts of a certificate that the task names all hold: the box
(Krawczyk, full box and sub-box), H0, H1, H2 (covering), H3, the sets check, and the frame test (6 of 6). Theorem A(5)
is *certified* at this zero, conditional on Braaksma's theorem, with the trusted code named in proof/A_lemmas_M.md 7.3.
Two checks that are not on the task's list did not give a clean result, and the follow-up (below) found the cause of
one: `crosscheck 5` disagrees at p̂ by 1.3×10⁻⁵ because `inner_np` is float64 (not an error of p̂), and `d2check` fails
for a reason that is not the finite-difference step and is not found.

## Commits (tip: see the last line of the hc message)

```
a9283ddc7 proof: state the open M = 5 crosscheck in section 7.3
5674af375 proof: add section 7.3, the second echoing zero at M = 5
40639760e proof: name both tables' files in the echo-zeros maker
ad1bdaf57 proof: add the M = 5 table of the second echoing zero
f748b95ea .. 7c0268e3f  proof: store frame-test runs 6 .. 1
a2e005d42 proof: store the H2 mutate and wrong-centre runs
cbb298cd6 proof: store covering and sets checks
39d5ee070 proof: store H1 run
3e2022b58 proof: store H0 and H3 runs
90f00f02a proof: add --M=5 to excited_echo_zeros_M3.py
6a9c6737a proof: add theorem_A_sets_M5_s2.py
94d103e08 review_1079: add perturb_box_M2.py
fd53fb00a, db9b52a9a, 78b57b237 data: refinements, finite differences, chart, box run, Krawczyk test
5527be23c, 25f8aa90c lemma6b1_cover_M5_discs
```

## Commands, exit codes and decisive lines

| Step | Command | rc | Decisive line |
|---|---|---|---|
| refine twice | `certify_M.py refine 5` (second with `--p --iters=2`) | 0 | moved A by −3.2×10⁻⁴⁶ the second time |
| box | `certify_M2.py box` at h 10⁻¹⁶, w (10⁻²⁴, 10⁻²⁵) | 0 | Krawczyk margins +0.969, +0.985, +0.991, +0.991, +0.989, +0.990 |
| sub-box | `krawczyk` at (10⁻²⁴, 10⁻³⁰, 10⁻³¹) | 0 | margins +1.000 in all six |
| controls | C0–C8 of `certify_M.py` | 0 | expected results |
| recheck | `certify_M_recheck.py`; with `--mutate` | 0; 1 | same margins; fires |
| system | `certify_M_sys.py selftest`; `--mutate=coupling` | 0; 1 | |
| start check | `startcheck 5`; `startcheck_p.py`; each `--mutate` | 0; 1 | |
| H0 | `h0M5.py 1e-9`; `--mutate=widen` | 0; 1 | N 135, contraction 0.4356; "fixed point not verified" |
| H1 | `lemma6_sector_M.py --M=5 --rp=0.08` | 0 | ALL CHECKS PASS, lemma S 0.9155 |
| H2 | covering, 22 rows, 476 discs; `check` | 0 | PASS |
| H2 controls | `check --drop=5,6`; `--mutate=droprow:0`; wrong centre | 3; 3; 3 | b₁ = 392.76 < g₀ = 402; "C1 centre: FAIL" |
| H2 planted | `c1check`; `--mutate=far`; `mutate --j=11` | 0; fires; 0 | largest excess 8.1×10⁻¹⁵; certifies 0 of 12 discs |
| H3 | `lemma6_jump_M.py --M=5` at the sub-box | 0 | ρ₆ₐ 0.12675, ‖I − R G_slow‖ ≤ 3.98×10⁻⁴ |
| H3 mutations | partial; swap | fail as they must | "G_slow is 13 x 17: not square"; "step size underflow" |
| sets | `theorem_A_sets_M5_s2.py`; `--mutate=centre`; `--selftest` | 0; 1; 0 | HOLD |
| frame | `perturb_box_M2.py` seeds 1–6 | 0 each | margins as the record; 10356 perturbed calls; 6249 to 6254 leaves differ |
| maker | `excited_echo_zeros_M3.py --M=5`; `--check` | 0; 0 | 1 row equals the rebuild |
| maker mutations | `--M=5 --check --mutate=` each of margin, sha, frame, rho | 1 each | |
| M = 3 maker | `--check`; four mutations | 0; 1 each | 3 rows equal, table unchanged |
| lints | `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` (after `write`), `check_csv_makers.py`, `solver/proof/check_la_sites.py` | 0 each | `check_la_sites`: 2327 sites, 0 left |

## Not done, or no result

- `d2check` at M = 5 fails (exit 1) on the stored finite differences: see the follow-up.
- `krawczyk --hier` exits 1: `HIER[5]` is the fundamental zero's point.
- `crosscheck 5` printed DISAGREE at p̂ (1.3×10⁻⁵); its cause is found in the follow-up (float64 rounding in
  `inner_np`).
- The zero has not been rerun on another machine or build. No Windows or arm64 comparison was made.

## Wrong or stale in the notes

- proof/A_lemmas_M.md 7.2, the closing paragraph "What the same certificate needs at M = 5 for the second zero", says
  "Nothing here has been run beyond the start data" and gives estimates (1000 to 1500 discs, 25 to 50 h, a box near
  10⁻²³). Measured: 476 discs, 19.5 h of process time, box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵). I did not edit 7.2; 7.3 says so.
- `start_cover_M2.py --rerun` and `theorem_A_sets_M.py --M=5` compare against the fundamental zero's stored runs, so
  they report NOT COVERED or the wrong inputs at this zero. AGENTS.md describes both as applying at M = 5.
- `lemma6b1_cover_M.py`'s `c1check --mutate=nov` does not fire at h = 10⁻¹⁶ (smallest excess 4.8×10⁻¹⁶ is below the
  inflation 10⁻¹¹). Its help says so for h below 10⁻¹³; `--mutate=far` is the control that fires.
- `h0M5.py --mutate=shift` (centre moved by 0.5 in A) still verifies, so it is not a control; `widen` is.
- `excited_echo_zeros_M3.py` built its output name from an f-string after my `--M` change, which made
  `check_csv_makers.py` fail for both CSVs. Fixed in 40639760e by naming both files as literals.
- My own errors: forecast headings written with guessed times twice (fixed with `date -u`), and the first
  wrong-centre control run without `COVH` and `COVD` set (rerun, rc 3).

## Design notes

- The point certificate is the full box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵). Lemma 6a needs a much smaller state box at ξ₁ = 0.3: it
  fails on the full box (state radius 3.9×10⁻⁷, step size underflow) and on the sub-box (10⁻²⁰, 10⁻²⁶, 10⁻²⁷)
  (‖I − R G_slow‖ ≤ 4.05); it holds at (10⁻²², 10⁻²⁸, 10⁻²⁹), ρ₆ₐ 0.1873, and at (10⁻²⁴, 10⁻³⁰, 10⁻³¹), ρ₆ₐ 0.12675.
  The sub-box is the Krawczyk test's own ball, and X_c lies inside both boxes (sets check).
- The covering table `115:24:70,65:12:60,45:8:50,36:6:50,27:4:50,0:2:50` is the M = 3 second zero's. The default table
  fails at h = 10⁻¹⁶ and the ray at h = 10⁻¹² fails.
- Lemma S fails at the default rp 0.1, closes at 0.08 (0.9155).

## New scripts

In the repository: `lemma6b1_cover_M5_discs.py`, `review_1079/perturb_box_M2.py`, `theorem_A_sets_M5_s2.py`, and the
`--M=5` option of `excited_echo_zeros_M3.py`. Scratch in `/home/nathan/Source/out-360s5`: `run.sh`, `env.sh`, `h0M5.py`,
`startcheck_p.py`, `frameM5.sh`, `chainF1.sh`, `chainF2.sh`, `chainX.sh`, `xmut.sh`, `cov5.sh`, `cov5d.sh`,
`storeframe.py`, `pushraw.sh`. They are not in the repository.

## Forecasts scored

See `forecast.md`. Misses: the default-table covering pilot (forecast pass 65%, failed with Λ 3.0×10²⁴), lemma 6a on the
full box (forecast 55%, failed), the crosscheck's time (forecast 40–90 min). The frame seeds ended earlier than
forecast, except seed 2.

## Follow-up, 24 Dec 19:33 to 20:50 UTC (t5's task: cause of the crosscheck and of d2check)

### crosscheck 5: `inner_np` is float64; p̂ is right

| Test | Result |
|---|---|
| `inner_np` at p̂, ξ = 0.2, J₁, J₃, J₅ | 10⁻⁶ to 10⁻⁵ (base), each different under rtol/atol 10× looser or tighter, A + 1 ulp, A + 10⁻¹³, start radius ±5% |
| tolerance sweep against `inner_mp` on the same float64 inputs | no convergence: error floor 1×10⁻⁶ to 1.3×10⁻⁵ of max y |
| `inner_mp` (mpmath, shares no code with certify_M.py), p̂, 30 digits | \|J\| ≤ 3.7×10⁻²¹ of max(1, max y), 294 s (bar 10⁻²⁰ met) |
| same, 40 digits | ≤ 5.4×10⁻³¹, 364 s (met) |
| control A + 10⁻⁶, 30 digits | 3.3×10⁻³ to 6.6×10⁻² (fails the bar, as it must) |
| this code against `inner_mp` at A + 10⁻⁹ (40 digits) | 3.5×10⁻¹², 4.2×10⁻¹³, 1.9×10⁻¹² (bar 10⁻¹⁰ met; limited by 12 printed digits) |
| `inner_mp` on `inner_np`'s float64 inputs | \|J₅\| 4.6×10⁻⁷; `inner_np`'s own arithmetic adds about 33× that |
| `inner_np` noise as a shift of A (ξ = 0.2, 0.25) | 8×10⁻¹⁵; 4×10⁻¹⁴ to 2×10⁻¹³ |

- Deviation from t5's bar: A + 10⁻⁹ instead of A + 10⁻³, because this code did not finish at A + 10⁻³ in 3.6 h.
- t5's criterion "falls as ξ grows" is not met: the absolute noise rises with ξ (10⁻⁵, 10⁻², 1 at ξ = 0.2, 0.25, 0.3),
  and as a shift of A it rises too. The ξ = 0.3 run of `inner_mp` was stopped for time; the size of the cancelling terms
  against the fundamental zero was not measured. dJ/dA is 1.2×10⁸ (J₁) to 1.8×10⁹ (J₅): one ulp of A already gives J
  of 10⁻⁷.
- The independent check of the position is t5's convergent-series certificate (`nk_point.py --cut=5 --chain=1`): Δ =
  1.490419064908381678 ± 9.34×10⁻¹⁹ (enclosure), ω/ω∞ 1.102974182701462319 ± 8.3×10⁻¹⁹, containing our
  1.1029741827014623191050. It shares the equations and no code with this work; `--chain` is not yet reviewed.

### d2check: the finite difference is converged; the cause of the offset is not found

- All 24 entries with ratio above 1 (worst 122) are in directions k = 4 and 5, where δ = 10⁻²². At δ = 10⁻²⁰ and 10⁻¹⁸
  for k = 4, 5 `d2check` exits 0 (worst ratio 0.080 and 0.067; `--mutate=fd` exits 1, ratio 61.7 and 54.9). Those passes
  come from a larger Richardson error (worst err/|FD| 1.9×10⁻⁹, 1.9×10⁻⁵, 0.19 at δ = 10⁻²², 10⁻²⁰, 10⁻¹⁸), not from
  agreement: the worst deviation from the box midpoint is 5.37×10⁻⁷ |FD| at δ = 10⁻²² and 10⁻²⁰ (same entry (1,1,5)),
  1.06×10⁻⁶ at 10⁻¹⁸. Noise ∝ 1/δ would have made it fall 10⁴-fold.
- The quotients at 10⁻²² and 10⁻²⁰ differ by 9.2×10⁻¹⁰ of the column maximum (δ² truncation). Numerics tolerance
  10⁻³² → 10⁻⁴² and order 30 → 36 change the k = 5 quotient at δ = 10⁻²⁰ by 2.4×10⁻³³.
- The deviation (3.5×10⁻⁸ to 5.4×10⁻⁷ |FD|; 10⁻²³ of the largest entry; at most 10⁻¹² of the radius) is the same to
  three digits in the boxes with h = 10⁻¹⁶, 10⁻¹⁸, 10⁻²⁰, and the radius does not shrink with the box. The rigorous
  enclosure contains FD at all steps. So it is a fixed offset of the midpoint from the converged quotient, and its cause
  is not found; candidates not tested: the numerics' series start against the rigorous start at the same p, and the
  second-order chart conversion for k = 4, 5. Steps for k = 0 to 3 were not varied.
- To t5's "if the d2check fails for a reason in the certificate, stop and tell me": the failure is not in the step
  and not in the numerics; I cannot say it is in the certificate, and I cannot rule it out. The Krawczyk test does not
  read this check.

Files: `data/A_M2_fd_M5_s2b_d18.json`, `data/A_M2_fd_M5_s2b_d20.json` (k = 0 to 3 from the stored points), logs
`logs/A_M2_d2check_M5_s2b_d{18,20}*.log`; scripts and raw output in the raw folder (`cc_*.py`, `d2rows.py`, `d2cmp.py`,
`tolcmp.py`, `fdtol.py`, `fdd.sh`, `cc/`, `fd18/`, `fd20/`, `fd20t/`).

### d2check: order 22 and N 160 reruns (t5's test, 20:53 UTC on)

**Order 22 run pending** (unit `i360s5-boxj22`, `CERTIFY_M_NJAC=22`, box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵), own `--out`
`boxes/box_M5_s2b_1e-16_j22.json`); its `d2check` against the stored 10⁻²² differences and the deviation at (0,0,5),
(0,1,5), (1,1,5), (1,1,4) follow when it ends. Baseline (stored box, `d2new.sh`): dev/|FD| 3.5×10⁻⁸, 2.8×10⁻⁸, 5.4×10⁻⁷,
9.6×10⁻⁹; ratios 122, 114, 91, 55; exit 1, `--mutate=fd` exit 1.

- A box run is not 12 minutes: the stored log has leg ray 10610 s, arc 4553 s, real 500 s (15521 s with the checkpoint
  resume). At 21:07 UTC both runs were at ray step 275 of about 2300, 3 s per step.
- The N = 160 run was stopped at 21:10 UTC on t5's word (its start data is 2600 times wider: V0 radius 1.3×10⁻¹² against
  5×10⁻¹⁶ at the same ray step), unfinished, no result.
- Where the order enters (read, not run): `LohnerM2._step` in `certify_M2_lohner.py` takes the remainder of the second
  derivatives at the same NJ as the first ones. Line 331: `remJ = hh ** (NJ + 1) * (VR[NJ + 1] * Vt)` (first
  derivatives, J). Lines 345 to 347: `betaR`, `PsiR = psi_coeffs(AR, betaR, Pt, NJ + 1)` and
  `remH = hh ** (NJ + 1) * PsiR[NJ + 1]` (second derivatives, H). Both are balls from the a-priori sets `Vt` and `Pt`
  over the step, added to the Taylor sums of order NJ (lines 337, 340, 350). `certify_M2.py` line 255 to 256 passes
  `NJ` = 16 from `CERTIFY_M_NJAC` to `start_set2`. The remainder is a rigorous enclosure of a term of size h^17 times
  the 17th coefficient; its midpoint does not have to sit at the true value, so the box's midpoint carries the cut
  while the radius covers it. The real leg takes h up to 6.6×10⁻³ (log line `real t 0.135515 h 6.62e-03`), where the cut
  h^17 relative to h^23 is a factor of about 10¹³ for a unit ratio of coefficients. Whether this is the 5×10⁻⁷ |FD| is
  what the order 22 run decides.

## Proposed findings row

*certified*: Theorem A(5) at the second echoing zero (3.661910241, 1.102974183), box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵), H0–H3, sets
check and frame test 6 of 6 hold; covering 476 discs, 19.5 h. `crosscheck 5`'s 1.3×10⁻⁵ is float64 rounding in
`inner_np` (mp code at 30 and 40 digits: |J| ≤ 4×10⁻²¹ and 5×10⁻³¹ at p̂; t5's separate series certificate contains
the zero). `d2check` fails by a fixed offset in directions k = 4, 5 (5×10⁻⁷ |FD|), not from the step; cause not found.
Conditional on Braaksma's theorem. proof/A_lemmas_M.md 7.3, data/excited_echo_zeros_M5.csv.

## Proposed issue comment

Theorem A(5) is certified at the zero of the second echoing solution, (A, ω/ω∞) = (3.661910241, 1.102974183), M = 5,
conditional on Braaksma's theorem. Box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵) with Krawczyk margins +0.969 to +0.991; H0, H1, H2 (22
rows, 476 discs), H3 (ρ₆ₐ 0.12675) and the sets check hold; the frame test passes 6 of 6. `crosscheck 5`'s disagreement
(1.3×10⁻⁵) is float64 rounding in `inner_np`: an mpmath code reaches |J| ≤ 4×10⁻²¹ at p̂ (30 digits). Open: `d2check`
fails by a fixed 5×10⁻⁷ offset in directions k = 4, 5, not from the step; the rigorous enclosure contains the finite
difference. No other machine. Branch `wip/i360-echo-m5`, section 7.3, `data/excited_echo_zeros_M5.csv`, raw
`I360-dh170/echo_zeros_M5/`.
