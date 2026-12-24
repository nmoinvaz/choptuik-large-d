# REPORT: review of the second echoing solution's certificate at D = ∞ (#361)

Machine dh370-fedora. Branch `wip/i361-second-review`, started from `origin/wip/i361-second-solution` (17bc283f8).
Started 2026-12-24 14:53 UTC; this report 2026-12-24 18:47 UTC. Review note: `proof/A_all_second_review.md` (188 lines).

## Verdict

The closing is right as a computation and the pieces I was asked to derive are correct on paper, but the closing does
not test them: 8 of 11 faulty copies still close, and the second implementation `nk_second.py` does not close this
centre at any block that fits in 31 GB. The centre is the second solution and apart from the first. The claim is
*certified* by one implementation (`nk_point.py`) and *numerical evidence* for the rest.

## Commits (`wip/i361-second-review`, all pushed)

| hash | title |
|---|---|
| 180146849 | inner_conv: merge the second-solution bounds into current nk_point.py |
| b39e1ccab | inner_conv: add checks of C and of the second solution's identity |
| 141923a83 | inner_conv: add land, weight and C faults to nk_point's --mutate |
| 9ecee379e | inner_conv: add the faulty-copies driver, zero c's odd harmonics |
| 0c5a73849 | inner_conv: key the faulty-copies driver's matrices by their arguments |
| 03565eed9 | nk_second.py: accept exact integer zeros in mids |
| a144f4357 | proof: review the second solution's certificate at D = infinity |
| 759800f31 | proof: add the whole-run shift control to the second-solution review |

The merged `nk_point.py` is 180146849 (author's 86ddc28d2 and b39fa6a1a on `wip/i361-convergent` 7f4888785); the
author's branch is untouched.

## Commands

| command | exit | decisive line |
|---|---|---|
| `nk_point.py centre_36_big.json inf 90 41 --Jc=130 --Mc=121 --rho=1/36 --M2=161 --dN=80 --dL=130` (merge, 4 threads, 50 min, 7.37 GB) | 0 | `CLOSES … Delta = [1.496022781007737 +/- 5.22e-16]`; log equals `out-361nk/s2/run36c.log` without timing lines |
| same with `--mutate=shift` (46.5 min, 7.36 GB) | 1 | R 2.89, Z 0.6518, r 16.6, DOES NOT CLOSE |
| `faulty_copies_361.py … none,land_zero,…,inverse` (1 h 24 min) | 0 | `none`: Z 0.6519, C 1.20e13, r 2.06e-16, Z + Cr 0.6544, CLOSES; table in note §10 |
| `check_C_361.py run36c.log` | 0 | run's C is 12.0 times the note's; Z + Cr 0.65437; `--mutate=C`, `Z`, `N` exit 1 |
| `compare_second_361.py centre_36_big.json second21.npz first21.npz` | 0 | Δ 1.496022781008 against 1.496022781448 (conv.py); ω distance to first 0.378; `first`, `self`, `radius` exit 1 |
| `landing_check.py` at ρ 1/32 (12 11 31), 1/36 (12 11 31), 1/36 (24 21 61) | 0 | ratios 9.0e-5, 1.8e-4, 1.1e-5; `--mutate=land` exits 1 at all three |
| `landing_check.py` with my faults at 1/36 | 1 for `land_zero` only | `land_sign` 6.5e-4, `land_m` 1.9e-4, `nolanding`, `wt_one` pass, `aw_nowt` 0.21 |
| `rounding_check.py` at the same three configs | 0 | error / bound 3.8e-4, 4.1e-4, 3.9e-4; `--mutate=gam` exits 1 at all three |
| `second_361_run.py verify` v1, v2, v3 (blocks 90,41,40 and 90,51,50) | 1 | win_c 1.9e4, 183, 183; block 1.119; Z ≥ 1 |
| `second_361_run.py verify` v4 (90,61,60) | killed | kernel OOM at 12.5 GB (other jobs); not rerun, 10 GB free |
| wrap_prose.py --since origin/main; proof_status_lint.py; check_links.py; make_doc_index.py check; solver/proof/check_la_sites.py; check_csv_makers.py | 0 each | |

## Not done

- No second closing. `nk_second.py` at (90, 61, 60) and a search over κ or J for its block class (1.119) and `farm`
  classes (1.06, 2.19).
- No check that `bounds` passes `col[:n]` to `weighted`, and no landing check with a tight bound.
- The 4-thread run's V against a longdouble run of the same V (the author's check is at 2 threads).
- A hand check that `high`'s 0.6519 (the binding class) is not too small. I read its code and found no fault; I did not
  recompute it by a second route.
- Nothing posted on the issue; no PR, label or merge.

## Wrong or loose in the notes

- A_all.md §3 gives a C of 1.0×10¹²; the code uses Cauchy's estimate, 1.20×10¹³.
- A_all_second.md §12 cites `landing_check.py` as a test of `land`. It does not see an error under 10⁴ (`land_sign`,
  `land_m` and `nolanding` pass); `rounding_check.py` does not test the weights `bounds` passes.
- §12's centre file is in a scratch folder only.
- `REPORT_361s2.md` says `nk_second.py` was not run. It does not close this centre at 8 to 12 GB.
- A defect in `nk_second`'s centre builder (`second_361_run.py centre`) left float noise in c's odd harmonics (Y0
  1.6e-6); fixed in 9ecee379e (Y0 1.8e-15). The bounds did not change.
- My first faulty-copies driver reused the Newton matrices for the bounds (tol 1e-3); its run is void
  (`p9/full_bad_cache.log`) and was redone in 0c5a73849.

## Proposed findings row

```
2026-12-24,dh370,"choptuik-361s2rev",friction,"[numerical evidence] #361 second-solution review: 8 of 11 faulty copies of nk_point still close (land, rounding weights, C/100) since Z is set by j>91 (0.6519); landing_check passes 1e4 slack; nk_second fails at blocks that fit 31 GB (win_c 183, block 1.12). Closing alone does not test these terms."
```

## Proposed issue comment

Review of the second solution at D = ∞ (`wip/i361-second-review`, tip 759800f31, note `proof/A_all_second_review.md`).

The closing reproduces: the author's two commits on the current `nk_point.py` close with every printed number unchanged
(Z 0.6519, R 3.58×10⁻¹⁷, C 1.20×10¹³, Δ = [1.496022781007737 ± 5.22×10⁻¹⁶]). `land`, `weighted`/`errV`, `high`/`wide`
and R are correct on paper. The centre is the second solution (Δ differs from `conv.py` by 4.4×10⁻¹⁰) and is 0.378 away
from the first in ω.

Open: 8 of 11 faulty copies still close, because Z is set by the class j > 91 and the landing and rounding terms have
10⁴ or more to spare; `landing_check.py` catches only a dropped term. `nk_second.py` does not close at blocks up to
(90, 51, 50): window class 183, block class 1.12.

| scenario | expected behavior |
|---|---|
| merged `nk_point.py`, closing command | exit 0, Z 0.6519, r 2.06×10⁻¹⁶ |
| `--mutate=shift` | exit 1, R 2.89 |
| `land_zero`, `land_sign`, `land_m`, `aw_nowt`, `nolanding`, `wt_one`, `gam_drop`, `C_low` | still close (finding) |
| `norm`, `inverse` | exit 1 (Z 1.670, 1.956) |
| `nk_second.py` at (90, 51, 50) | exit 1, win_c 183 |
