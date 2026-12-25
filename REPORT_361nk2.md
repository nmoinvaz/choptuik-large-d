# #361: the second solution's certificate at D = infinity, second program

## Verdict

**Closes: yes.** `nk_second.py --dd` certifies the second solution on the full block (100, 81, 80), n = 16464, at rho 1/48:
Z = 0.634530, Y0 = 1.86e-23, a zero within 5.31e-23 of the centre and no other within 3.98e-18, Delta =
1.4960227810077374486 +- 4.7e-20 (the certificate's enclosure). Exit 0, 67 min, 15.3 GB at the highest.

Its zero is `nk_point.py`'s: centres 2.6e-29 apart, r_t <= 1.37e-20 against a uniqueness radius of 3.59e-19 (margin 26).

Status: certified (computer-assisted). Trusted: IEEE doubles, a classical BLAS (Accelerate here), python-flint 0.9.0 /
FLINT 3.6.0, multidouble, `nk_second.py`, and for the join also `nk_point.py` with `nk_fixed.py` and `nk_cert.py`. No
independent review of the new code yet.

One launch without `MallocLargeCache=0` reached 19.3 GB (under the 22 GB limit). I stopped it after a minute and
started it again with the setting.

## Commits (branch wip/i361-second-nkdd, from f2cf08431)

- fd66597c7 inner_conv: take nk_second's block in double-double behind --dd
- 4181b33c1 inner_conv: tighten and chunk nk_second's double-double block
- 4249201de inner_conv: form I - R in place in nk_second's first refinement
- ec37504ac inner_conv: report peak memory in nk_second --dd and free chunk arrays
- b4ab1552a inner_conv: keep nk_second --dd's inverse on disk and time its stages
- 4363e01c3 inner_conv: record nk_second --dd's block before the other classes
- ba3193683 inner_conv: add a whole-box polish to second_361_run
- 6f51f2e7f inner_conv: join nk_point's zero to nk_second's
- 7fb4401ba inner_conv: round the join's radius conversion outward
- 39ea50e97 solver: search smaller radii when none of the usual grid holds
- b8373bc76 solver: probe the double-double block with direct convolutions
- efe964eba solver: widen the join's radius control so that it fails
- 2b9e15d0b solver: add two controls that the double-double probe must fail
- fb493d7a1 proof: write up the second solution's block in double-double
- dafe670d4 proof: write section 8's point commands out in full
- 11261e7f0 proof: state what section 8 certifies and how its centre was made

## Commands and exit codes

Logs in raw `I361-second-nk-mm5/`.

| command (log) | exit | decisive line |
|---|---|---|
| `verify` (100,81,80) `--dd --probe=8` (full.log) | 0 | Z 0.634530, radii [5.3088e-23, 3.9811e-18], probe 0.9979, dd check passes |
| the run before it, FFT probe (full_run2.log) | 1 | probe: two columns at 1.0053 and 1.0041 times their bounds |
| `probe_direct.py` (probe_direct_pass.log) | 0 | largest measured/bound 0.997883 |
| `--mutate=tabs` (probe_direct_tabs.log) | 1 | 48 columns fail, up to 2.00 |
| `--mutate=pbound` (probe_direct_pbound.log) | 1 | 3 columns fail, up to 1.008 |
| `--mutate=prow` (probe_direct_prow.log) | 1 | 33 columns fail, up to 7.95 |
| `block` (30,21,20) `--mutate=dfent` (mut_dfent.log) | 1 | arb check, difference/bound 46 |
| `block` `--mutate=norefine` (mut_norefine.log) | 1 | rounding part 1.204 |
| `block` `--mutate=noterm` (mut_noterm.log) | 1 | arb check, difference/bound 1422 |
| `second_361_run.py polish` from centre48_ns.json (polish_doc.log) | 0 | 26 steps, block F 1.3e-32 |
| `compare_centres.py` against the full run's centre (compare_centres.log) | 0 | 2.7e-33 apart, same omega |
| `compare_centres.py --mutate` (compare_centres_mut.log) | 1 | 1.0e-20 apart |
| `verify` (30,21,20) `--dd --probe=8` on it (doc_1334_none.log) | 1 | Z > 1 at this block; probe 1.0000 passes |
| the same, `--mutate=pbound` (doc_1334_pbound.log) | 1 | probe FAILS, 1.0101 |
| the same, `--mutate=prow` (doc_1334_prow.log) | 1 | probe FAILS, 4.9276, 17 columns |
| `verify` first solution `--dd --probe=8` (first_dd.log) | 0 | Z 0.724332, probe 0.9975 |
| float64 path, base commit and new (old_base.log, old_new.log; `cmp`) | 1, 1; cmp 0 | byte for byte equal |
| `compare_point.py` on nk_point's two centres (compare_point.log) | 0 | omega 3.2e-27, Y 3.3e-20 apart |
| wrap_prose, proof_status_lint, check_links, make_doc_index, check_csv_makers, check_la_sites | 0 | all pass |
| `point 160` centre step (join_a_centre.log) | 0 | residual 3.3e-20 to 2.6e-35 |
| `point 160` closing (join_b_closing.log) | 0 | CLOSES, within 1.3e-20, Z 0.6520 |
| `point 160 ... --mutate=shift` (join_c_control.log) | 1 | DOES NOT CLOSE |
| `join` on full.json (join_f_join.log) | 0 | SAME ZERO, margin 26.3426 |
| `join --mutate=shift`, `radius`, `delta` (join_f_join_*.log) | 1 | NOT JOINED |

## For t5's two points on the probe

1. No part of Z or Y0 is formed by `fftconvolve`; Z does not change. The table of how each part is formed and where its
   rounding is counted is in section 8. The window sums are direct sums of nonnegative numbers, covered by the factor
   1 + 1e-9 on each input array (longest sum under 1e6 terms, so at most 1.1e-10 relative).
2. The probe's limit is unchanged. A bound 1% lower fails it, and so does 1e-15 on one block row. The planted row is
   the one where A's column is largest. On rows whose column of A is below about 5e10 (all but 523 of 16463), 1e-15
   passes unseen.

## The join's factor

- My first join forecast took the radius in |Y| + |omega| as rmax/4.1. That was an estimate and it was wrong.
- The right factor is 11.07 (11.071570), from `original_norm` on the centre's integers. It is evaluated in arb, the upper
  end of the ball is compared with rmax, and the largest radius that fits is rounded down.
- r_t <= 1.37e-20 against 3.595761e-19 with the measured rmax 3.981e-18.
- New centre `centre_36_m131.json`, sha256 5981245316894f4e0f1d6ef59bf104021eced83925287a1d93ba2d321214f731. Old one
  (run36c's) sha256 2ca8109cb8fe0b59da2e63b7ebf6954edbed2abba58bc4799b661f3795928a7d. omega differs by 3.2e-27 and Y by
  3.3e-20 in l1 (leading parts). Delta: old 1.496022781007737 +- 5.22e-16, new 1.49602278100773744865 +- 8.47e-21,
  inside the old ball. Each +- is its certificate's enclosure.

## Not done

- No independent review of the `--dd` path or of the join.
- `probe_direct.py` ran the three probe controls on the full block from the kept inverse. Through
  `second_361_run.py`, `--mutate=pbound` and `prow` ran only at n = 1334. There the unmutated run also exits 1 (Z > 1),
  so the probe line is the evidence.
- The full run's centre `centre48_full2.json` was made by `fbox.py` and two polish stages, not by the one command
  section 8 gives. The command was run and gives a centre 2.7e-33 away; the full block was not rerun on it.
- `out-361nk2/keep_full` holds 6.5 GB of kept arrays (too large for the raw repository). They can be deleted.

## Wrong in the notes or the task

- `proof/A_all_second.md` section 9's command reads `start_first.csv`, which is not in the repository. A rebuilt start
  (`start_first.py`) gives Y0 4.38e-15 where the section says 4.03e-15; everything else agrees.
- `proof/A_all_second_nk.md` section 7's `centre` command leaves F near 1e-16 outside the block, which cannot close
  here. Section 8 says so and `second_361_run.py polish` fixes the centre.
- Its table row for `farm_*` had unescaped bars (from the base commit), which made `check_links.py` exit 1. Escaped.
- The task's n = 16465 is 16464 real unknowns.

## Proposed findings row

certified: the second echoing solution at D = infinity has a certificate from both programs (#361). nk_second.py --dd closes on (100,81,80) at rho 1/48: Z 0.6345, Delta 1.4960227810077374486 +- 4.7e-20 (enclosure); its zero is nk_point.py's at rho 1/36 (margin 26). The block needs double-double: in float64 its rounding terms were 446 at n = 5734. Not independently reviewed.

## Proposed issue comment

The second solution at D = infinity now closes with the second program too.

`nk_second.py --dd` takes the block in double-double and certifies (100, 81, 80), n = 16464, at rho 1/48: Z = 0.6345,
Delta = 1.4960227810077374486 +- 4.7e-20 (the certificate's enclosure). It is the same zero as `nk_point.py`'s at rho 1/36
(margin 26). The float64 path is unchanged. Section 8 of proof/A_all_second_nk.md has the bound, the controls and the
commands. The new code has had no independent review.
