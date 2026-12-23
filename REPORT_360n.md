# Re-tuning pattern and delta_7 beside delta_5 (#360), branch wip/i360-m9b

## Verdict

3. The M = 7 pattern does not repeat. |dF3|, |dF5| over |F_M| are 0.277, 0.114 at M = 7 and 0.135, 0.036 at M = 9
   (dF7: 0.053). Route 2 of section 3 has no support from it: an operator that is the same up to a shift in label space
   would give dF7/F9 = 0.114 and dF5/F9 = 0.277. Two instances in raw F_nu do not refute it.
4. |delta_7| / |delta_5| is 0.0352 at radius 0.11 and 0.0349 at 0.10 (-0.9%). r1 is usable across M at one radius.
   |delta_5(p5)| = 7.69 and 8.13. Numerical evidence, point values.

Definition for 3: dF_nu = F_nu (M model tuned at the M - 2 zero) - F_nu (M - 2 zero), over |F_M| of that tuned state.
M = 7 is in multiprecision here and matches the double-precision 0.28, 0.11 of B_tail_M7 8.1.

## Commits (on 3635d2db)

    a131656d notes: bring P6's summary bullets up to the M = 9 zero
    28717c1f inner_stokes: tabulate how the lower harmonics re-tune by M
    fa473689 notes: compare delta_7 with delta_5 at the same radii
    last     this report as REPORT_360n.md (drop it)

Raw: I360-macm3/m9 (6d90d8304) and I360-macm3/m9b (tip 1d26e37ee). I360-macm3/README.md was added, since make_index.py
needs it.

## Commands

From solver/inner_stokes, R = the raw clone's I360-macm3.

| command | exit | decisive line |
|---|---|---|
| zeros_by_M.py csv --m9=R/m9/tune_p3_k1.json | 0 | zeros_by_M.csv byte for byte |
| m7_wind.py tune, M = 7 at the M = 5 zero, rho 0.11 | 0 | converged, 8 evaluations, 4214 s |
| the same at rho 0.10, --from the first | 0 | converged, 2 evaluations |
| zeros_by_M.py retune --rec=R/m9b/tune_m7p5_r11.json --rec=R/m9/tune_r11_final.json | 0 | retune_by_M.csv |
| the same with --mutate=harmonic | 1 | M = 7, nu = 3: 0.3031 against 0.2763 |
| zeros_by_M.py delta (the four tunes: m9b r11, r10; m9 r11_final, r10b) | 0 | delta_by_radius.csv |
| zeros_by_M.py delta --mutate=point | 1 | off the M - 2 zero by 1.0e-09 |
| zeros_by_M.py check / --mutate=nodemix | 0 / 1 | PASS / FAIL |
| wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py | 0 | pass |
| make_doc_index.py check, check_csv_makers.py, check_la_sites.py | 0 | pass, 0 sites left |
| check_numbers.py --selftest | 0 | 3225 of 3225 |

## Not done, and what to check

- The M = 9 re-tuning ratios have no independent check; only M = 7's do.
- One sentence of section 2.1 and the paragraph under section 4's table were also edited, to agree with 2.7. The first
  summary bullet still quotes the coupling only to M = 7; it is not wrong.
- B_tail_M7 8.1 reads the pattern as an O(1) coupling roughly independent of nu. At M = 9 the ratios are 2 to 8 times
  smaller. Not edited.
- check_numbers.py has no check for the new numbers (not a file the task named).

## Proposed findings row

Numerical evidence: M = 7's re-tuning pattern does not repeat at M = 9 (dF3, dF5 over F_M: 0.277, 0.114 then 0.135,
0.036), so route 2 has no support in raw F_nu. |delta_7(p7)|/|delta_5(p5)| = 0.035 at radius 0.11 and 0.10, against
the 1/4 of (R). Point values.

## Proposed issue comment

At M = 9 the lower harmonics re-tune by 0.135, 0.036, 0.053 of F_9, against 0.277 and 0.114 of F_7 at M = 7, so the
pattern does not repeat. |delta_7/delta_5| = 0.035 at one radius (0.0352 at 0.11, 0.0349 at 0.10). Details:
P6_scope.md 2.5 and 2.7.
