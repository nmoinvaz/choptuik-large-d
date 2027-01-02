# slope2 (#1326): the second condition with a falling rate

## Verdict

My calculation gives **no h and no b**. At the second power the core's wave, taken as a saddle of the analytic law, is
e^7.7 to e^12.5 over what the tails leave (D 3.5 to 5, |b| <= 0.06), and one stretch from reversal to reversal gives
e^6.8 or more. That saddle lies just after the start of the rest at D 3.5 and before it from D 4 on, so the reversal
sets this condition and a steady core cannot.

The other calculation's h reproduce (D 4, solutions 4 to 6: -0.8, -0.2, 0.0 %). Its second condition holds only in the
mean of two curves, and its own commands move h further than its table quotes.

## The task's questions

1. **Tails at q = 1:** not zero. 4 Theta e^(-nh) e^(lam_q Q) pi/(w0 sin pi lam_q), same Theta at every q, Q = artanh(s/3) + w0/2.
   Core with slowly changing F: tail e^(gz)[1 + eps(alpha + beta z + gamma z^2)], then a saddle over a superposition of
   complex plane waves. Both checked on planted sums.
2. **The integral:** no ends inside the rest. Written and committed before any h (846b20624). It is valid only with the
   saddle time inside the rest, and at q = 1 that fails from D 4 on.
3. **Forecast:** a root near solutions 3 to 6, chance 60 %. **Missed.**
4. **h, b, F at the field's zero:** none.
5. **Dependence on my choices:** no h to move, no accuracy to state.
6. **b h against w0:** not given by my calculation. In the other one it is at most 1.32 at D 3.4 to 5 (w0 1.10 to 1.54, below
   w0 in every row), solved 0.6 to 1.16. Its long-rest limit (about 1.1 at D 4, 1.4 at D 3.4) I did not check.
7. **The other calculation** (wip/i1326-tilt, 083b3c481), refutation:
   - Each of its two curves alone misses I_1 = T_1 by 19 to 31 T_1 (D 3.4), 141 to 298 (D 4), 1900 to 7600 (D 4.5).
     The mean cancels them. T_1 is far under the error of the sum.
   - In my saddle formula its roots leave the core e^5.4 to e^6.7 over the tails in the three rows where the saddle is
     inside the rest. So the roots rest on the ends of its sum.
   - Chosen after solved values were seen (its section 4 says so): beginning, stop, curves, family. The stop taken is the
     last of the list.
   - Its `choices --D=4`: begun at F = 4, +0.7 to +1.0 %; stop 0.05 h, +1.7 to +2.8 %; p = -0.5, +2.0 to +2.2 %; as chosen
     -0.8 to 0.0 %. Its table leaves the first out (range F = 8, 6, 5) and quotes narrower stops and p. Its own closing-part
     rule rejects the early stops.
   - **What does not survive:** that two conditions are met, and "good to 0.5 to 1 %". The slope's "-11 to +15 %" holds
     from solution 4 only (solution 3: up to +30 %).
   - **What does:** D 3.15 to 3.35 and solution 5 at D 3.4, 3.45, never compared before: rms 1.0 to 1.6 % against 4.2 to
     7.2 % for a constant rate. I could not refute that.

## Commits (wip/i1326-slope2, on origin/main e03814547)

    846b20624 notes: forecast the falling rate and fix the choice of the integral
    cc434b9f8 newmath: compute the second condition with a falling rate
    ae7abe442 newmath: tabulate the second condition over the slope
    2f81a8c58 newmath: set the other calculation beside the second condition
    c98655781 notes: report that the second condition has no root here
    e9afb33f3 newmath: mutate the scan by taking the first power twice
    6ab65abca notes: index the second calculation of the falling rate
    92aad1aed notes: name the logs of the second calculation

Raw: choptuik-large-d-raw3, I1326-slope2-desktop-pc, 7f043b8.

## Commands

`python3 solver/newmath/rest_slope_second.py CMD`, one thread each.

| command | exit | decisive line | log |
|---|---|---|---|
| check | 0 | 34 ok, failed checks: 0 | r10/check.log |
| against --other=DIR | 0 | at least 19 on each curve, at most 2.7 in the mean; e^5.4 inside the rest | r11/against.log |
| equation --mutate=coef | 1 | equation missed by 2.1, 16 on random jets | r9 |
| tails --mutate=sign | 1 | summed tails rest 0.0111 | r9 |
| core --mutate=source | 1 | residual ratios 2, not 4 | r9 |
| wave --mutate=corr | 1 | planted miss 1.7e-2 | r9 |
| against --mutate=onecurve | 1 | mean 7596.7, bar 10 | r9 |
| scan --mutate=same | 1 | over the tails by e^0.0, 11 checks fail | r10/scan_same.log |

The r9 mutations ran on the script of 2f81a8c58. The only later code change is the scan's mutation.

Repository: wrap_prose --since origin/main 0; proof_status_lint 0; check_links 0; make_doc_index write then check 0
(LF restored); solver/proof/check_la_sites 0; check_csv_makers 0.

## Faults of my own

- The first mutation of the scan (a real rapidity) crashed the saddle search and exited 1 with no check run. Replaced.
- One edit script truncated rest_slope_second.py (a bad newline argument). Restored from commit ae7abe442, nothing lost.
- A mistaken rerun overwrote r1/write.log. The table it made is in ae7abe442.
- The venv is out-second's (it has sympy and python-flint), not the lowd28 one.

## Not done

- No h, b or F.
- The core's second tail and any end of the integral are not kept. In the other sum at D 3.4 the second tail carries 8 to 10
  T_1 and the first 14 to 18, far under the e^5.4 (220 T_1) of the saddle.
- No description of the reversal, which the second condition needs.
- The long-rest limit of b h is not checked. My script uses the other calculation's code for its sums.

## Wrong in the notes (branch wip/i1326-tilt, PERIOD_TILT.md)

- Section 4, "beginning": the range is given as F = 8, 6, 5. `choices` also runs F = 4, which moves h by up to 1.7 %.
- Verdict 2, "good to 0.5 to 1 %": the choices move h further (above).
- Verdict 3, the slope's -11 to +15 %: says nothing of solution 3, +20 to +30 % at D 3.4 to 4.5.

## Proposed findings row (numerical evidence)

At the second power on the past light cone, a steady core whose rate falls as arcoth F = y0 + bt, taken as a saddle,
is e^7.7 to e^12.5 over the tails (D 3.5 to 5, |b| <= 0.06): no h or slope. The saddle is at or before the start of the
rest, so the reversal sets this condition. PERIOD_TILT.md's roots meet it only in the mean of two curves.

## Proposed relations row

    topic: Echoing period
    thing_a: half periods of the solutions
    thing_b: second power on the past light cone, rate falling during a rest
    relation: A steady core with arcoth F = y0 + bt, taken as a saddle of the law, cannot meet the condition at the second power, so it gives no h and no slope.
    kind: none
    status: numerical evidence
    valid_for: D 3.5 to 5, |b| <= 0.06
    how_well: over the tails by e^7.7 to e^12.5; the saddle is at or before the start of the rest
    source: notes/REST_SLOPE_SECOND.md

No row of relations.csv is confirmed or refuted. R292 (constant rate, one root per solution) was not tested here.

## Proposed issue comment

A second calculation of the falling rate gives no half period: at the second power a steady core is thousands of times
over what the tails leave, and the condition is read at the reversal. The roots of the first calculation reproduce, but
meet that condition only in the mean of two curves and move by up to 2.8 % with its choices. Its out-of-sample gain over a
constant rate stands. notes/REST_SLOPE_SECOND.md on wip/i1326-slope2.
