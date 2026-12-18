# Triage of the next oldest open tasks (2026-12-18)

This is a triage note, not for main. Read-only; main at 855060ff; raw fetched 2026-12-18 12:50 UTC (origin/main
4c967db5a). Nothing edited, commented, labelled or closed.

## Runs

| command | exit | result |
|---|---|---|
| `nice -n 10 /Users/nathan/venv-314/bin/python -I hsig_round.py <repo>/solver/inner_amp` (script below) | 0 | (H_σ)'s radius is below half a unit of the strings' 20th digit at orders 1–7 at all three nodes; k = 1 at ω∞: 3.3e-25 against 5.5e-21 of \|s₁\|; k = 8 reads the other way, 2.6e-20 against 1.9e-20 |

The script rebuilds `entire_cert_omega.py`'s radius rule (lines 190–199: 10 × (fit error + J spread), the fit error by
`sigma_err_fit.recompute` with a1 from `scan39J1000`) and compares it with the rounding of `sigma_str`:

```python
import json, sys, os
sys.path.insert(0, sys.argv[1]); import sigma_err_fit as SEF; import mpmath as mp; mp.mp.dps = 40
D = sys.argv[1]; W = ("0.9900", "1.0000", "1.0100")
def half_ulp(s):
    d = mp.mpf(s); e = int(mp.floor(mp.log10(abs(d)))) if d != 0 else 0
    return mp.mpf(10) ** (e - 19) / 2
for w in W:
    r = json.load(open(f"{D}/scan45J1250/sigF_w{w}_K45_J1250_p1280.json"))
    rows = SEF.recompute(r, SEF.a1_of(json.load(open(f"{D}/scan39J1000/sigF_w{w}_K39_J1000_p960.json"))))
    b = json.load(open(f"{D}/scan43J1500/sigF_w{w}_K43_J1500_p1280.json"))
    out = []
    for k in range(1, len(b["sigma_str"])):
        x, y = (mp.mpf(v) for v in r["sigma_str"][k]); m = abs(mp.mpc(x, y))
        sp = max(abs(x - mp.mpf(b["sigma_str"][k][0])), abs(y - mp.mpf(b["sigma_str"][k][1])))
        rad = 10 * (rows[k][2] + rows[k][3] + float(sp))
        hu = max(half_ulp(v) for v in r["sigma_str"][k])
        out.append((k, float(rad / m), float(hu / m)))
    print(w, "rad < half-ulp at", [k for k, a, h in out if a < h], "k1 %.1e %.1e" % out[0][1:], "k8 %.1e %.1e" % out[7][1:])
```

## Table

| # | class | evidence | what remains | h |
|---|---|---|---|---|
| 362 | OWNER | gate not met: P5_scope.md:231, :250 ("only if step 4 says (H_T) is provable"); #363's test 2 stops at order 3 (F708, P5_scope.md §6.7, main 6d901ec9) | close not planned, or label blocked on #363 | 0 (months if pursued) |
| 687 | OWNER | `amp_flint_par.py:782`, `:858` still write 20 digits; PADE_FAR_END.md §10.6: no quoted twin number needs more; Runs: P5_cert's (H_σ) radius is under the strings' rounding at k = 1–7 | pick the (H_σ) fix; drop the twin reruns | 1 (half-ulp term) or 0.5 + runner hours |
| 691 | SUPERSEDED | #703 (PADE_FAR_END.md §15, main a8c3af19): the low set reaches the misfit only at 1e-5–1e-4 of σ₂₂; sibling #690 closed superseded 2026-12-02 | nothing | 0 |
| 692 | SUPERSEDED | #719 is this class with the zero located and Q where #703 points (#703's recommended task 1) | nothing; unblocks #719 | 0 |
| 705 | OWNER | arc classes never refitted with the zero located (PADE_FAR_END.md §14, line 1800: "The arc classes were not refitted here"); D_entire.md 7.4 keeps #672's verdict for the chord class only | twin-line decision; recommended: run this one | 1 |
| 706 | OWNER | with the zero located the far end no longer helps (#702, D_entire.md 7.4); the full grid was not redone | twin-line decision | 2–3 |
| 719 | OWNER | `blocked` on #692 (superseded here); #718, #746, #747 located nothing (PADE_FAR_END.md §16–18) | twin-line decision | a few |
| 748 | OWNER | `blocked` on #746 and #747, closed 2026-11-17 and 2026-11-18 without locating the set, so by its own rule it is runnable; the coordinator deferred #747's follow-ups ("can't locate a second set at the series' present noise level") | twin-line decision | several |
| 886 | OWNER | hold trigger passed: `fixed_point_M.py` changed 2026-12-02/03 (f2b412ec, 880f8add, 1f88b37a, 5c3af0af; #1155, #1159), hash now 1f1945fa8089f4b1, fix not in it (`data_table`, fixed_point_M.py:725, builds its boxes at 53 bits; `main` sets `ctx.prec = 320` only at :773, after the data-table branch) | apply now, at the next change, or close | 0 or 2–3 |
| 995 | DONE | F183 (raw I995-mac 3b74d753); #1013/#1020 persistence; F194, F227, F232, F238, F241, F409, F576 | nothing here; #1076, #1081, #1272 carry the rest | 0 |
| 996 | DONE | negative: route closed by #1016 (P6_scope.md §2.6, :268, main c39ed13e; F184); M = 9 noise-limited (F193); raw I996-dh170 82aee87b | nothing; DIRECTION_REVIEW §2.5 lacks this result | 0 |
| 997 | SUPERSEDED | (a) DIRECTION_REVIEW §2.6 (#1014: D* 2.9941 at M 320 and 384), D 3.04315 rerun stopped (raw I997-dh610 ee591480); (b) LOW_D_SONIC.md (main d0b816bf); #1153 walk to D 3.00884375 (hp/data/delta_tilted_lowD.csv), #1302 | nothing | 0 |
| 1021 | SUPERSEDED | F218 (fu021, raw I1021-rpi5 425ba356); #1076's extended-precision recount (raw I1021-dh610 3d274b5d: 8 zeros, 1 leaf left), jump narrowed to two S₃ roots (64847d86, c503e754), #1076 parked | nothing; #1076 waits on a sheet-following recount | 0 |
| 1023 | RESEARCH | open line RT_FORMULATION.md:2000; caveat :1992–1998 (#1022: isolated ill-conditioned root not excluded); no hold option in `solver/rt/`; stage 3 design 1–2 weeks (P7_scope.md:436) | next: the held-q re-solve the coordinator asked for (MAC code, then RUNNER) | 4 + 1–3 |
| 1025 | MAC | matter/ell1_roots.csv: λ₁ 2.8730 (D 10.5, k_c 47), 2.0379 (17.0, k_c 71), 1.9745 (17.5, k_c 63), −0.0125 (23.0625, k_c 111); F198 (λ₁ − λ₀ crosses 0 at D 16.569); ELL.md:386, :399, :423 still quote the D 5–9 bracket and "λ₁∞ slightly above 2" | rewrite ELL.md §7 and §9's first item from the stored roots, then close | 2–3 |
| 1040 | RUNNER | fixed by #1047 (merged 9980cd93), notes audited (e34798a1, cba19709), loop records aec94f7a (check 6); step_timing_check.py failed checks 2 and 4 on dh610 (raw d1f01c6e) and win2 (a4b4955e) | rerun on an idle Linux runner, then close or revise the check | 0.5 |

## #362 after #363

Yes, #363's result changes #362's class, from RESEARCH (gated on #363) to OWNER.

- P5_scope.md puts rigorous σ₂…σ_K after item 4 and runs it "only if step 4 says (H_T) is provable" (:231, :250),
  because with (H_T) unproved the theorem stays conditional either way.
- Step 4's route, test 2 of D_entire.md 7.3, stopped at order 3 (F708, P5_scope.md §6.7). The replacements in §6.7
  (a Grönwall bound along log j, or a Cauchy bound on one circle) are untested proposals that first need the solution
  at complex amplitude.
- So no gate can open soon. #362's plan already lives in P5_scope.md §4 item 3 and D_entire.md §6.6.
- One by-product points the other way and does not change this: §6.7 says the order-3 split could tighten the
  rigorous σ₁ of D_entire.md 6.5 "if item 3 of section 4 is ever done".

## Drafted closing comments

**#691 (superseded).** Closed as superseded by #703 and #718 (notes/PADE_FAR_END.md §15–16; main a8c3af19,
b030e1ff). This task asked for the direction of the low second set ending at 1.69 − 0.74i, the only set that reached the
real twin misfit with the zero factor at x_ref (#667). With the zero at the real one (#703), that set reaches the misfit
only at 10⁻⁵–10⁻⁴ of σ₂₂ and never scatters the approximants, so it is no longer the candidate. The candidate became a
set near P0 + κ⋆, which #718, #746 and #747 tested. #690, rescoped together with this task, was closed as superseded on
2026-12-02 for the same reason.

**#692 (superseded).** Closed as superseded by #719. This class (the κ⋆ chord plus a short segment ending at a free Q)
was set up before #702 and #703 found that the zero factor's offset carried most of the real misfit. #719 is the same
class with the zero located and Q placed where #703 points (#703's recommended task 1), with its own planted control.
#719 no longer waits on this issue.

**#995 (done).** Closed as done. The first experiment ran and passed its checks: the adaptive M = 1 count found the
known zero and the planted factor (comment 7003799455), and the radius ladder resolved the box below A 3.98 with 25
zeros (F183, raw I995-mac 3b74d753). The M = 3 persistence test ran in #1013 and #1020 (4 persist, 13 undecided, none
an artifact). What followed:
- the two low-ω M = 5 zeros are truncation artifacts by #1027's rule (F194);
- two excited M = 3 zeros are certified (F227) and located in extended precision (F232);
- at M = 5 the second persists (F241, F409) and the first is not located (F238);
- S₁'s second zero has one zero at M = 3 and one at M = 5, and is undecided at M = 7 (F576, #1272).

No zero has passed #1027's rule at M = 7, so the hp seed at D = 40 has nothing to start from yet. The open threads are
#1076 (the M = 3 cells left unvalued, which replaced #1021), #1081 and #1272.

**#996 (done, negative result).** Closed as done, with a negative result. The first experiment ran:
`amp_trunc_hiermodel.py` at M = 3, 5, 7 and 9, with 180 against 120 digits checked (raw I996-dh170 82aee87b). Its
route is closed. hier's truncated models carry ln j terms in their late orders from σ_{M+1} on, which the full model
lacks (F184; #1016, P6_scope.md §2.6, main c39ed13e). So Δσ_{M+1} depends on J without a log column and on the log's
convention with one, and the shifts cannot be compared with p₃ − 1, p₅ − 1 and p₇ − 1. M = 9 itself is noise-limited
(F193, #1028). The 10⁻⁵ tension stays open in DIRECTION_REVIEW §2.5, which does not yet record this result.

**#997 (superseded).** Closed as superseded by #1153 and #1302.
- (a) The Taylor series: at D 3.0475, M 320 and M 384 agree on orders 3–6 to 5.9×10⁻⁶, and the ratio fit puts the
  nearest singularity at D 2.9941 (#1014, DIRECTION_REVIEW §2.6). The rerun at D 3.04315 stopped when order 1's GMRES
  diverged (raw I997-dh610 ee591480).
- (b) The RT code does not reach low D as it stands, but warped marching curves in hp's gauge crossed the sonic closing
  at M 128 (notes/LOW_D_SONIC.md, main d0b816bf). The closing is a wall of the marching curves, not of the family.
- #1153 continued the family below the closing, to D 3.00884375 (hp/data/delta_tilted_lowD.csv), and #1302 goes lower.

**#1021 (superseded).** Closed as superseded by #1076. The recount of record valued 21 of the 32 cells (comment
7064991335). fu021 cut the unresolved leaves from 33 to 17, 16 of them blocked by the 10σ guard alone (F218, raw
I1021-rpi5 425ba356; accepted in comment 7078220073). #1076 then valued the guard-blocked points with the inner solve in
extended precision. Its recount found 8 zeros and left one leaf (raw I1021-dh610 3d274b5d), and that leaf is a seed
switch between two roots of S₃ along A = 3.7873456 (raw 64847d86, c503e754). #1076 is parked until a sheet-following
recount exists. The two excited M = 3 zeros counted here are certified (F227) and located in extended precision (F232).

## Owner questions

1. **#362.** #363's test 2 stopped at order 3 (F708), so P5_scope.md's gate for rigorous σ₂…σ_K is not met: close #362
   as not planned, keeping the plan in P5_scope.md §4 item 3, or keep it open labelled blocked on #363? Recommended:
   close.
2. **The Padé-twin line (#705, #706, #719, #748).** #746 and #747 located nothing, their follow-ups were deferred
   (2026-11-17, 2026-11-18) and #690 was closed (2026-12-02): close all four as not planned, run #705 alone and close
   the rest, or run all four (1, 2–3, a few and several hours on the Mac)? Recommended: #705 alone. It is the one that
   settles a gap stated in D_entire.md 7.4, whether "no short twin" holds in the arc classes with the zero located.
3. **#687 and (H_σ).** P5_cert's (H_σ) takes s_m as the files' 20-digit strings, but at orders 1–7 its radius is up to
   four decades below their rounding (Runs). Add half a unit of the 20th digit to each radius in
   `entire_cert_omega.py` and rerun it, do #687 as written (full strings, three J 1250 reruns at 1280 bits on a
   runner), or record the gap? Recommended: the half-unit term, and close #687's twin reruns as not planned. By
   arithmetic the term adds at most 5×10⁻²⁰ × 1.55×10⁵ ≈ 8×10⁻¹⁵ to δ at ω∞ (weights sum from
   `solver/proof/logs/entire_cert_omega_real.log`), against δ of 2.3–3.2×10⁻⁸, so no verdict should change. It is
   still a certificate change and needs a review.
4. **#886.** The hold's trigger passed without the fix (four changes of `fixed_point_M.py` on 2026-12-02/03, hash
   now 1f1945fa8089f4b1): apply it now (new hash, rerun the two data files, re-quote the hash at AGENTS.md:152,
   proof/A_M.md:328 and :400, proof/A_M2.md:357 and :486, proof/A_M2_review.md:293), apply it with the next planned change of the file, or close as not planned?
   Recommended: close. No verdict depends on it, `start_cover_M2.py` already tests the box both ways, and
   notes/PRECISION_SURVEY.md:52 records the 53-bit first row.

## Mac items, in order

1. #705, only if Nathan picks it in question 2: zfit and nozero in the stepped-arc and smooth-arc classes, with the zero
   located by l2 at M = 20, planted first (about 1 h).
2. #1023's code step: a re-solve of the RT system at D 40.02 with one coordinate held (`solver/rt/` has no such
   option), with a planted check where the held coordinate must come back, as the coordinator's comment on #1023
   asks. About 4 h. Its run is a RUNNER item.
3. #1025: rewrite matter/ELL.md §7 and §9's "Larger D" item from matter/ell1_roots.csv and F198, F274, F298. The D 5–9
   bracket (ELL.md:386) and "λ₁∞ slightly above 2" (:399) are contradicted by the stored roots, which fall through 2
   between D 17.0 and 17.5 and reach 0 near D 23 (κ 0.7 roots; F298 puts the corrected zero at about 23.17–23.23). No 1/n extrapolation: the branch is not in an asymptotic regime
   there. Then close #1025, pointing to #1101, #1103, #1104 and #1105 for D ≥ 20. About 2–3 h.

## Runner items

| # | where | command or outline | cost |
|---|---|---|---|
| 1023 | win (the D 40.02 states are on it: `I951-win/solves/k0c_D40_mutnorows_D40.0201_32x121.npz`, `I1018-win/Q_c24.npz`) | after Mac item 2: re-solve at c + δq with q held, δ = 1e-17; on a root set it reaches the solver's floor, at an isolated root its residual stays near σ_q δ ≈ 2e-26 (coordinator, #1023 comment 7014129612) | 1–3 h (#1022's six rt_sigma runs took 3 h 39 min) |
| 1040 | an idle Linux runner on main's hpkernel build (not dh170 until m488 ends) | from `hp/`: wait for an idle machine, then `nice -n 10 python3 step_timing_check.py --reps=5 --threads=4` (expect 0) and `--reps=3 --threads=4 --mutate=drop` (expect 1, check 1 alone failing). If it passes, close #1040 as fixed with the load caveat; if not, the check's design is revised (coordinator, comment of 2026-11-20 08:21) | minutes of CPU |

## Stale labels

| # | label | last evidence | days |
|---|---|---|---|
| 996 | running | comment 2026-11-19 09:28 UTC; raw I996-dh170 82aee87b, 2026-11-19 | 29 |
| 1021 | running | fu021 ended 2026-11-22 10:57 UTC (raw I1021-rpi5 7a89194b); #1076's later runs in I1021-dh610 to 2026-11-25 | 26 |
| 1025 | running | comment 2026-11-27 18:25 UTC; raw I1025-win 4078d4757 and I1025-macm3, 2026-11-27 (I1025-mac e82fada82 on 2026-12-13 only pushed leftover files) | 21 |
| 1040 | running | raw I1040-win2 a4b4955e, 2026-11-20 | 28 |
| 748 | blocked | its blockers #746 and #747 closed 2026-11-17 and 2026-11-18 | 30 |
| 719 | blocked | blocked on #692, superseded above | — |

## Discrepancies found

- P5_cert's (H_σ) is not literally true at orders 1–7: its radius is below the 20-digit strings' rounding there
  (Runs). The certificate's δ is not affected at its printed digits (question 3).
- matter/ELL.md §7 and §9 (lines 386, 399, 423, 431) predate #1025 and contradict matter/ell1_roots.csv and F198.
- notes/DIRECTION_REVIEW.md §2.5 (line 239 on) does not record #996's result (P6_scope.md §2.6 does).
- #886's hold was meant to end at the next rerun of the stored runs; the reruns of #1155 and #1159 did not include it.

## Progress

- 2026-12-18 12:57 UTC: issues, comments and raw folders read; table in progress.
- 2026-12-18 13:02 UTC: all sixteen classified; (H_σ) rounding check run, embedded script rerun as written (same output).
