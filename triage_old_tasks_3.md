# Triage of the next oldest open tasks, batch 3 (2026-12-18)

This is a triage note, not for main. Read-only; main at d2b59c15; raw fetched 2026-12-18 16:15 UTC (origin/main
891c24e43). Nothing edited, commented, labelled or closed.

## Runs

Desk checks only, each under a second, on files of main and raw (raw read by `git show origin/main:...` into the
scratchpad, not checked out).

| command | exit | result |
|---|---|---|
| `nice -n 10 python series_singularity.py M512 3 6 M512 3 7 M512 3 8 M512 4 8 M384 3 8` (from `hp/`; M512 = raw `I1067-dh610/series_D3.0475_M512_N12.npz`, M384 = raw `I1067-dh610/ref/series_D3.0475_M384p_N12.npz`) | 0 | D* 2.9941, 2.9936, 2.9930, 2.9923 (M 512); 2.9930 (M 384, 3..8); μ 0.579, 0.561, 0.537, 0.480 |
| the inline script below: `planted_series(3.000, μ, 3.0475)` through the same `fit` | 0 | table under #1067 |
| `series_singularity.py --planted` | 0 | P1–P3 PASS, P4 FAIL (P4 is the documented limit, not counted) |
| `python3 -c` with `decimal` at 50 digits on three rows of `hp/data/delta_all.csv`, `delta_replaced.csv` and `ladder_fit_band.csv` at D 2828 | 0 | numbers under Discrepancies item 1 |

```python
import series_singularity as s          # run from hp/
for mu in (0.5, 0.55, 0.7):
    for k1, k2 in ((3, 6), (3, 7), (3, 8), (4, 8)):
        dk = s.planted_series(3.0, mu, 3.0475); h, m, r = s.fit(dk, k1, k2)
        print(mu, k1, k2, round(3.0475 + h, 4), round(m, 3))
```

## Table

| # | class | evidence | what remains | h |
|---|---|---|---|---|
| 1044 | OWNER | trigger met: λ₁ never turns back, 2.0379 (D 17), 1.5401 (19), 1.2475 (20), 0.9134 (21) (`matter/ell1_best.csv`); F718: not asymptotic by D 23, λ∞(ℓ = 1) open | run the M = 5 multiprecision port (days) or close | 0 or days |
| 1067 | MAC | M 512 series agrees with M 384 to 7.4e-4 through order 8 (raw `I1067-dh610/compare4_M512.log`); the reading is done here (Runs) | record the reading in DIRECTION_REVIEW §2.6 and a findings row, then close | 0.5 |
| 1071 | MAC + OWNER | ℓ = 1 stack b546a084, argument-count stack e0a7aaef, notes singles ccce527f, qdh archived (tags b7fa1eb2, 0129a65a; 744511aa); acceptance table drafted in raw `I1071-sprite/REPORT.md` §1, never posted; `hp/form_s_nk.py` not in main (notes/FAR_D_SCRIPTS.md:15–17) | Nathan's word on form_s_nk (comment 7421713100), merge it, post the table, close | 3–4 |
| 1086 | DONE | notes/LARGE_D_BASICS.md, solver/basics/ (73e118ad, de1592d1, a42fd6c8); F219, F236; tests T1–T5 to #1087 (closed 2026-12-02) | nothing here; README wording (Discrepancies item 4) | 0 |
| 1088 | ONGOING | goals met by Track A: F250, F273, F385 (D 10⁴), F451 (D 5×10⁴), F492 (D 3.2×10⁴); Track B: F335, F343; comment trail ends 2026-11-26 | D 10⁵ far point under #1098 | — |
| 1089 | DONE | LIT_GAPS_EEG.md (da1e2b67), LIT_GAPS_LARGED.md (42cf3b7e), LIT_GAPS_DSS.md (98a8b38d); F245–F248, F255, F266 | nothing | 0 |
| 1090 | DONE | F260 go/no-go; F257; notes/LARGE_D_INNER.md and solver/inner_large_d/ (6d6db67d) | nothing | 0 |
| 1091 | DONE | Track A: held jumps D 250, 300, 400 (F250; #1088 comments 7152510873, 7152791506), release by `release_ls` (#1088 comment 7153370059, F273) | nothing | 0 |
| 1093 | SUPERSEDED | its trigger (#1090 failing) did not occur: F260; form S in octo-double to D 5×10⁴ (F451) | nothing | 0 |
| 1095 | MAC | values done (F254, F282, then #1098's F287); the issue's n^(−1/2) and log n / n plants were never run (raw `I1095-mac/` has P0, P5, P6 only; `hp/ladder_fit.py` has T1–T5 and an e⁵ log e probe) | two planted probes in `ladder_fit.py`, then close | 2 |
| 1096 | DONE | multidouble `series::Relaxed`, hp da4fb6c3; checks raw `I1096-mac/check.jsonl` at D 2000, 10⁴, 2×10⁴ | nothing; #1121, #1138 carry follow-ups | 0 |
| 1097 | MAC | every chain_fit row is gone from `hp/data/delta_all.csv` since f9710ef1 (2026-12-11; direct 74–50000, ladder_fit 217–5657); the pin `hp/pinned_raw.sh` (a4f16c63) and README:567 still wait on this issue | record the backbone decision, then close | 0.5 (or 3) |
| 1098 | ONGOING | acceptance met: F287 (Δ∞ ± 5.9e-24 ≤ 1e-20), F288; D 10⁵ tail at h23 on win2 (raw `I1098-win2/ladder/D100000/tail_r2/rls.log`, ad0f90a7d, 2026-12-17); predictions posted first (comment 7443337741) | D 10⁵ record against the prediction; the floor fix waits on Nathan | — |
| 1102 | DONE | `solver/matter/ellrs/` (8cbd3d94); bit for bit at k_c 31, 55, 87 (Mac), 127 (dh370); gates on macm3, winb, dh610 | nothing | 0 |
| 1107 | OWNER | step 3 stopped by decision (b), comment 7371425459; notes/NEG_N.md (e1787f4e), F375 | march across e = 0 on dh610 or close | 0, or 9–86 runner |

## #1044: the ℓ = 1 multiplet at D = ∞ at M = 5 (OWNER)

**Premise, checked.** The issue starts the port "only if D 18–20 does not show δ turning back". It did not turn back:
λ₁ falls at every stored D, 2.0379 (D 17), 1.9745 (17.5), 1.5401 (19), 1.2475 (20), 0.9134 (21), −0.0125 (23.0625)
(`matter/ell1_best.csv`, built from raw at a742d119b). #1025 closed today with F718: the branch heads to neither 1.997
(F187) nor the D 5–9 bracket, and is not in an asymptotic regime by D 23. The κ-corrected zero is likely at D 23.17–23.23
(F298, an estimate). ELL.md §7's verdict: if F187's value is this family's limit, λ₁ has to turn and rise past D 23.

So the trigger fires, but the decision the issue was to inform ("between the readings above together with #1025's run
to D 20") can no longer be made by the M = 5 value. The finite-D side has no asymptotic regime to compare with until the
branch is followed past D 23. That work is the open ℓ = 1 issues #1101, #1103, #1104, #1105, #1109, #1111, #1112 and
#1147, which are about resolution at D 23, not about going higher.

The premise's leak factors come from `solver/matter/ell_delta.py leak` (in main via the ℓ = 1 stack; the cited
66d959a8 is not an ancestor of main, its content is). Not rerun.

**Options.** (a) Run the port: inner_ell, nested's ladder and first_order_jet's jets at about 35 digits (days of agent
time on the Mac, then runs sized by a pilot). It answers whether 1.9974 moves with M, which stands on its own as a D = ∞
result. (b) Close as not planned, keeping the plan in the issue, to reopen if the ℓ = 1 branch is followed past D 23.
(c) Leave it open, labelled blocked on that continuation.

**Recommendation: (b).** The port costs days, and its answer cannot be tied to the finite-D branch now.

## #1067: Δ's Taylor series at D 3.0475 at M 512 (MAC, short)

**State.** dh610's part is done (comment 7083755314; raw `I1067-dh610/` at 3777dd75). M 512 and M 384 agree to 1e-3
through order 8 (order 8 at 7.4e-4); orders 9–12 differ by order 1. The issue left one step to the coordinator: the
ratio fit on the agreeing orders, the windows 3..8 and 4..8, against plant P2 at the same windows. That reading is not
in any note: DIRECTION_REVIEW §2.6 (lines 311–324) stops at M 384.

**The reading, made here (Runs).** Real series against planted truths with a branch point at D 3.000
(`series_singularity.planted_series`: one regular part and one confluent term), all at D₀ 3.0475:

| window | M 512: D*, μ | plant μ 0.70 (P2): D* | plant μ 0.55: D* | plant μ 0.50: D* |
|---|---|---|---|---|
| 3..6 | 2.9941, 0.579 | 2.9948 | 2.9974 | 2.9979 |
| 3..7 | 2.9936, 0.561 | 2.9961 | – | – |
| 3..8 | 2.9930, 0.537 | 2.9969 | 2.9984 | 2.9986 |
| 4..8 | 2.9923, 0.480 | 2.9995 | 2.9996 | 2.9996 |

- The longer windows move the real D* down, away from 3.000. The plants move up, toward it.
- At 4..8 the real reading lies 0.0072 below a planted D = 3 branch point, against 0.0007 at 3..6. The fit's bias, which
  covered the 3..6 reading, does not cover this one within the planted family. That family has one structure only, so
  this is numerical evidence that the nearest singularity seen from D 3.0475 lies near 2.992, below 3, and not a claim.
- M 384's 3..8 reading (2.9930) equals M 512's. The global fits of notes/QUADRATIC_FORMULA.md put a branch point at
  2.990–3.003 (DIRECTION_REVIEW §2.6), which contains 2.992.
- M 512's ratio at order 9 is −14.3, on the trend (−14.6 at order 8), where M 384's was +151. Order 9 is not shown
  converged: that needs a third M.

**Plan (coordinator, Mac).** Add the table to DIRECTION_REVIEW §2.6 with the M 512 citation and a findings row; amend
the sentence "does not place D* below 3" (lines 322–323) to say which window it holds for. Before that sentence is
changed, run one more planted structure through the same code (a second nearby singularity, or the sonic closing's
complex pair), since a single family decides the bias here. Then close #1067. About 0.5 h. #1196 and #1201 carry the
D → 3 question from here.

**Draft closing comment.** Closed as done. dh610's M 512 series (raw `I1067-dh610/`, 3777dd75) agrees with M 384 to
10⁻³ through order 8 (7.4×10⁻⁴ at order 8). On those orders the ratio fit (`hp/series_singularity.py`) reads D* 2.9930
over orders 3..8 and 2.9923 over 4..8, with μ 0.54 and 0.48. Plant P2 (a branch point at 3.000, μ 0.7) reads 2.9969 and
2.9995 at the same windows, and plants with μ 0.5 and 0.55 read 2.9984–2.9986 and 2.9996. So the longer windows move D*
away from the plant's 3.000, by 0.007 at 4..8, where the bias covered the 3..6 reading. Numerical evidence, within one
planted family. The D → 3 law is #1201's, from direct solves below D 3.031.

## #1071: merge pass (MAC, with one OWNER question)

**State.** Of the issue's branches, three groups are merged and one archived:

| group | where in main |
|---|---|
| ℓ = 1 stack (12 commits, dh170's `wip/i1071-ell1`) | b546a084 (fast-forward; ellrs 8cbd3d94) |
| argument-count stack | e0a7aaef |
| notes singles (`wip/i1071-notes`, 22 commits) | ccce527f and the commits before it; `git cherry` shows only 217f70f2 unmatched, merged with edits as ccce527f |
| quad-double horizon family | archived: tags `archive/claude-qd-mac-on-main` (b7fa1eb2), `archive/wip-t101-mac` (0129a65a); citations and the `stall_margin.py` guard via `wip/i1071-qdh-archive` (744511aa, an ancestor of main); its 78 branch-only files in raw `I1071-qdh-archive/` |

**Not done.**
- The acceptance table was never posted. A draft is in raw `I1071-sprite/REPORT.md` §1 (snapshot 2026-12-04 at main
  5f6039a5).
- REPORT.md §2.5–2.6 were left by dh370's scope decision (comment 7430184435). Checked today against main:
  `hp/form_s_nk.py`, `notes/FORM_S_NK.md`, `notes/RELAXED_RANGE.md`, `hp/jvp_s_check.py` and `hp/tau_map_solve.py` are
  missing; `hp/truth_restep.py` and `hp/near_null.py` are in main without the branches' options (`held_src`, `jv=od`,
  `keep_projected`, `od_lu`, `ks_w`: no hits in main's `hp/`).
- **The far-point code is not in main.** `hp/i1163/far_eval.py` imports `form_s_nk` from the far point's checkout
  (notes/FAR_D_SCRIPTS.md:15–17: `wip/i1117-nk-fastmul7`, tip 16166226). The ladder records at D 10⁴, 2×10⁴, 3.2×10⁴
  and 5×10⁴ (rows of `hp/data/delta_all.csv`, quoted in the README since a68236d3) and D 10⁵'s running tail used it. The
  floor fix is on `wip/i1098-nk-floor` (1919358b), and moving the far points to it "waits on Nathan's word" (comment
  7421713100). Raw holds a copy of the 16166226 file (`I1098-win2/nkfloor/variants/unfixed_16166226/form_s_nk.py`),
  which is not the repository.

**Plan.** (1) Nathan's word on bringing `form_s_nk.py` into main, with or without the floor fix (question 3). (2) Bring
it in as Python only, with `form_s_nk_test.py`, `form_s_nk_floor_test.py` and `notes/FORM_S_NK.md`; run the floor
test's controls (`--mutate=retry`, `--mutate=never`, the unfixed file by `--nk_dir=`: each must exit 1) and confirm it
imports against main's hpkernel. (3) Post REPORT.md §1's table, updated, with "left (port needed)" for the §2.5 tool
branches. (4) Close. About 3–4 h on the Mac; no build.

## #1086: back to basics (DONE)

**Draft closing comment.** Closed as done. The derivation and the comparison are in notes/LARGE_D_BASICS.md with its
scripts in solver/basics/ (main 73e118ad, de1592d1, a42fd6c8; raw `I1086-mac/` 0bb5ea71b). Findings: F219 (the order-293
chain's Δ oscillates around the D ≤ 61 series from D 254) and F236 ("selected beyond all orders" holds at fixed
x > 1/√2 only; at x* = 1/√2 the free field's grip falls algebraically in n). The ranked departures' tests T1–T5 went to
#1087, closed 2026-12-02. The route recommended here, our formulation with truncations tied to D and the held harmonics
released, is the one #1088 took, with form S, to D 5×10⁴ (F273, F451). One wording item is left: LARGE_D_BASICS.md's
table (line 353) still reads the papers' "selected beyond all orders" as partly contradicted, while the papers use it for
the formal 1/n expansion and now give the free wave's algebraic |C|; one line should say which sense is meant.

## #1088: large-D quest (ONGOING)

**State.** Its goals are met, and its live work moved to #1098.
- Track A (direct solves in form S): D 250, 300, 400 (F250), D 1000 and 2000 released to the full system (F273), D 10⁴
  with err_sum 4.4e-26 (F385), D 3.2×10⁴ (F492, err corrected by F507), D 5×10⁴ (F451). D 10⁵'s tail runs on win2.
- Track B (a D-independent formulation): form S removes the mass mode (F249); the factored form S matches the ladder
  records within their err_sum at D 10³, 4000, 8000 and 2×10⁴ (F335, an independent check), but does not speed up the
  far points (F343).
- The comment trail ends 2026-11-26. Open follow-ups: #1146, #1162, #1138, #1139, #1121. The `running` label is carried
  by #1098's D 10⁵ point.

## #1089: literature sweep (DONE)

**Draft closing comment.** Closed as done. The three slices' notes are in main: notes/LIT_GAPS_EEG.md (slice 1,
da1e2b67), notes/LIT_GAPS_LARGED.md (slice 2, 42cf3b7e) and notes/LIT_GAPS_DSS.md (slice 3, 98a8b38d), with scripts in
solver/lit_gaps/ and solver/lit_gaps_dss/. Findings F245–F248, F255 and F266. What #1088 took from them: a slaved by the
momentum constraint (slice 3; form S, F246, F249), the NNLO seed whose error falls with D (F255), and the inner scaling in
which a D-uniform problem exists (F248), which #1090 then found not needed (F260).

## #1090: quest P1, the D-uniform inner formulation (DONE)

**Draft closing comment.** Closed as done, with the go/no-go of comment 7153884703 (F260; notes/LARGE_D_INNER.md and
solver/inner_large_d/, main 6d6db67d; raw `I1090-mac/`). GO for D-uniform precision with form S in the Möbius horizon
variable t = (1 − z)/(1 + a z) with a = max(8, n/400) and exact z products; NO-GO for the inner problem at x ∼ √n as the
place of the selection. The premise, a 0.06 n digit loss intrinsic to form S, failed: it was the affine variable's
recurrence (F257). Once the series is summed stably the shadow's amplitude needs no unknown of its own. Check 4 is F260's
(rounding amplification 3.5–120 from D 1000 to 10⁴, cost linear in n). The Δ checks 2 and 3 were met by hp's form S
rather than by a new formulation: F250, F273, F385 (D 10⁴) and F451 (D 5×10⁴).

## #1091: quest P0b, Newton's basin in the weak directions (DONE)

**Draft closing comment.** Closed as done within #1088's Track A. Holding harmonics 5–13 at the guess's values
(option a) made the jumps converge with full Newton steps: D 250 to max|F| 1.0×10⁻⁵³, with Δ 2.7×10⁻¹² below Track C's
1.684955205950 and 3.8×10⁻¹² from the order-135 chain; D 300 to 3.1×10⁻⁴⁴; D 400 to 1.7×10⁻⁶⁵ (#1088 comments 7152510873 and
7152791506; F250). Releasing them needed option b: `form_s.py release_ls`, a Lyapunov–Schmidt step on the freed
harmonic's held value, released D 300, 1000 and 2000 to the full system (#1088 comment 7153370059; F273). Controls: plain
Newton from the D 400 held state with h5 freed took steps of λ = 1/256 and stalled (`I1088-dh610/out/rel400.log`), and
the unheld system's step moved harmonics 11 and 13 by about 100 times their size (#1088 comment 7148952837).

## #1093: quest P2, arbitrary precision for form S (SUPERSEDED)

**Draft closing comment.** Closed as not planned: its condition did not occur. #1090 found a D-uniform route (F260). The
0.06 n digit loss was the affine horizon variable's (F257), and the Möbius variable removes it. Form S then reached
D 5×10⁴ in octo-double with no arbitrary-precision path (F451), and D 10⁵'s tail runs in the same fixed precisions
(raw `I1098-win2/ladder/D100000/`).

## #1095: Δ∞ from direct solves, the analyticity test (MAC)

**State.** The values are done three times over: Track C refitted with the direct solves (F254; raw `I1095-mac/`
77070c46, F282: 1.64389374512558 ± 3.2×10⁻¹²), then #1098's ladder fit from full solves alone (F287:
1.643893745125357513722869 ± 5.9×10⁻²⁴). Out-of-sample checks followed: D 2×10⁴ matched its prediction in every digit
given (F317), and D 3.2×10⁴ lies inside E (F492).

**What is missing is the issue's step 1 as written.** It asked for plants with an n^(−1/2) term and a log n / n term that
the fit must flag by a residual or held-out test written down first. Raw `I1095-mac/` has P0, P5 and P6 only (all
analytic). `hp/ladder_fit.py` plants T1–T5 (poles, a square-root branch at e = −0.03, exponentials) and probes c e⁵ log e
(raw `I1098-mac/probe_A.log`: quoted and covered up to c = 10⁻², no quote at c = 1). Neither tests e^(1/2) or e log e at
e = 0. The README's held-out table (lines 780–798) tests D^(−1/2) and ln D / D added to the dd fits on D ≤ 45 only.

The `blocked` label is stale: of its inputs only the D 10⁵ probe is outstanding, and the test does not need it.

**Plan (Mac, about 2 h, one process at nice 10).** Add two probes to `ladder_fit.py`, as `probe` does for the log term:
T1 + c e^(1/2) and T1 + c e ln e, with c scanned over decades. Write the flag criterion first: no quote, the central fit's
residual check (|fit − data|/σ > 3.5) or a leave-one-out alarm. Report the largest c the rule fails to flag on the
ladder's D and σ. The issue's control (one point moved by 10σ) exists at +30σ, as the `shift` control of `ladder_fit.py
controls` and `real --mutate=shift`; add a 10σ case. Then close #1095, citing F254, F282 and F287 for the values and the probes for the test.

## #1096: relaxed series products (DONE)

**Draft closing comment.** Closed as done. multidouble's `series::mullow` and `series::Relaxed` (PR
nmoinvaz/multidouble#186) and hp's relaxed Möbius products (main da4fb6c3; `HP_HORIZON_RELAXED=1`,
`Solver.set_horizon_relaxed`) are in the far points' kernel. Checks (raw `I1096-mac/check.jsonl`): relaxed against naive
at D 2000, 10⁴ and 2×10⁴ to 3.0×10⁻¹²⁵, 7.1×10⁻¹²³ and 9.1×10⁻¹²³ in octo-double, and in quad- and double-double the
relaxed sums lie as close to octo-double as the naive ones or closer (amendment 1). The D 2×10⁴ horizon block took
−98.7% of the naive time in octo-double (5915 s to 74 s), −95.8% in quad-double (576 to 24 s) and −82.2% in double-double
(65 to 11.6 s) (comment 7187907032). At D 5×10⁴ the octo-double end check took 191 s on the relaxed kernel (#1088,
comment 7193114669). Follow-ups: #1119 (closed), #1121 and #1138.

## #1097: the chain_fit backbone (MAC, coordinator decision)

**Premise, checked: the table no longer depends on it.** `hp/data/delta_all.csv` lost its chain_fit rows in steps from
343 (2a1f83f6, 2026-11-18) to 0 (f9710ef1, 2026-12-11), replaced by full solves and ladder_fit rows (#1177). Today it
holds dd 1263, pinned 835, ladder_fit 196 (D 217–5657), direct 195 (D 74–50000) and qd 56 rows. The old chain_fit rows
are in `hp/data/delta_replaced.csv`.

What still waits on this issue: `hp/pinned_raw.sh` (pin a4f16c63, "while #1097 is open"), README:567 ("Until #1097 is
settled"), notes/REPRODUCTION.md:74, :115, :134, and the inputs of `hp/data/delta_series.csv` (Track C, 170 rows),
which the export still computes from the chain_fit backbone.

**Options.** (A) Keep the backbone on #603's run below the fold: the pin becomes the permanent recipe, the −1.52×10⁻²⁰
screen departure at D 256.1776 and the weak-pivot question are recorded as moot, README:567 loses "Until #1097 is
settled" (text proposed to whoever edits the README), and #1097 closes. About 0.5 h. (B) Drop the chain backbone from
`export_delta_all.py` so the table builds from raw origin/main without a pin. About 3 h, and it moves Track C's inputs
and every number quoted from `delta_series.csv`.

**Recommendation: (A).** No row of `delta_all.csv` depends on the choice.

## #1098: Δ∞ to 20 digits (ONGOING)

**State.** The acceptance is met: Δ∞ = 1.643893745125357513722869 ± 5.9×10⁻²⁴ from 20 ladder records, an E calibrated on
planted truths (F287); no closed form or integer polynomial up to degree 8 fits it (F288). With D 2×10⁴'s and 3.2×10⁴'s
corrected error sums the 22-solve fit's bar grows to 1.9×10⁻²⁴ and the 20-solve headline is unchanged (F508).

Live: D 10⁵'s tail on win2 had released h17, h19 and h21 and started h23 at 00:45 UTC on 2026-12-17 (raw
`I1098-win2/ladder/D100000/tail_r2/rls.log`, ad0f90a7d; cap 1440000 s). The predictions were posted before it ends
(comment 7443337741): ladder fit 1.643997495140069416806709715 ± 5.8×10⁻²⁵. Waiting on Nathan: moving the far points to
the floor fix (comment 7421713100; see #1071).

## #1102: ℓ = 1 block 12 in Rust (DONE)

**Draft closing comment.** Closed as done. `solver/matter/ellrs/` (pyo3; main 8cbd3d94, merged with #1071's ℓ = 1 stack,
b546a084) builds block 12 bit for bit against `DDEll`: 15010, 46426 and 115194 entries of as many at k_c 31, 55 and 87
(Mac), and 244354 of 244354 at k_c 127 (dh370). Its gates passed on macm3, winb and dh610. The scanner's sign and ln|det|
equal the default's to the last bit at three λ per state, one 1.2×10⁻⁶ from the root, and the nolam and harm controls
fail. Time of block 12: −89.4% at k_c 87 on the Mac (539 s to 57 s, 6 threads), −83.4% at k_c 127 on dh370 (4091.5 s
to 678.2 s, 4 threads); macm3's whole evaluation at k_c 143, −71.3% (1199 s to 344 s). The k_c 135 entry check was not
run; macm3's end-to-end record at k_c 143 matched the stored Python record to the last bit instead.

## #1107: form S at negative D − 2 (OWNER)

**State.** Step 3 was stopped by decision (b) on 2026-12-03 (comment 7371425459); notes/NEG_N.md, `hp/i1107/` and its
CSVs are in main (e1787f4e and on). The singularity's type at e ≈ −0.055 to −0.059 is open. Established: the problem is
meaningful at n < 0 (checked symbolically); the double-double roots there form a curved family on which Δ is free; the
ratio test on #1098's series reads a fold near e* ≈ −0.0545 with α 0.52–0.57, a spread over coefficient pairs. C5
reached no root from any seed. F375 names two candidate mechanisms (centre-series resonances at n −17 and −19). The
`running` label is stale.

**Options.** (a) The recorded next step: the mixed solver's fixed-e march from C3's D 100 roots across e = 0 into n < 0,
as its own amendment with predictions and bars (`hp/i1107/negn_qd.py setup`, then `negn_qd.py march OUT --src start
--e_stop ... --de ...`). About 20 min a point on dh610 at 2 processes (comment 7371425459). From e 0.0102 (D 100) to
−0.0545 that is about 26 points and 9 h at amendment 15's spacing Δe 2.5×10⁻³, or about 260 points and 86 h at the
march's default `--de 2.5e-4` (my counts). Known risk: for |n| above about 75 the selection lies below the matching
floor, so the march has only its predictor there.
(b) Close as not planned, with the finding recorded (NEG_N.md, F375).

**Recommendation: (b), unless the singularity's type is wanted for the paper.** The risk sits exactly where the march
must pass (|n| > 75 near e = 0), and the previous predictor-only march wandered.

## Questions for Nathan

1. **#1044.** The trigger fired (λ₁ never turned back up to D 23), but F718 says the branch is not asymptotic, so an
   M = 5 inner target cannot be tied to it. Run the multiprecision port (days), close as not planned, or leave it
   blocked on a continuation past D 23? Recommended: close.
2. **#1107.** March across e = 0 on dh610 (9 h at Δe 2.5×10⁻³, 86 h at the march's default step, with the known risk
   at |n| > 75), or close with NEG_N.md as the record? Recommended: close, unless the paper needs the singularity's
   type.
3. **Far-point code into main (#1071, #1098).** `hp/form_s_nk.py` made the D 10⁴–5×10⁴ ladder records and runs D 10⁵, but
   lives only on `wip/i1117-nk-fastmul7` (16166226); the floor fix is on `wip/i1098-nk-floor` (1919358b). Bring it into
   main (with the fix, or as run), or record the branch as the code of record? Recommended: bring it in with the fix,
   since the README quotes its numbers.
4. **#1097.** Keep the pinned raw tree as the permanent recipe and close (A), or remove the chain backbone from the
   export (B)? Recommended: (A). This one the coordinator can decide; it is listed because it changes README text.

## Mac items, in order

1. **#1067** (0.5 h): add the M 512 reading (#1067 table) to DIRECTION_REVIEW §2.6 and a findings row, after one more
   planted structure through `series_singularity.fit`; amend lines 322–323; close. Checks that can fail: `--planted`
   and `--planted --mutate` (exit 0 each), the extra plant recovered within the window's bias.
2. **#1097** (0.5 h, if (A)): record the decision in notes/REPRODUCTION.md and the pin's header; propose README:567's
   text; close. Check: `export_delta_all.py ../../raw-pinned --verify` exits 0 (14 s, REPRODUCTION.md:115).
3. **#1095** (2 h): the e^(1/2) and e ln e probes in `hp/ladder_fit.py`, criteria first; a 10σ shift control; close.
   Checks that can fail: the existing `controls` (shift, tight, lowdeg, var must each fire), and each probe at a large c
   must be flagged.
4. **#1071** (3–4 h, after question 3): `form_s_nk.py` and its tests and note into main by rebase; the floor test's three
   controls must exit 1; post the acceptance table; close.

## Runner items

| # | machine kind | command or outline | cost |
|---|---|---|---|
| 1107 | Linux, dh610 (2 processes), only if question 2 says march | from `hp/i1107/`: `negn_qd.py setup OUT --state <C3's D 100 roots>`, then `negn_qd.py march OUT --src start --e_stop -0.065 --de <step> --turn`, the mixed solver's fixed-e march across e = 0 to e ≈ −0.0545, after an amendment with predictions and bars; per-point caps as amendment 15 (45 min a point) | 26 points × 20 min ≈ 9 h at Δe 2.5e-3; ≈ 86 h at the default 2.5e-4 |
| 1044 | none until a pilot, only if question 1 says run | the M = 5 ℓ = 1 inner solve at about 35 digits; code on the Mac first | days of code; runs unknown |

## Stale labels

| # | label | last evidence | days |
|---|---|---|---|
| 1107 | running | stopped 2026-12-03 07:47 UTC (comment 7371425459) | 15 |
| 1095 | blocked | its inputs D 2000, 5000 (5555), 10⁴ are records (F273, F385); only the D 10⁵ probe runs | — |
| 1102 | dh610 | dh610's gate posted 2026-11-28 04:14 UTC | 20 |
| 1067 | dh610 | dh610 free of #1067 since 2026-11-22 18:38 UTC (comment 7083755314) | 26 |
| 1088 | running | comments end 2026-11-26 13:16 UTC; the running work is #1098's D 10⁵ | 22 |

## Discrepancies found

1. **F452's D 2828 clause.** F452 says "the held row at D 2828 lies 4.6e-8 above its full row, unexplained". The held row
   (`hp/data/delta_replaced.csv`, D 2828.4271247461903, 1.647558420562662170) is at a different D from the full row
   (`delta_all.csv`, D 2828.0). At the same D the ladder band (`hp/data/ladder_fit_band.csv`, 1.647558421012173508,
   E 9.0×10⁻²⁶) puts the held row 4.50×10⁻¹⁰ below the full system, in line with F452's other offsets (5.00×10⁻¹⁰ at
   D 4000). Neither comparison gives 4.6×10⁻⁸ (full at 2828.0 minus held at 2828.43 is 5.53×10⁻⁷). F452 is in
   findings.csv and FINDINGS.md; the README does not quote it.
2. **F492's error sum.** F492 gives D 3.2×10⁴'s error sum as 1.8×10⁻²⁵. The record (raw
   `I1098-mac-a/ladder_records/D32000/direct_s.jsonl`, 124a71962) and `delta_all.csv` carry 2.5×10⁻²⁵ (#1235), as F507
   says; F492's superseded_by is empty.
3. **DIRECTION_REVIEW §2.6, lines 322–323**, "does not place D* below 3", rests on the 3..6 window. With M 512 the
   windows 3..8 and 4..8 read 0.004–0.006 and 0.007 below planted D = 3 branch points (#1067 table), which the planted
   bias no longer covers. Within one planted family; see #1067's plan.
4. **"Selected beyond all orders", two readings.** notes/LARGE_D_BASICS.md:353 (and F236) still reads the papers'
   claim as partly contradicted: at x* = 1/√2 the free field's grip falls algebraically in n. The papers use the phrase
   for the formal 1/n expansion (paper/math/main.tex:363–369, Prop. 1) and place the selection at radii of order √D
   (paper/physics/main.tex:39, GAMMA.md:74); the physics paper's §allorders now gives the free wave's |C| as
   0.0114–0.0405 for n = 18–1000, algebraic and never zero. README:978 and LARGE_D.md:873 say it of λ with no qualifier.
   Not a contradiction of data, but the note and the papers disagree on what the phrase claims. The README text the
   coordinator promised in #1086 (comment 7145452299) was not found in later commits.
5. **Numbers quoted from code outside main.** The D 10⁴–5×10⁴ ladder rows and D 10⁵'s run come from `hp/form_s_nk.py`,
   which is only on `wip/i1117-nk-fastmul7` (notes/FAR_D_SCRIPTS.md:15–17), against AGENTS.md's rule that a quoted number
   has a script in the repository that produces it.
6. **README:567 and notes/REPRODUCTION.md:74, :115** still say the table waits on #1097's backbone, while no chain_fit row
   is left in `delta_all.csv` (f9710ef1).

## Progress

- 2026-12-18 16:17 UTC: issues and comments downloaded; #1044, #1067, #1071, #1086, #1097 read against the data.
- 2026-12-18 16:26 UTC: all fifteen classified; #1067's reading and the D 2828 offsets computed (Runs).
