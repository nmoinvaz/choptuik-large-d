# Independent review of Theorem A(7) on the path ρ_arc = ξ₁ = 0.15 (#360)

Reviewer: a Claude session (Sonnet 5.5) on x86-64 Linux (a Fly sprite, python-flint 0.9.0, FLINT 3.6.0, mpmath 1.3.0),
for t5, 2026-12-21. Reviewed: [A_lemmas_M.md](A_lemmas_M.md) §6.2 at ea3ca738, the code of `e5c5db67~1..2da78b48`, and
raw `I360-win2/m7_cert015/` and `m7_stage3/`. Review code: `solver/proof/review_360/sets_m7_indep.py` and
`check_6b1_m7.py`.

## Verdict

**No error found; nothing blocks the claim.** Every hypothesis of Theorem A(M) has a run at M = 7 that supports it,
every number of §6.2's table matches its log, the path lies in Ω, the sets are nested, and every check that could be
rerun here reproduces win2's output (most of them byte for byte). The claim stays *certified, assuming Braaksma's
theorem*, with the usual assumptions of §6.1 (the hand proofs, the start-value lemma, the trusted code).

There are four *should fix* items, none of which makes a hypothesis false: the C¹ planted-truth check has no working
control for the derivative columns at M = 7 (finding 1), three logs that the text cites are not in the raw folder
(2), corner_d2 on the fallback box uses corner points outside X_c (3), and §6.2 names no commits for the runs made on an
unmerged branch (4).

What I could not rerun: the five C² box runs (3.7 h each), the ray and rows of the covering (about 4.5 h of CPU in all)
and everything in "What I did not check".

## 1. The logic

Theorem A(M)'s proof (§6) has four steps. Each uses these hypotheses; the runs are raw `I360-win2/`.

| step of the proof | uses | M = 7 run | checked against its log |
|---|---|---|---|
| 1. y⁺ analytic on Ω; the path is in Ω; start value on the 5π/16 ray is y⁺ | (H0) step (i) at N = 171 on the start sets; (H1) lemma S, 6b₀ at rp 0.07 and the old sector lemma at r_O = 0.07 over p̂ ± 10⁻⁶; (H2) the 6b₁ covering over p̂ ± 2×10⁻¹⁴ | `kit/` box runs (start data raise unless the fixed point holds on the point and on the Cauchy box: `start_data_M` raises `fixed point not verified`; all five exit 0); `m7_stage3/lemma6_sector_M7_rp0.07_1e-6.log`; `cover/check.log` | yes: ALL CHECKS PASS (contraction 0.7505, old sector 0.4617, D reaches \|u\| ≥ 524.1 ≤ g₀ = 525); LEMMA 6b_1 CHECK: PASS, 592 discs, 22 rows, C8 bands 542.40 to 40.74 cover 44 ≤ \|u\| ≤ 525, largest Λ 0.556 |
| 2. one simple zero of J in X_c | the point certificate on X_c = the fallback box | `kit/logs/krawczyk_fallback.log` | yes: margins +1.000, +1.000, +0.990, +0.990, +0.916, +0.916, +0.931, +0.931; (a7) True, (b7) True (0.60, 0.81 standard errors); the 15-digit enclosure of x* in §6.2 equals the log's |
| 3. J(ξ₁; x) = 0 ⇔ y⁺ ≡ y⁻ | (H3) lemma 6a(7) with B₁ the state box at ξ₁ over a box that contains X_c; lemma S at rp 0.075 (R₊ ≥ √2 Z, Z = 0.0625²) and the flat estimate over p̂ ± 10⁻⁶ | `lemma6a/main.log`, `lemma6a_M7_cert015.json` | yes: contraction 0.8521, Λ 0.5001 ± 1.7×10⁻¹¹, 618 steps, ρ₆ₐ = 0.1480462… ± 2.6×10⁻⁹⁷ |
| 4. simplicity transfers to S | §4.2 | none (hand proof) | |

Sets and path:

- **Path in Ω.** Ray at arg ξ = 5π/16 from 0.0545 to 0.15, arc |ξ| = 0.15 down to arg 0, no real leg. 5π/16 = 0.98175 ≥
  3π/8 − 0.2 = 0.97810, so the ray is inside the old sector lemma's rays. |ξ| ≤ 0.15 < 44^(−1/2) = 0.150756. The ray
  starts at r₀ = 0.0545 ≤ r_O = 0.07. The wedge between the path and the real axis is inside Ω, so J^path = J. In u =
  1/ξ² the arc is at |u| = 44.44 ≥ u_in = 44, inside the covered band down to 40.74. `legs_for` drops the real leg
  because `arb("0.15") != arb("0.15")` is False (tested); the arc ends at `acb(r1) * cexp(I φ₀ (1 − t))` with t = 1,
  exactly on the real axis.
- **X_c ⊂ p̂ ± 2×10⁻¹⁴ ⊂ ⋯.** `sets.log` (win2 and here): slack +1.9×10⁻¹⁴ in A. X_c's hull half-widths are 1.00×10⁻¹⁵
  in A and ω/ω∞ and 4.10×10⁻¹⁶, 4.72×10⁻¹⁷, … in the inner coordinates (tilt included). My own implementation gives the
  same numbers (§4).
- **X_c ⊂ lemma 6a's box.** Same chart (p̂, C, Γ equal as exact numbers in the fallback box, the main box and the
  export), half-widths 10⁻¹⁵ ≤ 10⁻¹⁴ and 10⁻³⁰, 10⁻³², 10⁻³³ ≤ 10⁻²⁹, 10⁻³¹, 10⁻³². The export is the main box's:
  `certify_M2.py export6a` on the main box JSON rebuilds `A_M2_6a_M7_cert015.json` byte for byte. Lemma 6a needs only
  that B₁ contains y⁺ over X_c (§4.1), so "box containing X_c" is the right inclusion; the 6a run's own parameter box x
  ± 10⁻¹⁴ contains the hull of X_c (the ODE depends on the parameters only through ω).
- **Centre.** P7 of the covering and of lemma S is `data/A_M2_chart_M7.json`'s p; it equals the new chart's p (compared
  as exact decimals) and the covering's centre differs from the certificate's exact binary p̂ by 1.2×10⁻⁷⁷.

## 2. Findings

1. **Should fix. `c1check` has no working control for the derivative columns at h = 2×10⁻¹⁴.**
   `lemma6b1_cover_M.py:566–680`. The sets of the check are inflated by 10⁻¹¹ (`C1_TOL`): the printed set radius,
   1.01×10⁻¹¹, is the inflation. A move of h shifts y⁺ by 2.8×10⁻¹⁵. So `nov` cannot fire (exit 3, as §6.2 says) and
   `far` fires only because it moves the points by 10⁻⁸. §6.2 lists `far` under "the C¹ planted truth", but it tests the
   sets to 10⁻¹¹ — 500 times the box. I reran with the existing `--c1tol=1.5e-15` (win2's largest excess over the set is
   9.2×10⁻¹⁶): clean passes (exit 0), but the set radius is then 8.4×10⁻¹⁴ (row 1) to 3.4×10⁻¹³ (row 11), 30 to 100
   times the 2.8×10⁻¹⁵ that a wrong derivative column would move a point, so it still cannot detect one. `nov` with that
   tol exits 0 (fires), but on rows 6, 9 and 11 the *centre* is also outside the centre-only set, so it fires on the
   double-precision error of y⁺(x̂) (more than 1.5×10⁻¹⁵), not on the dropped derivative. The derivative columns that
   the covering's mean-value form rests on therefore have no effective planted-truth test at M = 7 in the stored runs.
   §3 ("C¹ planted truth at h = 10⁻⁹") gives the test I ran: clean passes and `nov` fires there. Fix: cite such a run,
   or state that c1check at h = 2×10⁻¹⁴ checks the centre values only.
2. **Should fix. Three logs that the text cites are not in the raw folder.** README "Results of steps 3b" and §6.2's
   controls list cite `cover/step3b.out`, `c1check_b.log` and `c1check_far.log`; `git ls-tree` of
   `I360-win2/m7_cert015/cover/` has none of them. I reran both: `c1check` is byte for byte win2's `c1check.log`, and
   `c1check --mutate=far` fires (smallest excess 1.4×10⁻⁹, centre inside), as README says. The claim is true; the
   evidence is missing.
3. **Should fix. `corner_d2` tests X_c's box with corner points of the main box.** `corner_d2.py:60–92`;
   `kit/corner/M7_k*_s*.json` have δ = 10⁻¹⁴, and `corner_d2_fallback` compares their finite differences with the
   enclosure over X_fallback (h = 10⁻¹⁵). The points lie ten times outside X_c. The bar was also changed after the data
   (README, §6.2). On this path the clean boxes give 5.3×10⁻¹⁶ and 7.5×10⁻¹⁵ against the bar 10⁻⁶, so the bar is
   exercised only by `--mutate=mid` and by the old path's data; the w0, chart and lin2 controls fail here on containment
   (32, 20, 128 entries outside). The check is a sanity check, not part of the proof, and the bar is the right size
   relative to what enters the Krawczyk test (the midpoint error against the radius it sits beside). Fix: corner points
   at ±h_c e_k for the fallback box, and say that the check is not in the chain.
4. **Should fix. §6.2 does not name the commits.** It says the code is on main, but the covering and lemma 6a ran at
   4f5b53c6, the c1check controls at 4bfd2283, the kit at a825e563 and step 5 at 0e4f1dfd, all on the unmerged
   `origin/wip/i360-cert015` (not ancestors of main). I diffed each against ea3ca738: `certify_M*.py`,
   `fixed_point_M.py`, `validated_int.py`, `lemma6*.py`, `lemma6b1_*.py` differ only in c1check's `far` and comments;
   `theorem_A_sets_M.py`, `corner_d2.py` and a comment in `m7_c2_kit.sh` differ as the log of the diff above shows. So
   no run rests on code that is not on main, but the table should say which commit made each.
5. **Nit. `theorem_A_sets_M.py` (3) does not compare `path` or `xi1`.** `theorem_A_sets_M.py:126` compares p, C, Γ, M, h
   and w. An export of the old path (ξ₁ = 0.3) would be refused only because the two charts differ in C (9th significant
   digit) and Γ (4th digit). `sets_m7_indep.py` compares path and xi1 (mutation `path` fails).
6. **Nit. `refuse_other_path` passes silently when a record has no path.** `certify_M.py:136–157`: `record_path` falls
   back to the record's centre file, read from the working directory or `HERE`; if neither resolves it returns None and
   the guard is off. I tested the guard: the old chart on the 0.15 box exits 2 (corner_d2 and d2check), and the 0.15
   chart without `CERTIFY_M_RHO` in the environment is refused by `box2_run`; `corner_d2` takes its path from the box,
   so it does not depend on the environment.
7. **Nit. README step 3 says C and Γ of the old chart "are those of the old chart to the digits used".** They differ:
   C₀₀ 0.1498409166 vs 0.1498409160 (9th significant digit), Γ[0][0] 0.0856662 vs 0.0856665 (and Γ[0][1] −0.23713 vs
   −0.23718, Γ[0][2] 0.64930 vs 0.64945). The statement that matters (the hull widths agree to two digits) is true; the
   wording is not.
8. **Nit. `recheck`'s `LAM_TOL` = 10⁻⁹ is below the rounding of a reloaded input.** All 592 discs certify here; disc
   (21, 13) has Λ = 0.4480450864666756 against the stored 0.4480450853218049 (2.6×10⁻⁹ relative), so `recheck` reports
   FAIL for that one disc. It is not a difference between platforms: Windows (win2, which made the stored row), arm64
   macOS and x86-64 Linux all recheck it to 0.4480450864666756, bit for bit. The stored value was computed in the row's
   own run from the inputs in memory, and a recheck reads them from the file, where each radius is rounded up to a
   30-bit mag (2⁻³⁰ = 9×10⁻¹⁰ relative; #111). Fixed after this review: the bar is 10⁻⁷, and `--mutate=lam` (1%) still
   fails.
9. **Nit. The system self-tests were recorded at M = 3 and 5 only.** `lemma6_usys_M.py` defaults to M ∈ {3, 5};
   `m7_stage1/usys.log` and §1's table stop at 5. I ran `--M=7`: (a) 1.4×10⁻⁵⁵, (b) 1.1×10⁻¹⁵, (c) 2.0×10⁻⁵⁷, (d)
   1.1×10⁻⁵⁸, (e) 1.7×10⁻⁵⁵, (f) 2.2×10⁻⁵⁷, ALL PASS; `--mutate=sign` and `label` are caught. Add the M = 7 row to §1.
10. **Nit. Two lemma S's at M = 7.** The covering and 6b₀ use rp = 0.07 (g₀ = 525); lemma 6a proves its own lemma S at
    rp = 0.075 (needed for Z = 0.0625² ≤ R₊/√2). At M = 5 both were rp = 0.08. Both fixed points are y⁺ by the
    identification of §3.2, so nothing breaks, but §6.2 should say that (H1) and (H3) use different R₊.
11. **Nit. The kit did not run `d2check` on the fallback box**, the box that is X_c (only on the main box and the
    w0/chart/lin2 controls). I ran it here: `d2check` exits 0 on the fallback (entry (Y D²g̃)₁,₆₇: FD −4.246116×10²³,
    enclosure ±1.0×10¹⁵) and `d2mid` gives 2.1×10⁻⁹.
12. **Observation (not a defect).** Two controls fire for a reason other than the one named: `swap` of lemma 6a fires
    because the start box is 0.317 wide and the flow underflows, and `Bscale` gave ρ₆ₐ = 5.44 against the forecast 0.8
    (README records both). The (b7) hier control is loose (3 standard errors, 5×10⁻⁶); (a7) is the strong one (the
    multiprecision zero of the ρ = 0.12 system lies 3×10⁻⁵⁴ from the enclosure's midpoint).

## 3. Second implementations and extra runs

**Sets check** (`review_360/sets_m7_indep.py`, imports only `json`, `fractions`, `random`, `re`; exact rationals; no
code of this repository). It tests (2) X_c ⊂ c ± 2×10⁻¹⁴ and (3) X_c ⊂ p(X_main), from the box JSON files, `ray.json`
and the export, with the chart of A_M2.md §2. It also maps 256 corners and 2000 random points of X_c through the chart
and (for (3)) through the chart's triangular inverse onto the main box's coordinates. Shares with `theorem_A_sets_M.py`:
the stored JSON files and the definitions, nothing else. Results: hull half-widths and the slack +1.900×10⁻¹⁴ in A equal
the other implementation's to the printed digits; the sampled points reach |p(x) − c| ≤ 1.000×10⁻¹⁵; the charts of the
fallback box, the main box, the export and both chart files agree in p̂.

| mutation | exit | what fails |
|---|---|---|
| none | 0 | HOLD |
| `null` | 0 | |
| `shift:1.8e-14` (null) | 0 | holds, slack 0.1×10⁻¹⁴ |
| `shift:1.9e-14` | 1 | (2): at the edge |
| `edge` (1.95×10⁻¹⁴) | 1 | (2) |
| `centre` (3×10⁻¹⁴) | 1 | (2) |
| `hwide` (h 3×10⁻¹⁴) | 1 | (2) and (3) |
| `wwide` (w₁ 10⁻²⁸) | 1 | (3) only |
| `gamma` (one Γ entry moved 10⁻¹²) | 1 | (3) only |
| `path` (export's ξ₁ read as 0.3) | 1 | (3) only |

**Disc lemma, independent** (`review_360/check_6b1_m7.py`): #39's mpmath-interval implementation
(`review_39/check_6b1.py`, no python-flint) was written for the M = 5 design; its `certify_disc` is generic in M. The
driver reads the stored inputs of rows 15 to 21 (the rows with new sizes), recomputes each centre, and certifies the
disc. 21 discs (first, middle, last of each row): **all certify**, Λ 0.153 to 0.520, e.g. (21, 0) Λ 0.2126 against the
stored 0.2131, (21, 13) 0.4499 against 0.4480, (16, 8) 0.5204. Controls: `--mutate=sign` exit 3 (low coefficients not
zero), `--r_scale=2` exit 3 (no contraction). It does not repeat the Lohner runs that give the boxes Y0 of the discs k >
0 (nor does `recheck`).

**Full `recheck`** (the covering's own code, from stored inputs, 2 processes, 1583 s): 592 of 592 discs certify, box
radii equal the stored ones on all 592, largest |Λ − stored|/stored 2.6×10⁻⁹ (finding 8).

**C¹ planted truth at h = 10⁻⁹** (finding 1): I ran the covering's C¹ ray at h = 10⁻⁹ (`ray --c1 --h=1e-9 --tag=_rev`,
my own runs directory, centre P7, stopped after row 11, |u| = 234.96, which is all that `c1check` reads: 12 rows in
about 45 min, set radius 1.7×10⁻⁸ there) and ran `c1check` on it. Clean: exit 0, every point inside, largest excess 0
(set radius 4.2×10⁻⁹ at row 1 to 1.7×10⁻⁸ at row 11). `--mutate=nov`: exit 0, **fires**, the centre inside and every
off-centre point outside, smallest excess 1.4×10⁻¹⁰ against the inflation 10⁻¹¹ (a working control, which h = 2×10⁻¹⁴
lacks). So the derivative columns of M = 7's C¹ flow are not dropped or grossly wrong. The sets are still about 100
times wider than the shift of a point (1.7×10⁻⁸ against 1.4×10⁻¹⁰), so the clean check does not detect a derivative
column that is wrong by a factor below about 100; that is the same as at M = 5, and the covering's rigor does not rest
on it (the columns are validated enclosures; this is a sanity check on the code path). Logs: `~/out360r/c1big_*.log`,
`ray_h1e-9.log`.

## 4. Reruns on x86-64 Linux

From `~/w360r/solver/proof`, `CERTIFY_M_RHO=0.15 CERTIFY_M_XI1=0.15 OPENBLAS_NUM_THREADS=1`, the commands of `step5.sh`
with paths pointed at `~/raw360r`. "Same" = identical to win2's log after the path strings (diff). Logs in
`~/out360r/rerun/`.

| command | exit (win2's) | decisive line | against win2 |
|---|---|---|---|
| `certify_M2.py controls` fallback | 0 (0) | CONTROLS ALL AS EXPECTED | same |
| `certify_M_recheck.py` fallback | 0 (0) | margins +1.000, +1.000, +0.990, +0.990, +0.916, +0.916, +0.931, +0.931 | same |
| `certify_M_recheck.py --mutate` | 1 (1) | K(X) in int X: False | same |
| `krawczyk --hier --mutate=hier` fallback | 1 (1) | (a7) True, (b7) False (100.03 standard errors) | same |
| `krawczyk --hier --mutate=mpzero` fallback | 1 (1) | (a7) False, (b7) True | same |
| `krawczyk --shrink --hier` fallback | 0 (0) | (a7) True, (b7) True | same (log of `krawczyk_fallback`) |
| `krawczyk --shrink --hier` main | 1 (1) | margins +1.000, +1.000, +0.879, +0.875, −0.027, −0.065, +0.150, +0.123 | same |
| `corner_d2.py` main / fallback | 0 / 0 | 0 of 128 outside; worst 5.3×10⁻¹⁶ / 7.5×10⁻¹⁵ | same |
| `corner_d2.py` w0 / chart / lin2 | 1 / 1 / 1 | outside 32 / 20 / 128 | same |
| `corner_d2.py --mutate=mid` main | 1 (1) | 1.0×10⁻³ against bar 10⁻⁶ | same |
| `theorem_A_sets_M.py --M=7` | 0 (0) | HOLD, slack +1.900×10⁻¹⁴ at A; (3) True | same |
| `theorem_A_sets_M.py --M=7 --selftest` | 0 (0) | `centre` and `six_a` fail | same |
| `certify_M2.py d2check`, `review_M2_d2mid.py` fallback (not in `step5.sh`) | 0, 0 | FD within enclosure; 2.1×10⁻⁹ | new |
| `certify_M2.py d2check` w0 / chart / lin2 | 1 / 1 / 1 | | as the kit's |
| `certify_M2.py export6a` main | 0 | the export | byte for byte win2's |
| `lemma6b1_cover_M.py check` | 0 (0) | LEMMA 6b_1 CHECK: PASS | same |
| `… check --mutate=droprow:21` / `--mutate=g0` | 3 / 3 | bands stop at 49.62 / G0's radius 519.75 | same |
| `lemma6b1_cover_M.py c1check` | 0 (0) | every point inside, largest excess 9.2×10⁻¹⁶ | same |
| `… c1check --mutate=far` | 0 (0) | smallest excess 1.4×10⁻⁹ | as README (log missing in raw) |
| `… c1check --mutate=nov` | 3 (3) | does not fire | same |
| `lemma6_sector_M.py --M=7 --rp=0.07 --k=20 --box=1e-6` | 0 | ALL CHECKS PASS | same |
| its controls `--rp=0.13 --k=10`, `--rO=0.04`, `--mutate=series` | 2, 2, 0 | | as win2's |
| `lemma6_usys_M.py --M=7` (and `--mutate=sign`, `label`) | 0 | ALL SELF-TESTS PASS; caught | new |
| `lemma6_jump_M.py` (lemma 6a(7), `main` of `step4.sh`) | 0 | ρ₆ₐ = 0.1480462067… ± 2.56×10⁻⁹⁷, 618 steps, 3005 s | B, X and the ρ₆ₐ ball equal win2's bit for bit (JSON) |
| `lemma6b1_cover_M.py recheck` (all 592 discs) | 1 (tolerance) | 592 certified | finding 8 |
| `c1check --c1tol=1.5e-15` / `--mutate=nov` on win2's ray (h = 2×10⁻¹⁴) | 0 / 0 | clean: excess 9.2×10⁻¹⁶, set radius 8×10⁻¹⁴ to 3×10⁻¹³; nov fires, but the centre is also outside | finding 1 |
| `ray --c1 --h=1e-9` to row 11, then `c1check` / `--mutate=nov` | 0 / 0 | clean inside; nov fires (excess 1.4×10⁻¹⁰, centre inside) | §3 |
| `review_360/sets_m7_indep.py` (10 runs) | 0, and 1 for the six failing mutations | §3 | new |
| `review_360/check_6b1_m7.py`, rows 15 to 21, 21 discs; `--mutate=sign`; `--r_scale=2` | 0; 3; 3 | 21 of 21 certify | new |

Compared with win2's `xc/` and `kit/`: the only differences are file-system paths and the time stamps. So the checks on
the stored boxes and the covering (not the box runs and flows) are reproducible across Windows 11 and Linux with the
same python-flint and FLINT, which is what AGENTS.md says of #1159's arithmetic; for lemma 6a that includes the stored B
bit for bit (`balls`, `X`, `B`).

Forecasts (`~/out360r/forecast.md`): lemma 6a 1500 s (range 900 to 3000): MISS, 3005 s (the sprite ran 4 jobs at once;
win2 1423 s); ρ₆ₐ, steps and the radii as forecast; the ball bit for bit rather than "midpoints only". Full recheck 15
min: MISS, 26 min (2 procs sharing 4 jobs). c1check strict: both as forecast. Discs: every disc certifies and both
controls fire, as forecast; time per disc 25 to 52 s against 40 s.

## 5. What I did not check

- The five C² box runs, the covering's ray and 22 rows, and lemma 6a's flow are validated integrations I reran only
  through their stored outputs (except lemma 6a: rerun in full). The Lohner/C² flows have no second integrator at M = 7
  (CAPD was used at M = 5, §6.1; since this review also at M = 7, [A_lemmas_M.md](A_lemmas_M.md) §6.2).
- Disc lemma: 21 of 592 discs independently; the Y0 boxes of discs k > 0 are the covering's own Lohner output.
- Step (i) at M = 7 (H0), `fixed_point_M.py` and its majorants: I confirmed only that the box runs raise when the fixed
  point fails, and the log's N = 171. There is no M = 7 entry in `start_cover_lemmas_M.py` (§6.2's open item).
- The hand proofs (§2.2, §3.2, §4.2, §5.2), the identification of y⁺, Braaksma's theorem, python-flint, the equations'
  transcription beyond the self-tests above.
- The old-path numbers cited in §6.2 (3.7×10⁻⁴ and 0.015 for the B₅/C₅ terms, raw `I360-dh610/ord28/`): that folder is
  not in my checkout.
- The inputs stage (centre check, 32 finite-difference points, chart): they are numerics (any chart is allowed), and the
  chart's role is checked through the sets and `d2check`.
