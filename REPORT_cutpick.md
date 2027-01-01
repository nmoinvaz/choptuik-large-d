# #1331 round 6: the critical end point run stays on the uniform collapse for three decades, and the hand derivation says the uniform collapse has no growing spherical mode

Bars missed: t5's test as written (one run well on the collapsing side, bisecting the end point from there) cannot be
run, since no end point shift gives a fade at p = 1e-6. Not done: the end point bisection and leaving size of solution
1's data, the self-correcting aim, the coupled mode count (metric and field), the slope pinned to 1.10 (the runs give
.99 and 1.33 over one decade), and the floor and J 120 controls of earlier rounds.

## Result (numerical evidence, conjecture on the aim)

1. **t5's derivation, checked in part.** `solver/matter/one_strength_modes.py` (mpmath, rc 0 PASS) checks that the
   scalar equation ψ_ηη + ψ_η/η = Δψ in n + 1 = 11 dimensions (friction from a ∝ η^(1/n)) is solved by η^(−l) 2F1(l/2,
   l/2; 11/2; (r/η)²) to residual at most 4.6e-41, and that its piece not smooth at the cone has
   coefficient Γ(c)Γ(l−c)/Γ(l/2)² (c = 11/2), which is zero at l = 0, −2, −4, −6 and not at l = 4..−6 otherwise. Real l
   > 0 is excluded by the poles of Γ(l/2), by hand. The rate n/(n + 1) = .909 matches the measured .909.
   `--mutate=friction` fails (rc 1). Not checked: that the coupled metric and field perturbations reduce to this
   equation, that an end point shift is exactly ε/η, and the non-spherical modes.
2. **The test at p = 1e-6 cannot be run.** With the template continued past its start (`--ext=1`) and dispersed runs
   ended as fades (`--flat=1e-5`), every end point shift from −2e-3 to +3e-2 at p = 1e-6 collapses (4 peaks), and −3e-3
   runs past u*. At p = 1e-7 and ushift 0, −1e-4, −1e-3: collapse. At p = 0 and p = −1e-7: fade. The earlier bisection
   `r66/c_p1e-6` and section 8's positive shifts ran with a jump in the template and are void or affected.
3. **Decisive run at p = 0 (not tuned, fade side).** Bisecting the end point alone: ushift* = 8.708061e-4 ± 1.9e-9 (half
   the width of the last bracket). Both ends of the last bracket share 5 peaks (.0767 .0755 .0722 .0692 .0570), the fade
   end disperses, the collapse end jumps to .41. At distance 1e-8 from ushift* both sides stay on the uniform collapse
   (rc −.2096 to −.2187, b .5123 to .5136, peak .0073 to .0080; closed form |rc| .2132, b .5132, .00787) for about three
   decades of s, then leave. The leaving size against distance: slopes .99 (fade end) and 1.33 (collapse end) over one
   decade (d = 1e-8 to 1e-7), .59 ± .09 and .79 ± .10 over four decades (± is the leave-one-out half range, a spread
   over runs). The stay saturates at d at least 1e-6, which lowers the four-decade slopes. So: the stay does not need p
   to be tuned, and the end point tunes the same boundary as p. The forecast "slope 1.10 per side" is not confirmed or
   refuted by one decade.
4. **Solution 1's data (aim 2, p = 0).** ushift 0 fades after 10 peaks (echo 2.3892 for 8 half echoes), +1e-4 collapses
   after 9, +1e-2 after 8, p = 1e-9 at ushift 0 collapses. The boundary lies between 0 and 1e-4. Not bisected.
5. **Self-correcting aim.** Not possible in three hours: re-aiming at every step removes the feedback on s, and the
   re-aim at each crossing is `--aim=1` already. Next step: a scan of the (p, ushift) plane at a second p, and a re-aim
   on the run's own center with a smoothed end point estimate, starting from solution 2's data.

## Commits (branch wip/i1331-cutpick)

- a4045d8c3 notes: add the uniform collapse's modes and the end point test
- 7ef6a73e1 solver/matter: read the exponent fit against either sign of the field
- a7851b35b solver/matter: add end point bisection and a mode check of the collapse
- 409798e41 solver/matter: add --ext and --flat to one_strength, ushift to traces

## Commands

| command | rc | decisive line |
|---|---|---|
| `one_strength_modes.py --n=10` | 0 | residual ≤ 4.6e-41, zeros at l = 0, −2, −4, −6 (`r68/modes.txt`) |
| `one_strength_modes.py --mutate=friction` | 1 | residuals .35 to 2.0 (`r68/modes_mutate.txt`) |
| `one_strength_aim.py selftest` | 0 | planted threshold found to 1e-15 (`r68/aim_selftest.txt`) |
| `one_strength_aim.py selftest --mutate=offset` | 1 | FAIL (`r68/aim_selftest_mutate.txt`) |
| `one_strength_aim.py fix … c_p0_ext2` (stopped by kill at width 3.78e-9) | 143 | bracket [8.708042e-4, 8.708080e-4] (`r66/c_p0_ext2.log`) |
| `one_strength_exponent.py fit … --x=ushift` (3 per side) | 0 | slopes .988, 1.334 (`r69/exponent_ushift_c.txt`) |
| same, 6 per side | 0 | slopes .589, .790 (`r69/exponent_ushift_c_all.txt`) |
| `one_strength_exponent.py selftest` | 0 | planted 1.1 read 1.1001 PASS (`r69/exp_selftest.txt`) |
| `one_strength_exponent.py selftest --mutate=enter` | 1 | planted 1.1 read −0.0000 FAIL (`r69/exp_selftest_mut.txt`) |
| `one_strength.py sidecheck` | 0 | all PASS (`r69/sidecheck.txt`) |
| `one_strength.py check --in=in/cone --cone=cone_s1_c_2_r3.json` | 0 | four PASS (`r69/check.txt`; a first call without the right `--in` failed on a missing file, rc 1) |

## Not done

- The `--flat=1e-5` mutation control (a run that should end as a fade, with the rule off, hangs in "steps"): not run.
- Bisection of solution 1's data in the end point, and the leaving-size fit there.
- The bracket was stopped at 3.8e-9, the closest offset is 1e-8 (at least 5 half widths). Nearer offsets were not tried.
- A scan of the (p, ushift) plane at a second p; a self-correcting aim.
- Raw folder copy of r65 to r69 (see the last commit of the raw repository).

## Wrong or to correct in notes

- Section 8 positive shifts (+1e-6, +1e-5, +1e-4) ran before `--ext`; their drifts carry a template jump and are not
  re-run (caveat added).
- `r66/c_p1e-6` end point bisection (closed at ushift 0, width 2.8e-13) is void: a template jump.
- The exponent fit read the departure against +F_unif only; the field's sign in these runs is the opposite. Read against
  either sign since commit 7ef6a73e1, and the earlier p-slopes (1.16, 1.06) were taken with the older reading, not
  re-run here.
- A `git stash` then `git stash pop` in this worktree applied an unrelated stash (a 16-line change to `hp/src/model.rs`,
  stashes are shared by all worktrees of the repository). I saved it as `out-cutpick/stray_stash_model_rs.patch` and
  pushed it back as `stash@{0}` ("model.rs change popped by mistake in cutpick, pushed back"). Its original message and
  base commit are lost. Check it.

## Proposed findings row (status: numerical evidence; the derivation is checked in part)

"#1331: at D 12, the critical run of solution 2's data stays on the uniform collapse (a ∝ T^(1/(n+1)), which has no
growing spherical mode by hand derivation, checked in part) when the end point is bisected at p = 0: 3 decades,
leaving-size slopes .99 and 1.33 over one decade (closed form 1.10). The stay does not need p tuned, so p* is the
boundary of a two-parameter plane, not shown to be the black-hole threshold. Solution 1 not bisected."

## Proposed issue comment

The critical run of solution 2's data stays on the uniform collapse, which has no growing spherical mode (hand
derivation, checked for the scalar equation only). Bisecting the end point alone at p = 0 gives the same stay for about
three decades of s, so the stay does not need p tuned. The leaving-size slopes over one decade are .99 and 1.33 (closed
form 1.10), so the slope is not pinned. One run on the collapsing side (p = 1e-6) does not fade for any end point shift,
so that test cannot be run as written. Solution 1's data were scanned, not bisected.

## Relations rows (relations.csv is not edited here)

Changes:

- **R173** (collapse started next to solution 2 ↔ solution 1; open): "A critical run of solution 2's data shares 3 half
  echoes of solution 2 and then stays on the uniform collapse, with p tuned and with only the end point tuned at p = 0
  (three decades); the end point and p tune the same boundary of a two-parameter plane. Solution 1's data: boundary
  between ushift 0 and 1e-4, not bisected. Whether p is the aim: not shown." Status stays open.
- **R174** (homogeneous collapse ↔ end of every collapsing center; open): "Rate .909 = n/(n + 1) measured (slopes 1.16 ±
  .07, 1.06 ± .04 in p; .99 and 1.33 over one decade in the end point, a spread over runs) and derived by hand; the
  scalar equation has no growing spherical mode for l > 0 (checked numerically at l = .7, 2). The test 'one run on the
  collapsing side, bisecting the end point' cannot be run: no shift fades at p = 1e-6." Status stays open.
- **R150** (first CSS solution = flat homogeneous collapse), **R033**, **R089**: unchanged.

New rows (topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, source):

1. uniform collapse modes | scalar perturbation equation ψ_ηη + ψ_η/η = Δψ (n + 1 dim) | smooth self-similar spherical
   modes | only l = 0, −2, −4, … are smooth at the cone | law | checked numerically (mpmath), coupling to the metric not
   checked | n = 10 | residual ≤ 4.6e-41 | no growing spherical mode of the uniform collapse in the scalar equation |
   notes/WHICH_SOLUTION.md 12.9
2. aim | end point u* shift at p = 0 | fade/collapse boundary | bisecting u* alone gives the boundary ushift* =
   8.708061e-4 ± 1.9e-9 and the critical runs stay about 3 decades on the uniform collapse | measurement | numerical
   evidence | D = 12, c family, aim 2, J 80 | half bracket | leaving-size slopes .99 and 1.33 over one decade |
   notes/WHICH_SOLUTION.md 12.9
3. aim | p tuning | end point tuning | both cross the same boundary; at p = 1e-6 no shift fades | measurement |
   numerical evidence | D = 12 | scan of 9 shifts | p* may be the aim, not shown | notes/WHICH_SOLUTION.md 12.9
