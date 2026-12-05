# LOW_D_SONIC: getting the low-D solution below the sonic closing (#997, experiment (b))

Subagent of the coordinator on the Mac, 2026-11-21. Code in [`solver/lowd_sonic/`](../solver/lowd_sonic/), raw output in
folder `I997-mac-sonic/` of the raw-data repository. Status words as in AGENTS.md; every number here is *numerical
evidence* unless marked.

## Verdicts

| item | result | bar | verdict |
|---|---|---|---|
| Stage 0 (i), the Vienna code and data | their gauge and marching are hp's; their own D 3.046 fields show the valley (min f − x 1.640×10⁻⁴ at x 0.0146); no solution below 3.046 | — | the closing exists there (BAD as a route) |
| Stage 0 (ii), RT (`solver/rt/`) | constant-ξ curves timelike by construction, no interior sonic point | — | passes the desk check; the code does not reach low D as it stands (WATCH) |
| Stage 0 (iii), warped marching curves in hp's gauge | singular only where the curves touch a characteristic, which a warp avoids | — | passes, prototyped (OK) |
| P1–P3 planted truth and their controls | warped equations = hp to 10⁻¹⁴; Δ = hp's to 0 (D 3.7) and 2.8×10⁻¹¹ (D 4); the `nowarp` controls fail (2×10⁻², −3.7×10⁻⁴, −3.3×10⁻⁵) | 10⁻¹³; 2×10⁻⁹ | OK |
| R1, D 3.045 at M 320 | Δ 2.4464747275327916, 6.66×10⁻¹¹ from hp's M 384 | 10⁻⁸ | OK |
| R2 at M 320, one LU for all D | chord stalls at 3.04375 near \|F\| 10⁻⁸ (Δ there 8.8×10⁻¹¹ from hp's M 384 but not converged) | converge at D ≤ 3.043 | BAD (not reached) |
| R2 at M 128, a Jacobian at every D | converged at all ten D from 3.045 to 3.040, six of them below the closing, with the patch c < x crossed (min c − x down to −1.79×10⁻⁴) and min g_p ≥ 9.9×10⁻⁴ | converge at D ≤ 3.043 with min(c − x) < 0 | OK at M 128 only (WATCH: one M, and not the pre-registered protocol) |

**The sonic closing is a wall of hp's marching curves, not of the family** (*numerical evidence*, at M 128): marched on
warped curves, the same equations in the same gauge converge through it, Δ and its first two D-derivatives run smoothly
across it (Δ″ from −109 to −121 between 3.0435 and 3.040), and the band's smallest c − x falls linearly through zero
at D 3.043125, where hp's own M 320 and M 384 gaps close (3.043120 and 3.043122, LOW_D.md §17). Below it the solution
has a closed patch where c < x near x 0.0143, crossed by the warped curves with g_p ≥ 9.9×10⁻⁴.


## Pass criteria, written before the runs (2026-11-21 18:55 UTC)

Planted truth (the warped equations are an exact change of the curves one marches on, so they must reproduce hp):

- **P1, segment.** hp's converged D 3.7 state at M 256 (`hp/data/lowD_states/highm15_D3.7000_M256.npz`), its node state
  at x 0.01 marched to 0.02 on warped curves (the test warp, max |φ| 1.74×10⁻³): the end state equals hp's node state at
  0.02 to 10⁻¹³ relative. Control `--mutate nowarp` (the term ω h_θ dropped from both gaps): above 10⁻⁶.
- **P2, solve.** hp's D 3.7 state at M 128 (Δ 3.465200482271642), the band 0.01 → 0.02 replaced by the warped band
  with the test warp, the chord iteration: converges (|F| < 10⁻¹²) with |Δ − 3.465200482271642| < 2×10⁻⁹ (the warped
  band at M 128 differs from hp's at 1.7×10⁻⁹ of the fields, the τ truncation of M 128). With φ = 0: |Δ − Δ_hp| <
  10⁻¹². Control `--mutate nowarp`: Δ off by more than 10⁻⁶, or no convergence; exit 1.
- **P3, solve at D 4.** hp's D 4 state at M 96 (Δ 3.445452402227911), the same: |Δ − 3.4454524022| < 2×10⁻⁹.

The real test (issue #997's bar):

- **R1.** hp's D 3.045 state at M 320, the band 0.01 → 0.02 warped (ε₀ = 2×10⁻³, the warp designed from that state):
  converges, with |Δ − 2.4464747274661773| < 10⁻⁸ (hp's M 384 value).
- **R2.** Continued to D 3.044, 3.043, 3.042, 3.041, 3.040 from the same LU: converges at D ≤ 3.043 (below the closing
  at 3.04312), with min g_p > 0 on the band and min (c − x) < 0 there (the patch where c < x exists and is crossed).

Two changes after the criteria were written, with the reason: P3 runs on the stored D 4 state with nodes 0.8 and 0.9
added (its last node 0.7 makes hp's horizon block fail for a reason outside the band, section 3), and the real test
lists the D of hp's own last points (3.04375, 3.04335, 3.04315, each checked against hp's M 384 value to 10⁻⁸) and then
3.0430, 3.0428, 3.0425, 3.042, 3.041, 3.040.

## 1. Stage 0: does the closing exist in each candidate's coordinates?

hp marches x(x − c) p_x = −ωx p_θ + G p − c p + (n/2) c (p + m) in x on curves of constant x. A curve of constant x is
null where x = c (the norm of ∂_τ at fixed x is proportional to x² − c²), and there the p equation is singular. The
closing is the first point where such a curve touches a characteristic inside the domain (notes/LOW_D.md §17).

| candidate | marching surfaces | closing near D 3.04? | why |
|---|---|---|---|
| (i) Ecker, Ecker, Grumiller & Jechtl (Vienna), their code and data | curves of constant x in the same gauge | **yes, the same one** | Their V equation has the denominator f − x (`code/delta/inner/derivs.f`), with f_x = (D − 3) f (1 − 1/a²)/x and f = 1 at x = 1 (`rightdata.f`): f is our c and x our x. Their exported D 3.046 fields have min (f − x) = 1.640×10⁻⁴ at x 0.014596, where hp's gaps give 1.62×10⁻⁴. Their data stop at 3.046. |
| (ii) Reiterer–Trubowitz (`solver/rt/`) | none: a global Fourier × Chebyshev collocation in (t, ξ) | **no, by construction** | The curves of constant ξ have tangent ∂_t, with g_tt = −e^{−2ζ}(1 − ξ²) < 0 for \|ξ\| < 1 (RT_FORMULATION.md §1): timelike everywhere inside, whatever the solution. The characteristics dξ/dt = ±μ(1 ± ξ) are tangent to them only at ξ = ∓1, the horizon. |
| (iii) hp's gauge marched on warped curves x = ζ + b(ζ) φ(θ) (`solver/lowd_sonic/band.py`) | curves chosen to stay off the characteristics | **no, where a warp exists** | The marching is singular only where g_p = c − x + ω h_θ or g_m = c + x − ω h_θ vanishes. Through a valley or a small patch of c < x a periodic φ with ω b φ_θ > x − c keeps g_p > 0. The device is Gundlach's τ-dependent radial coordinate ζ = ln x − ξ₀(τ) (PRD 55, 695 (1997), Sec. II.3), there used to put the horizon on ζ = 0. |

**(i) in detail** (`ecker_gap.py`, raw `I997-mac-sonic/ecker_gap.log`; their repository at f002d0af, read only).

- *Solutions below 3.046:* none. Their lowest D is 3.046 (`complete_data/CppData/data_lowD_1024_4.json`, 2048 τ points,
  converged, mismatch 1.3×10⁻¹²). The only rows below 3.046 in `plots/*.dat` are Bland's thesis point at 3.02 (an
  evolution value) and three points of a fitted line (`delta_sing_fit.dat`).
- *The (D − 3)^0.15 curve:* the notebook draws y = 3.87819 (x − 3)^0.15 on x = linspace(3.01, 3.05, 20) from hard-coded
  coefficients (`plots/plots.ipynb`, the cell that saves `extrapolateDelta.pdf`). It fits nothing below 3.046.
- *Resolution:* 2048 τ points from 3.046 to 3.096; the only resolution pairs are at 3.094–3.096 (1024 → 2048 points:
  −9.9×10⁻¹⁰, 6.9×10⁻¹¹, 1.1×10⁻¹²). Their left integration steps grow as D falls: 20000 at 3.081, 67000 at 3.051,
  120000 at 3.0475, 200000 at 3.046 (matching point 0.019, just above the valley at 0.0146). That is the stiffness of
  the valley, as for hp's plans.
- *Agreement with hp* (Vienna − hp, hp's best row of `hp/data/delta_dd_lowD.csv`): +6.9×10⁻¹⁰ at 3.0475, +5.0×10⁻¹⁰ at
  3.05, +4.1×10⁻¹⁰ at 3.1.
- *The valley in their data:* at 3.046 their min (f − x) over 104 τ samples and 559 x samples is 1.640×10⁻⁴ at x
  0.014596. A sampled minimum lies above the true one; hp's grid gaps at 3.045 and 3.0475 (LOW_D.md §17) interpolate
  linearly to 1.615×10⁻⁴ at 3.046 (computed in section 5's reproduction). So an independent code, which shares only the
  equations and the gauge with hp, sees the same valley closing at the same rate. At D 4 and 5.5 their smallest f − x
  is at the horizon (x 0.999, 0.992), not inside.

**(ii) in detail.** RT's gauge has no interior sonic point, so the closing is not in it. The present code does not reach
low D, for two reasons that were not worked around here. Its seed map (`gg_to_rt.GGMap`) interpolates hp's fields on a
global Chebyshev grid in x of 48 points and solves the transport w⁻_τ + (x − c) w⁻_x = λ w⁻, whose coefficient vanishes
at x = c: the same singular point, so the map from hp's states needs a valley-aware rewrite. The D 3.045 fields vary on
scales far below what 48 global points hold (a rises from 1.0001 to 6.03 between x 1.57×10⁻⁴ and 0.01, and p/x reaches
666 at the centre). And its Newton factors a dense Jacobian of L = 3.5 N_t (N + 1) unknowns; at D 4 it needed 32 × 61
for 1.2×10⁻⁹ (RT_FORMULATION.md §3), and the grid needed at 3.04 is not known.

**(iii)** passes the desk check and is the one prototyped: it is the smallest change to hp (one segment), it reuses hp
everywhere else, and its cost is that of hp's own low-D solve.

## 2. The formulation

On the band x_A ≤ ζ ≤ x_B (here hp's nodes 0.01 and 0.02, around the valley at 0.0143) the fields of hp's gauge are
marched in ζ on the curves x = h(θ, ζ) = ζ + b(ζ) φ(θ), b = sin²(π(ζ − x_A)/(x_B − x_A)), so the band's ends are hp's
curves of constant x and every other segment is hp's. φ has period π in θ, which keeps the parities of p, m (odd) and
a, c (even). With p_x = p_ζ/h_ζ and p_θ|_x = p_θ|_ζ − (h_θ/h_ζ) p_ζ:

```math
p_\zeta = -\frac{h_\zeta\,(R_p - \omega x\, p_\theta)}{x\, g_p},\qquad m_\zeta = \frac{h_\zeta\,(R_m - \omega x\, m_\theta)}{x\, g_m},\qquad g_p = c - x + \omega h_\theta,\quad g_m = c + x - \omega h_\theta,
```

```math
a_\zeta = \frac{h_\zeta\,[a(p^2 + m^2) + (n-1)(a - a^3)]}{2x},\qquad c_\zeta = \frac{h_\zeta\, G}{x},
```

with R_p = G p − c p + (n/2) c (p + m), R_m = −G m + c m − (n/2) c (p + m), G = (n − 1) c (a² − 1). φ = 0 is hp's
marching. The warp used at low D is designed from the state above the closing: ω φ_θ = (S(ε₀ − g*) − mean)/0.85, with
g*(θ) the smallest c − x over the band at each θ and S a softplus of width ε₀/4 (`band.design_phi`). At D 3.045, M 320,
ε₀ = 2×10⁻³: max |φ| 1.58×10⁻⁴, and the band's smallest g_p rises from 1.06×10⁻⁴ (hp's curves) to 1.48×10⁻³. The
integrator (DOP853's eighth-order weights, fixed steps of 1/rate) then needs 3632 steps in the band instead of 16802.

The solve (`hybrid.py`) is hp's multiple shooting (hpkernel.Solver: centre series, Taylor steps, horizon series, phase
row) with the 4M rows of the band segment replaced by Φ_warp(s_A) − s_B in f64. Newton's matrix is one LU at the start
D. Two forms:

- `--jac band` (M ≤ 128, where hp gives its dense Jacobian): hp's f64 Jacobian with the band rows replaced by the warped
  band's own (forward differences on the band's plan).
- `--jac hp --aa_m 8` (any M): hp's own f64 Jacobian and LU (Solver.newton_mixed), whose band rows are those of hp's
  unwarped band, with Anderson mixing of the last 8 chord steps (Anderson, J. ACM 12 (1965) 547; Walker and Ni, SIAM J.
  Numer. Anal. 49 (2011) 1715). The warped and unwarped band maps differ in the harmonics near the top of the τ grid
  (they agree to rounding once those are resolved, P1), and a plain chord step with hp's band rows diverges along them
  once the warp is large: at D 3.7, M 128 it converges for the test warp at A 1.5×10⁻⁴ and diverges at 5×10⁻⁴ and
  1.5×10⁻³. With Anderson mixing it converges at both (11 and 14 steps). At D 3.045, M 320 it does not: |F| stayed
  between 1.8×10⁻⁸ and 7.2×10⁻⁸ for 10 steps, then grew to 3×10¹¹ in 34 (raw `real/real_attempt2_jac_hp_aa8.log`).
- `--jac wood` (any M): hp's LU with the band rows replaced by the warped band's own, T, through the Woodbury identity.
  With W = J0⁻¹R (R the unit vectors of the band rows, 4M solves by `Solver.lu_solve_many`), J0 W = R, so the band rows
  of J0 are never needed: J⁻¹F = y − W (T W)⁻¹ (T y − F_band), y = J0⁻¹F. At D 3.7, M 128 it takes the same steps as
  `--jac band` (|F| 1.8×10⁻⁹, then 4.8×10⁻¹⁵), and its control fails the same way (raw `planted/wood_p2*.log`).

## 3. Planted truth

| check | case | result | bar | verdict |
|---|---|---|---|---|
| P1 | D 3.7, M 256, segment 0.01 → 0.02, test warp (max \|φ\| 1.74×10⁻³) | 1.04×10⁻¹⁴ relative, 82 steps | < 10⁻¹³ | OK |
| P1 | φ = 0 | 7.9×10⁻¹⁵ | < 10⁻¹³ | OK |
| P1 control | `--mutate nowarp` | 2.0×10⁻², exit 1 | > 10⁻⁶ | fires |
| P2 | D 3.7, M 128, solve with the test warp (`--jac band`) | Δ 3.465200482271642, \|F\| 4.8×10⁻¹⁵ in 2 steps | \|ΔΔ\| < 2×10⁻⁹ | OK (difference 0) |
| P2 | φ = 0 | Δ − Δ_hp = 0 | < 10⁻¹² | OK |
| P2 control | `--mutate nowarp` | Δ − Δ_hp = −3.7×10⁻⁴, no convergence, exit 1 | > 10⁻⁶ | fires |
| P3 | D 4, M 96, nodes + 0.8, 0.9, test warp | Δ 3.4454524022279087 (2.8×10⁻¹¹ from 3.4454524022; −2.2×10⁻¹⁵ from hp's M 96) | < 2×10⁻⁹ | OK |
| P3 control | `--mutate nowarp` | converges to Δ − 3.4454524022 = −3.3×10⁻⁵, exit 1 | > 10⁻⁶ | fires |

The warped map's difference from hp's next node falls with M, as a τ truncation does: at D 3.7 9.3×10⁻⁸ (M 96),
1.7×10⁻⁹ (M 128), 3.8×10⁻¹¹ (M 160), 4.8×10⁻¹⁵ (M 256); at D 3.045 with the designed warp 1.4×10⁻⁸ (M 320) and
5.7×10⁻¹⁰ (M 384), against 5.8×10⁻¹⁴ unwarped (raw `seg3045.jsonl`). Δ does not see it: at D 3.7, M 128 the solve
with the test warp returns hp's Δ to the last bit.

The brief's D 3.7 value, 3.4652004835, is hp's M 80 value, 1.2×10⁻⁹ above the converged 3.465200482271639 (M ≥ 160).

**The stored D 4 state's horizon block** (`d4hm_D4.0000_M96.npz`, last node 0.7, horizon series of 200 terms at u 0.3)
is hypersensitive: a change of 10⁻⁹ in one horizon unknown changes that block by 1.3×10⁻⁷, and a change of 10⁻⁶ by
6×10¹⁸. The first chord step, of 3×10⁻⁹ in the horizon data, took the block to 5.2 (raw
`planted/p3_lastnode0.7.log`). With nodes 0.8 and 0.9 added (the horizon series at u 0.1) P3 converges. On that state
hp's f64 Jacobian also differs from its double-double one by 2.3×10⁻⁶ in the horizon block and by at most 9×10⁻¹³
elsewhere.

## 4. The real test

Start: hp's D 3.045 state at M 320 (raw `T82-win/states/lowDhm_x0.000157-0.975_D3.0450_M320.npz`, Δ
2.4464747275328005), renoded to 15 nodes (0.000313, 0.16, 0.3, 0.5, 0.7, 0.9 dropped, to keep hp's LU small; L =
20481), the warp designed from it (ε₀ 2×10⁻³, max |φ| 1.58×10⁻⁴), hp's M 320 states at 3.04375, 3.04355, 3.04335 and
3.04315 as the predictor's history. Command in raw `real/run_real.sh`, which writes `real.log` and `real.jsonl`; they
are stored as `real/real_attempt6_split_before.log` and `.jsonl`.

The runs before the one of record, each stopped by a failure that changed the method (logs in raw `real/`):

| attempt | Newton matrix | outcome | what it showed |
|---|---|---|---|
| 1 | `--jac band` | refused | hp's dense Jacobian exists only for M ≤ 128 |
| 2 | `--jac hp --aa_m 8` | diverged at 3.045 | hp's own band rows are too far from the warped band's at M 320 |
| 3 | `--jac wood` | **R1 passed**; non-finite at 3.04375 after one step | the Woodbury matrix converges in one step at 3.045 |
| 4 | `--jac wood --replan 1` | diverged at 3.045 | Solver.plan is not local to a segment |
| 5 | `--jac wood`, plan split after the Jacobian | diverged at 3.045 | the residual's plan and the Jacobian's must be the same |

**R1** (attempt 3, `real_attempt3_wood_noreplan.log`): at D 3.045 the first residual is 2.27×10⁻⁸, all in the band rows
(the warped band against hp's node, the τ truncation of M 320), and one step takes it to 1.9×10⁻¹³. Δ =
2.4464747275327916: 6.66×10⁻¹¹ from hp's M 384 value 2.4464747274661773 (bar 10⁻⁸; **OK**) and −8.9×10⁻¹⁵ from hp's own
M 320 value. The band's smallest g_p is 1.48×10⁻³ and its smallest c − x 1.06×10⁻⁴.

**Why attempt 3 stopped at 3.04375.** On the stored plan of hp's 3.045 state the hybrid solution's last two segments
(to 0.95 and 0.975) leave residuals of 9.6×10⁻¹⁴ and 4.2×10⁻¹¹ once their steps are split 2 or 4 times, against
2.1×10⁻¹⁴ unsplit (raw `real/plancheck.log`): the stored plan is not converged for the hybrid's states, whose top
harmonics differ from hp's at 10⁻⁸. The run of record splits every step outside the band twice (four times next to the
band) before the Jacobian is formed.

**Attempt 6, the run of record at M 320** (`real_attempt6_split_before.log`): R1 again (the same Δ to the last digit),
and then at 3.04375, from hp's own state there, the chord steps with the 3.045 matrix take |F| from 3.0×10⁻⁸ to
1.4×10⁻⁸ in one step and no further: 60 steps end at 8.0×10⁻⁷, mostly in hp's rows. Δ sits at 2.4364591133606,
8.8×10⁻¹¹ from hp's M 384 value, but the point is not converged by the rule (|F| < 10⁻¹²). The matrix of one D does not
serve the next: at D 3.7 → 3.69 (M 128) the same chord stalls at 2.6×10⁻⁷, and with the matrix formed again every
second step it converges in six (raw `planted/rejac_test*.log`). At M 320 a new matrix needs hp's Jacobian at that D,
which hp forms only with its own band, and below the closing hp's band meets x = c. hp's dense Jacobian, whose band
rows can come from a two-step plan and be replaced, exists only for M ≤ 128. **R2 at M 320 is not reached.**

**R2 at M 128, a Jacobian at every D** (raw `real128/` (not in the raw repository); `run128.sh`, then
`run128_cont.sh` (not in the raw repository), table by `summary.py` in `m128_summary.txt` (not in the raw repository)).
The same start resampled to M 128 (its M 128 residual 7.5×10⁻³), the warp designed from it,
`--jac band --rejac 1 --rejac_it 2` (hp's dense Jacobian with the band rows replaced, formed at the start of every D and
again every second step). The first run stopped at 3.042: its predictor mixed in hp's M 320 states resampled to M 128,
which are not M 128 solutions, and started 3.042 at |F| 0.2. The second continued from its own 3.0425 solution with its
own states as history:

| D | Δ (M 128) | Δ′ | Δ″ | min (c − x) on the band | min g_p | steps |
|---|---|---|---|---|---|---|
| 3.0450 | 2.4465094332380315 | | | 1.060×10⁻⁴ | 1.48×10⁻³ | 5 |
| 3.0440 | 2.4385141556245529 | 7.9953 | | 4.959×10⁻⁵ | 1.39×10⁻³ | 5 |
| 3.0435 | 2.4344757651442626 | 8.0768 | −108.7 | 2.130×10⁻⁵ | 1.34×10⁻³ | 5 |
| 3.0430 | 2.4304096915090661 | 8.1321 | −110.7 | −7.065×10⁻⁶ | 1.29×10⁻³ | 9 |
| 3.0425 | 2.4263155363021420 | 8.1883 | −112.3 | −3.549×10⁻⁵ | 1.24×10⁻³ | 8 |
| 3.0420 | 2.4221928913861719 | 8.2453 | −114.0 | −6.400×10⁻⁵ | 1.19×10⁻³ | 4 |
| 3.0415 | 2.4180413385065349 | 8.3031 | −115.6 | −9.257×10⁻⁵ | 1.14×10⁻³ | 4 |
| 3.0410 | 2.4138604487521556 | 8.3618 | −117.3 | −1.212×10⁻⁴ | 1.09×10⁻³ | 4 |
| 3.0405 | 2.4096497822742040 | 8.4213 | −119.1 | −1.500×10⁻⁴ | 1.04×10⁻³ | 4 |
| 3.0400 | 2.4054088881805598 | 8.4818 | −120.9 | −1.788×10⁻⁴ | 9.88×10⁻⁴ | 4 |

Each converged to |F| < 10⁻¹² with the last Δ step below 10⁻¹². Δ′ is the backward difference and Δ″ the three-point
second difference; Δ″ from the double-double values is −111 at 3.0436 (DIRECTION_REVIEW.md §2.6), here −108.7 to −110.7
around it. min (c − x) is the smallest over the band's step points on the warped curves; it crosses zero at D 3.043125
(the line through 3.0435 and 3.043), and its slope, 0.0567 to 0.0576 per unit D, is that of hp's gaps above the closing
(0.0555 between 3.0475 and 3.045, LOW_D.md §17). Below 3.043 c < x on a closed patch of the band, and min g_p, the
warped curves' distance from the p characteristics, stays at 9.9×10⁻⁴ or more. M 128 is a coarse grid here: its Δ at
3.045 is 3.47×10⁻⁵ above M 320's, so these Δ are not values of record, only the continuation is. Its gap, 1.0598×10⁻⁴
at 3.045, is within 2×10⁻⁸ of M 320's.

CONTROL_PLACEHOLDER

## 5. What it means for hp, and what is proposed

PROPOSALS_PLACEHOLDER

## 6. Discrepancies with the notes (reported, not fixed)

- **Bland's D 3.02 point** (notes/LIT_REVIEW.md, the 2026-11-04 entry): "They cite Bland's thesis (2007) for D = 3.02:
  Δ = 0.1379 ± 0.0042". In their repository 0.1379 ± 0.0042 is Bland's γ at 3.02 (`plots/gBlandThesis.dat`), and his Δ
  there is 2.083 ± 0.024 (`plots/DeltaBlandThesis.dat`). Their paper's own sentence was not reread here.
- **"fits Δ ≈ 3.88 (D − 3)^0.15 on 3.01–3.05"** (notes/LOW_D.md §6; notes/DIRECTION_REVIEW.md §2.6: "Ecker et al.'s
  plotting notebook fits values on 3.01–3.05"): the notebook plots a curve with hard-coded coefficients over 3.01–3.05;
  it fits no values there, and the repository has no solution below 3.046 (section 1). DIRECTION_REVIEW's open question,
  whether their values below 3.043 are converged, has the answer that there are none.

## 7. Reproduction

From `solver/lowd_sonic/` with `PYTHONPATH` naming an hpkernel site (here #1043's build), the raw-data repository cloned
beside the checkout as `../choptuik-large-d-raw`, and hp's states from it (`T82-win/states/`, `T105-win2/states/`,
`I343-win2/states/`, `I945-win2/leg/states/`):

    python3 segment.py OUT.jsonl ../../hp/data/lowD_states/highm15_D3.7000_M256.npz --warp test           # P1
    python3 segment.py OUT.jsonl ../../hp/data/lowD_states/highm15_D3.7000_M256.npz --warp test --mutate nowarp
    python3 hybrid.py OUT.jsonl --state ../../hp/data/lowD_states/highm15_D3.7000_M128.npz --Ds 3.7 --warp test \
        --expect 3.7:3.465200482271642:2e-9                                                              # P2
    python3 hybrid.py OUT.jsonl --state ../../hp/data/lowD_states/d4hm_D4.0000_M96.npz --add_nodes 0.8,0.9 \
        --Ds 4.0 --warp test --expect 4.0:3.4454524022:2e-9                                              # P3
    python3 -I ecker_gap.py <clone of github.com/EckerChristian/CriticalSpacetimeCrystal>

(each with `--allow_unraw` or an output path in a task folder of the raw-data repository; add `--mutate nowarp` for the
controls). The real test's command is in raw `I997-mac-sonic/real/run_real.sh`.
