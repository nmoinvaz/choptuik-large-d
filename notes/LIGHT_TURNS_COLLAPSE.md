# LIGHT_TURNS_COLLAPSE: how far light turns in collapses near the threshold, D 3.4 to 4 (#1335)

Follows [RING_THRESHOLD.md](RING_THRESHOLD.md), whose section 7 found the largest ray turn of a collapse growing without
bound at D 3.4 and levelling off at D 4 (1.88π bump, 2.07π shell), and [RING_END.md](RING_END.md) and
[RING_STAY.md](RING_STAY.md) on the end of the rings at D = 3.4627. Status words as in [AGENTS.md](../AGENTS.md). n = D
− 2. A turn is in units of π, so a straight line is 1. Code [turns_collapse.py](../solver/newmath/turns_collapse.py)
(float64 only, no `np.longdouble`), tables `solver/newmath/turns_collapse*.csv` (each named in full in the docstring of
the script), figure [turns_collapse.svg](../solver/newmath/turns_collapse.svg) (`plot_turns_collapse.py --check`). Raw
output, forecasts and logs are in the raw-data folder `I1335-raymax-dh370` of `choptuik-large-d-raw2`.

## 1. Verdict

**Verdict (*numerical evidence*).**

- **The rays followed in a collapse never reach the level of the echoing solution.** The most the echoing solution lets
  a ray turn (a ray that starts at the light cone, aimed 1.1 to 1.6 × 10⁻³ rad off the inward direction, and is followed
  for 4 to 6 echoes) is 3.46π at D 3.8, 4.08π at 3.7, 5.15π at 3.6, 6.12π at 3.55, 8.23π at 3.5 and 11.52π at 3.475
  (section 3). In a collapse at the same D, the rays that start in the echoing part turn at most 36 to 59 % of that (D
  3.475 to 4, with 2.74π at D 4), and any ray at most 37 to 69 % (bump) or 56 to 75 % (shell). None of the cases from D
  3.475 to 4 (both families) agrees within the 5 % bar (`turns_collapse_compare.csv`, column `agree_within_5pct`).
- **The cause is the choice of rays, not a failure to approach the echoing solution.** The collapse program starts its
  rays at 0.1 to 3 feature scales, in 120 directions, 12 radii, every quarter of the fall of the log of the scale. A ray
  of step 1 that turns 11.5π needs a start 1.2 × 10⁻³ rad off the inward direction at the cone, and 17 to 28 decades of
  closeness to reach it (section 5). The collapse's own start set, put into the stored solution at 96 phases of the echo
  (`matched`), gives 2.20 to 4.89π at D 3.475 and 1.38 to 2.23π at D 3.8 (range over the 0.25-in-τ group sets, upper end
  the largest phase). The collapse's level for rays of the echoing part lies inside that range at all six D, within the
  5 % bar of its largest phase at D 3.55 only. The matched level is a maximum over phases and depends on how many are
  sampled (section 5), so it is a lower bound.
- **Above the end the climb goes over into a level.** At D 3.55 to 3.8 the echoing-part level stops rising 5 to 7
  decades from p* (bump: 7, 7, 6, 7; shell 7, 7, 6, 5), where one echo takes 4.2 to 4.6 decades and the matched level
  needs 1 to 1.5 echoes plus the fall of the scale before the echoing part starts: predicted 4.2 to 4.5 decades
  without that fall and 6.7 to 7.2 with it (section 6). At D 3.5 and 3.475 the climb is still rising at the last
  run (8 decades, 3.63 → 3.73π and 3.96 → 4.26π): the level lies beyond the 8 decades that the bracket of p* allows
  (5 × 10⁻¹⁰ relative). Forecast only: it is predicted at 6.9 to 9.6 decades at 3.475, so a run at 9.6 decades would
  show it. At D 3.44, below the end, the largest turn keeps rising (5.07π bump, 7.04π shell at 8 decades): no level
  is shown, consistent with the rings holding a ray in.
- **The ring of the spacetime held still** (the first M ≥ 1 on the cone) is 19.1 % below p* at D 3.44 and 7.3 % at D 4
  for the bump, and 13.3 % at D 3.44, 3.7 % at 3.8 and 0.49 % at D 4 for the shell (section 7). The bump's ring is in
  the initial data at u = 0, so it does not come from the first swing. The shell's ring forms in the first swing at
  D 3.44 to 3.8 (the log of the scale has fallen by 0.44 to 0.50, 0.13 to 0.14 of an echo) and in the first echo at D 4
  (0.65 of an echo). The curve of each family against D is smooth between 3.44 and 3.8, and the shell's falls steeply
  between 3.8 and 4, where the ring changes from the first swing to the echo; the point of change was not located.

## 2. What was counted

The turning of a ray is the sum of the signed angles of its position about the center over its steps (arctan2 of the
cross and the dot product of successive positions), in units of π. Only the part inside the light cone counts. In step 1
the ray is the Hamiltonian flow h = x π + α √(π²/a² + 1/x²) of the stored solution (conformal metric, Runge–Kutta 4, 100
steps per half echo) from its start to the first step with x ≥ 1, or to 12 half echoes. In the collapse the rays of
`solver/matter/null_collapse` (the build is not committed; section 10) start at 12 radii (0.1 to 3 feature scales s) ×
120 directions in a group each time ln s has fallen by 0.25, and end at the fixed radius 30 s₀ (s₀ the first scale) or
at the cone. Black hole: max(1 − g) ≥ 0.9; the ring indicator is M ≥ 1 as in section 5 of RING_THRESHOLD.md. A ray
counts as "of the echoing part" when its group starts after ln s has fallen by e² from its first value
(`echo_regime_max_over_π`). Closeness k is the run at p = p*(1 − 10⁻ᵏ).

## 3. The level the echoing solution allows (step 1)

`turns_collapse.py echo` on 16 stored samples (two per D: another state, or another number of nodes in x²); the starts
are x = 0.995 at 481 aims (π − exp(q), q from ln 10⁻⁶ to ln(π/2)) × 24 phases of two echoes, then six more levels of 61
aims × 12 phases zoomed around the largest; and 2000 random starts at x 0.01 to 0.995. The quoted number is the largest
of the cone starts. Two samplings of one D agree to 0.000 to 0.02 %, because they find the same sharp maximum. The ±
that the search leaves is 0.1 % (D 3.5: 8.207 with 121 first-level aims, 8.224 with 241, 8.232 with 481). The flow of
the stored solution is shared by both samplings, so an error in it would not show.

| D | most turning (π) | half echoes in | decades from p* | largest random start (π) |
|---|---|---|---|---|
| 3.4 (rings) | ≥ 14.40 at 12 half echoes | | | 25.18 |
| 3.425 (rings) | ≥ 13.95 at 12 half echoes, ≥ 87.60 at 48 | | | 24.53 |
| 3.475 | 11.524 | 12 (6 echoes) | 27.6 | 10.16 |
| 3.5 | 8.232 | 10 (5) | 23.1 | 7.54 |
| 3.55 | 6.123 | 9 (4.5) | 20.4 | 5.91 |
| 3.6 | 5.146 | 9 (4.5) | 20.0 | 4.96 |
| 3.7 | 4.081 | 8 (4) | 17.3 | 4.01 |
| 3.8 | 3.463 | 8 (4) | 16.9 | 3.34 |
| 4 | 2.740 | 8 (4) | 16.0 | 2.69 |
| 5 | 1.597 | 7 (3.5) | 11.9 | 1.56 |

(`turns_collapse_echo.csv`, `turns_collapse_halves.csv`.) The half echoes are those the ray stays inside before its
level (to 0.5 %). The decades are echoes × Δ / (γ ln 10), with Δ of the stored echo and γ of `hp/data/gamma_all.csv`
(the highest M of each D; linear in D at 3.475, 3.55 and 3.8, where there is none). D 3.4 and 3.425 are lower bounds:
the ray is still inside the cone at the end, and 48 half echoes raise D 3.425 from 13.95 to 87.60, so there is no bound
that the follow time shows. D 5 matches 2 × 0.7987 of `light_rays_turns.csv`.

**A second program** (`turns_collapse_check.py`, `turns_collapse_check.csv`) shares only the stored fields. It
integrates the radius, the angle and the radial cosine with an adaptive step up to exactly x = 1, and raises the turn
over aim and phase from the first program's best ray. It gives 11.523π, 8.232π, 6.119π, 5.144π, 4.077π, 3.458π, 2.738π
and 1.593π at D 3.475, 3.5, 3.55, 3.6, 3.7, 3.8, 4 and 5. That is 0.001 to 0.28 % below the first program, whose last
step passes the cone. At D 3.475 a search from other starts ends at 11.543π, at another phase (raw folder
`I1335-raymax-dh370`, `check/`): 0.17 % higher, so there are two maxima of nearly the same height. Without the time
derivative of the metric it is up to 6.5 % lower and the check exits 1.

## 4. The collapses

Families: the bump p e^(−r²) (`gauss` in the tables) and the shell p [e^(−(r−2)²) + e^(−(r+2)²)]. p* is bisected for
each case (relative bracket 5 × 10⁻¹⁰ to 8 × 10⁻¹⁰ at N 160, 8 × 10⁻¹¹ at D 4), then the runs are k = 1 .. 8. The
bracket limits k to 8; double precision would allow 15 (section 5 gives why that does not help here). Grid N 160 nodes
per e-fold of resolution for all 16 cases (`turns_collapse_angles.csv`, `turns_collapse_cases.csv`); N 320 for D 3.5,
3.6 and 3.8 (section 4.2).

### 4.1 Levels at N 160

Largest turn over the runs of a case (π), at k = 8.

| D | step 1 | matched, 96 phases (group-set range) | bump any ray / echoing part | shell any ray / echoing part | k at the plateau bump / shell | predicted k |
|---|---|---|---|---|---|---|
| 3.44 | rings | | 5.07 / 5.07 | 7.04 / 5.01 | none / none | |
| 3.475 | 11.52 | 4.89 (2.20–4.89) | 4.26 / 4.26 | 6.48 / 4.11 | not reached | 6.9–9.6 |
| 3.5 | 8.23 | 3.97 (2.05–3.97) | 3.73 / 3.73 | 5.05 / 3.64 | not reached | 6.9–9.6 |
| 3.55 | 6.12 | 3.12 (1.85–3.12) | 3.07 / 3.07 | 3.94 / 3.04 | 7 / 7 | 4.5–7.2 |
| 3.6 | 5.15 | 3.00 (1.71–3.00) | 2.69 / 2.64 | 3.40 / 2.65 | 7 / 7 | 4.5–7.0 |
| 3.7 | 4.08 | 2.66 (1.51–2.66) | 2.35 / 2.13 | 2.81 / 2.16 | 6 / 6 | 4.3–6.8 |
| 3.8 | 3.46 | 2.23 (1.38–2.23) | 2.13 / 1.93 | 2.47 / 1.96 | 7 / 5 | 4.2–6.7 |
| 4 | 2.74 | | 1.88 / 1.61 | 2.07 / 1.61 | 7 / 5 | |

(`turns_collapse_compare.csv`.) The k at the plateau is the closeness at which the echoing-part level is within 2 % of
its final value. At D 3.475 and 3.5 the last runs still rise, so no k is quoted (the table says 8, the deepest). The
bump's any-ray and echoing-part values agree at D 3.475 to 3.55 (its largest ray is in the echoing part) and differ from
D 3.6 up, where its first swing is the larger (2.69π against 2.64π at 3.6, 2.35π against 2.13π at 3.7). The shell's
any-ray value is its first swing at every D (`first_swing_max_over_pi` equals it: 5.05π at D 3.5, 7.04π at D 3.44), and
its echoing part is 36 to 59 % of step 1. The level against k, one line per D, is in the figure.

D 4 is the planted check of this setting: the run at N 160 gives 1.880π (bump, the 1.88 of RING_THRESHOLD.md) and 2.067π
(shell, the 2.07), and 1 − p_ring/p* = 7.302 % (the 7.3 %) and 0.488 %.

### 4.2 The finer grid

N 320 (twice the nodes) at D 3.5, 3.6 and 3.8 for both families. Largest turn of the deepest run, π, any ray and rays of
the echoing part.

| family | D | k | N 160 any / echoing | N 320 any / echoing | difference any / echoing |
|---|---|---|---|---|---|
| bump | 3.5 | 8 | 3.733 / 3.733 | 3.747 / 3.747 | +0.38 % / +0.38 % |
| bump | 3.6 | 8 | 2.688 / 2.643 | 2.688 / 2.646 | +0.04 % / +0.12 % |
| bump | 3.8 | 8 | 2.135 / 1.925 | 2.135 / 1.927 | +0.01 % / +0.11 % |
| shell | 3.5 | 8 | 5.055 / 3.641 | 5.073 / 3.653 | +0.37 % / +0.32 % |
| shell | 3.6 | 8 | 3.405 / 2.649 | 3.408 / 2.652 | +0.09 % / +0.13 % |
| shell | 3.8 | 7 | 2.470 / 1.955 | 2.470 / 1.956 | 0.00 % / +0.04 % |

Over all 94 pairs of runs (k = 1 .. 8, both columns, runs within the bracket of p*) the largest difference is 0.38 %
(`turns_collapse_angles.csv`), below the 5 % bar. The shell at D 3.8 at k = 8 is left out of the table: its p* bracket
at N 320 is 3.4 × 10⁻⁹ wide (relative), 34 % of 10⁻⁸, so the run is outside the bracket and flagged `k_within_p_star` =
0. The bisection was stopped by hand after 31 runs to stay inside the time cap. *Numerical evidence*: the grid is not
the cause of the gap between the collapse and step 1. The ring fractions at N 320 are in section 7.

## 5. Why the two numbers differ

The 5 % bar is missed everywhere, and not by an error of one of the two: they count different rays.

1. **Start set.** A collapse's ray starts at 0.1 to 3 s with a direction on a 120-point grid, once per quarter of the
   fall of ln s. Step 1's ray starts at x = 0.995 of the cone, aimed 1.2 to 1.4 × 10⁻³ rad off the inward direction at D
   3.475 to 3.8 (column `aim_rad` of the `echo_B_*.csv` files of the raw folder), a ray that comes in along the cone,
   passes the center closely and has to be followed for 4 to 6 echoes. In a collapse such a ray needs 17 to 28 decades
   of closeness at D 3.475 to 3.8 (section 3), more than the 15 that a double has.
2. **Matched start set.** `turns_collapse.py matched` puts the collapse's own start set (the 12 × 120 rays of a group)
   into the stored solution at 96 phases and takes the largest over phases and over 1 to 8 half echoes. This is the best
   a collapse of this start set could do inside the echoing solution. It is a maximum over phases and depends on how
   many are sampled: at D 3.5, 24 phases give 2.07π, 96 give 3.97π, and a 98-phase run gave 5.18π (a spike in phase
   about 1 % wide; the two grids of phases are not subsets of each other). So the matched level is a lower bound of what
   the start set allows, and the collapse, which samples the phase at 0.25 steps of τ, hits the spike by chance.
3. **Result.** The collapse's echoing-part level lies in the range of the group sets of the matched run at every one of
   the six D; it is 80 to 98 % of the matched maximum, and within 5 % of it at D 3.55 (1.7 %) only. The matched level is
   reached after 2 to 3 half echoes (about 1 to 1.5 echoes) at every D, against the 4 to 6 echoes of step 1.

**Do the collapse's rays start in the part that has become the echoing solution?** Checked by their history
(`turns_collapse.py replay`). The largest-turning ray of each of the 57 groups of a dense shell run at D 3.5 was started
again in the stored solution at the phase and radius of its fit (`phasemap`) and followed to the same end.
The replayed turning correlates with the collapse's own at 0.72 (median ratio 1.063; 30 of 57 within 20 %, 1 of 57
within 5 %: `turns_collapse_replay_summary.csv`). The values are of the same size and move together, and they are
not equal. So a ray that the collapse follows behaves as the same ray started in the stored solution at its fitted
phase and radius, which is the sense in which the collapse's rays start in the echoing part. It is a check of the start,
not an equality: the largest replay over nearby phases and radii is 5.63π against 3.18π of the collapse, consistent
with a level that is a maximum over phases.

## 6. Does the climb go over into a level at the number of echoes?

One echo takes Δ / (γ ln 10) decades of closeness (4.6 at D 3.5; 4.2 at D 3.8). The matched level needs H half echoes
(2 to 3). The echoing part also begins only after ln s has fallen by e², which costs 2 / (γ ln 10) decades (2.4 to 2.7
decades) more. The prediction is H/2 · Δ / (γ ln 10) (`predicted_plateau_k`) to that plus 2 / (γ ln 10)
(`predicted_plateau_k_after_fall_e2`); the plateau of the echoing-part level, the k at which it is within 2 % of its
final value, is:

| D | observed k bump / shell | predicted k |
|---|---|---|
| 3.55 | 7 / 7 | 4.5 to 7.2 |
| 3.6 | 7 / 7 | 4.5 to 7.0 |
| 3.7 | 6 / 6 | 4.3 to 6.8 |
| 3.8 | 7 / 5 | 4.2 to 6.7 |

The observed k is in the range in 7 of 8 cases (the bump at 3.8 is above it by 0.3). The prediction is not sharp; it
says the level is reached at 4 to 7 decades, which is what the runs show. At D 3.5 and 3.475 the predicted k is 6.9 to
9.6; the runs reach 8 decades and still rise, which does not contradict it. They do not test it either. At D 3.475 the
level lies beyond 8 decades, and the run that would show it needs p* known to better than the 5 × 10⁻¹⁰ (relative) of
this bracket. Forecast only: the level that the collapse's start set can reach at D 3.475 is the matched 2.20 to 4.89π
(the collapse's echoing part is at 4.26π at k 8), not the 11.5π of step 1.

## 7. The first ring against D

1 − p_ring/p* from `turns_collapse_cases.csv` (N 160; the bracket of p_ring is 5 × 10⁻⁷ to 9 × 10⁻⁷ relative and that of
p* below 10⁻⁹, so the fractions are good to about 10⁻⁶ in absolute value and are given to 4 digits):

| D | bump | shell | shell u of the ring | shell r of the ring | ln s fall before the ring | echoes before the ring |
|---|---|---|---|---|---|---|
| 3.44 | 19.06 % | 13.25 % | 2.377 | 1.593 | 0.44 | 0.13 |
| 3.475 | 18.09 % | 12.07 % | 2.438 | 1.557 | 0.45 | 0.13 |
| 3.5 | 17.42 % | 11.27 % | 2.490 | 1.532 | 0.45 | 0.13 |
| 3.55 | 16.14 % | 9.78 % | 2.569 | 1.489 | 0.46 | 0.13 |
| 3.6 | 14.93 % | 8.40 % | 2.621 | 1.454 | 0.47 | 0.14 |
| 3.7 | 12.71 % | 5.93 % | 2.714 | 1.391 | 0.48 | 0.14 |
| 3.8 | 10.72 % | 3.75 % | 2.793 | 1.347 | 0.50 | 0.14 |
| 4 | 7.30 % | 0.488 % | 5.122 | 0.440 | 2.24 | 0.65 |

At N 320 (D 3.5, 3.6, 3.8) the fractions are 17.45, 14.94 and 10.72 % for the bump and 11.30, 8.41 and 3.75 % for the
shell, each within 0.2 % of its N 160 value (relative; the `u` and `r` of the ring move by 0.4 % at most).

The anchors are D 4 (7.3 % and 0.49 %, as in RING_THRESHOLD.md) and the bump at D 3.4 (20.27 %, N 320, section 7 of that
note); the curve of the bump at N 160 runs from 19.06 % at 3.44 to 7.30 % at 4, through 20.27 % at 3.4. The bump's ring
is in the initial data at u = 0 at every D (r = 1.07 to 1.09, the field's own M ≥ 1), so it comes from the shape of the
initial data and not from any swing: p_ring is the p at which that initial profile first holds a ring, and p* drops to
it as D rises. The shell has none at u = 0. Its ring forms in the first swing at D 3.44 to 3.8: the scale has fallen by
0.44 to 0.50 (against the e² = 2 that the echoing part needs), 0.13 to 0.14 of an echo, at r = 1.35 to 1.59. The ring at
D 4 forms at a fall of 2.24 (0.65 of an echo), inside the first echo and at a smaller radius. That is the answer to
whether the ring comes from the first swing before the collapse echoes: yes for the shell at D ≤ 3.8, and for the bump
there is no swing at all. It follows that the fraction depends on the family because the ring is set by the initial data
and the first swing, which the family chooses, and not by the echoing solution. So the first ring is not a sign of the
threshold at these D in either family: it appears 4 to 19 % of p below p* at D ≤ 3.8. Between D 3.8 and 4 the shell's
ring moves from the swing to the echo, and its fraction falls from 3.75 % to 0.49 %; a D 3.9 run was not made.

## 8. Controls

Each exits 1 with a FAIL line for its own reason (raw folder, `ctl/ctl.txt`).

| command | plain | `--mutate` | decisive line of the mutated run |
|---|---|---|---|
| `flat` | 0 (0.999959π) | `twice`: 1 | 1.999917π, a ray turned by more than π in flat space |
| `echo` D 5 | 0 (1.5934π) | `twice`: 1 | the flat-space control, 1.999917π |
| `halves` | 0 (level 1.5928π, table 1.5974) | `twice`: 1 | 3.1857π, twice the level |
| `compare` | 0 (planted 3 % agrees, 10 % does not) | `shift`: 1 | the bar set to 0: the planted 3 % level no longer agrees |
| `echotable` | 0 (D 5 gap +0.000 %) | `shift`: 1 | D 3.475 gap +2.000 %, above the 1 % bar |
| `replaysum` | 0 (57 groups) | `shift`: 1 | correlation below 0.5 |
| `pstarcheck` | 0 | `drop`: 1 | the program without its δ source term no longer splits p* (`c1/pc.txt`) |
| `matched` D 3.5 (4 phases, 6 half echoes) | 0 | `twice`: 1 | the recount of the largest ray (`m1/mutate_twice_fixed.txt`) |

The first `matched --mutate=twice` and the first `compare --mutate=shift` could not fail (the second counted the same
doubled number on both sides; the first compared a quantity that the mutation left alone). Both were redesigned and
the old output kept in a void folder. The runs `r1` and `r2` of step 1 are void (a first version of the script).

## 9. Forecast against outcome

Forecasts are in `forecast.md` of the raw folder, written before the runs they concern (the step 2 runs were started
about 6 minutes before that file was pushed). Scored there, against the tables:

| Forecast | Outcome |
|---|---|
| Step 1 values in range | 8 of 9 in range; D 3.425 missed (the follow time limits it) |
| Collapse levels below step 1, closer at D 3.8, none within 5 % | right: echoing part 36 to 59 % of step 1, any ray 37 to 75 %, rising with D; 0 of 14 within 5 % |
| Matched starts within 15 % of the collapse level | 9 of 12 cases (echoing part 80 to 98 % of the matched maximum); not at D 3.7 and the shell at D 3.475 |
| Finer sampling lifts the late maximum at D 3.5 to 4.5 to 6π | wrong: the dense run of 57 groups gave 3.18π (`turns_collapse_replay_summary.csv`) |
| Echoes shown at D 3.5 within double precision: 3 | wrong: 2.05 at k = 8 |
| D 3.475 lies beyond double precision | right: still rising at k = 8 |
| Bump p_ring/p* 5 to 20 % | right: 10.7 to 19.1 % |
| Shell p_ring/p* below 1 % | wrong: 3.7 to 13 % at D 3.44 to 3.8, 0.49 % at D 4 only |

## 10. Not done, and cautions

- The collapse program is a private copy of the null-cone code with options for ray output; its build is not in the
  repository, and no Rust is committed. The patch file for the changes is in the raw folder.
- k is limited to 8 by the bracket of p* at N 160; no run beyond. D 3.475's level is forecast only.
- N 320 was run at D 3.5, 3.6 and 3.8 only (section 4.2); the other D are at N 160. The shell at D 3.8 at N 320 has
  runs k = 1 .. 7 within its bracket of p* (the bisection was stopped at a relative width of 3.4 × 10⁻⁹) and its angle
  runs were made in parallel (`par38.sh` in the raw folder), each in its own work folder, instead of in sequence. A D
  3.9 shell run, which would locate where the ring leaves the first swing, was not made.
- The matched level depends on the sampling of phase (section 5). A finer sampling (the 98-phase run of D 3.5 gave
  5.18π) would raise it; the largest value over every phase is not found, so the verdict "none agrees within 5 %" holds
  for these samplings.
- The ± of a level is the spread over the sampling, not a bound: step 1 is a search (0.1 % in the search grid), the
  collapse numbers are one run at each closeness, and the matched maximum is a sampling-limited lower bound.
- The replay is a check of the start of the rays, not an equality (correlation 0.72).
- The ring fractions of the other D are at N 160 only (N 320 at D 3.5, 3.6 and 3.8: section 7).

## 11. Files and commands

From `solver/newmath` with `python3` (needs numpy, scipy):

```
python3 turns_collapse.py echo BG.npz.. --out=CSV          # step 1
python3 turns_collapse.py echotable DIR                     # turns_collapse_echo.csv
python3 turns_collapse.py halves ECHO_B.csv.. --bgdir=DIR   # turns_collapse_halves.csv
python3 turns_collapse.py matched BG.npz.. --out=CSV --nph=96
python3 turns_collapse.py collapse S2DIR --bg="BGDIR/*.npz" --out=turns_collapse_angles.csv --cases=turns_collapse_cases.csv
python3 turns_collapse.py compare --out=turns_collapse_compare.csv
python3 turns_collapse.py replay RAYS --bg=NPZ --fixed=USTAR,OFFSET
python3 turns_collapse.py replaysum turns_collapse_replay.csv --out=turns_collapse_replay_summary.csv
python3 turns_collapse_check.py BGDIR ECHO_B.csv.. --out=turns_collapse_check.csv   # the second program
python3 plot_turns_collapse.py [--check]                    # turns_collapse.svg
```

The collapse runs themselves are `ring_threshold.py pstar`, `angles` and `pring` (RING_THRESHOLD.md) driven by `case.sh`
(sequential, one case) in the raw folder's `s2/`; `s2/par38.sh` ran the angle runs of the shell at D 3.8, N 320 in
parallel, one work folder per k, and their `.rays` files were copied into the case's work folder before `collapse` read
them. S2DIR holds `logs/` and `work_<tag>/`, BGDIR the stored solutions of step 1. The program that makes the collapse
(the private null-cone code with the ray options) is not in the repository; the patches (`nc/raymax_crate2.diff`,
`raymax_crate3.diff`, `raymax_crate4.diff`) are in the raw folder, each against the crate of another task; the cases ran
with the build of crate2.
