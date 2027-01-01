# Report: light rings in the critical collapse of a perfect fluid (#1335)

Written 2027-01-01 (UTC) on dh170-fedora.

## Verdict (numerical evidence)

**The self-similar critical solution of the fluid P = kρ in D = 4 has no light ring, at any of 89 values of k from 0.01
to 0.88.** V = −ξ²/r² falls from infinity at the center to zero at the similarity light cone. The slope dV/d ln x is
negative everywhere. The least steep maximum is −1.028 at k = 0.84, so V is never near level. At k = 1/3 the
solution is reproduced to dy 2.8×10⁻¹⁴ (arb solver) and 4.4×10⁻¹⁶ (closed forms of Koike–Hara–Adachi).

Light that falls in from the cone turns at most 1.206 times around the center (k = 0.49) before it leaves. At k = 1/3
the
most is 1.0957 turns (E = 3.23635, turning point r/s = 0.4395). Flat space gives 0.5. The largest 2m/r is 0.4946, so
there
is no apparent horizon either.

Controls: flat space has no level point; the static black hole has a hump at r = 3.000000000 M with V = 0.037037037037
= 1/27
M⁻²; a planted ripple has 7 level points (dip, hump, dip, hump, …). Every `--mutate=` run exits 1.

Plain words: the solution has no ring, so rings do not come from the critical fluid solution. That does not say a real
collapse looks like this solution except over a limited range of scales, and the early universe was opaque, so free null
rays are not what light did there. No observation is claimed, and no novelty.

Observation on the task: issue #1335 shows on GitHub as "Non-spherical perturbations of solution 1", while the raw2
repository
has about 45 `I1335-*` folders and CORE_RINGS.md and `core_rings.py` cite it as the light-ring program. The number is
probably
an umbrella. Not an error of mine.

## Commits

Branch `wip/i1335-fluidring` (on origin/main; tip listed at the end, with this report in its own last commit):

| commit | title |
|---|---|
| 83fa71ed8 | newmath: solve the k = 1/3 fluid critical solution in float64 |
| 9d0833eb9 | newmath: add fluid ring profile, rays and controls |
| 55872d31a | newmath: write ray CSVs and skip writes in mutated runs |
| 3f3d78669 … 2429c9795 | tracking in k, scan, merge, curves, the ODE center below k = 0.11 (12 commits) |
| 08feca1d4 | newmath: add the fluid ring scan over k = 0.01 to 0.88 |
| 704a91e99 | newmath: add the fluid rings graph |
| 4342244e3 | newmath: refresh the ray check table with the final code |
| 571ad3178 | notes: add FLUID_RINGS, light rings of the radiation-fluid critical solution |

Raw folder: `I1335-fluidrings-dh170` in choptuik-large-d-raw2, commit c21bc062 on main. `make_index.py --check` exits 0.

## Commands and exit codes

Logs are in `I1335-fluidrings-dh170/r17` (code 704a91e99; the only later change is the ray-check CSV refresh).

| command | exit | decisive line |
|---|---|---|
| `fluid_rings.py solve --arb=arb_k13.json` | 0 | y 0.86115261851204, R₀ 8.901323277782, KHA 4.4e-16 and 6.7e-16 |
| `solve --mutate=q`, `Lz`, `Nw`, `NV`, `Dt` | 1, 1, 1, 1, 1 | comparison with KHA, arb and the EC branch fails (`q`, `NV`: root lost) |
| `profile` | 0 | 0 level points, x_c 3.1442507265, largest 2m/r 0.477628 |
| `controls` | 0 | flat 0 level points; black hole hump at 3 M, V = 1/27; planted ripple 7 |
| `controls --mutate=flat`, `schw`, `planted` | 1, 1, 1 | |
| `rays` | 0 | effective potential against Hamilton 1.6e-9; most turns 1.095677 |
| `rays --mutate=factor` | 1 | |
| `track --dir=up` (r8) | 0 | 55 rows; 14 of 14 agree with `fluid_css_ec_branch.csv`, dy ≤ 3.6e-15 |
| `track --dir=down` (r15) | 0 | 33 rows down to k = 0.01 (y 0.7356804924, R₀ 1265.146); all checks passed |
| `scan` parts 0, 1, 2, `merge`, `curves` (r16) | 0 | "no level point at any k", 89 of 89 |
| `plot_fluid_rings.py --check` | 0 | fluid_rings.svg is current |
| `plot_fluid_rings.py --check --mutate=drop` | 1 | fluid_rings.svg DIFFERS |
| `fluid_css_solve.py` at k = 0.2, 0.1 (r18) | 0 | dy 1.7e-13 and 2.9e-13; dR₀ 6.0e-11 and 5.0e-10 |
| `fluid_css_solve.py` at k = 0.02 (r18) | 1 | no sign change in the bracket (not cross-checked) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 446 files gained lines over 120 |
| `proof_status_lint.py` | 0 | 59 results in the reference |
| `check_links.py` | 0 | 4003 links, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | check: pass |
| `check_la_sites.py` (solver/proof) | 0 | 0 left, 0 stale |
| `check_csv_makers.py` | 0 | 1402 tracked CSVs |

`open` of the SVG skipped: not the machine of the main session.

## Forecast score

| forecast | outcome |
|---|---|
| stored numbers to 8 digits in minutes | held |
| no level point at k = 1/3 (70 %) | held |
| less than 1/2 turn per side | **missed**: 0.548 per side |
| no ring at most k | held, at every k |
| 40 % that some k has a pair | **missed** |
| chain up reproduces the EC CSV to 1e-9 in y | held (3.6e-15) |
| 6 to 15 s per k | **missed**: 38 s |
| chain down may lose the root below k 0.05 | **missed**: the stall at k = 0.07 was the series center (singular for R₀ above about 270); an ODE center below k = 0.11 fixed it |

## Not done

- The critical exponent is not recomputed (κ and 1/κ are stored or published values). Maison's table was not compared.
- The arb solver has no root in its bracket at k = 0.02, so k ≤ 0.05 has no independent solve. It rests on the ODE
  center,
  whose two k values that the arb solver reaches (0.2, 0.1) agree to 3×10⁻¹³ in y.
- Rays at E → ∞ are missing above k = 0.67. The scan step is 0.01. Other branches and D ≠ 4 are not looked at.
- No literature search for light rings of fluid solutions, so the note makes no novelty claim; LIT_REVIEW.md has no
  entry.

## Wrong or stale in the notes

- relations.csv R185 says "Not computed" and "a literature check is open". The computation is done (below).
- The solve check's text "matching at z = 0.05, centre series of 12 terms" in `fluid_rings.py` is stale below k = 0.11
  (my own code; it prints the same text for every k).
- Issue number: see the observation above.

## Proposed findings row (≤ 400 characters)

`I1335 fluid rings: V = -xi^2/r^2 falls monotonically from infinity to 0 at the cone at all 89 k from 0.01 to 0.88, so
no light ring and no apparent horizon (numerical evidence); light turns at most 1.206 times (k = 0.49); float64,
planted and black-hole controls pass; k <= 0.05 not cross-checked by arb.`

## Proposed issue comment

Light rings of the radiation-fluid critical solution: none. V = −ξ²/r² falls from infinity at the center to 0 at the
similarity cone at every k from 0.01 to 0.88 (89 values, step 0.01; largest slope −1.028, at k = 0.84). At k = 1/3 it
agrees with the arb solver to 3×10⁻¹² in R₀ and with the closed forms of Koike–Hara–Adachi to 4×10⁻¹⁶. Light turns at
most
1.206 times before leaving (1.0957 at k = 1/3). The static black hole control gives the ring at 3M, V = 1/27; a planted
ripple gives 7 level points; every mutation fails. *Numerical evidence.* The exponent is not recomputed, k ≤ 0.05 has no
arb cross-check, and the early universe (opaque) is not addressed. Note `notes/FLUID_RINGS.md`, branch
`wip/i1335-fluidring`, raw `I1335-fluidrings-dh170` (raw2 c21bc062).

## Recommended tasks (none opened)

1. Extend the arb solver (`fluid_css_solve.py`) to k below 0.1 (centre by ODE) to cross-check k 0.01 to 0.05.
2. Non-spherical perturbations: does the fluid solution have modes whose frequencies are tied to a ring? Without a ring,
   ask instead where the lowest quasinormal-like pole of the cone lies.
3. Literature check for tabulated metric functions of the Evans–Coleman solution, to allow or refuse a novelty line.
4. The same V for D ≠ 4 fluids (Clark and Pimentel, R145, R190), to see whether a ring appears at large D as for the
   scalar.

## Relations rows

Sharpened:

- **R185** (open → answered). thing_a "light rings of a steady self-similar core", thing_b "collapse in the early
  universe".
  New relation: "The critical solution of the radiation fluid, and of the fluid at every k from 0.01 to 0.88, has no
  light ring:
  V falls from infinity at the center to 0 at the similarity cone. The early universe was opaque, and a real collapse
  follows
  the solution only over a limited range of scales, so nothing follows for it." kind none, status numerical evidence,
  valid_for "D 4, k 0.01 to 0.88", how_well "89 values of k; controls and mutations pass; k ≤ 0.05 not cross-checked by
  the arb solver", source notes/FLUID_RINGS.md.
- **R119**: add "The condition κ² > 8/(10 − D) is for the scalar field. The fluid has no rings at D = 4 (R185)."
  Unchanged as a scalar statement.
- **R190**: the family k = 0.01 to 0.88 is tracked from k = 1/3 in steps of 0.01 with one sonic-analytic root throughout
  (reproduces the EC branch to 3.6e-15 in y for k 0.75–0.88). Confirms, adds the k range. R145: unaffected.

New (no id), columns topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, source:

| topic | thing_a | thing_b | relation | kind | status | valid_for | how_well | findings | source |
|---|---|---|---|---|---|---|---|---|---|
| Light rings | radiation fluid critical solution | static black hole | Same test: the black hole has a level point of V at 3M with V = 1/27 M⁻² (checked to 12 digits), the fluid solution has none. | inequality | numerical evidence | D 4 | controls with mutations | | notes/FLUID_RINGS.md |
| Light rings | fluid critical solution | flat space | Light falling in from the cone turns at most 1.206 times (k = 0.49), 1.0957 at k = 1/3; flat space gives 0.5. | inequality | numerical evidence | D 4, k 0.01 to 0.88 | two methods agree to 1.6e-9 | | notes/FLUID_RINGS.md |
| Fluid critical solution | largest 2m/r | apparent horizon | 2m/r stays below 0.4946 at every k from 0.01 to 0.88, so the solution has no apparent horizon. | inequality | numerical evidence | D 4 | 89 values of k | | notes/FLUID_RINGS.md |

## Branch tip

See the hc message; the tip is this report's commit.
