# #1326 kick: does the small part that ends a rest come from the center?

## Verdict

**The experiment does not show that it does.** A small pulse moves the next reversal, linearly and most when it is put
near the center early in the rest (numerical evidence, solutions 2 and 3 at D = 4). It does so mainly through the
solution's own growing modes: the change is on the light cone at once and grows at 2.78 (solution 2, mode 2.877) and
3.04 (solution 3, mode 3.093), not at 2(s − 1) = 1.464. There is no peak at 0.3 of the rest.

The three plain reasons, solution 2 at φ₀ = 0.25, center over half way and over the cone:

| | half way | cone |
|---|---|---|
| raw, equal height | 13 | 120 |
| raw, equal mass of the pulse | 215 | 4700 |
| expected from the spherical wave alone (equal height) | 0.2 | 0.11 |
| left over after it | 66 | 1100 |

- Equal width in r and in r/r_cone are one pulse at one time. Across times a width fixed in r changes the ratios by up to
  a factor 4.5.
- Arrival cannot be matched across the three places: the light of the farther two reaches the center after the
  reversal. The shifts are ordered by the time a pulse is put in.
- Direction is **not measured**: an outgoing cone holds only ingoing data.

The left over is the pulse's overlap with the growing modes, which is largest near the center. The fit to the fastest
mode's rate is good to a factor 9 (solution 2) and 20 (solution 3) over the rest, against 700 and 5000 with 1.464.

**One long push** (your addition): forecast −7.616×10⁻⁴ from the short pulses' curve, run −7.614×10⁻⁴ (0.02 %, bar
10 %). By linearity this had to hold if the curve was sampled well. It shows the curve does not depend on how long the
push lasts. It does depend on where the push goes (x0 = 0.15 over 0.1 runs from −1.3 to +3.3), so it is the solution's
own only for one place and shape.

## What missed

- `check` exits 1: one of 30 sensitivities of solution 3 differs by 29 % between J = 240 and 320 (0.0015 and 0.0021, next
  to a sign change). Solution 2: all 30 within 0.08 %.
- Two limits of `check` were set after the first results: a finite pulse is judged only if its shift is at most 0.01 and
  above the noise (10⁻⁹ and 10⁻⁶).
- The control "a pulse after the light has left gives none" is weak as run. A pulse put 0.05 in τ before the reversal
  moves it by 0.55 per unit amp at the center, because data on a cone act on the cone at once. It is 0.06 % of the
  largest shift of that pulse, and more than the shift at φ₀ = 0.95.
- Forecasts missed: 4, 8, 9, 12, 13, and the equal-mass ratios. Scores are in the note.

## Branch

`wip/i1326-kick-surface` from origin/main 417d28fd4 (`wip/i1326-kick` on origin holds other work, left alone).

```
761c2bacc notes: forecast a pulse test of what ends a rest
25f33427c solver: add the pilot of a pulse test at D 4
bdfc08b97 notes: forecast the plain ratios between the pulse places
0154b1209 solver: forecast a long push from the short pulses' curve
a54784a69 solver: add the long push and its forecast's score
9e0c78518 solver: add the pulse test of what ends a rest at D 4
ebae3cbba notes: report how a pulse moves the reversal that ends a rest
```

Then one commit with this file as `REPORT_restkick.md`, to drop.

New: `notes/REST_KICK.md`, `solver/matter/rest_kick.py`, `plot_rest_kick.py`, `data/rest_kick*`. Also changed:
`notes/README.md` and `SOFTWARE.md` by `make_doc_index.py`.

Raw: `I1326-kick-surface/` of choptuik-large-d-raw3, commit 6ac057e.

## Commands

| command | exit | decisive line |
|---|---|---|
| `rest_kick.py run`, `places` (detached lanes) | 0 | every lane log ends `exit 0` (two J = 320 lanes were ended by me and restarted, slopes only) |
| `rest_kick.py push` | 0 | shift −7.614384e-4, forecast −7.615589e-4 |
| `rest_kick.py check` | 1 | `FAIL solution 3: J 240 and 320 agree: 29 of 30`, 1 bar missed |
| `check --mutate=` sign, linear, grid, plant, late, push | 1 each | `2 bars missed` |
| `plot_rest_kick.py --check` | 0 | 100 points |
| `plot_rest_kick.py --check --mutate=drop` | 1 | 99 points |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py` | 0 | |
| `make_doc_index.py write`, `check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py` | 0 | |

## Not done

- No pulse at rest or outgoing.
- The modes are not projected out. A disturbance with no overlap with the growing modes would test the rest's own
  growing part, which is the question as asked.
- One program, one D, one pulse width per comparison except where said.

## Wrong in the notes

None found. `REST_LENGTH.md`'s 0.3 is a statement about what the solution itself sends; a response to outside pulses does
not test it.

## Proposed findings row

Numerical evidence: on solutions 2 and 3 at D=4 a small pulse moves the next reversal linearly, most when put near
the center early in a rest (at a quarter of the rest 13x more than half way, 120x more than at the cone). The change is
on the light cone at once and grows near the fastest mode's rate, not 2(s-1). No peak at 0.3 of the rest. This does not
show that the center sends the growing part.

## Proposed issue comment

> We added small pulses to solutions 2 and 3 at D = 4 and watched the next reversal (numerical evidence).
>
> The reversal moves most for a pulse near the center early in the rest. But it does so through the solution's own growing
> modes, not through a part that travels from the center to the light cone. So the experiment does not settle whether the
> center sends the part that ends a rest.
>
> Details: notes/REST_KICK.md.

## Relations rows

- R267, R268, R276: not tested.
- New row:

| topic | thing_a | thing_b | relation | kind | status | valid_for | how_well |
|---|---|---|---|---|---|---|---|
| Reversals and rests | shift of the next reversal by a small pulse | the solution's fastest growing mode | The pulse moves the reversal mainly through the solution's growing modes, most when put near the center early in a rest, and the change is on the light cone at once. | order | numerical evidence | solutions 2 and 3, D 4, one pulse shape | the center pulse's change grows at 2.78 and 3.04 against the modes' 2.877 and 3.093 |
