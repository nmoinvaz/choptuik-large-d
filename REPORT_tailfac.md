# tailfac: the tail's factor from held solves (#1326)

## Verdict

One held solve at a given omega and shape gives tau with no number taken from a solution (*numerical evidence*).

With tau from those solves, the size and phase conditions give the periods of solutions 10 to 60 within 0.25% of the
stored ones. With tau = 1 they miss by 0.7% to 6%.

| solution | 10 | 15 | 24 | 33 | 45 | 60 |
|---|---|---|---|---|---|---|
| period over stored, % | +0.250 | +0.222 | +0.128 | +0.080 | +0.079 | -0.071 |

- **Solutions 45 and 60** are carried past the table in shape. As top shapes came in they moved between +0.03% and
  +0.12%, and between -0.09% and +0.05%: read them to 0.1%.
- **Form.** rho_2 is close to 0.248 omega^1.51, turning 0.55 radians per unit of omega. This is a fit, not a law. It
  misses fitted values by up to 21% and the one blind value (omega 24) by 30%.
- **rho_2 at omega 28 is not measured** (spread 24 on a size of 23), so `series` and `form` exit 1.
- **Wrong roots.** At omega 11.4 and above, long steps land on other roots. At omega 12 and alpha^2 0.83, M 21 has no
  root on the family's curve and M 29 does.

**Values given out earlier that are wrong:** omega 9.996 at 0.91; all of omega 12 at 0.8 and 0.83 in the table of
b62fa9589; omega 11.44 above 0.85 from rounds r28, r38 and r40. The committed table no longer has them.

## Commits

Branch `wip/i1326-tailfac`, 27 commits before this file:

    f574bb695 inner_conv: solve the tail's factor at a held frequency and shape
    bcc3fa332 inner_conv: keep g with each state and read the factor against the tail
    2189a908d inner_conv: average the mode factor over the tail's saddle
    cbf3238b4 inner_conv: let a chain set its map scale and Newton tolerance
    65f0d0d2a inner_conv: add the value at small S and the balance for the periods
    35adab430 inner_conv: list the factor over its order-one part, to 3 S0
    74cac0fb8 inner_conv: read only powers where g is the tail's part
    d25e63f51 inner_conv: fit the second and third order of ln tau
    424e9e6f5 inner_conv: fit the reading's swing over two periods
    02f9f5045 inner_conv: carry a held state, and take off the near part
    67c32febd inner_conv: take sqrtlaw.py from beside the factor's script
    d56fd98af inner_conv: read K from the held shapes next to a solution
    62bcbc725 inner_conv: mark the row of each shape and give it an error
    4d42639d0 inner_conv: keep the fits of K in one table, read omega 24
    8d2a140de inner_conv: fit the form of the second order in omega
    d26f5c1e8 notes: write up the far part's factor from held solves
    b62fa9589 inner_conv: add the held shapes at omega 9.996 to 12
    b9d99508c inner_conv: leave out held readings from wrong roots
    e6bd4bddd notes: add the periods and the wrong roots to the far part's note
    c838e0a77 notes: rewrap the far part's note and drop a dead link
    3077caa0e notes: say that M 21 is too few at omega 12 above 0.83
    1dd43543c inner_conv: add the held shapes at omega 11.44 and 12 to 0.87
    f67788583 inner_conv: add the held shapes at omega 12 to 0.85
    aeb2feb9f notes: rewrap a paragraph of the far part's note
    7b1b03e87 inner_conv: add the held shapes at omega 11.44 and 12 to 0.88
    e094504f2 inner_conv: require two J for a value above alpha^2 0.875
    f51a89fee inner_conv: add the held states at omega 11.44 and 12 to 0.91

## Commands

From `solver/inner_conv`, `--md=D:/choptuik-lowd28/venv/Lib/site-packages`.

| command | exit | decisive line |
|---|---|---|
| `tailfac.py check` | 0 | planted, near part, family, agree: PASS |
| `check --mutate=alpha`, `near`, `family`, `agree`, `onej` | 1 each | the matching check fails |
| `tailfac.py series` | 1 | free rho off by 0.167 at omega 28, bar 0.15; the other seven pass |
| `series --mutate=alpha` | 1 | all eight omega over the bar |
| `tailfac.py form` | 1 | blind miss 0.70 (omega 28), bar 0.3 |
| `form --mutate=conj` | 1 | FAIL |
| `tailfac.py nearfit 7.962646 0.9079` | 0 | far part ln -4.11 to -4.13, K at -0.250 turns |
| `tailfac.py nearfit 5.8409 0.8705 --from-shape=0.8,0.82,0.84` | 0 | far part ln -3.73 to -3.75, K at -0.233 turns |
| `nearfit 7.962646 0.9079 --mutate=none` | 1 | misfit 0.41 |
| `tailfac.py balance` | 0 | the table above; a measurement, not a check |
| `balance --mutate=label` | 0 | periods move by 0.7% to 2.8% |
| `out-tailfac/walk.py --selftest`, with `--mutate=loose` | 0, 1 | wrong state refused True, False |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py` | 0 | |
| `make_doc_index.py check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py` | 0 | |

## Not done

- omega 11.44 and 12 above 0.87: states on the curve reach 0.91 (M 29), but the readings are short or differ between J
  by over 0.1, so there is no value. The table's row at omega 12, 0.87 (spread 0.16) should not be used.
- omega 12.4 to 13 and 13.588 at high shapes: no good state.
- omega 15.45: not run.
- omega 9.996 at 0.91: J 340 and J 360 differ by 1.1 in ln; cause not found. M 29 not tried there.
- Why the tangent reading's angle differs at solution 20.
- `walk.py` and the run wrappers are not in the repository; they are in the raw folder under `scripts/`.

## Forecasts

In `forecast.md`. Missed: omega 9.996 at 0.87 by +0.33 in ln; the first periods run (spline in alpha^2); M 21 passing
omega 12 at 0.83. Met: omega 12 at 0.83 (-2.784 against -2.78) and 0.85 (-2.980 against -2.93 +- 0.08).

A value above alpha^2 0.875 needs two J since e094504f2. Before it, omega 11.44 at 0.88 stood on one J over 1.26 periods
and moved solutions 45 and 60 to +0.12% and -0.09% (`data/tailfac_balance.csv` at 7b1b03e87).

## Notes on how it was run

- multidouble came from `D:/choptuik-lowd28/venv` (read only), not the commit `hp/pyproject.toml` pins.
- The task named both `out-tailfac` and `out-flowcheck` for output; everything is in `out-tailfac`.
- An earlier message quoted solution 8's tangent reading as (-3.77, +0.13). `notes/ARMS_APART.md` on main gives ln
  -3.685
  and 0.0232 turns (+0.146 radians).
- Raw: `I1326-tailfac-win2/` in choptuik-large-d-raw2. choptuik-large-d-raw3 is cloned for later folders.

## relations.csv

- **R262** (confirms at held solves): rho_2 from held solves at omega 5.8 to 24 turns 0.568 radians per unit of omega
  when free, against 0.5525 for the five-wave resonance; its size is near 0.25 omega^1.5 within 21% up to 20.
- **R263** (confirms): the held readings alone give ln|K| = 3.26 at omega 5.841 and 4.23 at 7.963, at -0.233 and -0.250
  turns.
- **R265** (check its input): omega 9.996 at 0.91 as first tabled was wrong. With it removed, the table and a formula
  for
  K give periods of solutions 10 to 60 within 0.25%.
- New: *Structure of the problem* | far part over F0 | shape | "It moves by less than 0.04 in ln over the top shapes." |
  property | numerical evidence | D = inf, omega 9.996 and 11.44, alpha^2 0.8 to 0.9 | 5.84 and 7.96 still move by
  several hundredths.
- New: *Structure of the problem* | harmonics needed by a held solve | omega and shape | "M 21 is too few at large
  omega and shape." | condition | numerical evidence | D = inf, omega 12, alpha^2 0.83 | M 29 is on the curve of the
  other omega; not tested against M 37.

## Proposed findings row

*numerical evidence*: held solves at fixed omega and shape give the tail's factor with no number from a solution; with
it
the balance gives the periods of solutions 10 to 60 within 0.25% (0.7 to 6% with the factor 1). At omega 11.4 and above
long steps land on other roots, and at omega 12, alpha^2 0.83, 21 harmonics are too few.

## Proposed issue comment

The tail's factor can be read from one solve held at a given omega and shape, away from any solution. With it the size
and phase conditions give these periods, against the stored ones:

| solution | 10 | 15 | 24 | 33 | 45 | 60 |
|---|---|---|---|---|---|---|
| with the factor, % | +0.25 | +0.22 | +0.13 | +0.08 | +0.08 | -0.07 |
| with factor 1, % | +6.3 | +4.2 | +2.5 | +1.7 | +1.1 | +0.7 |

Details and limits are in `notes/TAILFAC.md` on `wip/i1326-tailfac`.
