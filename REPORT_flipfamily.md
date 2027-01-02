# flipfamily (#1326): does another member of the exact family give the reversal?

## Verdict

No. The guess fails for solution 1. Status: numerical evidence.

The miss is the largest |g − member| over half a period, in percent of the height 2G, with c and a time shift fitted.

| solution 1 at D | miss | best member | first harmonic of the push | tanh, three numbers fitted |
| --: | --: | :-- | --: | --: |
| 4 | 5.5 | c = c* (1 + 8×10⁻⁴) | 1.4 | 1.3 |
| 4.75 (closest of all D) | 4.6 | c = c* (1 + 6×10⁻³) | 2.8 | 1.8 |
| 10 | 12.4 | Kol itself | 2.1 | 1.6 |
| 20 | 26.7 | Kol itself | 1.0 | 1.1 |

- The bars were below 2 % (holds) and below 10 % (near), at D 10 and 20.
- Two numbers from one c: with c taken from solution 1's G, the member's half period is 0.83 (D 10) and 0.54 (D 20)
  of the solution's.
- Solutions 3 to 11 from D 3.5: the second constant takes under 6 % off Kol's own miss.
- Solutions 2 to 6 at D 4 miss 0.79, 0.12, 0.023, 0.007 and 0.001 %.
- Where solutions 2 to 6 lose their rests (D 12, 16, 19, 23, 28) the miss is 6.3, 6.1, 5.9, 6.3 and 7.0 %.
- A member is no whole period. At D 4 it turns back at +G but its curvature does not match the mirror image (+0.047
  against −0.229 at e = 0.3). Above D 4 it passes +G without turning. The forecast said otherwise for D 4.
- So what solution 1's reversal is above D 5.3 stays open. Of the curves tried, the push harmonic and a fitted tanh
  come closest.

## Commits

Branch `wip/i1326-flipfamily`, from origin/main 417d28fd4, pushed.

| commit | what |
| :-- | :-- |
| ab7475c1b | forecast, before any comparison |
| 6c1c083dc | script, table, note |
| dd339e5be | correct the D 4 join |
| 7641c6356 | folder count in SOFTWARE.md |
| b4f62b621 | c against D |

Files: `notes/REVERSAL_FAMILY.md`, `solver/newmath/reversal_family.py`, `solver/newmath/reversal_family.csv`,
`notes/README.md`, `SOFTWARE.md`. Raw: choptuik-large-d-raw3 `I1326-flipfamily-win2`, 4b14de8.

## Commands

`solver/newmath/reversal_family.py` as of 6c1c083dc, unchanged since:

| command | exit | decisive line |
| :-- | --: | :-- |
| `exact` | 0 | 9 ok: Kol's time from −0.9 to 0.9 within 1e-5 at D 4, 10, 39 |
| `exact --mutate=s` | 1 | 8 FAIL |
| `planted` | 0 | e = 0.3 and 1e-4 come back within 1 %, miss below 2e-6 |
| `planted --mutate=s` | 1 | 3 FAIL |
| `planted --mutate=back` | 1 | 3 FAIL |
| `fit --procs=6` | 0 | 222 states, 49 s; the CSV comes back byte for byte |
| `check` | 0 | 8 ok |
| `check --mutate=swap` | 1 | 8 FAIL |

On b4f62b621: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`,
`solver/proof/check_la_sites.py` and `check_csv_makers.py` each exit 0.

## Forecast scores

Met: 5 of 7. Missed:

- Half periods of solutions 2 and 3 at D 4 within 5 % of the member's: they are off 6 and 13 %.
- The e of another D misses at least twice as far: only 26 of 222 states. This control is weak, because the curve
  hardly depends on e in the higher solutions. The controls that do fail are `--mutate=s`, `back` and `swap`.

## Not done

- c > c* not tried: the radius of Eq. (A1) vanishes on the way.
- The search covers e from 1e-24 to 1e8. Beyond 1e8 no member can miss less than 9.3 % for solution 1 (column
  `floor_beyond`). Below 1e-24 rounding hides e.
- Rates come from `solver/cauchy/data/cone_data.csv` and, at D 4, `solver/newmath/cone_waves.csv`. The raw2 and raw
  folders named in the task were not read. Solution 2 has no state within 1 of D 10 or 20.
- One code and one stored set of states. No independent second implementation of the member.
- The ± on a miss is the change between two grids of one state: below 4 parts in 1e6 on 21 pairs. It is not an error
  bound.
- No figure.

## Wrong in notes

Nothing found wrong. origin/main moved during the task. Its new reversal commits do
not touch the note, the script or the table, and Eq. (A1) still holds the family.

## Relations

- R069 confirmed at D 4 by the curve itself, not only the area. Its "above D 8 open": near D 20 Kol's miss falls from
  9.0 % (solution 3) to 3.2 % (solution 7).
- R076 / F1378 extended for solution 1: the first harmonic stays at 0.8 to 3.1 % of 2G from D 3.6 to 200. Below D 3.6
  it rises to 19 %.
- R067, R068: used, unchanged.

## Proposed findings row (numerical evidence)

> No member c != c* of the exact family gives solution 1's reversal: the best misses 12.4 % of the height at D 10 and
> 26.7 % at D 20, where it is Kol's own, and at least 4.6 % at any D from 3.05 to 200. In solutions 3 to 11 from D 3.5
> the second constant takes under 6 % off Kol's miss. Near D 20 that miss falls from 9.0 % (solution 3) to 3.2 %
> (solution 7).

## Proposed issue comment

> The other members of the exact family, c = c* (1 + e), do not give solution 1's reversal above D 5.3. The best member
> at D 10 and 20 is Kol's own and misses 12.4 and 26.7 % of the height. In the higher solutions the second constant
> adds nothing. Numerical evidence on 222 stored states; `notes/REVERSAL_FAMILY.md`.
