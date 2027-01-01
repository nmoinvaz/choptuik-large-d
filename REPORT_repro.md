**Solutions 2 and 3 can be solved again from solution_harmonics.csv alone, with the outside solver. Solution 4 was not
reproduced.** The failure on 4 is the solver's: its float64 Jacobian is too coarse there. Nothing in the data file was
found wrong.

```
 solution_harmonics.csv                 outside solver (multiple shooting, null slices)
 center, cone, radius, period
        |                                        ^
        |  restart_harmonics.py builds a start   |  Newton
        +----------------------------------------+
           cone: two periodic ODEs, Taylor series    1. leave out weak directions (SVD), in stages
           inside: march from the center             2. full steps, residual in double-double

 solution 2   reproduced   all 10 printed decimals (N 200)   (float64 alone: 6e-9)
 solution 3   reproduced   all 10 printed decimals (N 256)   (needs double-double)
 solution 4   NOT reproduced: no Newton run on the full equations converged
```

## Periods

| solution | grid N | start | period found | minus the file's | residual |
|---|---|---|---|---|---|
| 2 | 104 | data | 7.696309350318 | +8.3e-7 | 3.2e-12, float64 |
| 2 | 128 | data | 7.696308517993 | -4.5e-9 | 2.2e-12, float64 |
| 2 | 152 | data | 7.696308520934 | -1.6e-9 | 3.1e-13, float64 |
| 2 | 152 | the N 152 state | 7.696308522524 | +9.9e-12 | 3.5e-27, dd |
| 2 | 176 | data | 7.696308527941 | +5.4e-9 | 1.2e-12, float64 |
| 2 | 176 | the N 176 state | 7.696308522516 | +1.5e-12 | 1.1e-24, dd |
| 2 | 200 | data | 7.696308516468 | -6.1e-9 | 1.2e-12, float64 |
| 2 | 200 | the N 200 state | 7.696308522515 | +5.3e-13 | 1.1e-24, dd |
| 3 | 128 | data, staged | 11.323079335104 | -1.9e-3 | 1.6e-16, dd |
| 3 | 152 | data | 11.324738389435 | -2.3e-4 | 3.3e-14, dd |
| 3 | 152 | data, period x 1.001 | 11.324738389433 | -2.3e-4 | 3.4e-14, dd |
| 3 | 152 | data, period x 0.999 | 11.324738389435 | -2.3e-4 | 2.3e-14, dd |
| 3 | 176 | data, staged | 11.324970137674 | -2.2e-6 | 7.7e-15, dd |
| 3 | 200 | data | 11.324972364649 | +1.9e-8 | 1.7e-12, dd |
| 3 | 224 | data | 11.324972345080 | -3.6e-10 | 5.9e-16, dd |
| 3 | 224 | data, period x 1.001 | 11.324972345080 | -3.6e-10 | 1.1e-12, dd |
| 3 | 224 | data, period x 0.999, staged | 11.324972345080 | -3.6e-10 | 5.9e-16, dd |
| 3 | 256 | the N 224 state | 11.324972345436 | -6.7e-12 | 1.2e-22, dd |

"Minus the file's" is the error of that grid, not an error bar. "Staged" leaves the weak directions out of the first
steps. The last steps are full. Runs that did not converge are in restart_periods.csv with converged = no.

Solution 4, stopped states. **None of these is a solution**: the directions left out keep the start's values, the file's
period among them.

| N | directions left out below | period | minus the file's 15.0115190519 | residual |
|---|---|---|---|---|
| 192 | 1e-6 | 15.011519064860 | +1.3e-8 | 3.5e-10, float64 |
| 192 | 1e-9, dd | 15.011508249084 | -1.1e-5 | 4.0e-11 |
| 256 | 1e-8 | 15.011519280395 | +2.3e-7 | 9.5e-10, float64 |
| 288 | 1e-8 | 15.011519876224 | +8.2e-7 | 1.6e-11, float64 |

Full steps from these do not converge. On N 192 they walked to 15.0098 with residual 2e-3. On N 256 with --refine=24 the
first step was cut to 1/128 and left residual 2.7e-4.

Why (scratch check, log in the raw folder): at N 256 the float64 Jacobian has singular values from 1.2e3 down to
7.5e-14, 14 of them below 1e-10. Against double-double differences it is off by 6e-11 to 5e-10 on the five directions
tested. A full double-double Jacobian would settle it. I estimate 13 to 28 hours per Jacobian at 6 processes, from 68 to
147 s per residual.

## Growing rates

ln|mu|/T from the same solver, float64 tangent flow. The rate 1 is the gauge mode.

| solution | rates |
|---|---|
| 2, N 152 | 2.87742 1.76137 1.11295 1.00000 0.33899 |
| 3, N 256 | 3.09253 2.19063 1.67934 1.12753 1.00000 0.71262 0.23232 |
| 4 | none: no converged state |

## The file's functions against the solved states

Largest difference at 8 times, one common time shift fitted (restart_functions.csv).

| solution | N | field at the center | cone radius, relative | the file's own estimate (center, radius) |
|---|---|---|---|---|
| 2 | 152 | 4.0e-9 | 3.4e-10 | 7e-10, 3e-11 |
| 2 | 176 | 8.5e-11 | 2.2e-11 | 7e-10, 3e-11 |
| 2 | 200 | 4.3e-11 | 7.2e-12 | 7e-10, 3e-11 |
| 3 | 224 | 1.9e-9 | 7.0e-10 | 2e-9, 6e-11 |
| 3 | 256 | 3.7e-10 | 7.2e-11 | 2e-9, 6e-11 |

On the finest grids the differences are at or below the file's own estimates (solution 3's radius is about at it). The
solution 2 rows come from the double-double states. Nothing in the file disagrees with this second program.

## What a stranger meets

The published copy (paper/family/anc) has the same data rows as the copy I was given.

1. **No inside.** The file gives the center and the cone only. A solver needs the inside to start.
2. **One equation is missing.** README.txt gives the equation for mu on the cone, not the one for the field's outgoing
   derivative there. I derived it and took a Taylor series past the cone. Both are in the script's docstring.
3. **The obvious start is ill-posed.** A march inward from the center misses the cone field by 1.2e-4 to 2.8e-4 (data
   mode, solutions 1 to 4).
4. **A good start is not enough.** On solution 3 plain damped Newton failed at N 128 (11.2312) and N 176 (11.3250366,
   residual 2e-5) with the script's defaults. The staged steps reach the grid's own root. An earlier version of the
   script did reach it without them at N 128, so plain Newton is unreliable rather than impossible.
5. **float64 is short for solution 2 as well.** The period moves only 1e7 per unit of residual, so "times 1e-14" gives
   1e-7 and passes the 1e-6 rule. Yet the float64 periods on N 128 to 200 scatter by 1e-8, and in double-double N 152 to
   200 agree to 1e-11. That rule is too lax.
6. **float64 does not fix solution 3's period.** It moves 4e9 to 6e10 per unit of residual. Float64 Newton stalls 8e-6
   to 4e-5 from the double-double result (N 152 to 224).
7. **N 200 or more for solution 3** (error 2e-8 at N 200, 2e-6 at N 176). README.txt could say what resolution the
   quoted digits need.
8. **The outside solver is in no repository.** The script needs --solver=DIR with its files. The check cannot be rerun
   from the repository alone.
9. example.py does not check that center belongs to cone and radius (README.txt says so). `restart_harmonics.py data K`
   does, and passes.

## Controls

Final script (logs in run/final2).

| command (after `restart_harmonics.py`) | exit | decisive line |
|---|---|---|
| data 1, 2, 3, 4 | 0 | the march from the center values alone meets the radius and the field of the cone |
| data 2 --mutate=sign | 1 | cone radius off by 4.72e-1 |
| data 3 --mutate=swap | 0 | by design: the file of solution 2 agrees with itself |
| solve 2 --N=104 --mutate=sign | 1 | the integration of a segment blows up |
| solve 3 --N=104 --mutate=swap | 1 | FAIL solution 3 against the file's period (finds solution 2) |
| solve 3 --N=152 --residual=dd --start=(N 152 state) --mutate=exp | 1 | the double-double residual is not the solver's |
| compare 3 --start=(N 256 state) --mutate=sign | 1 | field at the center off by 9.49e-1 |
| compare 2 (N 128 to 200), compare 3 (N 200, 224, 256) | 0 | within 1e-6 |
| compare 3 (N 152) | 1 | expected: grid too coarse |

## Commands

Run from the repository's root as `restart_harmonics.py`, each with --solver=DIR. The decisive line of a solve is `ok`
or `FAIL solution K against the file's period`.

| command | exit | why |
|---|---|---|
| solve 2 --N=128, 152, 176, 200 | 0 | period within 1e-7 |
| solve 2 --N=152, 176, 200 --residual=dd --start=(its float64 state) | 0 | period within 1e-7 |
| solve 2 --N=104 | 1 | 8.3e-7, grid too coarse |
| solve 3 --N=200; --N=224 with --shift=1, 1.001; 0.999 with --cuts | 0 | period within 1e-7 |
| solve 3 --N=256 --start=(N 224 state) --residual=dd | 0 | period within 1e-7 |
| solve 3 --N=128, 152, 176 | 1 | grid too coarse, or not converged |
| solve 3 --N=224 --shift=0.999 without --cuts | 143 | diverged, stopped by me |
| solve 4 (every run) | 143 | stopped by me, not converged |

The cuts are --cuts=1e-2,1e-4,1e-6,1e-8.

From the root after the last rebase: make_doc_index.py check, wrap_prose.py --since origin/main, proof_status_lint.py,
check_links.py, check_csv_makers.py and solver/proof/check_la_sites.py all exit 0.

## Commits

Branch wip/i1326-repro, on origin/main.

```
ab8c590c2 newmath: restart a solution from its published harmonics alone
c8f1d3ec8 newmath: start past the light cone from the Taylor series at the cone
c499e3058 newmath: refine the restarted solutions with a double-double residual
a2de54b42 newmath: damp restart steps by the natural monotonicity test
02fcd24e0 newmath: end a restart cleanly when a segment blows up
0c3804e72 newmath: cut weak directions in early restart steps
00863354f newmath: stop truncated restart stages at the rounding floor
f9abceba9 newmath: compare restarted states with the published functions
29a2b378a newmath: save the restart state after every accepted step
e95917989 newmath: take the weakest Jacobian columns from double-double
2e1764190 newmath: say that solution 4 has not converged
7fccbe733 newmath: add the coarse grids without staged steps, which fail
6a664115e newmath: take solution 2 to finer grids and into double-double
```

Raw: I1326-repro-m3 in choptuik-large-d-raw2 (logs, states, queue scripts, scored forecasts, digests of the inputs).

## Not done

- Solution 4.
- No grid above N 288 for solution 4, and no full double-double Jacobian.
- The growing rates are float64 only.
- The staged steps were not tried on solution 2, which did not need them.

## Anything wrong in the notes

Nothing found.

## relations.csv

No existing row is confirmed, sharpened or refuted. Proposed new row (no id):

```
topic:     Structure of the problem
thing_a:   conditioning of the period in multiple shooting
thing_b:   solution number k
relation:  From the data on the center and the past cone, the period moves 8e5 to 1e7 per unit of residual for solution 2 and 4e9 to 6e10 for solution 3.
kind:      law
status:    numerical evidence
valid_for: D = 4, solutions 2 and 3, 8 segments, N 104 to 256, one solver
how_well:  largest value of |dDelta| per unit residual from the SVD, per grid (restart_periods.csv)
```

## Proposed findings row (numerical evidence)

Numerical evidence: an outside multiple-shooting solver, started from solution_harmonics.csv alone, reproduces D = 4
solutions 2 (period 7.6963085225, N 152 to 200 within 1e-11) and 3 (11.3249723454, N 200 to 256 within 2e-8), center
field within 4e-10 on the finest grid. Solution 4 was not reproduced: the float64 Jacobian is off by up to 5e-10 where
singular values reach 7.5e-14.

## Proposed issue comment

Solutions 2 and 3 were solved again from solution_harmonics.csv alone with a solver that shares nothing with ours.
Solution 4 was not: that solver's float64 Jacobian is too coarse for it. Nothing in the data was found wrong. A stranger
has to build the inside themselves, and the data notes could give the second equation on the cone and the resolution
needed.

| scenario | outcome |
|---|---|
| solution 2 from the data | all 10 printed decimals in double-double; 6e-9 in float64 |
| solution 3 from the data | period within 6.7e-12 at N 256 |
| solution 3 from its period moved 0.1 % both ways | same root on N 152 and N 224 |
| solution 4 from the data | no converged solution |
| one coefficient's sign turned | rejected |
