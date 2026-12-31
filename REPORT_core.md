# What fixes the core of the higher echoing solutions (#1326)

## Verdict

```text
stage 1  is the core steady?                 NO     F varies 18-70 % over the middle half of a rest
         is it steady at each moment?        NEARLY self-similar collapse at F(T), miss falls about as 1/h
stage 2  do those equations select kappa?    NO     every kappa > 1 runs into the static solution
stage 3  where does a rest end?              NOT SOLVED
stage 4  period, solution 5 at D 4           NOT SOLVED, no forecast made
stage 5  does the core end the light rings?  NO     it keeps a pair at D 4.6, where the states have none
```

The core is not a steady state. Near the center the fields follow the regular self-similar solution with the center's
rate of the moment, with nothing fitted. Those equations allow any rate above 1, so neither they nor the static patch
fixes the period. All of this is numerical evidence, except the ODEs, their first integral, the static point and the
uniform collapse, which are checked symbolically.

One regularity is left for a law of F. At the same ln T before a reversal successive solutions differ by 1.7-6.3 % in
F. After a reversal they differ by 3.3-22 %.

## Commits (branch wip/i1326-core)

```text
d369b2a96  rt: compare the echoing solutions' core with self-similar collapse
82bd5e568  rt: draw the core against self-similar collapse
762d16e84  rt: keep the core tables in a fixed order
0784c2b24  rt: note that the echoing core is not steady but nearly so
d88c01469  rt: compare light's turns with what the core alone gives
955c43581  rt: compare the two ends of a rest across echoing solutions
2822ffc74  rt: name the folder with the core runs' logs
```

A last commit adds this file as REPORT_core.md.

Files: notes/REVERSAL_CORE.md, solver/newmath/reversal_core.{py,csv,svg}. SOFTWARE.md and notes/README.md changed by
`make_doc_index.py write`. SOFTWARE.md conflicts with origin/main (cc3a93ef0); rerun `make_doc_index.py write` after
resolving. Nothing was merged or rebased.

Raw: folder I1326-core-mm5 of choptuik-large-d-raw2, da9b261e.

## Commands (at 955c43581, states extracted by the note's commands)

`python3 solver/newmath/reversal_core.py ...`

| Command | Exit | Decisive line |
|---|---|---|
| exact | 0 | uniform collapse, s = sqrt(n + 1): remainders [0, 0, 0] |
| ends | 0 | every rate above 1 ends on the static solution, every rate below 1 on the similarity cone away from it |
| planted | 0 | the three planted cores are told apart at 0.008 |
| rate DIR | 0 | no state holds F within 5% over the middle half of a half echo |
| core DIR | 0 | the core's miss at the center's rate of the moment falls as 1 / (half echo) |
| turns DIR | 0 | static limit holds, and the core's turns meet the solved ones at the center |
| sides | 0 | successive solutions agree better before a reversal than after it |
| plot --check | 0 | reversal_core.svg matches the CSV |

The CSV is byte for byte the same after the rerun.

| Planted fault | Exit |
|---|---|
| exact --mutate=sqrtn (the control s = sqrt(n)) | 1 |
| exact --mutate=sign | 1 |
| ends --mutate=sign | 1 |
| planted --mutate=frozen | 1 |
| rate --mutate=sqrtn, period, level | 1, 1, 1 |
| core --mutate=rate | 1 |
| turns --mutate=period, angle | 1, 1 |
| sides --mutate=swap | 1 |

| Repository check | Exit |
|---|---|
| wrap_prose.py --since origin/main | 0 |
| proof_status_lint.py | 0 |
| check_links.py | 0 |
| make_doc_index.py check | 0 |
| check_csv_makers.py | 0 |
| solver/proof/check_la_sites.py | 0 |

## Not done

- Stages 3 and 4: where a rest ends, the law for F within a rest, the map from one rest to the next, Delta, and
  solution 5 at D 4.
- No kappa(D) for long rests. The least F still falls at solution 4.
- One guess for F with no fitted number was tried: F = coth of the angle swept on an orbit about O. It fails at D 4 and
  below (raw orbit_guess.log). It is not in the note.
- Stage 5 compares turns only. The closed rays of the core were not computed.
- No forecast was written before the stage 5 runs.
- The bar of `core` was set after the numbers were seen. The one written before, a miss of at most 0.06, is missed by
  solution 3 at D 3.5 (0.0603).

## Forecasts

| # | Forecast | Score |
|---|---|---|
| 1 | no steady core; F varies more than 2x within a rest | partly wrong: not steady, but 1.18-1.70 over the middle half |
| 2 | miss within 0.06; one rate misses over 3x more | partly wrong: 10 of 11 states; 1.05-2.5x from solution 3 on |
| 3 | planted cores told apart | right |
| 4 | uniform collapse is exact, fails with sqrt(n) | right |
| 5 | the ODE selects no kappa | right |

## Where the task text and the data differ

The task says the center's rate in mid-rest is level for every solution. The values it quotes are the `midwait` table of
notes/REVERSAL_FORMULA.md section 6, divided by s, for the highest solution at each D. That rate depends on the solution:
1.66, 1.52, 1.46 for solutions 2, 3, 4 at D 4. It also moves within a rest. The note's own "level" is against the length
of the wait, and it does not say the core is steady. Nothing in the note was changed.

## Proposed findings row

The core of the higher echoing solutions is not steady: the center's rate varies 18-70% over the middle half of a rest.
Near the center the fields follow the regular self-similar solution with the rate of the moment (miss about 1/h). Those
equations select no rate, so they do not fix the period (numerical evidence, #1326).

## Proposed issue comment

> What fixes the core: not solved. The core is not a steady state. Near the center the fields follow the regular
> self-similar solution with the center's rate at that moment, to 0.014-0.06 rms in q, with nothing fitted. Those
> equations allow every rate above 1, so they fix neither the rate nor the period. No formula for Δ and no forecast for
> solution 5. The core alone also does not end the light rings. One lead: the end of a rest nearly repeats from one
> solution to the next, and its start does not. notes/REVERSAL_CORE.md.
