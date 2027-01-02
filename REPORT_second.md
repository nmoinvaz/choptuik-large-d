# Report: a second program for the step (#1326)

## Verdict

Both pieces agree with the first program. The passage factor is now derived, not read off numbers:
T(M) = (M - 3/2)/(M + 3/2) Gamma(M) Gamma(M+1)/Gamma(M+1/2)^2, reflected part 1/sin(pi M). The flux of one plane wave is
2 e^(lambda q), within 4e-50 on 55 waves, and proved for one wave on the whole ray. Theta and f agree in count and
value. The step of long rests holds neither f nor Theta; they set only the offset. Nothing is reviewed.

Where it stops: the equation adds the potentials of a chain of reversals (not derived here), and the flux identity is
for one plane wave on the whole ray, not for the flux through one rest of a sum of tails.

## Order of work and one disclosure

- Forecast committed before any factor was computed: ebcdb8766.
- Numbers committed before any file of the first program was opened: eae7b4043.
- I had worked out the Gamma form in my head, from the Darboux structure, before the integration was written and before
  the request to derive it. The integration does not use it.
- I read REST_LENGTH.md sections 1 and 2, all of PERIOD_FROM_ENDS.md (the flux statement was to be in it) and
  PERIOD_CLOSURE.md section headings before the numbers; PERIOD_CLOSURE.md section 3 only after.

## Forecasts and outcomes

| forecast | outcome |
|---|---|
| F1: the step needs neither f nor Theta | held |
| F1: Theta(4) = 2.377 within 1 % | held, 2.37731 |
| F1: f(D 4, F 2) from i = 0 is 0.60 at 0.26 turn, not from i = 1 | held, 0.60224 at 0.26300; i = 1: 0.85096 at 0.07348 |
| F1: all runs under 10 minutes on one core | missed: flux takes 5 minutes, compare 12 to 20 |
| F2: compare 10 to 40 minutes, every number within its bar | held, 11.5 minutes |
| F3: final runs at most 45 minutes, with the exit codes below | time missed (58 minutes), exit codes held |

## Differences from the first program

1. `rest_length.through` is -T (no (-1)^j); `rest_length_review.passes` is +T. `between` compensates.
2. The note's potential has the even Darboux seed, the field equations as reduced here give the odd one. Same T.
3. Theta: `rest_length_review.theta` drops factors above M = 1e6 (2e-6). f: `core_factor` above 1e9 (1e-9).
4. `period_from_ends.tools` splines ln f over 60 rates: off by 4e-7 (D 3.5) to 4e-3 (D 5.5) at F = 3/s.
5. Flux: -2 e^(lambda q) there (normal toward +eta, Psi d phi - phi d Psi), +2 here (the opposite sign).
6. Count of both products: no difference.

## Anything wrong in the notes or the brief

- The brief cites PERIOD_FROM_ENDS.md section 8 for the flux. The note on this branch ends at section 5; the statement
  is in section 1, with -2.
- The brief's k(lambda): the factor does not depend on lambda (confirmed by the sender; written f here).
- PERIOD_CLOSURE.md section 3 says of T: "It is not proved." It can now be derived; change only after review.
- No other error found.

## Changes of bars, said openly

The `step` check first failed at D 5.5 with my own bars (j = 20 against 80; offsets apart by more than 0.05). Cause:
the miss changes sign near j = 10 at D 5.5, so the first pair was not asymptotic; it falls as 1/h^2 further out. The
check now uses j = 80 and 320 with the same ratio bar 0.2, a tighter miss bar (1e-5), and asks the offsets to differ by
more than 100 times the miss in place of the picked 0.05.

## Commits on wip/i1326-second (from origin/wip/i1326-period)

    ebcdb8766 notes: forecast the passage factors before computing them
    eae7b4043 newmath: compute the passage through one reversal by integration
    808b5bd5a newmath: add the closed form, flux constant and comparison
    08b7290e2 docs: index the second program for the passage factor
    1429abbb2 newmath: add the flux and comparison rows to the table
    058c72f6b notes: round two quoted bounds upward
    cac5a3f5e notes: drop the repeated status labels
    94d835f78 notes: rewrap two paragraphs of the second program

Then one commit with REPORT_second.md, to be dropped. Files: solver/newmath/step_second.py and .csv,
notes/STEP_SECOND_PROGRAM.md (80 lines), one line each in notes/README.md and SOFTWARE.md from make_doc_index.py.
Raw: choptuik-large-d-raw3, I1326-second-desktop-pc, b571285.

## Commands and exit codes

Run from the repository's root with C:/Users/nathan/Source/out-second/venv (a venv of my own at the versions of
requirements.txt: the assigned venv has no sympy or python-flint, and I did not modify it; numpy there is 2.6.0, not
the pinned 2.5.4). The script was not changed between these runs and 94d835f78.

| step_second.py ... | exit | decisive line |
|---|---|---|
| derive | 0 | Psi'' = (K^2 + 2 - n/4 + 2/sinh^2 - 3/(4 cosh^2)) Psi, any n and K |
| passage | 0 | D 4: one exponential on both sides for the tail, T = 1.05e-51 |
| closed | 0 | 30 factors and ten products agree with the closed form, about 1e-30 |
| flux | 0 | 55 fluxes, largest difference from 2: 3.08e-50 |
| step | 0 | D 5.5: step 1.1375805, solved steps within 4.1e-6, 0.085 of the miss left at 4 times h |
| compare | 0 | every number of the first program within its bar |
| write | 0 | wrote 173 rows to step_second.csv |
| check | 0 | 173 rows recomputed, largest difference 0.0 |
| derive --mutate=mass, =line | 1, 1 | the Psi equation fails |
| passage --mutate=mass | 1 | D 4: T = 0.0828 for the tail |
| passage --mutate=line | 1 | the background's tail leaves the line wrong by 0.373 |
| closed --mutate=mass | 1 | D 5.5 f from the closed form: difference 0.0838 |
| closed --mutate=line | 1 | the closed solution does not obey the equation |
| flux --mutate=mass, =line | 1, 1 | largest difference from 2: 85.6, 0.363 |
| step --mutate=mass | 1 | D 5.5: step 1.27896 against 1.1376, the miss does not fall |
| compare --mutate=mass | 1 | D 5.5 alpha differs by 0.089 |
| check --mutate=mass, =line | 1, 1 | 59 and 6 failed checks |

## Repository checks

wrap_prose.py --since origin/main 0, proof_status_lint.py 0, check_links.py 0, make_doc_index.py check 0,
solver/proof/check_la_sites.py 0, check_csv_makers.py 0. make_doc_index.py write rewrites both index files with CRLF on
this machine; they were put back to LF, with the two real lines kept.

## Not done

- No review. No relations.csv edit. The reflected part is checked at three M, not at every table entry. check_numbers.py not run (no quoted number of the README or papers changed).
- The chain of reversals (adding potentials) and the flux through one rest are not derived.
- The value 2 of the flux is proved for one wave; the assumption that the condition may use it is the first program's.

## relations.csv

- R276 confirmed and sharpened. New wording for thing_a/relation: "... with its size in closed form, each passage a
  ratio of Gamma functions derived from the linearized field equations ..."
- New rows (no id): columns topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, graph,
  source, asked.
  1. Reversals and rests | passage of a small wave through one exact reversal | Gamma functions | T(M) = (M - 3/2)/
     (M + 3/2) Gamma(M) Gamma(M+1)/Gamma(M+1/2)^2, reflected part 1/sin(pi M) | equality | proved (by hand, not
     reviewed) | every D > 3, M not a pole | 30 integrated factors within 6e-30 | | | notes/STEP_SECOND_PROGRAM.md | yes
  2. Reversals and rests | linear wave through one exact reversal | test field with potential 1/(4 cosh^2) | One Darboux
     step apart, so the two pass the same up to (M - 3/2)/(M + 3/2) | equality | checked symbolically | any D | exact |
     | | notes/STEP_SECOND_PROGRAM.md | no
  3. Echoing period | step of long rests | passage factors through the later reversals | The step holds none of them;
     they set the offset | law | proved (by hand, given the condition of PERIOD_FROM_ENDS.md) | D < 5.765 | solved at h
     360 to 710 within 5e-6 of the formula | | | notes/STEP_SECOND_PROGRAM.md | yes

## Proposed findings row (status: numerical evidence)

The passage of a small wave through one exact reversal is (M-3/2)/(M+3/2) G(M)G(M+1)/G(M+1/2)^2, derived from the
field equations and integrated to 30 digits; a second program agrees with the first on the products Theta and f at
D 3.5 to 5.5, and the step of long rests needs neither.

## Proposed issue comment

A second program, written without reading the first, agrees with it on the two numbers under the step formula.

- The linear equation through one exact reversal follows from the field equations; its passage factor is a ratio of
  Gamma functions, derived by hand and equal to direct integration to 30 digits. Until now it was read off numbers.
- One plane wave has flux 2 e^(lambda q), on 55 waves and by a short argument.
- The step of long rests needs neither passage product. They set only where the ladder starts.
- Every difference with the first program is a truncation, a spline or a sign convention.

Not reviewed. Note: notes/STEP_SECOND_PROGRAM.md on wip/i1326-second.
