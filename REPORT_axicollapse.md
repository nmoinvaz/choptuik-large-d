# #1335, axisymmetric collapse: the large-distortion results are withdrawn

## Verdict

The stop at 2m/r called dispersing runs black holes. Of the 14 closest "black hole" runs of section 7 of
notes/AXI_COLLAPSE.md, 5 disperse when run on and 9 fail numerically; none collapses. The rule written to replace the
stop failed on runs it had not been shaped on, so no new p\*, radius or τ exists. The prolate hole at D = 3.8 is not
one: it disperses (γ at most 3.1).

What stands: round data at D = 4 (93 runs keep their side), and the growth of small l = 2 distortions at D = 3.9 and
3.8, which the closest dispersing run gives alone.

## Commits (branch wip/i1335-axi2)

| commit | title |
| --- | --- |
| a399ee2b0 | matter: read black holes of the axisymmetric runs from gam |
| 19c28ebaf | matter: read the decades on a run's final climb of gam (the frozen rule) |
| 231686357 | matter: refit the distortion's rates from the dispersing run alone |
| a797c88cc | matter: withdraw the large-distortion results of the axisymmetric runs |

The last commit of the branch adds this report and is to be dropped.

## Commands and exit codes

From solver/matter. BIN is the program built from the branch; WORK holds run histories.

| command | exit | decisive line |
| --- | --- | --- |
| `axi_horizon.py check` | 0 | identity and planted histories pass |
| `axi_horizon.py check --mutate=area`, `slow`, `first` | 1, 1, 1 | each fails |
| `axi_horizon.py known` on axi_round_bisect.csv | 0 | all 93 runs on the side that 2 m / r gives them |
| the same, `--mutate=gam3`, `low`, `first` | 1, 1, 1 | 42, 51, 7 of 93 runs change side |
| `axi_horizon.py known` on the D = 3.9, ε² = 0.01 bisection, 12 finished | 1 | **FAIL 1 of 12 runs change side** |
| `axi_horizon.py ends` on axi_growth_bisect.csv | 0 | 5 dispersed, 9 undecided of 14 |
| `axi_horizon.py ends` on the three D = 4 bisections | 0 | 3 undecided of 3 |
| `axi_rates.py below`, D = 3.9 and 3.8 | 0, 0 | κ 0.049 to 0.053 and 0.126 to 0.129 |
| `axi_rates.py below`, D = 4 | 1 | **f₂ misses its κ mark of ±0.005 by 0.001**; ψ₂ passes |
| the same, `--mutate=delta`, `sign` (each D) | 1, 1 | fail |
| `axi_tests.py BIN --check` | 0 | all tests passed |
| `cargo test --release`, `cargo fmt --check` | 0, 0 | 2 passed |
| wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py | 0, 0, 0 | |
| make_doc_index.py check, check_csv_makers.py, proof/check_la_sites.py | 0, 0, 0 | |

## The two forms of the rule

| form | tested on | result |
| --- | --- | --- |
| decades read at the first crossings | 93 round D = 4 runs | fails, 7 undecided |
| read at the last crossings | the same 93 runs, which shaped it | 93 of 93; not a test |
| the same, frozen at 19c28ebaf | ε² = 0.01, D = 3.9 | **fails**, 1 of 12 |

At p = 0.26 the run is undecided after 2×10⁶ steps at γ = 9.7, where 2m/r says black hole. A round run at the same D
and p reaches γ = 16 in 11,632 steps.

## The 14 runs

The table with old p\*, radius, τ and outcome is in section 8 of the note; the runs are in
solver/matter/data/axi_horizon_ends.csv.

## What in F1337 falls

- Falls: "Prolate data at D = 3.8 leave a black hole of radius 0.033; why is open." The run disperses.
- Falls: "Large distortions were followed only while below a fifth of the round part." Those runs were not at a
  threshold that was found.
- Stands: the decay at D = 4 and the growth at D = 3.9 and 3.8 at the linear rate.

## Wrong in the notes

- Section 7 and F1337 call 0.033 the radius of that hole. In axi_growth_runs.csv 0.0328 is `mass_above`; `r_above` is
  0.0337.
- Section 5's thresholds at ε² = 0.1, 0.5 and 0.75, and their agreement with paper II, rest on the stop at 2m/r ≥ 0.85.
  The note now says so. Run on, none of the three closest is decided.

## Not done

- Steps 2 and 3 of the task (oblate resolution check, ε² = 1.5 and 3), stopped on your order.
- 44 of the 56 runs of the frozen test at D = 3.9, and all 54 at D = 3.8.
- A step that allows for the outgoing rays was tried on one stalled run. It changed nothing (γ 9.6, f₂ 1.6 both ways)
  and is not on the branch.
- No new bisections.

## Proposed findings row (numerical evidence)

> Correction to F1337, numerical evidence: 2m/r is no black-hole test out of round. Of the 14 closest large-distortion
> 'black holes', 5 disperse when run on and 9 fail; the prolate D 3.8 hole is one that disperses. No apparent horizon
> lies on a cone (checked symbolically). Those thresholds are withdrawn; the small-distortion rates stand, refit from
> the dispersing run alone.

## Proposed issue comment

> The large-distortion results of the axisymmetric program are withdrawn.
>
> A surface on a null cone has outgoing expansion n e^(−γ)/r > 0, so no apparent horizon lies on a cone. The stop at
> 2m/r ≥ 0.85 to 0.999 is not a black-hole test out of round: of the 14 closest "black hole" runs, 5 disperse when run
> on and 9 fail numerically. A rule read from γ passed on the round runs that shaped it and failed on unseen runs.
>
> | case | status |
> | --- | --- |
> | round data, D = 4 | stands |
> | small l = 2 distortion, D = 4, 3.9, 3.8 | decays or grows at the linear rate; read below threshold |
> | thresholds at ε² = 0.1, 0.5, 0.75, D = 4 | rest on 2m/r; unconfirmed |
> | large distortions, D = 3.8 to 4 (14 bisections) | withdrawn |
>
> Missing: a time step that allows for every ray, more resolution in angle near a forming horizon, and a radial
> coordinate other than the areal radius.

## Raw

choptuik-large-d-raw2, folder I1335-axi2-win2, commit 74fdaf53.
