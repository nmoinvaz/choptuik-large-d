# REPORT #1335 size term (dh170), 2026-12-30

**Verdict.** The cubic term c is not computed: the l = 2 collocation rate converges too slowly in the node count to carry
orders 2 and 3, so step 4 was not run. The residual jets to order 3 are built and pass four exact tests with a control each
(*numerical evidence*); the tests are the result (stop rule of step 2: the translation test at orders 2 and 3 and a
converging l = 2 solver were not reached).

Branch `wip/i1335-sizeterm`, tip `d9c83d1c9`. Raw: `I1335-sizeterm-dh170/` of choptuik-large-d-raw2, commit 2ad9f9a2 (README fix after it).

## Commits
| hash | subject |
|---|---|
| ec36e3d37 | newmath: add size_term geometry residual and jets |
| 635490d81 | newmath: add perturbed-metric jets and projections to size_term |
| 6f9566956 | newmath: add collocation operator for the l >= 2 mode to size_term |
| 0476fb332 | newmath: add exact-family tests of the residual jets to size_term |
| 37cf48e6b | newmath: add rate and eig commands to size_term |
| d9c83d1c9 | notes: add SIZE_TERM, the residual jets and what blocks the cubic term |

## Commands (from the worktree, venv-1326s5 python)
| command | exit | decisive line |
|---|---|---|
| `size_term.py check` | 0 | PASS Tangherlini 3.2e-15; PASS first order vs cone_match 8.9e-15; PASS pull-back orders 1 to 3; PASS time shift l = 0 |
| `size_term.py check --mutate=q` | 1 | FAIL shifted Tangherlini max residual 6.7e-01 |
| `size_term.py check --mutate=coupling` | 1 | FAIL first order, max entry difference 1.8 |
| `size_term.py check --mutate=quad` | 1 | FAIL pull-back, order 2 at x = 0.2: 1.1e+02 |
| `size_term.py check --mutate=drop2` | 1 | FAIL time shift, order 2 at x = 0.2: 4.9e+02 |
| `size_term.py rate 2 J` / `eig 2 J N b MU0` | 0 | table in notes/SIZE_TERM.md section 3 (r3/rates.log) |
| wrap_prose.py --since origin/main; proof_status_lint.py; check_links.py; check_csv_makers.py; solver/proof/check_la_sites.py | 0 | each |
| make_doc_index.py check (after `write`) | 0 | check: pass (before write: exit 1, stale index) |

Not run as specified: control 2 (A normalization x2 gives c x4) and control 3 (wrong-lambda left null vector) need c.
`forecast.md` was written (13:25 UTC) but not scored: c > 0, size of the one-curve 8.5 within a factor 3 to 30.

## What is not done
- Orders 2 and 3 solves, the l = 0 sector with the period change, the left null vector, c at D 4, 3.99, 3.97, 3.95, 3.90.
- Exact translation at orders 2 and 3 in Regge-Wheeler gauge (needs the nonlinear gauge completion).
- Threshold size, period change against |A|^2, the picture with its plot script, size_term*.csv: all need c.
- Collocation: at J = 6 it tends to cone_match's rate at the same J (7.038e-3 + 0.53842i at N = 96 against 7.099e-3 +
  0.53922i); at J = 12 it is at -0.0446 + 0.5271i for N = 40 against -0.01707 + 0.53750i. Algebraic in N.
  Next try: cone_match's matching with inhomogeneous terms.

## Outside the task's file list
`notes/README.md` and `SOFTWARE.md` changed by `make_doc_index.py write` (index lines for SIZE_TERM.md). No other note edited.
Nothing wrong found in the notes. Background states: at M = 96 the stored state's own residual is about 3.7e-8 (tt, x = 0.45);
M = 128 is 8e-10.

## Proposed findings row (<= 400 characters)
#1335 size term: residual jets to order 3 pass 4 exact tests with controls (*numerical evidence*); c NOT computed, global Chebyshev collocation of the l = 2 rate converges only algebraically in N (J = 12, N = 40 off by 0.03) because of the near-polynomial second light-cone exponent; next a cone-series matching with sources.

## Proposed issue comment
No value of c yet. Built `solver/newmath/size_term.py`: Einstein-scalar residual with jets to order 3 for the axisymmetric metric, passing the shifted-Tangherlini, first-order-against-cone_match, θ-dependent-dilation and time-shift tests (each with a failing control). The collocation solver for the l = 2 mode does not converge fast enough in x to carry orders 2 and 3, so the one-curve c ≈ 8.5 stands. See notes/SIZE_TERM.md on `wip/i1335-sizeterm`.
