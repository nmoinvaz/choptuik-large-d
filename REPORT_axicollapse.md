# Axisymmetric collapse out of round, D = 4, 3.9 and 3.8 (#1335)

## Verdict

1. Below D ≈ 3.97 a small l = 2 distortion grows in near-critical collapse at the linear rate: κ = 0.049 to 0.053 at
   D = 3.9 and 0.126 to 0.131 at D = 3.8, against 0.0503 and 0.1289.
2. At ε² = 0.75 the threshold was followed to τ = 3.6 to 5.4, and there the distortion stays below a fifth of the round
   part, larger by τ = 2.75 the lower D is. Within reach it neither settles to a size, splits into two centers nor runs
   away.
3. Prolate data at D = 3.8 are the exception: the black hole at the threshold does not shrink below radius 0.033, and
   what that is has not been settled.
4. What happens once the distortion is large is not resolved; a second resolution confirms the oblate numbers only up
   to τ ≈ 2 at D = 3.8, and not along the ray at D = 3.9.

## State of the steps

| step | state |
| --- | --- |
| 1 equations for real D | passed |
| 2 Rust program, f64 | passed |
| 3 round data at D = 4 | passed |
| 4 out of round at D = 4 | passed except against paper II's f₂ extrema figure |
| 5 D = 3.9 and 3.8, small data grow | passed |
| 5 threshold and the distortion | answered only below a fifth of the round part; resolution check 5 of 8 |
| 6 verdict | above and at the end of notes/AXI_COLLAPSE.md |

## Commits

Branch wip/i1335-axicollapse, from origin/main. `git log --oneline $(git merge-base origin/main HEAD)..HEAD` lists
them; the last one before this report is a0dc5cc68. Raw data: choptuik-large-d-raw2, folder
I1335-axicollapse-win2, commit 4cfd79cd.

## Commands, exit codes and decisive lines

Run from solver/matter. BIN is the release build of solver/matter/axi_collapse.

| command | exit | decisive line |
| --- | --- | --- |
| `axi_eqs.py check` | 0 | all checks passed |
| `axi_eqs.py check --mutate=ricci` | 1 | FAIL R: (R Xi R)_x = S_R |
| `axi_eqs.py check --mutate=shear` | 1 | FAIL gam: (ln G)_x = S_G |
| `axi_eqs.py check --mutate=source` | 1 | FAIL f: (R Xi f)_x = S_f - (Xi R) f_x |
| `axi_eqs.py check --mutate=round` | 1 | FAIL delta_r = -2 r phi_r^2 |
| `axi_eqs.py check --mutate=warp` | 1 | FAIL: each equation has one radial derivative left to integrate |
| `axi_eqs.py rust BIN` | 0 | all checks passed |
| `axi_eqs.py rust BIN --mutate=shear`, `laplacian`, `twist` | 1 each | FAIL: source of the Rust program |
| `axi_tests.py BIN --check` | 0 | all tests passed |
| `axi_tests.py BIN --mutate=shear`, `laplacian`, `twist` | 1 each | FAIL D 4 manufactured psi |
| `axi_tests.py BIN --mutate=weight` | 1 | FAIL D 3.8 flat wave l=2 and l=4 |
| `axi_tests.py BIN --mutate=seed` | 1 | FAIL D 4 round data stay round |
| `axi_tests.py BIN --mutate=centered`, `nofilter` | 1 each | FAIL D 4 spectral convergence in l |
| `axi_critical.py fit ... --check` | 0 | all checks passed |
| `axi_critical.py fit ... --mutate=extrema`, `=pstar` | 1 each | FAIL |
| `axi_rates.py fit ... --D 4, 3.9, 3.8 --check` | 0 each | stored table |
| `axi_rates.py fit ... --D 3.9 --mutate=sign`, `=delta` (also D = 4, 3.8) | 1 each | FAIL |
| `axi_surface.py`, `--mutate=norm`, `=shift` | 0, 1, 1 | ψ₂ 0.92 to 1.02; f₂ 0.31 to 0.35 |
| `axi_surface.py figure`, `--mutate=curve` | 0, 1 | |
| `axi_thresholds.py table --check`, `--mutate=swap`, `=round` | 0, 1, 1 | stored table |
| `axi_compare.py ...` | 1 | ψ₂ 10 of 10 within 4 %; f₂ 0 of 10 |
| `axi_converge.py none data/axi_converge.csv --stored` | 0 | |
| `axi_converge.py ... --stored --mutate=coarse`, `=cut` | 1 each | FAIL per40; FAIL at p = 0.289138079 |
| `axi_growth.py check data/axi_growth.csv data/axi_growth_runs.csv` | 1 | FAIL 5 of 8 comparisons agree |
| `axi_growth.py check ... --mutate=shift`, `=pstar` | 1 each | FAIL 0 of 8 comparisons agree |
| `axi_growth.py plot data/axi_growth.csv data/axi_growth.svg --check` | 0 | ok stored picture |
| `cargo fmt --check`, `cargo test --release` (in the crate) | 0, 0 | 2 passed |

The `axi_eqs.py rust --mutate` and `axi_critical.py fit` lines are from the runs made when steps 2 and 3 passed. A rerun
of them at the end was stopped for time; `axi_eqs.py check`, its five mutations and `rust BIN` were rerun and agree.

From the root: `wrap_prose.py --since origin/main` 0, `proof_status_lint.py` 0, `check_links.py` 0,
`make_doc_index.py check` 0, `check_csv_makers.py` 0, `solver/proof/check_la_sites.py` 0. None of the new scripts needs
an 80-bit long double.

## Not done

- No apparent horizon finder. The radius is r itself and a black hole is read from the compactness averaged over angle.
  This leaves the prolate D = 3.8 threshold unsettled and cannot show two centers for certain.
- The distortion was never large, so what happens then is open. Echo periods at ε² = 0.75 were still rising (to 3.3)
  when the runs ended.
- D = 4 at ε² = 0.75 has one resolution. The three oblate comparisons that fail are against bisections stopped early
  for time; deeper ones at 80 nodes and at l to 20 would decide them.
- No growth rate was fitted from the large-distortion runs: they are too short.

## Things found wrong

- Paper II's f₂ extrema figure disagrees with that paper's own f₂ surface plot (median ratio 1.69, against 1.005 for
  ψ₂). notes/AXI_COLLAPSE.md section 5 records it.
- `make_doc_index.py write` on Windows writes CRLF into SOFTWARE.md and notes/README.md; I converted them back. Its
  SOFTWARE.md row for solver/matter/ now shows the first script's docstring in place of the earlier one.
- In this work: an outer radius of 8 to 32, 40 nodes per e-folding and a compactness bound of 0.85 each gave wrong
  outcomes for strongly distorted data below D = 4. Those rounds are void and are kept in the raw folder. In progress
  messages I gave the number of even degrees as the highest l: "degrees to 8, 10, 12" meant l to 16, 20, 24.

## Proposed findings row

numerical evidence: at D = 3.9 and 3.8 small l = 2 data grow at the linear rate in near-critical collapse; at ε² = 0.75
the l = 2 part stays under a fifth up to τ 3.6 to 5.4 with no two centers seen; prolate D = 3.8 has a threshold black
hole stuck at r = 0.033, unexplained.

## Proposed issue comment

Axisymmetric collapse program (branch wip/i1335-axicollapse, notes/AXI_COLLAPSE.md). Round data at D = 4 give the
published echo and exponent, and small l = 2 data decay at D = 4 and grow at D = 3.9 and 3.8 at the linear rates. At
ε² = 0.75 the threshold was followed only while the distortion is below a fifth of the round part: it is larger at lower
D, with no settling, splitting or runaway seen. Prolate data at D = 3.8 give a threshold black hole that does not shrink
(radius 0.033), which needs an apparent horizon finder to read. Oblate numbers below D = 4 are not yet converged past
τ ≈ 2.
