# rtshoot

Multiple shooting in ξ for the Reiterer–Trubowitz equations. The equations, the checks and the numbers are in
[notes/RT_FORMULATION.md](../../../notes/RT_FORMULATION.md) §17, the cure for large D in
[notes/RT_LARGE_D.md](../../../notes/RT_LARGE_D.md). The command line is documented at the top of `src/main.rs`, and the
staged solve's options above `strong::solve_in` in `src/strong.rs`.

## Build and test

```
cargo build --release              # the binary is target/release/rtshoot
cargo test --locked --features few-sizes     # M 16, 24, 32 and 48 only; the default set builds all sizes
```

A state is a text file (`rtshoot 1`, `D hi lo`, `M`, `nodes`, the parts as hex); `solver/rt/rt_shoot.py` reads, writes
and regrids it. D is the sum of its two parts. `rtshoot` takes `--to=D` and the other numbers on its command line as one
f64, so a decimal D there has a zero second part; only `rt_shoot.py regrid IN OUT --D=3.2` writes a decimal's two parts.

## The staged solve (`--cut`)

`newton STATE OUT --cut=s1,s2,...` solves without the weak directions of the Jacobian, the ones whose singular value is
below the cut, and does so once per cut from the largest, each stage from the last one's solution. The SOLVED line says
how many directions were left out. `solve_in` in `src/strong.rs` is the code.

- `--cut` is a falling list. A stage's directions below its cut are left out of the step. The smallest cut leaves out
  the fewest.
- `--weak=n` is how many of the weakest directions are followed, by inverse iteration. All those below the cut must be
  among them, or the solve stops and asks for a larger n.
- `--inner=s` solves the directions above s again after each step of a stage whose cut is below s. The square of a step
  in weak directions is a residual in the strong ones.
- `--pass=e` hands a stage over to the next cut once its step is below e, though the stage is not done. The directions
  left out turn from step to step, so an early stage's steps can stall above `--tol`. The last cut is never passed on.

## `newton` and `walk`

`newton` solves one state, by default with all directions. With `--cut` it is the staged solve above, and `--dirs=FILE`
writes the singular values, whether each is left out, and what a unit change along it does to Δ and to the constraint.
`--dstep=h` is the change used for the constraint column (default 1e-6), and `--mutate=dcon` is the old column, the
control.

`walk OUTDIR STATE... --to=D` continues in D. The options are read once, and every point is solved with them, so with
`--cut` each point is a staged solve from the predictor's start.

## One command

From this directory, on the state of D 4, M 32 in `tests/`:

```
rtshoot newton tests/d4_M32.rts out.rts --cut=1e-1 --weak=100 --kt=20 --kc=40 --ks=40 --plan_tol=1e-12
```

It runs for about 40 s in a debug build, and ends with a line that begins
`SOLVED (91 directions left out, up to s 9.9e-2, Delta can move by 3.0e-14) D 4 Delta 3.4454524022278311559`.

## Judging a solve

A residual alone does not show a root. A false root solves the equations at the points of t used and is not the
solution.

- **The constraint decides** (RT_FORMULATION.md §17.9). The solver does not impose Ω₁⁺ − Ω₁⁻, so it is a check. For a
  state with too few points it falls as M grows; at a false root it stays, and Δ can settle all the same. A settled Δ
  proves nothing. `newton` gives NOT SOLVED and exit 1 when the constraint is above 1000 times the top quarter of the
  harmonics, or above `--constraint` (1e-3).
- **"Delta can move by" is an estimate.** It sums, over the directions left out, the pull on Δ times the step the
  residual asks for, to first order (RT_LARGE_D.md, "The walk": an estimate, not a bound). It can be far too large, as
  on solution 3 near D 9, so it is no error bar on Δ. Compare Δ at two values of M and of the cut.
  The table in RT_LARGE_D.md is smaller: `rt_large_D.py` caps each step by the state's own component.
- **A reference is the other check.** `rt_shoot_table.py` compares Δ and μ with the stored references (§17.2), and
  `rt_shoot_check.py` and `rt_shoot_check_hp.py` recompute the residual with code that shares none of the solver's
  lines (§17.1).
- **A solve's own SOLVED is not a check of the equations.** `--mutate=coef` and `--mutate=cone` move Δ at D 4 by
  −2.7×10⁻³ and −0.055, and the solver still says SOLVED; the table and the constraint catch them (§17.2).

Checks of this crate that run without a reference: `tests/cli.rs`, `tests/pass.rs` (`--pass` and the `--dirs` column),
`solver/rt/rt_shoot_rhs_check.py` (eqs.rs's right sides against Ω, at D 4, 3.2 and 11.5) and
`solver/rt/rt_shoot_dlow_check.py` (a D with a second part).
