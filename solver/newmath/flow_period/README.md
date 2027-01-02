# flow_period: periods of discretely self-similar solutions, in double-double

H(X) = φ + (2/n) r φ_r on a light ray u = const, X = r/R, R the radius of the past light cone, n = D − 2. In the clock
s = −ln R the field equations are a flow of this one function. A discretely self-similar solution returns as −H after
half a period h. The program solves for H on S pieces of the half period and for h at once, by Newton's method with the
exact linearization of its time steps.

- Inside ln X = −x1: Chebyshev domains. On the cone: the Taylor coefficients of H in ln X, so that only functions that
  are smooth on the cone exist.
- All arithmetic is double-double. An error near the cone that is not a smooth function grows by 10¹⁰ to 10¹³ before it
  leaves the domain. In double precision that alone moves the period by 10⁻³.

## Build

```
cd solver/newmath/flow_period && cargo build --release
```

On x86 `.cargo/config.toml` compiles for the machine's own CPU, since the lanes need fused multiply-add.

## Commands

`P` is `target/release/flow_period`. `RAYON_NUM_THREADS` sets the threads. A solution with 20 pieces takes about 60 CPU
seconds per Newton step and 1 GB.

| command | what it does |
|---|---|
| `python3 ../flow_period.py start IN OUT [--pieces=20]` | makes a start from a state `.rts` or a saved `.npz` (h, n, N, X, H) |
| `P solve IN OUT [key=value ...]` | Newton's method; exits 1 unless it converges |
| `P predict OUT FILES... d=D` | the polynomial in D through solutions, as a start at D |
| `P predict OUT A B p=PERIOD` | the point with that period on the line through two solutions: a start pushed on purpose |
| `P track IN` | clock, φ_X at the center, g(cone) and q² on the cone along the half period |
| `P constraint IN` | the residual of the field equation that the flow does not use, per domain: an error meter that needs no known period |
| `P metric IN OUT` | binary dump of dφ/dX, G, Ḡ and the series of G and Ḡ on the cone at every step of every piece, read by `../flow_rings.py` |
| `P resid IN [key=value ...]` | the residual of a start before any Newton step: the largest entry per piece and where (ln X, or b for the series), and the period; about 1.5 minutes on one thread |
| `P diff A B` | where two states differ, per piece (both moved to the finest grid of the first): the largest difference, its ln X, the points and the series parts |
| `P regrid IN OUT [key=value ...]` | the same state on the grid of the keys |
| `P lin IN` | the linearization against differences; exits 1 when they disagree |

| key of `solve` | default | meaning |
|---|---|---|
| `d`, `h`, `dh` | the file's | dimension, half period, a shift of it |
| `pieces` | the file's | S |
| `n0`, `nn`, `nf` | 20, 24, 18 | points of the innermost domain, of each domain next to the cone, of the others |
| `jn`, `wn`, `wf` | 4, 0.3, 0.4 | number and width in ln X of the domains next to the cone, width of the others |
| `x1`, `xs`, `k` | 0.2, 0.4, 50 | the series: half width, length scale, order |
| `rtol`, `cfl` | 1e-14, 5 | tolerance of the steps; largest step × spectral radius |
| `it`, `tol`, `max`, `freeze` | 10, 1e-17, 0.3, 1e-4 | Newton: steps, goal, largest change per step, size below which grids and time steps stay fixed |
| `still` | 0 | 1: a full step whose own next correction is below `tol` is accepted without the drop test (the drop test cannot pass where the correction is rounding noise) |
| `mutate` | none | controls: `edge` (domain edges in double precision), `field` (the field's source 10⁻⁶ too large), `radius` (the spectral radius 4 times too small), `tangent` (for `lin`) |

`predict` compares the solutions at the same clock from the center's reversal and at the same place between the core and
the cone: ln X is shifted by the change of ln(T/R), T the proper time left at the center, and not at all on the cone.
The shift grows over a stretch of at least 1 in ln X (`cmin=-1`). Over a shorter one the series on the cone would not
converge, and `predict` refuses.
Steps of 0.1 in D then work down to D = 4.9 at least. A start file must keep all digits of H, since rounding near the
cone is a kink too.

`../flow_period.py selftest` solves a known period from a start that is 0.1 % off (75 seconds on 4 threads).

## Three things that went wrong in earlier versions

- Adaptive steps settle at the edge of the explicit method's stability. The solution shows nothing, but the matrix of a
  piece then has entries of 10⁷ instead of 10. The cure is the bound step × spectral radius ≤ 5, by power iteration at
  the end of every step. On these grids `cfl` sets the steps, not `rtol`, so only a smaller `cfl` shows their error.
- Domain edges rounded to double precision leave kinks of 10⁻¹⁷, which move the period by 10⁻⁶.
- A solve that keeps its start is no solve: a period counts only when starts pushed to both sides return to it, and when
  it stays with other grids, other numbers of pieces and other time steps.
