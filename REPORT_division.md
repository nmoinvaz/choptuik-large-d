# Which quad-double division is right

**Neither is wrong.** multidouble 9.0.0's is the more accurate one, and 8.2.0's is inside the bound its own release
stated. The residual moves from 1.1×10⁻⁵⁸ to 2.3×10⁻⁴¹ because of a **double-double** division, 1/det in the centre
series. Each stored state solves its own build's rounded equations, and neither solves the exact ones below 6×10⁻³⁵.

```
F[0:5M]   centre series at rho = 0.001, minus the node-0 state        (nothing else moves by more than 1e-64)
  model.rs centre_series
    D matrix, 2 pi, k2          double-double, same bits in both builds   <- limit accuracy (6e-35)
    det                         double-double, same bits in both builds
    idel = DD::ONE / det        double-double `/`, changed in 9.0.0       <- makes the 2.3e-41
    p_k, m_k = idel * (...)     quad-double
    1 / c0                      quad-double `/`, changed in 9.0.0         <- 8e-65 apart, noise
```

| max \|F\|, all 3521 components | old state (solved on the old division) | new state (solved on the new) |
|---|---|---|
| 8.2.0 | 1.09×10⁻⁵⁸ | 2.31×10⁻⁴¹ |
| 9.0.0 | 2.31×10⁻⁴¹ | 1.00×10⁻⁵⁸ |
| 9.0.0 with 8.2.0's double-double `/` | 1.09×10⁻⁵⁸ | 2.31×10⁻⁴¹ |
| 9.0.0 with 8.2.0's quad-double `/` | 2.31×10⁻⁴¹ | 1.00×10⁻⁵⁸ |
| exact constants, mpmath 100 digits, centre block only | 6.07×10⁻³⁵ | 6.07×10⁻³⁵ |

## 1. The operation

- The first quad-double value that differs by more than 10⁻⁶⁰ relative is the sum `r3` at order 5 (1.5×10⁻⁶⁰). No
  operator of its own differs there. It is cancellation noise.
- The first material difference is `idel = DD::ONE / det`, first at order 6 (6.4×10⁻³³ relative). 33 of 79 orders
  differ. `al`, `mu11`, `mu22`, `det` and `nh` are bit for bit equal.
- It carries into `P` and `Mm` at the node (2.0×10⁻³⁸ relative), and so into F.
- The two-step refinement of the horizon series has no part.

## 2. Exact judge (Fraction)

| quotient | values | 8.2.0, largest error | 9.0.0, largest error | release bound (9.0.0) |
|---|---|---|---|---|
| quad-double 1/c0 | 128 | 0.979 u⁴ | 0.065 u⁴ | 2 u⁴ |
| double-double 1/det | 79 | 1.055 u² | 0.482 u² | u² |

At all 33 orders where 1/det differs, 9.0.0 is the closer. u = 2⁻⁵³. The operands, as hex floats, are in
`operands.json`.

## 3. The operators alone

100,000 operand sets per operator and class. Largest relative error, scalar and SIMD lanes together.
10.11.0 gives the same bits as 9.0.0, and every lane the same bits as the scalar, in every cell.
There is no quad-double by double-double operator: that divisor has two zero parts.

| u⁴ | qd/qd 8.2.0 | qd/qd 9.0.0 | qd/dd 8.2.0 | qd/dd 9.0.0 | qd/f64 8.2.0 | qd/f64 9.0.0 |
|---|---|---|---|---|---|---|
| random full parts | 17.5 | 0.124 | 17.3 | 0.125 | 2.47 | 0.124 |
| zero parts | 15.3 | 0.125 | 22.1 | 0.124 | 1.62 | 0.122 |
| tiny parts | 11.2 | 0.124 | 10.8 | 0.123 | 2.44 | 0.124 |
| gaps between parts | 3.57 | 0.124 | 4.57 | 0.125 | 1.26 | 0.124 |
| mixed signs | 23.9 | 0.124 | 16.9 | 0.123 | 1.55 | 0.125 |
| quotient near a power of 2 | 11.4 | 0.241 | 12.6 | 0.25 | 0 | 0 |

Bounds: 32 u⁴ for 8.2.0 ("tested"), 2 u⁴ for 9.0.0. Also run, not asked: double-double `/` is at most 2.1 u² on 8.2.0
(bound 8 u²) and 0.964 u² on 9.0.0 (bound u²). These are random operands, not a worst case.

## 4. Which state solves the equations

mpmath with each build's double-double constants matches that build's own residual to 1.9×10⁻⁶⁵. With exact constants
both states give 6.07×10⁻³⁵.

| constant rounded to double-double, the rest exact | \|F\| at either state |
|---|---|
| none | 6.07×10⁻³⁵ |
| D matrix | 1.82×10⁻³⁶ |
| 2π | 6.25×10⁻³⁵ |
| k² | 6.07×10⁻³⁵ |
| 1/det (either version) | 6.07×10⁻³⁵ |

Rounding D alone drops the residual 33 times, so the D matrix of `smdriver.dmat_odd` accounts for nearly all of the
6×10⁻³⁵. The 1.8×10⁻³⁶ left is about what rounding 2π changes. The 2.3×10⁻⁴¹ is six orders below. The transcription
has its own arithmetic but the same formulas as `model.rs`.

## 5. The two differences left open

Both come from the double-double `/`. 8.2.0 gives the old pins' values bit for bit, and 9.0.0 the new pins'.

| kernel | planted dd \|F\| | planted max \|z − z*\| | mode.json `c4.det[1][2]` |
|---|---|---|---|
| 8.2.0 | 6.47×10⁻³² | 3.17×10⁻³⁰ | −715.0915981984172 |
| 9.0.0 with 8.2.0's double-double `/` | 6.47×10⁻³² | 3.17×10⁻³⁰ | −715.0915981984172 |
| 9.0.0 with 8.2.0's quad-double `/` | 9.86×10⁻³² | 1.48×10⁻²⁹ | −715.0915964773139 |
| 9.0.0 | 9.86×10⁻³² | 1.48×10⁻²⁹ | −715.0915964773139 |

- The planted error is no accuracy measure at this size. cond J × |F(z*)| is about 8×10³ × 6.8×10⁻³², or 5×10⁻²⁸,
  and both errors are well under it.
- `c4.det[1][2]` is the log of a determinant taken next to its zero. The zero, read off the two bracketing values,
  moves by 7.5×10⁻²³.

## Stored values

None rests on a wrong division. Two statements say more than was tested:

- `matter/SIGMA_DSS.md`, "Quad double": |F| = 1.1×10⁻⁵⁸ is the residual of equations whose D matrix, 2π, k² and 1/det
  are double-double. "Double-double rounding does not limit Δ" rests on a quad-double Newton that keeps them.
- `matter/sigma_ms/data/checks.csv`, row `eta7_M32_qd`: `Delta_qd` has 64 digits, of the rounded equations.

The conclusion about Δ is likely still right, since 6×10⁻³⁵ is four orders below the double-double solve's 3×10⁻³¹.
The effect of exact constants on Δ was not measured.

## Commands

From `/Users/nathan/Source/out-msup/division`, python `../venv-new/bin/python`.

| command | exit | decisive line |
|---|---|---|
| `build_trace.sh 8.2.0`, `build_trace.sh 9.0.0` | 0 | largest process 1.74 and 1.73 GB |
| `cmp_F.py`, `cmp_trace.py` (saved in `step1.out`) | 0 | traced kernels give the untraced F; first `d` difference `idel`, k = 6 |
| `judge.py` | 0 | both 9.0.0 quotients within the release's bounds |
| `judge.py --mutate` | 1 | FAIL: both quotients of 9.0.0 exceed their bounds |
| `check_ops.py` | 0 | PASS: 0 cells over the stated bound |
| `check_ops.py --mutate 8000` | 1 | FAIL: 90 cells over (one part moved by 10⁻⁴⁵ relative) |
| `centre_mp.py` | 0 | PASS: the transcription matches both builds |
| `centre_mp.py --mutate` | 1 | FAIL: every state and build differs by 2.31×10⁻⁴¹ |
| `build_var.sh ddold`, `build_var.sh qdold` | 0 | largest process 1.63 GB |
| `run_step5.sh NAME SITE` (four kernels) | 0 | planted and mode check 4 pass on all |
| `step5_table.py` | 0 | double-double columns equal: old `dd /` = 8.2.0, old `qd /` = 9.0.0 |

## Not done

- Exact constants were checked on the centre block only, 160 of 3521 components.
- No run with exact constants, so no number for the change in Δ.
- Whether other double-double constants limit hp's quad-double runs was not looked at.

## Proposed findings row

sigma_ms quad double at η 7, M 32: the 1.1e-58 residual is of equations with D matrix, 2π, k², 1/det in
double-double; the exact centre equations give 6.07e-35 there. multidouble 9.0.0's double-double `/` moves 1/det and
the residual to 2.3e-41. No division breaks its release's bound (numerical evidence).

## Proposed issue comment

> Neither quad-double division is wrong; 9.0.0's is more accurate. The 1.1e-58 vs 2.3e-41 residual comes from the
> double-double division 1/det in sigma_ms's centre series. The stored quad-double solution solves equations with
> double-double constants, to 6e-35 of the exact ones.

## Recommended next

Make sigma_ms's D matrix, 2π, k² and 1/det quad-double in its quad-double residual, as hp does for its d/dθ matrices
(#1098). Then rerun the η 7 quad-double Newton and read the change in Δ. No `relations.csv` row covers this, and I
propose none.
