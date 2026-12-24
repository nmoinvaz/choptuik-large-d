# #1326: the low-frequency zero at (7.012, 0.5025), followed to 5 harmonics

## Verdict

**Not converging by the rule** (numerical evidence). At M = 5 every tuned point of a box around it has |F₅/F₃| of
0.34 to 0.43, above the rule's 0.3, so no zero there passes and M = 7 was not run.

The zero is not one of a pair. It is one of a chain of zeros with alternating winding along one curve, at M = 3 and at
M = 5. The box A 6.0-7.3, ω/ω∞ 0.4525-0.5525 at M = 5 winds 0 (43 boundary points, largest phase step 143.4°) and holds
at least three zeros. So which M = 5 zero continues which M = 3 zero is not established.

x1 at M = 5: a zero at (3.533922, 0.271899) with |F₅/F₃| 0.402, so it fails too. It is where Newton goes from x1's M = 3
place; that does not show by itself that it is x1's continuation.

| zero | M | A | ω/ω∞ | \|F₃/F₁\| | \|F₅/F₃\| | \|F₇/F₅\| | shift from M − 2 | winding |
|---|---|---|---|---|---|---|---|---|
| chain | 3 | 6.281668 (laptop) | 0.473998 | | | | | +1 |
| chain | 3 | 6.435873 | 0.480222 | 0.245 | | | | −1 |
| chain | 3 | 6.731574 | 0.491823 | 0.246 | | | | −1 |
| chain (the task's) | 3 | 7.012253 | 0.502467 | 0.247 | | | | −1 |
| chain | 5 | 6.793307 | 0.507088 | 0.268 | 0.392 | not run | not paired | −1 |
| chain | 5 | 6.944117 | 0.514169 | 0.268 | 0.393 | not run | not paired | +1 |
| chain | 5 | 7.091649 | 0.520969 | 0.268 | 0.395 | not run | not paired | −1 |
| x1 | 3 | 3.446218 | 0.347607 | 0.234 | | | | |
| x1 | 5 | 3.533922 | 0.271899 | 0.284 | 0.402 | not run | 0.116 | |

The M = 5 zero of the same winding nearest to (7.012, 0.5025) is (7.091649, 0.520969), 0.0815 away. That is a
distance, not a continuation.

Digits are those of `solver/inner_stokes/data/low_zeros_by_M.csv`. No ± is quoted: each listed zero is a full Newton
solve that agrees at radii 0.15 and 0.12 to better than 2×10⁻¹⁶, except two rows I did not solve: the laptop's, and x1 at M = 3 (`hp/i1080/zeros.csv`).

## Why there is a chain

r₁ here is almost one real function. A large part, along ∂r₁/∂ω, vanishes on a curve ω(A). A small part across it
changes sign along that curve, and each change is a zero.

| M | line points | largest small part | \|∂r₁/∂ω\| | sign changes, A 6.0-7.3 |
|---|---|---|---|---|
| 3 | 13 | 2.9×10⁻²⁰ | 1.3×10⁻¹⁸ to 9.5×10⁻¹⁷ | 9 |
| 5 | 13 | 5.9×10⁻²² | 1.2×10⁻¹⁶ to 7.2×10⁻¹⁶ | 8 |

The M = 3 line is rougher (its direction varies by several degrees), so 9 is a lower-grade number than the two M = 3
zeros it led to. Whether the small part vanishes as M grows was not tested. The x1 and x2 Jacobians are not of this
kind: their two rows are independent.

A second curve where the large part vanishes cuts the box's upper left corner (from A 6.0, ω/ω∞ 0.523 to A 6.47,
0.5525). Both crossings are in the count. The curve itself was not followed.

## Commits (branch wip/i1326-lowzero, from origin/main 986dc5e92)

| commit | title |
|---|---|
| ae23f1403 | low_zeros_by_M.py: table the low-frequency zeros by harmonics |
| a293589ee | low_zeros_by_M.csv: add the third low-frequency zero at M = 3 |
| 9d31ea48b | SOFTWARE.md: count the new script in solver/inner_stokes |
| d1e814168 | low_zeros_by_M: add x1 at M = 3 and at M = 5 |
| fe0f69de9 | low_zeros_by_M: add the third low-frequency zero at M = 5 |
| 42e35e7b6 | low_zeros_by_M: add five more zeros on the new zero's curve |

## Commands

From the raw folder; `third_zero.py` from `solver/inner_stokes`, `low_zeros_by_M.py` from the root with the raw folder
as OUT. `bin/checks.sh` reruns the counts, their controls and the CSV script (output `seed/checks.out`).

| command | exit | decisive line |
|---|---|---|
| `bin/x2cells.sh` (x2, M = 5) | 0 | ZERO cell A 3.4421-3.4515 winding +1; a second at A 3.6015-3.6765, −1 |
| `bin/x2cells.sh --plant=3.56,0.20 --expect=3` | 0 | 3 ZERO cells |
| same with `--mutate=noplant` | 1 | FAIL: expected 3 ZERO cells, found 2 |
| `third_zero.py cells` new5 grid, `--plant=6.98,0.465 --expect=1` | 0 | ZERO cell A 6.9373-7.0123, winding +1 |
| same with `--mutate=noplant` | 1 | FAIL: expected 1 ZERO cells, found 0 |
| `boxcount.py --expect=0` | 0 | winding +0.000000, largest phase step 143.4 deg |
| `boxcount.py --plant=7.2,0.47 --expect=1` | 0 | winding +1.000000 |
| same with `--mutate=noplant` | 1 | FAIL: expected winding 1, found 0 |
| `boxcount.py --expect=0 --mutate=top` | 1 | FAIL: expected winding 0, found -1 |
| `low_zeros_by_M.py OUT solver/inner_stokes/data/low_zeros_by_M.csv` | 0 | control x2 4.0e-15 from stored; 8 rows |
| same with `--mutate=step` | 1 | full step 2.0e-08 above 1e-8 |
| same with `--mutate=radius` | 1 | the radii differ by 2.0e-06 |
| same with `--mutate=control` | 1 | control x2 M = 5: 1.0e-04 from the stored zero |

The solves (`bin/zero.sh M RHO OUT.json P`, which calls `third_zero.py zero`) all exited 0; `zero_steps.log` lists them.

- **Known zero first.** x2 at M = 5 came out at (3.447305765, 0.230840436) by `locate` and by full Newton at two radii.
  Its count's second cell, A 3.60-3.68, winding −1, is another M = 5 zero; it was not located.
- **The task's zero at M = 3** repeats at radii 0.15 and 0.12, which differ by 3×10⁻²¹.
- **Numerics.** At M = 5 the zero at A 6.944 needs `--prec=160 --num_tol=1e-28 --num_n=26`: at 128 bits, order 20 and
  1e-22 its two radii differ by 7×10⁻⁷ in A.
- **Points without a value.** The M = 5 grid around the zero has none (25 of 25 and 17 midpoints). Six line tunes at
  A 7.05 and 7.125 exited 1 at once because I passed a relative start path; they were not needed afterwards.

## Not done

- M = 7, since |F₅/F₃| is above 0.3.
- The other sign changes of the M = 5 line (A 6.0-6.75 and 7.16-7.30) are not solved as zeros.
- The second curve is not followed, and no M = 3 box is counted.
- x1 was not walked in M, so its M = 5 zero is not tied to it.
- `third_zero.py cells` cannot count on this curve: r₁ is nearly real, so a cell edge that crosses it steps by about
  180°. `boxcount.py` counts the box's boundary with a point on the curve at each crossing instead.

## Wrong in the notes

Nothing found.

## Proposed findings row

#1326: the D = ∞ zero at (7.012, 0.5025) is one of a chain on one curve, windings alternating (4 zeros at M = 3, 3 at
M = 5). At M = 5 |F₅/F₃| is 0.34-0.43 over A 6.0-7.3, ω/ω∞ 0.45-0.55, so none there passes #1027's rule; that box winds
0. The part of r₁ that makes the zeros is 50 times smaller at M = 5 than at M = 3 (numerical evidence).

## Proposed text for notes/HARMONY.md

**The zero near (7.012, 0.5025) (#1326).** It does not converge by #1027's rule (numerical evidence). It is one of a
chain: at M = 3 full Newton also gives (6.435873, 0.480222) and (6.731574, 0.491823), and a count on the Surface laptop
(6.281668, 0.473998). At M = 5 there are zeros at (6.793307, 0.507088), (6.944117, 0.514169) and (7.091649, 0.520969).
All 122 tuned M = 5 points of A 6.0-7.3 × ω/ω∞ 0.4525-0.5525 have |F₅/F₃| 0.34-0.43, above 0.3, so M = 7 was not run.
The box winds 0, and which M = 5 zero continues which M = 3 zero is not established. The part of r₁ along ∂r₁/∂ω
vanishes on a curve, and the zeros are the sign changes of the small part across it: 8 on A 6.0-7.3 at M = 5 and 9 at
M = 3, where it is 50 times larger. Whether it vanishes as M grows was not tested. x1 at M = 5 gives (3.533922,
0.271899), |F₅/F₃| 0.402, and fails too. Table `data/low_zeros_by_M.csv` (`low_zeros_by_M.py`), runs raw
`I1326-macm3-lowzero/`.

## Proposed issue comment

The low-frequency zero at (7.012, 0.5025) does not converge by #1027's rule: at M = 5 |F₅/F₃| is 0.34-0.43 around it.
It is not one of a pair. r₁ there is nearly one real function, and its zeros form a chain with alternating winding
(4 solved at M = 3, 3 at M = 5). The M = 5 box A 6.0-7.3, ω/ω∞ 0.4525-0.5525 winds 0 but is not empty. x1's M = 3 place
leads to an M = 5 zero with |F₅/F₃| 0.402, which fails too. Numerical evidence, one inner solver.
