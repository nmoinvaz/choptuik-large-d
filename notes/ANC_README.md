# The family paper's data file for a stranger: proposed additions (#1326)

```
 paper/family/anc/solution_harmonics.csv
 ├─ center(s) ───────────── march outward, numpy ──────────────┐
 │                          march_from_center.py               ▼  compare: all six agree
 ├─ cone(s), radius(s) ──── two linear ODEs along the cone ──► radius, field and h = d(r phi)/dr on the cone
 │                                                             │
 └─ march and h on the cone ── march_start.py ──► start ──► flow_period (double-double) ──► Delta
                                                              k = 1, 2, 3: solved, to the file's digits
                                                              k = 4, 5, 6: the start cannot be evolved
```

Nothing under `paper/` is changed here. The two programs are in [solver/newmath](../solver/newmath).

## 1. Text for README.txt

To follow the paragraph ON THE CONE (15 lines, numerical evidence for the figures):

```
THE OUTGOING DERIVATIVE ON THE CONE. Let h = d(r phi)/dr at fixed u. The wave equation is
D h = (g - gbar)(h - phi)/(2 r) with D = d/du - (gbar/2) d/dr (Christodoulou, Commun. Math. Phys. 105,
337, 1986). The cone is a light ray, dr/du = -gbar/2, so D is d/du along it, where du = T ds and
r = T radius. Hence, along the cone,
  dh/ds = (g - gbar)(h - cone)/(2 radius),   gbar = 2 (radius - d radius/ds),   g = gbar/(1 - mu).
h changes sign after s -> s + Delta/2, as cone does. Only one solution of this equation does.

NOT IN THE FILE: the field and the metric inside the cone. A solver has to build them.
RESOLUTION AND ARITHMETIC that give the paper's ten decimals of Delta for k = 2, 3 and 4:
  program 5 of the paper, double-double, 20 pieces of half a period, up to 24 points per radial
  domain: Delta differs from the file's by 2e-12, 2e-11 and 3e-11. For k = 4 this was from a start
  near the solution: a march from the center values did not give a good enough one.
  A separate multiple-shooting program with N points in s and a double-double residual: N = 152 was
  enough for k = 2 (1e-11), N = 256 for k = 3 (7e-12); float64 alone left errors of 6e-9 and 1e-5.
  It did not solve k = 4 with N up to 288.
```

Sources of the figures:

| k | program 5, grid 1, Δ minus the file's | second program |
|---|---|---|
| 2 | -1.8e-12 (also from the file's data, section 3) | +9.9e-12 at N 152 |
| 3 | -1.9e-11 (also from the file's data, section 3) | -6.7e-12 at N 256 |
| 4 | +3.4e-11 (from a stored solution, its period moved ±0.09 %) | no solution |

Program 5 is [flow_period](../solver/newmath/flow_period/README.md); its rows are `G1_*` in
[flow_period_solves.csv](../solver/newmath/flow_period_solves.csv). The second program is in no repository. Its figures
are from the raw folder `I1326-repro-m3` (restart_periods.csv).

## 2. A march from the center, beside example.py

Proposal: put [march_from_center.py](../solver/newmath/march_from_center.py) into `anc` as `march.py`. It needs Python
and numpy, finds the data file beside itself, and took 56 s and 37 MB for all six on one thread of an M3 with other
jobs running.

It solves the equations inside the cone outward from `center` alone and compares at the cone. The misses are relative:

| k | points in half a period | cone radius | field on the cone | h on the cone |
|---|---|---|---|---|
| 1 | 128 | 3.9e-7 | 1.0e-7 | 2.9e-7 |
| 2 | 128 | 9.8e-7 | 2.8e-7 | 7.8e-7 |
| 3 | 128 | 1.4e-6 | 7.8e-7 | 6.3e-5 |
| 4 | 128 | 1.4e-5 | 1.1e-5 | 8.5e-4 |
| 5 | 192 | 4.5e-6 | 2.1e-6 | 2.5e-4 |
| 6 | 192 | 1.3e-5 | 8.3e-6 | 1.0e-3 |

It passes below 5e-5, 3e-5 and 3e-3. Controls:

| option | what is spoiled | exit |
|---|---|---|
| `--mutate=center` | `center` 0.01 % too large | 1 |
| `--mutate=sign` | the sign of one sine coefficient of `center` | 1 |
| `--mutate=cone`, `--mutate=radius` | that function 0.01 % too large | 1 |
| `--mutate=equation` | the factor 2 in dh/ds: h misses by 0.10 to 0.50 | 1 |
| `--period-off=1e-3` | Δ, for all six | 1 |
| `--period-off=1e-5` | Δ: only k = 5 and 6 miss | 1 |
| `--period-off=1e-6` | Δ: **not seen** | 0 |

So it checks that `center`, `cone` and `radius` belong to one solution. It does not check the digits of Δ.

Two lines for README.txt, and its last sentence changes to match:

```
march.py (Python and numpy, about a minute): solves the equations inside the cone outward from center
and compares with cone and radius, for all six. Run: python3 march.py
```

## 3. A solver of our own that starts from the file

The nearest program is flow_period, program 5 of the paper. Its one unknown H on outgoing rays is h in four
dimensions, so the march and the cone give its start directly. [march_start.py](../solver/newmath/march_start.py)
writes that start:

```
cd solver/newmath/flow_period && cargo build --release && cd ..
python3 march_start.py 2 start2.txt
flow_period/target/release/flow_period solve start2.txt solution2.txt dh=0.003848154261
```

`dh` moves the half period of the start (here +0.1 %), so that the solve cannot keep it. Each solution was solved from
both sides, on grid 1 with 2 threads, on an M3 with other jobs running (numerical evidence):

| k | Δ minus the file's, both sides | Newton steps | time per solve |
|---|---|---|---|
| 1 | +8.6e-14 | 3 | 1.3 to 1.5 min |
| 2 | -1.8e-12 | 4 | 4 min |
| 3 | -1.9e-11 | 4 | 7 to 8 min |
| 4, 5, 6 | no solve: the start cannot be evolved | | |

The difference is the error of grid 1, not an error bar.

**Size.** What exists is march_from_center.py (111 lines), march_start.py (54) and flow_period (1665 lines of Rust and
the 20 lines of `flow_period.py start`), on the public crate multidouble for the arithmetic. A copy that only solves
would drop the second engine (146 lines) and the other commands (about 135): an estimate of about 1600 lines in all.

**Running.** k = 1 to 3, once each, take under 15 minutes on 2 threads.

**Not solved: k = 4 to 6.** The solver stops with "the start cannot be evolved". Its own stored solutions of these three
converge on such grids after their periods are moved by about ±0.1 % (flow_period_solves.csv), so the march's start is
what falls short. The cause is not found:

- A higher polynomial degree next to the cone (18 for 10), 256 points in the march and 30 or 40 pieces changed nothing.
- Next to the cone the field equation's residual is 7e-9 for the start of k = 3, which solves, and 2e-8 for k = 4.
- flow_period's README gives the growth of an error near the cone that is not smooth: 10¹⁰ to 10¹³.

Whoever wants k = 4 to 6 from the file needs a better start. We have no estimate of the work for that.
