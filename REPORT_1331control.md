# #1331 step 2: the collapse code on solution 1 at D = 20.043653

## Verdict

**Period: met. Growth rate to 1%: not established.** Step 3 cannot take a rate from this method yet. *Numerical
evidence.*

| N cells | distance to the state at tau0 + Delta | Delta (2.111140) |
|---|---|---|
| 2048 | 4.4e-3 | 2.111565 (+0.020%) |
| 4096 | 1.3e-3 | 2.111263 (+0.006%) |
| 8192 | 3.6e-4 | 2.111175 (+0.002%) |

t5's three points:

1. **The bump test did not excite the mode.** It is linear in size (1e-6, 1e-7) and in sign, and the same on two
   grids, so conditions 1 and 2 hold, but it gives no rate. It also fails condition 3 (30 times the floor). The rate I
   reported came from the grid difference, chosen after seeing the data: one ratio per grid pair, two lobes.
2. **The size of its error, and the third lobe.** With I_j (extremum times the distance between its two zeros) the
   growth per echo is 85.1 and 83.5 against 86.16: -1.2% and -3.1%, not shrinking with the finer pair. An end at
   tau0 + 25 Delta/16 reaches the third lobe. I_3 exists on 8192 cells (-0.763281108) but not on 4096, which goes
   non-finite before the fourth zero, so there is no I ratio for lobes 2 to 3. K_j (extremum times the distance from
   the zero before) exists on both and is as invariant:

   | difference | 2048 - 4096 | 4096 - 8192 |
   |---|---|---|
   | I, lobes 1 to 2: gamma, per echo | +0.27%, 85.1 | +0.72%, 83.5 |
   | K, lobes 1 to 2 | -2.5%, 96.6 | -1.9%, 93.9 |
   | K, lobes 2 to 3 | | -2.6%, 96.9 |

   So "within 1%" holds only for the invariant I picked.
3. **Why the bump does not grow: its shape.** No growing mode of solution 1 is stored at this D, so I built the shape
   from the difference of two grids at tau0 + Delta/2 (degree 2 in x^2, loose by 4 to 8%). It grows 650-fold between
   the first two lobes, so the replayed scheme does not remove growth. The bump's effect at the third lobe is 1e-5 of
   the shape's. But the shape is not the pure mode either: from lobe 2 to lobe 3 it grows by -6.1 (mode: -9.28), the
   bump by -1.3, the same on 4096 and 8192 cells and at both sizes.

What would settle the rate: later lobes (a finer grid or regridding), or the mode from the linear problem
(`rtshoot modes` at D 20.04) as the perturbation.

## Other results

- **Cost of one echo to 1%:** 2048 cells already give 4.4e-3. One thread takes 5 min on 4096 cells and 14 on 8192 (to
  tau0 + 17 Delta/16, shared machine). The forecast of 26,000 cells and 43 min was far too high.
- **Array end.** The end on the whole grid or on the ingoing ray fails by t = 0.66. The end used moves faster than
  light (1.149 alpha/a) and holds 125 cells of 4096 at tau0 + Delta. A second echo needs regridding.
- **Delta x 1.01** misses the period: start 6.1e-3 off, non-finite at t = 0.22. No smooth profile with another Delta
  exists, so it is applied only where the state's series reach.
- **One field x 1.01** does not give 86.16: it gives 164 (I) or about 270 (projected distance). It does **not** "leave
  at once": it starts 8e-3 off, runs to the end, and its period is +0.6%, inside 1%.
- **Old path:** `evolve` gives the same bits as before the change (`oldpath`).

## Commits (branch wip/i1331-control, tip before this report c1d2c78bb)

    d86b0fd0f start the double-double collapse from a stored echoing state
    c6d35cf75 follow the ingoing ray and drop the cells outside it
    b6dfdde5d end the ray's arrays by quadratic extrapolation
    10588b567 follow the ray that ends at tau0 + 9/8 Delta
    91287f66f compare a and c on the cells a ray's arrays hold
    b563ece48 end the arrays on a surface moving faster than light
    8e52f7aa8 read a period only from a run that reached its end
    661b384ed replay the control's steps and end in a perturbed run
    a0fbf5e4f accept a rate only if linear, repeated and above noise
    d95a31344 apply the bump and the 1.01 scaling in double-double
    f7190a55b measure the rate from how two grids' central numbers part
    4f3bc97df add truncation rows, leave dead runs without lobe numbers
    7b2b5ef98 add a third lobe and a perturbation shaped like the mode
    428688800 hold the growth rate's bar apart, it is not met
    497d6d3f8 fix the constraints command, name the runs' repository
    b17f6d417 plant a known mode for the second central number too
    c1d2c78bb store the growth per echo of the second central number

Raw output: `I1331-control-win2` in **choptuik-large-d-raw2**, commit b8d6e3e. Nothing of it went to the first
repository.

## Commands and exit codes (final code)

`NS` is `solver/matter/near_start.py`, `R` the raw folder.

| command | exit | decisive line |
|---|---|---|
| `ell_collapse_dd.py selftest --n=20000` | 0 | worst relative error 7.3e-32 |
| same, `--mutate=prod` | 1 | 1.1e-16 |
| `NS oldpath --old=OLD` | 0 | evolve_bits_equal true, 139 of 139 rows |
| same, `--mutate=eps` | 1 | evolve_bits_equal false |
| `NS constraints --init=R/init_4096.npz` | 0 | max da 8.9e-9, dc 1.05e-6 |
| same, `--mutate=half` | 1 | da 1.9e-3 |
| `NS planted --init=R/init_8192.npz` | 0 | I -9.28224, K -9.28234 and -9.28350 against -9.28219 |
| same, `--mutate=extremum` | 1 | -2.87 |
| `NS data ... --mutate=node` | 1 | node jump 1.0e-12 |
| `NS check` | 0 | 0 failed |
| `NS check --mutate=delta` | 1 | 6 failed |
| `NS check --mutate=scale` | 1 | 6 failed |
| `NS check --mutate=edge` | 1 | 2 failed |
| `NS check --mutate=f64` | 1 | 2 failed |
| `NS check --mutate=size` | 1 | 2 failed |
| `NS check --part=rate` | **1** | 7 failed: the rate is not met |
| same, `--mutate=ionly` | 0 | the I rows alone pass |
| `wrap_prose.py --since origin/main` | 0 | |
| `proof_status_lint.py` | 0 | |
| `check_links.py` | 0 | 0 broken |
| `check_csv_makers.py` | 0 | |
| `make_doc_index.py check` | 0 | |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

`NS data` on 2048 cells reproduces the stored 12 arrays bit for bit, and `NS table` on the pushed folder reproduces the
committed CSV.

## Forecasts

Scored in `forecast.md`. Failed: the pilot (trapped, F2); the ray at 1.02 (F4); the bumps (F10, F11); and all of the
third-lobe and mode-shape forecasts (F13 in part, F14, F15).

## Not done

- No growth rate to 1%.
- No perturbation by the true growing mode: none is stored for solution 1 at this D.
- No fourth lobe, no regridding, no 16384-cell run.
- Memory use was not measured.

## Deviations

- `uv` is not installed here: the numba venv was made with `python -m venv` and pip (Python 3.14.10, numba 0.68.1).
- One batch sat 6 h on a run at the step cap before I noticed. Runs now have a step limit and a timeout.
- I once overwrote the initial-data files while runs were reading them. Six runs failed at saving and were rerun.

## Wrong or out of date in notes/NEAR_SECOND.md (not edited, apart from section 7)

- Section 4: "a smooth cut at x ≈ 1 + delta should change the interior only at the cone's shift". On a fixed grid the
  run ends in a trapped surface or a blow-up by t = 0.43.
- Section 2 assumes a truncation constant (10/cells)^2. Measured: C = 2.4 to 21 over the echo (table rows `trunc-in_N`).
- The header's "about 2.6e4 cells for one echo at 1%": 2048 suffice here.
- Section 3: "no snapshots" is out of date for `ell_collapse_dd.py` after this branch.

## Proposed findings row

The collapse code, started from solution 1's state at D 20.043653, keeps its period (Delta +0.006% on 4096 cells,
+0.002% on 8192) but does not give its growth rate to 1%: gamma from two grids is -2.6% to +0.7% by the invariant
chosen, and a perturbation put in once is not yet the mode at the third lobe. Numerical evidence.

## Proposed issue comment

> **Step 2 (control on solution 1): period met, rate not.** Started from the stored state at D = 20.043653, the
> double-double collapse gives Δ = 2.111263 and 2.111175 on 4096 and 8192 cells (2.111140). One echo to 1% needs only
> 2048 cells. This needs an array end that moves faster than light; the planned smooth cut fails on a fixed grid.
>
> The growth rate is not established to 1%. Two invariants of the center's field give γ from −2.6% to +0.7% off, and
> perturbations put in once are not yet dominated by the mode at the third lobe. Step 3 needs later lobes (regridding)
> or the mode from the linear problem. Numerical evidence; `notes/NEAR_SECOND.md` section 7.
