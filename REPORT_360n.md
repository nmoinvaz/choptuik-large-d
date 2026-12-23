# M = 9 in multiprecision (#360)

## Verdict

M = 9 converges in multiprecision: A = 2.7192041244, ω/ω∞ = 0.999999444 (numerical evidence, one zero, not certified).
(R)'s first instance holds: κ₉ = −0.033 in ω and −0.051 in A against the ¼ allowed, and g₉ = 0.57 against 4.36.

r₁^{[9]}(p₇) depends on the radius (0.270, 0.283, 0.296 in modulus at 0.11, 0.10, 0.09). Section 4's bars were read at
ξ₁ = 0.15, which this path does not reach, so r₁ is not in their normalization.

## Numbers

Source: `solver/inner_stokes/data/zeros_by_M.csv`.

| M | A | ω/ω∞ | dA | dω | F_M/F_{M−2} | κ_A | κ_ω |
|---|---|---|---|---|---|---|---|
| 5 | 2.718579189 | 0.999228403 | −7.90e-3 | −1.64e-2 | 0.0569 | −0.043 | −0.069 |
| 7 | 2.719237741 | 1.000025563 | +6.59e-4 | +7.97e-4 | 0.0572 | −0.083 | −0.049 |
| 9 | 2.719204124 | 0.999999444 | −3.36e-5 | −2.61e-5 | 0.0573 | −0.051 | −0.033 |

The geometric estimator reads ω/ω∞ → 1.0000003 from M = 9 (0.999989 from M = 7).

## Commits (wip/i360-m9, on 4cbdb6ab)

    5bf66d0e proof: add the M = 9 start values and check SysM(9)
    3131b90e inner_stokes: convert multiprecision r1 to hier.py's units
    71b5968f proof: add a coupling-flip control to the multiprecision Newton run
    fc691394 inner_stokes: read r1 of a tune record on its tuned manifold
    48b29453 inner_stokes: tabulate the truncated models' zeros by M up to 9
    f4a2f189 inner_stokes: add kappa, g and the limit estimate to the zeros table
    b460ba47 notes: record the M = 9 zero and the first instance of (R)
    3635d2db notes: say what stopped the M = 9 run at radius 0.12
    last     this report as REPORT_360n.md (drop it)

`check_la_sites.py` got one EXEMPT line for `m9_sys_check.py`'s seeded random states. It is outside the files the task
named. `SOFTWARE.md` changed by `make_doc_index.py write`.

## Commands

Run from `solver/proof` through `out-360n/run.sh` (one thread, nice 19). Logs are in `out-360n/logs`.

| command | exit | decisive line |
|---|---|---|
| `m7_zero_mp.py check --M=7 --rho=0.12 --xi1=0.12` | 0 | \|g\| 3.104e-60 at the stored zero, 535 s |
| `m9_sys_check.py` | 0 | embedding 1.7e-71, vs inner_np 7.0e-16, PASS |
| `m9_sys_check.py --mutate=coupling` | 1 | embedding 8.7e+03, FAIL |
| `m7_wind.py tune`, M = 7 zero, ρ 0.11 | 0 | r₁ = 0.2415 + 0.1212i (tune_r11_final.json) |
| tunes at the points p1, p2, p3 | 143, stopped by me | p3, 2nd evaluation: full step 1.72e-13 |
| tune at p2, ρ 0.10 | 143, stopped by me | full step agrees with ρ 0.11 to 3.0e-13 |
| `m7_zero_mp.py run`, 320 bits, at p3 | 0 | full step (−3.1e-14, 1.72e-13), 256-bit to 4e-23 |
| `m7_zero_mp.py run --mutate=coupling`, ρ 0.10 | 143, stopped by me | iteration 0 full step 1.44: does not land |
| `m7_wind.py tune --max_evals=1`, ρ 0.09 | 1, max_evals | r₁ = 0.266 + 0.131i |
| `zeros_by_M.py csv --m9=tune_p3_k1.json` | 0 | the table above |
| `zeros_by_M.py check` / `--mutate=nodemix` | 0 / 1 | 0.0 PASS / 3.5 FAIL |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py`, `check_links.py` | 0, 0 | 0 lines listed; 0 broken links |
| `make_doc_index.py check`, `check_csv_makers.py` | 0, 0 | pass; 203 CSVs named by a script |
| `check_la_sites.py` | 0 | 0 sites left |
| `check_numbers.py --selftest` (not asked; multidouble added to venv-360n) | 0 | 3225 of 3225 pass |

The control is weaker than a finished run. It was stopped after one iteration, and the same flip at ρ 0.11 stalled in
the integration and was stopped after 42 min.

## Differences from the plan and the notes

1. "Harmonic 9 set to 0 gives SysM(7)'s equations" is false on a generic state (difference 2.4e+03). SysM(7) drops
   E₁₀, D₉′ and (CE)₁₀. It holds to 1.7e-71 when harmonic 9 is also unsourced, which is what the check tests.
2. The pass rule "full step ≤ 1e-8" can pass falsely. The plain Newton (`--modes=auto`) gave 7.5e-9, then 3.4e-6. A
   full step counts only at a tuned state.
3. P6_scope §2.1 lists the M = 7 ratio in A as −0.081. The multiprecision zeros give −0.083.
4. The M = 7 limit estimate 0.999989 was low by 1.2e-5.
5. AGENTS.md wants raw output in choptuik-large-d-raw; the task put it in out-360n. The records are only there.

## Not done

- r₁ in the normalization of the bars (ξ₁ = 0.15).
- Stale places outside the four the task listed, in `notes/P6_scope.md`:
  - summary: "No measured ratio lies inside (R)'s range";
  - summary: "M = 9 is blocked at level 5";
  - summary: "M = 9's zero is not reachable in double precision", its last sentence;
  - §4: the stage 1 and stage 2 rows.
- §2.5's third item, the re-tuning pattern, is not in the note. It is computable from the records (`retune.py`):
  |ΔF₃|, |ΔF₅|, |ΔF₇| = 0.135, 0.036, 0.053 of |F₉|, against 0.28 and 0.11 of |F₇| at M = 7. Numerical evidence; it
  does not repeat as is.

## Recommended tasks

- **Re-tuning pattern and stale summary.** Why: route 2 of §3 rests on it. Accept: a tracked script prints the ratios
  for M = 7 and M = 9 by one definition, and the three summary bullets agree with §2.7. Depends on: this branch.
- **r₁ at a common radius.** Why: δ₅ and δ₇ are compared at different radii. Accept: |δ₅(p₅)| recomputed in
  multiprecision at ρ 0.11 and 0.10 beside δ₇'s; fails if their ratio changes by more than 10% between the radii.

## Proposed findings row

Numerical evidence: the truncated M = 9 inner problem has a zero at A 2.7192041244, w/w_inf 0.99999944
(multiprecision). Its shift from M = 7 is -0.033 of the M = 7 shift in w and -0.051 in A, within the 1/4 of the first
instance of (R); the coupling per pair is 0.57 against 4.36. One zero, not certified.

## Proposed issue comment

M = 9 converges in multiprecision: (A, ω/ω∞) = (2.719204124, 0.999999444), with no nested levels. The increment from
M = 7 is −0.033 of the previous one in ω, so (R)'s first instance holds (numerical evidence, one zero). r₁^{[9]}(p₇) is
0.27 to 0.30 depending on the radius and is not in the normalization of the ξ₁ = 0.15 bars. Details: P6_scope.md §2.7.
