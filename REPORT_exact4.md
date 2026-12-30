# REPORT: #1335, can a Newton-Kantorovich existence proof close at D = 4 and below?

Branch `wip/i1335-exact4`, tip given at the end. Note: `notes/EXISTENCE_LOW_D.md`. Raw: `I1335-exact4-dh610/` (raw
commits e9b7d6b1, 42dbc152). Everything is numerical evidence in float64 or ordinary precision, **not a proof**.

## Verdict

- **Cone route (Hernanz, our measured S, K₂): closes in the measured sense at every D tested.** Degree 87 (D 4), 95
  (3.8), 120–122 (3.5), 122–124 (3.46) for 4 S² K₂ ε ≤ 1; 99–100, 106, 125–127, 125–127 for a lift residual of 1e-10.
  Two numbers per cell are two fit choices, not an error bar. S and K₂ are measured (S 250× and K₂ 3×10⁸× below his
  majorants), so this is not his proof at lower D; with his majorants the degree is 352 at D 4, and his majorants for
  real D are not derived.
- **RT route (Fourier × Chebyshev): does not close on any grid that fits in 24 GB.** Whole-space Z is 3.5–5.5 on 24x81,
  48x81 and 20x161 (best 1.284 at 48x41, which cuts the Chebyshev tail at n = 40). Estimated closing size: L = 2×10⁴–4×10⁴
  unknowns, 39–142 GB, 1–8 CPU hours per block (extrapolated from two timings, not run).
- **Real D:** semilinear with bounded operators for 3 < D < 4, with ‖A_{k−2}‖ = 1/(D − 3) (2.17 at 3.46) and a
  coefficient k/(k − 1) (3.17); both diverge as D → 3 (*checked symbolically*).
- **Radius 4e-11 with three x-derivatives (light ring):** not settled by numbers. Weight factor (6/κ₂)⁶ e⁻⁶ = 1.8×10⁶
  turns it into about 2×10⁻¹⁷ in the weighted norm; the cone orbit's decay (0.44–0.51) leaves room. *Conditional* on a
  certified cone closing.

## Commits (17, linear, none on main)

`16bc3039d` cone_realD_check; `f0074157d` cone_core; `4fff52e19` cone_guess, cone_orbit; `474b6e61f`, `7d59c6a07`
cone_closing; `d0f9c4ebe` cone_delta; `a23d8b7fe`, `f82c947c7` cone_extrap; `609a0b874` rt_nk_test.py;
`1c1a6ed4d` block ladder, decay, plot; `a06ec96ca` operator table; `0e2645b82` --profile; `ca9e0109d` nojump control;
`d9bcd9d1c` cone_T_h; `487bdb002` cone_arb_cost; `d8e166e9d` profile rows; `5aa8c29ec` the note.
The scripts `solver/rt/cone_*.py` are our own implementation of the objects in Hernanz's text (his programs were not run).

## Commands, exit codes, decisive lines (from `solver/rt`)

| Command | Exit | Decisive line |
|---|---|---|
| `rt_nk_test.py planted` | 0 | Z 0.367, r₋ 4.82e-4 ≥ true distance 3.0e-4 |
| `planted --mutate=normF` | 1 | r₋ 2.17e-5 < 3.0e-4 |
| `planted --mutate=quad` | 1 | r₋ none, Y 6.29e-2 |
| `planted --dist=0 --ytol=1e-9 [--mutate=move]` | 0 / 1 | Y 0 / Y 1.09e-6 above 1e-9 |
| `rt_nk_test.py nk` 24x41 `--blocks 6:35`, none / `coef` / `move` / `small` | 1 each | Z 14.2 (Y 2.06e-2) / Y 1.16e-1 / Y 2.06e-2 / Z 530 |
| `cone_orbit.py` restart / `--mutate=nojump` | 0 / 1 | max\|R\| 4.2e-14 / "Newton stopped: ... NaNs" |
| `cone_T_h.py` / `--mutate=power` | 0 / 1 | T* − ref −5.6e-12 / −8.0e-11 |
| `cone_delta.py` D 4, 3.8, 3.6, 3.5; sign, twice, centre | 0; 1 each | diff ≤ 3e-10 |
| `cone_extrap.py --selftest` / `--mutate=rate` | 0 / 1 | planted n recovered / FAIL |
| `cone_realD_check.py` | 0 | largest residual 4e-40; each of 7 mutations exits 1 |
| `plot_rt_nk_z.py --check` | 0 | rt_nk_z.svg is current |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_la_sites.py`, `check_csv_makers.py` | 0 each | 0 over 120; 0 broken of 3447; check: pass; 0 left; 998 CSVs named |

## Not done

- No arb or interval certificate was built; only timings of a 162×162 arb product and inverse (`cone_arb_cost.py`).
- Z at the closing block of the RT route was not run (needs 39 GB or more).
- The cone route was not measured at k₁ = 300 or degree 352, nor in multiprecision (float64 floor 1e-13); n for 1e-10 and
  1e-20 are extrapolated from n ≤ 60.
- D 3.8 and 3.46 were not run on the RT route; the 1.284 floor at 48x41 has no established cause (a dealiased Jacobian
  would test it).
- Hernanz's majorants for real D (K₂ and Z₁ below D 4) are not derived.
- Peak memory was not recorded for the 24x81 and 48x41 runs.

## Discrepancies and corrections

1. Our S, K₂, Z₁ at D 4 do not equal his (7.84e5, 2.5e9, 3.11e-2 at k₁ = 300): his are majorants, ours measurements. The
   "must come out as his" check cannot be met that way.
2. The 1e-6 coefficient-move control does not fire through Y on real data: Y is the truncation, above 1e-6, and every
   real block fails through Z first. It fires only in `planted` with `--dist=0 --ytol=1e-9`.
3. A mid-run reading "Z < 1 near Nb 120" (from K 6, Nb 50–70) was not confirmed: on 20x161, K 8, Z stays 3.509 for Nb 100
   and 120 (3.514 at 140). Corrected in the note and in `forecast.md`.
4. The first version of the note held figures written from memory (W rates, Δ digits, 3.5 leak columns, planted numbers);
   all were checked against the files and corrected before the commit.
5. `r3/` is void (Nyquist-column artefact in the K ladder).

## Proposed findings row (≤400 chars)

*Numerical evidence*: RT whole-space Z stays 3.5–5.5 on 24x81, 48x81, 20x161 (D 4 and 3.5); closing needs L ≈ 2–4×10⁴ unknowns (extrapolated). The cone route closes in the measured sense at degree 87 (D 4) to 122 (D 3.46) with measured S, K₂ (his majorants: 352 at D 4). Real-D operators stay bounded for 3 < D < 4 (*checked symbolically*).

## Proposed issue comment

#1335: no closing test passes rigorously, and none is a proof. Measured (float64): the Hernanz cone route reaches 4 S² K₂ ε ≤ 1
at degree 87 (D 4), 95 (3.8), 120–122 (3.5), 122–124 (3.46); his rigorous majorants at D 4 are 250× (S) and 3×10⁸× (K₂)
larger, giving degree 352. The Fourier × Chebyshev route has whole-space Z of 3.5–5.5 on every grid that fits in 24 GB;
a closing block is estimated at 2–4×10⁴ unknowns, 39–142 GB. The real-D equations stay semilinear with bounded operators
for 3 < D < 4 (norm 1/(D − 3)). Details: notes/EXISTENCE_LOW_D.md, branch wip/i1335-exact4, raw folder I1335-exact4-dh610.
