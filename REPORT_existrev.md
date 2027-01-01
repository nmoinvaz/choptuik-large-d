# REPORT: independent review of the first certified piece for solution 2 at D = 4 (#1326)

Machine dh370-fedora. Branch wip/i1326-existrev (from wip/i1326-exist2 at 58e9fcc23). Started 2027-01-01 06:49 UTC, report written
2027-01-01 09:05 UTC (cap 14:49). Review: `notes/SECOND_EXISTENCE_D4_review.md`.

## Verdict

- **Claim A (defect 9.7e-27 on the ellipse in all 140 windows, closing 1.1e-30): stands.** My own python-flint evaluation (ray ODEs, no
  cone functions, 700 bits) at 10 sample points in each of windows 40, 105, 128 and 140 and 3 in window 1 is below the note's bounds everywhere; window 105 is at
  53% (q) and 82% (W) of the bound. It is a sampled check, not a second enclosure. The closing error was not recomputed.
- **Claim B (tail bound 5.4e-6 for degree above 400): stands with a sentence.** The inequality, the ellipse schedule (margin +0.0027), signs
  and order of composition are right. Needed: the bound is a float margin argument (1e-9 per operation, not directed rounding); the identification
  of B̄ with DN is tested at one state only; Z₁ uses the float majorant and the note's two numbers for the tail part of Z₁ (5e-3, 3e-4) disagree.
  Float64 runs of the linearized flow never exceed the bound but **cannot show sharpness**: their sup grows as e^(0.21 n), which is roundoff times cosh(0.22 n).
- **From claims to a proof: gaps.** Steps 1 (flow to field equations, backward direction), 6, 7, 8 are open; Lemma 3 and the term identification are a
  page each; the rest is proved or standard (table in section 4 of the review).
- **K₂, T-part:** estimated, not computed: about 10⁴ L, two orders below 2L/ρ. **Cost:** 90 CPU hours is a sound count of what the note describes, at
  the lower end; 90 to 500 hours if S is as large as the published one (140 groups fail, 280 pass by 1.2).

## Commits (wip/i1326-existrev, tip f5f588227 before the report commit)

547b1a3b5 solver/rt sympy equations; bb4f3b3eb notes flow derivation; c4d77a516 flow right-hand side; 25ff1e5c0 defect by ray ODEs; c4abc9372 clock
comparison; b403f98cc linearized flow; 4be9e7b70 claim A; 671281771 claim B, lemma status, K₂, cost; 8ab25dfb1 fix list and programs; f5f588227
integral of W and indexes. Raw: `choptuik-large-d-raw2` folder `I1326-existrev-dh370` (10e55686).

## Commands, exit codes, decisive line

| command (solver/rt) | exit | decisive line |
|---|---|---|
| `exrev_eqs.py` / `--mutate=sign` / `--mutate=mass` | 0 / 1 / 1 | E6 r_uv ok |
| `exrev_flow.py` / `aeq` / `mass` / `nq` / `wp` | 0 / 1 / 1 / 1 / 1 | N_q 2.6e-11, N_W 3.2e-11 |
| `exrev_defect.py windows.json --windows 1` / `coef` / `sign` / `window` / `mass` | 0 / 1 / 1 / 1 / 1 | window 1: q 2.6e-32, W 3.6e-33 |
| `exrev_defect.py` windows 40, 105, 128, 140 | 0 | window 105: q 8.5e-30 (bound 1.6e-29), W 1.8e-29 (2.2e-29) |
| `exrev_eta.py` / `--mutate=T` | 0 / 1 | margin +0.002731 / −0.0493 |
| `exrev_lemma1.py` / `amp` / `small` | 0 / 1 / 1 | ratio 0.027 (planted e 1e-8 to 1e-2); amp 1.124, small 1.408 |
| `exrev_tail.py --k 401 --n 460 --dt 0.0051` / `sign` / `semi` | 0 / 1 / 1 | lin_err 1.7e-3; sign 2.2e5 |
| `exrev_tail.py --k 351,376 --n 370..420` | 0 | sup 1e-11 (n 370) to 5e-7 (n 420) vs bound 1.6e-2 |
| `exrev_tloss.py` / `--mutate=sign` | 0 / 1 | norm × gap 3.3 to 4.0 |
| `wrap_prose.py --since origin/main` | 0 | 0 of 457 files gained lines |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_la_sites.py`, `check_csv_makers.py` | 0 each | 0 broken of 4697 links; 0 left |

## Forecast scored (`forecast.md`)

| item | predicted | got |
|---|---|---|
| dump of 5 windows | 30 to 60 min | about 13 min |
| defect, window 128 | 90 min for 18 points; result 1e-28 to 5e-27 | 361 s for 10 points; 3.9e-30 and 3.6e-29, below my range (low) |
| tail k 401, n 460 | closing ≤ 1e-3; sup 1e-7 to 3e-6 | closing 4.0e-3 at dt 0.0051 (2.3e-4 at 0.0025): missed; sup 1.1e-6 in range, but noise |
| tail k 450, n 520, dt 0.0025 | 2e-9 to 1e-8 | 4.6e-6, 1e-5: missed, roundoff noise |

## Not done

- Step 1 backward direction, steps 6 to 8 (not in the note either).
- The T-part of K₂ is an estimate; `cone_ball`'s L was not mapped.
- No high-precision (106-bit) run of the tail flow, so no sharpness number for the bound.
- Claim A is sampled at 43 points of 5 of 140 windows; the closing error 1.1e-30 was not recomputed.
- Directed rounding in `cone_tail.py` not checked beyond reading it.

## Wrong or inconsistent in the note

1. Statement 2 gives 5e-3 for the tail part of Z₁ and the section-2 table 3e-4.
2. The estimate of 90 hours does not say how the triples are counted and is at the lower end of a range of 90 to 500 hours.
3. The "T ≠ Δ/2" gauge fact is not in the note's summary: Δ/2 = T − ∫W(σ, 0) dσ (checked numerically here to 1.3e-6).

## Relations

No row of relations.csv is confirmed or refuted. Proposed row (no id): topic "Existence of solution 2", thing_a "orbit of solution 2 at D = 4 as a
solution of the light-ray flow", thing_b "defect on a complex ellipse", relation "defect 9.7e-27 in 140 windows, checked at 43 points by an independent
evaluation", kind equality, status numerical evidence.

## Proposed findings row (status word: numerical evidence)

Independent review of SECOND_EXISTENCE_D4: claim A (defect ≤ 9.7e-27) reproduced at 43 points in 5 windows by ray ODEs in 700-bit arithmetic; claim B
(tail ≤ 5.4e-6 above degree 400) not contradicted by float64 runs, which cannot test sharpness. Gaps: flow-to-spacetime equivalence, K₂ T-part.

## Proposed issue comment

Review of the first certified piece done (notes/SECOND_EXISTENCE_D4_review.md on wip/i1326-existrev). A stands: my own defect evaluation (ray ODEs, 700 bits)
is below the bounds at all sampled points, within 1.2× in window 105. B stands with a sentence (float margin, one-state identification of the comparison
flow, Z₁ tail 5e-3 vs 3e-4). Open: flow/field-equation equivalence, steps 6 to 8, K₂ T-part (estimated 10⁴ L against 2L/ρ), cost 90 to 500 h.
