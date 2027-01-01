# REPORT: #1335 independent review (vector modes, tensor wording, slope, count note)

Machine dh370-fedora, branch `wip/i1335-vecreview`, worktree `/home/nathan/Worktrees/choptuik-large-d/vecreview`.
Start about 2027-01-01 05:02 UTC, last reading 05:53 UTC (`date -u`). Logs: `/home/nathan/Source/out-vecreview/r1` to `r4`.

## Verdict

| part | verdict |
|---|---|
| A vector modes at D = ∞ | **stands** (proved modulo Theorem 4 and the class step); three sentences to add |
| B tensor wording in the paper | **stands**, four edits: which function has finite norm, "λ = −ℓ occurs", the class step, the abstract |
| C slope a₁ ∈ [2.5432, 3.5217] | **stands** as a statement about D → ∞; rerun exit 0; three edits (no e₁, identification, status word) |
| D count note, Props 1 to 3 | all three **correct**, each needs a sentence; the paper sentence may stand as an explanation of the weak count at D = ∞ with the statuses in the note's table, not as the reason for 2k − 1 at finite D |

Verdicts of A, B, C and D were sent to t5 as they settled. Proposed paper sentence for A: "Let D = ∞ and ℓ ≥ 2. Every vector
mode of finite norm on the first solution has Re λ ≤ 1 − ℓ, and λ = 1 − ℓ occurs." Status: proved modulo Theorem 4 and the
class step, as for the tensor Proposition; not covered: scalar type, ℓ = 1, finite D.

## Commits (branch tip 734be52d5 before the report commit)

| hash | title |
|---|---|
| 03864d2a0 | vector_review_ricci: check the vector equation on Tangherlini by brute force |
| c1c00851f | vector_review_rates: compare vector rates with the CSV on its own series code |
| c0b5c3e1f | A_all_modes_vector_review: review the vector rule, tensor, slope |
| a838e46b5 | why_review_css: check the no-echo weak-mode laws on own series |
| 4dbae3a6d | WHY_2K_MINUS_1_review: review Propositions 1 to 3 of the count note |
| b1074452f | notes: wrap the review notes and refresh the doc index |
| 8fb778668 | A_all_modes_vector_review: name the test-field rate s in the chain |
| 734be52d5 | WHY_2K_MINUS_1_review: correct the Proposition 1 residual to the log |

## Commands, exit codes, decisive lines

| command | exit | decisive line |
|---|---|---|
| `vector_review_ricci.py` | 0 | dR_ai over (J_a + m r^n A_a)/(2 r^n) = 1.00000000000 at 3 points for n = 2 and n = 3; ij part is one factor per point; ALL OK |
| `vector_review_ricci.py --mutate=sign`, `alpha`, `mass`, `eig` | 1 each | FAILED |
| `vector_review_rates.py first_inf.npz --J=36 --Mh=13` | 0 | l = 2, 3, 4: \|diff\| 8.5e-9 (even), 2.5e-10 (odd); map loses only the kernel |
| same, `--mutate=noE`, `shift`, `sign`, `scale` | 1 each | FAILED |
| `front_slope_cert.py run inf130.json --J=56 --M=41 --x=4/5 --k=2` (docstring form; `in/slope/inf130.json`) | 0 | a1 = +3.032452167583 ± 0.4892 (enclosure, rigorous); fit value inside, \|diff\| 2.3e-13; 263 s |
| same at `--J=48`, `--mutate=g` | 1 | a1 = 0.0758; the fit value is outside |
| same at `--J=48`, `--mutate=gauge` | 1 | a1 = 2.2276; the fit value is outside |
| `why_count.py identity` / `--mutate=field` | 0 / 1 | ratio 1.000000000000000 / 1.0189 |
| `why_count.py lemma` / `--mutate=curve` | 0 / 1 | P′ + AP + A′ = 0 / residual a k³/2 |
| `why_count.py speed` / `--mutate=law` | 0 / 1 | passing rate moves by 1.000000 r (solution 0) to 1.000095 r (solution 20) per unit of r / 1.010021 r to 1.010096 r at solutions 12 to 20 |
| `why_review_css.py` | 0 | Prop 1: 3.52e-18 (r 1.7, ν 1e-20, N ≤ 40); Prop 2: ν/(r₁ε) = 0.99979 and 1.00005 at ε = ±0.02 (N = 120, 240) |
| `why_review_css.py --mutate=weak` / `--mutate=law` | 1 / 1 | FAILED |
| `wrap_prose.py --since origin/main` | 0 | 0 of 460 files gained prose lines over 120 |
| `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`, `check_la_sites.py` (in solver/proof) | 0 each | 4735 links, 0 broken; 0 sites left |

What each ± is: the C half-width 0.489 is a rigorous enclosure; the ν/(r₁ε) deviation is a truncation error of the
coefficient extrapolation (2.1e-4 at N = 120/240 for ε = 0.02; at most 2.7e-5 at N = 240/480, `r3/own_css_prop2.log`), not a fit spread. The A rates are eigenvalues of a
truncated matrix (J = 36, |μ| ≤ 13) against the CSV, with threshold 1e-4 on |diff|.

## Shared machinery

`vector_review_rates.py` shares no code with `conv.py`, `mode_tensor.py` or `mode_vector.py`, but it uses the same pair of
equations at e = 0 (my derivation and the note's agree). It checks the series code, the class bookkeeping and the map, not the
pair. The pair at finite D is checked by `vector_review_ricci.py` on a vacuum background (Tangherlini) only; the step to the
scalar-field background is not checked by a program. `why_review_css.py` shares no code with `why_count.py`. Both use the
same equations (D0 of the review derives them independently) and the same kind of coefficient extrapolation for the misses.

## Not done

- No second implementation of Theorem 4 (the paper's table lists "none"). All of A, B and the tensor chain rest on it.
- No check of the class step (finite norm preserved under ∂_u, ω∂_θ at a smaller ρ′); I give the recursion-gain argument, not a proof.
- Proposition 2's convergence of ∫_C along the ends and the uniform error terms of step 4 are not proved by me; the
  numerical check covers the first solution only (the note's `speed` covers nine, to j = 20).
- Proposition 3 is linear algebra checked by hand only. The last bullet of section 6 of the count note (sign of the full
  miss at λ = 0 equals the sign of S′) was not re-derived.
- The finite-D count, hypothesis H and the oscillating-field tables were not recomputed.

## Anything wrong in the notes

1. Count note, opening paragraph: "its marginal rate is protected" reads as protecting the count at finite D; section 6 only
   protects the parity.
2. Count note, table row "every passage is upward": proved at ν = 0 only.
3. Paper, abstract: "all of them decay" (tensor modes) is stronger than the proposition (finite norm, D = ∞, ℓ fixed).
4. Paper: the Proposition on a₁ carries [certified] while FRONT_SLOPE.md says one implementation and one review, and the
   mutation r1 is not detected by the enclosure (exit 0). The note's text "no second implementation" is partly off: a float64
   independent discretization exists (`solver/newmath/review/front_slope/indep_a1.py`).
5. A_all_modes_shift.md / review2 G1 and G9: the class step ("smaller disc") is not shown; the paper's Limits section uses
   "analytic at the center".
6. A_all_modes_vector.md, section 6(c): the converse of the Proposition is not worked out. I did it (proof/A_all_modes_vector_review.md A.3): the
   defect is removable unless λ_v = 1 − l − iμω, which lies on Re λ = 1 − l.

## Proposed findings row (≤ 400 characters)

`#1335 review: vector rule at D = ∞ (Re λ ≤ 1 − ℓ, 1 − ℓ occurs), tensor wording, slope enclosure and the count note's three propositions checked independently. All stand, each with one to four sentences to add; proved modulo Theorem 4 and the class step; the count mechanism is proved at ν = 0 for CSS, numerical evidence for the global count. Theorem 4 has no second program.`

## Proposed issue comment

#1335 review is on `wip/i1335-vecreview` (tip in the report commit). Vector rule at D = ∞: stands, proved modulo Theorem 4 and the
class step; rates at ℓ = 2, 3, 4 agree with `mode_vector.csv` to 8.5e-9 on an independent series code, with controls that
fail. Tensor wording and the a₁ Proposition: stand, with edits listed in `proof/A_all_modes_vector_review.md`; the a₁ enclosure
reran to [2.5432, 3.5217], exit 0, both mutations exit 1. Count note: Propositions 1 to 3 correct with one sentence each;
`notes/WHY_2K_MINUS_1_review.md`.

## relations.csv

| id | what my result does | new wording |
|---|---|---|
| R027 | confirms (rerun exit 0, same enclosure) and sharpens the status | "… between 2.543 and 3.522 as D → ∞; certified with one implementation and one review, float64 cross-check" |
| R033 | unchanged, status numerical evidence; sharpens what is protected | add: "the parity of the count is protected along a smooth branch (proved for the discretized equations)" |
| R054 | confirms the chain (my class step and λ = s − ℓ convention) | add "of finite norm (χ = ψ/r^ℓ); D = ∞ limit equation, ℓ fixed; rests on Theorem 4" |
| R055 | confirms; sharpens | "Re λ ≤ 1 − ℓ for every vector mode of finite norm, and 1 − ℓ occurs (odd class); proved modulo Theorem 4 and the class step" |

New rows without an id (columns: id, topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, graph, source, asked):

1. , Growing modes, weak mode of a CSS solution at D = ∞, drift rate r near a solution r_j, "A second weak mode has rate ν = r_j (r − r_j) to first order: it passes from decay to growth at each solution, at the same speed as r.", law, proved, "no echo, D = ∞, simple zero of S", "first solution: ν/(r₁ε) = 1 within 2e-4; nine solutions within 1e-4 (`why_count.py speed`)", , , notes/WHY_2K_MINUS_1.md, 
2. , Growing modes, parity of the count of growing modes, smooth branch of a DSS solution in D, "The parity of the number of growing modes of the solution's own symmetry changes only at a fold or a branch point of the solution in D (a real Floquet multiplier +1 crossing); a complex pair can still cross.", law, proved, "discretized equations, own symmetry class", "linear algebra, bordered matrix", , , notes/WHY_2K_MINUS_1.md, 
