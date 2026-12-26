# The two old papers, item by item: what was new, and is there a paper left in it

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. The texts are `paper/math/main.tex` and
`paper/physics/main.tex` at commit f70a10564 (`git show f70a10564:paper/math/main.tex`). Each item is set against the
new papers in `paper/math` and `paper/physics` at 049a1ef69. [PAPERS_AUDIT.md](PAPERS_AUDIT.md) sections 2 and 3 say
which numbers of the old texts were wrong, and this note does not repeat them.

## Verdict

**No third paper.** What was new and still holds is already in the two new papers, except for a selection theorem in a
one-harmonic model and a few side results. The reasons are in section 3.

- *Print* means that the item is in one of the new papers. *Note* means that it holds and stays in the repository only.
  *Drop* means that it is wrong now, superseded or not ours.
- "Not found" means not found in the works that the row of [LIT_REVIEW.md](LIT_REVIEW.md) names, not that none exists.
  C1 to C10 are the claims of its section 2, and R and L are the rows of its tables. "No row" means that LIT_REVIEW.md
  has no verdict on the item, so it does not count as new here.

## 1. The math paper

| Item | New when written? | Where it stands now | Verdict |
|---|---|---|---|
| Equations, scaling at large n | No. Choptuik 1993, Gundlach 1995, and Rozali and Way 2018 for the scaling (C4, read in full). | paper/math, "The equations", in better variables | print, cited |
| Proposition 1: no order in 1/n restricts the period | In part: Ecker, Ecker and Grumiller have the leading order (C1, full text read). All orders not found. | paper/math, Proposition `prop:formal`, stated for the center series | print |
| Remark on the next-order condition of Ecker, Ecker and Grumiller | Our argument against their Eq. (20), a published statement (C8, read). Not a result of its own. | in neither paper; LARGE_D.md, "Relation to Ecker, Ecker & Grumiller" | note |
| Proposition 2: free wave, coefficient C(n, s) | The closed form for every n not found (C2), but it is Gauss's connection formula applied once. Donninger 2009 (read) has D = 4. | in neither paper; LARGE_D.md | note |
| Proposition 3: gravity carries the fast mode with a nonzero factor | Only as an application: C3 found no Stokes reading in the collapse literature. The step itself is a standard WKB transport. | in neither paper; LARGE_D.md | note |
| Proposition 4: the late orders give C(n, s) | Only as an application (C3). The computation is standard: Paris 2013 (read) has the analogous one, and Dingle's book is unread. | in neither paper; LARGE_D.md | note |
| Inner equations without n | No: Rozali and Way's Eq. (2.8) in other variables (C4, read in full). | paper/math, the limit D = ∞ of its equations | print, cited |
| Linear inner problem, definition of the multipliers | No: Weber's equation, and Costin 1998 for the constants (R9, statements read, proofs not). | paper/math defines a multiplier in one sentence | print, one sentence |
| Conjecture 1: the limit is where every multiplier vanishes | Yes as a rule for the scalar field, not found (C3; the list "Found in none", item 8). Clark and Pimentel 2026 (L24, read whole in [SELECTION_PRIOR.md](SELECTION_PRIOR.md)) have the same mechanism for fluids. | With M harmonics it is a proposition in paper/math (`prop:stokes`, given Braaksma's theorem). With all harmonics it cannot be stated yet, since the multipliers are not defined, and paper/math says so. | print, done |
| Proposition 5: exact growth rate 2 at D = ∞ | Yes for the echoing solution, not found (C5). Rozali and Way have the heuristic for scalar stars (read). | paper/math, Theorem `th:modes` and Eq. (heat) | print |
| Corollary: γ → 1/2 under three hypotheses | The value was expected by others (C5). | paper/math, Theorem `th:modes`, without the hypotheses | print |
| Theorem B(M), any M: selection reduced to lemmas | Method of Xie and Tanveer 2003 (read in full, LIT_REVIEW 6.2). No row for the M-harmonic statement beyond C9. | in neither paper; still conditional ([C_selection.md](../proof/C_selection.md) 13) | note |
| Theorem B(1): for n ≥ e^62.5 exactly one parameter in the box gives a solution analytic at the light cone, within e^41.12/n of the zero | Counted with "the certificate in the one-harmonic model" (addendum "the README's list of what is new"). No work with this statement was found, and the method is Xie and Tanveer's. | in neither paper; certified given Braaksma's theorem and reviewed ([B_chain.md](../proof/B_chain.md) 15 to 17, [B1_ustar.md](../proof/B1_ustar.md)) | note; reasons in section 3 |
| Gap (b), the harmonic tail | Not a result. | not needed by the all-harmonics certificate | drop |
| Theorem A(1), extended since to M = 3, 5, 7: one simple zero in a box | Same addendum. Baldomá, Capiński, Guardia and Seara 2023 enclose a Stokes constant and show that it is not zero (read for this note, section 4). They do not solve for a parameter at which it vanishes. | Existence and the periods are in paper/math (Theorem `th:trunc`, Table `tab:trunc`), by another proof. Uniqueness in the box and simplicity are in [A_lemmas_M.md](../proof/A_lemmas_M.md) 6 only. | print the existence, note the rest |
| "First rigorous echo period" | No: Reiterer and Trubowitz enclose it at D = 4 (C10, contradicted). | paper/math credits them | drop |
| The multiplier as an entire function of A² | No row. Numerical, on 22 coefficients. | in neither paper; [D_entire.md](../proof/D_entire.md) | note |
| Lemma: enclosure of the coefficient σ₁ | No row. Certified, not reviewed. | in neither paper; D_entire.md 6 | note |
| Evidence: Δ∞ = 1.64387 ± 0.00006 (a range of estimators) from D = ∞ alone | Yes then (C6, and the same addendum). Ecker, Ecker and Grumiller have 1.6439 from D ≤ 200 since (L13, read). | superseded by the certified 18 digits of paper/math | drop |
| Sequence of truncated periods, M = 1 to 7 | As the row above. | paper/math, Table `tab:trunc`, to M = 15 and certified | print |
| Outlook, table of status, Lean table | Not results. | rewritten or cut | drop |

## 2. The physics paper

| Item | New when written? | Where it stands now | Verdict |
|---|---|---|---|
| Δ(D) and γ(D) to D = 61 | Yes: no computation above D = 14 found then (C6). L13 (read) has Δ to D = 200 since. | paper/physics, from D = 3.0000056 to 10⁵ | print |
| One formula for D ≥ 4 | For Δ none found, and for γ Bland et al. 2005 have an exponential (the addendum "the README's list of what is new"). | paper/physics, Appendix `app:formula` | print |
| Comparison with published values, D = 5 | Not a claim of novelty (C7). | paper/physics, "Computations and checks" | print, one item |
| Shape of the echo, profile numbers | Not claimed as new. Ecker, Ecker and Grumiller have since printed the same closed form for the large-D profile (Eq. (16) of L13; LIT_REVIEW addendum of 2026-11-08). | in neither paper; [EEG_PROFILE.md](EEG_PROFILE.md) | note |
| Physical reading (fine-tuning per echo) | No row. Two divisions. | paper/physics, two sentences | print |
| Held-out tests, analytic in 1/D | No row. A check of the fits. | superseded by solves to D = 10⁵ and by the certified branch for D ≥ 200 | drop |
| The limit Δ∞ from full solves | Yes then (C6); L13 has four decimals since. | paper/physics, Eq. (limit) | print |
| Δ → 0 is excluded as a power law | Answers a published conjecture (C6). Its authors gave it up in L13. | superseded by the theorem of paper/math | drop |
| Nine closed forms excluded | No row. A negative search. | in neither paper; [CLOSED_FORMS.md](CLOSED_FORMS.md) | note |
| γ → 1/2 numerically | The value was expected by others (C5, C6). | paper/physics, Eq. (lambda), to D = 32,000 | print |
| The large-D picture, and the selection rule in words | As in section 1. | paper/math, "What selects the period" | print there only |
| First 1/n coefficient of the growth rate, with M harmonics | No row for the method. | the fitted 3.0324521676 is in paper/physics; [FIRST_ORDER.md](FIRST_ORDER.md) has 3.023 at M = 5 | note |
| Axion–dilaton and complex scalar: γ to D = 80, ω∞ from a zero of the multiplier | No row in LIT_REVIEW.md with a verdict: K7 is the closest work, read in part. [LITERATURE.md](../matter/LITERATURE.md) found no large-D study of these models. | in neither paper; [CSS.md](../matter/CSS.md) | note; see section 3 |
| σ-model: a fold at D = 8.5444 | No row on it. | in neither paper; [SIGMA.md](../matter/SIGMA.md) | note |
| Scalar with ℓ = 1 to D = 23 | No row on it, and undecided. | in neither paper; [ELL.md](../matter/ELL.md) | note |
| Mode count at D = 30, 45, 61 | No row on numerical counts above D = 4. Gundlach 1997 has D = 4 (L1), and no proof was found at any D (the list "Found in none", item 4). | paper/physics, "More echoing solutions"; proved for D ≥ 2002 in paper/math | print |

## 3. Why there is no third paper

Three things are left in neither new paper that might carry one. None does.

1. **Theorem A(M), M = 1, 3, 5, 7.** Its main content, that a selected solution exists and has a known period, is now
   Theorem `th:trunc` of paper/math, for every odd M and without Braaksma's theorem. What is left is that the zero is
   unique in a small box and simple. At M = 1 the box has half-width 10⁻⁹. That is one sentence.
2. **Theorem B(1).** It is the only proof here that links "analytic at the light cone" to "the multiplier vanishes" at
   finite n. But it is a statement about a model, for these reasons:
   - The model keeps one harmonic. Its period is 2.1157, which is 29% above the true limit.
   - It needs n ≥ e^62.5, about 1.4×10²⁷, and it assumes Braaksma's theorem.
   - The new paper has the solution of the full equations for every D ≥ 200, so nothing about the echoing solution
     itself depends on Theorem B(1).
   - The method is Xie and Tanveer's. The version with three harmonics is conditional
     ([B7_M3.md](../proof/B7_M3.md)), and the one with all harmonics cannot be stated yet.
3. **The rule as a conjecture for all harmonics.** paper/math already says what is known and what is missing: a
   definition of the multipliers. A paper around it would repeat that section.

A paper of these three would have one theorem, about a model far from any dimension of interest, and a conjecture
that it cannot state exactly. Its introduction would have to explain why the reader should not read paper/math instead.

**What would change this.** Any one of these would:
- a definition of the multipliers for the full system, with a proof that they vanish exactly when the center series
  converges;
- Theorem B(M) for every M with a threshold that does not grow with M;
- the same theorem for the axion–dilaton. Its continuously self-similar solution has one harmonic only, so nothing is
  cut, and the argument of `prop:stokes` should apply to the real equations (*inferred*, not worked out). There the
  zero of the multiplier gives ω∞ = 3.1998939, and solves to D = 80 extrapolate to 3.1994 (*numerical evidence*,
  CSS.md 7). This looks like the best start for a paper on selection.

## 4. Read for this note

**I. Baldomá, M. Capiński, M. Guardia, T. M. Seara**, *Breakdown of heteroclinic connections in the analytic Hopf-zero
singularity: rigorous computation of the Stokes constant*, arXiv:2206.13840, J. Nonlinear Sci. 33 (2023). LIT_REVIEW.md
C9 has it as unread. Read in the TeX: the abstract, the introduction, the inner equation, the plan and the algorithm of
the method. Not read: the proofs.

- *What it has:* a computer-assisted enclosure of the Stokes constant Θ of an inner equation. A fixed-point argument
  gives the two solutions on an explicit half-line, and their difference there encloses Θ. Two examples have Θ ≠ 0.
- *What the parts read do not have:* a parameter at which the constant vanishes, or a constant for a periodic unknown.
- *For C9:* its claim is that neither template treats an unknown of two variables that is periodic in one. That also
  holds for this paper, as far as read: the inner equation is a system of two ordinary differential equations.

One web search each for a certified zero of a Stokes constant and for the theorem behind `prop:stokes` found nothing
closer. That is too little to support a claim.

## 5. For the new papers and the notes

Nothing false was found in `paper/math`, `paper/physics` or `paper/echofree`. They were compared with the old texts
here, not refereed again. Three points:

1. **paper/math, after Table `tab:trunc`:** "For M < 135 the solution is shown to be unique only within the small ball
   of its computation." For M = 1, 3, 5 and 7 more is certified. Proposed addition: "For M ≤ 7, given Braaksma's
   theorem, the multipliers have exactly one zero in an explicit box of the center data, and it is simple~\cite{repo}."
2. **paper/math, Proposition `prop:stokes`:** Costin 1998 (R9) is not cited. He relates a vanishing Stokes constant to
   an analytic Borel transform, the closest statement that LIT_REVIEW.md has. One clause would credit him.
3. **[A_every_M.md](../proof/A_every_M.md), table in its verdict:** it says that nothing is certified at 44 values of M
   between 41 and 133. [A_all_truncation.md](../proof/A_all_truncation.md) 9.2 has a run at every odd M up to 181, so
   that row is out of date.

Theorem B(1) could be one more sentence in paper/math, in the paragraph that begins "With all harmonics the two halves
of this picture do not meet yet": "In the one-harmonic system the link is proved at finite n too, for n ≥ e^62.5: near
the zero of the multiplier exactly one solution is analytic at the light cone~\cite{repo}." It would need the words
"given Braaksma's theorem". I would leave it out, since the reader gains little from it.
