# The papers: what each claims, what still holds, and what to print

Audit of 2026-12-25 of the papers at f70a10564 (the echo-free paper at 59e56942c). Status words as in
[AGENTS.md](../AGENTS.md). "Read" says where the closest published work was read: L, R and W numbers are rows of
[LIT_REVIEW.md](LIT_REVIEW.md), and section 1 is its table of closest works. Nothing was read again for this audit. The
line numbers are those of the old texts ([math](https://github.com/nmoinvaz/choptuik-large-d/blob/f70a105644d920e262c93007ddc9cdfab6ada317/paper/math/main.tex),
[physics](https://github.com/nmoinvaz/choptuik-large-d/blob/f70a105644d920e262c93007ddc9cdfab6ada317/paper/physics/main.tex)).

## 1. The plan

**The certificates without a selection rule have overtaken the math paper.** Its main theorem is about a model with one
harmonic, at n ≥ e^62.5. The newer one is about Einstein's equations, at every D ≥ 200 and in the limit, and it needs no
selection rule and no summability theorem. So the math paper is built on the newer one, and the rule becomes one
section. It cannot vanish: the certificate says nothing about why the period is what it is, or about solutions outside
its balls.

### Paper 1, for mathematical relativity

*The echoing critical solution in every dimension D ≥ 200*

**Result.** In every dimension D ≥ 200 the Einstein–scalar equations have a discretely self-similar solution, analytic
from the center through the past light cone, its period tends to 1.643893745125357…, and from D = 2002 on it has exactly
one growing spherical mode.

| item | content | status |
|---|---|---|
| Theorem 1 | the limit problem has exactly one solution in an explicit ball, Δ∞ = 1.643893745125357514 ± 8.7×10⁻¹⁹ | certified, two programs |
| Theorem 2 | every real D ≥ 200 has one solution in an explicit ball, all on one branch that ends at Δ∞; for whole D it is a spacetime | certified, two programs |
| Theorem 3 | one growing spherical mode at every D ≥ 2002 and in the limit, where its rate is exactly 2, so 1/λ → 1/2 | certified, one program, reviewed |
| Theorem 4 | the limit problem has a second solution, Δ = 1.496022781007737 ± 5.3×10⁻¹⁶ | certified, two programs |
| Section "What selects the period" | the 1/D expansion fixes no period (Proposition), the rule by Stokes multipliers (Conjecture), its zeros with 1 to 7 harmonics and their limit | proved, conjecture, certified given Braaksma's theorem |
| Figure 1 | Δ against 1/(D − 2): the certified range, the computed values, the second solution | |
| Appendix | the map, the contraction, boxes of D, the count, the spacetime | |

**Left out:** the light-cone coefficient and its late orders, the programme of lemmas for M harmonics with Theorem B(1),
the proof of Theorem A by covering discs, the entire-function section, the twenty-two orders of the amplitude series.
They stay in `proof/` and `notes/`, which are complete. The Lean table shrinks to the files that the paper's statements
use.

### Paper 2, for gravitational physics

*Critical collapse from three to infinite dimensions*

**Result.** The echo period is known from D = 3.0000056 to 10⁵: it has one maximum (3.46676 at D = 3.76) and one minimum
(1.917 at D = 3.0011), and tends to 1.6438937; the exponent γ rises to 1/2; and the equations have at least seven
further echoing solutions.

| item | content |
|---|---|
| Figure 1 | Δ and γ of the critical solution over all D, with the published values |
| Figure 2 | the end near D = 3: the minimum and the rise below it |
| Figure 3 | the periods of the eight solutions against D |
| Table 1, Table 2 | values of Δ and γ; the eight solutions at two dimensions and in the limit, with their growing modes |
| text | one formula; the limits of Δ and γ by full solves; why the Choptuik form fails at large D and the Gundlach form does not; what is not decided at D = 3 |

**Left out:** the held-out tests at D ≤ 61 (the full solves to 10⁵ replace them), the nine closed forms, the free wave
and the inner region (Paper 1 has what is needed), the discussion of the next-to-leading-order condition (one
sentence), other matter (stays in `matter/`; it needs a paper of its own or none).

### Paper 3, for mathematical relativity

*Infinitely many smooth self-similar solutions of the Einstein–scalar equations in every dimension D ≥ 4.* Its content
stands as t5 leaves it. Only the form changes, to two columns.

**For Nathan to decide:** (a) whether the selection theorem for one harmonic gets a paper of its own later; (b) whether
"other matter" does; (c) the titles.

## 2. The math paper (`paper/math/main.tex`, 2547 lines)

| part (line) | claims | holds? | known in the field | verdict |
|---|---|---|---|---|
| Abstract, introduction (45–150) | the period is selected beyond all orders; Theorem B(1) at n ≥ e^89.75 | threshold wrong: e^62.5, distance e^41.12/n ([B_chain.md](../proof/B_chain.md) §0). "computed up to 67.77" is out of date | selection by Stokes multipliers in other problems: Kruskal–Segur, Combescot et al., Xie–Tanveer (read in full, LIT_REVIEW 6.2) | rewrite |
| Table of status (152) | status of 13 statements | three rows wrong: B(1), and M = 5 and 7 are missing | | drop |
| Prior work (178) | credits | right; lacks Leaver, Lanford, Guo–Hadžić–Jang–Schrecker, the radii-polynomial papers, Cadiot–Ionescu–Palasek | | rewrite from R1–R18, W1–W17 |
| Setting (209–285) | equations, numbers, scaling ansatz | equations hold; numbers out of date | equations: Choptuik 1993, Gundlach 1995; large-D scaling of time: Rozali–Way (§1, read in full) | shorten |
| Proposition 1 (293) | the 1/n expansion exists for every period and profile | holds, inside the ansatz | leading order: Ecker–Ecker–Grumiller 2026 (R5); all orders not found | keep, proof in the appendix |
| Remark on their next order (343) | their condition does not fix Δ | holds | theirs, R5; used by Lai–Wen (§1) | one sentence |
| Proposition 2 (383) | free wave by ₂F₁, coefficient C(n, s) | holds | Gauss's connection formula; D = 4 in Donninger 2009 (§1, read) | move to a note |
| Propositions 3, 4 (436–616) | transport of the fast mode; late orders give C(n, s) | hold | standard late-order analysis: Dingle, Chapman–King–Adams, Paris (§1) | move to a note |
| Inner equations (623) | n-free system | holds | Rozali–Way (2.8), and they saw the heat-equation form | one sentence, cited |
| Linear inner problem, multipliers (658–735) | Weber's equation; definition of S_ν | holds | Weber; Costin 1998 for the multipliers (R9, in part) | keep the definition only |
| Conjecture 1 (738) | the limit solution is where every S_ν vanishes | still a conjecture. Support is stronger: the M-harmonic zeros of the closed series converge to the certified solution ([A_all_truncation2.md](../proof/A_all_truncation2.md)) | the same mechanism for fluids: Clark–Pimentel 2026 (L24, read) | keep, one page with its evidence |
| Proposition 5, corollary (811, 895) | exact rate 2; γ∞ = 1/2 given the conjecture and two more hypotheses | rate 2 holds. The corollary's hypotheses are now theorems in the all-harmonics problem ([A_all_modes_box.md](../proof/A_all_modes_box.md)) | 1/2 by a heuristic: Rozali–Way | keep as part of Theorem 3, unconditional there |
| Selection theorem, lemmas B1–B8 (920–1380) | reduction to lemmas | hold; the table's thresholds are out of date (1015–1021) | method: Xie–Tanveer; Baldomá et al. (the latter unread, LIT_REVIEW §2 C9) | move to a note |
| Status of B(1) (1383) | certified for n ≥ e^89.75, within e^67.84/n | wrong numbers, as above | ours, a model | one sentence |
| Gap (b), the tail (1417) | open | superseded: the all-harmonics certificate needs no such lemma; for the rule itself still open | | drop |
| Theorem A, M = 1 (1458–1950) | one simple zero in a box | holds. Two numbers wrong: the branch point is at angle −2.2043 (1802, printed −2.1198), and the control discs are at distance 4.67 (1888, printed 5.12) from it ([A_certify.md](../proof/A_certify.md) 12.1, table of controls); the 5.7 of the innermost row (1884) was not checked again | method: Baldomá–Capiński–Guardia–Seara | result in one table row, proof stays in the note |
| Three harmonics; not claimed (1959, 1974) | "Theorem A(M = 7) itself is not claimed" | wrong now: M = 5 and M = 7 are certified and reviewed ([A_lemmas_M.md](../proof/A_lemmas_M.md) 6.1, 6.2) | | replace by the table row |
| Entire function (1985–2112) | S₁ is numerically entire; σ₁ enclosed | holds | | move to a note |
| Numerical evidence (2115–2288) | S₁'s zero at 0.999975 to 1.00005 of ω∞, orders 13 to 22 | holds, but it was the evidence for Δ∞ from D = ∞ alone, and Theorem 1 now gives 18 digits | | two sentences |
| Table and figure of the brackets (2186, 2206) | estimates by order | hold | | drop |
| Other matter (2290) | pointer | | | drop |
| Outlook (2297) | five steps, among them a proof at one large D and M = 5 | items 2 and 5 are done | | rewrite |
| Computations and checks (2326) | | must describe the new programs | | rewrite |
| Lean appendix (2359) | table of lemmas | holds for the old lemmas; new: the step from the stored bounds to the branch over D ≥ 200 (F1039) | | keep what the new theorems use |

## 3. The physics paper (`paper/physics/main.tex`, 960 lines)

| part (line) | claims | holds? | known in the field | verdict |
|---|---|---|---|---|
| Abstract, introduction (28–107) | 1199 points to D 67.77, γ to D 61; limit from D ≤ 8000 | out of date: 2728 points from 3.0000056 to 10⁵; γ to D 32,000 | numerics to D 14 by five groups, D 3.05 to 5.5 by Ecker et al., to D 200 by Ecker–Ecker–Grumiller (arXiv:2611.07007, L13) | rewrite |
| Figure of the echo (109) | shape at D 4 to 60 | holds | square wave at D 4: Choptuik, Gundlach | drop, or one panel |
| Equations, method, checks (122–190) | the double-double solver in the Choptuik form | holds to D 245.64; above it the Gundlach form is used | equations and constraint step: Gundlach 1995, 1997 (R2, R3; L1), also Ecker et al. 2026 (32e); multiple shooting is standard | shorten to one paragraph and a table of checks |
| Formula, coefficients (195–238) | one rational function for D ≥ 4 | holds to 5.8×10⁻⁸. One Chebyshev series of 57 terms now covers D 3.02 to 5×10⁴ | no earlier formula for Δ found; for γ Bland et al. 2005 | one formula, coefficients in the repository |
| Table of values (241) | D 4 to 60 and ∞ | holds; "to 5×10⁻⁷" for γ∞ is now 3×10⁻²⁴ ([GAMMA.md](../GAMMA.md) 1.2) | | new table |
| Figure of Δ and γ (266) | | holds, short range | | redraw over all D |
| Comparison with published values (274) | 6×10⁻⁵ at D 5 is resolution | holds | | one sentence; γ and Δ points in Figure 1 |
| Low D (within 274–305) | lowest converged D 3.04315 | wrong now: 3.0000056 ([RT_LOW_END.md](RT_LOW_END.md)) | the question: Ecker et al. (E1), Bland's thesis (B2) | new section |
| Physical reading (305) | words | holds | | drop |
| Held-out tests, table, figure (319–353) | analytic in 1/D | holds; superseded by full solves to 10⁵ and by Theorem 2 of Paper 1 above D 200 | | two sentences |
| Limit and its error, full solves (355–408) | 1.643893745125357513722869 ± 5.9×10⁻²⁴ | holds (numerical evidence, spread over fits), inside the certified ball | 1.6439: Ecker–Ecker–Grumiller (L13) | one paragraph |
| Δ → 0 (410) | a power law is excluded, a logarithm is not | superseded: Paper 1 proves the limit of this branch | the conjecture is theirs (R5), and L13 gives it up | one sentence |
| Closed forms (421, table) | nine are excluded | holds | | drop |
| γ → 1/2 (455, figure) | to 5×10⁻⁷ from D ≤ 61 | out of date: 35 form-S values, D 74 to 32,000, and 39 above D 61 with the dd ones (21 on 2026-12-25; 14 added in 059dbfb92; `hp/data/gamma_all.csv`) | Rozali–Way's heuristic; "arguments suggest", R5 | one paragraph |
| Large-D picture (486–689) | scaling, free wave, inner region, r²-shift, rule | the threshold e^89.75 (645) is e^62.5; the rest holds | Rozali–Way for the inner region | drop; one paragraph pointing to Paper 1 |
| Next-to-leading-order condition (691) | does not select Δ | holds | theirs | one sentence |
| Other matter (711–826, table) | axion–dilaton γ → 1/2; σ-model fold at D 8.5444; ℓ = 1 undecided | holds as dated | axion–dilaton, σ-model solutions: published for D = 4 (Hirschmann–Eardley and others) | move to a note |
| Discussion (828) | "we assume" one unstable mode; its uniqueness in the limit is open | out of date: certified in the limit and for D ≥ 2002 | count at D = 4: Gundlach 1997, numerical (L1) | rewrite |
| Missing | the further solutions, their modes, their crossings ([ECHO_LADDER.md](ECHO_LADDER.md)) | numerical evidence | one second solution in five-dimensional vacuum: Bizoń–Chmaj–Schmidt (L19). For the scalar none found (LIT_REVIEW, addendum of 2026-12-24) | new section |
| Acknowledgments (883) | text approved by Nathan | | | keep word for word |

## 4. The echo-free paper (`paper/echofree/main.tex`)

Its referee found no false theorem, and the corrections are in. Theorems 1 to 3 agree with F1038, F1041 and F1068, which
removes the exceptions that F1042 left.

| part | holds? | known in the field | verdict |
|---|---|---|---|
| Theorem 1, whole D ≥ 4 | proved for D ≤ 6, computer-assisted above; two programs | two members at D = 4: Brady et al. 2002 (read); the plan of proof: Merle et al., Buckmaster et al. (abstracts and the places cited) | keep |
| Theorem 2, one member per large m | proved | the spacing at D = ∞ is seen, not derived, by Clark–Pimentel (read in part) | keep |
| Theorem 3, real D | proved, upper end computer-assisted | | keep |
| Proposition 2.1, the plane system | checked symbolically | Christodoulou 1994 (not read), Brady 1995, Zhao 2015 (read in part) have the family | keep as setting, credited |
| Section 3, why it holds | right | | keep |
| Figures 1, 2; Table 1; Table 2 | right after the referee's corrections | | redraw at column width |
| Growing modes | numerical, 27 cases | same pattern for fluids: Clark–Pimentel | keep |
| Appendices | right | normal forms: Poincaré, Dulac (from a textbook, sections to be named) | keep; break wide displays |

## 5. Discrepancies outside the papers

- **README, Theorem B(1):** its table of main results says n ≥ e^65, and its table of statements and the text say
  e^62.5, which is B1_ustar.md's threshold.
- **README, γ in the limit:** the table of values says 3×10⁻²³ for γ. [GAMMA.md](../GAMMA.md) 1.2 has 10⁻²³ for λ, so
  about 3×10⁻²⁴ for γ.
- **A_all_spacetime.md, 6:** its comparison table is older than the boxes: "this route gives one n, or a range by
  continuation that is not done".
- **A_finite_D.md, 5:** items 1, 8 and 9 give D = 279.8 as the lowest certified dimension and a growing-mode bound
  without a value. Both are out of date by its own section 6 and by A_all_modes_box.md.
- **ECHO_LADDER.md, 11:** "Below D 45 solutions 3 to 7 are not solved" contradicts its verdict (the third to 13.8, the
  fourth to 30).
