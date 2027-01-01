# Prior work for the paper on the reversals of the field (#1326)

## Verdict

At D = 4 the reversal is in print: Christodoulou 1994, Theorem 3.1, the straight line at k^2 = 1/3. The picture of long
stays joined by a turnover is in print for the gravitating sigma model (Lechner et al. 2002). The exact reversal in
every D, and a singularity at complex time with residue 1/sqrt(D - 1), were not found.

"Not found" is about the texts read and the searches logged. It is not a statement about all of the literature.

## Per claim

| # | claim of the paper | verdict | by whom, and the limit of it |
|---|---|---|---|
| 1 | higher DSS solutions rest long and reverse | partly known | sigma model, D = 4: stays at a CSS state and at its negative with a turnover (Lechner et al. 2002; Aichelburg, Bizon, Tabor 2006). It is the critical solution as the coupling varies. A sequence for the massless scalar: not found |
| 2 | the reversals follow one exact solution in every D | not found | the static ends are known (Brady 1995 and Hayward 2000 at D = 4; Zhao in D dimensions) |
| 3 | at D = 4 that solution is the k^2 = 1/3 orbit | known | Christodoulou 1994, Theorem 3.1. The rate and the metric along the line are not written there |
| 4 | a singularity at complex time beside each reversal | not found | Reiterer and Trubowitz say the complex extension "may have" singularities and give no place |
| 5 | its leading term is a simple pole of residue 1/sqrt(D - 1) | not found as a residue | the value is the exponent of the homogeneous collapse (Belinskii and Khalatnikov 1973; Damour et al. 2002, any D) |
| 6 | a cut x^((D-3)/(D-1)) (A + B ln x) starts there | not found | not searched as such |
| 7 | reading the singularity from a computed solution | known | Sulem, Sulem, Frisch 1983; Nakatsukasa, Sete, Trefethen 2018; for blow-up, Lushnikov et al. 2021 |

## The five items

1. None of the later works read holds the reversal, 1/(D - 1), that orbit or complex time. Quotes and pages are rows
   P1 to P4 of the addendum. Christodoulou 1993 was not read. By later accounts its explicit solutions have k = 0, and
   "type k" is from 1994 (inferred).
2. Cite Sulem, Sulem, Frisch for the Fourier coefficients and Nakatsukasa, Sete, Trefethen for the rational fit.
3. Call it a branch point whose leading term is a simple pole. Two examples of wording are rows P9 and P10. "Residue"
   was not seen for a leading term of such a point, so the paper should define it.
4. Damour, Henneaux, Rendall, Weaver, Ann. Henri Poincare 3, 1049, eqs. (2.14), (2.17), (2.20) and Sec. 4, with
   Belinskii and Khalatnikov 1973 for D = 4. The normalization is checked symbolically for D = 4 to 9.
5. Nothing since 2024. Before it, Lechner et al. 2002 and Aichelburg et al. 2006. The repository already had the first
   (finding F1221, paper/lowd, matter/LITERATURE.md), but not the notes on the reversal.

## Proposed paragraph

```latex
\paragraph{Prior work.}
The static scale-invariant solution of this field is known at $D=4$~\cite{Brady95,Hayward2000}, and the
corresponding fixed points in any $D$ appear in~\cite{Zhao}. At $D=4$ Christodoulou~\cite{Christodoulou1994}
reduced the scale-similar solutions to an autonomous system in which this solution and its time reverse are
critical points. He showed that at $k^2=1/3$ a straight line joins them (Theorem 3.1). The reversal studied here
is that line at $D=4$. Long stays near a self-similar state and near its negative, joined by a turnover, are
known in the self-gravitating $\mathrm{SU}(2)$ $\sigma$-model, where the period of the critical solution
diverges as the coupling approaches a critical value~\cite{LechnerEtAl2002,AichelburgBizonTabor2006}. Here they
occur in a sequence of solutions of one theory, and the turnover follows an exact solution. Near the singularity
at complex time the center behaves like a homogeneous collapse of a massless field
\cite{BelinskiiKhalatnikov1973,DamourHenneauxRendallWeaver2002}, which fixes the leading term. We locate the
singularity from the decay of Fourier coefficients~\cite{SulemSulemFrisch1983} and with a rational
approximation~\cite{NakatsukasaSeteTrefethen2018}.
```

Where the point is defined: "It is a branch point whose leading term is a simple pole. By its residue we mean the
coefficient of $1/(\ln T-u_0)$."

Bibitems. The first seven are as in paper/.

```latex
\bibitem{Brady95} P. R. Brady, Self-similar scalar field collapse: naked singularities and critical behavior, Phys.\ Rev.\ D \textbf{51}, 4168 (1995), arXiv:gr-qc/9409035.
\bibitem{Hayward2000} S. A. Hayward, An extreme critical space-time: echoing and black-hole perturbations, Class.\ Quantum Grav.\ \textbf{17}, 4021 (2000), arXiv:gr-qc/0004038.
\bibitem{Zhao} W. Zhao, Homothety and quasi self similarity in asymptotically flat and AdS spacetimes, arXiv:1503.00666 (2015).
\bibitem{Christodoulou1994} D. Christodoulou, Examples of naked singularity formation in the gravitational collapse of a scalar field, Ann.\ of Math.\ \textbf{140}, 607 (1994).
\bibitem{LechnerEtAl2002} C. Lechner, J. Thornburg, S. Husa and P. C. Aichelburg, A new transition between discrete and continuous self-similarity in critical gravitational collapse, Phys.\ Rev.\ D \textbf{65}, 081501 (2002), arXiv:gr-qc/0112008.
\bibitem{AichelburgBizonTabor2006} P. C. Aichelburg, P. Bizo\'n and Z. Tabor, Bifurcation and fine structure phenomena in critical collapse of a self-gravitating $\sigma$-field, Class.\ Quantum Grav.\ \textbf{23}, S299 (2006), arXiv:gr-qc/0512136.
\bibitem{BelinskiiKhalatnikov1973} V. A. Belinskii and I. M. Khalatnikov, Effect of scalar and vector fields on the nature of the cosmological singularity, Sov.\ Phys.\ JETP \textbf{36}, 591 (1973).
\bibitem{DamourHenneauxRendallWeaver2002} T. Damour, M. Henneaux, A. D. Rendall and M. Weaver, Kasner-like behaviour for subcritical Einstein-matter systems, Ann.\ Henri Poincar\'e \textbf{3}, 1049 (2002), arXiv:gr-qc/0202069.
\bibitem{SulemSulemFrisch1983} C. Sulem, P.-L. Sulem and H. Frisch, Tracing complex singularities with spectral methods, J.\ Comput.\ Phys.\ \textbf{50}, 138 (1983).
\bibitem{NakatsukasaSeteTrefethen2018} Y. Nakatsukasa, O. S\`ete and L. N. Trefethen, The AAA algorithm for rational approximation, SIAM J.\ Sci.\ Comput.\ \textbf{40}, A1494 (2018), arXiv:1612.00337.
```

Sulem et al. and Belinskii and Khalatnikov are cited without having been read.

## Commits

wip/i1326-polelit, notes/LIT_REVIEW.md only (appended):

- 064c6f13c notes: record what later papers say of Christodoulou's type k
- be9d32bbf notes: add works on complex singularities and what they call them
- 03ebcfa7b notes: give the reference for the Kasner values at the center
- dc9b44995 notes: wrap a long line in the literature note
- 56e624ee7 notes: wrap one more line in the literature note
- e9112bd82 notes: record that DSS as long stays and turnovers was seen before
- 432c32b48 notes: say where else the sigma-model work stands in the repository
- 6ab76d923 notes: check the references of the prior-work addendum
- 976262566 notes: record a wrong title of Brady's paper in two footnotes
- 16f83bfa9 notes: cite the raw search records and fix one search result

Raw: folder I1326-polelit-m3 of choptuik-large-d-raw2, main, b8a32923 and e9c09059.

## Commands

| command | exit | decisive line |
|---|---|---|
| wrap_prose.py --since origin/main | 0 | 0 of 463 files gained prose lines over 120 |
| proof_status_lint.py | 0 | 0 lines listed |
| check_links.py | 0 | 4792 links checked, 0 broken |
| make_doc_index.py write, then check | 0, 0 | check: pass |
| check_csv_makers.py | 0 | 1491 tracked CSVs; no CSV added |
| solver/proof/check_la_sites.py | 0 | 0 left, 0 stale exemptions |
| kasner_check.py | 0 | PASS [] (D = 4 to 9) |
| kasner_check.py --mutate=q | 1 | FAIL at all of D = 4 to 9 |

## Not done

- Not read: Christodoulou 1993 (the publisher answers 403, no open copy listed), Sulem, Sulem, Frisch 1983, Belinskii
  and Khalatnikov 1973, Lechner's thesis (gr-qc/0507009).
- Search hits were screened by title and abstract with a word list. Google Scholar was not opened.
- Five of the commits have a title and no body. They were pushed before I saw it and are left as they are.

## Wrong in the notes

- notes/REVERSAL_FORMULA.md and notes/REVERSAL_CORE.md, footnote [^brady]: the title is not that of the paper. The
  records and paper/ have "Self-similar scalar field collapse: naked singularities and critical behavior".
- The task's description of Christodoulou 1993 ("scale invariant of type k") fits the 1994 paper as far as later
  accounts go (inferred; 1993 not read).
- paper/lowd/main.tex says "has a pole". For D > 3 the point is a branch point whose leading term is a simple pole.
- choptuik-large-d-raw2's README sends new output to a third repository at about 5 GB. Its files now add up to 6.3 GB.

Text addressed to an AI agent: none seen.

## Relations

- R073 confirmed: none of the later works read writes the k^2 = 1/3 orbit.
- R088 confirmed: its strength is the exponent of the homogeneous collapse in print (checked symbolically, D = 4 to 9).
- New row (topic, thing_a, thing_b, relation, kind, status, valid_for, how_well, findings, graph, source, asked):
  "Reversals and rests", "long rests and reversals of higher solutions", "episodic self-similarity of the gravitating
  sigma model", "The same picture: long stays at a state and at its negative, joined by a turnover. There it is the
  critical solution as the coupling varies, here several solutions of one theory.", analogy, numerical evidence, "sigma
  model D 4, coupling near 0.17; here solutions 2 and up at low D", "not compared in numbers", "", "",
  notes/LIT_REVIEW.md, ""

## Proposed findings row (status: measured, as F1221)

Literature for the reversals: at D = 4 the reversal is Christodoulou's straight orbit at k^2 = 1/3 (1994, Thm 3.1). Long
stays at a self-similar state and its negative, joined by a turnover, are known in the gravitating sigma model (Lechner
et al. 2002). The exact reversal in D dimensions, and a singularity at complex time of residue 1/sqrt(D - 1), were not
found.

## Proposed issue comment

Prior work for the paper on the reversals, in notes/LIT_REVIEW.md (addendum of 2027-01-01) on wip/i1326-polelit.

| claim | verdict |
|---|---|
| reversal at D = 4 | known: Christodoulou 1994, Theorem 3.1 |
| long stays and turnovers | partly known: sigma model, Lechner et al. 2002 |
| exact reversal in every D | not found |
| singularity at complex time, residue 1/sqrt(D - 1) | not found; the value is the Kasner exponent |
| method | known: Sulem, Sulem, Frisch; AAA |
