# Reference check: paper, README, PROOF.md

Audit of 2026-10-21. It follows the `ref-check` protocol of the BootLoops skills repository (report, then fix), with the
`reading-contract` rules for claim checks. Scope:

- the 18 `\bibitem` entries of [paper/main.tex](https://github.com/nmoinvaz/choptuik-large-d/blob/7028a4b5bd4d3509141737ab09435f232ee5fa94/paper/main.tex);
- the 16 bullets (17 works) of the README's References list;
- the 20 works in [PROOF.md](../PROOF.md)'s References and Precedents table.

That is 55 entries and 38 distinct works. Every fact below comes from a page opened in this session; the URL is given
next to it. Where a page could not be opened, the entry says so.

## How the records were reached

- **Blocked channels.** `curl` to inspirehep.net, export.arxiv.org, arxiv.org, api.crossref.org,
  api.semanticscholar.org, api.openalex.org and dlmf.nist.gov was refused by the session's egress proxy (403, policy
  denial; not retried). INSPIRE's BibTeX API was therefore not used for any entry.
- **What was used instead.** The `WebFetch` tool, on URLs surfaced by `WebSearch`. These were arXiv abstract pages,
  publisher landing pages (APS, Springer, Cambridge, numdam, Project Euclid listings), library catalogues and
  institutional repositories.
- **Limits of that channel.**
  - Several arXiv `abs` URLs returned the paper's full text instead of the abstract page, so the journal-ref field was
    not visible there. The DOI field shown on the arXiv page, or the publisher page, was used instead.
  - Some publisher pages refused the fetch: IOPscience (robots), Project Euclid (bot protection), one APS abstract page
    (client error) and MathSciNet (robots).
  - The fetch tool only returns quotes under about 125 characters, so long titles were checked in pieces.

Verdicts: **OK** (every field compared against a fetched record); **MINOR** (formatting or completeness, no factual
error); **FIX** (factual discrepancy, with `field: ours -> authoritative` and the source); **PARTIAL** (some fields
verified, the rest stated); **UNVERIFIABLE** (what was tried is listed).

## Summary

| List | Entries | OK | MINOR | FIX (applied) | FIX (proposed only) | PARTIAL / UNVERIFIABLE |
|---|---|---|---|---|---|---|
| paper `\bibitem` | 18 | 11 | 1 (A&S) | 5 | 0 | 1 partial (Bland et al. 2005 page number) |
| README References | 17 works | 11 | 0 | 5 | 0 | 1 partial (same CQG page caveat as the paper) |
| PROOF.md | 20 | 11 | 3 | 0 | 2 (PROOF.md is outside the edit mandate) | 1 partial, 3 unverifiable |

Fixes applied: six distinct discrepancies, in ten entries across the two files.

- `paper/main.tex`:
  - Rozali & Way: title and journal;
  - Gundlach–Hilditch–Martín-García review: descriptive phrase replaced by the actual title, year added;
  - Bland thesis: title and handle added;
  - Donninger: journal added;
  - DLMF: wrong section §12.8 replaced by §12.9.
- README References:
  - Rozali & Way;
  - Bland thesis;
  - Donninger;
  - Emparan & Herzog and the 2025 review (descriptive phrases replaced by titles; RMP journal ref added).

The paper was rebuilt twice with `pdflatex`. The log has no undefined citations and no errors (15 pages), and the
rendered bibliography carries every fix (checked with `pdftotext`).

## 1. The paper's bibliography (`paper/main.tex`)

| Key | Verdict | Finding and source |
|---|---|---|
| Choptuik1993 | OK | PRL 70, 9: [link.aps.org/doi/10.1103/PhysRevLett.70.9](https://link.aps.org/doi/10.1103/PhysRevLett.70.9) (received 22 Sep 1992, ©1993 APS). The title, "Universality and scaling in gravitational collapse of a massless scalar field", is from the APS search listing of the same DOI. |
| KoikeHaraAdachi1995 | OK | [journals.aps.org/prl/abstract/10.1103/PhysRevLett.74.5170](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.74.5170): T. Koike, T. Hara, S. Adachi, PRL 74, issue 26, 5170, published 26 June 1995. arXiv gr-qc/9503007 is the same paper ([arxiv.org/abs/gr-qc/9503007](https://arxiv.org/abs/gr-qc/9503007), which returned the full text). |
| RozaliWay2018 | **FIX (applied)** | The published version has a different title. **title:** "Gravitating scalars and critical collapse in the large D limit" -> "Gravitating scalar stars in the large *D* limit". **journal:** (none) -> J. High Energy Phys. 11 (2018) 106, DOI 10.1007/JHEP11(2018)106, published 19 Nov 2018. Sources: [link.springer.com/doi/10.1007/JHEP11(2018)106](https://link.springer.com/doi/10.1007/JHEP11(2018)106) (lists arXiv 1807.10283) and [doaj.org/article/b6017331078c4c348cfbe97ed0243187](https://doaj.org/article/b6017331078c4c348cfbe97ed0243187). The arXiv page still shows only v1 (26 Jul 2018) with the old title and no journal-ref ([arxiv.org/abs/1807.10283](https://arxiv.org/abs/1807.10283)). Per the protocol, the published title wins. This confirms the lead. |
| Gundlach1997 | OK | PRD 55, issue 2, 695, published 15 January 1997: [journals.aps.org/prd/abstract/10.1103/PhysRevD.55.695](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.55.695), [link.aps.org/doi/10.1103/PhysRevD.55.695](https://link.aps.org/doi/10.1103/PhysRevD.55.695). arXiv gr-qc/9604019 ✓ ([arxiv.org/abs/gr-qc/9604019](https://arxiv.org/abs/gr-qc/9604019)). Side note: the Southampton repository record ([eprints.soton.ac.uk/29173](https://eprints.soton.ac.uk/29173)) carries pages "7353-7360", which belong to a different paper (PhysRevD.54.7353). This is a folklore-type error in that repository, not in our entry. |
| MartinGarciaGundlach2003 | OK | PRD 68, issue 2, 024011 (2003), DOI 10.1103/PhysRevD.68.024011. Sources: [eprints.soton.ac.uk/29194](https://eprints.soton.ac.uk/29194/) and the DOI field of [arxiv.org/abs/gr-qc/0304070](https://arxiv.org/abs/gr-qc/0304070). The APS page itself returned a client error. |
| GundlachReview2025 | **FIX (applied)** | The entry used a descriptive phrase as the title. **title:** "review of critical phenomena in gravitational collapse" -> "Critical Phenomena in Gravitational Collapse". **year:** (none) -> 2025 (v1, 10 Jul 2025). Authors ✓ (Carsten Gundlach, David Hilditch, José M. Martín-García). There is no journal-ref; arXiv comments: "Major update to the living review". Source: [web3.arxiv.org/abs/2507.07636](https://web3.arxiv.org/abs/2507.07636). |
| GarfinkleCutlerDuncan1999 | OK | Authors ✓, arXiv gr-qc/9908044 ✓, DOI 10.1103/PhysRevD.60.104007 ([arxiv.org/abs/gr-qc/9908044](https://arxiv.org/abs/gr-qc/9908044)). [link.aps.org/doi/10.1103/PhysRevD.60.104007](https://link.aps.org/doi/10.1103/PhysRevD.60.104007): received 13 Aug 1999, ©1999 APS. The APS listing title is "Choptuik scaling in six dimensions". |
| SorkinOren2005 | OK | PRD 71, issue 12, 124005, published 3 June 2005: [journals.aps.org/prd/abstract/10.1103/PhysRevD.71.124005](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.71.124005). arXiv hep-th/0502034 ✓. The published title ("Choptuik's scaling in higher dimensions") differs from arXiv v2 ("On Choptuik's scaling..."); the entry gives no title, so nothing to fix. |
| BlandEtAl2005 | PARTIAL | Authors J. Bland, B. Preston, M. Becker, G. Kunstatter, V. Husain ✓ (arXiv text, [arxiv.org/abs/gr-qc/0507088](https://arxiv.org/abs/gr-qc/0507088)). CQG, volume 22, issue 24, DOI 10.1088/0264-9381/22/24/009, from the IOPscience search listing; the IOP page refused the fetch (robots). **Page 5355 not verified**: no fetched record states it. *Verified on 2026-11-13: INSPIRE record 687871 gives pages 5355–5364 (addendum of #620).* Published title per the IOP listing: "Dimension dependence of the critical exponent in spherically symmetric gravitational collapse". |
| BlandKunstatter2007 | OK | Jason Bland, Gabor Kunstatter. arXiv hep-th/0702226 v1, 28 Feb 2007. DOI 10.1103/PhysRevD.75.101501 ([arxiv.org/abs/hep-th/0702226](https://arxiv.org/abs/hep-th/0702226)). The APS listing gives the title "5-D Choptuik critical exponent and holography". The APS landing page returned a client error, so the year 2007 rests on the arXiv date and PRD volume 75. |
| Bland2007 | **FIX (applied, completeness)** | The thesis title was missing. Added "Dimension dependence of the critical phenomena in gravitational collapse of massless scalar field", PhD (Department of Physics and Astronomy), University of Manitoba, ©2007, handle 1993/20437. Sources: [mspace.lib.umanitoba.ca item](https://mspace.lib.umanitoba.ca/items/25c2bbc1-c14f-4a1f-a308-97c39ad0b4d5/full) and the PDF's title page ([bitstream](https://mspace.lib.umanitoba.ca/bitstreams/319e409d-2cfd-46d5-93ca-2bc913dbbbfb/download)). |
| EckerEtAl2026 | OK | Christian Ecker, Florian Ecker, Daniel Grumiller, Tobias Jechtl, "Critical spacetime crystals in continuous dimensions". DOI 10.21468/SciPostPhys.20.6.176, i.e. SciPost Phys. 20, 176 (2026). Sources: [arxiv.org/abs/2602.10185v1](https://arxiv.org/abs/2602.10185v1) (DOI field), [citedrive record](https://www.citedrive.com/en/discovery/critical-spacetime-crystals-in-continuous-dimensions/). A v2 exists ([arxiv.org/html/2602.10185v2](https://arxiv.org/html/2602.10185v2)); its abstract numbers are unchanged. |
| EckerEckerGrumiller2026 | OK | PRL 136, 191401 (2026), issue 19 (15 May 2026), published 12 May 2026, DOI 10.1103/qgl5-5l3t ([journals.aps.org/prl/issues/136/19](https://journals.aps.org/prl/issues/136/19)). arXiv 2601.14358 v1, 20 Jan 2026 ✓ ([www.arxiv.org/abs/2601.14358](https://www.arxiv.org/abs/2601.14358)). |
| EmparanHerzog2020 | OK | arXiv journal-ref "Rev. Mod. Phys. 92, 45005 (2020)" and DOI 10.1103/RevModPhys.92.045005 ([www.arxiv.org/abs/2003.11394](https://www.arxiv.org/abs/2003.11394)). The arXiv journal-ref drops the leading zero; the DOI is the arbiter, and ours (045005) matches it. |
| Donninger2008 | **FIX (applied)** | The entry cited only the preprint; the journal version is citable. **journal:** (none) -> J. Evol. Equ. 9 (3), 511–523 (2009), DOI 10.1007/s00028-009-0022-x. The title and author match arXiv:0809.5177 ("Asymptotics and analytic modes for the wave equation in similarity coordinates"). Sources: [link.springer.com/article/10.1007/s00028-009-0022-x](https://link.springer.com/article/10.1007/s00028-009-0022-x), [arxiv.org/pdf/0809.5177](https://arxiv.org/pdf/0809.5177). The key still says 2008; keys were not renamed. |
| AbramowitzStegun | MINOR / partly unverifiable | DLMF §15.8(i) gives "A&S Ref: 15.3" for the $`z\to 1-z`$ transformations ([dlmf.nist.gov/15.8](https://dlmf.nist.gov/15.8)). The CRAN `hypergeo` manual says its functions `f15.3.3`–`f15.3.9` are "Transformations of the hypergeometric function" named after A&S equation numbers, and `i15.3.6` returns "the factors at the beginning of equations 15.3.6-9" ([cran.nics.utk.edu hypergeo refman](https://cran.nics.utk.edu/cran/web/packages/hypergeo/refman/hypergeo.html), [i15.3.6](https://search.r-project.org/CRAN/refmans/hypergeo/html/i15.3.6.html)). That is consistent with 15.3.6 being the $`1-z`$ connection formula, but **the printed page of A&S was not opened**, so the equation number is not verified. The entry lacks publisher and year. A wiki ([specialfunctionswiki](https://specialfunctionswiki.org/index.php/Book:Milton_Abramowitz/Handbook_of_mathematical_functions)) gives NBS Applied Mathematics Series 55, 1964, but a wiki is not an authoritative source, so nothing was added. Suggest citing DLMF Eq. 15.8.4 instead, which was read. |
| Dingle1973 | OK | R. B. Dingle, *Asymptotic expansions: their derivation and interpretation*, Academic Press, London/New York, ©1973, XV+521 pp. ([theses.univ-nantes.fr catalogue](https://theses.univ-nantes.fr/vufind/Record/PPN015800474/Details)). |
| DLMF | **FIX (applied)** | The entry cited a section with the wrong content. **section:** §12.8 -> §12.9. §12.8 is "Recurrence Relations and Derivatives" and contains no connection formulas, Stokes constants or large-variable expansions ([dlmf.nist.gov/12.8](https://dlmf.nist.gov/12.8)). The Weber Stokes constant that the paper cites is the $`\pm i\sqrt{2\pi}/\Gamma(\tfrac12+a)`$ term of Eq. 12.9.3 in "§12.9 Asymptotic Expansions for Large Variable" ([dlmf.nist.gov/12.9](https://dlmf.nist.gov/12.9)). §12.2(v) "Connection Formulas" would also serve ([dlmf.nist.gov/12.2](https://dlmf.nist.gov/12.2)). §2.11 "Remainder Terms; Stokes Phenomenon" ✓ ([dlmf.nist.gov/2.11](https://dlmf.nist.gov/2.11)). §13.7 "Asymptotic Expansions for Large Argument" (Kummer functions, with (iii) "Exponentially-Improved Expansion") ✓ ([dlmf.nist.gov/13.7](https://dlmf.nist.gov/13.7)). |

Two MINOR items in the paper, no action taken:

- Citation style. Entries carry no titles (house style) except the four that now have one. The CQG entry gives "J.
  Bland, B. Preston, ..." in full, while the README gives "J. Bland et al.".
- The A&S entry: see the row above.

## 2. README References list

The same works as the paper, minus A&S (cited in the README text as "Abramowitz & Stegun 15.3.6" but absent from its
list). Field-by-field results are as in §1; the README-specific items are below.

| README bullet | Verdict | Action |
|---|---|---|
| "M. Rozali and B. Way, arXiv:1807.10283" | **FIX (applied)** | Now *Gravitating scalar stars in the large D limit*, JHEP 11 (2018) 106 (sources as in §1). |
| "J. Bland ..., PhD thesis, University of Manitoba (2007)" | **FIX (applied, completeness)** | Title and handle added (sources as in §1). |
| "R. Donninger, arXiv:0809.5177" | **FIX (applied)** | J. Evol. Equ. 9, 511 (2009) added (source as in §1). |
| "R. Emparan and C. P. Herzog, large-D review, arXiv:2003.11394" | **FIX (applied)** | The descriptive phrase is replaced by the title *The large D limit of Einstein's equations* and the journal ref RMP 92, 045005 (2020) is added. Source: [www.arxiv.org/abs/2003.11394](https://www.arxiv.org/abs/2003.11394). |
| "C. Gundlach, D. Hilditch and J. M. Martín-García, review of critical phenomena in gravitational collapse (2025)" | **FIX (applied)** | Title *Critical phenomena in gravitational collapse* (source as in §1). |
| "J. Bland et al., CQG 22, 5355 (2005)" | MINOR + PARTIAL | Truncated author list (style). The page number is unverified, as in §1 (since verified, addendum of #620). |
| "NIST DLMF, §2.11 and §13.7" | OK | Both sections exist with the stated content (links in §1). |
| A&S missing from the list | MINOR | Cited in the text (Proposition 2 proof) but not listed. |
| All other bullets | OK | As in §1. |

## 3. PROOF.md references (not edited: outside the edit mandate; proposed changes listed)

| Entry in PROOF.md | Marked | Verdict | Finding and source |
|---|---|---|---|
| Costin, Duke Math. J. 93 (1998) 289–344, arXiv:math/0608408 | "journal details from memory" | OK; drop the flag | The Project Euclid listing gives the title "On Borel summation and Stokes phenomena for rank-1 nonlinear systems of ordinary differential equations", volume 93, issue 2, DOI 10.1215/S0012-7094-98-09311-5; the page itself was blocked by bot protection, so only the search listing was seen. Pages 289–344 come from the reference list of [numdam AFST_1999_6_8_4_579_0](https://www.numdam.org/item/AFST_1999_6_8_4_579_0/), which gives "Duke Mathematical Journal, 93(2): 289-344, 1998". That is a citing record, not the publisher, but it agrees with the DOI and volume. The arXiv PDF title is "On Borel summation and Stokes phenomena for rank one nonlinear systems of ODE's" ([arxiv.org/pdf/math/0608408](https://arxiv.org/pdf/math/0608408)). Crossref confirms author, title, volume, issue and pages 289–344 (2026-12-26). |
| math/0608414 ("see also") | – | PARTIAL | The identifier resolves, per the search listing, to Costin, "Exponential asymptotics, transseries, and generalized Borel summation for analytic rank one systems of ODE's". Not opened. |
| Costin, *Asymptotics and Borel Summability*, Chapman & Hall/CRC (2008) | "from memory" | **UNVERIFIABLE year** | Title, author and publisher ✓. The year is disputed: the British Library record says ©2009 (Boca Raton; [eld.bl.uk/catalog/018426817](https://eld.bl.uk/catalog/018426817)), the CERN-derived record says 2008 ([ebusca.uv.mx/Record/cern-1999798](https://ebusca.uv.mx/Record/cern-1999798)), and the publisher page refused the fetch. Suggest "(2008; ©2009)" or checking the copyright page. |
| Costin & Tanveer, Ann. IHP Anal. Non Linéaire 24 (2007) 795–823 | "volume and pages from memory" | OK; drop the flag | 24 (5), 795–823 (2007), DOI 10.1016/j.anihpc.2006.07.002 ([numdam AIHPC_2007__24_5_795_0](https://www.numdam.org/item/AIHPC_2007__24_5_795_0)). Its arXiv number is math/0608290 (from the search listing), which could be added. |
| Costin & Tanveer, Navier–Stokes, arXiv:math/0612063 | – | OK (arXiv fields) | O. Costin, S. Tanveer; v1 2006-12-02, v2 2006-12-20 ([arxiv.org/abs/math/0612063](https://arxiv.org/abs/math/0612063)). No journal-ref on the page. |
| Kruskal & Segur, Stud. Appl. Math. 85 (1991) 129–181 | "details from memory" | OK; drop the flag | Volume 85, issue 2, pages 129–181, 1 Aug 1991 ([vivo.colorado.edu/display/pubid_44003](https://vivo.colorado.edu/display/pubid_44003)). |
| Combescot, Dombre, Hakim, Pomeau, Pumir, PRL 56 (1986) 2036 | "from memory" | OK; drop the flag | "Shape Selection of Saffman-Taylor Fingers", PRL 56, 2036, issue of 12 May 1986 ([journals.aps.org/prl/issues/56/19](https://journals.aps.org/prl/issues/56/19)). |
| Hong & Langer, PRL 56 (1986) 2032 | "from memory" | OK; drop the flag | "Analytic Theory of the Selection Mechanism in the Saffman-Taylor Problem", PRL 56, 2032, same issue (same source). |
| Tanveer, Phys. Fluids 30 (1987) 1589 | "from memory" | OK (2026-12-18, #365: Phys. Fluids 30 (6) 1589–1605, doi:10.1063/1.866225, on Crossref and Scilit); was **UNVERIFIABLE** | Tried: three web searches (title words; "Phys. Fluids 30" 1589; Saffman–Taylor 1987), and the OSTI record [osti.gov/biblio/578102](https://www.osti.gov/biblio/578102). That record lists a 1987 Phys. Fluids paper "Analytic theory for the linear stability of the Saffman–Taylor finger" with no author or pages, which does not confirm the entry. Keep the flag. |
| Xie & Tanveer, ARMA 166 (2003) 219–286 | "from memory" | OK (2026-12-18, #365: doi:10.1007/s00205-002-0235-4 on Crossref, Zbl 1042.76020; read in full, notes/LIT_REVIEW.md §6.2); flag dropped | ARMA 166(3) (2003) 219–286, from the author's institutional page ([morgan.edu/.../xuming-xie](https://morgan.edu/mathematics/faculty-and-staff/xuming-xie)). The publisher page was not fetched. |
| Tanveer & Xie, CPAM 56 (2003) 353–402 | "from memory" | OK (secondary source) | CPAM 56(3) (2003) 353–402, same source. |
| Xie, needle crystals, J. Differential Equations 197 (2004) 349–426 | "from memory" | OK (2026-12-18, #365: doi:10.1016/S0022-0396(03)00184-0 on Crossref and MaRDI, Zbl 1040.80003; content not read); was **UNVERIFIABLE** | Not on the author's institutional page. Two searches found no record (the closest hits are Xie's later needle-crystal papers, e.g. [arXiv:1108.2742](https://arxiv.org/pdf/1108.2742), whose reference list did not come through the fetch). Keep the flag. |
| Xie, arXiv:1610.00076 | – | **FIX (proposed)** | Published: *Eur. J. Appl. Math.* 30 (1), 63–116 (2019; online 10 Jan 2018), DOI 10.1017/S0956792517000390 ([cambridge.org record](https://www.cambridge.org/core/journals/european-journal-of-applied-mathematics/article/abs/rigorous-results-in-existence-and-selection-of-saffmantaylor-fingers-by-kinetic-undercooling/09CD9F0D6F61946A7A354651042CD2BB)). Claim check of PROOF.md's precedent row: in the arXiv text, Theorem 1.11(2) gives $`\mathrm{Im}\,\psi_0 \sim \tilde S(\alpha)e^{-\eta}`$, and the selection by $`\tilde S(\beta_0)=0`$, $`\tilde S'(\beta_0)\ne0`$ is Theorem 1.12 ([arxiv.org/pdf/1610.00076](https://arxiv.org/pdf/1610.00076)). So "Theorem 1.11 there gives ... and S̃(β₀) = 0 ... gives the selected branch" should read "Theorems 1.11–1.12". |
| Chapman, King & Adams, Proc. R. Soc. Lond. A 454 (1998) 2733–2755 | "details from memory" | OK; drop the flag | Proc. R. Soc. A 454 (1978), 2733–2755 (1998), DOI 10.1098/rspa.1998.0278 ([ora.ox.ac.uk record](https://ora.ox.ac.uk/objects/uuid:1ae58b22-555b-4d31-b1b8-89863e3e04a4)). |
| Baldomá, Fontich, Guardia & Seara, arXiv:1201.5152 | – | OK (arXiv fields) | Title and authors ✓ ([UPCommons record](https://upcommons.upc.edu/entities/publication/b06d778d-25e3-4482-a9cc-e25063438830/full), a 2011 preprint, 117 pp.). The journal version was not determined. |
| Baldomá, Capiński, Guardia & Seara, arXiv:2206.13840; J. Nonlinear Sci. (2023) | – | OK; add volume | J. Nonlinear Sci. 33 (2023), DOI 10.1007/s00332-022-09882-x ([recercat record](https://www.recercat.cat/handle/2445/195109?show=full)). PROOF.md has the DOI but not the volume (33). |
| Lombardi, LNM 1741, Springer 2000 | "from memory" | OK; drop the flag; MINOR | Title ✓, plus the subtitle "with Applications to Homoclinic Orbits in Reversible Systems"; LNM 1741; Springer 2000; DOI 10.1007/BFb0104102 ([link.springer.com/book/9783540677857](https://link.springer.com/book/9783540677857)). |
| Reiterer & Trubowitz, arXiv:1203.3766 | – | **FIX (proposed)** | Published: *Commun. Math. Phys.* 368, 143–186 (2019), DOI 10.1007/s00220-019-03413-8, same title and authors ([link.springer.com/article/10.1007/s00220-019-03413-8](https://link.springer.com/article/10.1007/s00220-019-03413-8)). Claim check ✓: the abstract says "The proof is computer assisted", with "a high precision data file (about 80 significant decimal digits, with rigorous error bounds)" ([arxiv.org/pdf/1203.3766](https://arxiv.org/pdf/1203.3766)). |
| Gundlach, PRL 75 (1995) 3214, gr-qc/9507054 | "journal details from memory" | OK; drop the flag; MINOR | DOI 10.1103/PhysRevLett.75.3214 on the arXiv page ([arxiv.org/abs/gr-qc/9507054](https://arxiv.org/abs/gr-qc/9507054)). The APS DOI page shows received 30 Sep 1994, ©1995 ([link.aps.org/doi/10.1103/PhysRevLett.75.3214](https://link.aps.org/doi/10.1103/PhysRevLett.75.3214)). The APS search listing gives the published title as "Choptuik Spacetime as an Eigenvalue Problem", without "The". |
| Chatzikaleas, Donninger & Glogić, arXiv:1701.05082 | – | OK (arXiv fields) | Title and authors ✓, v3 23 Jun 2017 ([arxiv.org/abs/1701.05082](https://arxiv.org/abs/1701.05082)). The journal version was not determined. |

Proposed edits to PROOF.md, for the integrator:

- drop "(from memory)" on the eight entries verified above;
- add the journal refs for Reiterer–Trubowitz (CMP 368, 143 (2019)) and Xie (EJAM 30, 63 (2019));
- add volume 33 for Baldomá et al. 2023;
- keep the flag on Tanveer 1987 and Xie JDE 2004, and on the year of Costin's book;
- change "Theorem 1.11" to "Theorems 1.11–1.12" in the Xie row.

## 4. Claim check (does the cited work say what the sentence says?)

Each check names the sentence's location, the source and the locator.

| Sentence (location) | Source and locator | Verdict |
|---|---|---|
| "$`\Delta = 3.445452402(3)`$" (paper intro; README) | Martín-García & Gundlach, Sec. IV.B, Eq. (58): `\Delta = 3.445452402(3)` ([arxiv.org/pdf/gr-qc/0304070](https://arxiv.org/pdf/gr-qc/0304070)) | SUPPORTED |
| "$`\gamma \simeq 0.374`$" (intro) | Gundlach 1997, abstract: "γ=0.374±0.001" ([ar5iv gr-qc/9604019](https://ar5iv.arxiv.org/html/gr-qc/9604019)) | SUPPORTED |
| "$`\gamma = 1/\lambda`$ for its growth rate" [KoikeHaraAdachi] | Abstract: "the critical exponent β and the largest Lyapunov exponent Reκ of the perturbation is related by" β = (Re κ)⁻¹, for a radiation fluid ([APS page](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.74.5170)) | SUPPORTED (the source's system is a radiation fluid) |
| "studied numerically ... for integer $`D = 4`$–$`14`$" [GCD, SO, Bland et al., BK, Bland 2007] (intro) | Bland et al. abstract: "for dimensions in the range `3.5 \leq D \leq 14`" (arXiv text; LaTeX quoted as code). EEGJ, Sec. 1: Bland's thesis has "nine data points from D = 3.02 to D = 3.9" ([arxiv.org/pdf/2602.10185](https://arxiv.org/pdf/2602.10185)). The paper itself later cites Bland et al. for $`\gamma(3.5)`$. | **DRIFTED/INFLATED**: not only integer D, and not only D ≥ 4. Proposed: "for $`D = 3.5`$–$`14`$ (mostly integer $`D`$)". Taves & Kunstatter (D = 4–7, reliable to 7; [arXiv:1105.0878](https://arxiv.org/pdf/1105.0878)) are uncited. |
| "who find a maximum of $`\Delta`$ near $`D = 3.756`$" [EEGJ] | Sec. 5.2, Eq. (70): `D_{\text{crit}} = 3.755726 \pm 10^{-6}`, `\Delta = 3.466772 \pm 10^{-6}` | SUPPORTED |
| $`\gamma(4) = 0.373961 \pm 10^{-6}`$ [EEGJ] | Sec. 5.3, Eq. (71): `\gamma = 0.373961 \pm 10^{-6}` | SUPPORTED |
| D = 5: "$`\Delta = 3.22176`$ and $`\gamma = 0.41322`$" [EEGJ] | Abstract: "Δ=3.445453 (3.22176) and γ=0.373961 (0.41322)" | SUPPORTED |
| "where they note that their light-cone expansion order must be increased" (D ≳ 4.8) | Sec. 4.1: "The expansion order around the SSH has to be increased above D=4.8" | SUPPORTED |
| "no points for $`4.79 \lt D \lt 5.49`$, where they report that their perturbation method fails" | Sec. 4.2: "in the range `4.81 \leq D \leq 5.38` it turns out to be violated", "the perturbations cannot be computed any more with the current method" | SUPPORTED in substance. The stated failure range is 4.81–5.38; 4.79–5.49 is the data gap in their repository, which was not opened here. |
| "Ecker, Ecker and Grumiller ... and, with [EEGJ], conjectured $`\Delta \to 0`$ and $`\gamma \to 1/2`$" (intro) | EEG, Summary: "Existing data [16, 17, 29] suggest `\Delta \to 0` as `D \to \infty`"; "Numerical and theoretical arguments suggest `\lim_{D\to\infty}\gamma=\frac{1}{2}`", with "hinting at a CSS limit [23]" (Clark & Pimentel) ([arxiv.org/html/2601.14358v1](https://arxiv.org/html/2601.14358v1)). EEGJ, Sec. 5.2: "compatible with the conjectures `\Delta \to 0`"; Sec. 5.3: "compatible with the conjecture `\lim_{D\to\infty} \gamma = \frac{1}{2}`, see for instance [12]". | **INFLATED attribution for $`\gamma`$**: EEG and EEGJ report the $`\gamma \to 1/2`$ conjecture and credit others (Clark–Pimentel in EEG; [12] in EEGJ, whose entry could not be read). The $`\Delta \to 0`$ part is SUPPORTED. See LIT_REVIEW.md for the proposed wording. |
| EEG Eq. (20) "$`\omega^2F'' + 3\omega F' = 0`$ at the zeros of $`F`$" (paper Sec. eeg; README) | EEG Eq. (20) gives Δ as the ratio of the moduli of β'' and 3β' at β = 0 (`\Delta = \frac{\lvert\beta''\rvert}{3\lvert\beta'\rvert}` evaluated at `\beta=0`, as extracted). Text: "If `\beta'' + 3\beta'` does not vanish simultaneously with `\beta`". | SUPPORTED, but only under a convention the paper does not state. *Inferred, not read:* Eq. (20) looks like $`\beta''+3\beta'=0`$ rewritten for a profile normalised to unit period, which turns the condition into a formula for $`\Delta`$. The README's "β'' + 3β' = 0 there (their Eq. (20))" quotes the condition that precedes Eq. (20), not Eq. (20) itself. Suggest "their condition leading to Eq. (20)". |
| EEG Eq. (22) | Eq. (22): `\max f(\tau, x) = 1 - \frac{\epsilon^2}{4} (1 - x^4) (\beta'(\tau_0))^2`; with $`\beta \approx \sqrt{2/n}F`$ and $`x = 0`$ this is $`1 - (\epsilon^3/2)\omega^2F'^2`$ | SUPPORTED (convention: EEG's $`\epsilon = 1/(D-1)`$, their Eq. (2)) |
| "the leading-order freedom ... is also noted in [EEG]" | EEG: "any periodic function `\beta(\tau)` with any echoing period `\Delta` solves our equations of motion" | SUPPORTED |
| "analysed in 3+1 dimensions by Donninger" | Abstract: "We consider the radial wave equation in similarity coordinates within the semigroup formalism" (3+1) ([arxiv.org/pdf/0809.5177](https://arxiv.org/pdf/0809.5177)) | SUPPORTED |
| "Bland's hypothesis $`\Delta_\infty = 5/2`$" [Bland2007] | Thesis abstract (OCR text): "the critical solution of the theory at the limit of large dimension is discretely self-similar with a period of 5/2" ([thesis PDF](https://mspace.lib.umanitoba.ca/bitstreams/319e409d-2cfd-46d5-93ca-2bc913dbbbfb/download)) | SUPPORTED |
| "Bland and Kunstatter's $`0.4131 \pm 0.0001`$" | Abstract: "Our current result is `\gamma_{5d} = 0.4131 \pm 0.0001`" ([web3.arxiv.org/abs/hep-th/0702226](https://web3.arxiv.org/abs/hep-th/0702226)) | SUPPORTED |
| "$`0.349 \pm 0.003`$ in [BlandEtAl2005]" for $`\gamma(3.5)`$ | not located (abstract read only); located on 2026-11-13 in Table I of gr-qc/0507088v2, "3.5& $0.349\pm 0.003$" (addendum of #620) | UNCHECKED, then SUPPORTED |
| "the heuristic of Rozali and Way" (Prop. 5 discussion) | Sec. 2.3: "While this simple result is suggestive, it remains unclear whether"; Sec. 1: "It is unclear though how this exponent is related to the finite" ([ar5iv 1807.10283](https://ar5iv.arxiv.org/html/1807.10283)) | SUPPORTED; see LIT_REVIEW.md for what else RW contains |
| "Weber's classical Stokes constant [DLMF]" | DLMF 12.9.3 has the $`\pm i\sqrt{2\pi}/\Gamma(\tfrac12+a)`$ term, valid for $`\tfrac14\pi+\delta \le \pm\mathrm{ph}\,z \le \tfrac54\pi-\delta`$ | SUPPORTED after the §12.9 fix (the entry previously pointed to §12.8) |
| "the connection formula [A&S]" | DLMF 15.8.4 (equivalent) read; A&S not opened | UNCHECKED at the equation-number level |
| "A divergent series records the exponentially small terms it switches on in its late orders [Dingle1973]" | the book was not opened | UNCHECKED (bibliographic fields only) |

Also outside the bibliography, GAMMA.md says of Clark & Pimentel: "A summary of the paper gives the exponent as
2(D − 3)/(D − 2)". The paper itself was read here: its Eq. (1.5), "γ = 2(D−3)/(D−2) ≈ 2 − 2/D", is for CSS-breaking
perturbations, with the mass critical exponent defined by $`M \sim (p-p^*)^\gamma`$, Eq. (2.1)
([arxiv.org/pdf/2504.10590](https://arxiv.org/pdf/2504.10590)). The GAMMA.md sentence relies on a secondary summary and
should cite the equation.

## 5. Exit checklist

- [x] Every entry has a verdict (55 entries, 38 works).
- [x] Every applied FIX cites its source URL. UNVERIFIABLE items are flagged: Tanveer 1987, Xie JDE 2004, the year of
      Costin's book, page 5355 of Bland et al., and A&S's equation number.
- [ ] Every DOI resolved and its landing page compared. Not everywhere: doi.org was not fetchable (provenance gate), so
      DOIs were compared on publisher landing pages where those opened (APS, Springer, Cambridge, numdam, ORA, SciPost
      via citedrive) and otherwise on the arXiv DOI field. IOP, one APS page, Project Euclid and MathSciNet refused the
      fetch.
- [x] Claim check on the load-bearing citations, with locators (§4); prose untouched.
- [x] No keys renamed; all `\cite` keys resolve (pdflatex log: no undefined citations).
- [x] Rebuild: two pdflatex passes, 0 errors, 0 undefined citations; `paper/dss_large_D.pdf` refreshed; the rendered
      bibliography shows the five fixes.

## Addendum (2026-10-21): method references

Added as README footnotes [^15]–[^19], in both papers (Morrison–Riley–Zancanaro, Wengert, Dekker) and in the
`amp_flint_par.py` docstring (Harvey, Mulders). Each checked against a source:

| Entry | Checked against |
|---|---|
| Morrison, Riley, Zancanaro, Commun. ACM 5(12), 613–614 (1962), doi:10.1145/355580.369128 | CACM article page (title, journal); ixdf.org author record (authors, volume, issue, pages, DOI) |
| Wengert, Commun. ACM 7(8), 463–464 (1964) | the article's own first page (cs.princeton.edu copy); CACM August 1964 issue listing |
| Dekker, Numer. Math. 18, 224–242 (1971), doi:10.1007/BF01397083 | the article's first page (volume, pages); Springer/Altmetric record (DOI, year) |
| Ogita, Rump, Oishi, SIAM J. Sci. Comput. 26(6), 1955–1988 (2005), doi:10.1137/030601818 | TUHH Open Research record |
| Anderson et al., LAPACK Users' Guide, 3rd ed., SIAM (1999), ISBN 0-89871-447-8 | netlib.org/lapack/lug |
| Mulders, AAECC 11, 69–88 (2000), doi:10.1007/s002000000037 | Unpaywall record |
| Harvey, arXiv:0712.4046 | the arXiv abstract (credits Kronecker 1882) |

Not added: Hanrot–Zimmermann (2004), whose HAL record refused the fetch.

## Addendum (2026-10-21): references of the mathematics paper

Checked by the agent that wrote `paper/math/` against publisher or catalogue pages (its report; not re-checked here):
Braaksma (numdam), Moore (SIAM), Krawczyk (researchr), Neumaier, Nedialkov–Jackson (pages 219–263, not 264), Olver,
Balser, Canalis-Durand–Mozo-Fernández–Schäfke, Nikolaev (Commun. Math. Phys. 400, 463–517), Padé (numdam), Aitken
(Cambridge, 1927). Marked *(unverified)* in the paper: the chapter title and pages of Lohner (1987) (the book,
Kaucher–Kulisch–Ullrich (eds.), Teubner 1987, was confirmed) and Canalis-Durand–Ramis–Schäfke–Sibuya (2000).

## Addendum (2026-10-22): references verified for proof/B3_borel.md

Checked by the agent that wrote [proof/B3_borel.md](../proof/B3_borel.md) (its §7 and §9; not re-checked here, except
that a search for a publisher record of Sokal 1980 found none). Used in proof/C_selection.md and, for Braaksma,
Canalis-Durand 1993, Ramis–Sibuya 1994 and Sokal 1980, in `paper/math/main.tex`.

| Entry | Checked against | Verdict |
|---|---|---|
| Braaksma, Ann. Inst. Fourier 42 (3) (1992) 517–540, doi:10.5802/aif.1301 | numdam item AIF_1992__42_3_517_0 (title, author, volume, issue, pages, DOI); full text (OCR) on aif.centre-mersenne.org | OK; claim check: no parameter dependence stated (OCR text) |
| Ramis, Sibuya, Ann. Inst. Fourier 44 (3) (1994) 811–848 | eudml record 75082 | OK (bibliographic); abstract read |
| Canalis-Durand, Ann. Inst. Fourier 43 (2) (1993) 469–483, doi:10.5802/aif.1341 | numdam item AIF_1993__43_2_469_0 and full text | OK |
| Ramis, Schäfke, Nonlinearity 9 (2) (1996) 353–384, doi:10.1088/0951-7715/9/2/004 | neicon archive record (arch.neicon.ru) | OK (bibliographic); not applicable to B3 |
| Canalis-Durand, Mozo-Fernández, Schäfke, J. Differential Equations 233 (2007) 485–511 | earlier addendum; statement from the abstract on Schäfke's RIMS talk page; HAL and ScienceDirect blocked | bibliographic as before; claim: ∂_y f(0,0,0) invertible |
| Canalis-Durand, Ramis, Schäfke, Sibuya, J. reine angew. Math. 518 (2000) 95–129 | academia.edu listing (journal, year only) | PARTIAL: keep *(unverified)* on volume/pages and on the statement |
| Sokal, J. Math. Phys. 21 (2) (1980) 261–263 | sugaku.net (title, journal, year); bibliography of Gillam–Gurarii, arXiv:math/0508425 (volume, issue, pages) | PARTIAL: citing record for volume/pages; flagged in C_selection.md and the paper |
| Sibuya, *Gevrey property of formal solutions in a parameter* (1990) | not found | UNVERIFIABLE |

Also corrected in proof/C_selection.md: the title of Costin, Duke Math. J. 93 (1998), to the one verified in §3 above.

## Addendum (2026-10-27): references for the README's "Why the solver stalls"

Checked by the coordinating session; pages opened in this session.

| Entry | Checked against | Verdict |
|---|---|---|
| Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM (2002) | the author's BibTeX page, nhigham.com/accuracy-and-stability-of-numerical-algorithms-bib-entry (author, title, publisher, address, edition "Second", 2002, xxx+680 pages, ISBN 0-89871-521-0; no DOI given there) | OK (bibliographic); cited for the standard statement that a backward-stable solve's relative error is about u κ, not for a numbered theorem |
| Dembo, Eisenstat, Steihaug, *Inexact Newton methods*, SIAM J. Numer. Anal. 19, 400–408 (1982), doi:10.1137/0719025 | the reference list of Cătinaş, J. Numer. Anal. Approx. Theory 29 (2) (2000), ictp.acad.ro/jnaat/journal/article/view/662 (authors, title, journal, volume, year, pages, DOI); the DOI resolves (302) to epubs.siam.org/doi/10.1137/0719025, whose page refused the fetch (403) | PARTIAL: citing record and DOI resolution, publisher page not read; the claim (local convergence when the forcing terms stay uniformly below 1) from search summaries of the abstract, not from a page opened |

## Addendum (2026-10-27): references of the quad-double solver (hp/python/hpkernel/driver.py newton_qd, multidouble QDLu)

Checked by the coordinating session.

| Entry | Checked against | Verdict |
|---|---|---|
| Deuflhard, *A modified Newton method for the solution of ill-conditioned systems of nonlinear equations with application to multiple shooting*, Numer. Math. 22, 289–315 (1974), doi:10.1007/BF01406969 | search records of the ZIB repository (opus4.kobv.de, docId 2037: volume 22, pages 289–315, 1974) and Springer (link.springer.com/doi/10.1007/BF01406969); some citing lists print the pages as "398–315", a typo; the GDZ scan's first page, "Numer. Math. 22, 289-315 (1974)" | OK: bibliographic details from the records and the scan; the content is read from the GDZ scan and recorded in [LIT_REVIEW.md](LIT_REVIEW.md), addendum of issue #527 (the natural monotonicity test with the old Jacobian, (4.1)–(4.2), and the rank strategy, (4.7) and (4.10)); cited for the natural monotonicity test, which newton_qd does not use |
| Deuflhard, *A stepsize control for continuation methods and its special application to multiple shooting techniques*, Numer. Math. 33, 115–146 (1979) | EuDML 132632 (author, title, journal, volume, pages, year) | OK (bibliographic); not read; cited in notes/CORRECTOR_BASIN.md 6 for the a-rule's idea |

## Addendum (2026-11-13, issue #619): Gundlach 1998 and the determinant counts of 1995 and 1997

Checked by the subagent of issue #619 on 2026-11-13. For each entry the INSPIRE record (its API), the arXiv record
(its API and, for the 1998 paper, the abstract page) and the title block of the arXiv source were compared, and the DOI
was resolved at doi.org. The content is recorded in [LIT_REVIEW.md](LIT_REVIEW.md), addendum of issue #619.

| Entry | Checked against | Verdict |
|---|---|---|
| C. Gundlach, *Nonspherical perturbations of critical collapse and cosmic censorship*, Phys. Rev. D 57, R7075–R7079 (1998), arXiv:gr-qc/9710066, doi:10.1103/PhysRevD.57.R7075 | INSPIRE (title, author, PRD 57, 7075–7079, 1998, the DOI with the R); arXiv (v1 12 Oct 1997, v2 4 Jun 1998, comment "accepted for publication in PRD Rapid Comm", journal-ref "Phys.Rev.D57:7075-7079,1998"); the v1 and v2 sources (title, author); doi.org (the R form redirects to link.aps.org) | OK. MINOR: arXiv's DOI field and the 2025 review's `.bbl` give 10.1103/PhysRevD.57.7075, which doi.org answers with 404 |
| E. W. Hirschmann, D. M. Eardley, *Critical exponents and stability at the black hole threshold for a complex scalar field*, Phys. Rev. D 52, 5850–5856 (1995), arXiv:gr-qc/9506078, doi:10.1103/PhysRevD.52.5850 | INSPIRE (title, authors, pages, DOI); arXiv (v3, 21 Aug 1995; journal-ref "Phys.Rev. D52 (1995) 5850-5856"); the source; doi.org (redirects to link.aps.org) | OK |
| C. Gundlach, *Understanding critical collapse of a scalar field*, Phys. Rev. D 55, 695–713 (1997), arXiv:gr-qc/9604019, doi:10.1103/PhysRevD.55.695 | INSPIRE; arXiv (journal-ref "Phys.Rev. D55 (1997) 695-713"); the source; doi.org (redirects) | OK, as `Gundlach1997` in §1 |
| C. Gundlach, *Critical gravitational collapse of a perfect fluid: nonspherical perturbations*, Phys. Rev. D 65, 084021 (2002), arXiv:gr-qc/9906124, doi:10.1103/PhysRevD.65.084021 | INSPIRE; arXiv (v1 30 Jun 1999, v2 9 Oct 2001; journal-ref "Phys.Rev. D65 (2002) 084021"); the v2 source; doi.org (redirects) | OK |

Claim check of the review's two sentences that cite the 1998 paper (arXiv:2507.07636v1, its LaTeX source):

| Sentence (location) | Source and locator | Verdict |
|---|---|---|
| "a similar count was carried out for the spectrum of (spherical and non-spherical) linear perturbations of the fluid collapse critical solutions, using numerical contour integration in the complex plane of potential mode frequencies" (Sec. VI E) | Gundlach 1998, v2, paragraph "Perturbation method": generic data evolved in τ and the dominant mode read off. Neither version has a contour integral | **NOT SUPPORTED** by the cited work. The contour counts are Hirschmann–Eardley 1995 (Secs. VI–VII) and Gundlach 1997 (App. E), for scalar fields |
| "The nonspherical perturbations of the spherically symmetric critical solution for P = kρ were investigated numerically in a mode ansatz by [Gundlach 1998]. For 0.49 ≲ k < 1, there are multiple unstable modes." (Sec. V B) | Gundlach 1998 has c_s² = 1/3 only and no mode ansatz. The k ranges are in the abstract of Gundlach 2002 | **MISATTRIBUTED** (*inferred*: Gundlach 2002 is meant) |

## Addendum (2026-11-13): references of #620, the published γ and Δ below D = 14

Checked by the subagent of #620. Each entry was compared with its INSPIRE record (`inspirehep.net/api/literature`:
title, authors, journal, volume, page or article number, year and DOI) and its arXiv abstract page (title, versions,
journal reference), both opened in this session. Each paper's arXiv source was then read for its values
([REVIEW_GHMG25.md](REVIEW_GHMG25.md) §8).

| Entry | INSPIRE record | arXiv, version read | Verdict |
|---|---|---|---|
| D. Garfinkle, C. Cutler and G. C. Duncan, *Choptuik scaling in six dimensions*, PRD 60, 104007 (1999), doi:10.1103/PhysRevD.60.104007 | 505541 | gr-qc/9908044v1 (the only version) | OK |
| M. Birukou, V. Husain, G. Kunstatter, E. Vaz and M. Olivier, *Scalar field collapse in any dimension*, PRD 65, 104036 (2002), doi:10.1103/PhysRevD.65.104036 | 581516 | gr-qc/0201026v2 (20 Apr 2002) | OK. The arXiv title is "Spherically symmetric scalar field collapse in any dimension"; the title given here is INSPIRE's |
| V. Husain, G. Kunstatter, B. Preston and M. Birukou, *Anti-de Sitter gravitational collapse*, CQG 20, L23–L30 (2003), doi:10.1088/0264-9381/20/4/101 | 598687 | gr-qc/0210011v2 (6 Feb 2003) | OK |
| E. Sorkin and Y. Oren, PRD 71, 124005 (2005), doi:10.1103/PhysRevD.71.124005 | 676110 | hep-th/0502034v2 (6 Jun 2005) | OK, as in §1 |
| J. Bland, B. Preston, M. Becker, G. Kunstatter and V. Husain, CQG 22, 5355–5364 (2005), doi:10.1088/0264-9381/22/24/009 | 687871 | gr-qc/0507088v2 (30 Aug 2005) | OK. The page left unverified in §1 and §5 is on the INSPIRE record |
| J. Bland and G. Kunstatter, *The 5-D Choptuik critical exponent and holography*, PRD 75, 101501 (2007), doi:10.1103/PhysRevD.75.101501 | 745509 | hep-th/0702226v1 (the only version) | OK |
| T. Taves and G. Kunstatter, *Higher dimensional Choptuik scaling in Painleve Gullstrand coordinates*, PRD 84, 044034 (2011), doi:10.1103/PhysRevD.84.044034 | 898119 | 1105.0878v2 (26 Jul 2011) | OK. The journal, unverified in [LIT_REVIEW.md](LIT_REVIEW.md), is on the INSPIRE record and in the arXiv journal reference |
| B. Porto Veronese and C. Gundlach, PRD 106, 104044 (2022), doi:10.1103/PhysRevD.106.104044 | 2153661 | 2209.08404v1 (the only version) | OK. INSPIRE's title is "Critical phenomena in a gravitational collapse with a competing scalar field and gravitational waves in 4+1 dimensions", arXiv's "Critical phenomena in gravitational collapse with competing scalar field and gravitational waves, in 4+1 dimensions" |
| S. Hod and T. Piran, *Fine structure of Choptuik's mass scaling relation*, PRD 55, R440 (1997), doi:10.1103/PhysRevD.55.R440 | 420223 | gr-qc/9606087v2 (4 Jul 1996) | OK. Claim check: ϖ = Δ/β (abstract), with ϖ ≈ 4.6 at D = 4 (the source's figure captions), so its Δ is the period of the metric |

## Addendum (2026-11-14, issue #733): Miller's backward recurrence, Olver's and Gautschi's algorithms, DLMF 3.6

Checked by the agent of issue #733 on 2026-11-14. Each entry was compared with its Crossref record (where it has a
DOI), its zbMATH Open record (through the API), its entry in DLMF's bibliography, which gives its MathSciNet number,
and, for the four works read, the work's own first and last pages. MathSciNet itself was not opened. The content is
recorded in [LIT_REVIEW.md](LIT_REVIEW.md), addendum of issue #733, rows B1–B8.

| Entry | Checked against | Verdict |
|---|---|---|
| W. G. Bickley, L. J. Comrie, J. C. P. Miller, D. H. Sadler, A. J. Thompson, *Bessel Functions, Part II: Functions of Positive Integer Order*, British Association for the Advancement of Science, Mathematical Tables vol. X, Cambridge University Press (1952), xl + 255 pp. | DLMF (authors, title, series, volume, publisher, "Reprinted, with corrections, in 1960", ISBN 0-521-04321-2, MR 0050973); zbMATH 0049.09409 (authors, title, series vol. 10, xl + 255 pp., 1952); the Internet Archive item britishassociati0000wgbi (the five authors, Cambridge University Press, ISBN 9780521043212, 1952); Open Library, ISBN 0521043212; the reference lists of Gautschi 1967 [5], Olver 1967a [1] and Gautschi 1997b [1] | OK (bibliographic). MINOR: DLMF's locator is pp. xvi–xvii and the others' p. xvii, *(unverified)* against the volume. DLMF ties the ISBN to the 1960 reprint, while the archive and Open Library records date it 1952 |
| W. Gautschi, *Computational aspects of three-term recurrence relations*, SIAM Rev. 9(1), 24–82 (1967), doi:10.1137/1009002 | Crossref; zbMATH 0168.15004; DLMF (MR 0213062); the PDF's first page ("SIAM REVIEW Vol. 9, No. 1, January, 1967", received February 17, 1966, revised July 18, 1966) and its last page, 82 | OK |
| F. W. J. Olver, *Error analysis of Miller's recurrence algorithm*, Math. Comp. 18(85), 65–74 (1964), doi:10.1090/S0025-5718-1964-0169406-9 | Crossref; zbMATH 0115.34502 (with JSTOR's DOI 10.2307/2003406); DLMF (MR 0169406); Olver 1967a [3]; Gautschi 1967 [38] | OK (bibliographic). The year is 1964. #733's assignment dates it 1967 |
| F. W. J. Olver, *Numerical solution of second-order linear difference equations*, J. Res. Nat. Bur. Standards Sect. B 71B(2–3), 111–129 (1967), doi:10.6028/jres.071B.018 | Crossref (issue "2 and 3", first page 111, April 1967); zbMATH 0171.36601 (pages 111–129, the DOI); DLMF (MR 0221789, no DOI given); the PDF's head ("Vol. 71B, Nos. 2 and 3, April-September 1967", "(May 4, 1967)") and its last page, 129 | OK |
| F. W. J. Olver, D. J. Sookne, *Note on backward recurrence algorithms*, Math. Comp. 26(120), 941–947 (1972), doi:10.1090/S0025-5718-1972-0331826-1 | Crossref; zbMATH 0261.65080; DLMF (MR 0331826) | OK (bibliographic) |
| J. Wimp, *Computation with Recurrence Relations*, Applicable Mathematics Series, Pitman Advanced Publishing Program, Boston (1984), ISBN 0-273-08508-5 | zbMATH 0543.65084 (series, publisher, XIII + 310 pp.); DLMF (ISBN, MR 0727118); Open Library, ISBN 0273085085 (publisher, series, 1984, 310 pages) | OK (bibliographic) |
| W. Gautschi, *The computation of special functions by linear difference equations*, in S. Elaydi, I. Győri, G. Ladas (eds.), *Advances in Difference Equations* (Veszprém, 1995), Gordon and Breach, Langhorne PA (1997), 213–243, ISBN 90-5699-521-9 | zbMATH 0892.65008 (editors, the Second International Conference on Difference Equations, Veszprém, August 7–11, 1995, publisher, pages, ISBN); DLMF (MR 1636326); the scan's page numbers, 213 to 243 | OK (bibliographic). No DOI was found |
| NIST Digital Library of Mathematical Functions, §3.6, *Linear Difference Equations*, https://dlmf.nist.gov/3.6, Release 1.2.8 of 2026-09-15 | the page itself | OK |

Claim check of the sentence that names the method:

| Sentence (location) | Source and locator | Verdict |
|---|---|---|
| "Solving a recurrence backward for its minimal solution is Miller's method" (FACTORED_HORIZON.md 3.3) | Miller's algorithm as DLMF 3.6(iii), Gautschi 1967 §3 and Olver 1967a §8 describe it: homogeneous, second order, with trial values and a normalization. The form the note uses, an inhomogeneous recurrence with an end condition of zero, is Olver 1967a §3 and Gautschi 1997b (2.14), and Olver 1967a §8 calls it a generalization of Miller's algorithm | PARTIAL: the credit belongs to Olver and Gautschi (LIT_REVIEW.md, addendum of #733, discrepancy 1) |

## Addendum (2026-12-03, issue #349): the quad-double reference

Checked by the runner of #349 (web search, bibliographic records), when the footnotes that SOFTWARE.md,
notes/SOLVER_HP.md and notes/LARGE_D_WALL.md cite were defined in those files. The other seven entries of those
footnotes are checked above.

| Entry | Checked against | Verdict |
|---|---|---|
| Y. Hida, X. S. Li, D. H. Bailey, *Algorithms for quad-double precision floating point arithmetic*, Proc. 15th IEEE Symposium on Computer Arithmetic (ARITH-15), 155–162 (2001) | two bibliographic records of the proceedings (bib-bvb.de, cdi_ieee_primary_930115: ARITH-15, 11–17 June 2001, Vail, CO, pages 155–162, IEEE Computer Society; researchr.org HidaLB01), which give the DOI as 10.1109/ARITH.2001.930115; the abstract (a quad-double is an unevaluated sum of four doubles, at least 212 bits) and the earlier working version of 30 October 2000 (NERSC/UNT archive copy) | OK (bibliographic); the proceedings' own pages were not opened, so the page range rests on the records. The footnote does not print the DOI |

## Addendum (2026-12-03, issue #344): Rozali–Way's equation numbers and the works of EEG_PROFILE.md §5

The notes cite Rozali & Way's equations by number. The question was whether the numbers are those of the journal
version, JHEP 11 (2018) 106, which the papers cite.

How the records were reached. Pages were downloaded with `curl` under its own identity and read as text.

- Springer: the article path `link.springer.com/article/10.1007/JHEP11(2018)106` returned a 3 kB bot page. The two URLs
  that `WebSearch` surfaced, `link.springer.com/doi/10.1007/JHEP11(2018)106` and
  `link.springer.com/10.1007/JHEP11(2018)106`, returned the abstract page without the body, which links the article PDF
  (`/content/pdf/10.1007/JHEP11%282018%29106.pdf`).
  That PDF (484 kB) was converted with `pdftotext -layout` and read. A retry of the article path under a browser's
  user-agent string was refused by the session's policy and was not repeated.
- INSPIRE: `inspirehep.net/api/literature?q=arxiv:<id>`, fields titles, authors, publication_info, dois, preprint_date.
- arXiv: the listing (`arxiv.org/abs/<id>`) and ar5iv/HTML v1 for the text.

| Entry | Source and locator | Verdict |
|---|---|---|
| Rozali & Way, JHEP 11 (2018) 106: the equation numbers cited in the notes, (9a)–(9c), (10), (12) | the journal PDF, Sec. 2.2 and 2.3: "equations (2.8)" with (2.8a), (2.8b), (2.8c); the exact oscillaton (2.9); $`r_{\rm div}`$ (2.11); Sec. 3.5, Eq. (3.20). arXiv v1 (the only version, ar5iv text) has the same numbers | FIX: (9a)–(9c) → (2.8a)–(2.8c), (10) → (2.9), (12) → (2.11); the same in the journal and in arXiv v1 |
| Rozali & Way, title and journal | INSPIRE: *Gravitating scalar stars in the large D limit*, M. Rozali, B. Way, JHEP 11 (2018) 106, DOI 10.1007/JHEP11(2018)106; the arXiv listing (submitted 26 Jul 2018) is titled *Gravitating Scalars and Critical Collapse in the Large D Limit* | OK (the title differs between arXiv and the journal, as noted before) |
| Price & Pullin, Phys. Rev. D 54, 3792 (1996), gr-qc/9601009 | INSPIRE: *Analytic approximations to the space-time of a critical gravitational collapse*, pages 3792–3799, DOI 10.1103/PhysRevD.54.3792; the arXiv listing (submitted 9 Jan 1996) spells the title "spacetime" | OK |
| Ecker, Ecker & Grumiller, arXiv:2611.07007 | INSPIRE and the arXiv listing: *Critical collapse remains discretely self-similar at large D*, C. Ecker, F. Ecker, D. Grumiller, submitted 4 Nov 2026, gr-qc; no journal reference | OK |

Fixes applied: the equation numbers, in 21 places of eight files:

- `notes/LIT_REVIEW.md`: nine, five in the Rozali–Way row and four in other entries;
- `notes/DINF_ANALYTIC.md` (three), `notes/EEG_PROFILE.md` (one), `notes/LARGE_D_WALL.md` (one),
  `notes/REFEREE_SIM.md` (one) and `notes/SUPERCRITICAL.md` (two);
- the docstrings of `solver/inner_analytic/oscillaton_lin.py` (one) and `solver/supercrit/rw_oscillaton.py` (three).

The EEG paper's own "Eq. (10)" in `EEG_PROFILE.md` §1 is not Rozali–Way's and stays. The physics paper has no Rozali–Way
equation number.

## Addendum (2026-12-09, issue #1233): references of `hp/taylor_discs.py`

Checked by search on 2026-12-08, as recorded in section 9 of `I1233-mm5/criteria.md` of the raw-data repository. No page
was read beyond its record. What was not verified is marked *(unverified)*.

| Entry | Source and locator | Verdict |
|---|---|---|
| Domb, Sykes, Proc. R. Soc. Lond. A 240, 214–228 (1957) | Scilit record; DOI 10.1098/rspa.1957.0078 | Record verified. Not read. That it gives the ratio method for a radius and an exponent is the repository's own description *(unverified)*. |
| Hunter, Baker, Phys. Rev. B 19, 3808 (1979), "Methods of series analysis. III. Integral approximant methods" | DOI 10.1103/PhysRevB.19.3808 | Record verified. Not read. Whether any part of the series (Part I, PRB 7, 3346 (1973) *(unverified)*; Part II, Baker and Hunter, PRB 7, 3377 (1973), verified by a listing) gives a ratio method for complex singularities *(unverified)*. |
| Mercer, Roberts, SIAM J. Appl. Math. 50, 1547–1565 (1990), "A centre manifold description of contaminant dispersion in channels with varying flow properties" | DOI 10.1137/0150091 | Record verified. Not read. Whether it holds a ratio method for complex singularities *(unverified)*. |
| Allen, Technometrics 16, 125–127 (1974) | search record | Record verified. Not read. That it defines the leave-one-out residual e_i/(1 − H_ii) (PRESS) *(unverified)*. |
| de Prony (1795), the recurrence for sums of exponentials | none | *(unverified)*. Named only for the idea of method B in `taylor_discs.py`. |
| Baldomá, Guardia, Pelinovsky, "On a countable sequence of homoclinic orbits arising near a saddle–center point", Commun. Math. Phys. 406, 215 (2025), arXiv:2412.01563 | arXiv abstract page; DOI 10.1007/s00220-025-05381-8 | Record verified. Read by the sprite that computed ε_n (their equation, Theorems 1.1 and 1.2); not reread by a separate agent. |
| Malomed, Wagenknecht, Champneys, Pearce, "Accumulation of embedded solitons in systems with quadratic nonlinearity", arXiv:nlin/0505012 (2005) | arXiv PDF | Record verified (four authors; the sprite's text named three, corrected). Read by the sprite (Eqs. 12, 28–38); not reread by a separate agent. Journal version *(unverified)*. |

## Addendum (2026-12-17, issue #378): Hirschmann–Eardley 1995's γ, the arXiv listing against the v3 text

Checked on 2026-12-17 on the Mac with curl, which reached arxiv.org, export.arxiv.org and inspirehep.net;
journals.aps.org answered 403 (a browser check), so the published APS abstract was not seen. Fetched:

- gr-qc/9506078: the arXiv abstract page and API record; the v3 source, `arxiv.org/src/gr-qc/9506078v3` (gzip tar,
  sha256 `e7966a77afbf09495e68e6458cb98666d2535301f7bdfdee690928c74b8cf94f`; `9506078.tex`, dated 21 Aug 1995, and
  `fig1.eps`); the v1 and v2 sources answer 404 (withdrawn); INSPIRE's record.
- gr-qc/9604019 v1 source (sha256 `8911a769870911e47eb30f4490b8c0b5169794d2ecc47dc73ae161f9d24d62af`), gr-qc/9712084 v3
  source (sha256 `53c87917699a32d7e3d970fee33d902e4f1486b167f7f8864d39c16a4d2dc6ed`), their arXiv abstract pages and
  INSPIRE records.

The content is recorded in [LIT_REVIEW.md](LIT_REVIEW.md), addendum of issue #378. No text in the three sources is
addressed to an AI agent.

**HE95b's γ, where each value is printed:**

| Where | What it prints |
|---|---|
| arXiv listing, abstract field (abstract page and API) | "γ ≈ 0.387106" |
| INSPIRE record, abstract | "γ ≈ 0.387106" (the arXiv abstract) |
| v3 source, abstract | "γ ≈ 0.387111 ± 0.000003" |
| v3 source, Sec. I (the outline of the results) | "γ ≈ 0.387111 ± 0.000003" |
| v3 source, Sec. VII ("Results") | "σ = −2.58324i ± 0.00002i", "a critical exponent of γ = 0.387111 ± 0.000003", and the same γ in its last paragraph |
| v3 source, Sec. VIII ("Discussion and Conclusion") | "γ = 0.387111 ± 0.000003", displayed |

The string 387106 does not occur in the v3 source. Also confirmed there: the pair "σ = ±(3.50224 ± 0.00001) −
(0.25867 ± 0.00001)i" (Sec. VII), γ = −1/Im σ and the sentence on the lower half plane (Sec. III), as
matter/COMPLEX_CRITICAL.md §2 quotes them.

**Entries:**

| Entry | Checked against | Verdict |
|---|---|---|
| E. W. Hirschmann, D. M. Eardley, *Critical exponents and stability at the black hole threshold for a complex scalar field*, Phys. Rev. D 52, 5850–5856 (1995), arXiv:gr-qc/9506078, doi:10.1103/PhysRevD.52.5850 | INSPIRE (title, authors, PRD 52, 5850–5856, 1995, the DOI); arXiv (v1 29 Jun 1995 and v2 7 Jul 1995 withdrawn, v3 21 Aug 1995; journal-ref "Phys.Rev. D52 (1995) 5850-5856"); the v3 source (title, authors); doi.org (redirects to link.aps.org) | OK, as in the addendum of issue #619 |
| C. Gundlach, *Understanding critical collapse of a scalar field*, Phys. Rev. D 55, 695–713 (1997), arXiv:gr-qc/9604019, doi:10.1103/PhysRevD.55.695 | INSPIRE (title, author, PRD 55, 695–713, 1997, the DOI); arXiv (v1 8 Apr 1996, the only version; journal-ref "Phys.Rev. D55 (1997) 695-713"); the source (title, dated 8 April 1996) | OK, as `Gundlach1997` in §1 |
| C. Gundlach, *Critical phenomena in gravitational collapse*, Adv. Theor. Math. Phys. 2, 1–49 (1998), arXiv:gr-qc/9712084, doi:10.4310/ATMP.1998.v2.n1.a1 | INSPIRE (title, author, Adv. Theor. Math. Phys. 2, 1–49, 1998, the DOI); arXiv (v1 21 Dec 1997, v2 9 Jan 1998, v3 27 Jan 1998; journal-ref "Adv.Theor.Math.Phys.2:1-49,1998"); doi.org (redirects to link.intlpress.com) | OK |

**Claim check of every quote of HE95b's γ:**

| Sentence (location) | Source and locator | Verdict |
|---|---|---|
| matter/CSS.md §4, row "κ = 0: λ (real)": "γ = 0.387106 [HE95b] (λ = 2.58327)" | the listing's abstract only; the v3 text gives 0.387111 ± 0.000003 (Sec. VII) | **FIX (applied)**: both values, each with its source |
| matter/CSS.md, "Result in brief": the free complex scalar "reproduces Hirschmann–Eardley (ω = 1.9154446899, γ = 0.3871055, …)" | ours lies within neither value (matter/published_compare.csv) | **FIX (applied)**: ω and the pair reproduced, γ given against both values |
| matter/CSS.md §13, [HE95b]: "γ ≈ 0.387106 and a growing oscillatory mode (abstract)" | the listing's abstract | **FIX (applied)**: both values, and the pair from Sec. VII |
| matter/LITERATURE.md §7.2: "[HE95b] find γ ≈ 0.387111" | v3, Sec. VII and abstract: 0.387111 ± 0.000003 | **FIX (applied)**: the error, σ and the listing's value |
| matter/COMPLEX_CRITICAL.md §2: the quotes of σ, the pair and "γ = 0.387111 ± 0.000003" | v3, Secs. III and VII | SUPPORTED |
| matter/COMPLEX_CRITICAL.md §5: ours "matches the listing" | ours is 5.1×10⁻⁷ below the listing's 0.387106, outside the half unit of its last digit, 5×10⁻⁷ (matter/published_compare.csv) | **FIX (applied)** |
| matter/CSS_STABILITY.md §2.2: γ at κ = 0 against HE97's 0.3871 | — | HE95b's two values added |
| matter/published_values.csv, the two HE95b rows | v3 text (0.387111, ± 3×10⁻⁶) and the listing's abstract (0.387106) | SUPPORTED: one row per value, each with its source |
| LARGE_D.md (a part of the README for check_numbers.py), "ω = 1.9154447 and γ = 0.3871055 for the free complex scalar (Hirschmann and Eardley)", under "The D = 4 values are reproduced" | ours lies within neither value | **FIX (applied)**: ω and the pair reproduced, γ against the text's value (#378) |
| paper/physics/main.tex, §"Axion–dilaton and complex scalar": "our codes reproduce [...] γ = 0.3871055 for the free complex scalar" | the same | **FIX (applied)**: ω and the pair reproduced, γ against the text's value (#378) |

## Addendum (2026-12-17, issue #378): Hirschmann–Eardley 1997 for the README

Checked on 2026-12-17 by web search, which reached the APS abstract page
(journals.aps.org/prd/abstract/10.1103/PhysRevD.56.4696), the DOI and the arXiv abstract page of gr-qc/9511052.

| Entry | Checked against | Verdict |
|---|---|---|
| E. W. Hirschmann, D. M. Eardley, *Criticality and bifurcation in the gravitational collapse of a self-coupled scalar field*, Phys. Rev. D 56, 4696 (1997), arXiv:gr-qc/9511052, doi:10.1103/PhysRevD.56.4696 | APS abstract page (title, authors, PRD 56, 4696, 1997); arXiv (gr-qc/9511052, the same title and authors, submitted November 1995) | OK: README footnote [^26] and the physics paper's `HirschmannEardley1997` |

**Claim check:** the README's "the CSS can be critical only above a coupling κ_c(D) where that pair turns stable[^26]"
rests on the abstract, which says the self-similar solutions become unstable to perturbations away from
self-similarity in a Hopf-type bifurcation, with the free complex scalar (κ = 0) on the unstable side and the
axion–dilaton (κ = 1) on the stable side. Its D = 4 value, κ ≈ 0.0754, is quoted from Gundlach's review, not read in
the paper's body. SUPPORTED for the sentence, which cites it for the bifurcation; the κ_c values are this repository's.

## Addendum (2026-12-24, issues #1326 and #361): the works of the LIT_REVIEW.md entry on several echoing solutions

Checked on 2026-12-24 on the sprite with curl against INSPIRE (`literature?q=arxiv:...`), the arXiv API and Crossref.
The records are in `~/out1326lit/bib_inspire.txt`, `bib_arxiv.txt` and `bib_crossref.txt`, to go into the raw-data
folder of the issue. Rows L1–L41 are those of [LIT_REVIEW.md](LIT_REVIEW.md), last entry. "OK" means authors, title,
journal, volume, page and year agree with the record. INSPIRE does not index most mathematics, so those were checked in
Crossref and the arXiv API.

| Entry | Checked against | Verdict |
|---|---|---|
| Gundlach, Phys. Rev. D 55, 695 (1997), gr-qc/9604019 | INSPIRE | OK |
| Martín-García, Gundlach, Phys. Rev. D 68, 024011 (2003), gr-qc/0304070 | INSPIRE | OK |
| Gundlach, Martín-García, Living Rev. Relativ. 10, 5 (2007), 0711.4620 | INSPIRE | OK |
| Gundlach, Hilditch, Martín-García, arXiv:2507.07636 (2025) | INSPIRE | OK, no journal reference |
| Sorkin, Oren, Phys. Rev. D 71, 124005 (2005), hep-th/0502034 | INSPIRE | OK |
| Bland, Preston, Becker, Kunstatter, Husain, Class. Quantum Grav. 22, 5355 (2005), gr-qc/0507088 | INSPIRE | OK (five authors; the first four appear in INSPIRE's short list) |
| Bland, Kunstatter, Phys. Rev. D 75, 101501 (2007), hep-th/0702226 | INSPIRE, Crossref | OK |
| Taves, Kunstatter, Phys. Rev. D 84, 044034 (2011), 1105.0878 | INSPIRE | OK |
| Garfinkle, Cutler, Duncan, Phys. Rev. D 60, 104007 (1999), gr-qc/9908044 | INSPIRE | OK |
| Rozali, Way, JHEP 11, 106 (2018), 1807.10283 | INSPIRE | OK. INSPIRE title "Gravitating scalar stars in the large D limit", arXiv title "Gravitating Scalars and Critical Collapse in the Large D Limit" |
| Clark, Pimentel, JHEP 11, 017 (2025), 2504.10590 | INSPIRE | OK |
| Clark, Pimentel, 2612.11914, 2612.11918, 2612.11898 (Dec 2026) | INSPIRE | OK, preprints |
| Ecker, Ecker, Grumiller, Jechtl, SciPost Phys. 20, 176 (2026), 2602.10185 | INSPIRE | OK |
| Ecker, Ecker, Grumiller, Phys. Rev. Lett. 136, 191401 (2026), 2601.14358 | INSPIRE | OK |
| Ecker, Ecker, Grumiller, 2611.07007 (Nov 2026) | INSPIRE | OK, preprint |
| Lai, Wen, Phys. Rev. D 114, 124073 (2026), 2610.04960 | INSPIRE | OK |
| Cicortas, Kehle, Arch. Ration. Mech. Anal. 250, 37 (2026), 2412.09540 | INSPIRE, and the reference list of 2610.06678 | OK |
| Reiterer, Trubowitz, Commun. Math. Phys. 368, 143 (2019), 1203.3766 | INSPIRE | OK |
| Hirschmann, Eardley, Phys. Rev. D 52, 5850 (1995), gr-qc/9506078 | INSPIRE | OK |
| Choptuik, Hirschmann, Liebling, Pretorius, Phys. Rev. D 68, 044007 (2003), gr-qc/0305003 | arXiv API, Crossref | OK |
| Frolov, Phys. Rev. D 56, 6433 (1997), gr-qc/9704040 | INSPIRE | OK |
| Garfinkle, Gundlach, Phys. Rev. D 66, 044015 (2002), gr-qc/0205107 | INSPIRE | OK |
| Jałmużna, Gundlach, Chmaj, Phys. Rev. D 92, 124044 (2015), 1510.02592 | INSPIRE | OK |
| Bizoń, Chmaj, Schmidt, Phys. Rev. Lett. 95, 071102 (2005), gr-qc/0506074 and 97, 131101 (2006), gr-qc/0608102 | INSPIRE | OK |
| Bizoń, Commun. Math. Phys. 215, 45 (2000), math-ph/9910026 | INSPIRE | OK |
| Bizoń, Chmaj, Tabor, Nonlinearity 13, 1411–1423 (2000), math-ph/9912009 | arXiv API, Crossref | OK |
| Bizoń, Wasserman, Class. Quantum Grav. 19, 3309–3321 (2002) | Crossref, and the reference list of gr-qc/0608102 | Record OK, paper not obtained. Crossref has a second paper by the same authors, Phys. Rev. D 62, 084031 (2000), not opened |
| Lechner, Thornburg, Husa, Aichelburg, Phys. Rev. D 65, 081501 (2002), gr-qc/0112008 | INSPIRE | OK |
| Bizoń, Tabor, Phys. Rev. D 64, 121701 (2001), math-ph/0105016; Bizoń, Acta Phys. Polon. B 33, 1893 (2002), math-ph/0206004 | INSPIRE | OK |
| Bizoń, Maison, Wasserman, Nonlinearity 20, 2061–2074 (2007), math/0702156 | arXiv API, Crossref | OK |
| Bizoń, Breitenlohner, Maison, Wasserman, Nonlinearity 23, 225 (2010), 0905.3834 | INSPIRE | OK |
| Volkov, Brodbeck, Lavrelashvili, Straumann, Phys. Lett. B 349, 438 (1995), hep-th/9502045 | INSPIRE | OK |
| Choptuik, Chmaj, Bizoń, Phys. Rev. Lett. 77, 424 (1996), gr-qc/9603051 | INSPIRE | OK; read only through search snippets |
| Bartnik, McKinnon, Phys. Rev. Lett. 61, 141–144 (1988); Straumann, Zhou, Phys. Lett. B 237, 353–356 (1990) | Crossref | Records OK, papers not obtained |
| Maeda, Harada, Phys. Rev. D 64, 124024 (2001), gr-qc/0109095 | INSPIRE | OK |
| Merle, Raphaël, Rodnianski, Szeftel, Ann. Math. 196, 567–778 (2022), 1912.10998 | Crossref, arXiv API | OK. Crossref title "On the implosion of a compressible fluid I: Smooth self-similar inviscid profile"; the arXiv title is "On smooth self similar solutions to the compressible Euler equations" |
| Buckmaster, Cao-Labora, Gómez-Serrano, Forum Math. Pi 13, e6 (2025), 2208.09445 | arXiv API, Crossref | OK |
| Merle, Raphaël, Rodnianski, Szeftel, Ann. Math. 196, 779–889 (2022), 1912.11009 | Crossref, arXiv API | OK, abstract read. Crossref title "On the implosion of a compressible fluid II: Singularity formation"; the arXiv title is "On the implosion of a three dimensional compressible fluid" |
| Nussbaum, Duke Math. J. 37, 473–478 (1970) | Crossref (no pages); pages from two reference lists by Mallet-Paret and Nussbaum | Record OK, paper not obtained |
| Biasi, Commun. Nonlinear Sci. Numer. Simul. 103, 106014 (2021), 2104.05728 | arXiv API, Crossref | OK |
| Wang et al. (22 authors), 2509.14185; Wang, Léger, Lai, Buckmaster, 2511.22819 | arXiv API | OK as preprints; no journal reference found *(unverified)* |
| Glogić, Hilditch, Wallauch, 2512.16623 | INSPIRE | OK, preprint |
| Cadiot, Ionescu, Palasek, 2610.06678 | arXiv API | OK, preprint |
| Costin, Donninger, Xia, Nonlinearity 29, 2451–2473 (2016), 1411.2947 | Crossref, arXiv API | OK |
| Costin, Donninger, Glogić, Commun. Math. Phys. 351, 959–972 (2017), 1604.00303 | INSPIRE, Crossref | OK. Crossref gives the issue year as 2016 *(online)* |
| Biernat, Donninger, Nonlinearity 31, 3543–3566 (2018), 1610.09496 | Crossref, arXiv API | OK |
| Bizoń, Glogić, Wasserman, Phys. Rev. D 114, 064021 (2026), 2602.00345 | INSPIRE | OK |
| Bizoń, Kluszczyński, 2610.36784; Bizoń, 2611.21767 and 2611.04861 | INSPIRE | OK, preprints |
| Reiterer, 1510.05310 (2015) | arXiv API; Crossref found nothing | Preprint, no journal reference found *(unverified)* |
| Barker, Zumbrun, Math. Models Methods Appl. Sci. 26, 2451–2469 (2016), 1601.00837 | Crossref | OK |
| Barker, Humpherys, Rudd, Zumbrun, Commun. Math. Phys. 281, 231–249 (2008), 0705.4237 | Crossref | OK |
| Barker, J. Differ. Equ. 257, 2950–2983 (2014), 1401.5371 | Crossref | OK |
| Dahne, Figueras, 2410.05480 | arXiv API; Crossref found nothing | Preprint *(unverified)* |
| Goldstein, Jejjala, 2609.21797 | INSPIRE | OK, preprint |
| Celletti, Chierchia, J. Math. Phys. 28, 2078–2086 (1987); Commun. Math. Phys. 118, 119–161 (1988) | Crossref | Records OK, papers not obtained |
| Hunter, Astrophys. J. 218, 834 (1977) | the reference list of 2612.11918 only | *(unverified)* |
| Bland's thesis; Choptuik, Phys. Rev. Lett. 70, 9 (1993) | Crossref for the second | The thesis was not found *(unverified)*. The second: PRL 70, 9–12 (1993), OK |

No text in the sources read is addressed to an AI agent. Six of them state their own use of an AI system (2610.04960,
2611.07007, 2611.07762, 2610.06678, 2410.05480, 2602.10185), and 2611.07007 cites this repository.

## Addendum (2026-12-24, issue #361, lit3): the three references of A_all and the works of the LIT_REVIEW.md entry on earlier work

Each record was compared on 2026-12-24 with the channel named. Crossref, the arXiv API, INSPIRE and Mathnet answered
from the shell. "Statement" says whether the theorem or result the notes use was read, and where. Commands, hashes and
sizes are in `~/out361lit3/read_log.md` on the sprite.

### The three references

| Reference as used | Checked against | Verdict |
|---|---|---|
| Gohberg and Sigal 1971 (proof/A_all_modes.md §2; proof/A_all_spacetime_review.md, Theorem M) | Mathnet (Mi sm3169, the English PDF read), Crossref (10.1070/SM1971v013n04ABEH003702) | **OK, statement read.** I. C. Gohberg, E. I. Sigal, *An operator generalization of the logarithmic residue theorem and the theorem of Rouché*, Mat. Sb. 84 (126) (4), 607–629 (1971); English: Math. USSR-Sb. 13 (4), 603–625 (1971), received 1970-05-26. Crossref spells the authors "I C Gohberg" and "E I Sigal", Mathnet "Gokhberg". Theorem 2.2 (English p. 610) is the theorem used: A normal wrt Γ, S finitely meromorphic in G and continuous at Γ, ‖A⁻¹(λ)S(λ)‖ < 1 on Γ imply that A + S is normal wrt Γ and M(A + S; Γ) = M(A; Γ). The hypotheses fit the use, see LIT_REVIEW.md, "The three references". The notes' "I read secondary statements" can be updated. The proof (§6) was read only to Lemma 6.1. |
| Ehlich and Zeller 1964 (solver/inner_conv/nk_box.py; proof/A_all.md §7; proof/A_all_box_review.md) | Crossref (10.1007/BF01111276), EuDML 170324, zbMATH Zbl 0131.06602 (review read) | **OK for the record; statement from the zbMATH review, the paper not read** (Springer returned 503). H. Ehlich, K. Zeller, *Schwankung von Polynomen zwischen Gitterpunkten*, Math. Z. 86, 41–44 (1964). Crossref: Ehlich first; EuDML: Zeller first and the year "1964/65"; zbMATH: Ehlich, Zeller. The review states, for the zeros of T_m and a polynomial of degree n < m with \|P(x_μ)\| ≤ 1, that \|P(x)\| ≤ 1/cos(πn/2m) on [−1, 1]. That is the constant and the hypothesis of the notes. The nodes of `nk_box.py` are the zeros of T_N. A linear-program check (`ez_check.py`, log `ez_check.log`) finds the constant attained at N = 6, d = 3 and never exceeded in the cases run; with d − 1 in the formula it fails (exit 1). |
| Trefethen, *Approximation Theory and Approximation Practice*, Theorem 8.2 (proof/A_all.md §7; nk_box.py) | Crossref (2019 edition, 10.1137/1.9781611975949), the book's site (chebfun.org/ATAP, `chap8.m`, SHA-256 42e5252f…) | **Record OK; statement read in the chapter's source file, not in the printed book.** SIAM, Philadelphia; first edition 2013, Extended Edition 2019. The first edition's DOI and page numbers were not found. In the source file Theorem 8.1 gives \|a_k\| ≤ 2Mρ^(−k) (k ≥ 1) and Theorem 8.2 gives ‖f − f_n‖ ≤ 2Mρ^(−n)/(ρ − 1) for the Chebyshev projection f_n, for f analytic in [−1, 1] and continuable to the open Bernstein ellipse E_ρ with \|f\| ≤ M there. The notes' ε = 2Bϱ^(−d)/(ϱ − 1) is (8.2). The coefficient bound is 8.1 in this source, while arXiv:2604.19725 cites "Theorem 8.2" for it. Not resolved without the printed book. |

### The works of the entry

| Entry | Checked against | Verdict |
|---|---|---|
| Reiterer, Trubowitz, Commun. Math. Phys. 368, 143–186 (2019), arXiv:1203.3766 | Crossref (10.1007/s00220-019-03413-8), INSPIRE | OK. K enclosed to 10⁻⁸⁰ (`choptuik.tex`, introduction). |
| Guo, Hadžić, Jang, Schrecker, *Nonlinear stability of the Larson–Penston collapse*, arXiv:2509.12435 (2025) | arXiv API, TeX | OK as a preprint; INSPIRE has no record. No journal reference found *(unverified)*. Theorem "Mode stability" read in the TeX. |
| Guo, Hadžić, Jang, *Naked singularities in the Einstein–Euler system*, Ann. PDE 9, art. 4 (2023), arXiv:2112.10826 | INSPIRE, Crossref (10.1007/s40818-022-00144-3) | OK |
| Guo, Hadžić, Jang, *Larson–Penston self-similar gravitational collapse*, CMP 386, 1551–1601 (2021); Guo, Hadžić, Jang, Schrecker, ARMA 246, 957–1066 (2022) | Crossref | OK, records only |
| Gundlach, talk of 2024-10-03 (Joint Mathematical Relativity Colloquium), slides, 18 pp | The PDF (text layer), SHA-256 92dd902a… | OK; the slides, not a publication. |
| Lanford, *A computer-assisted proof of the Feigenbaum conjectures*, IHES/P/81/17 (April 1981) and Bull. AMS 6 (3), 427–434 (1982) | The IHES preprint (read), Crossref (10.1090/S0273-0979-1982-15008-X) | OK. **Pages: Crossref gives 427–435 and the task and the AMS page give 427–434;** the AMS site returned 403, so not resolved. |
| Lanford, *Computer-assisted proofs in analysis*, Physica A 124, 465–470 (1984) | Crossref (10.1016/0378-4371(84)90262-0), the PDF read | OK |
| Eckmann, Koch, Wittwer, *A computer-assisted proof of universality for area-preserving maps*, Mem. Amer. Math. Soc. 47, no. 289 (1984) | Crossref (10.1090/memo/0289) | Record OK, not read |
| Eckmann, Wittwer, *Computer Methods and Borel Summability Applied to Feigenbaum's Equation*, Lect. Notes Phys. 227 (1985) | Crossref (10.1007/bfb0044703) | Record OK, not read |
| Koch, *On hyperbolicity in the renormalization of near-critical area-preserving maps*, DCDS 36 (12), 7029–7056 (2016) | Crossref (10.3934/dcds.2016106), the author's page (abstract) | OK, abstract read |
| Arioli, Koch, Nonlinear Anal. 113, 51–70 (2015) | Crossref (10.1016/j.na.2014.09.023), the author's PDF | OK, read in part |
| Gameiro, Lessard, SIAM J. Appl. Dyn. Syst. 16, 687–728 (2017); Castelli, Lessard, SIAM J. Appl. Dyn. Syst. 12, 204–245 (2013), arXiv:1112.4874 | Crossref (10.1137/16m1073789); arXiv API; the first read in part from the author's PDF (McGill) | OK. The first: read in part. The second: abstract only. |
| Arioli, Koch, J. Differential Equations 265, 2470–2501 (2018); Arch. Ration. Mech. Anal. 197, 1033–1051 (2010) | Crossref (10.1016/j.jde.2018.04.040; 10.1007/s00205-010-0309-7) | Records OK, not read |
| Barker, Zumbrun, Math. Models Methods Appl. Sci. 26, 2451–2469 (2016) | Crossref (10.1142/s0218202516500585), the author's version read in part | OK |
| Lessard, Mireles James, J. Comput. Dyn. 7 (1), 123–158 (2020) | Crossref (10.3934/jcd.2020005), the PDF | OK, read in part |
| Barker, Nguyen, Sandstede, Ventura, Wahl, Physica D 367, 1–10 (2018), arXiv:1710.02500 | Crossref (10.1016/j.physd.2017.12.002), arXiv API | OK. The arXiv record spells the third author "Sandstone"; Crossref has Sandstede. Abstract only. |
| Cadiot, Lessard, Nave, SIAM J. Appl. Dyn. Syst. 23, 1966–2017 (2024), arXiv:2302.12877 | Crossref (10.1137/23m1607507) | OK, abstract only |
| van der Aalst, Cadiot, Physica D 493, 135240 (2026), arXiv:2509.16693 | Crossref (10.1016/j.physd.2026.135240) | OK; the arXiv title (v5) differs from the journal's ("Existence and orbital stability proofs …"). Abstract only. |
| Beck, Jaquette, SIAM J. Appl. Dyn. Syst. 21, 366–404 (2022), arXiv:2105.06895 | Crossref (10.1137/21m1420095) | OK, abstract only |
| Breden, Cadiot, Zurek, arXiv:2603.27198; Konev, Vyazanitsyn, Knyazev, arXiv:2610.39611 | arXiv API | Preprints *(unverified beyond the record)*; abstracts only |
| Donninger, Bull. Amer. Math. Soc. 61, 659–685 (2024); Costin, Donninger, Glogić, Huang, CMP 343, 299–310 (2016); Donninger, CPAM 64, 1095–1147 (2011) | Crossref | Records OK (the last two as cited in the bibliography of arXiv:2509.12435), not read |
| Rendall, Velázquez, Ann. Henri Poincaré 12, 919 (2011), arXiv:1009.2596, and 18, 3565 (2017), arXiv:1604.06576; Martín-García, Gundlach, Phys. Rev. D 65, 084026 (2002), gr-qc/0112009 | INSPIRE, arXiv API | OK, abstracts read |
| Emparan, Herzog, Rev. Mod. Phys. 92, 045005 (2020), arXiv:2003.11394; Emparan, Suzuki, Tanabe, JHEP 06, 009 (2013), arXiv:1302.6382 | INSPIRE | OK. The first: one section read in the TeX. |
| Christodoulou, Ann. Math. 140, 607 (1994) and 149, 183 (1999); Rodnianski, Shlapentokh-Rothman, Geom. Funct. Anal. 28, 755–878 (2018), arXiv:1705.09674, and Ann. Math. 198, 231–391 (2023), arXiv:1912.08478 | Crossref (10.2307/2118619; 10.2307/121023; 10.1007/s00039-018-0448-9; 10.4007/annals.2023.198.1.3), INSPIRE, arXiv API (abstracts of the last two) | OK. Christodoulou's papers: records only. |
| Singh, Ann. Henri Poincaré 26, 2355 (2025), arXiv:2210.11325; Zhang, An, Ann. Henri Poincaré 19, 619 (2018), arXiv:1509.07956 | INSPIRE | OK, abstracts read |
| Cicortas, Rodnianski, arXiv:2612.15843; Singh, Zheng, arXiv:2605.16095; Bambague, Bezares, Clough, Tobias, arXiv:2610.01964; Nützi, Reiterer, Trubowitz, arXiv:2005.03395 | INSPIRE, arXiv API | Preprints, abstracts read. No journal reference. |
| Ecker, Ecker, Grumiller, *Angle of null energy condition lines in critical spacetimes*, Phys. Rev. D 112, L021505 (2025), arXiv:2411.09233 | INSPIRE | OK, abstract read |
| Martín-García, Gundlach, Phys. Rev. D 59, 064031 (1999), gr-qc/9809059 | INSPIRE | OK |

No text in the sources read is addressed to an AI agent.

## Addendum (2026-12-25, issue #360): Cicortas and Kehle, Bizoń 2611.21767

| Reference | Checked against | Result |
|---|---|---|
| S. Cicortas, C. Kehle, *Discretely self-similar exterior-naked singularities for the Einstein-scalar field system*, arXiv:2412.09540 (submitted 12 December 2024); Arch. Ration. Mech. Anal. 250, article 37 (2026), doi:10.1007/s00205-026-02194-4 | web search: the Springer article page, the arXiv abstract page, INSPIRE's author page and Kehle's MIT research page, all in the search results of 2026-12-25; the pages were not opened | OK. The journal reference is Arch. Ration. Mech. Anal. 250, 37 (2026). Where `notes/LIT_REVIEW.md` lists it as "OK as preprints", the preprint record is right and the journal reference is new |
| P. Bizoń, *Existence of a third self-similar solution of the Yang–Mills equation in high even dimensions*, arXiv:2611.21767 (math-ph, submitted 16 November 2026) | web search: the arXiv abs and pdf pages and the HTML version were listed; only the search summary of the abstract was read | OK as a preprint, by title and abstract. No journal reference found *(unverified)*. Not read in full |

## Addendum (2026-12-25): the reference lists of the two rewritten papers

"Line n" is a line of this file where the entry was checked before. "Search" is a web search of 2026-12-25 whose result
page showed the record. No paper was bought and no site needed a login.

### `paper/math/main.tex`, 24 entries and the two of this project

| Entry | Verified against |
|---|---|
| Choptuik 1993 | publisher (journals.aps.org, line 61) |
| Koike, Hara, Adachi 1995 | publisher (line 62) |
| Gundlach 1995 | arXiv page with its journal reference and DOI (line 125; search) |
| Gundlach 1997 | INSPIRE |
| Reiterer, Trubowitz 2019 | INSPIRE |
| Emparan, Suzuki, Tanabe 2013; Emparan, Herzog 2020 | INSPIRE |
| Ecker, Ecker, Grumiller 2601.14358 and 2611.07007 | INSPIRE; the second is a preprint |
| Cadiot, Ionescu, Palasek 2610.06678 | arXiv API; preprint |
| Clark, Pimentel 2504.10590 and 2612.11914 | INSPIRE; the second is a preprint |
| Rozali, Way 2018 | INSPIRE (journal title; the arXiv title differs) |
| Braaksma 1992 | publisher (numdam, line 217) |
| Combescot et al. 1986; Hong, Langer 1986; Kruskal, Segur 1991 | publisher pages (lines 112 to 114) |
| Xie, Tanveer 2003 | zbMATH 1042.76020 and doi:10.1007/s00205-002-0235-4 as listed by MaRDI, pages 219–286 in a Cambridge reference list (search) |
| Lanford 1982 | Crossref; the 1981 preprint was read |
| Barker, Zumbrun 2016 | Crossref; the authors' version read in part |
| Gohberg, Sigal 1971 | Crossref and Math-Net; the statement read in the English text |
| Trefethen 2019 | Crossref; the statement read in the chapter's source file |
| Ehlich, Zeller 1964 | Crossref (10.1007/BF01111276), EuDML; the zbMATH review read, not the paper |
| Johansson 2017 | HAL record with volume, issue, pages 1281–1292 and doi:10.1109/TC.2017.2690633; arXiv:1611.02831 (search) |

### `paper/physics/main.tex`, the entries not in the list above

| Entry | Verified against |
|---|---|
| Martín-García, Gundlach 2003; Gundlach, Hilditch, Martín-García 2025; Garfinkle, Cutler, Duncan 1999; Sorkin, Oren 2005; Bland et al. 2005; Bland, Kunstatter 2007; Taves, Kunstatter 2011; Hirschmann, Eardley 1995 | INSPIRE |
| Birukou et al. 2002; Husain et al. 2003 | INSPIRE (lines 276 and 277) |
| Bland 2007, thesis | the university's repository page (line 71) |
| Ecker, Ecker, Grumiller, Jechtl 2602.10185; Clark, Pimentel 2612.11918 | INSPIRE; the second is a preprint |
| Bizoń, Chmaj, Schmidt 2006 | INSPIRE |
| Ida 2000 | arXiv page and ADS with the journal reference, Phys. Rev. Lett. 85, 3758–3760 (search) |
| Winicour 2009 | ADS (2009LRR....12....3W) and the publisher's PDF (search) |
| Morrison, Riley, Zancanaro 1962; Wengert 1964; Dekker 1971; Hida, Li, Bailey 2001 | publisher pages and first pages (lines 191 to 193 and 317) |

### Quotations and credits of `paper/physics/main.tex`

Read in the text of the arXiv PDFs, 2026-12-25; the page is that of the PDF.

| Paper | Page | Words |
|---|---|---|
| Gundlach, Phys. Rev. D 55, 695 (1997), arXiv:gr-qc/9604019 | 14 | "they are justified by the fact that the unique solution of the resulting eigenvalue problem coincides with Choptuik's attractor to numerical precision [16]" |
| the same | 7 | "One would therefore expect this boundary value problem to have at most a discrete set of solutions. Numerically I have constructed one such solution. Locally it is unique." |
| Ecker, Ecker, Grumiller, Jechtl, arXiv:2602.10185 | 8 | "In practice, only a single such solution exists, so the CSC and its echoing period ∆ are uniquely determined." |
| the same | 7 | "Regularity at both the center and the SSH reduces the continuum of solutions to a discrete set of allowed echoing periods" |
| the same | 25 | Eq. (70): "Dcrit = 3.755726 ± 10⁻⁶ : ∆ = 3.466772 ± 10⁻⁶" |
| the same | 26 | the exponent at large D "is compatible with the conjecture limD→∞ γ = 1/2, see for instance [12]" (Emparan and Herzog) |
| Emparan, Herzog, Rev. Mod. Phys. 92, 045005 (2020), arXiv:2003.11394 (arXiv page: journal and DOI) | Sec. X.C | "as D grows large, γ approaches the value 1/2. In fact, the data are well approximated by" (1 − 1/D)/2, Eq. (10.3); "more accurate fits are given in (Rozali and Way, 2018)" |
| the same | 17 | "it turns out that for any D there exists a unique solution for a specific value of the echoing period ∆" |
| Bland, PhD thesis, University of Manitoba (2007), handle 1993/20437 | 161 (printed), Eqs. (4.43)–(4.45) | γ(∞) = 0.493 ± 0.007 from Fit 12, whose constant is free; then "it is hypothesized that the functional form of γ (using the results of Fit 13)" has the constant 1/2. The abstract: "a constant of 1/2" |
| Rozali, Way, JHEP 11 (2018) 106, arXiv:1807.10283 | Sec. 2.3, Fig. 2 | "implying a critical exponent γ = 1/2" for the solutions at large D. Fig. 2, the trend of the exponents to 1/2, is "Plot from [47]", Bland's thesis, with its Fit 13 |

### Sources read for the credit sentences of `paper/math` and `paper/echofree`

Read in the text of the arXiv PDFs, 2026-12-25. Journal data are from Crossref.

| Paper | What was read | What it says |
|---|---|---|
| Ecker, Ecker, Grumiller, arXiv:2611.07007 | abstract | "dimensions up to D = 200 [...] We find the fit Δ ≈ 1.6439 + 10.37/D − O(1/D²)" |
| Rozali, Way, J. High Energy Phys. 11 (2018) 106, arXiv:1807.10283 | sections 1, 2 | Eqs. (2.8): the limit equations. γ = 1/2 from the radius where their stars diverge. "it remains unclear whether γ = 1/2 corresponds to the universal critical exponent expected at finite D. Intriguingly, studies of critical collapse in higher dimensions suggest that γ → 1/2 in the large D limit" |
| Bland, Preston, Becker, Kunstatter, Husain, arXiv:gr-qc/0507088 | abstract | the exponent rises "to an asymptotic value at large D of γ ∼ 0.466". So it is not cited for 1/2 |
| Sorkin, Oren, arXiv:hep-th/0502034 | abstract | "γ reaches a maximum [...] around 11 ≤ D ≤ 13". So it is not cited for 1/2 |
| Cicortas, Kehle, Arch. Ration. Mech. Anal. 250, 37 (2026), arXiv:2412.09540 | abstract, section 1 | D = 4. Echoing regions outside the past light cone, smooth on it, with a uniformly small mass aspect ratio. Interior fill-ins are open |
| Glogić, Hilditch, Wallauch, arXiv:2512.16623 | section 1 | Theorem 1.2: echoing solutions in closed form for every d ≥ 1. The n-th is stable with co-dimension n − 1 for radial data in d ≥ 2 |
| Cadiot, Ionescu, Palasek, arXiv:2610.06678 | section 1 | Theorem 1.1: profiles for (d, p) = (9, 3), (7, 5), (6, 7). Blow-up for p = 3 in all d ≥ 9, p = 5 in all d ≥ 7, p = 7 in all d ≥ 6 |
| Halldorsson, J. reine angew. Math. 704 (2015) 209, arXiv:1212.0276 | Theorems 1.1 and 9.1 | all curves in the plane dX² − dT² that move by curvature through scaling and motions of the plane. Theorem 9.1: those that dilate and boost at once |
| Day, Lessard, Mischaikow, SIAM J. Numer. Anal. 45, 1398 (2007) | Crossref entry only | cited for the method |
| Lessard, Reinhardt, SIAM J. Numer. Anal. 52, 1 (2014) | Crossref entry only | cited for the method |

## Addendum (2026-12-26): the README's credits for fitted formulas

| Paper | What was read | What it is cited for |
|---|---|---|
| Padé, Ann. Sci. Éc. Norm. Supér. (3) 9, 3–93 (1892, supplement), doi:10.24033/asens.378 | Crossref and Numdam entries only | the form of a ratio of polynomials. Our formula is a least-squares fit, not an approximant of a power series |
| Ciulli, Fischer, Nucl. Phys. 24, 465–473 (1961), doi:10.1016/0029-5582(61)90413-8, "A convergent set of integral equations for singlet proton-proton scattering" | Crossref entry only | series in a variable that maps a cut plane onto a disc, as later papers credit it |
| Frazer, Phys. Rev. 123, 2180–2182 (1961), "Applications of Conformal Mapping to the Phenomenological Representation of Scattering Amplitudes" | Crossref entry and a search listing of its abstract | the same |

## Addendum (2026-12-26): prior work on the rates in `paper/echofree`

Read in the free copies named. Journal data are from Crossref, and Voros's from Numdam.

| Paper | What was read | What it says |
|---|---|---|
| Voros, Ann. Inst. H. Poincaré A 39 (3), 211–338 (1983), Numdam AIHPA_1983__39_3_211_0 | p. 234 | Eq. (4.29): Σ ħ²ⁿ ∮u₂ₙ dq = (2k + 1)πħ at fixed E. So k + ½ has only odd powers of ħ |
| Noreen, Olaussen, Phys. Rev. Lett. 111, 040402 (2013), arXiv:1209.6242 | section "WKB and Dunham formulas" | "All odd terms beyond n = 1 in the series for S can be written as the derivative of a function which is single-valued". The formula was "first written down by Dunham" |
| Dunham, Phys. Rev. 41, 713–720 (1932) | Crossref entry only | cited for the formula, as the two papers above credit it |
| DLMF, Eqs. 28.8.1 and 30.9.1 | the formulas | the printed terms do not change under (s, h) → (−s, −h) and (q, γ) → (−q, −γ) |
| Bizoń, Commun. Math. Phys. 215, 45–56 (2000), arXiv:math-ph/9910026 | end of section 3 | Eq. (28): Eₙ/Eₙ₊₁ → exp(2π/√7). No correction |
| Bizoń, Maison, Wasserman, Nonlinearity 20, 2061–2074 (2007), arXiv:math/0702156 | Eqs. (42) to (46), Table I | limits of the ratios of the parameters cₙ and of bₙ − b_∞. No correction |
| Bizoń, Breitenlohner, Maison, Wasserman, Nonlinearity 23, 225–236 (2010), arXiv:0905.3834 | Eqs. (36) to (44) | Eq. (42): cₙ is the cube of a linear function of n, for n ≫ 1. No correction |
| Hirschmann, Eardley, Phys. Rev. D 51, 4198–4207 (1995), arXiv:gr-qc/9412066 | the sections on the numerical solution, the table | a complex scalar, "A single new solution was found", ω = 1.9154446 |
| Halldorsson, J. reine angew. Math. 704 (2015) 209, arXiv:1212.0276 | sections 1 and 9, and a search of the whole text for "analytic" and "smooth" | "mean curvature flow of space-like curves in the Minkowski plane". It does not say which curves are analytic at the light cone |
| Gonçalves, preprint, Zenodo 25582424, version 1 (23 December 2026) | title page and the record | "A computer-assisted existence proof for the critical solution of scalar-field collapse in five dimensions" |
| C. Gundlach, Phys. Rev. D 65, 084021 (2002), arXiv:gr-qc/9906124 | arXiv page | title and journal agree |
| J. Celestino, T. W. Baumgarte, Phys. Rev. D 98, 024053 (2018), arXiv:1805.10442 | arXiv page | title and journal agree |
| J. Keir, Class. Quantum Grav. 33, 135009 (2016), arXiv:1404.7036 | arXiv page and its DOI | title, volume and article number agree |
| J. Solanki, V. Perlick, Phys. Rev. D 105, 064056 (2022), arXiv:2201.03274 | arXiv page | title and journal agree |
| P. V. P. Cunha, E. Berti, C. A. R. Herdeiro, Phys. Rev. Lett. 119, 251102 (2017), arXiv:1708.04211 | arXiv page | title and journal agree |
| S. Hod, Phys. Rev. D 110, 064036 (2024), arXiv:2409.07517 | arXiv page | title and journal agree |
| K. R. Meyer, Trans. Am. Math. Soc. 149, 95 (1970) | the journal's page | title, volume and pages agree |
| D. Garfinkle, Phys. Rev. D 63, 044007 (2001), arXiv:gr-qc/0008023 | arXiv source and Crossref | title, volume and article number agree |
| D. Garfinkle, C. Gundlach, Phys. Rev. D 66, 044015 (2002), arXiv:gr-qc/0205107 | arXiv source and Crossref | title, volume and article number agree |
| A. Ori, T. Piran, Mon. Not. R. Astron. Soc. 234, 821–829 (1988), doi:10.1093/mnras/234.4.821 | the paper itself and Crossref | title "A simple stability criterion for isothermal spherical self-similar flow", volume and pages agree |
| T. Hara, T. Koike, S. Adachi, arXiv:gr-qc/9607010 (1996) | arXiv page | "Renormalization group and critical behaviour in gravitational collapse". No journal reference. Phys. Rev. D 59, 104008 (1999), "Critical behavior in gravitational collapse of a perfect fluid" by the same authors, is another paper |
| T. Harada, H. Maeda, Phys. Rev. D 63, 084022 (2001), arXiv:gr-qc/0101064 | arXiv source and Crossref | title, volume and article number agree |
| H. Maeda, T. Harada, Phys. Rev. D 64, 124024 (2001), arXiv:gr-qc/0109095 | arXiv source and Crossref | title, volume and article number agree |
| P. Bizoń, A. Wasserman, Class. Quantum Grav. 19, 3309 (2002), arXiv:gr-qc/0201046 | arXiv source and Crossref | title, volume and page agree |
| I. Olabarrieta, J. F. Ventrella, M. W. Choptuik, W. G. Unruh, Phys. Rev. D 76, 124014 (2007), arXiv:0708.0513 | arXiv source and Crossref | title, volume and article number agree |
| T. Harada, H. Maeda, Class. Quantum Grav. 21, 371 (2004), arXiv:gr-qc/0311014 | arXiv source and Crossref | title, volume and page agree |
| M. W. Choptuik, E. W. Hirschmann, S. L. Liebling, F. Pretorius, Phys. Rev. D 68, 044007 (2003), arXiv:gr-qc/0305003 | arXiv source and Crossref | title, volume and article number agree |
| T. W. Baumgarte, Phys. Rev. D 98, 084012 (2018), arXiv:1807.10342 | arXiv source and Crossref | title, volume and article number agree |
