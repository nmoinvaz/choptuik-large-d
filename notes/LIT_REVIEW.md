# Literature review of the novelty and priority claims

Review of 2026-10-21, following the `lit-review` protocol of the BootLoops skills repository, with the
`reading-contract` rules.

- **Scope.** The novelty and priority claims in [README.md](../README.md),
  [paper/physics/main.tex](../paper/physics/main.tex), [paper/math/main.tex](../paper/math/main.tex) and
  [PROOF.md](../PROOF.md), plus one claim in [GAMMA.md](../GAMMA.md) that backs Proposition 5.
- **No edits to the claims.** Wording is proposed in §2 for the integrator.
- **How the papers were read.** Every statement about a paper's content comes from a page opened in this session
  through the `WebFetch` tool, cited by URL.
- **What the quotes are.** That tool returns an extraction of the page, with verbatim quotes limited to about 120
  characters. The quotes below are as the tool returned them, marked as quotes. They were not byte-compared against the
  PDFs, which is the residual risk of this channel.
- **Labelled inferences.** Inferences of mine are marked *inferred*.
- **Not a fresh reader.** This review was not run in a context free of the authors' framing: I read the README, the
  paper and PROOF.md first.

## 0. The claims (pinned before the search)

| # | Claim | Exact wording and location |
|---|---|---|
| C1 | All-orders freedom of the 1/D expansion (Prop. 1) | README "Large D": "The all-orders statement (Proposition 1), [...] were not found in print." Paper abstract: "We show that the $`1/D`$ expansion of the self-similar field equations can be carried to all orders for any period and any time profile, so the period (and likewise $`\gamma`$) is selected beyond all orders in $`1/D`$." |
| C2 | Closed-form light-cone coefficient $`C(n,s)`$ (Prop. 2) | README: "the exact light-cone coefficient in every dimension (Proposition 2) [...] were not found in print"; after Prop. 2: "what Proposition 2 adds is the closed-form light-cone coefficient for every D and harmonic." |
| C3 | The Stokes reading (Props. 3–4 and the inner problem) | README: "the Stokes reading (Propositions 3–4 and the inner problem) were not found in print." Paper abstract: "which we identify as the Stokes multiplier of a mode born at large self-similar radius"; intro item 3: "a proof that the late orders of the $`1/D`$ series encode that coefficient as a Stokes multiplier". |
| C4 | An $`n`$-free inner problem whose Stokes multipliers select the period | Paper intro item 4: "An $`n`$-free inner problem whose Stokes multipliers, by a conjecture [...] select the period"; abstract: "the vanishing of the Stokes multipliers of an $`n`$-free inner problem". |
| C5 | Proposition 5 makes Rozali–Way's heuristic exact | README: "Proposition 5 turns Rozali and Way's heuristic for γ → 1/2 into an exact statement about the discretely self-similar solution." Paper: "the exact DSS form of the heuristic of Rozali and Way". Prop. 5(i): the inner equations "are the nonlinear heat equation". GAMMA.md §2: "No published work derives λ∞ = 2 for the DSS solution, or the 1/n coefficient." |
| C6 | Numerics: $`\Delta(D)`$ to $`D = 61`$ and a finite limit, against the published $`\Delta\to0`$ | Paper abstract: "$`\Delta(D)`$ [...] at 857 points $`8.25 \le D \le 61.03`$" (implicit priority above $`D = 14`$); "A power-law approach to $`\Delta = 0`$, as conjectured in the literature, is excluded by the data". README: "the published conjecture Δ → 0 as D → ∞ is not supported". |
| C7 | The D = 5 discrepancy with Ecker et al. is a resolution effect | README/paper: "a 6×10⁻⁵ difference at D = 5 that the published higher-resolution data trace to resolution". |
| C8 | The NLO condition of Ecker, Ecker & Grumiller does not select $`\Delta`$ | Paper Sec. eeg: "Within our framework this condition does not select $`\Delta`$"; README: "So Eq. (20) does not select Δ, and Proposition 1 stands." |
| C9 | What is new in the proof problem | PROOF.md Summary: "**What is genuinely new here** is that the unknown is a function of two variables (x, θ), periodic in θ, [...] Neither template has that." |
| C10 | First rigorous derivation of an echo period | PROOF.md Summary: "(A) is a substantial but standard computer-assisted proof; (B) is a research-level paper in exponential asymptotics; together they would be the first rigorous derivation of a critical-collapse echo period." |

(The quotations are copied from the source files; their LaTeX math is shown here in GitHub's math syntax.)

## 1. Closest works

Proximity grades follow the protocol: P2 shares a component; P3 is the same question with other tools, or a
neighbouring question with the same tools; P4 overlaps part of a claim; P5 contains it.

| Work | Grade | Read | What it contains that bears on the claims (verbatim quotes, with locators) |
|---|---|---|---|
| **M. Rozali, B. Way**, *Gravitating scalar stars in the large D limit*, JHEP 11 (2018) 106, arXiv:1807.10283 ([ar5iv](https://ar5iv.arxiv.org/html/1807.10283), [Springer](https://link.springer.com/doi/10.1007/JHEP11(2018)106)) | **P4** for C4 and C5 | Full text through Sec. 2.3 (the extraction stopped there); read in full on 2026-12-03 (#344), see the addendum of that date, which also records that the JHEP version and arXiv v1 number the equations alike | **Setup.** The large-$`D`$ limit of the Einstein–scalar system with time rescaled ("Now we move to the time coordinate" $`\tau=\sqrt D\,t`$, Sec. 2.2) and $`r`$ not rescaled. **Leading order.** At leading order they get $`D`$-free equations, Eqs. (2.8a)–(2.8c), first order in $`r`$ and second order in $`\tau`$, e.g. $`\partial_r\varphi_0 = \frac{r}{\sqrt{1-\delta_0}}\partial_\tau\big(\frac{\partial_\tau\varphi_0}{\sqrt{1-\delta_0}}\big)`$ and $`\partial_r\delta_0 = -2r(\partial_\tau\varphi_0)^2`$ (transcribed by the tool). **Heat form.** Sec. 2.2, at Eq. (2.8c): "the scalar field equation resembles a heat equation with spatial and temporal coordinates swapped." **Exact solutions.** Sec. 2.3: "there is an exact analytic solution to the equations" (the oscillatons, Eq. (2.9)). **γ = 1/2.** The divergence where $`\epsilon^2e^{-\omega^2r^2}=1`$ gives $`r_{\rm div}=\sqrt{2(\epsilon-1)}`$ (Eq. (2.11)) and hence $`\gamma = 1/2`$, with the caveats "While this simple result is suggestive, it remains unclear whether" (Sec. 2.3) and "we therefore cannot use a mass as a measure for the critical exponent". **No DSS.** DSS and $`\Delta`$ are not discussed at large $`D`$. *Inferred:* their regime $`r = O(1)`$, $`\tau = O(1)`$ is the paper's inner region, since $`x = r/(-t) \sim \sqrt n`$ there. Written in $`s = r^2/2`$, their Eq. (2.8c) has the structure of the paper's Prop. 5(i), $`Y_s = c^{-1}\partial_t(c^{-1}\partial_t Y) - Y^3/4`$, up to a field redefinition I did not carry out. |
| **C. Ecker, F. Ecker, D. Grumiller**, PRL 136, 191401 (2026), arXiv:2601.14358 ([HTML v1](https://arxiv.org/html/2601.14358v1)) | **P4** for C1 and C8 | Full text (HTML) | **Expansion.** $`\epsilon = 1/(D-1)`$ (Eq. (2)); the scalar field scales as $`\psi = \epsilon^{-1/2}\sum\psi_n\epsilon^n`$ (Supplement Eq. (S3)). **Leading-order freedom.** "any periodic function $`\beta(\tau)`$ with any echoing period $`\Delta`$ solves our equations of motion" ("Properties of leading order solution"). **NLO selection.** Eq. (20) gives $`\Delta`$ as the ratio of $`\lvert\beta''\rvert`$ to $`3\lvert\beta'\rvert`$ at $`\beta = 0`$, derived from "If $`\beta''+3\beta'`$ does not vanish simultaneously with $`\beta`$" (then $`f\gt1`$). **Limits.** "Existing data [16, 17, 29] suggest $`\Delta\to0`$ as $`D\to\infty`$"; "Numerical and theoretical arguments suggest" $`\lim\gamma=\tfrac12`$, "hinting at a CSS limit [23]" (Summary). **Convergence.** "it would be important to understand whether the 1/D series converges"; "indicating that the large-D expansion is not convergent for $`D \lesssim 100`$" (Supplement). **Not there.** No Stokes phenomena or beyond-all-orders selection; no hypergeometric solution, since the leading-order solutions are elementary. |
| **C. Ecker, F. Ecker, D. Grumiller**, *Angle of null energy condition lines in critical spacetimes*, Phys. Rev. D 112, L021505 (2025), arXiv:2411.09233, doi:10.1103/vpyn-b2fn ([HTML v1](https://arxiv.org/html/2411.09233v1)) | P2: a local quantity of the same critical solution, no claim of ours overlaps | Full text (HTML v1), read through a summarizing fetch, 2026-11-04 | **Quantity.** The lines where the null energy condition saturates, UV/x² = 0, are the zero-curvature lines of R^(D) = −(D−2) e^{2τ} e^{−ω} UV/x², and they meet at the centre x = 0 at a time τ₀ where v₁(τ₀) = 0. **Result.** α = 2 arccot(D − 1) for every D > 3, with α = 2/(D − 1) + O(1/D³) at large D. It is derived locally from a quadratic Taylor expansion at x = 0, "we have no proof of Taylor-expandability around x=0 for arbitrary D>3", from v₁ periodic with zero average and two simple zeros per period. "the dependence on the initial data f₀ and v₀ drops out", and Δ and γ do not enter. **Check.** D = 4 only, read from a plot: "α ≈ 37° ≃ 0.64". **Bearing.** The angle follows from regularity at the centre and the zeros of v₁ being simple, both of which our solver imposes or would show directly. So computing it from our states tests little beyond those, and it is not an independent check of Δ(D). The open part was their assumptions at D ≠ 4. #1150 checked them on ten stored states, D 3.04315 to 1000 (raw `I1150-mac` 9c35df1e, `hp/data/nec_angle.csv`): v₁ has two simple zeros per period at every D, and the measured angle matches 2 arccot(D − 1) within its resolution change from D 4 to 1000 (1.1e-9 at D 4, 1.7e-13 at D 1000; *numerical evidence*). At D 3.04315 and 3.5 the differences are 1.5 and 2.4 times the change on dropping a node, limited by the centre series' radius near the first node (WATCH). |
| **C. Ecker, F. Ecker, D. Grumiller, T. Jechtl**, SciPost Phys. 20, 176 (2026), arXiv:2602.10185 ([PDF](https://arxiv.org/pdf/2602.10185), [v2 HTML](https://arxiv.org/html/2602.10185v2)) | P3 for C6 and C7 | Full text to about 88k characters; the reference list was not reachable | Values at Eqs. (69)–(71) and in the abstract (see REF_CHECK.md §4). Sec. 4.1: "The expansion order around the SSH has to be increased above D=4.8". Sec. 4.2: perturbations "cannot be computed any more with the current method" for $`4.81 \le D \le 5.38`$. Sec. 5.2: "compatible with the conjectures $`\Delta \to 0`$ both for $`D \to \infty`$ and for $`D \to 3^+`$". Sec. 5.3: "compatible with the conjecture" $`\lim\gamma = \tfrac12`$, "see for instance [12]". Ref. [12] could not be identified: the reference list did not come through. An aggregator ([pith.science](https://pith.science/paper/2602.10185)) lists Rozali–Way among the works it cites; unverified. |
| **S.-H. Lai, W.-Y. Wen**, *Polyakov backreaction in large D discretely self-similar collapse*, arXiv:2610.04960 (October 2026) ([HTML](https://arxiv.org/html/2610.04960)) | P3 for C1 and C8 | Full text (HTML) | Builds on EEG: "Following Ref. [12], we work in the past patch of the critical spacetime" (Sec. II.A). "the next-to-leading large-D consistency condition selects $`\Delta = 1`$" (Sec. II.A, unit normalisation). "Uniqueness of the echoing period is not a leading-order statement." (Sec. II.B). The period is "a modulus" fixed by subleading conditions (Sec. IV.C). It does not cite Rozali–Way or this project. **A 2026 paper relies on the NLO selection that C8 disputes.** |
| **C. R. Clark, G. L. Pimentel**, *Black hole critical collapse in infinite dimensions: continuous self-similar solutions*, JHEP 11 (2025) 017, arXiv:2504.10590 ([Springer](https://link.springer.com/article/10.1007/JHEP11(2025)017), [PDF](https://arxiv.org/pdf/2504.10590)) | P3 for C1, C5 and C6 | Full text (PDF extraction) | Large-$`D`$ matched asymptotics for the CSS critical solution, with $`\epsilon = 1/(D-2)`$ (Eq. (2.8)) and regions A/B/C in self-similar time. Footnote 1: "it has not yet been proven that there are no further restrictions from the 'matching' of these asymptotics". CSS-breaking mass exponent: "γ = 2(D−3)/(D−2) ≈ 2 − 2/D" (Eq. (1.5)), with $`M \sim (p-p^*)^\gamma`$ (Eq. (2.1)). The introduction cites [28] for the exponent possibly approaching 1/2. The DSS solution is "only known approximately and numerically" (footnote 5). There is no heat-equation form and no beyond-all-orders discussion. **Not cited in the paper or the README.** |
| **C.-H. Wu**, *Quantum critical collapse in the large D limit*, arXiv:2610.20705 (14 Oct 2026) ([abs](https://arxiv.org/abs/2610.20705)) | P2 | Abstract only | Quantum $`s`$-wave growth in CSS and DSS critical spacetimes at large $`D`$; no $`\Delta`$, $`\gamma`$ or Stokes content in the abstract. |
| **C. Gundlach, D. Hilditch, J. M. Martín-García**, *Critical Phenomena in Gravitational Collapse*, arXiv:2507.07636 ([HTML](https://arxiv.org/html/2507.07636v1)) | P2 | Full text (HTML); read again in full from the arXiv source in the addendum of issue #380, which supersedes this row | No large-$`D`$ results and no limits of $`\Delta`$ or $`\gamma`$. It does not mention Rozali–Way, Clark–Pimentel or Ecker et al. Sec. IV.A.2: Kol "claims to obtain analytic estimates for γ and Δ in arbitrary dimension". Sec. III.C: the critical solution "was determined accurately in [43] by assuming analyticity at the centre of spherical symmetry and at the past light cone". No exponential asymptotics. |
| **B. Kol**, *Choptuik scaling and the merger transition*, hep-th/0502033, DOI 10.1088/1126-6708/2006/10/017 ([PDF v3](https://arxiv.org/pdf/hep-th/0502033v3)) | P2 | Full text (PDF extraction) | For the black-string merger system: Eq. (3.20) "$`\frac{2\pi}{\Delta} = \sqrt{\frac{10 - D}{D - 2}}`$"; Eq. (3.21) "$`\gamma = \frac{1}{4} \left( 1 + \sqrt{\frac{D - 10}{D - 2}} \right)`$" for $`D \ge 10`$. *Inferred (my arithmetic):* $`\gamma\to1/2`$ there too, as $`D\to\infty`$. There is no formula for Choptuik's $`\Delta(D)`$. |
| **R. Emparan, C. P. Herzog**, RMP 92, 045005 (2020) ([PDF](https://arxiv.org/pdf/2003.11394)) | P2 | Partial: the text extraction stops at Sec. V. **Sec. X.C "Critical collapse and Choptuik scaling" is FULL-TEXT-UNREAD** (read later: Addendum 2026-11-09, issue #200), so this grade is a ceiling. | Sec. III.F: "The breakdown is non-perturbative in 1/n"; "non-perturbative corrections = O(n^{-n})"; quasinormal modes as "non-perturbative, or trans-series, corrections". Sec. IV.E.1: "resemble (inhomogeneous) heat equations" (black-brane effective equations). The large-$`D`$ community already knows trans-series effects in $`1/D`$, and heat-like effective equations. |
| **R. Donninger**, J. Evol. Equ. 9, 511 (2009), arXiv:0809.5177 ([PDF](https://arxiv.org/pdf/0809.5177)) | P3 for C2 | Full text (PDF extraction) | "We consider the radial wave equation in similarity coordinates within the semigroup formalism"; "the long time behaviour of the solution is governed by the analytic eigenfunctions". This is 3+1 only, with explicit eigenfunctions $`(1-\rho)^{1-\lambda}-(1+\rho)^{1-\lambda}`$. It gives no connection coefficients and no general $`d`$. |
| Donninger, arXiv:0805.0520; Costin–Donninger–Glogić, arXiv:1604.00303; Donninger–Aichelburg, math-ph/0702025; Biernat–Donninger–Schörkhuber, arXiv:1707.09812 ([ar5iv](https://ar5iv.arxiv.org/html/0805.0520), [PDF](https://arxiv.org/pdf/1604.00303), [PDF](https://arxiv.org/pdf/math-ph/0702025v1), [ar5iv](https://ar5iv.arxiv.org/html/1707.09812)) | P1–P2 for C2 | Partial extractions | None gives the free-wave mode equation in $`d`$ dimensions as $`{}_2F_1`$ with a Gamma-function connection coefficient at the light cone. Costin–Donninger–Glogić reduce to Heun equations and state "the general connection problem for these equations is unresolved" (Sec. 4). |
| **R. H. Price, J. Pullin**, *Analytic approximations to the spacetime of a critical gravitational collapse*, gr-qc/9601009 ([ar5iv](https://ar5iv.labs.arxiv.org/html/gr-qc/9601009)) | P2 for C2 and C4 | Partial here; the whole text, through the references, was read on 2026-12-03 (#344), see the addendum of that date | Abstract: "the critical solution can be well approximated by a flat spacetime scalar field solution"; the matching "yields the right order of magnitude for the oscillations". This is an early flat-space (free-wave) reading of the echo. Cited in both papers. |
| **R. B. Paris**, *Asymptotics of the Gauss hypergeometric function with large parameters, I*, J. Classical Anal. 2 (2013) 183–203 ([PDF](https://files.ele-math.com/articles/jca-02-15.pdf)) | P2 for C3 (Prop. 4) | Full text (PDF extraction) | Large-$`\lambda`$ asymptotics of $`F(a+\epsilon_1\lambda, b+\epsilon_2\lambda; c+\epsilon_3\lambda; z)`$. The singularities in the $`\tau`$-plane occur "at $`\tau = 2\pi k i\varepsilon`$" and "$`\tau = \Psi(1/z)+2\pi k i`$" (Sec. 3.2), the analogue of Prop. 4's $`\tau_\ell`$, and there is a Stokes discussion in Sec. 4.2. Large $`c`$ alone is only quoted: "An exception is the case when only the parameter c is large" (Sec. 1). |
| N. M. Temme, *Large parameter cases of the Gauss hypergeometric function* (JCAM 2003) ([ResearchGate page](https://www.researchgate.net/publication/2524192_Large_Parameter_Cases_of_the_Gauss_Hypergeometric_Function)) | P1–P2 | Abstract only | Large $`a`$, $`b`$, $`c`$ cases; no statement on exponentially small terms visible. |
| **M. Reiterer, E. Trubowitz**, CMP 368, 143 (2019), arXiv:1203.3766 ([PDF](https://arxiv.org/pdf/1203.3766), [Springer](https://link.springer.com/article/10.1007/s00220-019-03413-8)) | **P3, contradicts C10 as worded** | Introduction and abstract | "We prove rigorously the existence of a real analytic solution"; "The proof is computer assisted." The introduction, after Fig. 1: "Here $`K \approx 1.72`$ and we prove", followed by Eq. (2), which encloses $`K`$ to 80 digits, "consistent with the numerical result 3.445452402(3) for 2K". **This is a rigorous enclosure of the $`D = 4`$ echo period.** Cited in PROOF.md but not in the paper. |
| T. Taves, G. Kunstatter, arXiv:1105.0878 ([PDF](https://arxiv.org/pdf/1105.0878)) | P2 for C6 | Full text (extraction) | Reliable $`\gamma`$ and echo period for $`D = 4`$–$`7`$; at $`D = 8`$ the values are tentative. "Since we are limited at the moment to D ≤ 7 we cannot make any definitive claims about the asympotic behaviour." Not cited. |
| J. Bland, PhD thesis (2007) ([PDF](https://mspace.lib.umanitoba.ca/bitstreams/319e409d-2cfd-46d5-93ca-2bc913dbbbfb/download)) | P2 for C6 | Abstract and front matter (OCR) | "the critical solution of the theory at the limit of large dimension is discretely self-similar with a period of 5/2". |

## 2. Verdicts, stated against interest

**C1, Prop. 1 (all-orders freedom). New with required engagement.**
- **Prior work.**
  - *EEG.* They have the same outer expansion and the same leading-order freedom, but conclude the opposite at
    next-to-leading order: Eq. (20) "fixes the period".
  - *Lai & Wen (Oct 2026).* They adopt EEG's NLO selection ("selects $`\Delta = 1`$").
  - *Clark & Pimentel.* They flag the open "matching" restrictions in their own CSS expansion.
- **Not found.** No work was found that proves all-orders freedom of the $`1/D`$ expansion for DSS solutions.
- **Required.** The claim stands only together with the Sec. eeg rebuttal and with the ansatz stated wherever the claim
  appears. The abstract states it without the ansatz.
- **Proposed abstract wording:** "Within the scaling measured on the solutions (integer powers of $`1/D`$ after an
  overall $`D^{-1/2}`$), the $`1/D`$ expansion of the self-similar field equations can be carried to all orders for any
  period and any time profile; the next-to-leading-order condition of Ref. [EEG] is satisfied for every period (Sec.
  eeg)."
- **Cite** Lai & Wen (arXiv:2610.04960) in Sec. eeg as a work that uses that condition.

**C2, Prop. 2 ($`C(n,s)`$ in closed form). New as far as this review can see, with required credit; scope the
sentence.**
- **Prior work.** Donninger (3+1) gives the analytic modes of the free radial wave equation in similarity coordinates.
  In $`D = 4`$ these already imply that no time-periodic mode is analytic at the light cone.
- **Not found.** No source in the search gives the $`d`$-dimensional hypergeometric reduction with the explicit
  connection coefficient.
- **Not novel in method.** The coefficient is a direct application of Gauss's connection formula (DLMF 15.8.4).
- **Search coverage.** The mathematical literature on self-similar blowup (Donninger–Schörkhuber, Glogić, Bizoń and
  coauthors) was searched by keyword but not exhaustively (gap statement), so the residual risk is real.
- **Proposed README wording:** "We did not find the explicit coefficient $`C(n,s)`$ for general $`D`$ in print; it
  follows from Gauss's connection formula once the mode equation is recognised as hypergeometric. In $`D = 4`$ the
  absence of analytic time-periodic modes follows from Donninger's analytic-mode analysis."

**C3, Stokes reading (Props. 3–4). New in this application, with credit; Prop. 4's mathematical content is a standard
computation and should be presented as an instance.**
- **Not found.** No critical-collapse or large-$`D`$ paper in the search uses Stokes multipliers or late-order
  (Dingle) analysis for the selection of $`\Delta`$:
  - EEG: none;
  - the 2025 review: none;
  - Clark–Pimentel: none.
- **What the large-D literature already has.** Emparan & Herzog Sec. III.F treat "non-perturbative, or trans-series,
  corrections" in $`1/n`$ for quasinormal modes. That should be credited as the large-$`D`$ precedent for trans-series
  effects.
- **Prop. 4.** It is a Watson/Darboux late-terms analysis of a Gauss function with one large parameter. Paris (2013)
  works out the analogous $`\tau`$-plane singularity structure for large-parameter $`{}_2F_1`$.
- **Proposed paper wording (intro item 3):** "...and, for the leading-order (hypergeometric) series, an explicit
  late-order analysis (Watson's lemma and Darboux's method) showing that its divergence encodes $`C(n,s)`$ as a Stokes
  multiplier."
- **Proposed README wording:** "were not found in print" -> "were not found in the critical-collapse or large-$`D`$
  literature searched (see notes/LIT_REVIEW.md)".

**C4, the $`n`$-free inner problem. At risk as worded: credit Rozali & Way.**
- **The overlap.** Rozali & Way derived the $`D`$-independent leading-order Einstein–scalar equations in the regime
  where time is rescaled by $`\sqrt D`$ (Eqs. (2.8a)–(2.8c)). They noted that "the scalar field equation resembles a
  heat equation with spatial and temporal coordinates swapped" and found exact (non-DSS) solutions of it.
- **Same regime.** *Inferred:* that regime is the paper's inner region $`x\sim\sqrt n`$.
- **What is new.** Posing the DSS problem there, its Stokes multipliers, and the selection conjecture.
- **What should not be presented as new.** The inner equations themselves, and the heat-equation form.
- **Proposed paper wording (Sec. inner, first paragraph):** "At $`x \sim \sqrt n`$ the expansion is not uniform; there
  the equations reduce to the $`n`$-free leading-order system of Rozali and Way [RW, Eq. (2.8)], written here in
  self-similar variables."
- **Check to make.** Write out the variable map between $`(y,\sigma,c)`$ and $`(\varphi_0,\delta_0)`$, and verify it
  symbolically. I did not do this; it is the cheapest check that the identification is exact.

**C5, Prop. 5. New with required credit; "exact statement" overstated.**
- **Not found.** No source derives an exact $`\lambda = 2`$ mode for the DSS solution:
  - Rozali & Way: oscillaton heuristic, explicitly "suggestive";
  - Clark & Pimentel: CSS, with a mass exponent from CSS-breaking modes;
  - EEG and EEGJ: they report the conjecture;
  - Kol: a different system.
  GAMMA.md's "No published work derives λ∞ = 2 for the DSS solution, or the 1/n coefficient" survives as far as
  searched.
- **The heat-equation form (Prop. 5(i)).** It must credit Rozali & Way (see C4).
- **What is exact and what is conditional.** The mode is exact for the $`D = \infty`$ inner problem. $`\gamma_\infty =
  1/2`$ for the DSS solution follows only under Conjecture 1, uniqueness of the unstable mode and continuity of
  $`\lambda(D)`$. The paper body says this; the README sentence does not.
- **Proposed README wording:** "Proposition 5 gives an exact $`\lambda = 2`$ mode of the $`D = \infty`$ inner equations
  (the leading-order large-$`D`$ system of Rozali and Way, whose heat-like structure they noted), generated by the
  shift of $`r^2`$. Under Conjecture 1, uniqueness of the unstable mode and continuity of $`\lambda(D)`$, it gives
  $`\gamma_\infty = 1/2`$ for the discretely self-similar solution: the DSS counterpart of Rozali and Way's heuristic."
- **Clark–Pimentel in GAMMA.md.** Their exponent ($`2(D-3)/(D-2)`$ for mass, Eq. (1.5)) uses a mass convention and a
  CSS background. Reconcile it with the radius convention before citing it as support or contrast.

**C6, numerics to D = 61 and a finite limit. Supported as far as searched, with required credit.**
- **No computation above D = 14 found.** Prior numerics:
  - Garfinkle et al. ($`D=6`$);
  - Sorkin–Oren ($`D \le 14`$);
  - Bland et al. ($`3.5 \le D \le 14`$);
  - Taves–Kunstatter ($`D \le 7`$, 8 tentative);
  - Bland's thesis;
  - EEGJ ($`3.05 \lt D \lt 5.5`$).
- **Possible competitor.** EEG mention moderate-$`D`$ numerics "[25]" as work in progress. A per-author recency sweep
  of the Vienna group is owed (gap statement), so a near-simultaneous competitor cannot be excluded.
- **The contradiction claim.** "The published conjecture $`\Delta \to 0`$ is not supported" is a fair reading: EEG
  "suggest" it from "existing data", and EEGJ call their data "compatible with" it.
- **Attribution fix for $`\gamma \to 1/2`$.** The intro attributes this conjecture to EEG and EEGJ (REF_CHECK.md §4).
  Proposed wording: "Ecker, Ecker and Grumiller constructed analytic DSS solutions at large $`D`$ and, with [EEGJ],
  conjectured $`\Delta \to 0`$; $`\gamma \to 1/2`$ had been argued by Rozali and Way [RW] and is discussed in
  [EEG, EEGJ, CP]."
- **Add Clark & Pimentel** (JHEP 11 (2025) 017) to the introduction as the other large-$`D`$ critical-collapse
  analysis.

**C7, the D = 5 discrepancy.** This is not a novelty claim. The checkable parts are supported (REF_CHECK.md §4). The
repository comparison was not repeated here.

**C8, EEG Eq. (20) does not select $`\Delta`$.** This contradicts a published PRL. The paper's argument is
substantive:
- $`b \ge 1`$ holds globally;
- the truncated square;
- the data violate Eq. (20).

The verdict is unchanged, but the engagement is incomplete. Add Lai & Wen 2026, which builds on Eq. (20). Quote EEG's
own derivation step ("If $`\beta''+3\beta'`$ does not vanish simultaneously with $`\beta`$" then $`f\gt1`$), so that
readers see which inequality is at issue.

**C9, "genuinely new: two variables, periodic in θ". Survives as worded; low confidence.**
- **Scope.** The sentence is scoped to "neither template" (Xie–Tanveer; Baldomá–Capiński–Guardia–Seara).
- **Not read.** I read neither template's full text: metadata only (FULL-TEXT-UNREAD), so this verdict is a ceiling.
- **Update (#365, 2026-12-18).** Xie–Tanveer (ARMA 2003) and Tanveer–Xie (CPAM 2003) were then read in full (§6.2).
  Their unknown is one function of one complex variable, and their inner equation is one scalar ODE, so the sentence
  holds as scoped for that template.
- **Update (2026-12-26).** Baldomá–Capiński–Guardia–Seara (arXiv:2206.13840, TeX) was read in part: the abstract, the
  introduction, the inner equation, the plan of the method and its algorithm. The estimates and their proofs were not
  read. The unknowns are two functions of one complex variable, so the sentence holds for this template too, as far as
  read. The paper encloses a Stokes constant Θ and shows Θ ≠ 0 in two examples. In the parts read it does not solve for
  a parameter at which Θ vanishes.
- **Nearest prior.** Lombardi's monograph (oscillatory component; metadata read) and Costin–Tanveer's PDE Borel
  summability (metadata read). PROOF.md itself names both, which is the right engagement.

**C10, "the first rigorous derivation of a critical-collapse echo period". Contradicted as worded.**
- **The contradicting work.** Reiterer & Trubowitz, CMP 368, 143 (2019) prove the existence of Choptuik's solution
  with a computer-assisted proof and enclose $`K`$ ($`\Delta = 2K`$) to 80 digits: "Here $`K \approx 1.72`$ and we
  prove" Eq. (2). That is a rigorous determination of the $`D = 4`$ echo period.
- **Proposed PROOF.md wording:** "together they would be the first rigorous derivation of the large-$`D`$ limit of the
  echo period from the $`D = \infty`$ equations (at $`D = 4`$, Reiterer and Trubowitz enclosed $`\Delta`$ rigorously
  by a computer-assisted existence proof)."
- **Also cite Reiterer–Trubowitz in the paper.** It is the computer-assisted-proof incumbent for this solution (see
  REFEREE_SIM.md).

## 3. Credit list, diffed against the bibliographies

These works were verified in this session and are missing from the paper's bibliography. Rozali & Way is cited, but
its overlap (C4, C5) is not acknowledged.

| Work | Why it belongs | Verified entry |
|---|---|---|
| Clark & Pimentel 2025 | the other large-$`D`$ critical-collapse analysis; EEG cite it for $`\gamma\to1/2`$ | C. R. Clark, G. L. Pimentel, *Black hole critical collapse in infinite dimensions: continuous self-similar solutions*, JHEP 11 (2025) 017, arXiv:2504.10590 ([Springer](https://link.springer.com/article/10.1007/JHEP11(2025)017)) |
| Lai & Wen 2026 | builds on EEG's NLO selection, which Sec. eeg disputes | S.-H. Lai, W.-Y. Wen, *Polyakov backreaction in large D discretely self-similar collapse*, arXiv:2610.04960 ([HTML](https://arxiv.org/html/2610.04960)); no journal-ref seen |
| Reiterer & Trubowitz 2019 | rigorous, computer-assisted results on Choptuik's solution, including $`\Delta`$ | Commun. Math. Phys. 368, 143–186 (2019), arXiv:1203.3766 ([Springer](https://link.springer.com/article/10.1007/s00220-019-03413-8)) |
| Taves & Kunstatter 2011 | earlier higher-$`D`$ numerics | T. Taves, G. Kunstatter, *Higher dimensional Choptuik scaling in Painlevé–Gullstrand coordinates*, arXiv:1105.0878 ([PDF](https://arxiv.org/pdf/1105.0878)). The journal is unverified: the [APS DOI page for PRD 84, 044034](https://link.aps.org/doi/10.1103/PhysRevD.84.044034) showed only "received 15 May 2011", not the title. |
| Price & Pullin 1996 | flat-space (free-wave) analytic approximation of the critical solution, a precursor of the leading-order picture | gr-qc/9601009 ([ar5iv](https://ar5iv.labs.arxiv.org/html/gr-qc/9601009)). Phys. Rev. D 54, 3792 (1996), from the arXiv DOI field and an institutional record (notes/PAPER_FIXES.md); now cited in both papers. |
| Kol 2006 | analytic $`\gamma(D)`$, $`\Delta(D)`$ for the merger analogue; cited by the 2025 review as analytic estimates in arbitrary $`D`$ | hep-th/0502033, DOI 10.1088/1126-6708/2006/10/017 ([abs](https://arxiv.org/abs/hep-th/0502033v3)) |
| Wu 2026 | DSS at large $`D`$ (quantum) | arXiv:2610.20705 ([abs](https://arxiv.org/abs/2610.20705)) |
| Baldomá, Capiński, Guardia & Seara 2023 | computer-assisted proof of a Stokes constant: the CAP precedent for the M = 1 certificate | J. Nonlinear Sci. 33 (2023), DOI 10.1007/s00332-022-09882-x ([recercat](https://www.recercat.cat/handle/2445/195109?show=full)) |
| Paris 2013 | large-parameter $`{}_2F_1`$ asymptotics with Stokes phenomena (Prop. 4 context) | J. Classical Anal. 2 (2013) 183–203 ([PDF](https://files.ele-math.com/articles/jca-02-15.pdf)) |

## 4. Synonym family (built during the search)

- large $`D`$ / large dimension / infinite dimensions / $`1/D`$ expansion;
- DSS / discretely self-similar / echoing / "critical spacetime crystal" (EEGJ's coinage) / scaling constant $`K`$
  ($`\Delta = 2K`$, Reiterer–Trubowitz);
- echo period / echoing period / self-similarity period;
- inner problem / oscillaton / oscillating soliton star (Rozali–Way);
- light cone / past light cone / self-similarity horizon (SSH);
- Stokes multiplier / Stokes constant / exponentially small / beyond all orders / non-perturbative / trans-series;
- similarity coordinates / self-similar coordinates / analytic modes;
- critical exponent / Choptuik exponent / scaling exponent / Lyapunov exponent.

"Self-similarity horizon" and "oscillaton" were found mid-review. They were not re-run as separate queries on every
engine (owed).

## 5. Search ledger

All searches ran on 2026-10-21 with the session's `WebSearch` tool (a US web index; some queries in "extended" mode).
The year range is unrestricted unless a year is named.

- **Large-D and priority queries.**
  - "large D limit Choptuik critical collapse echoing period 2026" (extended): found Lai–Wen, Wu and EEGJ v2.
  - "Rozali Way large D critical collapse cited by 2025 2026 discretely self-similar large dimension" (extended).
  - "\"large D\" critical collapse \"1/D expansion\" self-similar echoing period selection \"beyond all orders\" OR
    \"exponentially small\" OR \"Stokes\"" (extended): nothing beyond the known papers and this project's own
    repository.
  - "Emparan Suzuki Tanabe large D gravitational collapse scalar field critical phenomena".
  - "Ecker Ecker Grumiller large D discrete self-similar Physical Review Letters 2026 volume 136" (extended).
  - "pith.science 2601.14358 ... citations".
  - "Barak Kol Choptuik scaling merger transition analytic estimates gamma Delta arbitrary dimension".
  - "Emparan Herzog ... \"Critical collapse and Choptuik scaling\" ar5iv".
  - "Reiterer Trubowitz \"Choptuik's critical spacetime exists\" ...".
  - "\"3.445452402\" Choptuik echoing period Delta": found Price–Pullin and others.
- **Prop. 2 queries.**
  - "free wave equation similarity coordinates d dimensions mode solutions hypergeometric function analytic at light
    cone eigenvalues" (extended).
  - "\"self-similar\" scalar wave equation flat space \"hypergeometric\" \"past light cone\" discretely self-similar
    linear solutions not analytic" (extended).
  - "Costin Donninger Glogić mode stability self-similar wave maps higher dimensions hypergeometric connection
    coefficients".
  - "Donninger Schörkhuber free wave equation similarity coordinates d dimensions spectrum eigenvalues hypergeometric
    \"2F1\" self-similar blowup" (extended).
- **Prop. 4 queries.**
  - "Gauss hypergeometric function large c asymptotic expansion exponentially small Stokes phenomenon Paris"
    (extended).
  - "Olde Daalhuis hypergeometric function large parameter c resurgence late terms Borel".
- **Bibliographic searches** (about 45 queries, used for REF_CHECK.md, e.g. "Ecker Grumiller Jechtl critical spacetime
  crystal continuous dimension SciPost" and "Gundlach Hilditch Martín-García \"Critical phenomena in gravitational
  collapse\" Living Reviews in Relativity 2025"). Several of them also served as recall checks.
- **2026-11-08, issue #172 (the forms of arXiv:2611.07007's Eq. (16)).** `WebSearch` in standard mode unless marked,
  and the INSPIRE REST API through `WebFetch`. The queries are verbatim; what each surfaced is in the raw-data
  repository, `I172-mac/search_log.md` (commit 46443de).
  - Critical collapse: "Choptuik critical solution Fourier coefficients odd harmonics decay echo profile analytic
    approximation"; "Hirschmann Eardley critical collapse complex scalar field discretely self-similar echoing time
    dependence Fourier analytic"; "critical collapse echoing \"Fourier coefficients\" \"decay exponentially\" complex
    tau singularity strip Choptuik spacetime analyticity harmonics geometric ratio"; "\"Poisson kernel\" critical
    collapse OR \"discretely self-similar\" OR echoing Fourier harmonics model".
  - Large D: "\"2611.07007\" critical collapse discretely self-similar large D"; "Emparan Suzuki Tanabe large D
    effective theory non-uniform black string profile analytic solution Fourier"; "Ecker Grumiller large D echo profile
    \"damping constant\" geometric Fourier coefficients model q delta 2026".
  - Echoes in other fields: "gravitational wave echoes exotic compact objects transfer function geometric series 1/(1 -
    R e^{2i omega}) template"; "Mark Zimmerman Du Chen \"A recipe for echoes from exotic compact objects\" transfer
    function geometric series Physical Review D 2017"; "Fabry-Perot field transmission geometric series multiple
    reflections 1/(1 - r1 r2 e^{-2i phi}) Airy distribution Ismail Optics Express 2016"; "Ismail Kores Geskus Pollnau
    \"Fabry-Pérot resonator: spectral line shapes, generic and related Airy distributions\" Optics Express 24 16366";
    "Fabry-Perot transmitted field amplitude \"t_1 t_2\" e^{-i\phi} \"1 - r_1 r_2 e^{-2i\phi}\" sum over round trips
    derivation arXiv"; "ccrma Julius Smith feedback comb filter amplitude response \"1 + a_M\" cos transfer function
    H(z) = b0/(1 + aM z^-M)".
  - Breathers, period doubling and log-periodicity: "sine-Gordon breather Fourier series in time odd harmonics geometric
    arctan sin"; "sine-Gordon breather Fourier expansion in time harmonics coefficients sech exact \"breather\"
    \"Fourier coefficients\" decay exponentially odd harmonics"; "Birnir McKean Weinstein \"rigidity of sine-Gordon
    breathers\" Fourier series time harmonics"; "Segur Kruskal nonexistence of small-amplitude breather solutions phi^4
    harmonics expansion exponentially small 1987 Physical Review Letters"; "Akhmediev breather analytic Fourier spectrum
    geometric decay harmonics closed form Dudley Genty Dias Kibler Akhmediev 2009 Optics Express"; "Akhmediev breather
    spectrum \"geometric\" sidebands amplitude ratio analytic \"triangular\" spectrum log scale modulation instability";
    "Feigenbaum onset spectrum of turbulence period doubling subharmonics amplitude ratio geometric 1979 Physics Letters
    A"; "Sornette discrete scale invariance log-periodic oscillations harmonics Fourier series amplitudes decay
    geometric \"log-periodic\" higher harmonics"; "\"discretely self-similar\" OR \"log-periodic\" profile \"geometric
    series\" harmonics closed form rational function Fourier \"single pole\" model".
  - Identities: "Gradshteyn Ryzhik 1.447 sum p^k sin kx = p sin x/(1 - 2p cos x + p^2) Fourier series"; "conjugate
    Poisson kernel Fourier series sum r^|n| sign(n) e^{in theta} = 2 r sin theta/(1 - 2 r cos theta + r^2) textbook";
    "encyclopediaofmath conjugate Poisson integral kernel \"conjugate Poisson kernel\" circle r sin / (1 - 2r cos +
    r^2)"; "Fourier series \"arctan\" \"2r sin\" \"1-r^2\" sum r^(2n+1) sin((2n+1)x)/(2n+1) identity"; "hippopede Booth
    lemniscate inverse of ellipse with respect to its centre MacTutor famous curves"; "Geer \"rational trigonometric
    approximations using Fourier series partial sums\" Journal of Scientific Computing 1995 Fourier-Padé"; "periodic
    function times trigonometric polynomial equals trigonometric polynomial Fourier coefficients linear recurrence
    constant coefficients rational generating function theorem"; "Koepf \"trigonometric holonomic\" Fourier coefficients
    recurrence linear differential equation arXiv"; "Sulem Sulem Frisch tracing complex singularities with spectral
    methods analyticity strip Fourier coefficients exponential decay rate 1983".
  - The forms themselves: "\"inverse of an ellipse\" Fourier series harmonics \"1/(e^{-i\theta}\" OR \"reciprocal of
    an ellipse\" complex parametrization geometric series odd harmonics"; "echo profile \"odd harmonics\" \"geometric\"
    amplitudes constant ratio \"phase\" self-similar periodic profile Fourier fit closed form \"1 + q^2 + 2q cos\""
    (extended); "Fourier series \"cos x/(1 + a cos 2x)\" OR \"cos θ/(1 + ε cos 2θ)\" odd harmonics geometric
    coefficients closed form"; "periodic waveform \"harmonics in geometric progression\" odd harmonics closed form sum
    \"1 - 2a cos 2\" signal \"only odd harmonics\" geometric".
  - INSPIRE: `q=arxiv 2611.07007` (recid 3223940, 0 citations); `q=arxiv 2601.14358` and `q=refersto:recid:3109820`
    (5 citing records); `q=arxiv gr-qc/0304070` and `q=refersto:recid:617314` (49); `q=arxiv 1807.10283` and
    `q=refersto:recid:1684230` (13). The API ignores the form `refersto:arxiv:<id>` and then returns an unfiltered list,
    so the recid form is the one to repeat.
- **2026-11-09, issue #198 (Fabry–Pérot and nonlinear cavities, Fratini et al.'s later work).** `WebSearch` in
  standard mode, and the INSPIRE REST API through `WebFetch`. The queries are verbatim in the raw-data repository,
  `I198-mac/search_log.md` (commit 92526ac), with what each surfaced; shortened here.
  - The linear cavity: Ismail–Kores–Geskus–Pollnau's title with "arXiv"; "Fabry-Perot plane-parallel Gaussian beam
    transmission sum over round trips diffraction walk-off amplitude power law Airy function modified"; the
    Gires–Tournois all-pass formula; "\"generic Airy distribution\" Fabry-Perot \"Lorentzian finesse\" Pollnau"; the
    Wikipedia article's mode-profile and frequency-dependent-reflectivity sections; the Optica page of Opt. Express 24,
    16366 (allowed domains); Marques's angular Airy function; Madsen–Zhao's book with "z-transform ARMA poles zeros
    coupled cavities"; "multilayer thin film stack equal optical thickness layers transmission coefficient all-pole
    z-transform digital filter analogy" (nothing on thin films).
  - Nonlinear cavities: the titles of Ikeda (1979), Coen–Haelterman (1997), Hansson–Wabnitz (2015), Lugiato–Lefever
    (1987), Haelterman–Trillo–Wabnitz (1992), Ikeda–Daido–Akimoto (1980) and Felber–Marburger (1978); "Parra-Rivas
    Gomila Gelens Lugiato-Lefever numerical continuation AUTO bifurcation diagram ... period-doubling arXiv";
    Chembo–Yu's modal expansion; "Gomila Scroggie Firth ... saddle-loop homoclinic period diverges logarithmically
    unstable cavity soliton separatrix"; "optical bistability middle branch unstable saddle switching time
    logarithmic divergence critical slowing down" (no logarithmic law); "Hill's method Floquet-Fourier-Hill
    Lugiato-Lefever stability" (no LLE paper with Hill's method); Deconinck–Kutz (2006) with "spurious eigenvalues
    convergence"; "Kerr microresonator breather soliton periodic orbit numerical continuation Floquet multipliers Newton
    shooting harmonic balance"; "Ikeda map period-two state fixed point of the twice-iterated map ... Floquet
    stability fiber ring cavity".
  - Fratini et al.: "Filippo Fratini later work nonlinear Fabry-Perot quantum mirror rectification ... Google Scholar"
    (no Google Scholar page surfaced).
  - INSPIRE: `q=arxiv 1410.5972` (recid 3025790, 57 citations); `q=refersto:recid:3025790` (57 records);
    `q=a F.Fratini.1 or a Fratini, Filippo` (17); `q=refersto:recid:3027964` (21).
- **2026-11-09, issue #200 (the superconducting threshold, mean-field exponents, RG limit cycles and viscosity).**
  `WebSearch` in standard mode, and the INSPIRE REST API through `WebFetch`. The queries are verbatim in the raw-data
  repository, `I200-mac/search_log.md` (commit 61bc23f), with what each surfaced; shortened here.
  - Q1: Mariño–Reis's title with "BCS gap non-perturbative perturbative series ground state energy"; the titles of BCS
    (1957) and Cooper (1956) with "pdf" (records only); "\"beyond all orders\" OR \"exponential asymptotics\"
    superconductivity gap equation Stokes phenomenon trans-series BCS essential singularity resummation" (nothing on
    the gap equation itself).
  - Q2 and Q3: Thouless's 1960 title with "pair susceptibility divergence T-matrix pole" (secondary sources only);
    "Vollhardt review infinite dimensions mean-field theory exact \"1/sqrt(d)\" hopping scaling Metzner Vollhardt 1989
    Ising model Weiss mean field exact d to infinity arXiv"; "upper critical dimension mean-field exponents exact above
    d=4 Ginzburg criterion large-N saddle point exponent 1/2 order parameter beta=1/2 why"; "Penrose criterion plasma
    instability argument principle winding number Nyquist count unstable modes dielectric function zeros upper half
    plane" (lecture notes only).
  - Q4: "holographic superconductor large D limit 1/D expansion critical temperature analytic"; "dynamical formation
    of hairy black hole holographic superconductor critical behavior threshold scaling law Choptuik-like time evolution
    charged scalar AdS" (no threshold-scaling study).
  - Q5: "\"Russian doll\" renormalization group superconductivity LeClair Roman Sierra limit cycle BCS".
  - Q6: "critical collapse viscous fluid black hole threshold self-similar bulk viscosity shear viscosity critical
    exponent" (nothing on viscous critical collapse); "Emparan Suzuki Tanabe large D effective theory black brane
    viscous fluid shear viscosity eta/s = 1/4pi \"large D\" hydrodynamics"; "holographic superfluids Landau criterion
    quasinormal mode crosses real axis instability critical velocity Amado Arean Jimenez-Alba Landsteiner"; "Landau
    criterion superfluidity critical velocity onset of dissipation review Leggett \"Superfluidity\" Reviews of Modern
    Physics 1999" (Leggett's review did not surface).
  - INSPIRE: `q=t viscous and t collapse and (t critical or t self-similar or t threshold)` (1 record);
    `q=(t viscosity or t viscous or t dissipative or t "Israel-Stewart") and (t "critical collapse" or t "critical
    phenomena" or t "gravitational collapse")` (25); `q=refersto:recid:371808 and (t viscous or t viscosity or t
    dissipative or t heat or t kinetic or t Vlasov or t collisionless or t anisotropic)` (2); `q=(t Choptuik or t
    "critical collapse" or t "critical gravitational collapse" or t "critical phenomena") and (t superconductor or t
    superconducting or t superfluid or t hairy or t hair)` (2); `q=(t "limit cycle" or t "limit cycles" or t "discrete
    scale invariance" or t Efimov or t "Russian doll") and (t superconductor or t superconductivity or t BCS or t
    "Cooper pair" or t "Cooper pairs")` (5); `q=refersto:recid:1267488` (45); `q=refersto:recid:1684230` (13);
    `q=refersto:recid:1736509` (38); `q=(t "large D" or t "large dimension" or t "infinite dimensions" or t "1/D
    expansion") and (t collapse or t "horizon formation" or t "mean field" or t threshold or t critical)` (7); and three
    batches of `q=arxiv <id> or ...` for the bibliographic records.
- **2026-11-09, issue #221 (Pollnau and Eichhorn's resonator work).** `WebSearch` in standard mode, and the OpenAlex,
  Europe PMC, Unpaywall and INSPIRE REST APIs through `WebFetch`. The queries are verbatim in the raw-data repository,
  `I221-mac/search_log.md` (commit 4ecb5c2), with what each surfaced; shortened here.
  - Part II and later work: `Pollnau Eichhorn "Spectral coherence, Part II"`, the same with "factor of two threshold"
    and with "Progress in Quantum Electronics 2021 2022 2023", and "Markus Pollnau laser linewidth 2021 OR ... 2025"
    (Part I only, each time).
  - Ismail et al.: the full title with "pdf"; the title with the Twente and KTH repository domains; the SPIE companion
    paper's title. Europe PMC `DOI:10.1364/OE.24.016366` (PMID 27464090); Unpaywall (the KTH DiVA copy).
  - Line shapes and thresholds: "Fabry-Perot resonator transmission \"branch point\" OR \"branch cut\" pole complex
    frequency frequency-dependent mirror reflectivity analytic continuation line shape" (nothing on branch points);
    "laser threshold pole crosses real axis complex frequency \"gain equals loss\" ... Pollnau spectral-coherence
    factor" (the S-matrix-pole picture of threshold, not opened); the title and authors of Vujnović et al. (no arXiv
    copy).
  - OpenAlex: Part I (W3010732843) and `filter=cites:` (43 records); Ismail et al. (W2461253794, 305 citations) and
    `filter=cites:` with a title search for pole, singularity, analytic, Lorentzian, Airy, line shape, Fano, zero,
    threshold or branch (16 records); Pollnau's works since 2017 (60) and with "spectral coherence" in the title (10,
    Part I the only one of this line); Eichhorn's works since 2016 with resonator or linewidth words (20).
  - INSPIRE: `q=a Pollnau` (0 records); the `refersto:doi:` form is ignored by the API (an unfiltered list), so INSPIRE
    gives no chain for this line of work.

## 6. Read ledger

- **Full text, through WebFetch extraction:**
  - Rozali–Way (Secs. 1–2.3 only);
  - EEG (HTML v1);
  - EEGJ (up to Sec. 6; no reference list), with spot checks on v2;
  - Lai–Wen;
  - Clark–Pimentel;
  - the 2025 review (HTML);
  - Kol (v3 PDF);
  - Donninger 0809.5177;
  - Costin–Donninger–Glogić 1604.00303;
  - Donninger–Aichelburg;
  - Paris 2013;
  - Taves–Kunstatter;
  - Martín-García–Gundlach 2003 (for Eq. (58));
  - Xie 1610.00076 (theorems);
  - Bland's thesis (abstract and front matter, OCR).
- **Partial:**
  - Emparan–Herzog (to Sec. V);
  - Donninger 0805.0520;
  - Biernat–Donninger–Schörkhuber;
  - Price–Pullin (truncated);
  - Reiterer–Trubowitz (abstract and introduction).
- **Abstract or metadata only:** Wu 2026; Temme; Bland–Kunstatter; Sorkin–Oren; Garfinkle et al.; all PROOF.md
  precedents except Xie 1610.00076, Reiterer–Trubowitz, and Xie–Tanveer and Tanveer–Xie (read in full for #365,
  §6.2).
- **FULL-TEXT-UNREAD**, grades are ceilings:
  - Emparan–Herzog Sec. X.C (critical collapse) (read later: Addendum 2026-11-09, issue #200);
  - Rozali–Way beyond Sec. 2.3 (read later: Addendum 2026-11-09, issue #200);
  - the reference lists of EEG and EEGJ, so EEG's [16, 17, 25, 29] and EEGJ's [12] are unidentified;
  - Olde Daalhuis's large-parameter hypergeometric papers;
  - Lombardi; Baldomá et al. arXiv:1201.5152; Dingle. Baldomá et al. 2023 is read in part (C9, update of 2026-12-26),
    and Costin 1998 by its statements (R9).
- **2026-11-08, issue #172** (through `WebFetch`; quotes and URLs in the raw-data repository,
  `I172-mac/read_log.md`, commit 46443de):
  - Full extraction: Price–Pullin (ar5iv); Lai–Wen; Emparan–Suzuki–Tanabe 1506.06772; Rozali–Way Sec. 2.3; EEG
    2601.14358 (HTML v1); EEG 2611.07007v1 (HTML, Eq. (16) and (S57)–(S58)); Fratini et al. 1410.5972 (with the
    supplement); Lu–Cuevas-Maraver–Kevrekidis 1406.3082; Ryazanov 1711.02717; DLMF §1.15, §18.12 and §4.24; the two
    CCRMA feedback-comb pages of Smith's *Physical Audio Signal Processing*; Coffman's lemniscates page; MathWorld,
    *Hippopede*; Wikipedia, *Fabry–Pérot interferometer* (a secondary source).
  - Partial: Martín-García–Gundlach 2003 (characters 0–100000 of 143647); Gundlach 1997 (0–100000 of 130156);
    Reiterer–Trubowitz (0–100000 of 118188); EEGJ v2 (0–100000 of 214015; App. C.3 and Fig. 22 unread); the 2025
    review (0–200000 of 317589); Wu 2610.20705 (0–200000 of 209108); Testa–Pani (0–100000 of 121374); Mark et al.
    (0–100000 of 137091); Fodor 1911.03340 (0–100000 and 190000–290000 of 291274); Benoit–Brisebarre–Salvy
    2604.26944 (to Sec. 7.2).
  - Abstract or record only: Hirschmann–Eardley gr-qc/9412066 (ar5iv conversion failed); Wu 2606.17135; Dudley et al.
    0910.1930; Geer's ICASE report 93-68 (NTRS); arXiv journal-ref pages of Testa–Pani, Mark et al., Fratini et al.,
    Emparan–Suzuki–Tanabe and Lu et al.
  - Failed (FULL-TEXT-UNREAD): PDFs that came back as binary (Reiterer–Trubowitz (read later: Addendum 2026-12-24,
    issue #361), Dudley et al., a course copy of
    Gradshteyn–Ryzhik's series tables); Optica pages (loading placeholder); HAL and PMC (bot checks); MacTutor
    *Hippopede* (404); the Springer page of Koepf–Nana Chiadjeu (login); arXiv:2312.01320 (no HTML).
- **2026-11-09, issue #198** (through `WebFetch`; PDFs that came back as binary were extracted with pypdf from the copy
  the tool saved; quotes and URLs in the raw-data repository, `I198-mac/read_log.md`, commit 92526ac):
  - Full extraction: Pollnau–Eichhorn 2020 (KITopen PDF; Secs. 3.5–4.3 closely, the reference list); Sánchez-Soto–
    Monzón–Leuchs 1610.06163 (ar5iv); Marques–Guggenheim–Munro 2021 (UCL PDF, 7 pages); Hansson–Wabnitz 1503.03274
    (ar5iv, Secs. II–V); Conforti et al. 1405.6041 (ar5iv); Parra-Rivas et al. 2010.03375 (ar5iv, 0–193242 in two
    fetches); Gomila–Matías–Colet nlin/0411047 (ar5iv); Maitland et al. 2004.14095 (ar5iv); Fratini et al. 1410.5972
    (ar5iv, with the supplement); Fratini–Ghobadi 1510.01968, Mascarenhas et al. 1510.01472 and Almeida–Werlang–Valente
    1902.10181 (ar5iv).
  - Partial: Wikipedia, *Fabry–Pérot interferometer*, Secs. 3.5, 3.8 and 3.9 (a secondary source).
  - Abstract or list only: Chembo–Menyuk 1210.8210; Roy 1611.05050; Dai et al. 1510.04494; Manasi–Roy 1712.04474;
    Zheng et al. 1605.01135; Fratini's publication page; the arXiv pages of Hansson–Wabnitz, Conforti et al.,
    Parra-Rivas et al. and Gomila et al. (journal fields); the INSPIRE records and citation lists.
  - Records only: Ismail et al. 2016 (search listing of the Optica page); Ikeda 1979 (a library record); Ikeda–Daido–
    Akimoto 1980; Lugiato–Lefever 1987; Coen–Haelterman 1997; Haelterman–Trillo–Wabnitz 1992; Felber–Marburger 1978;
    Chembo–Yu 2010; Madsen–Zhao 1999.
  - Failed (FULL-TEXT-UNREAD): the Optica pages of Ismail et al. (read later: Addendum 2026-11-09, issue #221)
    (loading placeholder) and its scispace copy (empty);
    the UCL "pp" mirror (403); scilit (403); a Czech library record (bot check); a Kyoto repository PDF (empty).
- **2026-11-09, issue #200** (through `WebFetch`; Kol's PDF, which came back as binary, was extracted with pypdf from
  the copy the tool saved; quotes and URLs in the raw-data repository, `I200-mac/read_log.md`, commit 61bc23f):
  - Full extraction: Mariño–Reis 1905.09569; Polchinski hep-th/9210046; LeClair–Román–Sierra cond-mat/0211338;
    Kaplan–Lee–Son–Stephanov 0905.4752; Kol hep-th/0502033v3 (PDF); Hartnoll–Herzog–Horowitz 0803.3295; Emparan–Tanabe
    1312.1108; Hartnoll–Horowitz–Kruthoff–Santos 2008.12786; Camps–Emparan–Haddad 1003.3636; Rozali–Way from Sec. 3 to
    the end; Amado et al. 1307.8100; Koike–Hara–Adachi gr-qc/9503007; Maison gr-qc/9504008; Evans–Coleman
    gr-qc/9402041; Kovtun–Son–Starinets hep-th/0405231; Marsiglio–Beach–Gooding 1203.5122; Emparan–Herzog 2003.11394
    (characters 0–300000 of 302723, Sec. X.3 included).
  - Partial: Braaten–Hammer (0–200000 of 248219); Hara–Koike–Adachi gr-qc/9607010 (0–100000 of 216312); Larkin–Varlamov
    (0–200000 of 224656); Vollhardt 2210.06072 (0–100000 of 172147); Emparan–Izumi–Luna–Suzuki–Tanabe 1602.05752
    (0–100000 of 117569); Emparan–Rafecas-Ventosa–Way 2512.14186 (0–100000 of 197383); Yuwen et al. 2606.26532
    (0–100000 of 122393); Schmitt 1404.1284 (0–100000 of 244179); the 2025 review 2507.07636 (0–100000, Secs. II.5–II.7
    and a keyword search); Wikipedia, *Ginzburg criterion* (a secondary source).
  - Abstract or record only: Georges–Kotliar–Krauth–Rozenberg cond-mat/9510091; Glazek–Wilson hep-th/0203088;
    Mariño–Reis 2010.16174; Müller–Schäfer 1710.00136; Rein–Rendall–Schaeffer gr-qc/9804040; Olabarrieta–Choptuik
    gr-qc/0107076; Chavanis 1002.0291; Silveira, EPL 149, 49001 (2025) (INSPIRE record).
  - Failed (FULL-TEXT-UNREAD): Cooper (1956), a scan that returned 404; BCS (1957) and Thouless (1960), no full text
    surfaced; Beekman–Rademaker–van Wezel 1909.01820, whose Chapter 5 (Landau theory) the extraction did not reach.
- **2026-11-09, issue #221** (PDFs that `WebFetch` returned as binary were extracted page by page with macOS PDFKit
  from the copy the tool saved; one page was read as text through Claude in Chrome; quotes and URLs in the raw-data
  repository, `I221-mac/read_log.md`, commit 4ecb5c2):
  - Full extraction: Pollnau–Eichhorn 2020 (KITopen PDF, all 67 pages, Secs. 2–4 and 6–10 closely); Ismail–Kores–
    Geskus–Pollnau 2016 (the published version in KTH DiVA, all 25 pages).
  - Partial: Vujnović–Kralj–Karuža, Photonics 13, 721 (2026), Sections 1–6 (characters 0–50000 of 80809, through
    Chrome; Appendices A–D and the references unread).
  - Abstract or record only: Eichhorn, Appl. Phys. B 128 (2022); He–Lu–Zhao, Opt. Express 27, 17876 (2019); Atvars,
    JOSA B 38, 3116 (2021); Zhou et al., JLT 43, 1007; Pollnau, Opt. Lett. 43, 5033 (2018); Kores et al., IEEE
    Photonics J. (2018) and CLEO/Europe (2019); Yeung–Pollnau, SPIE (2020); Pollnau, ICTON (2019) (OpenAlex records);
    Ismail et al., SPIE 10090 (2017) (search listings).
  - Failed (FULL-TEXT-UNREAD): the scispace copy of Ismail et al. (read later: Addendum 2026-11-09, issue #221)
    (empty) and its Optica pages (loading placeholder);
    the SPIE page of the 2017 paper (empty); MDPI through `WebFetch` (HTTP 403, read through Chrome instead); the
    Pollnau–Ismail book chapter (2018), of which only a university proxy mirror surfaced, not used.
- **2026-11-19, issue #987** (P6 route 1; the arXiv PDFs that `WebFetch` returned as binary were extracted with pypdf
  7.1.1 from the copies the tool saved; URLs and the extraction record in the raw-data repository,
  `I987-mac/read_log.md`, commit 7e6fcbc4):
  - Full extraction: Costin–Tanveer arXiv:math/0608290v1 (41 pages, the Ann. IHP C paper); Costin–Tanveer
    arXiv:math/0612063v2 (30 pages). Every statement and the main proofs were read; the estimate lemmas' proofs
    (2007 §§4–5 and §7.4–7.5, NS §§3–4 and §6) were skimmed for further hypotheses, and none was found.
  - Failed (FULL-TEXT-UNREAD): Xie–Tanveer, ARMA 166 (2003) 219–286. Springer redirected to a sign-in page,
    ResearchGate returned 403, and the MaRDI record (Publication:1566401) holds only the title. No preprint surfaced.
    Its abstract was seen only as a search tool quoted it (a secondary source): analytic symmetric fingers exist for
    small surface tension if and only if a Stokes constant of a simpler nonlinear ODE vanishes.
  - What the two papers assume and prove, and how the inner problem fits them, is §6.1.
- **2026-12-18, issue #365** (author copies on Tanveer's Ohio State page, found by a WebSearch limited to
  people.math.osu.edu and downloaded with curl into a scratch directory; the CPAM copy was extracted with `pdftotext`
  (poppler 26.11.0), and the ARMA copy, whose dvips Type 3 fonts lost the math in extraction, was read from page images
  made with `pdftoppm`; URLs, hashes and the extraction record in the raw-data repository, `I365-mac/read_log.md`,
  commit caff84f8b):
  - Full extraction: Xie–Tanveer, ARMA 166 (2003) 219–286, as the authors' revised manuscript
    (`paper1.revised.new.pdf`, 68 pages, dated 2002-07-19; the published article also has 68 pages); Tanveer–Xie,
    CPAM 56 (2003) 353–402, as the author copy in the journal's style (`finalpaper2.pdf`, 50 pages). Every numbered
    statement and the main proofs were read: in ARMA §1, the formulation of §2 with Theorems 2.43 and 2.53, Theorem
    3.18 and §4 in full; in CPAM §1, Theorems 2.40–3.18 and §4 in full. The other estimate lemmas and both appendices
    were searched for further hypotheses, and none was found beyond §6.2's.
  - Records: Crossref for both DOIs; zbMATH Open, Zbl 1042.76020 (K. Deckelnick's review restates Theorem 1.11 (1)
    and (2) as the manuscript has them) and Zbl 1180.76020; zbMATH for Xie's needle-crystal paper (Zbl 1040.80003)
    and Crossref for Tanveer 1987 (DOI 10.1063/1.866225), both flagged *(unverified)* in PROOF.md.
  - Not read: the published texts (Springer, Wiley). Numbers in §6.2 are the manuscripts'; the published theorem
    and equation numbers may differ *(unverified)*.
  - What the two papers assume and prove, and how the inner problem and Theorem B fit them, is §6.2.

### 6.1 Costin–Tanveer against the inner problem (issue #987)

**O. Costin, S. Tanveer, Ann. Inst. H. Poincaré Anal. Non Linéaire 24 (2007) 795–823**, arXiv:math/0608290v1
(11 Aug 2006). Verified: the arXiv first page (title, authors, date); the journal fields as REF_CHECK.md has them
(numdam). REF_CHECK.md does not list the arXiv number.

- *Problem* (§2.1, Eqs. (3)–(5)). u_t + P(∂_x)u + g(x, t, {∂_x^j u}_{|j|≤n}) = 0 with u(x, 0) = u_I(x), u ∈ ℂ^r,
  t ∈ (0, T), and x large in a poly-sector of ℂ^d. Differentiating gives the normalized quasilinear system (5) for
  f ∈ ℂ^m (u and its derivatives of order below n), with P diagonal and each P_j of order n.
- *Hypotheses* (Assumptions 1, §2.1).
  1. The cone condition Re P_{n;j}(−p) > 0 for max_i |arg p_i| ≤ φ, for some φ ∈ (0, π/(2n)) (Eq. (9)).
  2. The coefficients b_q analytic in D_{π/(2n), ρ₀} × {|f| < ε}.
  3. Algebraic decay at large x: |x^{α_r} r|, |x^{α_r} f_I| and |x^{α_q} b_{q,k}| bounded, with α_r ≥ 1
     (Eqs. (11)–(13)).
  4. n > 1.

  Theorem 2 adds Condition 2: b_{q,k} and r analytic in x_i^{−1/N_i} at infinity. §5 and Lemma 41 assume
  "Condition 1", and the only such condition the paper defines is Condition 2.
- *Spaces.* The inverse Laplace (Borel) transform is in x, with p in the sector S_φ (Eq. (16)). A_φ (Definitions
  11–12) holds the functions analytic in S_φ with the norm ‖G‖_ν = M₀^d sup ∏_i(1 + |p_i|²) e^{−ν|p|} |G| (Eq. (27)).
  B(ν, n, S), with the weight e^{−ν(t+1)Σ_j(|p_j| + |p_j|ⁿ)} (Eq. (60)), controls F outside S_φ.
- *Results.*
  - Theorem 1 (§2.2, proved in §4). There is a unique solution, analytic in D_{φ,ρ₀;x} with |x₁||f| bounded, and
    f = O(x^{−α_r}).
  - Theorem 2 (§2.3, proved in §5). Under Condition 2, f is the Borel sum of its own asymptotic series in the
    variable x^{n/(n−1)} (Eq. (14)). F₁ is analytic at 0 in ramified p, analytic in |arg p_i| < nφ/(n−1) +
    π/(2(n−1)) and exponentially bounded there. The step from the Borel variable dual to x to the one dual to
    x^{n/(n−1)} is an Écalle acceleration (Lemma 42).
  - Theorem 3 (§6.2–6.4, d = 1). Existence and asymptotics for small t in ζ = x t^{−1/n̂}, in Settings 1 and 2.
  - The mechanism is the integral equation (25), which inverts ∂_t + P(−p) by e^{−P(−p)(t−τ)}. Lemma 10
    (Re P_j(−p) > C|p|ⁿ) makes that inverse smoothing, and Lemmas 33–36 give the contraction in A_φ.

**O. Costin, S. Tanveer, arXiv:math/0612063v2** (20 Dec 2006), *Borel summability of Navier–Stokes equation in ℝ³
and small time existence*. Verified: the arXiv first page. No journal reference was checked.

- *Problem* (Eq. (1.1)). v_t − Δv = −P[v·∇v] + f with v(x, 0) = v₀, x ∈ ℝ³, t ∈ ℝ⁺. §1 notes that the periodic problem
  on T³ goes the same way.
- *Spaces.* ‖v̂‖_{µ,β} = sup_k (1 + |k|)^µ e^{β|k|} |v̂(k)| on the Fourier transform (Definition 1.1); β > 0 means
  analytic in a strip of width β. In the Borel variable p, dual to 1/t: A^α, with sup_{p≥0}(1 + p²)e^{−αp}‖·‖_{µ,β};
  A^α_1, which is L¹(e^{−αp}dp) of ‖·‖_{µ,β}; and A^∞_L (Definition 2.5). Each is a Banach algebra under Laplace
  convolution in p followed by Fourier convolution in k (Lemma 2.6).
- *Hypotheses.* ‖v̂₀‖_{µ+2,β} < ∞, ‖f̂‖_{µ,β} < ∞ and µ > 3, with β ≥ 0 for Theorem 1.1 and β > 0 for Theorem 1.2.
- *Results.*
  - Theorem 1.1. A unique solution exists for Re 1/t > α, with α from Eq. (2.39), and the strip width is preserved
    for t ∈ [0, 1/α).
  - Theorem 1.2. For β > 0, v = v₀ + ∫₀^∞ U(x, p) e^{−p/t} dp, with U analytic in a neighbourhood of ℝ⁺ ∪ {0},
    exponentially bounded, and analytic in x for |Im x| < β. The bounds are Gevrey-1, |v_m| ≤ m! A₀ B₀^m.
  - The mechanism: the Borel transform turns ∂_t − Δ into p∂²_p + 2∂_p + |k|², inverted by a Bessel kernel that is
    bounded by about 0.6 (Eq. (2.10), Remark 2.1), followed by a contraction (Lemmas 2.7–2.8). Analyticity at p = 0
    comes from Taylor coefficients bounded by e^{−β|k|} Q_{2l}(β|k|) (Lemma 3.2). Along ℝ⁺ the radius of convergence
    is 1/(4B), uniform in the base point (Lemmas 4.2 and 4.13), and B grows as β falls (Eq. (3.58)). So the strip
    width in x is traded for a radius in p.

**The inner problem against them.** In u = ξ² the inner problem is u²Z′ = H(u, Z) for the harmonic components
(C_selection.md §4.1). u = 0 is a rank-1 irregular point with the fast exponential e^{−1/(2u)}, at rate ½ for every
harmonic at leading order. The slow components are regular-singular, with exponents carrying 1 + iμω. θ is periodic,
F is analytic in |Im θ| < σ_F = 1.43, and the label is θ₀ = θ − 2ω ln ξ = θ − ω ln u.

| Hypothesis | Costin–Tanveer 2007 | Costin–Tanveer NS | The inner problem | Fits? |
|---|---|---|---|---|
| the singular variable and its Borel dual | large x in a poly-sector; summable in x^{n/(n−1)} | small t, Borel in 1/t, Gevrey-1 | small u, Borel in 1/u, Gevrey-1 | NS's, with u as t; not 2007's, where n = 1 has no x^{n/(n−1)} |
| the operator that is inverted | order n > 1 in x with the cone condition (Assumptions 1(1), 1(4)) | ∂_t − Δ: \|k\|² ≥ 0, a bounded Bessel kernel | first order at an irregular point, u²∂_u. The θ-operator ω∂_θ ↦ iμω is first order and skew, in the exponents 1 + iμω and in the O(u) terms | no, for both. No smoothing absorbs the factor μ |
| where the series' divergence comes from | the higher x-derivatives | Δ's derivative loss, in a problem regular at t = 0 | the irregular point. The fast rate ½ does not depend on θ at leading order | no |
| the Borel transform on ℝ⁺ | analytic in a sector | analytic in a neighbourhood of ℝ⁺ (Theorem 1.2): no Stokes phenomenon | singular at p = ½ and its multiples on ℝ⁺. The multipliers are the jump between the lateral sums at arg p = 0± | no. This is the setting of Costin (Duke Math. J. 93 (1998)) for finite systems, whose stated hypotheses the inner problem does not meet (C_selection.md §4.1: a repeated fast eigenvalue, zero slow eigenvalues) |
| the periodic variable and its norm | none (x lies in a sector) | ℝ³ or T³ with e^{β\|k\|}(1 + \|k\|)^µ; the strip is kept | θ ∈ T with X_σ's weights e^{σ\|ν\|} | yes, in NS's periodic form, once Lemma 2.2's convolution constant is redone for sums over ℤ |
| data | u_I at t = 0 | v₀ and f | none free: Y(0) = 2F and C(0) = 1 fix the series | yes, in form (the series' first terms play v₀ and v₁) |
| the nonlinearity | quasilinear, with derivatives up to order n | quadratic, one derivative | polynomial (cubic) with ξy_ξ and no θ-derivative | yes |
| transport of the periodic variable | none | none | the label moves with arg u: on the ray arg u = φ, θ₀ shifts by −iωφ | not covered. NS's strip-for-radius trade (Lemma 3.2) is the nearest device |

So neither paper's theorems apply to the inner problem. Two hypotheses fail. The θ-operator is first order and skew,
with no parabolic smoothing, and the Borel transform has the Stokes singularity at p = ½ on ℝ⁺, which NS's
conclusion rules out. The 2007 paper fails a third, n > 1, since the inner problem is first order in its singular
variable. What would carry over is NS's machinery with θ in place of x: the weighted-Fourier norm in the periodic
variable, the exponentially weighted Borel-plane spaces A^α and A^α_1, and the trade of strip width for a radius in p.
What neither supplies is the continuation of the Borel transform past its singularities at p = k/2 on ℝ⁺ (the lateral
sums and the jump), uniformly in the harmonic. That is the X_σ-valued form of Costin's 1998 analysis, which no source
read here gives. Characteristic variables (u, θ₀) would remove the transport but put u^{±iμω} into the coefficients,
which are then not meromorphic at u = 0, outside the hypotheses of Braaksma's and Costin's theorems as stated.

*Discrepancy (reported, not fixed).* PROOF.md §3 credits both papers with "Borel summability for PDEs with data
analytic in a strip, with weighted-Fourier-space norms", and P6_scope.md §3 repeats it. That holds for math/0612063.
The 2007 paper works at large |x| in poly-sectors of ℂ^d, with algebraic decay and no strip or Fourier norm.

### 6.2 Xie–Tanveer against the inner problem and Theorem B (issue #365)

**X. Xie, S. Tanveer, *Rigorous results in steady finger selection in viscous fingering*, Arch. Ration. Mech. Anal.
166 (3) (2003) 219–286**, DOI 10.1007/s00205-002-0235-4. Verified: Crossref and zbMATH (Zbl 1042.76020). Read in the
authors' revised manuscript (the #365 entry of §6). Numbers below are the manuscript's.

- *Problem* (§§1.1–1.2). A steady finger of relative width λ in a Hele-Shaw channel, with surface tension
  ε² = π²λB/(4(1 − λ)²), in Tanveer's conformal-map formulation. The unknown is one function F(ξ), analytic in the
  upper half ξ-plane: the deviation of the conformal map from the Saffman–Taylor map z₀ (Eqs. (1.13), (1.16)).
  - On the real axis Re F = ε²/|F′ + H| · Im[(F″ + H′)/(F′ + H)], with H = (ξ + iγ)/(ξ² + 1) and γ = λ/(1 − λ)
    (Eqs. (1.14)–(1.15)).
  - F, ξF′ → 0 at ±∞ (1.18), and the symmetry condition Re F(−ξ) = Re F(ξ), Im F(−ξ) = −Im F(ξ) holds (1.19).
- *Spaces* (Definitions 1.1–1.6).
  - R is an open region of the ξ-plane (Fig. 1.3), bounded above by a broken line through iα and below by two rays
    from −ib, 0 < b < min(1, γ). It contains the real axis and part of the lower half-plane, but not the turning point
    −iγ.
  - A_k holds the functions analytic in R and continuous on its closure, with ‖F‖_k = sup |(ξ − 2i)^{k+τ}F| < ∞ and
    0 < τ < 1. The weights are algebraic at infinity. No norm carries an exponential weight.
  - A_k⁻ is the same on R⁻ = R ∩ {Re ξ < 0}, the "half strip". The finger problem (p. 9) asks for F ∈ A_{0,δ} and
    F′ ∈ A_{1,δ₁}, with δ and δ₁ small and independent of ε.
- *Hypotheses.*
  - λ in a compact subset of (0, 1) for §§2–3, and λ ∈ [½, λ_m] with λ_m − ½ small for §4 and Theorem 1.11.
  - δ < K₃/2 and δ₁ < K₁/2 (Eq. (2.24)), and ε small.
  - The zeros of the Stokes constant are not proved. The authors "will not compute the Stokes constants S̃(a), but
    rely on Combescot et al 's numerical computation to assume that there exist a discrete set {a_n} so that
    S̃(a_n) = 0, S̃′(a_n) ≠ 0" (p. 11).
- *Results.*
  - Theorems 2.20, 2.51 and 2.53 (§2). The finger problem is equivalent to Problem 1, ε²F″ + L(ξ)F = N₁ in
    R ∩ {Im ξ < 0}, with L = −iH^{3/2}H̄^{1/2} (Eq. (2.11)) and N₁ nonlocal through a Cauchy integral over the real
    axis (Eqs. (2.26)–(2.27)). Problem 1 is equivalent to Problem 2, the integral equation F = β̂g₁ + 𝒰Ñ₂ in R⁻
    (Eq. (2.71)) with its contours moved off R. Here g₁,₂ = L^{−1/4}e^{∓P/ε} with P = i∫L^{1/2} is the WKB pair
    (Eqs. (2.38)–(2.40)), and 𝒰 is the variation-of-parameters operator (Eq. (2.64)). The Weak Problem (Eq. (2.103))
    adds β_w g₁, which makes Im F(iα) = 0 for every λ. A solution of the Weak Problem solves the finger problem if and
    only if Im F = 0 on {Re ξ = 0} ∩ R (Theorem 2.53).
  - Theorem 3.18 (§3). For ε small, the map O is a contraction on the ball ‖u‖₀⁻ ≤ Kε², ‖v‖₁⁻ ≤ Kε of A₀⁻ ⊕ A₁⁻,
    normed by ‖u‖₀⁻ + ε‖v‖₁⁻. So the Weak Problem has a unique solution there for every λ in a compact subset of
    (0, 1). The estimate behind it is that 𝒰 is bounded uniformly in ε (Lemmas 2.37–2.38). Its integrals run along
    paths on which Re P is monotone (Properties 1–5, proved in Appendix A), so the WKB factors stay bounded without
    exponential weights.
  - §4.1. The turning point is ξ = −iγ, the zero of L, which meets L's double pole at −i as λ → ½. With
    a = (γ − 1)ε^{−4/3} (Eq. (4.2)) and the inner variable η, ξ + i = O(ε^{4/3}η^{4/3}) (Eqs. (4.9)–(4.10)), the
    problem becomes Eq. (4.7). Its limit ε = 0 is the inner equation (4.12), one scalar second-order ODE with one
    parameter,

    ψ″ − ψ′/(3η) − ψ = −4/(9η²) − 4ψ/(9η²) + 2^{2/3}a/(3^{4/3}η^{4/3}) − ½ Σ_{n≥2} (−1)ⁿ(n + 1)ψⁿ,

    with ψ → 0 as |η| → ∞ for 0 ≤ arg η < 5π/8 (4.13). The ε terms, the integral terms among them, enter Eq. (4.7)
    only as ε^{2/3}E₃, analytic in ε^{2/3}, ε^{2/3}η^{2/3}, ψ, ψ′ and η^{−2/3} (Eq. (4.8)). By Theorem 4.1 the weak
    solution satisfies Eq. (4.7) on k₀/ε ≤ |η| ≤ k₁/ε.
  - Theorem 4.2 (Theorem 1.9(1)). Eqs. (4.12)–(4.13) have a unique analytic solution ψ₀(η, a) on |η| ≥ ρ₀,
    −π/8 < arg η < 5π/8. The proof is a contraction of the integral equation (4.17), built on ψ₁,₂ = η^{1/6}e^{∓η},
    in the norm sup |η^{4/3}ψ| (Lemmas 4.3–4.8). The sector contains the Stokes line, the positive real axis. No Borel
    summation is used.
  - Theorem 4.9 (Theorem 1.9(2)). Im ψ₀ = S(a)η^{1/6}e^{−η}(1 + o(1)) on the real axis as η → ∞. Im ψ₀ satisfies a
    real linear second-order equation (4.22), perturbed by O(η^{−4/3}). Olver's Theorem 6.2.1 gives its two solutions
    with error bounds, and boundedness removes the growing one. So S(a) is defined from the actual solution on the
    Stokes line. Theorem 1.9(3): Im ψ₀ = 0 for real η > ρ₀ if and only if S(a) = 0.
  - Theorems 4.16 and 4.18. The full inner equation (4.7) has a unique solution on |η| ≥ ρ₀ (region R₂), by
    contraction, with the weak solution's values at two points η₀, η₁ on Re η + Im η = k̃₀/ε as boundary data
    (Eqs. (4.24)–(4.28)). It is analytic in ε^{2/3} (Hille, Theorem 3.8.5) and tends to ψ₀ as ε → 0 at each fixed η.
    So the outer solution itself reaches the inner region, and no overlap of two expansions is used.
  - Lemma 4.21. Im F on the imaginary axis, q(iν), satisfies a real linear equation ε²q″ − (L(iν) + L̃(ν))q = 0
    (Eq. (4.42)), whose WKB solutions do not oscillate. The Weak Problem gives q(iα) = 0, so one more zero
    q(iν₁) = 0, with −1 + ε^{4/3}ρ₀ ≤ ν₁ < −b, gives q ≡ 0: the symmetry condition.
  - Theorem 4.22 and Theorem 1.11(1). If S(a_n) = 0 and S′(a_n) ≠ 0, then ∂_a Im ψ₀(ρ₀, a_n) ≠ 0 at a fixed large
    ρ₀ (Eq. (4.43)). The implicit function theorem in the one real parameter a then gives an analytic a = β(ε^{2/3})
    with Im ψ(ρ₀, ε, β) = 0, hence a symmetric finger with (2λ − 1)/(1 − λ) = ε^{4/3}β(ε^{2/3}).
  - Theorem 1.11(2). For λ with S̃(a) ≠ 0, a = (2λ − 1)/(ε^{4/3}(1 − λ)), no solution in the class exists for small ε.
    The proof is one sentence (p. 59), which refers to a "Part (3)" that the two-part statement does not have:
    Im ψ(ρ₀, ε, a) → Im ψ₀(ρ₀, a) ≠ 0 (Theorems 4.9 and 4.18), so Lemma 4.21 rules out symmetry. It holds a fixed as
    ε → 0. No statement uniform in a is made.

**S. Tanveer, X. Xie, *Analyticity and nonexistence of classical steady Hele-Shaw fingers*, Comm. Pure Appl. Math. 56
(3) (2003) 353–402**, DOI 10.1002/cpa.3030. Verified: Crossref and zbMATH (Zbl 1180.76020). Read in the author copy.

- *Hypotheses* (Definition 1.7). A classical solution is analytic in ℂ⁺ and C² on its closure, satisfies the
  pressure, decay and symmetry conditions, and satisfies Assumption 1, sup_ℝ |ξ − 2i|^τ |F| = δ < ∞, and Assumption 2,
  that δ₁ and ε ln(1/ε) δ₂ are small, where δ₁ and δ₂ are the weighted sups of F′ and F″ on the real axis
  (Eqs. (1.5)–(1.6)).
- *Results.*
  - Theorem 1.3. For ε small, every classical solution lies in ARMA's class: F ∈ A_{0,δ̂} and F′ ∈ A_{1,δ̂₁}, with
    δ̂ = O(ε²) and δ̂₁ = O(ε). The method holds I and F̄ fixed as known functions of the classical solution, solves the
    resulting ODE for an unknown f by contraction in part of the lower half-plane (Theorem 2.40), shows f = F on a real
    segment by uniqueness (Lemma 2.41), and extends the continuation by boundary value problems on vertical segments
    (Theorems 3.12, 3.13 and 3.18).
  - Theorem 1.8. For each fixed λ ∈ (0, ½) there is ε₀ > 0 such that no classical solution exists for
    ε ∈ (0, ε₀]. Near the turning point −iγ, which lies above −i when λ < ½, the rescaling (4.2)–(4.5) gives a
    parameter-free inner equation (4.29), whose solution has Im φ₀ ~ Sη^{−5/14}e^{−η} on the real axis (4.30).
    S ≠ 0 is taken from Combescot et al.'s Borel-summation computation of the Stokes constant of 2V₀″ = χ − V₀^{−2}
    (Remark 4.23, Eqs. (4.33)–(4.34)), a numerical input. Remark 4.23 cites Costin (Duke Math. J. 93 (1998)) for the
    solution with the given asymptotic expansion. Then Im F ≠ 0 on a segment of the imaginary axis (Lemma 4.24,
    Corollary 4.25), against the symmetry condition.

**The inner problem and Theorem B against them.** Here the unknowns (p, m, b, c) are functions of (x, θ), with θ
periodic (proof/C_selection.md §1). Theorem B(M) truncates θ to the harmonics |μ| ≤ M, and gap (b) asks for the
untruncated θ-dependence (P6_scope.md).

| Item | Xie–Tanveer (ARMA) and Tanveer–Xie (CPAM) | Here | Fits? |
|---|---|---|---|
| the unknown | one function F(ξ) of one complex variable | (p, m, b, c)(x, θ): at fixed M a finite vector, untruncated a function of θ for each x | at fixed M, yes. Untruncated, no: there is no second variable |
| the equation | a scalar second-order singular perturbation ε²F″ + LF = N₁, with a nonlocal term (a Cauchy integral over ℝ) that is O(ε²) | a first-order slow–fast system in x with small parameter 1/n, local in x, coupled in θ by ωx∂_θ and the products (B2) | at fixed M, in form. The nonlocal term has no counterpart here, and the θ-coupling none there |
| the fast scale | one WKB pair e^{∓P/ε}. Properties 1–5 of the one phase P choose the integration paths | the fast eigenvalue −nΦ′, repeated on every odd harmonic and split at O(1) by the θ-transport (C_selection.md §3) | at fixed M, harmonic by harmonic (C_selection.md §7). Untruncated, no: the splitting iμω is unbounded in μ |
| the turning point | ξ = −iγ, meeting L's double pole −i as λ → ½ (ARMA); −iγ alone for λ < ½ (CPAM) | x = ∞, where n/x³ falls to the slow scale at x ~ √n (B2) | yes, in role (C_selection.md §2) |
| the inner equation | one scalar ODE with one parameter a (ARMA (4.12)); parameter-free (CPAM (4.29)) | the inner problem: a system in ξ coupled through θ, with parameters (F, ω) | at fixed M, a finite system. Untruncated, no |
| the inner solution | a contraction on a sector \|η\| ≥ ρ₀, −π/8 < arg η < 5π/8, that contains the Stokes line. No Borel summation | Braaksma's theorem (B4) and lemma S at fixed M (B_chain.md §15); untruncated, open | at fixed M, unclear whether it can replace Braaksma's theorem. Untruncated, no: turning a sector moves the label θ₀ = θ − ω ln u by −iωφ (§6.1), which a scalar problem does not have |
| the Stokes constant | one real number S(a), read from the real-axis linear equation of Im ψ₀ by Olver's Theorem 6.2.1 | a vector (S_μ) with weights e^{π\|μ\|ω/2}. For real F the jump is 2i Im y⁺ on the Stokes line (P6_scope.md §3, route 1) | at fixed M, in form for each μ. Untruncated, it needs an Olver-type theorem for an infinite system with a repeated fast eigenvalue, which neither paper gives |
| the zeros of S | assumed from Combescot et al.'s numerics in both papers | Theorem A(M) certified for M = 1, 3, 5 (assuming Braaksma's theorem); A(∞) open (Lemma T, (★)) | here more is proved at fixed M |
| global continuation | the contraction for the Weak Problem in A₀⁻ ⊕ A₁⁻ (algebraic weights) on R⁻, which stops at O(1) from the turning point (Theorem 3.18) | B8, proved for each fixed M and certified for M = 1 | at fixed M, B8 is this step. Untruncated, open |
| matching | the outer solution's values at η₀, η₁ (\|η\| ~ k̃₀/ε) are boundary data for the full inner equation, solved by contraction; then ε → 0 at fixed η (Theorems 4.16, 4.18) | B5(1) and B5(2) (C_selection.md §10) | at fixed M, yes, with constants that depend on M |
| the half problem | the Weak Problem, solvable for every λ (Theorems 2.53, 3.18) | the centre-regular solution for any (F, ω) (B3, B8) | yes (C_selection.md §2) |
| carrying the condition | Lemma 4.21: one more zero of Im F on the imaginary axis gives Im F ≡ 0 there (real, non-oscillating WKB) | Lemma J: the jump vanishes with its label (B_chain.md §14) | in role. The mechanisms differ |
| the implicit function theorem | in one real parameter a, for the one real equation Im ψ(ρ₀, ε, a) = 0 (Theorem 4.22) | 2N real unknowns at fixed M (B7). Untruncated, a map on X_σ × ℝ | at fixed M, the finite-dimensional theorem. Untruncated, no |
| the converse | ARMA Theorem 1.11(2) at fixed a; CPAM Theorem 1.8 at fixed λ < ½, for every classical solution | Theorem B(M): a convergent sequence of solutions converges to a zero of S | yes, in role |
| the a priori class | CPAM Theorem 1.3: every classical solution near a Saffman–Taylor finger lies in the analytic class | P7: the computed branch lies in Theorem B's class (P7_scope.md) | unclear. A template for P7, not checked against it |
| uniformity | constants uniform for λ in a compact set, with a fixed | uniformity in M | not addressed there |

So the two papers are the template for Theorem B(M) at fixed M that PROOF.md §5 and C_selection.md §2 take them for:
a half problem solved by contraction in a complex domain, an inner equation reached by using the outer solution as
data, a Stokes constant read on the Stokes line, and the implicit function theorem at a simple zero. They are silent
on gap (b). The unknown is one function of one variable and the inner problem one scalar ODE, so nothing in them
bounds a coupling between harmonics or the weights e^{π|μ|ω/2}. Their one infinite-dimensional ingredient, the
nonlocal Cauchy integral, enters at order ε² and leaves the leading inner equation. The θ-coupling here is of order
one in the inner problem. Two devices may carry over, and P6_scope.md §9 names them: a multiplier defined from the
actual solution on the Stokes line (Theorem 4.9), which needs no Borel summation, and paths of monotone Re P in place
of exponential weights (Lemmas 2.37–2.38).

*Discrepancies (reported, not fixed).*
1. C_selection.md §2 ends its account of the architecture with "For the full problem, existence near each simple zero
   is what is proved." For Xie–Tanveer both directions are proved for the full problem in their class: ARMA Theorem
   1.11(2) gives nonexistence at fixed a with S̃(a) ≠ 0, and CPAM Theorem 1.8 at fixed λ < ½ for every classical
   solution. If the sentence means Xie (arXiv:1610.00076) alone, it should say so.
2. C_selection.md §11 says B8 "is the step Xie and Tanveer call the main estimate". Neither copy uses the phrase (a
   text search of both). C_selection.md §7 calls the global continuation "Xie–Tanveer's step 2". In ARMA's plan
   (p. 12) it is step (a), §§2–3, and its norms carry algebraic weights only: the exponentials are controlled by the
   choice of paths, not by weights that track them.
3. PROOF.md's summary says the selection was "*proved* about 15 years later by Xie and Tanveer". The proof covers
   widths with λ − ½ = O(ε^{4/3}), λ ≤ λ_m, and it is conditional on the numerically computed simple zeros of S̃
   (ARMA p. 11). The nonexistence at λ < ½ (CPAM) rests on a numerically computed non-zero Stokes constant.
4. PROOF.md §5's "Architecture (after Xie–Tanveer)" puts θ on a strip. Xie–Tanveer has no second variable, so that
   part is not theirs.
5. ARMA's proof of Theorem 1.11 (p. 59) refers to a "Part (3)" that its two-part statement does not have. zbMATH's
   review gives the published theorem in two parts. The published text was not checked.

## 7. Citation chains

- **Backward.**
  - EEG cites [23] Clark–Pimentel for the CSS limit. Clark–Pimentel cite [28] for $`\gamma \to 1/2`$ (not identified)
    and Soda–Hirata [34] for the CSS-preserving exponent.
  - EEGJ cite [7] (EEG), [12] (the $`\gamma`$ conjecture; per the pith.science aggregator their list includes
    Rozali–Way, unverified), [17] Bland et al., [18] Bland's thesis, [33] Sorkin–Oren.
  - The 2025 review leads to Kol, Taves–Kunstatter and Porto Veronese–Gundlach ($`D = 9`$, not read).
- **Forward.**
  - EEG is cited by Lai–Wen (arXiv:2610.04960).
  - EEGJ is cited by Wu (arXiv:2610.20705), per pith.science.
  - No INSPIRE cited-by listing could be read (INSPIRE was blocked to direct fetch and search did not surface its
    citation pages), so the forward chains rest on keyword searches and one aggregator.

## 8. Gap statement, rounds, dryness

**Not searched, or searched with a dead channel:**
- INSPIRE, arXiv listing API, CrossRef, Semantic Scholar and OpenAlex were blocked to direct access (proxy 403).
  INSPIRE "refersto" cited-by searches, the most important forward-chain tool for this field, never ran.
- Google Scholar was not queried (no lawful automated route here).
- Per-author recency sweeps through personal or group pages were not done for: Ecker (both), Grumiller, Jechtl,
  Rozali, Way, Clark, Pimentel, Emparan, Herzog, Lai, Wen, Wu, Donninger, Glogić, Schörkhuber. That is the
  highest-priority owed round. EEG's "[25] work in progress" on moderate-$`D`$ numerics is the specific risk for C6.
- The mathematical self-similar-blowup literature (Donninger–Schörkhuber, Glogić–Schörkhuber, Bizoń et al.) was
  searched for Prop. 2 by keyword only.
- The exponential-asymptotics literature on large-parameter hypergeometric functions (Olde Daalhuis; Paris II) was
  searched for Prop. 4 by keyword only.
- No dissertations beyond Bland's, no non-English sources, no journal tables of contents.

**Rounds:**
1. The named papers (Rozali–Way, EEG, EEGJ, the review, Emparan–Herzog). Added the P4 overlap with Rozali–Way and
   EEG's NLO details.
2. Recency and forward chains for 2025–2026. Added Lai–Wen (P3), Clark–Pimentel (P3), Wu (P2) and EEGJ v2.
3. Synonyms and methods (similarity coordinates and hypergeometric functions; large-$`c`$ $`{}_2F_1`$; Stokes or
   trans-series at large $`D`$). Added Donninger and Paris (P2–P3) and the Emparan–Herzog trans-series section (P2).
4. Mined from the review, and priority checks. Added Kol, Taves–Kunstatter and Price–Pullin (P2), and
   Reiterer–Trubowitz (P3, decisive for C10).

**Not iterated to dry.** Round 4 still added a P3 work, and the INSPIRE and per-author channels are dead or owed. A
fifth round should run the per-author sweeps and INSPIRE cited-by on Rozali–Way, EEG, EEGJ and Clark–Pimentel (with
INSPIRE access), and re-run "oscillaton", "self-similarity horizon" and "critical spacetime crystal" as queries.

## Addendum (2026-10-21): earlier formulas for Δ(D) and γ(D)

Question: was the rational formula in 1/(D−2) for Δ(D) and γ(D) (README "The formula") published before? Abstracts and
full texts checked:
- **Bland et al.**, CQG 22, 5355 (2005), gr-qc/0507088 (abstract): an exponential fit for γ only,
  "γ ∼ 0.466(1 − e^{−0.408 D})" over 3.5 ≤ D ≤ 14, with a large-D value of 0.466, not 1/2. No formula for Δ.
- **Sorkin & Oren**, PRD 71, 124005 (2005), hep-th/0502034 (abstract): no formula; the trends "seem to indicate that
  gamma reaches a maximum and Delta a minimum value around 11 <= D <= 13". The double-double data show neither: Δ
  decreases and γ increases monotonically to D = 61.
- **Bland & Kunstatter**, PRD 75, 101501 (2007), hep-th/0702226 (abstract): γ at D = 5 only. **Bland**'s thesis (2007)
  conjectured Δ∞ = 5/2 (as already recorded).
- **Taves & Kunstatter**, arXiv:1105.0878 (full text): values for D = 4–8 only, no formula.
- **Ecker, Ecker, Grumiller & Jechtl**, SciPost Phys. 20, 176 (2026), arXiv:2602.10185 (abstract): numerical values for
  3.05 ≤ D ≤ 5.5, analytic expansions in 1/D and in D − 3 suggesting Δ, γ → 0 as D → 3⁺, and the conjectures Δ → 0,
  γ → 1/2 as D → ∞; no fitting formula.
- **Ecker, Ecker & Grumiller**, "Critical collapse remains discretely self-similar at large D", arXiv:2611.07007v1
  (4 Nov 2026; verified, arXiv listing; HTML read 2026-11-06, the fit passages re-read 2026-12-03, #346): computed Δ for
  D ≤ 200 (supplemental Table 1, six decimals, no stated uncertainty) and an explicit large-D model profile; no analytic
  value of Δ∞. It argues that Δ stays finite as D → ∞. **Its D = ∞ entry** is the last row of Table 1, 1.643911, which
  the supplement calls "our best-fit result for D→∞". The main text fits Δ = Σ_{n≥0} Δₙεⁿ with ε = 1/(D − 1),
  "independently" of its μ fit and "using our data", and prints Δ₀ ≈ 1.6439 and Δ₁ ≈ 10.37 (Eq. (9); the abstract writes
  1.6439 + 10.37/D − O(1/D²)). It states no truncation order, no D range and no uncertainty for that fit, and does not
  say that the table entry is that fit's Δ₀ (the text prints 1.6439). Its μ fit is stated: Σ_{n=0}^{4} μₙεⁿ over
  160 ≤ D ≤ 200, μ₀ ≈ 0.130818, μ₁ ≈ −0.1449 (Eq. (7)); with the exact relation Δ ≥ 4πμ it gives the "lower bound"
  Δ∞ ≳ 1.6439 (Eq. (8)), and 4πμ₀ = 1.643907. Its values are compared with ours in hp/data/delta_published_compare.csv
  (hp/compare_published.py).
- **Kol**, hep-th/0502033 (full text, already recorded above): 2π/Δ = √((10 − D)/(D − 2)) and a formula for γ, but for
  the black-string merger, not for scalar-field collapse.

Verdict: no earlier formula for Δ(D) was found, and the only earlier fit for γ(D) (Bland et al.'s exponential) has a
different form and limit. The rational formula is an empirical fit, a ratio of polynomials with 11 fitted coefficients
for Δ and 9 for γ. Rational (Padé-type) fitting is a standard method, so what is new is the fitted function and its
validation (precision across D ≥ 4, held-out agreement with the double-double points to D = 61, and the correct limits),
not a law derived from the equations.

## Addendum (2026-10-21): prior art for the techniques in PARALLEL.md

Question: is any technique in PARALLEL.md new? PARALLEL.md itself claims no novelty. Sources read (abstracts or the
relevant section), not recalled:

| PARALLEL.md item | Closest prior work read | What it contains |
|---|---|---|
| §1 affine maps (A, b) compose associatively, so a recurrence is a prefix scan | Blelloch, *Prefix sums and their applications* (1990), via Heinsen, arXiv:2311.06281, §2–3; ScanWeaver, arXiv:2606.00601, eq. 7 | first-order linear recurrences as scans; the operator (A₂A₁, A₂b₁ + b₂); the closed form x_t = (Πa)(x₀ + Σ b_i/Πa) |
| §1 `crc32_combine` | zlib man page crc32_combine(3) | the CRC of a concatenation from crc1, crc2 and len2 only |
| §2 Newton step on a block-bidiagonal system is an affine recurrence over segments, solved by a scan; long Jacobian products unstable | Lim et al., DEER, ICLR 2024 (arXiv:2309.12252), as described in Gonzalez et al., arXiv:2407.19115, §3.1, §3.3 | the same structure for nonlinear RNNs: Newton, block-bidiagonal Jacobian, parallel associative scan, instability when the per-step Jacobians have eigenvalues above 1 |
| §2 condensing the multiple-shooting system | *Block structured quadratic programming for the direct multiple shooting method for optimal control*, optimization-online 2009/09/2395 (authors not checked) | the classical condensing of block-sparse multiple-shooting systems to small dense ones |
| §2 stable structured alternatives | Varah, *Alternate row and column elimination* (UBC TR 74-03; journal version doi:10.1137/0713008, not opened); Wright, SIAM J. Sci. Stat. Comput. 13 (1992), already cited | pivoted elimination for bordered block systems of BVPs with no fill-in, as stable as Gaussian elimination; stable parallel BVP elimination |
| §3 Jacobian columns by forward-mode tangents; vector mode sharing the primal | standard AD (Griewank–Walther; survey arXiv:1502.05767) | forward and vector forward mode |
| §4 fit c₀ as the first row of a precomputed pseudo-inverse | Savitzky–Golay filter (1964), Wikipedia summary | least-squares coefficients from a fixed design matrix, computed once and applied as a dot product |
| §4 Kronecker substitution | Harvey, arXiv:0712.4046 | credits Kronecker (1882) and Schönhage |
| §4 truncated products | Giorgi–Grenet–Roche, arXiv:1902.02967, Def. 3.1 | short product; cites Mulders (2000) and Hanrot–Zimmermann (2004) |
| §4 relaxed multiplication | van der Hoeven (texmacs.org/joris/relax), already cited | online power-series products |
| §6 parallel continuation | arXiv:1312.3491 | parallel step-length adaptation in pseudo-arclength continuation (several predictor–corrector chains at once); not Parareal in the parameter |

Verdict: every technique in PARALLEL.md has a named precedent. Not found in this search, and not a technique in any
case: the CRC-32 framing of multiple shooting and of the series (an exposition), the instances specific to this code
(the summation-factor closed form with T_j = (α)_j(β)_j/j!, the 193-unknown condensed system, the 1.9% nonzero LU work
after pivoting), the measured speedups, and the late-order fit-basis finding of §4 (every neighbour family |ν′| ≤ k is
needed). That last one is a numerics result about this computation; the general principle, that late orders carry every
singularity's contribution, is standard in resurgence (Dingle; Berry–Howls).

PARALLEL.md was removed afterwards (2026-10-21). Its measurements are in the README (Performance) and in the docstrings
of `solver/inner_amp/amp_flint_par.py` and `hp/src/linalg.rs`; it is in the git history.

- 2026-11-04: **Ecker, Ecker, Grumiller & Jechtl**, arXiv:2602.10185v1, the arXiv HTML, Sections 6.2 ("Small-(D−3)
  expansion": 6.2.1 Fuchsian system, 6.2.2 scaling regime) and 8 read (via fetch; Appendix D, their table, lies past
  the fetched text). Their reading of the limit: a fit to their Fig. 16 data, Δ ≈ 3.88 (D − 3)^0.15 (Eq. 110), with α
  ≈ 0.15 taken as a lower bound; a scaling argument (x ~ ε^δ, e^ω ~ 1/ε, Δ ~ ε^(δ−β), Eqs. 111–115) gives α ≈ 0.3; the
  leading Fuchsian analysis gives no power law and says the limit D → 3 does not exist as stated; γ → 0 faster than Δ
  (Section 5.3), so Δ/(2γ) diverges. Values quoted in the text: D = 3.05: Δ ≈ 2.48, γ ≈ 0.16. They cite a point
  at D = 3.02 from Bland's thesis (2007); the thesis gives Δ = 2.083 ± 0.024 and γ = 0.1379 ± 0.0042 there (Table 4.4,
  read for #1152, notes/LOW_D_BELOW.md).
  Recorded in `hp/data/published_lowD_limits.json` for `hp/plot_lowD_limits.py`. Their numerical values are already
  `hp/data/published_delta.csv` (their repository's DeltaList.dat, 3.046 ≤ D ≤ 5.5).

## Addendum (2026-11-08, issue #172): the rewritten forms of arXiv:2611.07007's Eq. (16)

**Question.** Do the rewritten forms of Eq. (16) of Ecker, Ecker and Grumiller (arXiv:2611.07007v1, here EEG26b)
appear elsewhere, as the same function or as the same idea applied to an echo, a self-similar profile or another
periodic profile? The forms are defined in notes/EEG_PROFILE.md §2, whose labels are given in brackets:
- **A**, the reciprocal of an ellipse, 1/(e^{−iθ} + w e^{iθ}) with w = q e^{iδ} (§2 (H));
- **B**, the real form (cos θ + q cos(θ+δ))/(1 + q² + 2q cos(2θ+δ)) (§2 (R));
- **C**, the odd-harmonic Fourier series with the single complex ratio −w (§2 (F));
- **D**, the linear equation (d²/dθ² + 1)[(1 + q² + 2q cos(2θ+δ)) β̃] = 0 (§2 (ODE));
- **E**, the arctan closed form of the antiderivative (§2 (INT)).

**How.**
- **Searches.** 35 web queries and 7 INSPIRE queries, all on 2026-11-08, listed verbatim in §5.
- **Reads.** 32 sources opened, some in part and some as abstracts, and about 15 fetches that failed, listed in §6.
  Quotes and URLs are in the raw-data repository, folder `I172-mac/`, commit 46443de.
- **Inferences.** Statements of content come from pages opened in this session. Inferences are marked *inferred*.
- **Identity check.** Four identities that tie the forms to the sources are *inferred* and *checked numerically* by
  `I172-mac/identity_check.py` (30 digits, 41 points, exit 0). Its sign mutation makes all four fail (exit 1).
- **Scope.** No numbers from the D = ∞ tuned profile are used.
- **Verdict classes**, fixed before the search: found, with the source and its equation; found as a general identity
  only; not found in the sources searched.

### Closest works

Grades as in §1, against the statement "this form appears elsewhere".

| Work | Bears on | Grade | What it contains | What it does not contain |
|---|---|---|---|---|
| **EEG26b**, arXiv:2611.07007v1 (INSPIRE recid 3223940), HTML v1 | B, C | **P5** (the source) | Eq. (16), "β̃(θ) = A∗ Re[ e^{iθ} / (1 + q e^{i(2θ+δ)}) ]"; (S58), the series "A∗ Σ_{n≥0} (−q)^n cos[(2n+1)θ + nδ]" and the real form; after Eq. (16), amplitudes "exponentially suppressed as e^{-αn}, where α = −ln q ≈ 2.90". | The reciprocal form A, an equation like D, an antiderivative like E (arctan appears only in the phase definition (S57)), a citation for the geometric model, the Poisson kernel. This agrees with #165. |
| **J. M. Martín-García, C. Gundlach**, PRD 68, 024011 (2003), gr-qc/0304070 (verified in REF_CHECK.md §1), ar5iv, characters 0–100000 of 143647 | B, C | **P3**: the same idea applied to the echo, at D = 4 | Sec. IV.1.1: metric fields have only even k, matter fields only odd k. Sec. IV.2: the Fourier coefficients in τ decay exponentially, "the decay exponent a ranges from 0.28 for f_c at the center to 2.04 for U_p at the past lightcone"; the phases of the high modes "tend to a linear dependence on k at a given point x". So the high harmonics have a nearly constant complex ratio (*inferred*). Then "the high frequency behaviour of our fields Z is similar to that of the function" Σ_k e^{−a\|k\|} e^{4πikτ/Δ} = sinh a/(cosh a − cos(4πτ/Δ)), Eq. (59), the Poisson kernel with r = e^{−a}. | A fit. The model has a real ratio, sums all k, and has no first-harmonic numerator and no phase parameter. The forms A, D and E are absent. "We have not found an explanation for this behavior, but it seems to be of dynamical origin." |
| **M. Rozali, B. Way**, JHEP 11 (2018) 106, arXiv:1807.10283 (verified), ar5iv Sec. 2.3 | E at δ = 0; B at δ = 0 | **P3** for E, P2 for B | Eq. (2.9), φ₀ = tanh⁻¹(ε e^{−ω²r²/2} sin(ωτ − τ₀)), and δ₀ = ε²e^{−ω²r²}cos²(ωτ−τ₀)/(1 − ε²e^{−ω²r²}sin²(ωτ−τ₀)). At fixed r, φ₀ is form E at δ = 0 up to a constant (already in EEG_PROFILE.md §2 (INT)). *Inferred* and checked: ∂_τφ₀ is ω·2√q times form B at δ = 0 (with A* = 1), where ε e^{−ω²r²/2} = 2√q/(1+q). | ∂_τφ₀ written out, a harmonic expansion ("Since this oscillation is a single frequency, this solution describes the large D version of an oscillaton"), δ ≠ 0, self-similarity. |
| **Fabry–Pérot transmitted field**: Wikipedia, *Fabry–Pérot interferometer* (secondary; it cites O. Svelto, *Principles of Lasers*, 5th ed. (2010), ch. 4.5.1, *(unverified)*); F. Fratini et al., PRL 113, 243601 (2014), arXiv:1410.5972, supplement Eq. (S.2) | A, C | **P3**: the same function, in another variable | The round-trip sum E_trans,1 = −E_inc t1 t2 e^(−iφ), E_trans,m+1 = E_trans,m r1 r2 e^(−i2φ), so E_trans/E_inc = −t1 t2 e^(−iφ)/(1 − r1 r2 e^(−i2φ)) (Wikipedia). Fratini et al. write the same sum with a complex round-trip ratio √(R1R2) e^{2ikL}e^{i(θ1+θ2)}. *Inferred* and checked: with θ = −φ and w = −r1r2, this is Eq. (16)'s complex function up to a constant, and the round-trip sum is series C in φ. | A time profile. φ is the single-pass optical phase, a frequency variable. The real part is not the observable, and the ellipse reading, D and E are absent. |
| **Sine-Gordon breather**, in N. Lu, J. Cuevas-Maraver, P. G. Kevrekidis, J. Phys. A 47, 455101 (2014), arXiv:1406.3082, Eq. (2) | E at δ = π; B at δ = π | P2 | b_o(x,t) = 4 arctan[σ sin(at)/(a cosh σx)], σ = √(1−a²). *Inferred* and checked: at x = 0 this is form E at δ = π up to a constant, with σ/a = 2√q/(1−q), and its time derivative is 4a·2√q times form B at δ = π (with A* = 1). | A harmonic series in closed form (their Appendix Eq. (17) is a numerical Fourier expansion with k_m = 15), δ ∉ {0, π}, an echo. |
| **Gravitational-wave echo templates**: Z. Mark, A. Zimmerman, S. M. Du, Y. Chen, PRD 96, 084002 (2017), arXiv:1706.06155, Eqs. (20), (29); A. Testa, P. Pani, PRD 98, 044018 (2018), arXiv:1806.04253, Eqs. (10), (37), (38) | A, C | P2: the summation idea applied to echoes, a different function | The transfer function 𝒦 = 𝒯_BH ℛ e^{−2iωx₀}/(1 − ℛ_BH ℛ e^{−2iωx₀}) as a geometric sum over echoes, the n-th carrying (ℛ_BH ℛ)^{n−1}; its poles are the object's quasinormal modes. | Periodicity in ω (the reflectivities depend on ω), the odd-only structure, a real part, an arctan. |
| **Feedback comb filter**: J. O. Smith III, *Physical Audio Signal Processing* (W3K, 2010), the CCRMA pages "Feedback Comb Filters" and "Feedback Comb Filter Amplitude Response" | C | P2 | "a computational physical model of a series of echoes, exponentially decaying and uniformly spaced in time"; H(z) = 1/(1 − g z^{−M}); the variant y(n) = b_M x(n−M) − a_M y(n−M). | Eq. (16)'s complex function. *Inferred*: it is z^{−1}/(1 + w z^{−2}) at z = e^{−iθ}, a loop with a one-step forward delay and a two-step feedback, which the pages do not write. |
| **Odd harmonics of the Choptuik solution**: C. Gundlach, PRD 55, 695 (1997), Sec. II.3; Martín-García–Gundlach 2003, Sec. IV.1.1; M. Reiterer, E. Trubowitz, CMP 368, 143 (2019), Secs. 1.1, 3; EEGJ, SciPost Phys. 20, 176 (2026), Sec. 4.1; C. Ecker, F. Ecker, D. Grumiller, PRL 136, 191401 (2026), HTML v1 (all verified in REF_CHECK.md) | C (its odd-harmonic part) | P2 | Gundlach: "X± only of odd frequency terms", a "reflection-type symmetry". Reiterer–Trubowitz: the antiperiodic class has "v_mn = 0 for all even m", with coefficients "𝒪((κ1)^−\|m\|(κ2)^−\|n\|)" and κ1 = 65/64, a rigorous bound. Ecker et al. (PRL): "the frequencies of higher modes are odd integer multiples of the fundamental frequency", from finite-D numerics. | A constant complex ratio from the first harmonic on, or a closed form. |
| **The identities**: DLMF 1.15.12, 18.12.7–18.12.10 and 4.24.3; V. Ryazanov, arXiv:1711.02717, Eqs. (3.1), (4.1); A. Coffman, *Lemniscates* (web page); J. F. Geer, ICASE Report 93-68 (1993) | A, B, C, D, E as general identities | P2 | 1.15.12: P(r,θ) = (1 − r²)/(1 − 2r cos θ + r²) = Σ r^{\|n\|} e^{inθ}. 18.12.7–18.12.10: the Chebyshev generating functions, the geometric Fourier series at x = cos θ. 4.24.3: arctan z = z − z³/3 + z⁵/5 − ⋯. Ryazanov: P_r and the conjugate kernel Q_r(Θ) = 2r sin Θ/(1 − 2r cos Θ + r²). Coffman: the elliptic lemniscate of Booth "is the image of an ellipse under inversion with respect to its center". Geer: an approximation that "is the quotient of a trigonometric polynomial of degree N" and one of degree M, matched to Fourier coefficients. *Inferred* and checked: B = ½[(1 + P_q(φ)) cos θ − Q_q(φ) sin θ] with φ = 2θ + δ + π. | Any application to an echo or a self-similar profile. |

Negative reads, which contain none of the forms:
- Price–Pullin, gr-qc/9601009: one frequency, "If, in fact, we take F~ to be a sinusoidal oscillation of amplitude
  unity".
- Lai–Wen, arXiv:2610.04960, Eq. (4), and EEG's PRL, Eq. (21): the two-mode model cos 2πτ + sin(6πτ)/15.9476.
- Wu, arXiv:2610.20705: "Any smooth periodic β(T) gives a leading-order DSS solution".
- Emparan–Suzuki–Tanabe, PRL 115, 091102 (2015), arXiv:1506.06772: the only analytic profile is a Gaussian blob, Eq.
  (22).
- EEGJ, the 2025 review, and Fodor's oscillon review (arXiv:1911.03340), in the parts read.
- Abstract only: Hirschmann–Eardley, PRD 51, 4198 (1995) (continuously self-similar); Wu, PRD 114, 044092 (2026).

### Verdicts per form

**A, the reciprocal of an ellipse. Found as the same complex function in optics. The ellipse reading is found as a
general identity only.**
- The complex function e^{iθ}/(1 + w e^{2iθ}) = 1/(e^{−iθ} + w e^{iθ}) is the Fabry–Pérot transmitted field, summed
  over round trips, with θ = −φ and w = −r1r2 (Wikipedia, citing Svelto *(unverified)*; Fratini et al., supplement Eq.
  (S.2)). Its variable there is the optical phase, not time.
- EEG26b write the ratio, not the reciprocal.
- The inverse of a centred ellipse is Booth's elliptic lemniscate (Coffman). *Inferred*: since 1/h = h̄/|h|², the curve
  of g = 1/h is that lemniscate reflected in the real axis.
- Not found in the sources searched: the reciprocal of an ellipse used for an echo or a self-similar profile.

**B, the real form. Found in EEG26b (S58). Elsewhere it is found only at δ = 0 and δ = π, implicitly, and as a
general identity.**
- At δ = 0 it is, up to a constant, the time derivative of Rozali and Way's oscillaton at a fixed radius. At δ = π it
  is, up to a constant, the time derivative of the sine-Gordon breather at its centre. Both are *inferred*, since the
  sources write the field, not its derivative.
- Its denominator is the Poisson kernel's (DLMF 1.15.12; EEG_PROFILE.md §2 (P)), and B is a combination of P_q and Q_q
  (*inferred*, table above).
- The closest work in critical collapse is Martín-García and Gundlach's Eq. (59), a Poisson-kernel sum offered as a
  model of the D = 4 echo's high harmonics. It is not fitted, and its ratio is real.
- Not found in the sources searched: B with a general δ outside EEG26b.

**C, the odd-harmonic series with ratio −w. Found in EEG26b (S58). Its parts are older.**
- Only odd harmonics in the scalar field of the Choptuik solution: Gundlach (1997), Sec. II.3, and the later works in
  the table.
- Exponential decay of the echo's harmonics with phases linear in k, so a nearly constant complex ratio at high k:
  Martín-García and Gundlach (2003), Sec. IV.2, observed at D = 4 and not explained there. EEG26b cite no source for
  their geometric law.
- The same series appears as a sum of echoes in the Fabry–Pérot round trips, in the optical phase. It is also the
  frequency response of a delayed feedback comb (*inferred*).
- As an identity, it is the geometric series (DLMF 1.15.12, 18.12.7–18.12.10).
- Not found in the sources searched: a profile, outside EEG26b, whose odd harmonics have one complex ratio from the
  first harmonic on.

**D, the linear equation. Not found in the sources searched. Found as a general method only.**
- The equation says that the profile times a positive trigonometric polynomial of degree 2 is a first harmonic.
- Two general methods lie behind it. One is the Fourier–Padé form, a quotient of trigonometric polynomials matched to
  the Fourier coefficients (Geer 1993). The other turns a linear ODE with trigonometric coefficients into a recurrence
  for the Fourier coefficients (Koepf and Nana Chiadjeu, Math. Comput. Sci. 9 (2015) 365–389 *(unverified)*, not read).
- No source searched writes a differential equation of this kind for an echo or another periodic profile.

**E, the arctan integral. Found as a general identity, and at δ = 0 and δ = π. Not found for general δ.**
- The identity is the termwise integral of series C with the arctan series (DLMF 4.24.3).
- At δ = 0 it is Rozali and Way's oscillaton at fixed r, Eq. (2.9), with ε e^{−ω²r²/2} = 2√q/(1+q).
- At δ = π it is the sine-Gordon breather at its centre, 4 arctan(k sin at), with k = 2√q/(1−q) (*inferred*).
- Both are exact single-mode solutions of other problems, not echo profiles.
- It is not in EEG26b (#165).

### Citation chains (INSPIRE, 2026-11-08)

- **Forward from EEG26b** (recid 3223940): no citations yet.
- **Forward from EEG's PRL** (recid 3109820): 5 citing records, Lai–Wen, EEG26b, EEGJ and Wu's two papers. The four
  besides EEG26b were read in whole, in part or in abstract, and contain no form.
- **Forward from Martín-García–Gundlach 2003** (recid 617314): 49 titles. None but EEG's PRL suggests an analytic
  model of the time dependence. This rests on titles only.
- **Forward from Rozali–Way** (recid 1684230): 13 titles. Of these, Fodor's review was read in part.
- **Backward from EEG26b**: no source is cited for the geometric model.

### Gap statement

- **Textbooks not opened.** Gradshteyn–Ryzhik 1.447–1.448 (the entry numbers come from search summaries only,
  *(unverified)*); Born–Wolf, Hecht, Svelto and Siegman for the Fabry–Pérot sum; Zygmund or Katznelson for the
  conjugate kernel.
- **PDF-only sources not read.** The fetch tool returned PDFs as binary, and no PDF text extractor was available. So
  the analytic spectra of Akhmediev breathers (Dudley et al. 2009; Akhmediev et al. 2011), the lecture notes, and
  Feigenbaum's period-doubling spectrum were not read. The Akhmediev-breather spectrum is a likely further instance of
  a geometric harmonic law from a rational periodic profile *(unverified)*.
- **Partly read.** Martín-García–Gundlach 2003 beyond character 100000; the body of Hirschmann–Eardley; the account of
  Koepf–Nana Chiadjeu by Benoit, Brisebarre and Salvy (arXiv:2604.26944); Sulem–Sulem–Frisch (the pole-to-decay method
  in fluids, background only).
- **Channels.** Forward chains were run on INSPIRE for four records only. There were no per-author sweeps, no Google
  Scholar queries and no non-English sources.
- **Rounds.** Round 1 covered the named areas. Round 2 covered synonyms, identities and forward chains, and added the
  Fabry–Pérot, comb-filter and breather instances, so the search is not dry.

### Discrepancies and proposed text

- **Price–Pullin.** notes/EEG_PROFILE.md §5 marks its content *(unverified)*. It has now been read (ar5iv, full
  extraction), and it keeps a single sinusoid. Proposed: "The full text (ar5iv) keeps one frequency (their Eq. (43) and
  Sec. IV) and has no profile of this form."
- **Credit for the geometric law.** Martín-García and Gundlach found at D = 4 that the echo's Fourier coefficients decay
  exponentially in τ with phases linear in k, and compared them with a Poisson-kernel sum. EEG26b do not cite this.
  Where the repository states its leading structure (README, "Leading structure and a prediction"; the math paper,
  "The shape of the echo"), proposed: "At D = 4, Martín-García and Gundlach found the Fourier coefficients of the
  critical solution to decay exponentially in τ with phases linear in k, and compared them with the sum
  Σ e^{−a|k|} e^{4πikτ/Δ} [MG03, Sec. IV.2, Eq. (59)]."
- **No novelty sentence** was added by this task. The strongest statement made is "not found in the sources searched".

## Addendum (2026-11-09, issue #198): Fabry–Pérot cavities, nonlinear cavities and Fratini et al.'s later work

**Question.** #172 found that Eq. (16) of EEG26b, A* Re[e^{iθ}/(1 + w e^{2iθ})], is, up to a factor, the field a
Fabry–Pérot cavity transmits, e^{−iφ}/(1 − r₁r₂e^{−2iφ}) with θ = −φ and w = −r₁r₂. Issue #198 asks whether optics has
results or methods this project can use:
- **Q1, the linear cavity.** Do its line shapes and their deformations (losses, dispersion, extra zeros and poles)
  match #133's rational extensions (notes/EEG_PROFILE.md §8) or the branch point at the profile's pole (§3.3, §8.5)?
- **Q2, nonlinear cavities.** Kerr cavities, the Ikeda round-trip map and the Lugiato–Lefever equation (LLE). Do their
  methods give tools for a fixed point of a one-period map with one unstable direction: Floquet stability,
  continuation, harmonic balance, period doubling?
- **Q3, Fratini et al.'s later work.** Nonlinear transport or rectification models whose stationary states are
  geometric sums with a nonlinear ratio.

**How.**
- **Searches.** 25 web queries and 4 INSPIRE queries, all on 2026-11-09, listed in §5.
- **Reads.** 19 sources opened, 13 in full or in part and 6 as abstracts or publication lists, and the bibliographic
  records of 9 more, listed in §6. Quotes and URLs are in the raw-data repository, folder `I198-mac/`, commit
  92526ac.
- **PDFs.** Where `WebFetch` returned a PDF as binary, the copy it saved was extracted with pypdf 7.0.0 in a scratch
  environment. That opened Pollnau–Eichhorn (2020) and Marques et al. (2021).
- **Identities.** Four identities and two asymptotic laws that tie the sources to Eq. (16) are *inferred* and
  *checked numerically* by `I198-mac/identity_check.py` (mpmath, 30 digits, exit 0). Its mutation makes all six fail
  (exit 1).
- **Numbers.** EEG26b's q = 0.0551 comes from their extrapolation of finite-D solutions. The tuned D = ∞ profile's
  numbers (its singularity at 1.5344 ∓ 1.4284i, its line of Padé poles, the k^{−4} law of its ratio differences) assume
  the selection rule, Conjecture 1 of the math paper, and are marked *conditional*.
- **Verdict classes**, fixed before the search: a usable result or method, named with its equation; an analogy only;
  nothing found in the sources searched.

### Closest works

| Work | Bears on | What it contains | What it does not contain |
|---|---|---|---|
| **M. Pollnau, M. Eichhorn**, Prog. Quantum Electron. 72, 100255 (2020), KITopen PDF, Secs. 3.5–4.3 | Q1 | Eq. (99): each longitudinal mode profile is a Lorentzian, written as a pole pair "1/(δ − i(2ϕ − 2πq)) + 1/(δ + i(2ϕ − 2πq))". Summed with Eq. (100), Σ 1/(x − q) = π cot πx, they give the Airy distribution exactly, Eq. (108), with e^{−δ} = √(R₁R₂). Eq. (114): the Lorentzian linewidth equals the free spectral range at R₁R₂ = e^{−2π}. Eq. (118): the Airy linewidth (FWHM) is undefined below R₁R₂ = 17 − 12√2 ≈ 0.02944. With frequency-dependent reflectivities "the mode profiles are not Lorentzian-shaped anymore" and the Airy distributions "become distorted" (citing Ismail et al.). Propagation loss multiplies R₁R₂ by e^{−2α ℓ} (Eqs. (111)–(112)). | A functional form of a frequency-dependent reflectivity, poles off the round-trip lattice, zeros, branch points, a nonlinear cavity. |
| **N. Ismail, C. C. Kores, D. Geskus, M. Pollnau**, Opt. Express 24, 16366 (2016) | Q1 | The source the issue names. Known here only through Pollnau–Eichhorn and Wikipedia's *Fabry–Pérot interferometer*, Secs. 3.5 and 3.8 (secondary). | FULL-TEXT-UNREAD (read later: Addendum 2026-11-09, issue #221): Optica returned a loading page. |
| **L. L. Sánchez-Soto, J. J. Monzón, G. Leuchs**, Eur. J. Phys. 37, 064001 (2016), arXiv:1610.06163 | Q1 | Eq. (2.1), the round-trip sum; Eq. (2.13), the self-consistent field A(0) = A(0)r²e^{−2iφ} + t′A_in; "its poles and zeros provide full information of the response of the system"; Eq. (2.16), the impulse response, a pulse train decaying by r² per round trip; Eq. (3.7), the Airy distribution as (1−r²)/(1+r²) Σ_m (Γ/2)/((φ − mπ)² + (Γ/2)²), Γ = ln(1/r²). | Losses ("we assume that such a mirror is lossless"), coupled cavities, nonlinear effects. The poles are not listed. |
| **D. M. Marques, J. A. Guggenheim, P. R. T. Munro**, Opt. Express 29, 24144 (2021) | Q1 (the branch point) | Eq. (1): transmission √(1−R₁)√(1−R₂)e^{iφ/2}/(1 − √(R₁R₂)e^{iφ}), and reflection a ratio of first-degree expressions in e^{iφ} (a zero and a pole), φ = 4πNh cos θ/λ. Eq. (3), the angular Airy function Ê_fp(θ, ϕ) = Ê_i(θ, ϕ)A(θ): each plane-wave component of a beam has its own round-trip phase. It explains "the asymmetry, broadening and visibility reduction" of focused Gaussian beams; the asymmetry arises because only on one side of resonance do further components "enter the filtering condition". | The analytic structure of the averaged line, a closed form, a law for the amplitude of the m-th round trip. |
| **T. Hansson, S. Wabnitz**, JOSA B 32, 1259 (2015), arXiv:1503.03274 | Q2, Q3 | Eqs. (1)–(2), the Ikeda map. Eq. (4), its fixed point E = ρe^{iφ}E + √θE_in with φ = δ₀ − γL_eff\|E\|², so the stationary field is the round-trip geometric sum with a ratio that depends on the field (*inferred*). Eq. (5), the Airy function of the nonlinear phase; "Either one or three stationary states" for small rotation, more at larger. Sec. IV: the one-round-trip matrix Q, unstable "whenever the modulus of an eigenvalue of Q is larger than unity"; Eq. (11), q± = √(1−θ)(p ± √(p² − 1)), where q₋ "gives rise to a period doubling instability". The LLE is the round-trip average of the map and misses these states and the period doubling. | Newton iteration or continuation of the fixed points (they come from Eq. (5) and a graphical construction), harmonic balance. |
| **M. Conforti, A. Mussot, A. Kudlinski, S. Trillo**, Opt. Lett. 39, 4200 (2014), arXiv:1405.6041 | Q2 | The 2×2 one-round-trip matrix from two initial conditions; its eigenvalues are the Floquet multipliers, unstable for \|λ\| > 1 with gain ln\|λ\|/Λ; "MI if \|Δ\|>(1+W)", Δ the Floquet discriminant and W the Wronskian; a pulse train "reproduced identical after two round-trips". | Continuation, harmonic balance, Hill's method. |
| **D. Gomila, M. A. Matías, P. Colet**, PRL 94, 063905 (2005), arXiv:nlin/0411047 | Q2 | In the 2D LLE, the middle-branch localized structure "has a single unstable direction". Near the saddle-loop bifurcation the period obeys T ∝ −(1/λ₁) ln(θ_c − θ), λ₁ "the unstable eigenvalue of the saddle point": 1/λ₁ = 5.65 against a fitted slope of 5.60. | How λ₁ was computed (deferred to an earlier paper). |
| **P. Parra-Rivas, E. Knobloch, L. Gelens, D. Gomila**, arXiv:2010.03375 (review) | Q2 | LLE stationary states by "numerical path continuation" with "a predictor-corrector approach"; stability from "the eigenvalues of the Jacobian matrix obtained from L after spatial discretization"; breathers born at a Hopf bifurcation, then "a period-doubling bifurcation (PD)", chaos, and a boundary crisis with "the infinite-dimensional saddle". | Continuation of the periodic orbits, their Floquet multipliers, the software. |
| **C. Maitland, M. Conforti, A. Mussot, F. Biancalana**, Phys. Rev. Research 2, 043195 (2020), arXiv:2004.14095 | Q2 | Two fibre loops, "the output of each is fed into the other". One-round-trip fixed points; a 4×4 Floquet matrix with eigenvalue pairs ±λ₁, ±λ₂; period-two and period-four trains in simulations. | A reduction by the swap symmetry (a half map composed with the swap); their period doubling is "outside the scope". |
| **F. Fratini et al.**, PRL 113, 243601 (2014), arXiv:1410.5972 | Q3 | (S.2), the round-trip sum with the ratio √(R₁R₂)e^{2ikL}e^{i(θ₁+θ₂)}; Eq. (1), the reflectance of an emitter falls with the power p at it; (S.7), the powers at the emitters "appear both at the right- and the left-hand sides", solved numerically. So the stationary state is a geometric sum whose ratio depends on the field it sums. | Multiple solutions, bistability, any stability analysis. |
| **Its successors**: Fratini–Ghobadi, PRA 93, 023818 (2016); Mascarenhas–Santos–Auffèves–Gerace, PRA 93, 043821 (2016); Almeida–Werlang–Valente, JOSA B 36, 3357 (2019) | Q3 | Full-quantum models: a master equation with Bloch–Langevin equations; a quantum stochastic master equation; a single-excitation Schrödinger equation with a transfer-matrix limit. "the quantumness reduces the nonlinearity of the system"; "the Fabry-Perot approach overestimates the diode efficiency". | A round-trip sum, a self-consistent geometric series, bistability, a stability analysis. |

### The identities

*Inferred*, and *checked numerically* by `I198-mac/identity_check.py`:
1. **The δ = 0 profile is a carrier times the Airy distribution.** With 𝒜(φ) = 1/(1 + F sin²φ) and the coefficient of
   finesse F = 4q/(1−q)² (Sánchez-Soto et al., Eqs. (3.1)–(3.2), with r² = q),
   β̃ = A*(1+q)/(1−q)² · cos θ · 𝒜(θ + π/2). For any δ, Re(1/h) = Re(h̄)/|h|², so the profile is a first harmonic
   times 1/|h|², which is EEG_PROFILE.md §2 (R) in the cavity's terms. #172 already matched that denominator to the
   Poisson kernel.
2. **The hump threshold is F = 1.** The δ = 0 profile has a single maximum per half period exactly when F < 1, so
   EEG_PROFILE.md §2's q_c = 3 − 2√2 is F = 1. The same condition gives Pollnau–Eichhorn's Eq. (118):
   (3 − 2√2)² = 17 − 12√2 is the reflectivity product below which the Airy peaks have no full width at half maximum.
3. **The Lorentzian half-width is the pole distance.** In Eq. (3.7) of Sánchez-Soto et al., Γ/2 = ½ ln(1/q) is
   Eq. (16)'s σ, 1.4493 at the paper's q. The cavity's "Lorentzian linewidth equals the round-trip decay rate" is
   EEG_PROFILE.md §2's "strip of analyticity equals the decay rate per harmonic".
4. **Eq. (114) is 2σ = π**, at q = e^{−π} = 0.0432.
5. **A pole smeared over a spread of round-trip phase.** A paraxial Gaussian beam in two transverse dimensions has a
   density of phase deficits that is finite at zero deficit (*inferred* from Marques et al., Eqs. (2)–(3)). That gives
   coefficients w^k[1 + b s₀/(1 + 2iks₀)], a logarithm at the pole, and ratio differences |r_{k+1} − r_k| falling like
   k^{−3}.
6. **A pole smeared over a spread of round-trip loss**, with a density that vanishes linearly at the pole's own loss,
   gives w^k[1 + b/((k+1)(k+2))] and differences falling like k^{−4}. That is the law EEG_PROFILE.md §8.5 reads from
   the tuned profile (*conditional*), and the pole with a (θ − θ₀)ln(θ − θ₀) term proposed there. A phase spread with
   a linear edge also gives k^{−4}.

At EEG26b's q = 0.0551 the echo is a low-finesse cavity: F = 0.247 < 1, so in Pollnau–Eichhorn's terms its Airy
linewidth is undefined, and its Lorentzian finesse π/(2σ) = 1.084 lies just above their Eq. (114) threshold.

### Verdicts

**Q1, the linear cavity: an analogy only.**
- **Line shapes.** The Airy distribution and its Lorentzian (pole-pair) decomposition are the cavity's version of
  facts EEG_PROFILE.md §2 already states: the Poisson-kernel denominator, one pole pair per half period, and the pole
  distance equal to the decay rate. Identities 1–4 rename those facts and add no tool. Per Koppelmann, as quoted by
  Pollnau–Eichhorn, the exact decomposition goes back to Bayer-Helms, Z. Angew. Phys. 15, 330 (1963) *(unverified)*.
- **Losses** only multiply the round-trip ratio by e^{−2α ℓ}, so the line keeps Eq. (16)'s [0/1] form.
- **Extra zeros and poles.** The field a Fabry–Pérot reflects has one zero and one pole in the round-trip
  exponential (Marques et al., Eq. (1)). Apart from the single-pass factor e^{iθ}, that is the structure of
  EEG_PROFILE.md §3.3's one-zero [1/1] form (*inferred*). Cavities with more mirrors or stages give rational functions
  of e^{2iφ} of higher degree, which Madsen and Zhao's book organizes as moving-average, autoregressive and ARMA
  architectures (*inferred* from its table of contents only). So #133's [L/N] family is the class of multi-stage
  cavity transfer functions. No source gives a reason for particular L, N or coefficients.
- **Dispersion.** A frequency-dependent reflectivity distorts the mode profiles and the Airy distributions
  (Pollnau–Eichhorn; Wikipedia, Sec. 3.8), but no source read gives a form for it or for its poles.
- **The branch point.** The one optical mechanism found that turns a pole into a branch point is an average over a
  spread of round-trip phases, the angular Airy function of Marques et al. (Eq. (3)). *Inferred*: a phase spread moves
  the pole along Re θ, so its cut runs parallel to the real axis, while a spread of round-trip loss moves it along
  Im θ. The tuned profile's further Padé poles lie along Re θ ≈ 1.55–1.61, outward in |Im θ| (EEG_PROFILE.md §8.5,
  *conditional*), which is the loss direction. The Gaussian beam's finite-edge density also gives the wrong power
  (identity 5, k^{−3} against the profile's k^{−4}). No source read treats a spread of round-trip loss. So optics
  supplies a mechanism of the right kind, a smeared pole, but not the one the profile shows.

**Q2, nonlinear cavities: an analogy only.** The methods exist, and the project already has their counterparts.
- **The fixed point.** The Ikeda map's stationary state (Hansson–Wabnitz, Eqs. (4)–(5)) is the round-trip geometric
  sum with a field-dependent ratio, solved as one algebraic equation for |E|², with one or three roots. The echo's
  ratio also depends on the amplitude at leading order (w ≈ qA², EEG_PROFILE.md §3.1), but it is set by the Stokes
  conditions, not by a closed equation for the sum (*inferred*).
- **Stability.** The cavity papers take the eigenvalues of the linearized one-round-trip map (Hansson–Wabnitz,
  Eq. (11); Conforti et al., |Δ| > 1 + W). Their background is homogeneous, so perturbations separate by sideband
  frequency and each matrix is 2×2. The echo's background varies in τ, so its harmonics couple. The project's
  det M(λ) with its winding count (notes/MODE_COUNT.md) is that Floquet analysis for a non-homogeneous fixed point
  (*inferred*), and no source read offers a replacement.
- **The one unstable direction.** Gomila et al.'s middle-branch structure "has a single unstable direction", and the
  time spent near it scales as −(1/λ₁) ln(θ_c − θ), measured at 5.60 against 1/λ₁ = 5.65. That is the mechanism behind
  γ = 1/λ in critical collapse [KoikeHaraAdachi1995], seen in a cavity.
- **Continuation.** Predictor–corrector continuation with the eigenvalues of the discretized Jacobian (Parra-Rivas et
  al.). The project's continuation, the asymptotic numerical method (notes/LARGE_D_LITERATURE.md), is of higher order.
- **Harmonic balance.** Kerr-comb models use a modal (Galerkin) expansion (Chembo–Yu, records only) or the LLE in
  space and time, which Chembo–Menyuk find "significantly more suitable" for wide combs (abstract). The project
  collocates in τ, which corresponds to the second choice (*inferred*).
- **Averaging.** The LLE is the round-trip average of the Ikeda map. It needs each round trip to change the field
  little and fails for an O(1) nonlinear phase per pass (Hansson–Wabnitz). With F = 0.247 the echo is far from that
  regime (*inferred*), so averaging gives no continuous-time model here.
- **Period doubling.** In the cavities it is a bifurcation: a Floquet multiplier crosses −1 (*inferred* for
  Hansson–Wabnitz, who tie it to q₋ without naming the sign; the breathers of Parra-Rivas et al.). The echo's
  odd-harmonic structure, F(θ + π) = −F(θ), is a symmetry instead. Its cavity analogue would be a fixed point of a
  half-period map composed with a sign flip. The coupled-loop resonator of Maitland et al. has eigenvalue pairs ±λ
  but makes no such reduction. The split of cavity instabilities into
  period-one (q₊) and period-two (q₋) matches MODE_COUNT.md's two symmetry sectors of the perturbations (*inferred*).

**Q3, Fratini et al.'s later work: nothing found in the sources searched.**
- Within this line, Fratini et al. (2014) is the only source read whose stationary state is a geometric sum with a
  nonlinear ratio, (S.2) and (S.7). It is solved numerically, with no count of solutions and no stability analysis.
- The line's later papers replace the round-trip sum by full-quantum models: Fratini–Ghobadi (2016), Mascarenhas et
  al. (2016) and Almeida et al. (2019) in full, and Dai et al. (2015), Roy (2017), Manasi–Roy (2018) and Zheng et al.
  in abstract. None contains a round-trip sum or a self-consistent geometric series.
- The classical antecedents with the same structure are the Ikeda fixed point (Q2) and the Kerr-filled Fabry–Pérot
  of Felber and Marburger, PRA 17, 335 (1978), whose field is solved "exactly ... in terms of elliptic functions"
  according to a search summary of its abstract. It was not read.

### Citation chains (INSPIRE, 2026-11-09)

- **Forward from Fratini et al.** (recid 3025790): 57 citing records, listed in `I198-mac/fratini_citations.md`. Six
  were opened (three in full, three as abstracts). The other 51 rest on titles, which are about waveguide QED and
  nonreciprocity.
- **Forward from Fratini–Ghobadi** (recid 3027964): 21 records, 6 of them not in the first list; Zheng et al. was
  opened as an abstract.
- **Fratini's own later work**: 17 INSPIRE records. After 2014 this line continues only in Fratini–Ghobadi. His web
  page adds an optical transistor with a quantum dot in a photonic wire, PRB 97, 201106(R) (2018), not opened.
- **Backward from Pollnau–Eichhorn**: Ismail et al. [2], Koppelmann [51] and Bayer-Helms [52] *(unverified)*.
- **Backward from Marques et al.**: La Penna et al., Opt. Commun. 162, 267 (1999); Nichelatti–Salvetti, Appl. Opt.
  34, 4703 (1995); Lee–Hahn–Lee, JOSA A 19, 973 (2002), on finite beams in plane-parallel cavities. Not opened, all
  *(unverified)*.

### References checked

| Entry | Checked against | Verdict |
|---|---|---|
| Pollnau, Eichhorn, Prog. Quantum Electron. 72, 100255 (2020), doi:10.1016/j.pquantelec.2020.100255 | the publisher's PDF on KITopen (running footer) and the Surrey repository record | OK |
| Ismail, Kores, Geskus, Pollnau, Opt. Express 24(15), 16366–16389 (2016), doi:10.1364/OE.24.016366 | the search listing of the Optica abstract page (the page itself did not load) and Pollnau–Eichhorn's reference [2] | PARTIAL |
| Sánchez-Soto, Monzón, Leuchs, Eur. J. Phys. 37, 064001 (2016), doi:10.1088/0143-0807/37/6/064001 | the arXiv page of 1610.06163 (journal-ref, DOI) | OK |
| Marques, Guggenheim, Munro, Opt. Express 29(15), 24144–24150 (2021), doi:10.1364/OE.431362 | the typeset PDF on UCL Discovery (header) | OK |
| Hansson, Wabnitz, JOSA B 32(7), 1259–1266 (2015), doi:10.1364/JOSAB.32.001259 | the arXiv page (related DOI) and the Chalmers record (volume, issue, pages) | OK |
| Conforti, Mussot, Kudlinski, Trillo, Opt. Lett. 39, 4200 (2014), doi:10.1364/OL.39.004200 | the arXiv page of 1405.6041 (related DOI); volume and page read from the DOI | PARTIAL |
| Gomila, Matías, Colet, PRL 94, 063905 (2005), doi:10.1103/PhysRevLett.94.063905 | the arXiv page of nlin/0411047 (journal-ref, DOI) | OK |
| Parra-Rivas, Knobloch, Gelens, Gomila, arXiv:2010.03375 | the arXiv page (no journal-ref); IMA J. Appl. Math. per a search listing *(unverified)* | PARTIAL |
| Maitland, Conforti, Mussot, Biancalana, Phys. Rev. Research 2, 043195 (2020) | the arXiv page of 2004.14095 (journal-ref, DOI) | OK |
| Chembo, Menyuk, PRA 87, 053852 (2013), arXiv:1210.8210 | the arXiv page (related DOI 10.1103/PhysRevA.87.053852); the year read from the volume | PARTIAL |
| Fratini et al., PRL 113, 243601 (2014); Fratini, Ghobadi, PRA 93, 023818 (2016); Mascarenhas et al., PRA 93, 043821 (2016); Almeida, Werlang, Valente, JOSA B 36, 3357 (2019); Dai et al., PRA 92, 063848 (2015); Roy, PRA 96, 033838 (2017); Manasi, Roy, PRA 98, 023802 (2018) | INSPIRE records (recids in `I198-mac/fratini_citations.md`); arXiv pages for the last three | OK |
| Ikeda, Opt. Commun. 30, 257–261 (1979); Ikeda, Daido, Akimoto, PRL 45, 709–712 (1980); Lugiato, Lefever, PRL 58, 2209–2211 (1987); Coen, Haelterman, PRL 79, 4139–4142 (1997); Haelterman, Trillo, Wabnitz, Opt. Commun. 91, 401–407 (1992); Felber, Marburger, PRA 17, 335–342 (1978); Chembo, Yu, PRA 82, 033801 (2010); Madsen, Zhao, *Optical Filter Design and Analysis* (Wiley, 1999) | search listings and library records only | UNVERIFIABLE here, cited as not read |

### Gap statement

- **Not read.** Ismail et al. (2016) (read later: Addendum 2026-11-09, issue #221), the source the issue names (Optica
  returned a loading page). The classical
  papers on nonlinear cavities: Ikeda (1979), Ikeda–Daido–Akimoto (1980), Felber–Marburger (1978), Lugiato–Lefever
  (1987), Haelterman–Trillo–Wabnitz (1992), Coen–Haelterman (1997). Madsen–Zhao's book. The textbooks (Born–Wolf,
  Siegman, Svelto, Vaughan). The finite-beam papers behind Marques et al.
- **Not from the cavity sources.** Hill's method and its convergence theory (Deconinck–Kutz 2006; Curtis–Deconinck;
  Johnson–Zumbrun) surfaced in a search but in no cavity source read, so they were not opened. They bear on
  MODE_COUNT.md's extra pair at M = 48 more than on this issue.
- **Channels.** Google Scholar's cited-by list was not reached, so the forward chains rest on INSPIRE, which may miss
  optics journals. Of the 57 records citing Fratini et al., 51 rest on titles.
- **Rounds.** Round 1 covered the three named topics. Round 2 followed the INSPIRE chains and the angular-Airy and
  excitability leads. The search is not dry: the finite-beam papers and any optical treatment of a spread of
  round-trip loss remain open.

### Discrepancies and proposed text

- **No discrepancy** with the repository's text was found.
- **A pointer.** #172 recorded Wikipedia's citation of Svelto's *Principles of Lasers*, 5th ed., as "ch. 4.5.1
  *(unverified)*". Pollnau–Eichhorn cite the same edition as "pp. 169–171. Ch. 5.3" for the Airy linewidth. They may
  cite different passages, and neither was checked against the book.
- **Proposed text** for notes/EEG_PROFILE.md §2, after the hump threshold: "At δ = 0 the profile is cos θ times the
  Airy distribution of a Fabry–Pérot cavity, A*(1+q)/(1−q)² · cos θ/(1 + F cos²θ), with coefficient of finesse
  F = 4q/(1−q)². The threshold q_c = 3 − 2√2 is F = 1, the reflectivity below which the Airy peaks have no full width
  at half maximum [Pollnau–Eichhorn 2020, Eq. (118)]." Its check is `I198-mac/identity_check.py`.
- **No novelty sentence** was added by this task. The strongest statement made is "not found in the sources searched".

### Recommended tasks

1. **The direction of the echo's branch cut: a planted test with smeared poles.**
   - *What.* Add two plants to `solver/eeg_profile/rational_fit.py`'s planted-truth path: a pole smeared over a spread
     of round-trip loss and one smeared over a spread of round-trip phase, both with a linearly vanishing edge
     (identities 5–6). Run the Padé pole march of EEG_PROFILE.md §8.3 on both, then on the tuned data.
   - *Why.* The one optical mechanism for a branch point at a pole (Q1) predicts the direction of the cut. The test
     says which class of smeared pole the profile belongs to, for #150.
   - *Acceptance.* On the loss plant the second Padé pole marches with |ΔRe θ₂| < 0.3 |ΔIm θ₂| (n = 2 to 4), and on
     the phase plant with |ΔIm θ₂| < 0.3 |ΔRe θ₂|. The test fails if both plants march the same way, and the
     real-data verdict is then void. Report the tuned profile's direction, *conditional* on Conjecture 1.
   - *Depends on.* #133, #198. A few minutes on one core.
2. **Read the cavity sources that did not open.**
   - *What.* Ismail et al. (2016), Felber–Marburger (1978), Ikeda (1979) and Coen–Haelterman (1997), through a channel
     that renders Optica and APS pages, logged in §6.
   - *Why.* The Q1 and Q2 verdicts rest on secondary accounts of these four.
   - *Acceptance.* Each is read in full and its content recorded. The task fails, and says so, if one of them
     contains a closed form for a frequency-dependent reflectivity, a branch point at a cavity pole, or a stability
     method for a non-homogeneous fixed point that the verdicts above miss.
   - *Depends on.* #198.

## Addendum (2026-11-09, issue #200): the superconducting threshold, mean-field exponents, RG limit cycles and viscosity

**Question.** Issue #200 asks whether critical collapse at large D shares mathematical structure with the
superconducting threshold and with viscosity, read toward the selection rule (Conjecture 1 of the math paper), γ∞ = 1/2
and the mode count:
- **Q1, results beyond all orders.** The BCS gap Δ ∝ ω_D e^{−1/(N(0)V)} beside the period, which Proposition 1 leaves
  free to every order in 1/D. Do the methods that resolve the BCS essential singularity apply to the selection rule?
- **Q2, mean-field exponents.** γ → 1/2 at D = ∞ (Proposition 5) beside the exponents 1/2 of Ginzburg–Landau and
  mean-field theory.
- **Q3, the threshold as one unstable mode.** The Cooper or Thouless criterion beside the critical solution's one
  unstable mode: how each counts its modes, and the growth rate near threshold.
- **Q4, holographic superconductors at large D.** Methods for the 1/D expansion of a threshold.
- **Q5, discrete scale invariance.** Efimov physics and RG limit cycles, and whether superconductivity uses them.
- **Q6, viscosity.** (a) Superfluidity. (b) Large-D horizons as viscous fluids, η/s = 1/4π, and whether that effective
  theory describes the threshold or the black hole formed past it. (c) Whether viscosity changes the perfect-fluid
  critical solution or its universality class. Viscous fingering, already PROOF.md's template, was not re-read.

**How.**
- **Searches.** 15 web queries and 13 INSPIRE queries, all on 2026-11-09, listed in §5.
- **Reads.** 36 sources opened: 17 in full, 10 in part (one of them secondary), 8 as abstracts or records, and one
  whose relevant chapter did not come through. Three more were not found. All are listed in §6, with quotes and URLs in
  the raw-data repository, folder `I200-mac/`, commit 61bc23f.
- **Identities.** Six relations that tie the sources to the project are *inferred*, two of them by checking a source's
  equations against each other. They are *checked numerically or symbolically* by `I200-mac/identity_check.py`
  (mpmath and sympy, exit 0), and its mutation makes all six fail (exit 1).
- **Numbers.** γ∞ = 1/2 to about 5×10⁻⁷ and λ = 2 + 3.0324/n are numerical evidence from the double-double γ (README,
  "The formula"). That λ = 2 is a growth rate of the D = ∞ critical solution is *conditional* on Conjecture 1
  (Proposition 5(iii) and its corollary). No number from the selection rule itself is used.
- **Verdict classes**, fixed before the search: a shared mathematical structure, named with the equations on both
  sides; an analogy only; nothing found in the sources searched.

### Closest works

| Work | Bears on | What it contains | What it does not contain |
|---|---|---|---|
| **M. Mariño, T. Reis**, *Resurgence for superconductors*, J. Stat. Mech. (2019), arXiv:1905.09569; and *Three roads to the energy gap*, PRB 106, 125142 (2022), arXiv:2010.16174 (abstract) | Q1 | The ground-state energy's series in the coupling γ is "factorially divergent and non-Borel summable", with its first Borel singularity at the strength A of Δ² ~ e^{−A/γ} (Eq. 1.1). In the Gaudin–Yang model c_k ~ −(1/π)(π²)^{−k+1}Γ(k−1) (Eq. 4.6), "precisely twice the strength of the exponentially small term in the energy gap"; the energy is π²/12 − γ/2 − 2π²e^{−π²/γ} (Eq. 2.45). "the Borel singularity is of the renormalon type", from ring diagrams and the logarithm of the Lindhard function, and they argue it is not instanton-driven. A trans-series with C₁ = ±i (Eq. 4.18), which "plays the rôle of a Stokes parameter". The 2022 paper gets the gap from the Bethe ansatz, from resurgence and from the RG: "The three methods lead to the same answer." | A parameter selected by a Stokes multiplier; the critical temperature; the Thouless criterion. |
| **J. Polchinski**, *Effective field theory and the Fermi surface*, TASI 92, hep-th/9210046 | Q1, Q2 | E∂_E V = NV² + O(V³) (Eq. 28), V(E) = V/(1 + NV ln(E₀/E)) (Eq. 29), which blows up at E_c = E₁e^{−1/(λ−μ*)} (Eq. 32). "The gap and the critical temperature are indeed of the form (32)", but the RG "does not get the O(1) coefficient". The effective potential "sums up the 'cactus' graphs, the same as in large-N O(N) models and mean field theory". | An exponentially small selection condition. |
| **A. Larkin, A. Varlamov**, *Fluctuation phenomena in superconductors*, cond-mat/0109177 (part); **F. Marsiglio, K. S. D. Beach, R. J. Gooding**, Can. J. Phys. 90, 889 (2012), arXiv:1203.5122 | Q3, Q2 | Fluctuation Cooper pairs live τ_GL = πħ/[8k_B(T − T_c)] (Eq. 2). The TDGL propagator is L(p, Ω) = (−iγ_GLΩ + ε_p)^{−1} (Eq. 106) with ε_p = αT_c(ε + ξ²p²) (Eq. 108); ν = 1/2 in the GL region, 1/2 + ε/10 near d = 4 (ε = 4 − d) and 3/5 at d = 3. Thouless "tracked the BCS instability from above (in temperature) by monitoring the two particle propagator", g₂ = χ₀/(1 − \|U\|χ₀) (Eq. 1): "a single pole passes from the lower half-plane to the upper-half-plane in complex frequency". | A count of unstable modes beyond the first crossing; the microscopic TDGL (Larkin–Varlamov Sec. 5, not reached). Thouless (1960) itself was not read. |
| **T. Koike, T. Hara, S. Adachi**, PRL 74, 5170 (1995); **T. Hara, T. Koike, S. Adachi**, gr-qc/9607010 (part); **D. Maison**, PLB 366, 82 (1996) | Q3, Q5, Q6c | The critical solution as an RG fixed point, and for DSS "replacing “fixed point” with “limit cycle”". β_BH = β/κ with κ "the unique positive eigenvalue"; "if U∗ has a unique relevant mode, then (S1) and (U1) hold". For the radiation fluid κ ≃ 2.81055255 and β ≃ 0.35580192, with "no other relevant (or marginal) eigenmodes in the range 0≤Re κ≤15, \|Im κ\|≤14" (method not stated). Maison: "the critical index depends rather strongly on the value of k, hence it is not universal", 0.1143 to 0.8157 for k = 0.01 to 0.888, uniqueness of the mode assumed. | Mean field, Landau theory, BCS, viscosity; a symmetry behind the relevant mode. |
| **S. A. Hartnoll, C. P. Herzog, G. T. Horowitz**, PRL 101, 031601 (2008), arXiv:0803.3295 | Q2, Q4 | ⟨𝒪⟩ ∝ (1 − T/T_c)^{1/2} (Eqs. 11–12), "a square root behaviour that is typical of second order phase transitions". Continuous transitions in 2+1 dimensions "are only possible ... in the large N limit (i.e. the classical gravity limit of our model), where fluctuations are suppressed." | A zero-mode criterion for T_c, which they read off the nonlinear solutions. |
| **R. Emparan, K. Tanabe**, *Holographic superconductivity in the large D expansion*, JHEP 01 (2014) 145, arXiv:1312.1108 | Q4 | Probe limit, n = D − 1, m̂ = m/n, 𝖱 = (r/r₀)ⁿ. A hypergeometric near zone (Eq. 2.27) and a Bessel far zone (Eq. 2.30), matched to Ai(−δμ̂) = 0 (Eq. 2.39), a zero-energy bound state in a triangular well. T_c in closed form with the term a₁(λ/2 − n/4)^{1/3} (Eq. 2.42), "better than 15%" at n = 4. Exponentially small terms in n are dropped; "we cannot determine the critical exponent at this level of approximation". | A beyond-all-orders effect; the nonlinear condensate. |
| **R. Emparan, C. P. Herzog**, RMP 92, 045005 (2020), arXiv:2003.11394, Secs. I, III.6, IV.4.5, V, VII.2, X.1–X.3 | Q2, Q4, Q6b | Large D as "mean field-like": "when the coordination number of a lattice diverges, one recovers a mean field theory". X.1: holographic "hair condenses just outside the near-horizon zone", so the large-D gains are "meager". X.3, unread before: γ is "well approximated by" ½(1 − 1/D), or ½(1 − 1/(D+1)) at larger D, from the data of Sorkin–Oren and Bland et al.; Rozali–Way's solutions are "not self-similar, and it is not a collapse"; critical collapse calls for a large-D approach "going beyond the scope of the effective membrane theory"; the period's D dependence "is less clear". | Δ(D); a selection mechanism. |
| **D. Vollhardt**, *Why calculate in infinite dimensions?*, Jülich lecture notes (2022), arXiv:2210.06072 (part); **A. Georges, G. Kotliar, W. Krauth, M. J. Rozenberg**, RMP 68, 13 (1996) (abstract) | Q2 | J = J*/Z (Eq. 11). The local field's fluctuation is a sum of Z terms over Z, so it falls like 1/√Z (Eq. 12), and "The Weiss mean-field theory is seen to become exact in the limit of infinite coordination number Z". Fermions need t = t*/√d (Eq. 27). DMFT "is exact in the limit of large lattice coordination (or infinite spatial dimensions)". | Critical exponents at d = ∞, in the parts read. |
| **A. LeClair, J. M. Román, G. Sierra**, PRB 69, 020505 (2004), cond-mat/0211338; **E. Braaten, H.-W. Hammer**, Phys. Rep. 428, 259 (2006) (part); **S. D. Glazek, K. G. Wilson**, PRL 89, 230401 (2002) (abstract) | Q5, Q1 | A reduced BCS model with a time-reversal-breaking coupling θ: dg/ds = g² + θ² (Eq. 15), g = θ tan[θs + tan⁻¹(g₀/θ)] (Eq. 16), period π/θ (Eq. 17), and a tower of gaps Δ_n = ω/sinh(t₀ + nπ/θ) (Eq. 10). θ → 0 gives Δ₀ ∼ 2ωe^{−1/g}, "recovering the standard BCS result"; the regime "reduces at one loop to the Kosterlitz-Thouless flow". Braaten–Hammer: "one of the signatures of an RG limit cycle is discrete scale invariance"; Efimov's s₀ ≈ 1.00624 from Eq. (35), "so eπ/s0≈22.7"; LeClair et al.'s "gap equation ... has multiple solutions related by a discrete scaling symmetry". | Gravity; a period fixed by a nonlinear selection. |
| **D. B. Kaplan, J.-W. Lee, D. T. Son, M. A. Stephanov**, *Conformality lost*, PRD 80, 125005 (2009); **B. Kol**, JHEP 10 (2006) 017, hep-th/0502033v3 | Q5, Q2 | Fixed points g± = g* ± √(α − α*) (Eq. 3) merge and turn complex: one side has Λ_IR/Λ_UV ≃ e^{−π/√(α*−α)} (Eq. 4), the other a limit cycle. The 1/r² potential's ν± = −(d−2)/2 ± √(α − α*) (Eq. 12) "can explain the Efimov effect", and the merger is tied to violating the BF bound. Kol: the double cone's perturbation ε = ρ^{s±}, s± = ((D−2)/2)(−1 ± i√(8/(D−2) − 1)) (Eq. 2.5), real for D ≥ 10; −1/s = γ(1 ± 2πi/Δ) (Eq. 3.16) gives 2π/Δ = √((10−D)/(D−2)) (Eq. 3.20) and γ = ¼(1 + √((D−10)/(D−2))) (Eq. 3.21). | Kaplan et al.: BCS, critical collapse. Kol: the scalar field's Δ, which Sorkin–Oren found (3.20) does not estimate. |
| **J. Camps, R. Emparan, N. Haddad**, JHEP 05 (2010) 042; **R. Emparan, K. Izumi, R. Luna, R. Suzuki, K. Tanabe**, JHEP 06 (2016) 117 (part); **R. Emparan, J. Rafecas-Ventosa, B. Way**, JHEP 04 (2026) 034 (part); **P. Kovtun, D. T. Son, A. O. Starinets**, PRL 94, 111601 (2005) | Q6b | η = s/4π, ζ = 2η(1/p − c_s²), c_s² = −1/(n+1) (Eqs. 1.3–1.4); "Sound waves in the effective fluid are unstable", and at large n Ω̃ = k̃(1 − k̃/(4πT)), "the exact limiting relation valid for all wavenumbers". The large-D brane is a compressible viscous fluid with η = ρ and s = 4πρ (Eqs. 2.18–2.21); it "reconstructs only a region of radial extent ∼1/D above the horizon", with vacuum and gauge charges only. The general equations "form a parabolic system with a well-posed initial value problem", and "Time-dependent horizon fluctuations with amplitudes of O(D⁰) lie outside the regime of applicability". η/s = ħ/4πk_B for theories with gravity duals, from η = σ_abs(0)/16πG (Eq. 7). | Horizon formation, collapse, scalar matter, critical phenomena. |
| **M. Rozali, B. Way**, JHEP 11 (2018) 106, from Sec. 3 to the end (unread before) | Q6b, Q2 | "While black hole collapse does not occur in the large D limit"; "this horizonless large D limit can be joined with the well-developed large D limit of black holes", proposed, not done; their time scaling "has not yet appeared in any large D study of black holes"; "The metric we have chosen cannot have the continuous or discrete self-similarity"; "These equations are parabolic in character". | A construction of the critical solution. |
| **I. Amado et al.**, *Holographic superfluids and the Landau criterion*, JHEP 02 (2014) 063; **A. Schmitt**, *Introduction to superfluidity*, Lect. Notes Phys. 888 (2015) (part) | Q6a | The Landau criterion v_c = min_p ε_p/p (Schmitt, Eq. 3; Amado et al., Eq. 2) is an energetic threshold. In holographic superfluids the dynamical instability, a QNM leaving the lower half plane, appears beyond it and is "strongest at finite wavelength"; the QNMs come from "the determinant method". Only the superfluid component flows through a thin tube, and "only the normal fluid carries entropy". | A threshold with one unstable mode at a finite rate; gravitational collapse. |
| **C. R. Evans, J. S. Coleman**, PRL 72, 1782 (1994); **C. Gundlach, D. Hilditch, J. M. Martín-García**, arXiv:2507.07636, Secs. II.5–II.7; **Z.-Y. Yuwen, C. Joana, S.-J. Wang, R.-G. Cai**, PRD 114, L081309 (2026) (part); Rein–Rendall–Schaeffer, PRD 58, 044007 (1998), and Olabarrieta–Choptuik, PRD 65, 024007 (2002) (abstracts) | Q6c | Evans–Coleman: a perfect fluid, with n "an eigenvalue of the nonlinear system" and β = 0.36. The review: dimensionful parameters "become irrelevant", dimensionless ones such as k "do change the universality class", and "a fixed point of the renormalisation group cannot have a preferred length scale". Yuwen et al.: Eckart bulk viscosity Π = −ϵρ^{1/2}Θ, "ϵ is the dimensionless viscosity strength"; fitted γ at w = 1/3 of 0.37 and 0.28 (two profiles) at ϵ = 0 and 0.34 and 0.26 at ϵ = 0.01 (Table 3), "the γ parameter remains at a similar order of magnitude"; shear neglected. Collisionless matter: "a discontinuity in the mass of the black hole", and "the critical behavior in this model is Type I". | A viscous critical solution, its modes or its exponent. |

Negative reads:
- Hartnoll–Horowitz–Kruthoff–Santos, SciPost Phys. 10, 009 (2021): inside the hairy black hole the amplitude
  c₅ = A sin(B/(1−T/T_c) + C) (Eq. 25), so the temperatures at which the Kasner inversions diverge accumulate at T_c
  like 1/n (*inferred*), not geometrically. No DSS or limit cycle.
- Abstracts or records: Müller–Schäfer (viscous matter falling into an existing black hole); Silveira, EPL 149, 49001
  (2025) (Jeans-type collapse with shear viscosity); Chavanis, EPJB 85, 229 (2012) (the Nyquist method for
  self-gravitating systems).
- Wikipedia, *Ginzburg criterion* (secondary): the upper critical dimension "comes out to be 4".

### The identities

*Inferred*, and *checked* by `I200-mac/identity_check.py`:
1. **Kol's merger is a fixed-point merger.** His Eq. (2.5) is the root pair of s² + (D−2)s + 2(D−2) = 0. That is
   Kaplan et al.'s Eq. (12) with d = D, α = −2(D−2) and α* = −(D−2)²/4, so α − α* = (D−2)(D−10)/4 and the merger sits
   at D* = 10. His Eqs. (3.19)–(3.21) follow from Eq. (3.16).
2. **Kol's merger also has γ → 1/2.** λ = −s₊ = 2 + 4/n + 16/n² + O(n⁻³), with n = D − 2. At D = ∞ the indicial
   equation, divided by n, becomes first order and gives s = −2. The 1/n coefficient is 4, against 3.0324 here.
3. **Emparan–Herzog's fits miss the computed γ above D = 20.** Against README's Values, ½(1 − 1/D) and
   ½(1 − 1/(D+1)) miss by at least 1.3×10⁻³ at D = 20, 30, 40, 50 and 60. Their large-D deficit 1/(2D) is 0.66 of the
   computed 0.758/(D − 2).
4. **The Russian-doll flow is a limit cycle.** Integrating dg/ds = g² + θ² gives poles spaced by π/θ; Eq. (16)
   solves Eq. (15); the gap ratio tends to e^{−π/θ}; and θ → 0 gives Δ₀ → 2ωe^{−1/g}.
5. **The superconducting rate passes through zero at T_c.** The pole of Larkin–Varlamov's L(0, Ω) lies at
   Ω = −i(8/π)(T − T_c), the inverse of their τ_GL. Below T_c the p = 0 mode grows at (8/π)(T_c − T).
6. **The gravity-free inner problem is the massless φ⁴ gradient flow.** With c = 1 the inner equations of Proposition
   5(i) give Y_s = Y_tt − Y³/4 = −δF/δY, with F = ∫(Y_t²/2 + Y⁴/16) dt and s the flow time. That is the real
   Ginzburg–Landau equation at T = T_c in one "space" dimension, t. Under (t, s, Y) → (at, a²s, Y/a) a mass term −rY
   needs r → r/a², the weight 2 of the s-shift. With gravity, c_s = cY²/4 couples c back in.

### Verdicts

**Q1, results beyond all orders: an analogy only.** The two share resurgence as a language, which the project already
uses, and differ in mechanism.
- **What both share.** The perturbative series cannot see the answer. The BCS energy's series is that of the normal
  state, and the condensation energy −2π²e^{−π²/γ} lies beyond it (Mariño–Reis, Eq. 2.45; *inferred* reading). Here
  every period has a formal 1/D solution (Proposition 1).
- **What lies beyond all orders.** In BCS it is the answer itself, the gap. Here the answer Δ is O(1) and, if
  analytic in 1/D, has an ordinary expansion. The exponentially small object is the condition that selects it, the
  Stokes multiplier of a fast mode (Propositions 2–4).
- **Where the exponential comes from.** BCS's e^{−1/g} comes from the logarithmic flow of a marginal coupling, which
  reaches a pole after ln(E₀/E) = 1/g (Polchinski, Eq. 29), and its Borel singularity is "of the renormalon type". The
  light-cone obstruction is a WKB exponent nΦ(x) of a fast mode (Proposition 3), an instanton-like exponent
  (*inferred* classification), the kind Mariño–Reis argue against for BCS.
- **The methods.** Of the three roads to the gap (Bethe ansatz, resurgence, RG), only resurgence has a counterpart
  here: the late orders of the 1/D series encode C(n,s) as a Stokes multiplier (Propositions 3–4). The gap equation
  is a self-consistency for a scale with a closed-form solution (Δ = ω/sinh(1/g) at θ = 0 in LeClair et al., Eqs.
  10–11), while the selection condition is a connection problem with no closed form. The Cooper instability is a pole
  at an exponentially small binding energy, not a zero of a multiplier that fixes an O(1) parameter.
- No source read gives a tool for Conjecture 1 beyond the Borel summation and resurgence that PROOF.md and
  proof/B3_borel.md already take from exponential asymptotics.

**Q2, mean-field exponents: an analogy only, through a weight 2 under parabolic scaling. Within gravity, a candidate
shared structure with Kol's merger.**
- **The common weight.** Both exponents are the inverse of a weight 2. In Ginzburg–Landau the control parameter adds
  to the squared wavenumber, ε_p = αT_c(ε + ξ²p²) (Larkin–Varlamov, Eq. 108), so the correlation length goes like
  ε^{−1/2}. In Proposition 5 the unstable mode is the shift of s = r²/(2n), so r_BH² ∝ p − p*. Identity 6 makes the
  parallel exact for the inner problem without gravity, the massless φ⁴ flow, where a mass and the s-shift both have
  weight 2.
- **Different mechanisms.** The mean-field 1/2 holds for every d above 4 and fails below it by the Ginzburg criterion
  (Wikipedia; Larkin–Varlamov give ν = 1/2 + ε/10 with ε = 4 − d, and 3/5 at d = 3). γ(D) moves at every finite D,
  γ = 1/2 − 0.758/n + … (numerical evidence), with no upper critical dimension on 3.04 ≤ D ≤ 61. Its 1/2 comes from an
  exact symmetry of the D = ∞ equations, broken at O(1/n), and is a growth rate of the critical solution only given
  Conjecture 1 (*conditional*).
- **Not a saddle-point limit.** Mean-field exactness at infinite coordination is a central-limit cancellation of the
  local field's fluctuations (Vollhardt, Eq. 12). HHH's square root comes from the classical bulk, "where fluctuations
  are suppressed". Critical collapse is classical at every D, yet γ(4) = 0.374. Emparan–Herzog call large D "mean
  field-like" by the coordination analogy, but the inner limit comes from the dominance of the radial term (*inferred*),
  which makes the equations "parabolic in character" (Rozali–Way; Proposition 5(i)).
- **Within gravity.** Kol's merger has γ → 1/2 by the same first-order limit, s² + ns + 2n = 0 tending to s = −2
  (identity 2), with a different 1/n coefficient, 4 against 3.0324. No source says whether its −2 is the weight of a
  symmetry, as Proposition 5's 2 is. Recommended task 1 tests it.

**Q3, the threshold as one unstable mode: an analogy only. The two thresholds are different kinds of instability.**
- **The superconducting threshold** is a bifurcation of the normal state. "a single pole passes from the lower
  half-plane to the upper-half-plane" (Marsiglio et al.), and its rate passes through zero, (8/π)(T − T_c) (identity 5),
  so τ_GL diverges at T_c. Below T_c the unstable modes form a band in p, wherever ε + ξ²p² < 0, most unstable at p = 0
  (*inferred* from Eq. 108).
- **The collapse threshold** is the codimension-one stable manifold of a saddle that has one unstable mode at a finite
  rate (Koike–Hara–Adachi; Hara–Koike–Adachi, Claim 1). p − p* sets the mode's amplitude, not its rate, and γ = 1/λ.
  The statistical-mechanics counterpart is an RG fixed point's single relevant direction, the reading those papers
  use, not the Thouless instability.
- **Counting.** The Thouless criterion detects the first crossing by a real sign change at one point,
  1 − |U|χ₀(0, 0) (Marsiglio et al., Eq. 1). It does not count. In critical collapse, Koike–Hara–Adachi report no
  further mode in 0 ≤ Re κ ≤ 15, |Im κ| ≤ 14 without stating the method, and Maison assumes uniqueness. Holographic
  QNM studies use "the determinant method" (Amado et al.) without a winding count. MODE_COUNT.md's argument-principle
  count of det M(λ) has two precedents in critical collapse. Hirschmann and Eardley count the zeros of their shooting
  determinant around a rectangle for the complex-scalar CSS solution (PRD 52, 5850 (1995), Secs. VI–VII), and Gundlach
  counts the zeros minus the poles of his for the D = 4 Choptuik solution (PRD 55, 695 (1997), App. E); the reading is
  the addendum of issue #619.
- **The rate near threshold** vanishes at a bifurcation (critical slowing down) and stays finite at a saddle, λ = 2 +
  O(1/n) here. #198's cavity saddle (Gomila et al.) remains the closer analogue.

**Q4, holographic superconductors at large D: an analogy only. Their threshold is visible order by order in 1/n.**
- **The method.** Emparan–Tanabe find T_c by near–far matching of a linear problem, a hypergeometric near zone joined
  to a Bessel far zone at a turning point, Ai(−δμ̂) = 0 (Eq. 2.39). The threshold has a 1/n expansion, with powers
  n^{1/3} from the Airy zero (Eq. 2.42), and the exponentially small terms are dropped. That is the opposite of
  Proposition 1, where the period is invisible at every order.
- **Tools already in the project.** Proposition 2 is also a hypergeometric connection problem, at the light cone,
  solved by Gauss's formula (*inferred* comparison). The holographic condensate itself is left to numerics, since the
  hair "condenses just outside the near-horizon zone" (Emparan–Herzog X.1), and the critical exponent is not obtained at
  large D (Emparan–Tanabe).
- **One difference worth a test.** A turning point makes fractional powers of n. The project's analyticity tests added
  D^{−1/2}, D^{−3/2}, ln D/D, ln D/D² and e^{−D/4} terms and series in n^{−1/2} (README, "Is the period analytic in
  1/D?"), not n^{−1/3} or n^{−2/3}. Recommended task 2.

**Q5, discrete scale invariance: found in superconductivity as an RG limit cycle. A shared structure with Kol's merger,
not with the Choptuik solution.**
- **In superconductivity.** The Russian-doll BCS model has an RG limit cycle, dg/ds = g² + θ², with period π/θ and
  gaps in the ratio e^{−π/θ} (LeClair et al.; identity 4). Its mechanism is that of conformality lost, which explains
  the Efimov effect: a pair of fixed points pushed into the complex plane, g = ±iθ here and g* ± √(α − α*) in Kaplan et
  al. (*inferred* from the two beta functions, which have the same form with θ² = α* − α). As θ → 0
  the period diverges and BCS's single gap e^{−1/g} returns. *Inferred*: BCS's marginal flow dg/ds = g² is the merger
  point θ = 0 of that family.
- **Kol's double cone** has exactly this structure, with D in the role of α. Identity 1 maps his Eq. (2.5) onto
  Kaplan et al.'s Eq. (12), α − α* = (D − 2)(D − 10)/4, and his 2π/Δ = √((10 − D)/(D − 2)) is the cycle's period. This
  is a shared mathematical structure, named with the equations on both sides, but it belongs to the linear
  perturbations of the merger system.
- **The Choptuik solution** is a limit cycle of the self-similarity RG (Hara–Koike–Adachi; the 2025 review, II.5), but
  its period is the eigenvalue of a nonlinear problem, as Evans–Coleman's n is "an eigenvalue of the nonlinear system",
  and at large D it is selected beyond all orders (Proposition 1). No complex pair of fixed points is known for it. A
  merger would make Δ diverge like (D − D*)^{−1/2}. The computed Δ(D) is finite on 3.04 ≤ D ≤ 78, with its maximum at
  D = 3.755725 (README), so no merger of that kind occurs in the computed range (*inferred*).
- The superconductivity sources read do not use Efimov physics. One title joins them (*Efimov trimers and Cooper
  pairs*, NJP 21, 073051 (2019), arXiv:1904.01939), not opened.
- **Follow-up.** For the Choptuik solution, none. Recommended task 1 rederives identity 1 from Kol's ansatz.

**Q6a, superfluidity: nothing found in the sources searched beyond the analogy of a threshold.**
- The Landau criterion is an energetic threshold, ε_p + p·v_s < 0 (Schmitt, Eqs. 2–3). In holographic superfluids the
  dynamical instability follows beyond it, at finite wavelength (Amado et al.).
- Zero viscosity belongs to the superfluid component, while the normal component carries the entropy and a finite shear
  viscosity (Schmitt; Kovtun et al.).
- Neither the onset of superfluidity nor the critical velocity is a codimension-one saddle with one unstable mode, and
  no source read ties either to critical collapse.

**Q6b, large-D horizons as viscous fluids: by its own stated limits the effective theory cannot describe the
threshold. An analogy only for the black hole past it.**
- **Scope.** The theory needs an existing horizon, a near zone of thickness 1/D, horizon gradients of order 1/√D and
  fluctuations of amplitude O(1/D): "Time-dependent horizon fluctuations with amplitudes of O(D⁰) lie outside the regime
  of applicability" (Emparan–Rafecas-Ventosa–Way). Emparan–Herzog X.3 place critical collapse "beyond the scope of the
  effective membrane theory", and Rozali–Way leave the join of the horizonless and black-hole limits open.
- **The threshold.** The critical solution has no horizon, and past the threshold the horizon grows from zero radius,
  an O(1) change (*inferred*). The scalar field that forms and feeds it is outside the theory, which carries vacuum and
  gauge charges only (Emparan et al. 2016).
- **Where viscosity sets a large-D threshold.** It sets the Gregory–Laflamme band edge, from Ω̃ = k̃(1 − k̃/(4πT)) with
  η/s = 1/4π (Camps–Emparan–Haddad), k_GL = 1 − 1/(2n) + … in Emparan–Herzog Sec. V. That threshold is a mode crossing
  zero at k_GL, a bifurcation like the superconducting one of Q3, not a saddle with one unstable mode.
- **Parabolic equations on both sides.** The membrane equations are parabolic in real time (Emparan–Rafecas-Ventosa–
  Way), and the inner problem is parabolic in s = r²/(2n) (Proposition 5(i)). No source maps one onto the other.

**Q6c, viscosity and the perfect-fluid critical solution: nothing found in the sources searched.**
- No source read constructs a viscous critical solution or its modes. INSPIRE's 25 records on viscous or dissipative
  gravitational collapse are, by title, dissipative-collapse models and Jeans-type clouds, not thresholds.
- The one threshold study with viscosity, Yuwen et al. (2026, primordial black holes, Eckart bulk viscosity), fits γ
  with and without it. Its two profiles give 0.37 and 0.28 at ϵ = 0 and w = 1/3, where universality and
  Koike–Hara–Adachi's 0.3558 predict one value. So its fits cannot resolve a change of γ by ϵ = 0.01 (*inferred*).
- **The review's rule sorts the cases** (*inferred* application of Gundlach–Hilditch–Martín-García, II.6–II.7). Take
  a viscosity coefficient ∝ ρ^q. On a self-similar background of scale L, ρ ∝ L^{−2} (G = c = 1), so the viscous stress
  over the pressure scales like ϵL^{1−2q}.
  - q = 1/2, Yuwen et al.'s choice, is scale-free. ϵ is then a dimensionless parameter like k, which can change the
    universality class, as k does over γ = 0.11–0.82 (Maison).
  - q < 1/2 is irrelevant on small scales and keeps the perfect-fluid class.
  - q > 1/2 grows on small scales and breaks self-similarity there. η = s/4π for a conformal fluid in four dimensions
    has q = 3/4 once ħ sets the entropy (*inferred*), so it would matter only near the scale where hydrodynamics itself
    fails.
- At the other end of the mean free path, collisionless matter is type I with a mass gap (Rein–Rendall–Schaeffer;
  Olabarrieta–Choptuik), so the class does change between zero and infinite mean free path. None of this bears on the
  scalar field, which has no viscosity.

### Citation chains (INSPIRE, 2026-11-09)

- **Forward from Emparan–Tanabe** (recid 1267488): 45 records. By title, only arXiv:1502.03616 and 2001.08358 continue
  holographic superconductors at large D. Not opened.
- **Forward from Rozali–Way** (recid 1684230): 13 records, #172's list plus Emparan–Rafecas-Ventosa–Way (opened).
- **Forward from Mariño–Reis** (recid 1736509): 38 records, none about gravity, selection or Stokes multipliers by
  title. *Three roads to the energy gap* was opened as an abstract.
- **Forward from Evans–Coleman** (recid 371808, 365 citations), restricted to viscous, dissipative, kinetic or
  collisionless titles: 2 records, both read.
- **Backward.** Braaten–Hammer cite Wilson (1971), Glazek–Wilson and LeClair et al. for limit cycles. LeClair et al.
  cite Bedaque–Hammer–van Kolck and Bernard–LeClair. Kol cites Sorkin–Oren for the test of his Eq. (3.20).

### References checked

| Entry | Checked against | Verdict |
|---|---|---|
| Mariño, Reis, *Resurgence for superconductors*, J. Stat. Mech. (2019), doi:10.1088/1742-5468/ab4802 | the arXiv page (related DOI) and INSPIRE recid 1736509 (DOI, no journal fields); the article number 123102 from a search summary only | PARTIAL: article number *(unverified)* |
| Mariño, Reis, PRB 106, 125142 (2022), arXiv:2010.16174 | the arXiv page (related DOI 10.1103/PhysRevB.106.125142) | OK |
| Polchinski, TASI 92, pp. 235–276, hep-th/9210046 | INSPIRE recid 339181 | OK |
| Larkin, Varlamov, cond-mat/0109177, a chapter of *Handbook on Superconductivity: Conventional and Unconventional Superconductors* (Springer, 2002) | the arXiv comments field, where the first editor's name is a broken link; no INSPIRE record | PARTIAL: editors and pages *(unverified)* |
| Marsiglio, Beach, Gooding, Can. J. Phys. 90, 889 (2012), arXiv:1203.5122 | the arXiv journal-ref; the page's related DOI points to an IEEE record, so no DOI is given | PARTIAL |
| Koike, Hara, Adachi, PRL 74, 5170–5173 (1995), doi:10.1103/PhysRevLett.74.5170; Hara, Koike, Adachi, gr-qc/9607010 | INSPIRE recids 393236 and 420411 (the second without a journal) | OK; the second as a preprint |
| Maison, PLB 366, 82–84 (1996), doi:10.1016/0370-2693(95)01381-4; Evans, Coleman, PRL 72, 1782–1785 (1994), doi:10.1103/PhysRevLett.72.1782 | INSPIRE recids 394036 and 371808 | OK |
| Hartnoll, Herzog, Horowitz, PRL 101, 031601 (2008); Emparan, Tanabe, JHEP 01 (2014) 145; Hartnoll, Horowitz, Kruthoff, Santos, SciPost Phys. 10, 009 (2021) | INSPIRE recids 781888, 1267488 and 1814043 (DOIs) | OK |
| Vollhardt, in *Dynamical Mean-Field Theory of Correlated Electrons*, Modeling and Simulation vol. 12 (Forschungszentrum Jülich, 2022), arXiv:2210.06072 | INSPIRE recid 2164807 | OK |
| Georges, Kotliar, Krauth, Rozenberg, RMP 68, 13–125 (1996), doi:10.1103/RevModPhys.68.13 | INSPIRE recid 439061, whose published title, *Dynamical mean-field theory of strongly correlated fermion systems and the limit of infinite dimensions*, differs from the arXiv title | OK |
| LeClair, Román, Sierra, PRB 69, 020505 (2004); Braaten, Hammer, Phys. Rep. 428, 259–390 (2006), doi:10.1016/j.physrep.2006.03.001; Glazek, Wilson, PRL 89, 230401 (2002), erratum PRL 92, 139901 (2004) | INSPIRE recids 602538, 662213 and 583936; the arXiv pages of the last two | OK |
| Kaplan, Lee, Son, Stephanov, PRD 80, 125005 (2009), doi:10.1103/PhysRevD.80.125005; Kol, JHEP 10 (2006) 017, doi:10.1088/1126-6708/2006/10/017 | INSPIRE recids 821642 and 676109 | OK |
| Camps, Emparan, Haddad, JHEP 05 (2010) 042; Emparan, Izumi, Luna, Suzuki, Tanabe, JHEP 06 (2016) 117; Emparan, Rafecas-Ventosa, Way, JHEP 04 (2026) 034 | INSPIRE recids 849250, 1422195 and 3093279 (DOIs) | OK |
| Kovtun, Son, Starinets, PRL 94, 111601 (2005), doi:10.1103/PhysRevLett.94.111601; Amado et al., JHEP 02 (2014) 063; Schmitt, Lect. Notes Phys. 888, 1–155 (2015), doi:10.1007/978-3-319-07947-9 | INSPIRE recids 651094, 1245296 and 1288720 | OK |
| Yuwen, Joana, Wang, Cai, PRD 114, L081309 (2026), doi:10.1103/x8p6-4zwv; Rein, Rendall, Schaeffer, PRD 58, 044007 (1998); Olabarrieta, Choptuik, PRD 65, 024007 (2002) | INSPIRE recids 3173008, 469333 and 560433, and the arXiv pages | OK |
| Müller, Schäfer, EPJA 54, 30 (2018); Silveira, EPL 149, 49001 (2025), doi:10.1209/0295-5075/adae2f; Chavanis, EPJB 85, 229 (2012) | INSPIRE recids 1628075 and 2896111; the arXiv page of 1002.0291 | OK |
| Cooper, PR 104, 1189–1190 (1956); Bardeen, Cooper, Schrieffer, PR 108, 1175–1204 (1957); Thouless, Ann. Phys. 10, 553 (1960); Metzner, Vollhardt (1989); Ginzburg (1961) | search listings and the citing sources (Marsiglio et al. for Thouless; Wikipedia for Ginzburg) | UNVERIFIABLE here, cited as not read |

### Gap statement

- **Not read.** Cooper (1956), BCS (1957), Thouless (1960), Metzner–Vollhardt (1989), Ginzburg (1961) and a textbook
  account of Landau theory. The large-D holographic-superconductor follow-ups (arXiv:1502.03616, 2001.08358). The
  Efimov-and-Cooper-pairs paper (arXiv:1904.01939). Penrose's criterion (1960), which counts unstable plasma modes by
  the argument principle and surfaced only through lecture notes.
- **Partly read.** Larkin–Varlamov Sec. 5, Hara–Koike–Adachi's DSS section, Braaten–Hammer Secs. 5–8, Beekman et al.'s
  Chapter 5, and Yuwen et al. and the 2025 review beyond character 100000.
- **Channels.** INSPIRE misses condensed-matter journals, so the forward chains of Larkin–Varlamov, Marsiglio et al.
  and Schmitt were not run. There were no Google Scholar queries and no per-author sweeps.
- **Rounds.** Round 1 covered the six questions. Round 2 followed the INSPIRE chains and the mode-count lead, and added
  Marsiglio et al., Emparan–Rafecas-Ventosa–Way and the "three roads", so the search is not dry.

### Discrepancies and proposed text

- **Emparan–Herzog's fit of γ(D).** Their Sec. X.3 fits the D ≤ 14 values of Sorkin–Oren and Bland et al. by
  γ ≈ ½(1 − 1/D), or ½(1 − 1/(D+1)) at larger D. Against the double-double values both miss by 1.3×10⁻³ to 3.1×10⁻³ at
  D = 20–60, and their large-D deficit 1/(2D) is 0.66 of the computed asymptotic 0.758/(D − 2) (identity 3). This is an
  approximate published fit that the computed values leave by more than 10⁻³ from D = 20 on, not a disagreement
  with the repository's text. Proposed text for
  the README's "Earlier formulas", after the Sorkin–Oren sentence: "Emparan and Herzog's review fits the published
  values by γ ≈ ½(1 − 1/D) [RMP 92, 045005 (2020), Sec. X.3]; at D = 20–60 it misses the values here by 1.3–3.1×10⁻³,
  and its large-D deficit, 1/(2D), is two-thirds of the computed 0.758/(D − 2)." Its check is
  `I200-mac/identity_check.py`, item 3.
- **FULL-TEXT-UNREAD marks.** §1 and §6 mark Emparan–Herzog Sec. X.C and Rozali–Way beyond Sec. 2.3 as unread. Both are
  now read (X.C is Sec. X.3 in the arXiv numbering), and neither changes a grade. Emparan–Herzog stay P2, with no
  Stokes reading, no selection and no Δ(D). Rozali–Way stay P4 for C4 and C5: "The metric we have chosen cannot have
  the continuous or discrete self-similarity".
- **Yuwen et al.'s γ** at ϵ = 0 depends on the initial profile (0.37 and 0.28 at w = 1/3), where the radiation-fluid
  exponent is 0.3558 (Koike–Hara–Adachi; Maison). This is an inconsistency inside a source, recorded because it limits
  the Q6c verdict.
- **No novelty sentence** was added by this task. The strongest statement made is "not found in the sources searched".

### Recommended tasks

1. **Kol's merger at D = ∞: is its λ = 2 the weight of a symmetry?**
   - *What.* From Kol's ansatz (his Eqs. (2.3)–(2.4)), derive the double cone's perturbation equation in sympy, take
     n = D − 2 → ∞, and test whether the leading mode ε ∝ ρ^{−2} is generated by a symmetry of the D = ∞ equations, as
     Proposition 5's mode is by the shift of r².
   - *Why.* If it is, two gravitational thresholds share the mechanism behind γ∞ = 1/2 (identity 2), which bears on
     how robust Proposition 5's corollary is. If not, their common 2 is only the first-order limit of an indicial
     equation.
   - *Acceptance.* The derived indicial equation must be s² + (D−2)s + 2(D−2) = 0, reproducing Kol's Eq. (2.5) at
     three finite D to 10⁻²⁰ and so identity 1 from the ansatz rather than from his result; if not, the task stops. Then
     a yes or no on the symmetry, with the generator written out if yes, and the expansion λ = 2 + 4/n + 16/n² recovered
     from the derived equation.
   - *Depends on.* #200. Minutes on one core.
2. **Turning-point powers in the analyticity tests of Δ(D) and γ(D).**
   - *What.* Add n^{−1/3} and n^{−2/3} terms, one at a time, to the 1/D fits of README, "Is the period analytic in
     1/D?", through the planted-truth path first (`hp/planted_dinf.py`), then `hp/dd_fits_mp.py --mixed`.
   - *Why.* Emparan–Tanabe's large-D threshold carries n^{1/3} from an Airy zero at a turning point (their Eq. 2.42),
     and the tests so far tried other non-analytic terms only.
   - *Acceptance.* On planted data with an n^{−2/3} term of the size the real fits allow, the fit recovers its
     coefficient within 30% and shifts Δ∞ by the planted amount; if not, the real-data verdict is void. Then report the
     real-data coefficient and the shift of Δ∞, with the spread over fit choices named as such.
   - *Depends on.* #200. Under an hour on one core.
3. **Read the primary sources that did not open.**
   - *What.* Cooper (1956), BCS (1957), Thouless (1960), Metzner–Vollhardt (1989) and Penrose (1960), logged in §6.
   - *Why.* Q1 and Q3 rest on later accounts of the first four (Mariño–Reis, Polchinski, Marsiglio et al.). Penrose's
     argument-principle count, once read, would be the citation for MODE_COUNT.md's winding method.
   - *Acceptance.* Each is read in full and recorded. The task fails, and says so, if one of them changes a verdict
     above.
   - *Depends on.* #200.

## Addendum (2026-11-09, issue #221): Pollnau and Eichhorn's resonator work

**Question.** #198 found that Eq. (16) of EEG26b is, at δ = 0, a cavity's Airy distribution times cos θ, and that its
hump threshold q_c = 3 − 2√2 is the point where Pollnau and Eichhorn's Airy linewidth breaks down, their Eq. (118).
Issue #221 asks what else their line of work shares with this project:
- **Q1, line shapes and singularities.** Their split of the Airy distribution into Lorentzian pole pairs, Eqs.
  (99)–(108), and the breakdown at R₁R₂ = 17 − 12√2, against the profile's pole pairs, its decay rate as a pole
  distance and its hump threshold. Do they treat deformed line shapes, extra zeros or poles, or a branch point near a
  pole (#133, #216)?
- **Q2, thresholds.** A laser at threshold beside the critical solution's single unstable mode with γ = 1/λ
  (notes/MODE_COUNT.md) and #200's superconducting threshold.
- **Q3, method.** Their rederivation of the Schawlow–Townes linewidth from classical physics, beside this project's
  derivations.
- **Q4, their later work.** Part II and later parts, Ismail et al. (2016), their other resonator and threshold papers,
  and the works that cite them.

**How.**
- **Searches.** 11 web queries and 12 queries of the OpenAlex, Europe PMC, Unpaywall and INSPIRE APIs, all on
  2026-11-09, listed in §5.
- **Reads.** Pollnau–Eichhorn (2020) and Ismail et al. (2016) in full, Vujnović et al. (2026) through Sec. 6, and the
  records or abstracts of 10 more, listed in §6. Quotes and URLs are in the raw-data repository, folder `I221-mac/`,
  commit 4ecb5c2.
- **PDFs.** The two full texts came back from `WebFetch` as binary and were extracted page by page with macOS PDFKit.
  Ismail et al., which #198 could not open, is the published version deposited in KTH DiVA, found through Unpaywall.
- **Identities.** Six relations that tie the sources to Eq. (16) are *inferred* and *checked numerically* by
  `I221-mac/identity_check.py` (mpmath, 30 digits, exit 0). Its mutation makes all six fail (exit 1).
- **Numbers.** EEG26b's (q, δ) = (0.0551, 0.0985) come from their extrapolation of finite-D solutions. The tuned D = ∞
  profile's numbers (its first ratios, the [1/1] form of EEG_PROFILE.md §3.3) assume the selection rule, Conjecture 1
  of the math paper, and are marked *conditional*.
- **Verdict classes**, fixed before the search: a shared structure, named with the equations on both sides; an
  analogy only; nothing found in the sources searched.

### Closest works

| Work | Bears on | What it contains | What it does not contain |
|---|---|---|---|
| **M. Pollnau, M. Eichhorn**, Prog. Quantum Electron. 72, 100255 (2020), KITopen PDF, read in full | Q1–Q3 | Eq. (62): the Airy distribution integrated over one free spectral range is 1/(1 − R₁R₂e^{−2α ℓ}). Eq. (91): the reflected field (r₁ − r₂e^{−αℓ}e^{−2iϕ})/(1 − r₁r₂e^{−αℓ}e^{−2iϕ}), the direct reflection plus the cavity's leakage. Eqs. (99)–(108): the mode profile 2δ/(δ² + (2ϕ − 2πq)²) as a pole pair, summed with Σ 1/(x − q) = π cot πx to the Airy distribution, "over the intensity mode profiles ... rather than over the electric fields". Eqs. (113)–(119): Lorentzian and Airy finesse; Fig. 19, the Airy linewidth jumps to infinity "When the minimum of the Airy distribution crosses half its maximum". Eqs. (142)–(146): gain lowers the decay rate, 1/τ_L = 1/τ_c − cg, and Λ = 1/(1 − cgτ_c) diverges at threshold. Eq. (156): in a cw laser "the gain ... is smaller than the losses", by the spontaneous rate. Sec. 7.5: the four approximations that take their linewidth to Schawlow–Townes. | The word "pole" (the text never uses it), complex frequency, zeros beyond Eq. (94), branch points, a functional form of a frequency-dependent reflectivity, a growth law or build-up time above threshold. |
| **N. Ismail, C. C. Kores, D. Geskus, M. Pollnau**, Opt. Express 24, 16366 (2016), KTH DiVA, read in full | Q1 | Secs. 2–4: the lossless version of the above, with the cot sum in Appendix C. Sec. 5: reflectivities as "general functions of frequency, Ri(ν)", so τ_c(ν) becomes local, "thereby losing its meaning as the FWHM linewidth"; a numerical example with a multilayer mirror (98% at 300 THz, shown only in Fig. 9), where the nearest mode profile and the Airy distribution "become strongly asymmetric". The truncated mode sum converges like M⁻¹; per-mode Lorentzians with frozen widths leave an error that "would converge to a constant value". | A closed form for Ri(ν), complex frequency, poles, zeros, branch points. |
| **V. Vujnović, N. Kralj, M. Karuža**, Photonics 13, 721 (2026), Secs. 1–6 | Q1, Q4 | Cites Ismail et al. Poles of a cavity with internal reflectors as zeros of a reduced denominator, Eqs. (23)–(25); a one-pole form with a "self-energy", Eq. (29); a weak reflector's first-order complex pole shift, δω̃ = i(c/2L)ζ, whose imaginary and real parts are the frequency pulling and the linewidth change, Eqs. (39)–(41); the three-mirror denominator, Eq. (54); pole tracking by continuation, Eq. (56), which "applies to a simple pole". | Zeros of the response, branch points, non-geometric harmonic laws. Its Appendix D on non-simple poles was not read. |
| **Pollnau's other work since 2017** (60 OpenAlex records) and **Eichhorn's** (20) | Q4 | Counter-propagating modes ±q as independent modes (Opt. Lett. 43, 5033 (2018)); distributed phase shifts in distributed-feedback resonators (2018–2019); exact fields in Bragg mirrors by a recursive circulating-field method (2020); laser photon statistics with a beam-splitter output coupler (Eichhorn, Appl. Phys. B 128 (2022)). Abstracts only. | Part II, line-shape singularities, threshold laws. |

### The identities

*Inferred*, and *checked numerically* by `I221-mac/identity_check.py`; σ = ½ ln(1/q) and φ = θ + δ/2:
1. **Eq. (16) is the field-level Mittag-Leffler sum.** β̃ = (A*/2√q) Re[e^{−iδ/2} sec(φ + iσ)]. Expanded over the
   poles of sec, it is a sum over k of (−1)^{k+1}[cos(δ/2)(φ − c_k) − sin(δ/2)σ]/((φ − c_k)² + σ²), with
   c_k = (k + ½)π. So each pole pair is a Lorentzian of half-width σ, dispersive at δ = 0 and turned toward an
   absorptive one by the angle δ/2, and successive pairs alternate in sign. Pollnau–Eichhorn's Eq. (108) sums
   same-sign absorptive Lorentzians of the same half-width (their δ/2 is σ) through the cot series. The alternating
   series is the csc series, Σ(−1)^q/(x − q) = π/sin πx, and it describes the transmitted field itself:
   t₁t₂e^{−iϕ}/(1 − ρe^{−2iϕ}) = (t₁t₂/2i√ρ) Σ_q (−1)^q/(ϕ − πq − iσ). The coherent sum has the Airy shape as well,
   |Σ_q (−1)^q/(ϕ − πq − iσ)|² = (2σ/sinh 2σ) Σ_q 1/((ϕ − πq)² + σ²). So the cross terms between modes do not vanish
   but add the constant factor sinh(2σ)/2σ, 1 + O(σ²) at high finesse and 3.12 at EEG26b's q.
2. **The norm is the integrated Airy distribution.** ⟨β̃²⟩ = (A*²/2) A_circ,FSR with R₁R₂e^{−2αℓ} = q², which by their
   Eq. (62) is A*²/(2(1 − q²)), EEG26b's (S60), for every δ. EEG26b's A* = [2(1 − q²)𝒩₀]^{1/2} is this relation.
3. **Reading check of their Eqs. (114), (117) and (118).** Eq. (117) gives Δν_Airy/Δν_c = 1.001, 1.022, 1.132, 1.717 at
   R₁ = R₂ = 0.9, 0.6, 0.32, 0.172, the values of their Fig. 12, and the two thresholds are e^{−2π} = 0.001867
   (R = 4.32%) and 17 − 12√2 = 0.02944 (R = 17.2%).
4. **The hump threshold is the Airy breakdown only at δ = 0.** The Airy factor 1/D_q has min/max ((1 − q)/(1 + q))² for
   every δ, so it crosses ½, their Fig. 19 criterion, at q = 3 − 2√2 whatever δ is. The profile's second local maximum
   per half period appears where dβ̃/dθ has a double zero: at q_c = 3 − 2√2 for δ = 0, and at q_c = 0.21328, θ =
   −0.3565 (paper's gauge), for δ = 0.0985. The two criteria differ (half maximum against a turning point of cos θ
   times the Airy factor), and they meet at F = 1 only when δ = 0. EEG26b's q is 0.26 of q_c(0.0985).
5. **The one-zero [1/1] form is their two-path reflection, Eq. (91).** (1 + bu)/(1 + wu) = b/w + (1 − b/w)/(1 + wu), a
   direct term of weight b/w plus a round-trip train. Their reflection has b/w = 1/R₁ ≥ 1, the direct reflection
   dominating. The tuned profile's [1/1] (EEG_PROFILE.md §3.3: w = r₃, b = r₃ − r₁) has |b/w| = 0.0419 and
   arg(b/w) = −0.477 (*conditional*). So its zero is not a passive reflector's: in these terms the profile is a
   transmission train with a weak direct admixture, which is §3.3's "geometric tail ... plus a first ratio about 4%
   smaller" read as two paths.
6. **Gain moves the pole.** With the round-trip amplitude ρ_L = ρ_c e^{gℓ}, their spectral-coherence factor
   Λ = 1/(1 − cgτ_c) is σ_c/σ_L, the ratio of the passive and active pole distances, and their threshold, Λ → ∞, is
   ρ_L → 1, that is q → 1 in Eq. (16), where its poles reach the real axis.

At EEG26b's q the echo is a low-finesse cavity on both of their measures: F = 0.247 < 1, so the Airy linewidth is
undefined, and the Lorentzian finesse π/2σ = 1.084 is just above their Eq. (114) limit (#198).

### Verdicts

**Q1, line shapes and singularities: a shared structure for the undeformed line, the Mittag-Leffler expansion over one
pole pair per round-trip period. Nothing found for deformed lines, zeros or branch points.**
- **The shared structure.** Their Eqs. (99)–(101) and (107)–(108) on one side, and identity 1 on the other, are the
  same partial-fraction expansion over the lattice of longitudinal modes, at two levels. Theirs is the intensity, same
  sign, cot. Eq. (16) is a field, alternating, csc or sec, because the echo is antiperiodic (odd harmonics). The
  half-width of every term is σ on both sides, the decay rate per harmonic. The echo's δ, its time asymmetry, is the
  dispersive-to-absorptive mixing angle δ/2 of every term, which their absorptive Lorentzians do not have. Identity 2
  (the norm) and identity 4 (the threshold) are corollaries.
- **The threshold correspondence holds at δ = 0 only.** #198's statement, which EEG_PROFILE.md §2 makes at δ = 0, is
  right as stated. At EEG26b's δ the hump threshold moves to 0.21328 while the Airy breakdown stays at 0.17157
  (identity 4), so the coincidence is one of the δ = 0 family, not of the cavity.
- **Deformed line shapes.** Ismail et al., Sec. 5, the source #198 could not open, treats frequency-dependent
  reflectivity only numerically, with a local decay time τ_c(ν). It gives no form for Ri(ν) and no poles, zeros or
  branch points; Pollnau–Eichhorn's p. 24 repeats its conclusion. Propagation loss again only rescales the round-trip
  ratio, R₁R₂ → R₁R₂e^{−2αℓ}, so the line keeps Eq. (16)'s [0/1] form.
- **Extra zeros.** Their reflected field, Eq. (91), is the one-zero form, and identity 5 places the tuned profile
  outside the passive range (*conditional*). Extra poles come from internal reflectors (Vujnović et al., Eq. (54)), a
  rational function of higher degree, which #198 already matched to #133's [L/N] family. With meromorphic
  reflectivities such cavities stay meromorphic, so they cannot make the branch point of #133 and #216 (*inferred*).
- **A branch point near a pole.** None of the sources read has one. Vujnović et al.'s pole continuation, Eq. (56), is
  stated for simple poles, and its non-simple case (Appendix D) was not read.

**Q2, thresholds: an analogy only. The laser threshold is a bifurcation, like #200's superconducting threshold.**
- **The laser threshold** is the active mode's pole reaching the real axis (identity 6). Below it Λ is finite. Their
  cw laser never reaches it, since the spontaneous rate keeps the gain below the losses (Eq. (156)). Above it the
  mode grows, Λ < 0, a regime they call "temporally unsustainable" and treat only as transient (Sec. 7.3). Its rate
  passes through zero at threshold, as the superconducting rate does at T_c (#200, identity 5).
- **The collapse threshold** is the stable manifold of a saddle whose one unstable mode keeps a finite rate, λ = 2.08 at
  D = 30 (MODE_COUNT.md) and λ → 2 as D → ∞ (numerical evidence; a growth rate of the critical solution only given
  Conjecture 1). p − p* sets the mode's amplitude, not its rate. No source read gives the laser counterpart of
  γ = 1/λ, a build-up time ∝ ln(1/|p − p*|)/λ: Pollnau–Eichhorn have no build-up law, and #198's cavity saddle of
  Gomila et al. remains the closest optical analogue.
- **In Eq. (16)'s terms** the threshold would be q → 1. EEG26b's q = 0.055 is far below it, so nothing in the echo is
  near a threshold of this kind (*inferred*). The single unstable mode and the profile's pole pairs are different
  objects: one is a growth rate in τ, the other a singularity of the profile in complex θ.
- Their Sec. 6.2 recalls Blaquière's comparison of the maser with "a nuclear reactor in a subcritical, critical, or
  supercritical state". That shares the vocabulary of critical collapse, and the source was not read.

**Q3, method: an analogy only.**
- **Their move.** A linewidth attributed to quantum noise is rederived as the decay rate of the active mode, a pole
  distance, from a classical rate balance. The Schawlow–Townes formula is then recovered by four named approximations.
  Earlier, a known discrepancy (the Airy linewidth exceeding the Lorentzian one) is explained as the overlap of
  neighbouring modes in their sum, not as an approximation (Sec. 3.5, against Svelto).
- **The parallel here.** EEG_PROFILE.md §2 reads EEG26b's fitted "damping constant" q as a pole distance: the strip
  of analyticity equals the decay rate per harmonic. That is the same move, a fitted rate explained by the location of
  a pole. They verify the Airy sum numerically (31 modes in their Fig. 14, 6 × 10⁶ in Ismail et al.), without
  planted truth or a mutation.
- **No tool to adopt.** Their physics claims about the phase of stimulated emission and about quantum theories of
  the linewidth are outside this project. Responses to them were not read, so this review takes no position on them.

**Q4, their later work: Part II not found. The closest later work is a pole-based treatment of composite cavities,
with nothing on branch points.**
- **Part II.** Pollnau–Eichhorn promise it twice (Sec. 2.2 on counter-propagating modes; Sec. 10 on the factor of two
  near threshold). Four web searches and Pollnau's OpenAlex record (works with "spectral coherence" in the title)
  find only Part I.
- **Their own later work** (abstracts only) moves to distributed-feedback resonators and Bragg mirrors, mode counting
  in a Fabry–Pérot resonator, laser photon statistics, and a statistical principle for bosons. None is about the
  analytic structure of a line shape or about a threshold law.
- **Citing works.** OpenAlex lists 43 for Part I and 305 for Ismail et al., 16 of them with a line-shape word in the
  title. Vujnović et al. (2026) is the closest. It gives the first-order complex pole shift of a weak internal
  reflector and continuation of the poles. The rest are reflection Airy distributions, Fano devices, analytic
  (Hilbert-transform) spectra and laser engineering, by title or abstract.

### Citation chains (OpenAlex, 2026-11-09)

- **Forward from Pollnau–Eichhorn** (W3010732843): 43 records, listed in `I221-mac/search_log.md`. None was opened in
  full. By title, the nearest are Atvars (2021, abstract read), Khurgin–Noginov (2021) on the laser threshold, and a
  degenerate coherent perfect absorber (Science, 2022), which are titles only.
- **Forward from Ismail et al.** (W2461253794): 305 records, filtered by title to 16. Vujnović et al. was read through
  Sec. 6, and He–Lu–Zhao (2019) and Zhou et al. (JLT 43) as abstracts.
- **Their own works**: Pollnau (A5031372095), 60 records since 2017; Eichhorn (A5060333217), 20 resonator or linewidth
  records since 2016.
- **INSPIRE** has no record of this line of work (`a Pollnau`: 0), so no INSPIRE chain exists.
- **Backward from Pollnau–Eichhorn** for the decomposition: Koppelmann [51] and Bayer-Helms [52], whose exactness they
  quote, and Remmert [54] for the cot series, all *(unverified)*. Suter–Dietiker, Appl. Opt. 53, 7004 (2014), proposed
  the Lorentzian finesse earlier [58] *(unverified)*.

### References checked

| Entry | Checked against | Verdict |
|---|---|---|
| Pollnau, Eichhorn, Prog. Quantum Electron. 72, 100255 (2020), doi:10.1016/j.pquantelec.2020.100255 | the KITopen record and the PDF's running footer; OpenAlex W3010732843 | OK. The PDF says "Available online 9 March 2020", and the KITopen record "published online 11.08.2020" |
| Ismail, Kores, Geskus, Pollnau, Opt. Express 24(15), 16366–16389 (2016), doi:10.1364/OE.24.016366 | the published PDF's header in KTH DiVA (diva2:948682) and Europe PMC (PMID 27464090) | OK (upgrades #198's PARTIAL) |
| Vujnović, Kralj, Karuža, Photonics 13(8), 721 (2026), doi:10.3390/photonics13080721 | the MDPI article page and OpenAlex | OK |
| Ismail, Kores, Geskus, Pollnau, Proc. SPIE 10090, 1009011 (2017), doi:10.1117/12.2252740 | OpenAlex (title, DOI) and search listings; the SPIE page was empty | PARTIAL |
| Eichhorn, Appl. Phys. B 128(10) (2022), doi:10.1007/s00340-022-07897-6; He, Lu, Zhao, Opt. Express 27(13), 17876 (2019), doi:10.1364/OE.27.017876; Atvars, JOSA B 38(10), 3116 (2021), doi:10.1364/JOSAB.419993; Zhou, Fu, Chen, Tsai, Jun, J. Lightwave Technol. 43(3), 1007–1016, doi:10.1109/JLT.2024.3485574; Pollnau, Opt. Lett. 43, 5033–5036 (2018), doi:10.1364/OL.43.005033 | OpenAlex records (authors, volume, issue, pages, DOI); Opt. Lett. also Pollnau–Eichhorn's ref. [1] | PARTIAL: Eichhorn's article number and Zhou et al.'s year *(unverified)* |
| Koppelmann, Progress in Optics 7 (1969); Bayer-Helms, Z. Angew. Phys. 15, 330–338 (1963); Remmert, *Theory of Complex Functions* (Springer, 1998); Suter, Dietiker, Appl. Opt. 53, 7004 (2014); Blaquière, C. R. Acad. Sci. 255, 3141 (1962) | Pollnau–Eichhorn's and Ismail et al.'s reference lists only | UNVERIFIABLE here, cited as not read |

### Gap statement

- **Not read.** Part II, which was not found. The appendices and references of Vujnović et al. The SPIE paper of 2017
  and the Pollnau–Ismail chapter of 2018, which repeat the 2016 paper by their abstracts and titles. The S-matrix-pole
  treatments of the laser threshold that surfaced in a search (Stone's group; Beenakker, arXiv:0904.1432). Koppelmann
  and Bayer-Helms. Responses to Pollnau–Eichhorn's claims about quantum theories of the linewidth.
- **Channels.** OpenAlex for the forward chains, since INSPIRE does not index this line. Google Scholar was not reached.
  Of the 43 and 305 citing records, 4 were opened, one in part and three as abstracts; the others rest on titles.
- **Rounds.** Round 1 covered the four questions and the two named papers. Round 2 followed the OpenAlex chains and
  read the closest citing work. The search is not dry for Q1's branch point, since no optical source on a pole
  merged with a logarithmic branch has surfaced in #198 or here.

### Discrepancies and proposed text

- **No discrepancy** with the repository's text was found. The issue's phrase "its hump threshold q_c = 3 − 2√2, which
  is the same point" holds at δ = 0, as EEG_PROFILE.md §2 states it; at EEG26b's δ the two separate (identity 4).
- **#198's Svelto pointer resolved.** #198 noted that #172 recorded Wikipedia's citation of Svelto's *Principles of
  Lasers*, 5th ed., as ch. 4.5.1, and that Pollnau–Eichhorn cite it as ch. 5.3. They cite both: [18], ch. 4.5.1,
  pp. 142–146, for the round-trip-decay derivation and the approximate Airy linewidth, and [19], ch. 5.3,
  pp. 169–171, for Svelto's account of the Airy–Lorentzian difference. Neither passage was checked against the book.
- **Ismail et al.** is now read, and #198's Q1 verdict stands: no closed form for a frequency-dependent reflectivity,
  and no poles, zeros or branch points.
- **Proposed text** for notes/EEG_PROFILE.md §2, after (PF): "**(SEC) A secant, and its pole series** (*checked
  numerically*). With σ = ½ ln(1/q) and φ = θ + δ/2, β̃ = (A*/2√q) Re[e^{−iδ/2} sec(φ + iσ)]. Its Mittag-Leffler
  series is an alternating sum of Lorentzians of half-width σ centred at (k + ½)π − δ/2, each dispersive at δ = 0 and
  turned toward an absorptive one by δ/2. Pollnau and Eichhorn sum same-sign absorptive Lorentzians of the same width
  to the Airy distribution [Prog. Quantum Electron. 72, 100255 (2020), Eqs. (99)–(108)]; the alternation here comes
  from the odd harmonics." And after the hump threshold: "At δ = 0.0985, q_c = 0.21328; the Airy factor's half-maximum
  breakdown stays at 3 − 2√2 for every δ." Both checks are raw `I221-mac/identity_check.py`, items 1 and 4.
- **No novelty sentence** was added by this task. The strongest statement made is "not found in the sources searched".

### Recommended tasks

1. **Put the pole-series and threshold identities into `forms_check.py`.**
   - *What.* Add identity 1 (the secant form and its alternating pole series), identity 2 (the norm as the integrated
     Airy distribution) and identity 4 (q_c(δ) against the δ-independent Airy breakdown) to
     `solver/eeg_profile/forms_check.py`, each with its own mutation, and q_c(0.0985) to EEG_PROFILE.md §2.
   - *Why.* They are the shared structure of Q1, and §2 is where a reader of the profile looks for them.
   - *Acceptance.* forms_check.py passes, and each new mutation (the sign alternation dropped, R₁R₂ = q, δ set to 0)
     makes its check fail. q_c(0.0985) from the double-zero solve and from a direct count of extrema on a grid agree
     to 10⁻⁵, or the task stops.
   - *Depends on.* #221. Minutes on one core.
2. **Subtract the pole series from the tuned profile and measure what remains.**
   - *What.* Fit the nearest pole pair's location and residue, subtract its full Mittag-Leffler series (identity 1,
     with the fitted σ, δ and residue) from the tuned harmonics, and fit the remainder's harmonics to
     w_∞^k k^{−p}(a + b ln k). Run it first on `rational_fit.py`'s branch plant and on its meromorphic plant.
   - *Why.* EEG_PROFILE.md §8.5 reads a pole with a weaker logarithmic branch at the same point from a ν⁻³ law of the
     ratios. Subtracting the pole series leaves the branch alone, so its exponent and coefficient can be measured
     directly, for #150 and #216.
   - *Acceptance.* On the branch plant the remainder's planted exponent and coefficient come back within 5%. On the
     meromorphic plant the remainder falls geometrically, with no power law. If either fails, the real-data numbers
     are void. Then report p and a for the tuned profile, *conditional* on Conjecture 1, with the spread over the
     fitted harmonic windows named as such.
   - *Depends on.* #133, #216, #221. Under an hour on one core.
3. **Read what did not open.**
   - *What.* Vujnović et al.'s Appendices A–D (non-simple poles) and references; the SPIE paper of 2017 and the
     Pollnau–Ismail chapter of 2018; the S-matrix-pole papers on the laser threshold that surfaced (Stone's group;
     Beenakker, arXiv:0904.1432), logged in §6.
   - *Why.* Q1's branch-point verdict and Q2's threshold verdict rest partly on sources read through abstracts.
   - *Acceptance.* Each is read and recorded. The task fails, and says so, if one of them contains a branch point at a
     cavity pole, a closed form for a frequency-dependent reflectivity, or a growth or build-up law at a laser
     threshold that the verdicts above miss.
   - *Depends on.* #221.

## Addendum (2026-11-12, issue #527): Newton's method at singular and nearly singular roots, against #499's wall

**Question.** What does the prior work on Newton's method at singular and nearly singular roots, and on the
Lyapunov–Schmidt reduction of a system to its weak subspace, say about #499's findings at the D 242.5 wall, and which
corrector does it support? Notation as in #499: J = F′(z0) at the corrector's start z0, V and U its four weak right and
left singular vectors, X the strong complement of span(V), B = UᵀJV (singular values σ₁…σ₄), Q = UᵀF″(V·, V·) and
T = UᵀF‴(V·, V·, V·) the second and third derivatives projected on the weak left directions, and a the weak
coefficients of Newton's first move. The findings are numerical evidence (#499, comments of 2026-11-11 17:53 UTC to
2026-11-12 00:34 UTC):
- **F1.** Newton's first move lies on span(V), share 1.0 with 8.5e-4 of it elsewhere; σ₁…σ₄ = 2.5e-27…7.9e-26 at
  D 242.36 and ‖J‖ ≈ 3e34.
- **F2.** Q is below the differences' resolution (pure truncation, Q(h) = 6.3e60 h², bounded by 6e12 at h = 1e-24),
  while T ≈ 1.6e33 agrees across h to 3e-18.
- **F3.** The cubic reduced system B(c − a) + T(c, c, c)/6 = 0 has one real root near the start, at |c| = 0.45–0.54 |a|.
  It solves the actual weak residual on z0 + Vc to under 1%; the other three roots are artefacts of the truncation.
- **F4.** With the weak part placed on that root, newton_od is still refused. The strong-row residual that the weak move
  leaves, ½F″(Vc*, Vc*) ≈ 2e-26, is the suspected coupling.

**How.**
- **Searches.** 24 web searches on 2026-11-12, and record queries of the Crossref, zbMATH Open and Semantic Scholar APIs
  (the last gave no abstracts).
- **Read in full.** Griewank's thesis (1980), Decker, Keller and Kelley (1983, the published PDF in CaltechAUTHORS),
  Deuflhard (1974, the GDZ scan), Keller's TIFR lectures (the Internet Archive's copy of 2025-06-24; the TIFR link
  returns 404), Kuznetsov (1999, §1–5, CWI repository), Dallas and Pollock (2023, arXiv v4), and Fischer, Izmailov and
  Solodov (2019, the preprint of 2017-09-04), and §4.3 of the p-regularity survey arXiv:2501.07671.
- **Records or reviews only.** The SIAM, AMS, Springer, Elsevier and DTIC pages refused the fetch (403 or a login
  redirect). The other works below are recorded from Crossref's deposited metadata, zbMATH reviews and what the full
  texts above say about them, marked as such.
- **Text channel.** The PDFs were downloaded with curl and their text extracted with macOS PDFKit, or with the Vision
  framework's OCR for scans (Deuflhard 1974; DKK 1983's theorem statements, read in both extractions). Quotes are from
  that text and were not compared with the page images. Obvious OCR errors were corrected by hand ("newe" to "new"),
  and others may remain.
- **Inferences** are marked *inferred*. Every theorem read is proved for an exactly singular F′(x*); none treats a root
  with a nonzero smallest singular value, except Decker and Kelley (1985, review only) and remarks in Griewank's thesis.

### Closest works

| Work | Bears on | What it contains | What it does not contain |
|---|---|---|---|
| **A. O. Griewank**, *Analysis and modification of Newton's method at singularities*, PhD thesis, Australian National University (June 1980), read in full | F1–F4, design 1 | **Order and regularity.** A singularity has order k when the derivatives projected on the singular equations, P∇^q f(x*), vanish for q ≤ k and P∇^{k+1}f(x*) does not (Thm 1.6 (ii)); it is regular when B(t) = (1/k!)P∇^{k+1}f(x*)t^k restricted to the null space N is nonsingular for some t ∈ N (§2.1). **Rates.** From a star-like domain, ρ_{j+1}/ρ_j → k/(k+1) (Lemma 2.2), and the residual falls by k/(k+1) (Lemma 3.2). **Line searches.** "the usual line search conditions of stabilised Newton methods (e.g. Goldstein test [23]) will always be met by the full Newton step during the final approach to a regular singularity. However it was found in [24] that such modifications can slow down the iteration considerably before the final pattern has been established" (p. 94). **Corrected steps.** Reddien's corrected step leads "to a point x′ much closer to the solution x* than x_{j+1} = g(x_j) but ... the subsequent Newton step from x′ tended to be disadvantageous. In our framework this means that x′ can lie outside W and may even belong to the singular set" (p. 96). **Acceleration.** The two-point iteration y_{i+1} = λg(g(y_i)) − (λ−1)g(y_i), λ ∈ (1, k+1), is Q-linear, and Q-superlinear as λ_j → k+1 (Thm 3.5, Cor. 3.6); at k = 2 "with fixed λ=2.8 converges quite nicely with Q-factor ≈ 0.044" on his test problem (p. 112). **Nearly singular.** "Once the residual ‖f‖ is of the same magnitude as the smallest singular value of the Jacobian at the solution, Newton's method is naturally superior" (p. 103). **Bordering.** "At higher order singularities the condition (4.60) cannot be satisfied so that the Jacobian of the overdetermined system f = 0, Z = 0 has at x* linearly dependent columns" (p. 150). | Irregular singularities ("not considered in this thesis", Preface); a theory for nonzero σ at the root; the strong rows' curvature acting back on the weak rows; an acceptance test like newton_od's. |
| **D. W. Decker, H. B. Keller, C. T. Kelley** (DKK), *Convergence rates for Newton's method at singular points*, SIAM J. Numer. Anal. 20 (1983) 296–314, read in full | F1, F2, F4, design 1 | "the convergence of the Newton iterates to the root is linear rather than quadratic" (abstract). **Blocks.** With E = N ⊕ X, F′(x) = A + B + C + D (2.3)–(2.4); F′(x) is invertible iff the Schur complement D̂ = D − CA⁻¹B is invertible on N (Thm 2.6). The orders a, b, c, d of the blocks' first Taylor terms, barred when every argument lies in N (3.3)–(3.5), fix the leading weak operator: H = D̄_d̄ if d̄ < b̄ + c̄, D̄_d̄ − C̄Â⁻¹B̄ if d̄ = b̄ + c̄, −C̄Â⁻¹B̄ if d̄ > b̄ + c̄ (3.10). Regions W(ρ, θ, m) = {‖P_X x̃‖ ≤ θ‖P_N x̃‖^m} (3.1). **Rates.** Thm 5.1 (d = 1): the N-error ratio tends to 1/2. Thm 5.9: if d = d̄ ≤ c and D_d is nonsingular for all P_N x̃ ≠ 0, Newton converges from W(ρ, θ, 1) with N-error ratio d/(d+1) (5.11); Example 2 (d = 2) tabulates R_i → 0.6667. **Acceleration.** Thm 7.4 (two Newton steps, then a step of d+1 times the Newton correction; assumes d = d̄ ≤ c, b ≥ min(2, d), (7.5)) and Thm 7.27 (y = x − F′(x)⁻¹F(x), x⁺ = y − (d+1)F′(y)⁻¹F(y); assumes b ≥ 2, c ≥ d = d̄ ≥ 2, (7.5)): quadratic convergence of the N-error. | Nearly singular roots; a rate theorem for d̄ = b̄ + c̄; line searches. |
| **G. W. Reddien**, *On Newton's method for singular problems*, SIAM J. Numer. Anal. 15 (1978) 993–996 | F2 | Not read. Griewank (p. iii): convergence "from within the intersection of some cone with some ball, provided x* is a regular first order singularity". DKK: "convergence, with overall linear rate 1/2, for the first problem was known previously [14]". | (unread) |
| **G. W. Reddien**, *Newton's method and high order singularities*, Comput. Math. Appl. 5 (1979) 79–86 | F2 | Not read. DKK (p. 305): a result like Thm 5.9 "was derived in Reddien [15] but under the additional restrictions that dim (N) = 1", with a lower bound on F^{(p+1)} and the X-order "(p+1) reduced to 2". | (unread) |
| **D. W. Decker, C. T. Kelley**, *Newton's method at singular points. I*, SIAM J. Numer. Anal. 17 (1980) 66–70; *II*, 17 (1980) 465–471; *Convergence acceleration for Newton's method at singular points*, 19 (1982) 219–229 | F2, design 1 | Not read. DKK: its Thm 5.1 (rate 1/2) is "a result from [2]" (I); II treats d = b = c = 1 with d̄ = 2 in W(ρ, θ, 2) (p. 302); Thm 7.4 generalizes "a modified scheme of [6]" (Griewank's thesis). | (unread) |
| **D. W. Decker, C. T. Kelley**, *Expanded convergence domains for Newton's method at nearly singular roots*, SIAM J. Sci. Stat. Comput. 6 (1985) 951–966 | F1, F3 | zbMATH review (B. Döring) only: Newton "when the derivative of F is nearly singular at a zero"; "there is a larger than expected domain of attraction for the Newton iterates", "but that convergence appears to be only linear in most of this domain"; "A modification of Newton's method is given that improves this slow convergence." | Whether its class allows a vanishing quadratic term, and the modification itself (unread). |
| **A. Griewank**, *On solving nonlinear equations with simple singularities or nearly singular solutions*, SIAM Rev. 27 (1985) 537–563 | design 1 | zbMATH review (E. L. Allgower) only: Newton near a regular singular zero of order k, extrapolation, overrelaxation, bordering ("The bordering method has principally been used for simple singularities") and quadratic models after Frank and Schnabel, tested on a tubular reactor problem. | (unread) |
| **A. Griewank, M. R. Osborne**, *Analysis of Newton's method at irregular singularities*, SIAM J. Numer. Anal. 20 (1983) 747–773 | F2 | Record only (zbMATH keywords "irregular singularities", "divergence", "chaotical convergence behaviour"). Griewank's thesis: such cases "lead to very irregular behaviour of the Newton iteration even if the singularity is balanced" (p. 151). | (unread) |
| **M. Dallas, S. Pollock**, *Newton–Anderson at singular points*, Int. J. Numer. Anal. Model. 20 (2023) 667–692, arXiv:2207.12334v4, read in full | F2 | Restates DKK's setting with D̂_N(x) = P_N f″(x*)(P_N(x − x*), P_N ·) and the error expansion e_k + w_{k+1} = ½P_N e_k + T_k P_R e_k + O(‖e_k‖²) (3); D̂_N "fails to be invertible for all P_N(x−x*) ≠ 0 if dim N > 1 and odd". §7: the order d is the least d with P_N f^{(d+1)}(x*)(x − x*)^d ≠ 0, and P_N(e_k + w_{k+1}) = d/(d+1) P_N e_k + … (Lemma 7.1); depth-one Anderson acceleration with γ-safeguarding converges with a factor below d/(d+1) when dim N = 1 (Thm 7.1). | High order with dim N > 1; nearly singular roots. |
| **R. B. Schnabel, P. D. Frank**, *Tensor methods for nonlinear equations*, SIAM J. Numer. Anal. 21 (1984) 815–843; **D. Feng, P. D. Frank, R. B. Schnabel**, *Local convergence analysis of tensor methods for nonlinear equations*, Math. Program. 62 (1993) 427–459 | designs | Schnabel–Frank not read (SIAM and DTIC refused; read later: Addendum 2026-11-12, issue #531). Feng–Frank–Schnabel, zbMATH review (Z. Wang) only: on "problems where the Jacobian at the root has a null space of rank one", the iterates converge "two or three-step Q-superlinearly to the solution with Q-order 3/2", "while standard methods converge linearly with constant converging to 1/2". | A null space of dimension above one; a vanishing second-order term on it. |
| **P. Deuflhard**, *A modified Newton method for the solution of ill-conditioned systems of nonlinear equations with application to multiple shooting*, Numer. Math. 22 (1974) 289–315, GDZ scan read in full | F4, design 2 | The damped Newton method "is extended in such a way as to apply to the solution of ill-conditioned systems of nonlinear equations, i.e. systems having a "nearly singular" Jacobian at some iterate" (abstract). The natural level function, scaled by J(x_k)⁻¹ (2.8), gives the monotonicity test on the simplified Newton correction with the old Jacobian (4.1)–(4.2). Rank strategy (4.7): when the test fails for every λ_k in [λ_min, 1], "reduce the pseudo-rank of the Jacobian by one, compute the new correction Δx_k from (2.16), and try once more"; the reduced method is Newton for "the reduced mapping PF(Px)", the dropped components frozen (4.8). (4.10): "Start with initial pseudo-rank of the Jacobian less than maximum rank. In the course of the iteration increase the rank gradually." | Convergence to a root whose dropped equations must also be solved; rates at singular roots; a test with the new Jacobian. |
| **P. Deuflhard**, *Newton Methods for Nonlinear Problems: Affine Invariance and Adaptive Algorithms*, Springer Series in Computational Mathematics 35 (2004; 2011 printing) | F4, #655 | Not read. Author's table of contents (zib.de/userpage/deuflhard/pub/contentsnewton.pdf, read 2026-11-13): §2.1 Error Oriented Algorithms, 2.1.1 Ordinary Newton method (p. 45); §3.2 Residual Based Descent (p. 125); §3.3 Error Oriented Descent (p. 134); §5.1.2 Affine covariant feasible stepsizes (p. 242), 5.1.3 Adaptive pathfollowing algorithms (p. 245). Crossref lists the chapters "Systems of Equations: Local Newton Methods" (pp. 45–107), "Systems of Equations: Global Newton Methods" (109–172) and "Least Squares Problems: Gauss-Newton Methods" (173–231). ZIB's page of the book's codes: NLEQ_ERR implements §3.3.3, a global Newton method with an error-oriented criterion and an adaptive trust region; NLEQ2 has a rank strategy "slightly different from Section 3.3.3", and its header reads "Damped affine invariant Newton method with rank-strategy", with a QR decomposition "with subcondition estimation, rank decision and computation of the rank-deficient pseudoinverse". | (the text, including its restricted monotonicity test and its treatment of rank deficiency, is unread) |
| **H. B. Keller**, *Lectures on Numerical Methods in Bifurcation Problems*, TIFR Lectures on Mathematics and Physics 79 (Springer, 1987), read in full | F2, F3, design 2 | Ch. 1, Example 2: −u³ + λ₁u + λ₂ = 0 has three real roots on one side of the fold λ₁³/27 = λ₂²/4 (1.17), a pitchfork at λ₂ = 0, and "The fold has a cusp at the origin". §5.12: the algebraic bifurcation equations a₁₁α² + 2a₁₂αβ + a₂₂β² = 0, a₁₁ = ψᵀG_uu φφ. §5.13: near a simple bifurcation point "there is a full conical neighbourhood ... in which F_X(Y,s) is nonsingular", and Newton converges from it. Method III (Lyapunov–Schmidt): u = u₁(σ) + ε(φ + v), ψᵀv = 0, with a scalar equation h(s, ε, v) = 0 for the left-null component (5.30). §4.11: the bordering algorithm, valid when A and the bordered matrix are nonsingular, and a variant for singular A. Method V (perturbed bifurcation) and §5.27 (fold following for −ξ³ + λξ + τ = 0). | Newton's rates at singular points; reduced equations with a vanishing quadratic term beyond the scalar examples. |
| **Yu. A. Kuznetsov**, *Numerical normalization techniques for all codim 2 bifurcations of equilibria in ODE's*, SIAM J. Numer. Anal. 36 (1999) 1104–1124, §1–5 read | F2, F4, design 2 | §5, the cusp: a simple zero eigenvalue with Aq = 0, Aᵀp = 0, ⟨p, q⟩ = 1, and the reduced equation ẇ = bw² + cw³ with b = ½⟨p, B(q, q)⟩, B and C the second and third derivatives. When b = 0, "c = (1/6)⟨p, C(q,q,q) − 3B(q, A^INV B(q,q))⟩", where A^INV B(q, q) is found "by solving the nonsingular (n+1)-dimensional bordered system" (the idea credited to Keller, 1977). | A null space of dimension above one; a nearly singular A; an iteration (the coefficients are computed at a known point). |
| **A. Fischer, A. F. Izmailov, M. V. Solodov**, *Local attractors of Newton-type methods for constrained equations and complementarity problems with nonisolated solutions*, J. Optim. Theory Appl. 180 (2019) 140–169, preprint read | F2 | 2-regularity in a direction v: "the p×p-matrix Φ′(ū)+ΠΦ′′(ū)[v] is nonsingular", equivalently "there exists no nonzero u∈ker Φ′(ū) such that Φ′′(ū)[v, u] ∈im Φ′(ū)"; under it Newton-type methods have a star-like domain of attraction. Same line, records only: Izmailov, Kurennoy, Solodov, Math. Program. 167 (2018) 355–379; Fischer, Izmailov, Solodov, *Unit stepsize for the Newton method close to critical solutions*, Math. Program. 187 (2021) 697–721, whose search listing says it couples Newton "with a linesearch technique for globalization that locally accepts unit stepsize". | Any result without 2-regularity, which Q = 0 excludes in every direction (*inferred*). |
| **E. Bednarczuk, O. Brezhneva, K. Leśniewski, A. Prusińska, A. Tret'yakov**, *Towards nonlinearity. The p-regularity theory. Applications and developments*, arXiv:2501.07671v1 (2025), §4.3 read | designs | §4.3.2: the p-factor Newton method x_{k+1} = x_k − (F′ + P₁F″h + … + P_{p−1}F^{(p)}[h]^{p−1})⁻¹(F + P₁F′h + … + P_{p−1}F^{(p−1)}[h]^{p−1}), with projectors built from Im F′(x̄) and a direction h for which the p-factor matrix is nonsingular; quadratic convergence from a ball (Thm 4.16, quoted from Szczepanik, Prusińska and Tret'yakov 2012, not read). | Nearly singular roots: the projectors are those of an exactly singular F′(x̄). |

### #499's findings against the literature

| Finding | Prior work that predicts or explains it | Not predicted by any source read |
|---|---|---|
| **F1**, the first move on span(V) | **Explained.** At a singular root the error along N falls linearly while the X-error falls at higher order (DKK §1, (5.18)–(5.19)); after the first steps "the iterates are essentially confined to the one-dimensional nullspace" (Griewank, p. 149, of his case dim N = 1). At a nearly singular start the weak part of a Newton correction is the weak residual over σ (*inferred*, SVD algebra), and Deuflhard (1974, §1) names rounding at a nearly singular Jacobian as what forces tiny damping factors. | The move's size, a rounding-level weak residual \|Ba\| ≈ 1e-55 over σ (*inferred* arithmetic), and win2's floor of 1.3e-30 to 2e-30 for the first move at any a. |
| **F2**, Q unresolved, T ≈ 1.6e33 | **Classified, not predicted.** A vanishing projected second derivative with a nonvanishing third is a singularity of order 2 (Griewank, Thm 1.6), d̄ = 2 (DKK (3.5)), a high-order singularity (Reddien 1979) and a root of order d = 2 (Dallas–Pollock §7). In the reduced equation it is the cusp, b = ½⟨p, B(q, q)⟩ = 0 (Kuznetsov §5; Keller, Ch. 1). It rules out 2-regularity in every direction (Fischer–Izmailov–Solodov's definition), so the theory of critical solutions does not apply. At an exactly singular root of this order the N-error falls by d/(d+1) = 2/3 per step (DKK Thm 5.9 and Example 2; Griewank, Lemma 3.2), not by the 1/2 of a first-order root. | Why Q vanishes here. Also, the reduced cubic coefficient is not T alone (next section). |
| **F3**, one real root at about half the move | **Partly.** In one dimension B(c − a) + Tc³/6 = 0 is Keller's −ξ³ + λξ + τ = 0 with λ = −6B/T and τ = 6Ba/T (*inferred*). It has three real roots only when 4λ³ > 27τ² (Keller (1.17)), which needs λ > 0, that is B and T of opposite sign. So one real root is the same-sign side of the cusp, and the pitchfork that #499 considered and dropped is the other side (*inferred*, scalar model). Newton's step from c = 0, the reduced cubic's inflection point where the weak Jacobian is smallest (B), overshoots the root (*inferred*). With κ = \|T\|\|a\|²/(6\|B\|) = 1.6–3.5 from #499's numbers, κx³ + x − 1 = 0 gives c*/a = 0.52–0.62, against the measured 0.45–0.54 (*inferred*). | The four-dimensional tensor case; a start at the reduced cubic's inflection point (every convergence region read is a cone or star about the root). |
| **F4**, refused after the weak-first step | **Explained in kind.** (i) Griewank's account of Reddien's corrected steps (p. 96) is the same observation: a step that lands much closer to the root along N is followed by a poor Newton step, because the point "can lie outside W". The weak-first point has its N-error removed and its X-error (the strong residual of 2e-26 over the strong singular values) left, so it lies outside every region W(ρ, θ, m) of DKK (3.1), and no theorem read covers the next step (*inferred*). (ii) The coupling has a name: the term C̄Â⁻¹B̄ of DKK's leading weak operator (3.10), and −3⟨p, B(q, A^INV B(q, q))⟩ in Kuznetsov's cusp coefficient. F″(v, v) ≈ 1e33 in the strong rows makes b̄ = 1, so this term is absent only if the mixed weak-left curvature UᵀF″(v, x), with v ∈ span(V) and x ∈ X, vanishes (*inferred* from (3.10) and Kuznetsov §5). #499's T and its root check use the affine subspace z0 + Vc, which does not see it. (iii) Griewank (Lemma 3.2): line searches accept the full step in the final approach to a regular singularity, and slow the iteration before that pattern sets in. | The size of the coupling term. newton_od's acceptance test (the correction at the trial with its own Jacobian) is analysed in no source read; Deuflhard (1974) analyses the old-Jacobian test. |

### What the theorems assume, against #499's B, Q and T

- **Exact singularity.** Every rate theorem read assumes F′(x*) singular. Here σ₁ = 2.5e-27 at z0, and the weak block's
  Jacobian at the root is about ½T(c*, c*, ·) ≈ 1.6e-26 (#499, 00:34 UTC). The singular theory can describe the
  iteration only where the cubic term dominates the linear one, |c| ≫ √(2σ/|T|) ≈ 1.8e-30 for σ₁ and 1.0e-29 for σ₄
  (*inferred*). Below that the reduced root is regular and Newton is quadratic, as Griewank says for nearly singular
  roots (p. 103). #499's first moves, |a| = 0.8–1.3e-29, lie at this crossover, where neither regime's theory holds
  (*inferred*; σ is from D 242.36 and T from D 242.5146, which changes these scales by about 10%). The accepted
  attempt's four linear steps before quadratic convergence fit that picture, but #499 showed the factor per step to be
  the line search's λ.
- **Q.** Order 2 needs the whole weak-left second derivative to vanish: Griewank's order k = 2 needs P∇²f(x*) = 0, and
  DKK's d = 2 needs P_N F″(x*)(x̃, P_N ·) = 0 for every x̃, so the mixed block UᵀF″(x, v), x ∈ X, as well. #499 resolved
  only the weak–weak block Q. Its bound, 6e12 at h = 1e-24, is far above the size at which Q would change the reduced
  equation at the root's scale: ½Q(c, c) is below Bc and below T(c, c, c)/6 at |c| ≈ 5e-30 only if |Q| ≪ 1e3
  (*inferred*). The root check of F3 bounds Q along one direction only.
- **T.** Regularity needs ½T(t, t, ·) nonsingular on span(V) for some direction t (Griewank) or every direction (DKK
  Thm 5.9). This is unmeasured; the single real root is consistent with it and does not show it.
- **B, and the strong rows.** F″(v, v) ≈ 1.9e33 lies in the strong rows (#499, 17:53 UTC, which stands), so DKK's b and
  b̄ are 1. The acceleration theorems need b ≥ 2.

### Corrector designs from the literature

**Design 1: overrelaxed Newton at an order-2 singular root** (DKK Thms 7.4 and 7.27; Griewank Thm 3.5, Cor. 3.6).
- *Iteration.* y = x − F′(x)⁻¹F(x), x⁺ = y − 3F′(y)⁻¹F(y) (DKK with d = 2), or y⁺ = λg(g(y)) − (λ − 1)g(y) with
  λ → 3, g the Newton map (Griewank with k = 2).
- *Claim, proved there.* Quadratic convergence of the N-error (DKK (7.29)); Q-linear convergence whose factor falls as
  λ → k+1, superlinear for λ_j → k+1 (Griewank), with a Q-factor of 0.044 at λ = 2.8 on his k = 2 test problem.
- *Assumptions against #499.* **Exact singularity: fails** (B is not zero), and an overrelaxation by 3 overshoots once
  |c| reaches the crossover above (*inferred*). Griewank advises reverting to Newton "when the rounding errors become
  significant or the solution turns out to be only nearly singular" (p. 102). **b ≥ 2: fails**, since F″(v, v) lies in
  the strong rows. Q = 0 with the mixed block: unmeasured. T(t, t, ·) nonsingular for every t: unmeasured. A start in a
  cone W(ρ, θ, 1) about the root: #499's starts lie at the reduced cubic's inflection point instead (*inferred*).
- *Verdict.* Not applicable as stated: two assumptions fail on #499's data.

**Design 2: a Lyapunov–Schmidt corrector** (Keller's Method III and bordering algorithm; DKK Thm 2.6; Kuznetsov §5;
Deuflhard's (4.8) and (4.10)).
- *Iteration.* For given weak coordinates c, solve the strong rows for w ∈ X with c held, which is Newton on
  Deuflhard's reduced mapping with the weak components frozen. Then take a Newton step on the four-dimensional reduced
  map g(c) = UᵀF(z0 + Vc + w(c)). Its Jacobian is the Schur complement D − CA⁻¹B on span(V) (DKK Thm 2.6), formed by a
  bordered solve (Keller §4.11; Kuznetsov (4.6)). g is evaluated with the full F, so no Taylor model of it is needed.
  With Q = 0 its cubic coefficient is T − 3S, S(c, c, c) = UᵀF″(Vc, A^INV P_X F″(Vc, Vc)) (Kuznetsov §5, extended from
  one null vector to four, *inferred*). Deuflhard's rule (4.10), to start at a reduced pseudo-rank and raise it, orders
  the work the same way: strong rows first, weak rows after.
- *Claim.* Each part is quadratic where Newton–Kantorovich applies (Keller §2.23–2.24): the strong solve when the
  theorem's bound holds for A = P_X J P_X on X, whose smallest singular value is σ₅, and the reduced step near a root
  where g′(c*) is nonsingular. No source read proves convergence of the nested iteration as a whole (*inferred*).
- *Assumptions against #499.* **A gap after σ₄ = 7.9e-26:** σ₅ is not in #499, unmeasured. **g′(c*) nonsingular:** its
  T part is about 1.6e-26, six times σ₁, so the reduced root is regular unless the term 3S cancels it (*inferred*;
  S unmeasured). **Q:** g needs no Q, since it is evaluated directly. **Accuracy:** g must resolve |Ba| ≈ 1e-55 while
  the strong rows carry 1e-26 during the inner solve, well within octo-double's 1e-125 relative (*inferred*).
  **Start:** from c = 0 the reduced step meets the inflection again (g′ = B); from c = a, Newton's own first move,
  g′ is 20–50 times σ₁ (*inferred*).
- *Verdict.* No measured quantity contradicts it, and two assumptions are unmeasured. It differs from #499's weak-first
  step in one point: the weak equation is solved on z0 + Vc + w(c), with the strong rows solved, not on z0 + Vc. That
  is where the term S acts.

**Not candidates.** Tensor methods: Feng, Frank and Schnabel analyse a rank-one null space at a first-order root (their
baseline rate is 1/2), while #499's weak subspace is four-dimensional with a vanishing quadratic term, which a
second-order tensor model cannot represent (*inferred*). Bordering with a singularity condition fails at higher-order
singularities by Griewank's own statement (p. 150) and imposes an exact singularity that the root does not have. The
p-factor Newton method with p = 3 assumes an exactly singular F′(x̄) and its image; it was not checked further.

### References checked

| Entry | Checked against | Verdict |
|---|---|---|
| Griewank, PhD thesis, ANU (1980) | the PDF's title page (on R. P. Brent's ANU page, not the university repository) | OK |
| Decker, Keller, Kelley, SIAM J. Numer. Anal. 20(2), 296–314 (1983), doi:10.1137/0720020 | Crossref; the published first page (CaltechAUTHORS record zs4er-99k51) | OK |
| Reddien, SIAM J. Numer. Anal. 15(5), 993–996 (1978), doi:10.1137/0715064 | Crossref; zbMATH 0397.65042 | OK (bibliographic) |
| Reddien, Comput. Math. Appl. 5(2), 79–86 (1979), doi:10.1016/0898-1221(79)90061-0 | Crossref; zbMATH 0436.65032 | OK (bibliographic); DKK's list dates it 1980 |
| Decker, Kelley: 17(1), 66–70 (1980), doi:10.1137/0717009; 17(3), 465–471 (1980), doi:10.1137/0717039; 19(1), 219–229 (1982), doi:10.1137/0719012 | Crossref; zbMATH 0428.65037 for part I | OK (bibliographic) |
| Decker, Kelley, SIAM J. Sci. Stat. Comput. 6(4), 951–966 (1985), doi:10.1137/0906064 | Crossref; zbMATH 0597.65057 | OK (bibliographic) |
| Griewank, SIAM Rev. 27(4), 537–563 (1985), doi:10.1137/1027141 | Crossref; zbMATH 0598.65026 | OK (bibliographic) |
| Griewank, Osborne, SIAM J. Numer. Anal. 20(4), 747–773 (1983), doi:10.1137/0720050 | Crossref; zbMATH 0525.65025 | OK (bibliographic) |
| Dallas, Pollock, Int. J. Numer. Anal. Model. 20(5), 667–692 (2023), doi:10.4208/ijnam2023-1029 | Crossref; the arXiv page (journal reference) | OK |
| Schnabel, Frank, SIAM J. Numer. Anal. 21(5), 815–843 (1984), doi:10.1137/0721054 | Crossref; zbMATH 0562.65029 | OK (bibliographic) |
| Feng, Frank, Schnabel, Math. Program. 62, 427–459 (1993), doi:10.1007/BF01585177 | Crossref; zbMATH 0796.65069 (review through the MaRDI portal) | OK; MaRDI's date of 13 October 1994 disagrees, the deposited metadata is used |
| Deuflhard, Numer. Math. 22, 289–315 (1974), doi:10.1007/BF01406969 | the scan's first page, "Numer. Math. 22, 289-315 (1974)"; EuDML 132271 gives 289–316 | OK |
| Deuflhard, *Newton Methods for Nonlinear Problems*, Springer Ser. Comput. Math. 35 (2004); 2011 printing doi:10.1007/978-3-642-23899-4 | Crossref (the 2011 printing and its chapters); ZIB's NLEQ2 header for the 2004 edition | PARTIAL: the 2004 edition's DOI *(unverified)* |
| Keller, *Lectures on Numerical Methods in Bifurcation Problems*, TIFR Lectures on Math. and Phys. 79, Springer (1987) | zbMATH 0656.65063 (1987, IV+160 pp., ISBN 3-540-18367-1); the PDF's front matter (©TIFR 1986, ISBN 3-540-20228-5, 140 pages) | OK; MINOR: the two ISBNs and page counts differ |
| Kuznetsov, SIAM J. Numer. Anal. 36(4), 1104–1124 (1999), doi:10.1137/S0036142998335005 | Crossref; the CWI copy's first page | OK |
| Fischer, Izmailov, Solodov, J. Optim. Theory Appl. 180(1), 140–169 (2019), doi:10.1007/s10957-018-1297-2; Izmailov, Kurennoy, Solodov, Math. Program. 167(2), 355–379 (2018), doi:10.1007/s10107-017-1128-5; Fischer, Izmailov, Solodov, Math. Program. 187, 697–721 (2021), doi:10.1007/s10107-020-01496-z | Crossref; zbMATH 1470.65102 for 2021 | OK (bibliographic); the 2019 paper's content is from its 2017 preprint |
| Bednarczuk et al., arXiv:2501.07671v1 (2025) | the arXiv PDF's header | OK (preprint); the source of its Thm 4.16, Szczepanik, Prusińska, Tret'yakov (Schedae Informaticae, 2012), *(unverified)* |

### Gap statement

- **Not read.** Reddien 1978 and 1979; Decker and Kelley 1980 (I, II), 1982 and 1985; Griewank 1985; Griewank and
  Osborne 1981 and 1983; Kelley and Suresh 1983 and Kelley 1986 (records found, not entered above); Schnabel and Frank
  (read later: Addendum 2026-11-12, issue #531)
  1984; Feng, Frank and Schnabel 1993; Fischer, Izmailov and Solodov 2021 (read later: Addendum 2026-11-12, issue
  #531); Deuflhard's book; Allgower and Georg's
  *Introduction to Numerical Continuation Methods* (SIAM Classics 45, 2003, record only). Reviews and the full texts'
  accounts of them stand in, which is the residual risk.
- **The closest unread work** is Decker and Kelley (1985), on nearly singular roots with a modified Newton method. Its
  class and its modification could change design 2's standing.
- **Rounds.** Round 1 covered the issue's list. Round 2 went forward from DKK and Dallas–Pollock (Reddien 1979, Kelley
  1986, critical solutions, p-regularity) and to numerical normal forms (Kuznetsov 1999) for the reduced cubic
  coefficient. The search is not dry: no source read treats a nearly singular root whose reduced quadratic term
  vanishes.
- **Update (#531).** Schnabel and Frank (as their 1983 report) and Fischer, Izmailov and Solodov (2021) are now read,
  and the other works of this list are recorded as not obtained, in the addendum of issue #531 below.
- **Update (#528).** At #499's two D 242.5146 starts, 3max|S| = max|T| to four digits and max|T − 3S|/max|T| =
  1.6×10⁻¹⁹. With the strong rows solved, the reduced map is affine and its root is Newton's first move
  (notes/REDUCED_CUBIC.md). Design 2's "g′(c*) nonsingular" holds, with g′ = B.

### Discrepancies and proposed text

- **#499's T is not the reduced cubic coefficient.** With Q = 0 the reduced equation's cubic coefficient is T − 3S
  (Kuznetsov §5; DKK (3.10)). #499's T, its h-independence and the root check hold for the map c ↦ UᵀF(z0 + Vc) on the
  affine subspace. They do not yet show the root of the reduced equation, where the strong rows are solved. Reported,
  not changed.
- **Rate 1/2 or 2/3.** Issue #527's "linear convergence at rate 1/2 near a double root" is the first-order case, Q ≠ 0.
  With Q = 0 the classical rate is 2/3 (DKK, Example 2). #499 found the factor 1/2 to be the line search's λ, so neither
  classical rate has been observed.
- **Q's bound.** #499's reading that the weak nonlinearity is cubic rests, away from the root's direction, on the
  h-scan, whose bound on Q (6e12) is about 6 × 10⁹ times the 1e3 at which Q would change the reduced equation at
  |c| ≈ 5e-30 (*inferred*).
- **Citation details.** DKK's list dates Reddien's high-order paper 1980 (Crossref and zbMATH: 1979). MaRDI dates
  Feng–Frank–Schnabel 1994 (Crossref and zbMATH: 1993). Keller's lectures carry two ISBNs.
- **REF_CHECK.md, Deuflhard 1974.** Its content is now read from the scan: the natural monotonicity test with the old
  Jacobian, (4.1)–(4.2), and the rank strategy, (4.7) and (4.10). Proposed: replace "the content ... from the abstract
  only" in that row with a pointer to this addendum.
- **Proposed text** for the wall's write-up: "A vanishing Q = UᵀF″ with T = UᵀF‴ ≠ 0 makes the weak singularity one of
  order 2 [Griewank 1980; Decker, Keller and Kelley 1983], whose reduced equation is the cusp normal form [Keller 1987,
  Ch. 1; Kuznetsov 1999, §5]. At an exactly singular root of this order Newton's error along the null space falls by
  2/3 per step. The accelerations proved for it assume that the strong rows of F″ vanish along the null space [Decker,
  Keller and Kelley 1983, Thms 7.4 and 7.27], which F″(v, v) ≈ 1e33 rules out here."
- **No novelty sentence** was added by this task.

### Recommended tasks

1. **Measure the composite term of the reduced cubic.**
   - *What.* At the two D 242.5146 starts of #499 (accepted a 0.0078125, refused a 0.03125), form
     w_jk = A^INV P_X F″(v_j, v_k) by a bordered solve, then S = UᵀF″(v_i, w_jk) by central differences checked
     between h and h/10, symmetrized, and compare 3‖S‖ with ‖T‖. Evaluate the reduced map
     g(c) = UᵀF(z0 + Vc + w(c)), w(c) from a strong Newton solve at fixed c, at c = a and at #499's root c*.
   - *Why.* The literature's reduced cubic coefficient is T − 3S, and #499's measurements see only T. This decides
     whether the weak-first refusal is the coupling (F4).
   - *Acceptance.* S agrees between h and h/10 to 1e-2, or is bounded below its truncation. Control: w replaced by 2w
     must change g(c*) by the amount S predicts, to 1e-2. If 3‖S‖ < 1e-2‖T‖ and |g(c*)| < 1e-2|Ba|, the coupling is
     not this term and the refusal needs another cause; otherwise the cubic with T − 3S has a root c** with
     |g(c**)| < 1e-2|Ba|, or the task reports that it has none.
   - *Depends on.* #499 (`hp/dz0_weak.py`, `hp/weak_corrector.py`).
2. **A/B the Lyapunov–Schmidt corrector (design 2).**
   - *What.* Strong solve with span(V) frozen, then Newton on the four-dimensional g(c) from c = a, on win2's refused
     start D 242.5146 → 242.5459 (a 0.03125), with newton_od on the same system as the control.
   - *Why.* It is the design whose assumptions the data do not contradict.
   - *Acceptance.* First a planted system with a known cubic reduced root (planted σ, T and S, the same code path)
     converges to that root to 1e-3 relative, and its mutation, w set to 0, must fail to reach it. Then the real start
     converges below 1e-60 where newton_od is refused, or the task reports where it stops.
   - *Depends on.* Task 1, and σ₅ from task 3.
3. **Check the order-2 assumptions on the measured tensors.**
   - *What.* (a) σ₅ against σ₄ at z0. (b) The minimum over 1000 random unit t ∈ span(V) of σ_min/σ_max of the 4×4
     matrix ½T(t, t, ·). (c) Q at h down to 1e-29, where the truncation 6.3e60 h² falls below 1e3, and the mixed block
     UᵀF″(x, v) for a few strong directions x (task 1 gives the one that matters).
   - *Why.* They decide whether the weak singularity is regular of order 2 in Griewank's and DKK's sense, so that
     their rates apply away from the crossover, or irregular (Griewank and Osborne 1983).
   - *Acceptance.* A planted tensor with a known singular direction must show the zero in (b). (c) passes when Q(h) and
     Q(h/10) agree to 1e-2 or the truncation constant c h² stays below 1e3.
   - *Depends on.* #499.
4. **Read what did not open.**
   - *What.* Decker and Kelley (1985), Griewank (1985), Reddien (1979), Schnabel and Frank (1984), Deuflhard's book
     §3.3, Fischer, Izmailov and Solodov (2021), Allgower and Georg ch. 8.
   - *Why.* Design 2's standing and the F4 verdict rest partly on reviews.
   - *Acceptance.* Each is read and recorded. The task fails, and says so, if one of them analyses a corrector for a
     nearly singular root whose reduced quadratic term vanishes that the designs above miss.
   - *Depends on.* #527.

## Addendum (2026-11-12, issue #531): the near-singular Newton works #527 could not open

**Question.** What do the seven works that #527 saw only through records and reviews prove or propose for Newton's
method at or near a singular root, and does any of them analyse a corrector for a nearly singular root whose reduced
quadratic term vanishes, which #527's designs miss? Notation as in #527's addendum above (J, V, U, X, B, Q, T, a, S).
Since #527, #529 resolved Q at h = 10⁻³¹ (largest entry 5.4×10⁴ and 2.75×10⁴) and found σ₅ at least 1.2×10⁶ above σ₄
(notes/LARGE_D_WALL.md, "The octo-double wall near D 232–242").

**How.**
- **Searches.** 21 web searches on 2026-11-12, and record queries of Crossref, OpenAlex, Semantic Scholar and zbMATH
  Open (whose API returns the full review texts).
- **Read.** Fischer, Izmailov and Solodov (2021), the published text on Solodov's page (pages.cs.wisc.edu), in full.
  Schnabel and Frank as their report CU-CS-243-83 (April 1983, CU Scholar record np193b00z), in full; it is the
  journal paper's preprint, and the journal text was not compared. Standing in for Allgower and Georg's ch. 8: their
  *Numerical path following* (Handbook of Numerical Analysis 5, 1997), preprint of August 1994 from Georg's page
  (Wayback copy of 2010-06-16), §8.3 and §24. For its account of Griewank (1985), the passages of Mannel,
  arXiv:2111.12393v4 (2022), that cite it.
- **Not obtained.** Decker and Kelley (1985), Griewank (1985), Reddien (1979), Deuflhard's book and Allgower and
  Georg's book. SIAM and AMS returned 403, ScienceDirect a bot check (OpenAlex lists Reddien 1979 as free to read
  there), CORE 403, scholar.archive.org a session check, fatcat timed out, and DTIC showed a maintenance page. Kelley's
  NCSU publication list (Wayback copy of 2024-04-19) links no PDFs, and Georg's page offers only the book's programs.
  Copies of Deuflhard's chapter 3 and of Allgower and Georg's book appeared in search results only on a university
  library proxy and on a shadow-library mirror, and were not used.
- **Text channel.** PDFKit for the two typeset PDFs, Vision OCR for the report's scan. Quotes are from that text, not
  compared with the page images.

### The seven works

| Work | Read | Bears on | What it contains | What it does not contain |
|---|---|---|---|---|
| **D. W. Decker, C. T. Kelley**, *Expanded convergence domains for Newton's method at nearly singular roots*, SIAM J. Sci. Stat. Comput. 6 (1985) 951–966 | not obtained | F1, F3, design 2 | zbMATH 0597.65057 (B. Döring), whole review: for F from a Banach space into itself, "Newton's method for the approximate solution of the equation (*) F(x)=0 when the derivative of F is nearly singular at a zero of (*). They show that there is a larger than expected domain of attraction for the Newton iterates but that convergence appears to be only linear in most of this domain. A modification of Newton's method is given that improves this slow convergence. Two examples are considered: A 2×2 system and a discretized version of the Chandrasekhar H-equation." No text read describes it further: the "[DK85]" of Mannel (arXiv:2111.12393) is their Broyden paper, SIAM J. Numer. Anal. 22 (1985) 566–574. | Unknown: its class of near singularity, whether the reduced quadratic term may vanish, the modification, and any rate. |
| **A. Griewank**, *On solving nonlinear equations with simple singularities or nearly singular solutions*, SIAM Rev. 27 (1985) 537–563 | not obtained | F2, F4, designs 1 and 2 | zbMATH 0598.65026 (E. L. Allgower), whole review: a regular singular zero x* of order k; "a theorem is given characterizing the behavior of Newton's method near x* if the order of the singularity is k", which "makes it possible to empirically estimate k", motivating Richardson extrapolation; overrelaxation; bordering, "f(x)−λr=0 where rank (∇f,r)=n near x* and an appropriate normalizing equation (2) γ(x)=0. Since the singularity is thereby unfolded, one has that Newton's method converges locally quadratically to any zero-point of the resulting bordered map F(x,λ)", "principally used for simple singularities (although extensions to higher singularities can be formulated too)"; quadratic models h(s) = f(x) + Df(x)s + r sᵀBs after Schnabel and Frank; tests on an 80-point tubular reactor, where "If a regular solution is indeed present, then the bordering method yields very rapid convergence." Read texts' accounts: Newton converges along a single null direction at ratio 1/2 ([8, Thm 2.1] in Fischer, Izmailov and Solodov 2021), the doubled Newton step converges at ratio 1/4 ([8, Thm 4.1], there), a "simple singularity" is a regular first-order one with dim N = 1 ([Gri85, (2.7)] in Mannel), and its 1983 preprint's quadratic model is "locally 2-step q-superlinearly convergent" at rank n−1 using "information about the singularity in F′(x*) that would not be available to general purpose nonlinear equations solvers" (Schnabel and Frank, §7). | Visible only in outline: its treatment of nearly singular solutions, bordering for dim N > 1 or order 2, and the strong rows' curvature. |
| **G. W. Reddien**, *Newton's method and high order singularities*, Comput. Math. Appl. 5 (1979) 79–86 | not obtained | F2 | zbMATH 0436.65032 has no review. Only DKK's and Griewank's accounts (#527's row above). Schnabel and Frank's list also dates it 1980. | (unread) |
| **R. B. Schnabel, P. D. Frank**, *Tensor methods for nonlinear equations*, SIAM J. Numer. Anal. 21 (1984) 815–843 | report CU-CS-243-83, in full | designs | Abstract: "general purpose methods intended especially for problems where the Jacobian matrix at the solution is singular or ill-conditioned". **Model.** M_T(x_c + d) = F(x_c) + F′(x_c)d + ½Σ_{k≤p} a_k(s_kᵀd)² (3.13), the term of least Frobenius norm that interpolates F at p ≤ √n past iterates (3.3), (3.5), Thm 3.2. **Solve.** Algorithm 4.1 reduces the model to q quadratic equations in p unknowns and n − q linear ones; "when the Jacobian is singular, the effect of the tensor algorithm usually is to isolate this rank deficiency as the linear term in a small system of quadratic equations" (§4). A line search on ‖F‖₂, with the Newton or a Levenberg–Marquardt step as fallback (Alg. 5.2). **Tests.** At rank n−1 Newton's ratio tends to 0.5 and the tensor method's last ratio is about 0.01 (Table 6.6); the gains are smaller at rank n−2 (Tables 6.3, 6.4). **Limits stated.** "It would be very helpful to obtain local convergence results for our tensor algorithm applied to singular problems" (§7); for a null space of dimension m > 1 the term must carry "((m²+m)/2) n-vectors of information" and "our method does not seem to interpolate enough information" (§7); for minimization at a singular Hessian "an approximation not to the third but to the fourth derivative matrix is necessary to speed convergence. This is because the projection of the third derivative onto the null space of the Hessian must be zero at such a minimizer" (§7). | Any convergence proof; nearly singular roots in theory; a third-order term; curvature between span(s_k) and its complement, since the term depends on d only through the s_kᵀd. |
| **P. Deuflhard**, *Newton Methods for Nonlinear Problems: Affine Invariance and Adaptive Algorithms*, Springer Ser. Comput. Math. 35 (2004), §3.3 | not obtained | F4 | zbMATH 1056.65051 (W. C. Rheinboldt): affine covariant, contravariant and conjugate algorithms "controlled by error norms, residual norms, and energy norms", globalization including "Newton's method with damping strategies", and "augmented systems for determining selected critical points". Table of contents (the publisher's pages, GBV copy): §3.3 Error Oriented Descent, p. 134, with 3.3.1 General level functions, 3.3.2 Natural level function (138), 3.3.3 Adaptive trust region strategies (145), 3.3.4 Inexact Newton-ERR methods (152); "Adaptive rank strategies" are §4.3.5 (p. 215), under Gauss–Newton methods; §5.3 Computation of Simple Bifurcations (p. 263). | (the text, so its monotonicity tests and its treatment of rank deficiency stay unread) |
| **A. Fischer, A. F. Izmailov, M. V. Solodov**, *Unit stepsize for the Newton method close to critical solutions*, Math. Program. 187 (2021) 697–721 | in full | F2, F4, designs 1 and 2 | **Setting.** Φ twice differentiable with Φ″ Lipschitz at a singular, possibly nonisolated, solution ū, and 2-regular in some v̄ ∈ ker Φ′(ū): B(v) = ΠΦ″(ū)[v] restricted to ker Φ′(ū) is nonsingular, Π the projector onto (im Φ′(ū))⊥. **Line search.** Algorithm 1 backtracks on ‖Φ(u + αv)‖ ≤ (1 − σα)‖Φ(u)‖ (12). Thm 1: from a starlike set U whose excluded directions are those where 2-regularity fails in v or π(v), with σ ∈ (0, 3/4), the unit step is accepted for all large k and the iterates converge at ratio 1/2 along a null direction. **Where full steps are refused.** Lemma 2: the unit step is accepted where ‖u₁ − ū₁‖ ≥ Γ̄‖u₂ − ū₂‖² (any σ < 1) or ‖u₁ − ū₁‖ ≤ γ̄‖u₂ − ū₂‖² (σ < 3/4), u₁ the component on (ker)⊥ and u₂ on ker; between lies the "troublesome" set W (29), with points arbitrarily close to ū, which the iterates leave after finitely many steps (Lemma 5). Example 3 enters W in one step, "caused solely by the presence of the mixed term u₁u₂ in the second component", and "entering W can be avoided if, say, the restriction of ΠΦ″(ū)[u⁰] on (ker Φ′(ū))⊥ is identically zero". **One step from a strong start.** Lemma 7: from u⁰ = ū + tv, "u⁰ + v⁰ = ½tπ(v) + O(t²)" (37), with π(v) = v₂ + B(v)⁻¹ΠΦ″(ū)[v, v₁] (6); Lemma 8: if v ∉ ker the unit step is accepted for small t. Both assume 2-regularity in v only (and π(v) ≠ 0 for Lemma 7). Lemma 1 (4): the (ker)⊥ error after a step is O(‖ΠΦ″(ū)[u − ū, u₁ − ū₁]‖) + O(‖u − ū‖³). **Q = 0.** Example 5, Φ = (u₁(u₁² + u₂), u₂(1 + u₂)), "is not 2-regular at ū in any direction from ker Φ′(ū)"; Newton converged in all 100 runs, the trailing full steps making up 94.4–100% of each run (Table 1), and extrapolation gave "no accelerating effect". | Nearly singular roots; any theorem without 2-regularity; higher-order singularities (Example 5 is numerical only); an acceptance test other than the residual norm. |
| **E. L. Allgower, K. Georg**, *Numerical Continuation Methods: An Introduction*, Springer Ser. Comput. Math. 13 (1990), ch. 8 "Detection of Bifurcation Points Along a Curve", pp. 75–90 | not obtained; their 1997 chapter read in its place | F4, design 2 | From *Numerical path following* (1994 preprint), whose "philosophy and notation ... will be that of our book": a simple bifurcation point has dim ker H′(ū) = 2 and ē*H″(ū) on that kernel with one positive and one negative eigenvalue (24.1). The proof of Thm 24.1 is a Lyapunov–Schmidt reduction: the strong rows H₂(u₁, u₂) = 0 give u₂ = φ(u₁) by the implicit function theorem (24.3), and b(u₁) = H₁(u₁, φ(u₁)) = 0 "is called the bifurcation equation" (24.4), with φ′(ū₁) = 0 and b″(ū₁) = ∂₁²H₁(ū). The augmented determinant changes sign there (Thm 24.2). "Keller [1977] has shown that for sufficiently small steplength h, the predictor point will fall into the cone of attraction of the Newton corrector ... See also Allgower and Georg [1990, Lemma (8.1.16)]", and "it is necessary to obtain a good approximation of the Jacobian at least once at the predictor point since otherwise the local convergence of the Newton corrector iterations cannot be guaranteed when jumping over a simple bifurcation point. This is explained in Allgower and Georg [1990, p. 84]." Branching by perturbation, H(u) = d (§24.1), and Newton on a minimally extended system whose 2×2 matrix is M_ij = ψ*H″(u)[v_i, v_j] (Algorithm 24.1). | Ch. 8 itself; a singular b″ (a vanishing reduced quadratic term); rates; nearly singular roots other than the perturbed equation H(u) = d. |

### Against #530 and #499's F4

- **Verdict.** No work read analyses a corrector for a nearly singular root whose reduced quadratic term vanishes, so
  the task's fail condition is not met by any text read. Fischer, Izmailov and Solodov's theorem and Allgower and
  Georg's bifurcation algorithm both need a nonsingular reduced second derivative (2-regularity, and b″ nonsingular),
  and Schnabel and Frank prove nothing. The check is incomplete: Decker and Kelley (1985) and Griewank (1985), the two
  works whose titles name nearly singular roots, are not obtained, and their reviews leave this case open.
- **F4's feedback, at an exactly singular root.** Fischer, Izmailov and Solodov's (37) specializes, for a start error tx
  with x in X, to π(x) = B(x)⁻¹ΠΦ″(ū)[x, x], which lies in ker Φ′(ū) (*inferred*). So a Newton step from a point with no
  weak error removes the strong error and makes a weak one of the same order t, through their B(x), which in #499's
  notation is the weak-left curvature with one strong argument, the 4×4 matrix UᵀF″(x, V·). That is #499's weak-first
  observation (the next step lies on the weak directions), and their Example 3 names the same mixed term as what sends
  an iterate into the set where the residual test refuses full steps. Lemmas 7 and 8 assume 2-regularity in the start
  direction only, which for x in X is the nonsingularity of that mixed block, not of Q (*inferred*). Neither covers a
  nonzero σ or newton_od's test.
- **Design 2.** Allgower and Georg's bifurcation equation b(u₁) = H₁(u₁, φ(u₁)) is design 2's reduced map g(c), with
  the strong rows solved for fixed weak coordinates. Because c is held during the strong solve, the regeneration in
  (37) does not act inside it; it enters only through g, where it is the term S (*inferred*). Schnabel and Frank's
  Algorithm 4.1 orders the solve the same way inside a model, but its second-order term has no curvature between
  span(s_k) and the rest, so it cannot carry S, and with dim N = 4 a quadratic term needs 10 n-vectors and a cubic one
  20 (*inferred*, their count (m² + m)/2 extended to third order). Their remark on minimizers, that a vanishing
  projected derivative calls for the next one, gives the same reason a second-order model cannot capture T
  (*inferred*, by analogy).
- **Design 1.** Unchanged: the accelerations need the unit step to be accepted (Fischer, Izmailov and Solodov, §3), and
  on their Example 5, where 2-regularity fails, extrapolation gave no gain.
- **2-regularity is open again (discrepancy, reported).** #527's F2 row says that Q = 0 "rules out 2-regularity in every
  direction". #529 has since resolved Q, so whether the 4×4 matrix Q(t, ·) is nonsingular for some t in span(V) is open
  and measurable. If it is, the exactly singular theory to compare with is the first-order one of Fischer, Izmailov
  and Solodov (ratio 1/2, unit steps for σ < 3/4), not order 2 (*inferred*). Not changed in #527's text.

### References checked

| Entry | Checked against | Verdict |
|---|---|---|
| Decker, Kelley, SIAM J. Sci. Stat. Comput. 6(4), 951–966 (1985), doi:10.1137/0906064 | Crossref; zbMATH 0597.65057; Kelley's publication list (Wayback 2024-04-19) | OK (bibliographic) |
| Griewank, SIAM Rev. 27(4), 537–563 (1985), doi:10.1137/1027141 | Crossref; zbMATH 0598.65026; reference [8] of Fischer, Izmailov, Solodov (2021) | OK (bibliographic); Schnabel and Frank cite its 1983 Southern Methodist University preprint, not seen |
| Reddien, Comput. Math. Appl. 5(2), 79–86 (1979), doi:10.1016/0898-1221(79)90061-0 | Crossref; zbMATH 0436.65032 | OK (bibliographic); MINOR: Schnabel and Frank's list dates it 1980, as DKK's does |
| Schnabel, Frank, SIAM J. Numer. Anal. 21(5), 815–843 (1984), doi:10.1137/0721054; report CU-CS-243-83 (April 1983) | Crossref; the report's title page (CU Scholar np193b00z) | OK; content from the report |
| Deuflhard, *Newton Methods for Nonlinear Problems*, Springer Ser. Comput. Math. 35 (2004), xii+424 pp., ISBN 3-540-21099-7 | zbMATH 1056.65051; the table of contents (GBV) | OK (bibliographic); neither zbMATH nor Crossref gives the 2004 edition a DOI (the 2011 printing has doi:10.1007/978-3-642-23899-4) |
| Fischer, Izmailov, Solodov, Math. Program. 187(1–2), 697–721 (2021; online 2020-04-07), doi:10.1007/s10107-020-01496-z | Crossref; the article's first page | OK |
| Allgower, Georg, *Numerical Continuation Methods: An Introduction*, Springer Ser. Comput. Math. 13 (1990), doi:10.1007/978-3-642-61257-2, ch. 8 doi:10.1007/978-3-642-61257-2_8; SIAM Classics in Applied Mathematics 45 (2003), doi:10.1137/1.9780898719154, ch. 8 doi:10.1137/1.9780898719154.ch8, pp. 75–90 | Crossref; Georg's publications page (Wayback) for the series number | OK (bibliographic) |
| Allgower, Georg, *Numerical path following*, Handbook of Numerical Analysis 5 (1997) 3–207, doi:10.1016/S1570-8659(97)80002-6 | Crossref; Georg's publications page; the preprint's title page (August 1994) | OK; content from the 1994 preprint |

### Gap statement

- **Not obtained.** Decker and Kelley (1985), Griewank (1985), Reddien (1979), Deuflhard's book and Allgower and
  Georg's ch. 8. Closing them needs library access.
- **The residual risk** is the first two. Decker and Kelley give "a modification of Newton's method" at nearly singular
  roots, and Griewank's bordering "unfolds" the singularity, converging quadratically to a regular solution. Either
  could be a corrector of #530's kind, or rule one out.
- **No novelty sentence** was added by this task.

### Recommended tasks

1. **2-regularity of Q and of the mixed block at the D 242.5146 starts.**
   - *What.* From #529's Q at h = 10⁻³¹, the minimum over 1000 random unit t in span(V) of σ_min/σ_max of the 4×4
     matrix Q(t, ·), and the same ratio for the 4×4 matrix UᵀF″(x, V·) at the strong directions x of #529 (c).
   - *Why.* Q(t, ·) decides whether the exactly singular comparison is Fischer, Izmailov and Solodov's first-order
     theory or DKK's order 2, and UᵀF″(x, V·) whether their (37) applies to the weak-first step.
   - *Acceptance.* A planted tensor with a known singular direction must show the zero below 10⁻¹⁰, and the verdict
     must agree between h and h/10.
   - *Depends on.* #529.
2. **Plant F4's mechanism in #530's test system.**
   - *What.* Add to #530's planted system a mixed term in the weak rows, as in Fischer, Izmailov and Solodov's
     Example 3, beside the planted σ, Q, T and the strong-row F″(v, v).
   - *Why.* (37) predicts the weak error regenerated after a weak-first step, ½tπ(x), so the planted run tests the
     account of F4 before the real start does.
   - *Acceptance.* With σ set to 0 and the mixed term on, the weak error after one Newton step from the weak-first
     point matches ½tπ(x) to 10⁻². With the term set to 0, it falls below 10⁻² of that. If either check fails, the
     mixed-term account of F4 fails. Then the planted σ is restored and newton_od's verdict is reported.
   - *Depends on.* #528, #530.
3. **Read Decker and Kelley (1985) and Griewank (1985) through library access.**
   - *What.* Nathan obtains the two papers (and, if possible, Reddien 1979, Deuflhard §3.3 and Allgower and Georg
     ch. 8), and a subagent records them here.
   - *Acceptance.* As #531's: the task fails, and says so, if one of them analyses a corrector for a nearly singular
     root whose reduced quadratic term vanishes that #527's designs miss.
   - *Depends on.* #531.

## Addendum (2026-11-12, issue #380): the 2025 critical-phenomena review, read in full

**Question.** What does Gundlach, Hilditch and Martín-García's 2025 review contain, and not contain, on the topics of
the claims C1–C10 of §0 and on our other results? §1's row for it was read through `WebFetch` extractions, and the
#200 addendum read its first 100000 characters and a keyword search. The statement-by-statement comparison with our
values is
[REVIEW_GHMG25.md](REVIEW_GHMG25.md), which is the canonical place for it; this entry records what was read.

**How.**
- **Read in full.** The arXiv source of v1 (`critphen_lrr_maintext.tex`, all 5122 lines, and the `.bbl`), downloaded
  with curl on 2026-11-12. Quotes are verbatim from the LaTeX source, with math rewritten in Unicode, so this channel
  has no extraction limit, unlike the `WebFetch` quotes of §1.
- **Abstracts read** (arXiv pages): Garfinkle–Cutler–Duncan 1999, Birukou et al. 2002, Husain et al. 2003,
  Bland–Kunstatter 2007, Gundlach 1998, Martín-García–Gundlach 1999, Brady–Ottewill 1998, Berczi–Saffin–Zhou 2022.
- **Source read in part:** Porto Veronese–Gundlach 2022 (arXiv source), for its D = 5 values and its 8+1 appendix.
- **Inferences** are marked *inferred*.

### Closest works

| Work | Bears on | What it contains | What it does not contain |
|---|---|---|---|
| **C. Gundlach, D. Hilditch, J. M. Martín-García**, *Critical Phenomena in Gravitational Collapse*, arXiv:2507.07636v1 (2025), read in full | C6, C9, C10; the mode count; matter/ | **D = 4.** "Δ = 3.445452402(3) from a numerical construction of the critical solution based on exact self-similarity and analyticity", which "agrees with the leading digits" of Reiterer and Trubowitz's (III B). A critical solution has "exactly one λᵢ with positive real part (in fact it is purely real)", and the λ = 1 time shift is unphysical (II C); all non-spherical modes of the Choptuik solution decay (V A 1). **Other D.** γ ≃ 0.424 at D = 6, γ = 0.4131 ± 0.0001 at D = 5, Birukou et al.'s 0.36, 0.41, 0.44 and 0.52, Kol's estimates, and work "in noninteger dimension up to 14" and in 8+1 (IV A 2); 2+1 with Λ < 0 (IV A 1). **Proofs.** Reiterer–Trubowitz's existence proof, "the only DSS one so far" (VII C), from a Fourier × Chebyshev approximation in rational arithmetic, analytic "from Γ through to somewhat to the future of C₀⁻" (VII D 7); CSS Einstein–scalar solutions are only $`C^{1,\epsilon}`$ at the past light cone (VII D 3). **Surface gravity.** ν_SH,Choptuik ≃ 0.6138 from Reiterer–Trubowitz's μ and Δ (VII G, Eq. (125)). **Counting.** Gundlach 1998 counted the fluid solution's modes "using numerical contour integration in the complex plane of potential mode frequencies" (VI E). **Matter.** The κ-model (critical CSS for κ > 0.0754, three unstable modes below), the S³ σ-model's thresholds and its CSS–DSS transition, the ℓ-multiplet, Yang–Mills, Bianchi IX, charge (δ ≃ 0.88) and ghosts (IV A 3–5, V A 2, III E, IV D). | Large D in any form: Rozali–Way, Emparan–Herzog and Clark–Pimentel are not cited, and Ecker et al.'s papers appeared after it. Δ at any D ≠ 4. The limit D → 3⁺. Any formula or mechanism for Δ; Stokes phenomena or exponential asymptotics. Mode counts at D ≠ 4. Ghost or wormhole thresholds. |

### Verdicts on the claims of §0

- **C1–C5, C8.** The review has nothing on large D, so it neither supports nor contradicts them, and §2's verdicts
  stand. C3's "Not found" list already counted it (as "the 2025 review: none"); the full reading confirms it.
- **C6.** No Δ(D) is quoted for D ≠ 4, and no limit of Δ or γ. The higher-D work it cites (Sorkin–Oren, Bland et al.,
  Taves–Kunstatter, Porto Veronese–Gundlach) stops at D = 14. C6's implicit priority above D = 14 stands as far as the
  review goes.
- **C7.** The review predates Ecker et al.'s D = 5 value, so it is silent.
- **C9.** Survives as worded, since the sentence is scoped to the two Stokes-constant templates. Reiterer–Trubowitz's
  unknown is also a function of (τ, x), periodic in τ (VII D 7), in a computer-assisted proof without Stokes
  multipliers. Proposed: name them in PROOF.md's sentence as the two-variable precedent, so its scope reads plainly.
- **C10.** The review confirms §2's verdict: Reiterer–Trubowitz's proof is the existence proof of the D = 4 DSS
  solution, with Δ enclosed. PROOF.md's wording already follows that verdict.

### References checked

| Entry | Checked against | Verdict |
|---|---|---|
| Gundlach, Hilditch, Martín-García, arXiv:2507.07636 (2025) | the arXiv abstract page (v1 only, 10 July 2025, comment "Major update to the living review"); INSPIRE, 2026-11-12 | OK as a preprint; no journal publication listed |
| Birukou, Husain, Kunstatter, Vaz, Olivier, PRD 65, 104036 (2002), gr-qc/0201026 | INSPIRE | OK |
| Porto Veronese, Gundlach, PRD 106, 104044 (2022), arXiv:2209.08404 | INSPIRE | OK |
| Martín-García, Gundlach, PRD 59, 064031 (1999), gr-qc/9809059 | INSPIRE; the arXiv page | OK |
| Gundlach, PRD 57, R7075 (1998), gr-qc/9710066 | INSPIRE (DOI 10.1103/PhysRevD.57.R7075) | OK; the review's entry gives page 7075 |
| Gundlach, Martín-García, PRD 54, 7353 (1996), gr-qc/9606072 | INSPIRE | OK |
| Berczi, Saffin, Zhou, JHEP 02 (2022) 183, arXiv:2111.11400 | INSPIRE | OK |
| Brady, Ottewill, PRD 58, 024006 (1998), gr-qc/9804058 | INSPIRE | OK |
| Marouda, Cors, Rüter, Atteneder, Hilditch, PRD 109, 124042 (2024), arXiv:2402.06724 | INSPIRE | OK; the review cites the preprint only |
| Cors, Renkhoff, Rüter, Hilditch, Brügmann, PRD 108, 124021 (2023), arXiv:2308.01812 | INSPIRE (the APS DOI) | MINOR: INSPIRE's free-text field says 124035 |

### Gap statement

- **Not read.** The primary sources behind the review's numbers: Garfinkle–Cutler–Duncan 1999 and Birukou et al. 2002
  beyond their abstracts, Hirschmann–Eardley 1997, Bizoń–Wasserman 2000, Gundlach 1998's method, the axisymmetric
  complex-scalar papers. The review's statements stand in for them, which is the residual risk of REVIEW_GHMG25.md's
  rows 6, 9–11, 22, 24 and 29.
- **The published version.** The review invited feedback until October 2025 for "the version to be published", which
  was not available on 2026-11-12. A later version may change any row.

### Discrepancies and proposed text

- **This file's Q3 (addendum #200).** "MODE_COUNT.md's argument-principle count of det M(λ) has no counterpart in the
  sources read" is contradicted by the review's Sec. VI E (Gundlach 1998, contour integration). Reported, not changed;
  REVIEW_GHMG25.md D6 and its task R1. #619 read the 1998 paper, which has no such count, and found one in
  Hirschmann–Eardley 1995 and in Gundlach 1997 (addendum of issue #619).
- **§1's row for the review** is superseded by this addendum. Its content agrees with what was read here.
- The comparison's seven discrepancies, the citations to add and the proposed README text are in
  [REVIEW_GHMG25.md](REVIEW_GHMG25.md) §3, §5 and §7.
- **No novelty sentence** was added by this task.

### Recommended tasks

REVIEW_GHMG25.md §6 (R1–R5).

## Addendum (2026-11-13, issue #619): Gundlach 1998's mode count, and the determinant counts before it

**Question.** The 2025 review (Sec. VI E) says Gundlach 1998 counted the fluid critical solutions' modes "using
numerical contour integration in the complex plane of potential mode frequencies". Does it? If so, the Q3 sentence of
addendum #200, that MODE_COUNT.md's argument-principle count "has no counterpart in the sources read", is wrong
(REVIEW_GHMG25.md, D6).

**How.**
- **Sources.** The arXiv e-print sources, fetched with curl on 2026-11-13. Quotes are verbatim from the LaTeX with math
  in Unicode, and section numbers are RevTeX's.
  - Read in full: gr-qc/9710066 v1 (`codim.tex`, dated 12 October 1997) and v2 (`codim_prd.tex`, "revised 14 March
    1998"), diffed line by line.
  - Read in part: Gundlach 1997, gr-qc/9604019 (Sec. IV A and Apps. B and E). Gundlach 2002, gr-qc/9906124 v2 (the
    abstract and Secs. I, IV A, IV B and V). Hirschmann–Eardley 1995, gr-qc/9506078 v3 (Secs. VI and VII), whose ideas
    Gundlach 1997's App. E says it generalizes. The rest of each was searched for "contour", "winding", "residue",
    "pole" and "det".
  - The review's Secs. VI E and V B, and its `.bbl` entries `Gundlach_nonspherical` (PRD 57, 7075, gr-qc/9710066) and
    `Gundlach_critfluid2` (PRD 65, 084021, gr-qc/9906124), in its source.
- **Text addressed to an AI agent.** None in the four papers.
- **Sign conventions.** Gundlach 1997 puts the singularity at τ = −∞, so his growing modes have Re λ < 0.
  Hirschmann–Eardley write e^{−iστ}, so theirs lie in the lower half σ plane. Each value is quoted in its paper's
  convention.

### Closest works

| Work | Bears on | What it contains | What it does not contain |
|---|---|---|---|
| **C. Gundlach**, *Nonspherical perturbations of critical collapse and cosmic censorship*, PRD 57, R7075 (1998), gr-qc/9710066, v1 and v2 read in full | the review's VI E; MODE_COUNT.md | **Matter.** The perfect fluid p = ρ/3 only ("we have carried out the numerical calculations only for c_s² = 1/3"). **Method** (v2, the paragraph "Perturbation method"): "To answer this yes/no question, we write the perturbation equations as evolution equations in the time variable τ. [...] We evolve generic initial data for these equations for a sufficiently large interval of τ." Then "the mode with the largest Reλ takes over after a transition period, and both that λ and the corresponding f(x) can be simply read off from the late-time data", Koike, Hara and Adachi's method. v1 says "In this Letter, we do not determine all perturbation eigenvalues individually". **What was evolved.** l = 0 as a check ("γ ≃ 0.36"), and the odd and even l ≥ 1 perturbations in Gerlach and Sengupta's gauge-invariant variables, one (l, m) at a time, by a first-order upwind scheme along the characteristics (paragraph "Numerical method"). The even l = 1 perturbations are set aside as "pure gauge". A geometric-optics argument covers the radial frequencies the grid does not resolve, and large l. **Result.** "We find that the only growing mode is the previously known spherical one." | A contour integral, a determinant, or a count of modes in a region of the λ plane. The method finds only the dominant mode of each sector. Any growth rate for l ≥ 1, any table or figure of rates (its one figure is the numerical domain), the list of the l evolved, and any c_s² ≠ 1/3. Gundlach 2002 (Sec. I) corrects two of its assumptions, "that the l = 1 axial perturbations obey the same type of equation as the l ≥ 2 ones, and that the l = 1 polar perturbations are pure gauge", without changing its conclusion. |
| **E. W. Hirschmann, D. M. Eardley**, *Critical exponents and stability at the black hole threshold for a complex scalar field*, PRD 52, 5850 (1995), gr-qc/9506078 v3, Secs. VI–VII | MODE_COUNT.md's method; matter/COMPLEX_CRITICAL.md | **The determinant** (Sec. VI). Two-point shooting to a midpoint gives "A(σ) X = 0 where A(σ) is a 6×6 complex matrix", and the modes are the zeros of det A(σ). A is analytic in σ, with "no singularities in the closed lower half σ plane". **The count.** "there is a theorem for counting the number N_C of zeros of det A within any closed contour C [...]: Δ_C Arg det A = 2π N_C", "a result similar to Levinson's theorem". Cauchy–Riemann spot checks agree to about 10⁻⁶. **Coverage** (Sec. VII). "a large rectangular contour C bounded by 0 ≤ Re σ ≤ 25, 0 ≥ Im σ ≥ −10 (detouring around the three zeros on the imaginary axis)", where "det A(σ) ∼ exp(τ∞σ), τ∞ ≈ 6i". **Result.** Five zeros in the lower half plane for the D = 4 complex-scalar CSS solution: the two gauge modes at σ = 0 and −i, "at the expected places", the black-hole mode σ = −2.58324i, and the pair σ = ±3.50224 − 0.25867i. | Poles (A has none there). A planted zero or a box that must count a known number, beyond the two gauge modes. D ≠ 4, non-spherical perturbations, DSS solutions. |
| **C. Gundlach**, *Understanding critical collapse of a scalar field*, PRD 55, 695 (1997), gr-qc/9604019, Sec. IV A and Apps. B and E | MODE_COUNT.md's method and its poles | **The determinant** (App. E). Shooting from both ends to a midpoint gives "a complex square matrix d(mismatch at the midpoint) / d(free parameters at the endpoints)", A(λ): "We therefore have to search for zeros of det A(λ_i) in the complex plane". Holomorphy and det A(λ*) = det A(λ)* are checked numerically, to relative errors 10⁻⁹ and 10⁻¹⁰. **The count.** "Because det A(λ_i) is holomorphic, we can use the well-known contour integral ∫A′/A dλ_i = 2πi (N_z − N_p) to count the number of zeroes minus the number of poles within the contour." Both codes "generalize ideas already used in similar calculations", Hirschmann and Eardley's. **Poles** (App. B). The light-cone conditions have no periodic solution where an average coefficient vanishes. That gives λ = −1 for perturbations of the background's symmetry and λ ≃ −0.385, "the average of (1+ξ₀′)(1−a₀²)", for the opposite one. **What was counted.** The spherical perturbations of the D = 4 Choptuik solution, both symmetry sectors, in 0 ≤ Im λ < π/Δ (Sec. IV A). **Result** (Sec. IV A). One growing mode, real, "λ₁ = −2.674 ± 0.009", so γ = 0.374 ± 0.001; none of the opposite symmetry; the τ translation at λ = 0. | The extent of its contours. No box or region is stated beyond "the left half plane" of the result. Any deliberate check of the count. Non-spherical perturbations, other matter and D ≠ 4. App. E prints the strip as "0 ≤ Im λ_i < Δ/π", where Sec. IV A has π/Δ. |
| **C. Gundlach**, *Critical gravitational collapse of a perfect fluid: nonspherical perturbations*, PRD 65, 084021 (2002), gr-qc/9906124 v2, read in part | the review's VI E and V B | The fluid for 0 < κ < 1 and l ≤ 5. **Methods** (Sec. IV B). Of the three it names, 1b) is the determinant: "One therefore looks for zeros of the complex-analytic function det A(λ). This can be done by contour integrals [Gundlach 1997]." It uses the other two. "We first implemented the Lyapunov method, method 2)", which "worked well for the κ = 1/3 fluid [Gundlach 1998]", and then "both method 3a) and 3b)", the eigenvalues of the evolution operator discretized in x, with four difference schemes, convergence tests and independent residual evaluation. **Results** (abstract). One growing spherical mode for every κ. No growing non-spherical mode for 1/9 < κ ≲ 0.49, a growing l = 1 axial mode for κ < 1/9, and several growing non-spherical modes for κ ≳ 0.49. | A contour integration. Method 1b) is described, with Gundlach 1997 as its reference, and not used. "contour" occurs once in the source. |

### Verdicts

- **Gundlach 1998 counts no modes by contour integration.** It decides whether each (l, parity) sector has a growing
  mode by evolving generic data and reading off the dominant one. So the review's VI E sentence is not supported by the
  paper it cites, and the task's stop condition holds: the paper counts modes some other way (REVIEW_GHMG25.md, D6).
  Its successor, Gundlach 2002, names contour integration and uses other methods.
- **The determinant counts are for scalar fields.** Hirschmann–Eardley 1995 count the zeros of their shooting
  determinant by its phase wrap around a stated rectangle, for the complex-scalar CSS solution. Gundlach 1997 counts
  the zeros minus the poles of his, for the Choptuik solution. That the review's sentence conflates them with the fluid
  papers is *inferred*.
- **The Q3 sentence of addendum #200 is contradicted.** Both scalar-field counts are MODE_COUNT.md's method in outline:
  a shooting mismatch matrix whose determinant is holomorphic and conjugate-symmetric in λ, vanishes at the growth
  rates, and is counted by the argument principle. Gundlach 1997 also accounts for poles traced to the light-cone
  conditions, and Hirschmann–Eardley record the exponential growth of det A that MODE_COUNT.md divides out.
  MODE_COUNT.md adds stated boxes, planted and deliberate checks, multiple shooting with an exact Jacobian, and D from 4
  to 61 (*inferred* comparison; the codes share no machinery).
- **One pole is the same** (*inferred*, arithmetic only, not recomputed). Gundlach 1997's opposite-symmetry pole,
  λ ≃ −0.385 in his convention, sits where MODE_COUNT.md §1's kk = 0 horizon resonance does at D = 4,
  n/2 − λ_g = 1 − 0.6139 = 0.386, on the other sector's real axis (Im λ = ω in the folded layout). The f64 code's
  resonance at λ = 0.386 (MODE_COUNT.md §2) is the same. Both come from a solvability condition at the light cone, and
  in our sign of λ both are minus the average of 1 − a² there (his weighted by 1 + ξ₀′). His other pole, λ = −1,
  would sit at λ = 1 here, where the D = 4 real scan finds no sign change of det M (only λ_g and λ_phys change its
  sign on 0.02 < λ < 6.47, MODE_COUNT.md).

### References checked

In [REF_CHECK.md](REF_CHECK.md), addendum of issue #619. All four are OK. The 1998 paper's DOI is
10.1103/PhysRevD.57.R7075, and the form without the R, which arXiv's DOI field and the review's entry give, does not
resolve.

### Gap statement

- **Not read.** The published APS texts (v2 of the 1998 paper is the version "accepted for publication"). The parts of
  Gundlach 1997, Gundlach 2002 and Hirschmann–Eardley 1995 (read later: Addendum 2026-12-17, issue #378) not named
  above, which were searched by keyword only.
  Koike–Hara–Adachi's PRD 59, 104008 (1999), the "Lyapunov method" of Gundlach 2002.
- **Not searched.** Determinant winding counts outside critical collapse (self-similar blowup, quasinormal modes)
  before 1995; Hirschmann–Eardley cite Levinson's theorem only as a similar result.

### Discrepancies and proposed text

- **The review against its source** (REVIEW_GHMG25.md, D6). VI E credits Gundlach 1998 with a contour-integration
  count of the fluid solutions' spherical and non-spherical modes. That paper evolves generic data, and its successor
  uses the Lyapunov method and the eigenvalues of the discretized operator. V B also cites Gundlach 1998 for "a mode
  ansatz" and for the ranges 0.49 ≲ k < 1, 1/9 < k ≲ 0.49 and 0 < k < 1/9, which are Gundlach 2002's results, while
  1998 has κ = 1/3 only. The review appears to cite 1998 where 2002 is meant (*inferred*).
- **This file's Q3 sentence** (addendum #200) is noted where it stands, not rewritten. Proposed replacement:
  > MODE_COUNT.md's argument-principle count of det M(λ) has two precedents in critical collapse. Hirschmann and
  > Eardley count the zeros of their shooting determinant around a rectangle for the complex-scalar CSS solution (PRD
  > 52, 5850 (1995), Secs. VI–VII), and Gundlach counts the zeros minus the poles of his for the D = 4 Choptuik
  > solution (PRD 55, 695 (1997), App. E).
- **MODE_COUNT.md §2**, at "The function whose phase is followed", a credit for the method (AGENTS.md, standard
  methods). Proposed:
  > Counting the zeros of a shooting determinant by its winding goes back to Hirschmann and Eardley (PRD 52, 5850
  > (1995), Sec. VI) and Gundlach (PRD 55, 695 (1997), App. E), whose poles also come from the light-cone conditions
  > (his App. B).
- **The README and the physics paper** name the argument-principle count (README, "Checked at D = 30 and 45";
  `paper/physics/main.tex`, "One unstable mode") without a reference for the method. Gundlach 1997 is already README
  [^3] and `\bibitem{Gundlach1997}`, and Hirschmann–Eardley 1995 is cited only in matter/. Proposed: cite both where the
  count is named.
- **No novelty sentence** was added by this task.

### Recommended tasks

1. **Credit the determinant count where it is used.**
   - *What.* Apply the proposed text above to this file's Q3 sentence and to MODE_COUNT.md §2, and add the two
     references where the README and `paper/physics/main.tex` name the count.
   - *Why.* The Q3 sentence is contradicted (D6), and AGENTS.md asks for the original work where a method is named.
   - *Acceptance.* `awk '/^\*\*Q3/,/^\*\*Q4/' notes/LIT_REVIEW.md | grep -c 'has no counterpart'` prints 0 (1 today),
     and `grep -c Hirschmann notes/MODE_COUNT.md` and `grep -c Gundlach notes/MODE_COUNT.md` each print at least 1 (0
     today). `python3 check_numbers.py --selftest` passes on both of its lines.
   - *Depends on.* #619. Minutes.

## Addendum (2026-11-14, issue #733): Miller's backward recurrence and the minimal solutions of recurrences

**Question.** What do the standard sources on Miller's backward recurrence and on minimal solutions contain, as they
bear on [FACTORED_HORIZON.md](FACTORED_HORIZON.md) 3.3? There B's series recurrence, (k + 1) b_(k+1) = (n − 1 + k) b_k
+ (q b)_k − (n − 1) δ_(k0), is solved for B_sl from its rows k = 0, …, K with b_(K+1) = 0, one (K + 1) × (K + 1)
system per τ point, because the mass mode, its homogeneous solution, grows with k. The note calls this Miller's method.
Two features set the recurrence apart from the sources' cases.
- **Full history.** Row k fixes b_(k+1) from b_0, …, b_k, so the homogeneous solutions form one line, the mass mode χ,
  as for a first-order equation (S3). The product (q b)_k couples every lower order, though, so the row's order grows
  with k.
- **No normalization.** The end condition alone fixes B_sl. The mass mode is added afterwards as γ χ̂, with γ set at
  the node.

**How.**
- **Searches.** 11 web searches on 2026-11-14, and record queries of DLMF's bibliography, the zbMATH Open API,
  Crossref, Open Library and the Internet Archive.
- **Read.** DLMF §3.6, all seven subsections (Release 1.2.8 of 2026-09-15). Gautschi (1967), the copy on his Purdue
  page of selected works, §§0 and 3 in full and the rest by its statements and headings. Olver (1967a), NIST's PDF,
  §§1–5, 7, 8 and 12 in full and §§6 and 9–11 by their statements. Gautschi (1997b), the copy on his Purdue page,
  §§1–2.4 and 3.2 in full and the rest by its headings.
- **Records or reviews only.** Bickley et al. (1952): the Internet Archive's scan is borrow-only, and its search-inside
  endpoint refused the query (403). Olver (1964) and Olver–Sookne (1972): ams.org answered with a "Verifying your
  connection" page. Wimp (1984): no copy was found, and zbMATH's review was read. The AMS reviews of the 1952 tables
  (Bull. AMS 59 (1953) 189–191) and of Wimp (Bull. AMS 14 (1986)) were not opened for the same reason, and mirror
  copies were not fetched.
- **Text channel.** The PDFs were downloaded with curl. Their text came from PDFKit's text layer (Gautschi 1967) or the
  Vision framework's OCR (Olver 1967a, Gautschi 1997b). Quotes are from that text and were not compared with the page
  images. OCR errors in quotes were corrected by hand, and subscripts the OCR lost were restored from context. Each
  source's equations are paraphrased in its own notation.
- **Text addressed to an AI agent.** None in the sources read.
- **Inferences** are marked *inferred*.

### Closest works

| Row | Work | Read | What it contains | What it does not contain |
|---|---|---|---|---|
| B1 | **W. G. Bickley, L. J. Comrie, J. C. P. Miller, D. H. Sadler, A. J. Thompson**, *Bessel Functions, Part II: Functions of Positive Integer Order*, British Association Mathematical Tables vol. X, Cambridge University Press (1952) | Not read. Records and the citing texts only | Miller's method is on pp. xvi–xvii (DLMF 3.6(iii)) or p. xvii (B2, B4). As DLMF describes it, arbitrary "trial values", for example 1 and 0, are assigned to w_N and w_(N+1), a trial solution is computed by backward recursion, "in the course of which the original components of the unwanted solution g_n die away", a normalizing factor Λ is applied, and the cycle is repeated with a higher N until the normalized solutions agree. Olver (B4 §1): "for evaluating the most rapidly decreasing solution of a second-order homogeneous linear difference equation", "in connection with the tabulation of modified Bessel functions". zbMATH's review of Wimp (B6): I_n(x), "though apparently mentioned by Lord Rayleigh as early as 1910". | (unread) The text itself. As B2, B4 and B8 describe it, an inhomogeneous equation and an end condition without normalization. |
| B2 | **W. Gautschi**, *Computational aspects of three-term recurrence relations*, SIAM Rev. 9 (1967) 24–82 | §§0 and 3 in full, the rest by statements | **Scope.** "restricting attention to the special case of three-term recurrence relations" (§0). **Minimal solution.** f_n/g_n → 0 for every independent solution g, "minimal at infinity", unique up to a factor and fixed by one initial value; Pincherle's "distinguished" solution (§0, with its footnote). **Algorithm (3.9)** under a normalization Σ λ_m f_m = s (3.2) is "mathematically (though not computationally) equivalent" to Miller's, which recurs backward from the values 1 and 0 at ν and ν + 1 and normalizes (3.11)–(3.12). Theorem 3.1: it converges if and only if (f_(ν+1)/g_(ν+1)) Σ_(m≤ν) λ_m g_m → 0 (3.16). **Boundary values** (§0, (0.6)): the tridiagonal system with y₀ = f₀ and y_N = f_N is stable, but "the procedure requires two values, f₀ and f_N, of the desired solution to be known in advance". **Rounding** "will not be discussed in detail", and none of the algorithms "is sensitive to rounding, unless the series (0.5) is subject to cancellation of terms". **Other orders.** "The problem of computing minimal solutions is clearly not peculiar to three-term recurrence relations", and in that generality it "has not been thoroughly studied" (§0). §8 brings a first-order inhomogeneous recurrence (the incomplete gamma function) to three-term homogeneous form "by elimination of the inhomogeneous term". **Priority.** Lord Rayleigh "already recommended that spherical Bessel functions be calculated in the direction of decreasing order" (p. 46, after Logan). | First-order and full-history recurrences in their own right. An end condition of zero for an inhomogeneous equation. A rounding-error analysis. |
| B3 | **F. W. J. Olver**, *Error analysis of Miller's recurrence algorithm*, Math. Comp. 18 (1964) 65–74 | Not read. Records and the citing texts only | Gautschi (B2 §0): "who recently analyzed the error accumulation in Miller's algorithm". Olver (B4 §1): "Error analyses of the algorithm have been supplied by the present writer [3]". DLMF 3.6(iii) cites it, with Wimp's Ch. 4 and Gautschi, for "convergence proofs, and error analyses". | (unread) |
| B4 | **F. W. J. Olver**, *Numerical solution of second-order linear difference equations*, J. Res. Nat. Bur. Standards 71B (1967) 111–129 | §§1–5, 7, 8 and 12 in full, the rest by statements | **Problem** (2.01)–(2.05): a_r y_(r−1) − b_r y_r + c_r y_(r+1) = d_r with solutions A f_r + B g_r + h_r, f_r/g_r → 0 and h_r/g_r → 0, and the wanted solution has y_r/g_r → 0 and y₀ = k. **Approach** (§3): "treat it directly as a boundary-value problem rather than use initial-value techniques". "Following Miller's approach in the homogeneous case [1], we solve the algebraic equations with the value of y_N arbitrarily set equal to zero", and "only in the neighborhood of r = N can substantial errors occur". Theorem 1: y_r^(N) → y_r as N → ∞ with r fixed. **Algorithm** (§4): forward elimination computes p_r, the homogeneous solution with p₀ = 0 and p₁ = 1, and e_r by (4.05), and back substitution starts from y_N = 0. Since y_r^(N+1) − y_r^(N) = p_r e_N/(p_N p_(N+1)) (4.10), N is chosen before any back substitution. **Truncation error** (5.01)–(5.02): y_r − y_r^(N) = p_r Σ_(s≥N) e_s/(p_s p_(s+1)). **Rounding** (§7): an error made during back substitution "is multiplied by the factor p_r/p_s when it is transmitted to y_r (r < s)", which "decays with diminishing r", because "p_r contains a substantial multiple of g_r, and y_r contains no multiple of this function". Rounding is transmitted unstably "only when the original problem is ill-posed or when heavy cancellation takes place during the calculation of e_r". **Miller** (§8): "in the homogeneous case the Miller recurrence algorithm can be regarded as the solution of the set of equations (3.01) and (3.02), with d_r = 0, by backward elimination. In the inhomogeneous case the solution by backward elimination [...] can be regarded as a generalization of the Miller algorithm." A general normalization Σ m_r y_r = k is §9. | Equations of order other than two: "it may be possible to extend the present approach to difference equations of order higher than the second" (§12). Full-history recurrences. |
| B5 | **F. W. J. Olver, D. J. Sookne**, *Note on backward recurrence algorithms*, Math. Comp. 26 (1972) 941–947 | Not read. Records only | DLMF 3.6(v) and Gautschi (B7 §3.2) cite it with B4 for Olver's algorithm. | (unread) |
| B6 | **J. Wimp**, *Computation with Recurrence Relations*, Pitman, Boston (1984) | Not read. zbMATH review (signed J. Oliver) | Review: "Roughly three quarters of the book is devoted to linear algorithms, beginning with the classical algorithm for first and second order homogeneous equations applied by J. C. P. Miller in 1952". "The whole family of related methods for both the homogeneous and nonhomogeneous cases [...] are discussed in detail." It surveys applications to special functions "and series solutions of ordinary differential equations", and has appendices on the general and asymptotic theory of linear difference equations. DLMF cites its Ch. 4 for Miller's algorithm, Ch. 6 for Olver's and Chs. 7–8 for other orders *(unverified against the book)*. | (unread) Whether it treats full-history recurrences, such as those of series solutions. |
| B7 | **W. Gautschi**, *The computation of special functions by linear difference equations*, in *Advances in Difference Equations* (Veszprém, 1995), Gordon and Breach (1997) 213–243 | §§1–2.4 and 3.2 in full, the rest by headings | **Scope.** "linear first-order and homogeneous second-order difference equations" (§1). **First order** (§2.3): for y_n = a_n y_(n−1) + b_n the solutions are f_n + c h_n, with h the homogeneous solution, and the amplification factor ρ_n = f₀ h_n/f_n (2.10) carries a relative error ε at n = s to (ρ_t/ρ_s) ε at n = t (2.9). The recursion is unstable if \|ρ_n\| → ∞ (Def. 2.1), and pseudostable if sup\|ρ_n\| is finite but large. "in the case of instability, we can compute f_N for any fixed N, in principle, as accurately as we wish by starting the recurrence at some sufficiently large n = ν > N, with y_ν = 0, and recurring from n = ν down to n = N" (2.14), with error ρ_N/ρ_ν (2.15). "However, this is foolproof only if \|ρ_n\| increases monotonically for n > N. Then all rounding errors introduced in the course of the recursion are consistently attenuated in downward direction." Otherwise the terminal phase amplifies rounding by up to R = sup\|ρ_t/ρ_s\| over N ≤ t < s ≤ ν, which is tolerable if R eps is within the accuracy wanted. Example (§2.2): the incomplete gamma function, recurred backward from 0 at ν, is obtained "accurately to full machine precision". **Second order** (§3.2): the minimal solution, Pincherle's theorem (Thm 3.1), B2's algorithm and Miller's (Thm 3.2, (3.19)–(3.20)), and Olver's algorithm as "the best known" boundary-value method. "All known recurrence algorithms can be interpreted and unified in terms of triangular matrix factorization and numerical linear algebra techniques" (Cash and Zahar 1994, with extensions to systems). | Full-history recurrences. |
| B8 | **NIST Digital Library of Mathematical Functions**, §3.6 *Linear Difference Equations* (Release 1.2.8, 2026-09-15) | In full | **3.6(ii).** A recessive solution ("equivalently, minimal or distinguished") has w_n/g_n → 0, and backward recursion restores stability "provided that c_n ≠ 0", starting from w_N and w_(N+1). **3.6(iii).** Miller's algorithm (B1), with Λ fixed by w₀ or by Σ λ_n w_n = 1 (3.6.5), "usually superior when the true value of w₀ is zero or pathologically small". **3.6(iv).** For inhomogeneous equations, "If, as n → ∞, the wanted solution w_n grows (decays) in magnitude at least as fast as any solution of the corresponding homogeneous equation, then forward (backward) recursion is stable." When it is intermediate, boundary-value methods solve the tridiagonal system (3.6.7) with w₀ = λ and w_N = 0, and w_n^(N) → w_n. **3.6(v).** Olver's algorithm (3.6.8)–(3.6.10), back substitution "starting with w_N = 0". **3.6(vii).** For the first-order equation (3.6.17), "in the inhomogeneous case it may sometimes be necessary to recur backwards to achieve stability" (B7). For order k ≥ 3 or systems of k first-order equations, "boundary-value methods are the rule rather than the exception", with k − ℓ conditions at the beginning and ℓ at the end, and forward and backward recursion are the cases ℓ = 0 and ℓ = k. | Full-history recurrences. |

### Against FACTORED_HORIZON.md 3.3

- **The name.** Miller's algorithm proper is homogeneous and second order. It recurs backward from arbitrary trial
  values and then normalizes (B1, B2 (3.11)–(3.12), B8 3.6(iii)). B_sl is a particular solution of an inhomogeneous
  recurrence, fixed by the end condition b_(K+1) = 0 with no normalization. That is Olver's boundary-value form (B4
  §3), and in first order Gautschi's backward recursion from y_ν = 0 (B7 (2.14)). Olver regards backward elimination in
  the inhomogeneous case as "a generalization of the Miller algorithm" (B4 §8). So the note's sentence holds in his
  sense, while the form it uses is stated in B4 and B7 (discrepancy 1).
- **The end condition does not reach b.** B_sl satisfies the rows k < K, so on 0, …, K it is the forward series of its
  own b₀, and any two end conditions give series that differ by a multiple of χ (*inferred*). γ χ̂ absorbs that
  multiple, as S3's "for any γ" says. So the truncation error that B4 (5.01) and B7 (2.15) bound does not enter b, and
  only the propagation of rounding bears on it (*inferred*).
- **Rounding.** Olver's back-substitution errors decay toward low r by p_r/p_s, because p_r holds the dominant solution
  and y_r does not (B4 §7). Gautschi's backward recursion attenuates every rounding error when |ρ_n| increases
  monotonically past the wanted range, and otherwise amplifies them by up to R (B7 §2.3). Both are conditions on the
  solutions. The note's reason, the rows' diagonal dominance, is a condition on the coefficients, and no source read
  derives one from the other. S3 measures the outcome directly.
- **The forward half.** χ̂ is the dominant solution, for which forward recursion is stable (B8 3.6(ii)), and Olver's
  algorithm computes its p_r the same way (B4 §4).
- **Full history.** No source read treats a recurrence whose rows involve every lower order. B7's first-order analysis
  uses only that the solutions are f + c h with one homogeneous solution h (B7 (2.7)–(2.10)). That holds here with h =
  χ (S3), so its amplification factors carry over (*inferred*). In DLMF's terms the note's system has one end
  condition and a one-dimensional homogeneous space, the case ℓ = k = 1 of B8 3.6(vii) (*inferred*).
- **"Minimal".** The term is defined for homogeneous equations (B2 §0, B8 3.6(ii)). For an inhomogeneous one the
  sources' condition is Olver's y_r/g_r → 0 (B4 (2.04)), here B_sl,k/χ_k → 0. At the note's finite K, B_sl is the
  particular solution that the end condition picks, and by the second bullet nothing in b depends on its limit as K →
  ∞ (*inferred*).

### References checked

In [REF_CHECK.md](REF_CHECK.md), addendum of issue #733. All eight are OK as bibliographic records. Olver's error
analysis of Miller's algorithm is Math. Comp. 18 (1964), not 1967. The locator of Miller's description is pp. xvi–xvii
in DLMF and p. xvii in B2 and B4, *(unverified)* against the volume.

### Gap statement

- **Not read.** B1, B3, B5 and B6, recorded from DLMF, zbMATH and the citing texts. Also works the sources read name,
  cited here from their reference lists *(unverified)*: Olver (1967b, bounds, J. Res. NBS 71B, 161–166), Olver (1988,
  *Error bounds for linear recurrence relations*, Math. Comp. 50, 481–499), Cash and Zahar (1994, *A unified approach
  to recurrence algorithms*), Lozier (1980, NBSIR 80-1976), Shintani (1965), J. Oliver (Numer. Math. 9, 323–340) and
  Clenshaw (1957).
- **The closest unread works** are Wimp's chapters on other orders and on series solutions of differential equations
  (B6), and Clenshaw (1957), whose method for differential equations in Chebyshev series uses "similar computational
  processes" (B4 §1). The note's recurrence is of that kind, the Taylor coefficients of B's equation in u, and either
  may treat its full-history form.
- **Rounds.** Round 1 covered the five works the task names. Round 2 went forward from DLMF's references to Gautschi
  (1997b), its source for first-order equations, and to Olver–Sookne (1972). The search is not dry, since no source
  read treats a recurrence whose rows involve every lower order.

### Discrepancies and proposed text

1. **FACTORED_HORIZON.md 3.3 credits Miller with a form that is Olver's and Gautschi's.** Its sentence "Solving a
   recurrence backward for its minimal solution is Miller's method" is now followed by a pointer to this addendum,
   with the claim unchanged. Proposed replacement:
   > Solving the rows with b_(K+1) = 0 is the boundary-value form of backward recurrence. For a first-order
   > inhomogeneous equation it is Gautschi's backward recursion from y_ν = 0 (1997), and for second order it is Olver's
   > algorithm (1967), which he regards as a generalization of Miller's (1952) ([LIT_REVIEW.md](LIT_REVIEW.md), addendum
   > of #733, B4 and B7).
2. **The date of Olver's error analysis.** #733's assignment names "Olver's error analysis of Miller's algorithm
   (1967)". That paper is Math. Comp. 18 (1964) 65–74 (B3), and Olver's 1967 paper is the boundary-value algorithm
   (B4).
3. **No novelty sentence** was added by this task.

### Recommended tasks

1. **Credit Olver and Gautschi where FACTORED_HORIZON.md names Miller's method.**
   - *What.* Apply discrepancy 1's proposed text to FACTORED_HORIZON.md 3.3.
   - *Why.* AGENTS.md asks for the original work where a method is named, and the form used is B4's and B7's.
   - *Acceptance.* `grep -c "is Miller's method" notes/FACTORED_HORIZON.md` prints 0 (1 at #733's commit), and
     `python3 check_numbers.py --selftest` passes on both of its lines.
   - *Depends on.* #733. Minutes.
2. **Read Wimp (1984) and Clenshaw (1957) for the full-history form.**
   - *What.* Obtain Wimp's book and Clenshaw, *The numerical solution of linear differential equations in Chebyshev
     series*, Proc. Cambridge Philos. Soc. 53 (1957) 134–149 (as B2 cites it, *(unverified)*). Read Wimp's Chs. 4
     and 6–8 and his treatment of series solutions, and Clenshaw's recurrence for the coefficients, and record in rows
     B6 and a new B9 whether either treats a recurrence whose rows involve every lower order.
   - *Why.* They are the closest unread works (gap statement), and the note's recurrence has that form.
   - *Acceptance.* `grep -c "^| B6 .*Not read" notes/LIT_REVIEW.md` prints 0 (1 at #733's commit), and
     `grep -c "^| B9 " notes/LIT_REVIEW.md` prints 1.
   - *Depends on.* #733, and access to the two texts (a library copy of Wimp, Cambridge Core for Clenshaw). Hours.

## Addendum (2026-11-14, issue #429): Kol's merger at infinite D, and the Ricci flow of Emparan and Suzuki

**Question.** Is the λ → 2 of Kol's black-string merger at D = ∞ the weight of a symmetry, as Proposition 5's is? The
derivation and the verdict (yes: the translation of s = ρ²/(2n), weight 2) are in [KOL_MERGER.md](KOL_MERGER.md), which
is the canonical place for them. This entry records what was read.

**How.** The arXiv sources of the four works below were downloaded with curl on 2026-11-14 and read as LaTeX, so quotes
are verbatim with the math rewritten in Unicode. Bibliographic records from the INSPIRE API. Logs, hashes and short
quotes: `I429-mac/read_log.md` of the raw-data repository. Inferences are marked *inferred*.

### Closest works

| Work | What it contains | What it does not contain |
|---|---|---|
| **B. Kol**, JHEP 10 (2006) 017, hep-th/0502033v3, Secs. 1–3 read in full (§1 has his row) | The ansatz, Eq. (2.4), with e^{2ε/2} on S² and e^{−2ε/(D−3)} on S^{D−3}: "A priori one could start with two separate scale functions, one for each sphere, but a constraint relates them as above." Eq. (2.5); Eqs. (3.16)–(3.21), with s₊ "leading for large ρ". | Any limit D → ∞, any symmetry behind the exponents. |
| **R. Emparan, R. Suzuki**, *Topology-changing horizons at large D as Ricci flows*, JHEP 07 (2019) 094, arXiv:1905.01062; Secs. 1–3, 4.1, 4.3 (start), 4.6, App. A and C read | A large-D scaling with ∇⊥ = O(√D) near the double cone (Eq. (2.6)). Leading-order cones (p − 1)(ρ² − μ)/n dΩ_p², "where μ is an integration constant" (Eq. (2.10)): fused, critical, split. Merger geometries "must solve the p-dimensional Ricci flow equation" with λ = λ₀ − ρ²/2 (Eqs. (3.2)–(3.3)); for p = 2 the log diffusion ∂_λV = ∂²_ξ ln V (Eq. (4.3)), "invariant under scaling ... and also under translations λ → λ + C". King–Rosenau conifold (Eq. (4.22)). "the scale-breaking induced by the parameter μ can be regarded as a relevant perturbation of the exact cone at short distances" (Sec. 4.6). App. A: AKS's modes tend to (ℓ+2)(ℓ−1). Outlook: Kol's Choptuik link, "It seems natural to try to apply our methods to this problem", and Rozali–Way's temporal scaling "would map to the same scaling". | The identification of the translation (μ) with Kol's ℓ = 0 exponent, s₊ → −2, or with γ → 1/2. Any critical exponent. Any Choptuik computation. |
| **V. Asnin, B. Kol, M. Smolkin**, *Analytic evidence for continuous self similarity of the critical merger solution*, CQG 23 (2006) 6805, hep-th/0607129; Sec. 1, the spectrum derivation and the phase-space eigenvalues read | Indicial equations s² + (D−2)s − (l+2)(l−1)(D−2) = 0 and two others; the spectrum s^t± (with 4l² + 12l + D + 6) and s^s± (with 4l² + 4l + D − 10), l ≥ 0. "For all but one l = 0 mode we find that s₊ > 0." The l = 0 phase-space eigenvalues ½(√(D−2) ± √(D−10)), with λ₋ ≃ 2/√D as D → ∞. | Any limit of the spectrum as D → ∞, or a symmetry behind it. |
| **C. R. Clark, G. L. Pimentel**, JHEP 11 (2025) 017, arXiv:2504.10590 (§1 has its row); Sec. 1's merger paragraph, Sec. 4.1 and the end of 4.3 read | The merger parallel: "criticality is associated with a characteristic scale of O(1/√D)" (citing Emparan–Suzuki), their Region B equation mapped onto Emparan–Suzuki–Tanabe's non-uniform string equation, D = 10 in both. An RG translation O(s₀)F(x, s) = F(x, s + s₀) of their CSS scaling variable. | The merger's γ at D = ∞, or its symmetry origin. |

*Inferred* (and *checked symbolically* in KOL_MERGER.md §2): Emparan and Suzuki's μ is the translation of the flow
time, μ = 2ns₀ with s = ρ²/(2n), and on the cone it is Kol's s₊ mode at D = ∞.

### Citation chains (INSPIRE, 2026-11-14)

- Records citing Emparan–Suzuki: 18. Citing Kol 2006: 31. Titles screened for critical, Choptuik, collapse, Ricci,
  self-similar, merger, cone and large D.
- Opened: Asnin–Kol–Smolkin and Clark–Pimentel (above).
- Not opened: arXiv:2310.05460 (Robinson–Trautman solutions with scalar hair and Ricci flow), 2103.06932, 1806.11129,
  1706.02323, gr-qc/0604114, hep-th/0502034.

### References checked

| Entry | Checked against | Verdict |
|---|---|---|
| Kol, JHEP 10 (2006) 017, hep-th/0502033, doi:10.1088/1126-6708/2006/10/017 | INSPIRE recid 676109 | OK |
| Emparan, Suzuki, JHEP 07 (2019) 094, arXiv:1905.01062, doi:10.1007/JHEP07(2019)094 | INSPIRE recid 1733128; the arXiv abstract page | OK |
| Asnin, Kol, Smolkin, Class. Quant. Grav. 23 (2006) 6805–6827, hep-th/0607129, doi:10.1088/0264-9381/23/23/013 | INSPIRE recid 721976 | OK |

### Gap statement

- **Not read.** Kol's original double-cone paper (hep-th/0206220), where Eq. (2.5) first appeared, and the six records
  above that were not opened. Kol 2006 and Asnin–Kol–Smolkin restate its result, and the derivation here reproduces it
  from the ansatz.
- **Emparan–Suzuki** was read in the sections listed. Secs. 4.2, 4.4, 4.5, 5 and 6 and Apps. B, D and E were skimmed
  by keyword only.

### Discrepancies and proposed text

- **Emparan–Suzuki, App. A** prints AKS's tensor-family formula under the name of the scalar family, and its stated
  D → ∞ limit is the scalar family's. KOL_MERGER.md §5, item 1.
- **This file's addendum #200, Q2**, says no source tells whether Kol's −2 is the weight of a symmetry. Emparan–Suzuki,
  not read then, have the translation, though not the identification. KOL_MERGER.md §5, item 2. Reported, not changed.
- **Proposed README text:** KOL_MERGER.md §6.
- **No novelty sentence** was added by this task.

### Recommended tasks

KOL_MERGER.md §7.

## Addendum (2026-11-14, issue #380, part 2): the review's PDE-blowup and naked-singularity sections

**Question.** Which self-similar blowup and naked-singularity problems do Secs. VI and VII of Gundlach, Hilditch and
Martín-García's review list, which open items does it state, and where do our methods apply? The map is
[REVIEW_GHMG25.md](REVIEW_GHMG25.md) §9, the canonical place for it. This entry records what was read.

**How.** Secs. VI and VII of arXiv:2507.07636v1 (lines 3412–5077 of `critphen_lrr_maintext.tex`), every line, from the
arXiv source downloaded with curl on 2026-11-14. The cited works were not read; their records were checked against
the arXiv API (export.arxiv.org, 2026-11-14). Log and hashes: `I380-mac/read_log.md` of the raw-data repository.

### References checked

The arXiv records of the 25 works §9 names, against the review's `.bbl` (author, year, journal where given): 2 PARTIAL,
1 MINOR, the rest OK.

| Entry | arXiv record | Verdict |
|---|---|---|
| Glogić, Schörkhuber, Adv. Math. 390 (2021) 107930, arXiv:1810.07681 | DOI 10.1016/j.aim.2021.107930 | OK; the review's key says 18, the journal year is 2021 |
| Glogić, Maliborski, Schörkhuber, Nonlinearity 33 (2020), arXiv:1905.13739 | DOI 10.1088/1361-6544/ab6f4d | OK |
| Biernat, Bizoń, CMP 338 (2015) 1443, arXiv:1409.8214 | journal ref and DOI | OK |
| Biernat, Bizoń, Maliborski, Nonlinearity 30 (2017), arXiv:1608.07707 | DOI 10.1088/1361-6544/aa61ab | OK |
| Bizoń, Maison, Wasserman, Nonlinearity 20 (2007) 2061, math/0702156; Bizoń, Breitenlohner, Maison, Wasserman, Nonlinearity 23 (2010) 225, arXiv:0905.3834 | journal refs | OK; the review's key BizBreMaiWas09 is the preprint year |
| Bizoń, Chmaj, Tabor, Nonlinearity 17 (2004) 2187, math-ph/0311019 | journal ref | OK |
| Merle, Raphaël, Rodnianski, Szeftel, arXiv:1912.10998, 1912.11009, 1912.11005 | titles; no journal ref on arXiv | PARTIAL: the review's journals (Ann. Math. 196 (2022); Invent. Math. 227 (2022)) not checked against the publishers |
| Biasi, CNSNS 103 (2021) 106014, arXiv:2104.05728 | journal ref and DOI | OK |
| Buckmaster, Cao-Labora, Gómez-Serrano, Forum Math. Pi 13 (2025) e6, arXiv:2208.09445 | journal ref and DOI | MINOR: the review cites the 2022 preprint |
| Jenssen, arXiv:2501.09037; Donninger, Schörkhuber, arXiv:2406.16597; Shao, Wei, Zhang, arXiv:2403.11471; Sandine, arXiv:2310.18870; Singh, arXiv:2402.00062; Cicortas, Kehle, arXiv:2412.09540 | titles and authors | OK as preprints |
| Tao, Anal. PDE 9 (2016) 1999, arXiv:1602.08059 | journal ref and DOI | OK |
| Guo, Hadžić, Jang, Schrecker, ARMA 246 (2022), arXiv:2107.12056; Guo, Hadžić, Jang, CMP 386 (2021), arXiv:2011.01013; Guo, Hadžić, Jang, arXiv:2112.10826 | DOIs where given | OK |
| Glogić, arXiv:2104.01839 (Adv. Math. 408 (2022) per the review) | title | PARTIAL: journal not on the arXiv record |
| Bizoń, CMP 215 (2000), math-ph/9910026 | DOI 10.1007/s002200000291 | OK |
| Martín-García, Gundlach, PRD 68, 024011 (2003), gr-qc/0304070 | journal ref and DOI | OK |

### Gap statement

- **Not read.** Every primary source of Secs. VI and VII. §9 states each result as the review gives it, so a row's
  "known" and "open" columns are the review's account, as of v1.
- **Not searched.** Work after the review on the open items of §9.1 (for example, a numerical count of the Euler
  implosion modes). Each recommended task of §9.3 starts with that search.

### Recommended tasks

REVIEW_GHMG25.md §9.3.

## Addendum (2026-11-14, issue #802): what the literature offers past the large-D wall

**Question.** What do other groups' formulations, the large-D effective theory and work since 2024 offer for the
continuation past the wall of notes/LARGE_D_WALL.md, and does any paper report a turning point, a branch that ends,
or a loss of the self-similar critical solution at large D? The answer is in LARGE_D_WALL.md, "What the literature
offers". This addendum records the sources.

**How read.** Each paper below was read from its arXiv TeX source (the e-print, unpacked and read as text), except
where marked *abstract only*. Bibliographic data were checked against INSPIRE (record ids below) and the arXiv
listing. The reading complements notes/LARGE_D_LITERATURE.md (2026-11-03), whose method survey is not repeated, and
notes/RT_FORMULATION.md, which evaluates EEG26b's formulation in detail.

**Search.** INSPIRE `refersto:recid:N` for the papers citing EEG26b (3223940: none yet), EEG (3109820: 5), EEGJ
(3118614: 5), Clark–Pimentel (2912179: 7), Rozali–Way (1684230: 13) and Emparan–Suzuki–Tanabe (1221232: 238, filtered
to 2024 on and to collapse, critical, self-similar or scalar in the title). `WebSearch`: "critical collapse
self-similar solution large dimension turning point branch ends fold Choptuik" (extended); "Choptuik critical
solution higher dimensions 2025 2026 arXiv echoing period numerical large D"; "discretely self-similar solution ceases
to exist critical dimension bifurcation self-similar blowup branch". The one fold the searches returned is this
project's own σ-model fold (README), not outside work. A text search of all eleven TeX sources for "turning point",
"fold bifurcation", "saddle-node", "ceases to exist", "disappear" and "branch ends/terminates/merges" found no
statement about the critical solution's branch.

| Work | Grade | Read | What it contains and does not contain (quotes with locators) |
|---|---|---|---|
| **C. Ecker, F. Ecker, D. Grumiller**, *Critical collapse remains discretely self-similar at large D*, arXiv:2611.07007v1 (4 Nov 2026; the only version), INSPIRE 3223940 (EEG26b) | P3 for the large-D chain | Whole TeX source | **Variables.** Reiterer–Trubowitz's (μ, ω₁, ω₂±, ω₃±, ω₄±) on the parity-extended domain ξ ∈ [−1, 1] (section "Einstein--Klein--Gordon equations"). **Discretization.** "a spectral method on the domain (t,ξ)∈[0,4π]×[−1,1], expanding in a Fourier basis in t and in a Chebyshev basis in ξ" with "N_Fourier=40 and N_Chebyshev=80", "11200 degrees of freedom", Newton–Raphson, "Typically, after four iterations the residual is brought down to ‖Ω⁺ᵢ‖∼10⁻²⁵", and "Starting from D=4 we sequentially increase D in steps of 1/2, taking linear extrapolations of the two previous converged results as initial guesses" (section "Numerical setup"). **Horizon and precision.** "at successively larger values of D a second (singular) solution branch approaches the critical solution. This renders the Jacobian close to singular and requires increased numerical precision to converge on the regular solution branch"; the gmp library stores dyadic numbers, "All internal arithmetic is performed with exact operations on these objects. Rounding only becomes necessary once the Jacobian is inverted at each Newton step, which we need to do with increasingly higher precision as D grows" (same section). The SM's "Choice of numerical scheme" adds that the singular branch near the SSH "scales as (1−x)^{(D−4+f(D))/(2−f(D))}" and that "Since the exponent grows approximately as D/2, distinguishing the two branches by a Taylor expansion requires a number of terms that grows with D/2". **Range and the top.** "we construct critical DSS solutions up to D=200" (section "Numerical results"); Table 1 (SM) lists Δ to six decimals up to D = 200, in steps that widen from 0.0005 near D = 3 to 1 above D = 28, with EEGJ's values for 3.046 ≤ D ≤ 5.5 (its caption). **Not there.** The precision used at any D, the Jacobian's conditioning, a reason for stopping at 200, any convergence test in N_Fourier or N_Chebyshev at large D, and any sign of degradation near the top. No turning point or branch end: "Thus, critical collapse remains DSS at large D" (section "Summary and outlook"). Outlook: large-D numbers from first principles "will likely require to add instanton corrections of the form e^{−1/ε}", and "it may be necessary to extend the solution beyond the SSH and to match with the Rozali--Way regime" (same section). |
| **C. Ecker, F. Ecker, D. Grumiller, T. Jechtl**, SciPost Phys. 20, 176 (2026), arXiv:2602.10185 (v2; the e-print of 2026-05-21), INSPIRE 3118614 (EEGJ) | P3 | Whole TeX source, with its reference list (`main.bbl`) | **Method.** Martín-García–Gundlach's: series at cutoff surfaces near the centre and the SSH and shooting between them (Sec. 4.1); the SSH cutoff is 1 − 10⁻³ (D < 4.8) or 1 − 10⁻² (4.8 ≤ D ≤ 5.5) and its Taylor series runs "up to O((1−x_r)²) for D<4.8 and up to O((1−x_r)³) for 4.8≤D≤5.5". **The top of the range.** "At the high end, we stopped our algorithm at D=5.5 because in higher dimensions, we no longer can reliably discriminate between the regular and the singular branches at the SSH. This issue could be resolved by going to higher orders in the Taylor expansion near the SSH" (Sec. 8.1). **The mechanism.** "Ironically, the main problem is that the singular branch gets less and less singular the higher the dimension and therefore, is harder to discriminate numerically from the regular branch" (Sec. 8.3, "Large D"). App. B: the singular contribution is "suppressed by construction" only to the truncation order, and the branch ψ₊ ∼ (x − 1)^δ has δ = (2⟨ψ₋₀²⟩ + D − 4)/(2 − 2⟨ψ₋₀²⟩) (the equation labelled `eq:appB7` in the source), with "one periodic function worth of free data". Δ(D) has one maximum, at "D_crit=3.755726±10⁻⁶", and "We have not found any indications for other extrema in the function Δ(D)" (Sec. 5.2). **Resolves the earlier entry.** The γ conjecture's "see for instance [12]" (Sec. 5.3) is `Emparan:2020inr`, the twelfth reference: Emparan and Herzog, RMP 92, 045005 (2020). INSPIRE lists Rozali–Way among the works EEGJ cite, which confirms the aggregator's listing. |
| **C. Ecker, F. Ecker, D. Grumiller**, PRL 136, 191401 (2026), arXiv:2601.14358, INSPIRE 3109820 (EEG) | P3 | Whole TeX source | Adds to the earlier entry: for the NNLO example at D = 300, "In the center, x=0, all curves are close to each other but near the SSH there are differences between these curves. This suggests that the large-D expansion converges fast in the center and slowly at the SSH" (Sec. "Example Solution"). "Numerically, going to large D is problematic because radial gradients get steeper with increasing dimension" (Introduction). |
| **M. Rozali, B. Way**, JHEP 11 (2018) 106, arXiv:1807.10283, INSPIRE 1684230 | P4 (as before) | Whole TeX source (completes the earlier entry, which stopped at Sec. 2.3) | The arXiv title is *Gravitating Scalars and Critical Collapse in the Large D Limit*; the journal's is *Gravitating scalar stars in the large D limit*. Schwarzschild gauge, τ = √D t and A = 1 − A₀/D (Sec. 2.2); AdS probe, backreaction, matching, higher orders, oscillatons and boson stars (Sec. 3). Conclusions: "The metric we have chosen cannot have the continuous or discrete self-similarity exhibited by the finite D critical solution at the threshold of collapse"; "Perhaps an alternative gauge or scaling would allow for the critical solution ... to be constructed at large D"; the time scaling t ∼ 1/√D "has not yet appeared in any large D study of black holes". |
| **C. R. Clark, G. L. Pimentel**, JHEP 11 (2025) 017, arXiv:2504.10590, INSPIRE 2912179 | P3 (as before) | Whole TeX source (completes the earlier entry) | Matched asymptotics on the CSS ODE (Sec. 3, "Methodology: Matched Asymptotics"; App. A, method of regions). Region A is flat space; Region B is near the saddle point, with "the timescale associated with evolution close to the saddle point, x ∼ √(2ε)"; Region C uses "the strong interaction time variable x_C = √((q−1)/q)(x+c)/ε" (Sec. 3). "The existence of certain regions depends on the boundary conditions" and "The size of the regions does not scale solely with the relevant timescale" (Sec. 3). The CSS-breaking spectrum has "two critical dimensions, D=6 and D=10" (Sec. 5). DSS: "Extending these methods to systems with discrete self-similarity would require the development of additional techniques. This would likely involve introducing a Boltzmann-like hierarchy of equations, one for each partial wave" (Sec. 5). No DSS computation, no turning point. |
| **R. Emparan, C. P. Herzog**, *Large D limit of Einstein's equations*, RMP 92, 045005 (2020), arXiv:2003.11394, INSPIRE 1788193 | P2 | **Sec. X.C read in full** from the TeX source (the earlier row's flag FULL-TEXT-UNREAD is lifted for that section) | Sec. X.C, "Critical collapse and Choptuik scaling": "as D grows large, γ approaches the value 1/2", fit "γ≈½(1−1/D)" (and "½(1−1/(D+1))"); Δ "is in general hard to extract numerically, even more so as the number of dimensions increases". Scalings: near a black-hole horizon "t = t̄/D and r→1+ln 𝖱/D, i.e. ∂_t, ∂_r ∼ D"; Rozali–Way's "∂_t∼√D and ∂_r∼O(1)" turns the wave equation into the parabolic "∂²_τφ = (1/r)∂_rφ", the black hole/black string scaling "with t and r swapped". Rozali–Way's solution "is not the critical collapse that we seek -- it is not self-similar, and it is not a collapse". |
| **R. Emparan, R. Suzuki, K. Tanabe**, *The large D limit of General Relativity*, JHEP 06 (2013) 009, arXiv:1302.6382, INSPIRE 1221232 | P1 | TeX source, Secs. 1–3 and the near-horizon analysis | "a new scale appears owing to the very steep gradient, ∼D/r₀, of the gravitational potential near the horizon"; "The gravitational field is strongly localized within a region close to the horizon characterized by the scale r₀/D"; the near-horizon variable 𝖱 = rⁿ (the equation labelled `sR`); outside it "r^{−n} is a quantity that is exponentially small in 1/n and therefore does not yield any perturbative 1/n corrections". Black holes only; no matter collapse. |
| **R. Emparan, T. Shiromizu, R. Suzuki, K. Tanabe, T. Tanaka**, *Effective theory of black holes in the 1/D expansion*, JHEP 06 (2015) 159, arXiv:1504.06489, INSPIRE 1364747 | P1 | TeX source, Secs. 1–3 | "The gravitational field of a black hole is strongly localized near its horizon when the number of dimensions D is very large"; "This split into two scales makes it natural to try to integrate out the high-frequency, short-distance degrees of freedom to obtain a fully non-linear effective theory of the long-wavelength, decoupled dynamics" (Sec. 1); static neutral black holes, effective equations at LO and NLO. No matter, no self-similarity. |
| **R. Emparan, J. Rafecas-Ventosa, B. Way**, *General effective theories of black holes in the large D limit*, JHEP 04 (2026) 034, arXiv:2512.14186, INSPIRE 3093279 | P1 | TeX source: abstract, outline, Secs. 1–2 | The effective equations split into a "soap-bubble" embedding condition and evolution equations for "near-horizon fluctuations of O(1/D) amplitude over horizon scales of O(1/√D)"; "they form a parabolic system with a well-posed initial value problem", but "only on horizon scales of O(1/√D)", with a section on the ill-posedness at O(D⁰) lengths. Black holes only. |
| **L. Bridera, E. Gallo, T. Mädler**, Gen. Rel. Grav. 58, 83 (2026), arXiv:2606.13636, INSPIRE 3167952 | P1 | TeX source: Introduction and outline | An affine-null characteristic formulation of the n-dimensional Einstein–Maxwell–charged-scalar system for evolutions ("naturally suited to the study of charged scalar collapse in higher dimensions"). No critical solution, no numerical results on critical collapse. |
| **E. Sorkin, Y. Oren**, *On Choptuik's scaling in higher dimensions*, PRD 71, 124005 (2005), hep-th/0502034, INSPIRE 676110 | P2 | TeX source, the Introduction and the Discussion | Evolutions for 4 ≤ D ≤ 11: "our numerical tools did not take us further than D=11, we were tempted to extrapolate our results beyond that. This extrapolation seems to indicate that Δ reaches a minimum and γ has a maximum somewhere in between 11≤D≤13" (Introduction). An extrapolated extremum of the observables, not a statement about the branch's existence. |
| **C.-H. Wu**, PRD 114, 044092 (2026), arXiv:2606.17135; **C.-H. Wu**, arXiv:2610.20705; **M. Tomašević, C.-H. Wu**, JHEP 04 (2026) 151, arXiv:2509.03584 | P1 | Abstract only *(unverified beyond the abstracts)* | Semiclassical (one-loop) backreaction on critical spacetimes in 2+1, 3+1 and large D: a quantum growing mode, a mass gap, trapped surfaces. Classical critical branch not treated. |
| **M. Järvinen, L. B. Putra, D. Weissman**, arXiv:2611.10203 | — | Abstract only | Large-D methods for holographic Einstein–dilaton theories; "critical" in the sense of nearly critical field theories. Not critical collapse. |

**Corrections to earlier records.**
- notes/LARGE_D_LITERATURE.md §3 (2026-11-03) states "Nobody else has a DSS solution past D = 14". EEG26b (posted the
  next day) reports solutions to D = 200.
- The row for Emparan and Herzog above (§1) marks Sec. X.C FULL-TEXT-UNREAD, while LARGE_D_LITERATURE.md §3 marks it
  *read*. It is now read in full from the TeX source (this addendum).
- The EEGJ row (§1) could not identify the γ conjecture's Ref. [12]. It is Emparan and Herzog, RMP 92, 045005 (2020).
- Issue #802 attributes the computation to D = 200 to EEGJ (arXiv:2602.10185). EEGJ stop at D = 5.5. The D = 200 work
  is EEG26b (arXiv:2611.07007), by three of the same authors.

**Verification** (REF_CHECK.md). Every entry above matched its INSPIRE record (authors, title, journal, volume, article
number, DOI) and the arXiv listing. EEG26b, Wu 2610.20705 and Järvinen et al. have no journal reference on INSPIRE.
Rozali–Way's arXiv and journal titles differ, as noted.

**Gap statement.** Not read: Reiterer–Trubowitz's Sec. 3 again for this issue (RT_FORMULATION.md has it), the large-D
membrane literature beyond the three papers above, and Garfinkle–Cutler–Duncan, Bland et al. and Taves–Kunstatter
(their ranges are in LARGE_D_LITERATURE.md §3). EEG26b's code is announced for "a future publication" and was not seen.

## Addendum (2026-12-02, issue #359): the self-similar families of SUPERCRITICAL.md, and D-dimensional κ ≠ 0 families

**Question.** Two parts.
- **Records.** Do the works that [SUPERCRITICAL.md](SUPERCRITICAL.md) §4.1 relies on contain what the note says, and
  are their records right? They are Roberts; Brady (1994, 1995); Oshiro, Nakamura and Tomimatsu; Frolov (1997, 1999);
  Kim, Moon and Yee; Clark and Pimentel; Rozali and Way; Brady, Choptuik, Gundlach and Neilsen (BCGN).
- **κ ≠ 0 in D dimensions.** Is there a published D-dimensional self-similar family of the massless scalar with κ ≠ 0,
  i.e. with ψ not invariant under the homothety, as in Brady's ψ = h̄(r/|u|) − κ ln|u|? If so, does it have a large-D
  limit, and is that limit the stationary solution of SUPERCRITICAL.md §1?

**How.**
- **Searches.** 21 web searches on 2026-12-02, listed in the ledger below. The INSPIRE citation chains promised on #359
  were not run. A curl to INSPIRE's API was refused in this session, and INSPIRE's record pages return no text to the
  fetch tool. Searches for citing works stood in for them.
- **Read.** PDFs fetched from search-result URLs were converted with pdftotext. Equations that came out garbled were
  read from page images. Read this session:
  - in full: Zhao (2015) and Soda–Hirata (1996);
  - Frolov (1999), the printed article (the author's copy), Secs. 1–3 and the references;
  - Brady (1995), Secs. I–III.A;
  - Clark–Pimentel (2025), Sec. 2.1 to Eq. (2.20) with footnote 7, and the outlook list of Sec. 5;
  - Antonelli–Hatefi (2020), the abstract, Sec. 2.1.3 and Secs. 4.2.2 and 4.2.5;
  - Kim–Moon–Yee (2002), ar5iv, through the fetch tool's quotes of Eqs. (2), (5), (6) and (9) and its section titles.
- **Not reread.** Brady (1994), Oshiro et al. (1994), Frolov (1997) and BCGN (2002) were read for SUPERCRITICAL.md §4.1
  in October 2026. Their rows repeat that reading, and only their records were checked now. Rozali and Way: §1 of this
  file and the #802 addendum.
- **Hashes and URLs** of the PDFs: `I359-mac/lit/read_log.md` of the raw-data repository.
- **Text addressed to an AI agent.** None in the sources read.
- **Inferences** are marked *inferred*.

### Closest works

| Row | Work | Read | What it contains | What it does not contain |
|---|---|---|---|---|
| K1 | **W. Zhao**, *Homothety and Quasi Self Similarity in Asymptotically Flat and AdS Spacetimes*, arXiv:1503.00666v1 (2015), MCTP-14-41 | In full | **A D-dimensional κ ≠ 0 family.** Symmetry (2.5), "φ ↦ φ + k log c" with g_ab ↦ c²g_ab, r ↦ cr, and solutions "scale invariant of type k" (Christodoulou's term). Ansatz φ = ∫₀^{r/u} γ(s)/s ds − k ln u, with x = log(r/\|u\|), y = ḡ/g, z = r/(uḡ). Autonomous system (2.11)–(2.13) with the constraint (2.14), in n_Z = D dimensions: "Our system agrees with that of Brady[8] when n = 4 and with that of Soda [9] when k = 0". **Fixed points** (2.17), (z, y, γ) = (√(n−2)/(k+√(n−2)), (n−3)/(n−2), √(n−2)), "conformally flat", metric (B.3)–(B.5). **Two classes**, k² ≥ n − 2 and k² < n − 2. In the first, "a transition from the fixed point to black holes" with exponent γ = (n−2)²/(4k²) (2.23), "a new critical exponent in the higher dimensions when k ≠ 0" (Sec. 4). Phase diagrams at n = 5 and 6. Sec. 3: AdS, where only quasi-self-similarity survives. | Any large-n limit; any n beyond 5 and 6; a journal reference (none on the arXiv page). |
| K2 | **J. Soda, K. Hirata**, *Higher Dimensional Self-similar Spherical Symmetric Scalar Field Collapse and Critical Phenomena in Black Hole Formation*, PLB 387 (1996) 271–277, gr-qc/9605023 | In full (14 pages) | Roberts reviewed (Sec. 2), with exponent 1/2 for M_AH/M_{u→−∞}, Eq. (29). Advanced Bondi coordinates in n dimensions, Eqs. (30)–(35). Ansatz φ = ∫₀^x γ(η)/η dη (37): "In general, the scalar field has more freedom, however, we do not consider it in this paper." Autonomous system (43)–(46); fixed point y_f = (n−3)/(n−2), z_f = 1, γ_f = ±√((n−2)/8π) (47), "a saddle point"; β = (n−3)/√(2(n−2)) (67). | κ ≠ 0 (left out by choice); large n. |
| K3 | **A. V. Frolov**, *Self-similar collapse of a scalar field in higher dimensions*, CQG 16 (1999) 407–417, gr-qc/9806112 | Printed article: Secs. 1–3 and the references | Ansatz (5), r = −uρ(z), φ = φ(z), z = −v/u, so κ = 0. Eq. (12), ẏ² = y² − 2 + c₁y^{−2(n−3)}. Qualitative properties in higher dimensions are credited to Soda–Hirata (his [13]). | κ ≠ 0; large n. |
| K4 | **H.-C. Kim, S.-H. Moon, J. H. Yee**, JHEP 02 (2002) 046, gr-qc/0108071 | ar5iv, Eqs. (2), (5), (6), (9) | Ansatz (2), r = xy(τ), φ = φ(τ), so κ = 0. Eq. (5), ẏ² = y² − 1 + c/y^{2(n−3)}; c*_n = (1/(n−3))((n−3)/(n−2))^{n−2} (9), falling with n. Abstract: "Higher dimensions seem to favor formation of black hole rather than other final states". | κ ≠ 0; a large-n discussion. |
| K5 | **C. R. Clark, G. L. Pimentel**, JHEP 11 (2025) 017, arXiv:2504.10590v2 | Sec. 2.1 to Eq. (2.20), footnote 7, Sec. 5's outlook | Eq. (2.17), "ϕ(u, x) = ϕ(x) − k log(−u), where k is an integration constant". Then: "here we make the further assumption that, within CSS solutions, the scalar field profile is scale-invariant. This sets k = 0" (2.19). Footnote 7: "There is a whole family of self-similar scalar field profiles, one of which is scale-invariant. The other cases are also interesting and were studied by Christodoulou [64]". **Sec. 5, outlook:** "Scale-varying scalar field: The phase space is much richer if we allow the CSS scalar field to vary with scale [64]. Describing the critical solutions in the large-D limit for this case would be particularly interesting". They cite Soda–Hirata and Frolov, not Brady 1995 or Zhao. | k ≠ 0 solutions at any D. |
| K6 | **P. R. Brady**, PRD 51 (1995) 4168–4176, gr-qc/9409035 | Secs. I–III.A | As in SUPERCRITICAL.md §4.1: ψ = h̄(r/\|u\|) − κ ln\|u\| (Eq. 2.8), classes split at 4πκ² = 1, the exact stationary solution (2.24)/(3.1). | Higher D. |
| K7 | **R. Antonelli, E. Hatefi**, *On self-similar axion-dilaton configurations*, arXiv:1912.00078v2 (JHEP 03 (2020) 074, *(unverified)*) | Abstract, Sec. 2.1.3, Secs. 4.2.2 and 4.2.5 | Einstein–axion–dilaton "in arbitrary spacetime dimensions", self-similar up to an SL(2, R) transformation. Parabolic class (19), τ(t, r) = f(z) + ω log(−t): "a shift of τ by a real constant", the analogue of κ for the axion. "arbitrarily large dimensions could in principle be probed numerically". In the parabolic class no solution was found at d = 4 ("We have not been able to identify any roots") or at d = 5. | A real massless scalar; any large-d result. |
| K8 | **M. D. Roberts**, GRG 21 (1989) 907 | Not read (record only) | Cited by K3, K4 and §4.1's sources as the κ = 0 family's origin. | (unread) |
| K9 | Brady 1994; Oshiro et al. 1994; Frolov 1997; BCGN 2002 | October 2026 (SUPERCRITICAL.md §4.1) | As recorded in §4.1: the Roberts family at D = 4 (Brady 1994, Oshiro et al.); the perturbations of critical Roberts (Frolov 1997); the stiff-fluid CSS solutions with κ ≠ 0 at D = 4 (BCGN). | κ ≠ 0 in higher D. |

### Against SUPERCRITICAL.md

- **Zhao's fixed point is the stationary solution of §1, at every n** (*checked symbolically*,
  `solver/supercrit/zhao_map.py`, exit 0; controls `--mutate=k` and `--mutate=b` exit 1).
  - Map it with n_Z = n + 2, k = √n κ and the retarded coordinate \|u\| = (−t)^q r^{1−q}, q = κ/(1 + κ).
  - Then g and ḡ are Zhao's (B.3) with u read as \|u\|, his φ with γ = √(n_Z − 2) equals ψ = −√n κ ln(−t), and his
    field equations (2.6)–(2.9) hold on the u < 0 patch.
  - (z, y, γ) is his (2.17) and solves (2.11)–(2.13).
  - Since r/\|u\| = (r/(−t))^q, his characteristic polynomial (B.1) in λ_Z = λ/q is a constant times the bracket of §1,
    (1 − κ²)λ² − κ²nλ − 2κ²n. His derivation shares nothing with `y1_modes.py`'s.
- **His class boundary k² = D − 2 is κ = 1**, the value where §1's bracket changes form and where §4.2 places Brady's
  4πκ² = 1. The CSS members of the supercritical branch, with κ_f = fβ, are type-k solutions with k = √n κ_f
  (*inferred*: they are CSS with ξ(ψ) = −√n κ_f).
- **No large-D limit is taken in K1–K7.** Clark and Pimentel name the large-D limit of the k ≠ 0 case as an open
  direction (K5).

### Search ledger (2026-12-02)

| # | Query (abridged) | Mode | Found |
|---|---|---|---|
| 1–5 | Roberts 1989; Brady 1995; Brady 1994; Frolov 1999; Kim–Moon–Yee (titles and journals) | standard | records |
| 6–8 | Frolov 1997; Oshiro et al.; BCGN (titles and journals) | standard | records |
| 9 | Soda–Hirata, PLB 387 271 | standard | gr-qc/9605023 |
| 10 | homothetic massless scalar, n dimensions, ln term, generalization of Brady | extended | **Zhao, arXiv:1503.00666** |
| 11 | Brady 1994's published title, CQG 11 1255 | standard | INSPIRE record 1235881 (title only) |
| 12 | self-similar stiff fluid, higher dimensions | standard | Harada–Maeda gr-qc/0311014 (D = 4); nothing in D dimensions |
| 13 | Hirschmann–Wang, gr-qc/9802065 (Frolov 1999's [19]) | standard | not found |
| 14 | Soda–Hirata's DOI | standard | records |
| 15 | "type k" or kinematic self-similarity, scalar, higher dimensions | extended | Banerjee–Chakrabarti 1701.04235 (D = 4); Zhang–An 1509.07954 (D = 4); An–Zhang–Lü (4D lifted to 6D vacuum) |
| 16 | works citing Zhao 2015 | standard | none found |
| 17 | φ = h(x) + κ ln t in D dimensions | standard | Antonelli–Hatefi 1912.00078 (axion-dilaton analogue) |
| 18 | Zhao's arXiv abstract page | standard | record |
| 19 | Brady 1994's DOI | standard | INSPIRE title again; no page rendered |
| 20 | Christodoulou's naked-singularity solutions in higher dimensions | standard | An–Zhang–Lü 1509.07956; arXiv:2210.11325 (D = 4) |
| 21 | Hirschmann–Wang–Wu, scalar collapse in 2+1 | standard | gr-qc/0207121 (D = 3) |

Opened and set aside as D = 4 only: Zhang and An, arXiv:1509.07954 (κ ln(−u) with an exponential potential, Eq. (15));
Banerjee and Chakrabarti, arXiv:1701.04235 (ϕ(z), no ln term).

### References checked

Checked per [REF_CHECK.md](REF_CHECK.md) against the pages named. Verdicts as there.

| Entry | Checked against | Verdict |
|---|---|---|
| M. D. Roberts, *Scalar field counterexamples to the cosmic censorship hypothesis*, Gen. Rel. Grav. 21 (1989) 907–939, doi:10.1007/BF00769864 | MaRDI portal record Q1122804 (title, author, journal, 1989, DOI, zbMATH 0676.53093); volume and first page from Frolov 1999's printed references | PARTIAL: last page 939 only from a search summary |
| P. R. Brady, *Analytic example of critical behaviour in scalar field collapse*, CQG 11 (1994) 1255–1260, gr-qc/9402023 | arXiv page (title *Does scalar field collapse produce 'zero mass' black holes?*, no journal-ref); published title from INSPIRE record 1235881's search title; journal from Frolov 1999's printed references and Clark–Pimentel's [7] | PARTIAL: the INSPIRE and IOP pages did not render; DOI 10.1088/0264-9381/11/5/012 only from a search summary |
| P. R. Brady, PRD 51 (1995) 4168–4176, gr-qc/9409035, doi:10.1103/PhysRevD.51.4168 | arXiv page (journal-ref, DOI) | OK |
| Y. Oshiro, K. Nakamura, A. Tomimatsu, *Critical Behavior of Black Hole Formation in a Scalar Wave Collapse*, PTP 91 (1994) 1265–1270, gr-qc/9402017, doi:10.1143/PTP.91.1265 | arXiv page | OK |
| A. V. Frolov, *Perturbations and Critical Behavior in the Self-Similar Gravitational Collapse of a Massless Scalar Field*, PRD 56 (1997) 6433–6438, gr-qc/9704040, doi:10.1103/PhysRevD.56.6433 | arXiv page | OK |
| A. V. Frolov, *Self-similar collapse of a scalar field in higher dimensions*, CQG 16 (1999) 407–417, gr-qc/9806112 | printed header of the published article (PII S0264-9381(99)95720-9); the arXiv page gave HTTP 500 twice | OK; DOI not seen |
| H.-C. Kim, S.-H. Moon, J. H. Yee, *Dimensional Dependence of Black Hole Formation in Self-Similar Collapse of Scalar Field*, JHEP 02 (2002) 046, gr-qc/0108071, doi:10.1088/1126-6708/2002/02/046 | arXiv page (v2; v1's title lacks "Self-Similar") | OK |
| P. R. Brady, M. W. Choptuik, C. Gundlach, D. W. Neilsen, *Black-hole threshold solutions in stiff fluid collapse*, CQG 19 (2002) 6359–6376, gr-qc/0207096, doi:10.1088/0264-9381/19/24/306 | arXiv page | OK (settles §4.1's page number) |
| J. Soda, K. Hirata, PLB 387 (1996) 271–277, gr-qc/9605023, doi:10.1016/0370-2693(96)00995-1 | arXiv page | OK |
| W. Zhao, arXiv:1503.00666 (v1, 2 Mar 2015) | arXiv page: no journal-ref, no DOI | OK as a preprint |
| C. R. Clark, G. L. Pimentel, JHEP 11 (2025) 017, arXiv:2504.10590 | this file, §1 and the #802 addendum | OK (earlier) |
| M. Rozali, B. Way, JHEP 11 (2018) 106, arXiv:1807.10283 | this file, the #802 addendum | OK (earlier) |
| R. Antonelli, E. Hatefi, arXiv:1912.00078v2 | the PDF's title page; JHEP 03 (2020) 074 only from a Springer URL in a search result | PARTIAL |

### Gap statement

- **Not read.** Roberts (1989); Christodoulou, *Examples of naked singularity formation in the gravitational collapse
  of a scalar field*, Ann. Math. 140 (1994) 607–653 (as K1 and K5 cite it, *(unverified)*), the 4D source of the
  type-k notion; Hirschmann–Wang–Wu (D = 3); An–Zhang–Lü beyond the search summary.
- **Citation chains.** Not run (above). Forward chains from Brady 1995, Soda–Hirata, Zhao and Clark–Pimentel are the
  closest unrun search. A κ ≠ 0 family in D dimensions with a large-D limit would most likely cite one of them.
- **Dryness.** One round of 21 searches. The eleven after the find of Zhao (searches 11–21) added no D-dimensional
  κ ≠ 0 family of the massless scalar. The search is not dry, since no forward chain was run.

### Discrepancies and proposed text

1. **SUPERCRITICAL.md §4.1–4.2 said no D-dimensional κ ≠ 0 family was found.** Zhao (2015) has one. The note now cites
   it and the check above.
2. **Zhao's class II sentence disagrees with his own (B.1).** For k² < n − 2 he writes that λ₁,₂ "are both positive".
   His (B.1) then has a negative constant term, so its roots have opposite signs: a saddle, as §1's bracket also has
   for κ < 1. His printed (B.2) has (n−2)²(1 − 2z) where (B.1)'s discriminant has (n−2)²(1 − z)². The printed formula
   does not solve (B.1), and with (1 − z)² it does (`zhao_map.py`, Part 2).
3. **Zhao's exponent (2.23) rests on (2.20), which is not the spectrum of his (2.18)–(2.19) as printed.** The linear
   part of (2.18)–(2.19) has determinant 4k²(n−3)/(n−2) > 0, while (2.20)'s eigenvalues multiply to −4k²(n−3)/(n−2).
   The expansion point is a fixed point of (2.18)–(2.19) only at k² = n − 2 (`zhao_map.py`, Part 2). So the exponent
   is not used anywhere here.
4. **No novelty sentence** was added by this task. Any sentence about the large-D κ ≠ 0 family should credit Zhao for
   the family at finite D, Brady for D = 4, and Clark–Pimentel for naming the large-D case as open.

### Recommended tasks

1. **The supercritical branch as trajectories of Zhao's system.** Map the CSS leading-order family of SUPERCRITICAL.md
   §1 into Zhao's (y, z, γ) at n_Z = n + 2, k = √n κ_f. Check that it solves (2.11)–(2.13) to leading order in 1/n,
   with a mutated k as the control. This is an independent derivation of the branch, and it places the two branches
   on his phase diagrams.
2. **Citation chains.** Run INSPIRE `refersto` on Brady 1995 (gr-qc/9409035), Soda–Hirata, Zhao and Clark–Pimentel
   from a machine where INSPIRE's API answers. Read every work that treats κ ≠ 0 (type k) in D > 4.

## Addendum (2026-12-02, issue #1152): below the sonic closing, 3 < D < D*

For [LOW_D_BELOW.md](LOW_D_BELOW.md). The question: what is published for 3 < D < D* ≈ 3.04312, and what the 2+1
literature says about the critical solution at D = 3.

- **How the sources were reached.** WebSearch, then WebFetch on URLs from the results. WebFetch saves a PDF it cannot
  read; the copy was converted with `pdftotext -layout`, and tables and equations were read from `pdftoppm -r 110`
  page images. INSPIRE was not used (its record pages return no text to the fetch tool, and the shell cannot reach
  it).
- **Read in full or in the parts named.** Bland's thesis (Ch. 4.1, §4.2.1–4.2.3, Tables 4.1 and 4.4, the fits of
  pp. 154–156, as page images where the OCR is garbled); Garfinkle (2001) and Garfinkle–Gundlach (2002) in full;
  Jałmużna–Gundlach–Chmaj (2015), Secs. I–II and the scaling results; Clément–Fabbri (2001, 2002), abstracts,
  introductions and the exponent; Pretorius–Choptuik (2000) on ar5iv.
- **Abstract only.** Husain–Olivier (2001).
- **Hashes and URLs:** `I1152-mac/lit/read_log.md` of the raw-data repository.
- **Text addressed to an AI agent.** None in the sources read.

### Closest works

| Row | Work | Read | What it contains | What it does not contain |
|---|---|---|---|---|
| B1 | **J. B. Bland**, *Dimension Dependence of the Critical Phenomena in Gravitational Collapse of Massless Scalar Field*, PhD thesis, University of Manitoba (2007), MSpace handle 1993/20437 | Ch. 4 as above | **The only evolutions below D\*.** Table 4.4 (p. 149), columns d, Δ, γ: d = 3.02, Δ = 2.083 ± 0.024, γ = 0.1379 ± 0.0042; nine more rows to d = 4. A double-null code in C, double precision; initial grids of 8,000–12,000 points; a* "at or near the level of machine code precision". Δ from a sine fit to the central matter field of the supercritical run closest to a*, data with −log(u* − u) < 2.5 dropped. Both ± from varying u* (Δ) or a* (γ) while the fit's R² stays within 0.0001 of its maximum (Table 4.1, p. 129; p. 141). Fits toward d = 3: γ → about 0.1 (Fig. 4.12); Δ(3) = 1.5 ± 0.6 from the best fit (Fit 9), while Fit 10 diverges there (p. 156). | A resolution study below d = 4; any value of Δ quoted with more than three decimals; d below 3.02 |
| B2 | **F. Pretorius, M. W. Choptuik**, PRD 62, 124012 (2000), gr-qc/0007008 | ar5iv: abstract, method, scaling | 2+1 with Λ < 0: CSS critical solution, γ = 1.2 ± 0.05; "the cosmological constant is essential for black holes to form, yet apparently it plays very little role in the solution at the threshold" | D > 3 |
| B3 | **V. Husain, M. Olivier**, CQG 18, L1–L10 (2001), gr-qc/0008060 | abstract | double-null evolutions in AdS₃; apparent-horizon radius exponent about 0.81 | (unread beyond the abstract) |
| B4 | **D. Garfinkle**, PRD 63, 044007 (2001), gr-qc/0008023 | in full | CSS ansatz φ = cT + ψ(R) with Λ neglected, so the scalar obeys the flat wave equation; ψ regular at the origin, Eq. (17); the metric "is smooth at w = 0 provided that q = n where n is a positive integer", 4πc² = 1 − 1/(2n), Eq. (22); "For n = 1 the spacetime is the 2+1 dimensional Robertson-Walker metric"; n = 4 agrees with Pretorius–Choptuik's data inside the light cone | the perturbation spectrum; D > 3 |
| B5 | **D. Garfinkle, C. Gundlach**, PRD 66, 044015 (2002), gr-qc/0205107 | in full | perturbations of B4: k = m/(2n), "the CSS background solution with index n has n − 1 unstable (k > 0) modes"; the one-mode solution is n = 2 (k = 3/4), while γ = 1.2 ± 0.05 "corresponds to k = 0.83 ± 0.04" and the data fit n = 4 (k = 7/8, two more unstable modes) | D > 3 |
| B6 | **G. Clément, A. Fabbri**, CQG 18, 3665–3680 (2001), gr-qc/0101073; NPB 630, 269–292 (2002), gr-qc/0109002 | abstracts, introductions, exponents | exact and quasi-CSS collapsing solutions in AdS₃; γ = 2/5 and γ = 0.4 | D > 3 |
| B7 | **J. Jałmużna, C. Gundlach, T. Chmaj**, PRD 92, 124044 (2015), arXiv:1510.02592 | Secs. I–II, scaling results | the n = 4 Garfinkle solution matched at the light cone and corrected for Λ: "only C3 at the lightcone and has three growing modes. We conjecture that pointwise it is a good approximation to a yet unknown true critical solution that is analytic with only one growing mode"; γ = 8/7 and δ = 16/23 predicted; the light cone is an apparent horizon, and the continuation of Garfinkle's solutions through it has a spacelike singularity for all n | D > 3 |

Opened and set aside: Jałmużna and Gundlach, PRD 95, 084001 (2017), arXiv:1702.04601 (the rotating case, D = 3);
Tomašević and Wu, JHEP 04 (2026) 151, arXiv:2509.03584 (semiclassical corrections to the 2+1 and 3+1 solutions;
title page and abstract only).

### Against the notes

- **The 0.1379 ± 0.0042 that this repository quotes as Bland's Δ at 3.02 is his γ** (B1, Table 4.4). This file's
  2026-11-04 entry, LOW_D_SPEEDUP.md's table and the README carry it (LOW_D_BELOW.md §5).
- **Bland's Δ agrees with ours from d = 3.05 to 4 within 1.7 of his error bars, and lies 5.0 of them below the
  continuation of our Δ(D) at 3.02** (`I1152-mac/bland_vs_ours.csv`).
- **LOW_D.md §9 marked Bland's thesis values *(unverified)*.** B1 now verifies Table 4.4.
- **The 2+1 critical solution (B2–B7) is CSS, needs Λ < 0, and has γ ≈ 1.2.** Nothing read connects it to the
  asymptotically flat family as D → 3⁺, where Bland's γ falls toward 0.1.

### Search ledger (2026-12-02)

| # | Query (abridged) | Mode | Found |
|---|---|---|---|
| 1 | Bland thesis title, Manitoba, MSpace | standard | the MSpace item and its PDF |
| 2 | Jałmużna–Gundlach–Chmaj, arXiv 1510.02592 | standard | record and PDF |
| 3 | Garfinkle, exact solution for 2+1 critical collapse | standard | gr-qc/0008023 |
| 4 | Garfinkle–Gundlach, perturbations of the exact solution | standard | gr-qc/0205107 |
| 5 | 2+1 critical collapse, CSS, one growing mode, AdS, after 2017 | standard | Clément–Fabbri (B6); gr-qc/0404033; gr-qc/0109009 |
| 6 | Pretorius–Choptuik, PRD 62 124012 | standard | gr-qc/0007008; Jałmużna–Gundlach 1702.04601 |
| 7 | 2+1 critical collapse, Garfinkle solution, analytic critical solution, 2021–2025 | extended | B7 again; gr-qc/0112023; Tomašević–Wu 2509.03584 |
| 8 | Husain–Olivier, CQG 18 L1 | standard | gr-qc/0008060; arXiv:1309.1629 and a comment on it, 1401.4093 |

### References checked

Checked per [REF_CHECK.md](REF_CHECK.md) against the pages named. Verdicts as there.

| Entry | Checked against | Verdict |
|---|---|---|
| J. B. Bland, PhD thesis, U. Manitoba (2007), handle 1993/20437 | the PDF's title page and the MSpace item page | OK |
| F. Pretorius, M. W. Choptuik, PRD 62, 124012 (2000), gr-qc/0007008 | arXiv page | OK |
| V. Husain, M. Olivier, CQG 18, L1–L10 (2001), gr-qc/0008060, doi:10.1088/0264-9381/18/2/101 | arXiv page | OK |
| D. Garfinkle, PRD 63, 044007 (2001), gr-qc/0008023 | arXiv page | OK |
| D. Garfinkle, C. Gundlach, PRD 66, 044015 (2002), gr-qc/0205107 | arXiv page | OK |
| G. Clément, A. Fabbri, CQG 18, 3665–3680 (2001), gr-qc/0101073 | arXiv page | OK |
| G. Clément, A. Fabbri, NPB 630, 269–292 (2002), gr-qc/0109002 | arXiv page | OK |
| J. Jałmużna, C. Gundlach, T. Chmaj, PRD 92, 124044 (2015), arXiv:1510.02592 | arXiv page | OK |
| J. Jałmużna, C. Gundlach, PRD 95, 084001 (2017), arXiv:1702.04601 | arXiv page | OK |
| M. Tomašević, C.-H. Wu, JHEP 04 (2026) 151, arXiv:2509.03584 | the article's first page (OSTI copy) | OK |

### Gap statement

- **Not read** (titles from search results; authors not checked): gr-qc/0404033, "Approximately self-similar
  critical collapse in 2+1 dimensions"; gr-qc/0112023, "Analytical approach to critical collapse in 2+1 dimensions";
  gr-qc/0109009, "Analytical approach to critical scalar field collapse"; arXiv:1309.1629, "Critical scalar field
  collapse in AdS₃: an analytic approach", and the comment on it, arXiv:1401.4093. Also Hirschmann–Wang–Wu,
  gr-qc/0207121 (the #359 ledger), and Husain–Olivier beyond its abstract. The titles say D = 3 for all but
  gr-qc/0109009.
- **Citation chains.** Not run (no INSPIRE). A forward chain from Bland's thesis and from Bland et al. (2005) is the
  closest unrun search for evolutions below D = 3.05.
- **Dryness.** One round of 11 searches, eight of them listed above (the other three were for the records of
  a work that cites B1). No work with D strictly between 3 and 3.05 was found besides B1. The search is
  not dry, since no forward chain was run.

## Addendum (2026-12-03, issue #344): the literature entries of EEG_PROFILE.md section 5

**Question.** What do the four works that EEG_PROFILE.md §5 cites for the profile forms contain, and do any of them
contain a geometric, rational or Poisson-kernel profile of the form of Eq. (16) of arXiv:2611.07007? Those entries were
drafted from partial reads; this addendum is their canonical place, and §5 points here.

**Search and reading (2026-12-03).** No search was run: the four works were named. Each page was downloaded and read as
text. Metadata: INSPIRE's REST record (`inspirehep.net/api/literature?q=arxiv:...`) and the arXiv listing. Content: the
ar5iv HTML of Rozali–Way and of Price–Pullin, the arXiv HTML v1 of 2601.14358 and of 2611.07007, searched for the words
"geometric", "rational", "Poisson", "pole" and read at the cited passages. The
published numbering of Rozali–Way's equations was read from the journal PDF of JHEP 11 (2018) 106 (REF_CHECK.md,
addendum of this date); it is the numbering of arXiv v1.

| Work | Metadata checked | Read | Contains | Does not contain |
|---|---|---|---|---|
| **Rozali, Way**, JHEP 11 (2018) 106, arXiv:1807.10283 | INSPIRE: *Gravitating scalar stars in the large D limit*, Rozali, Way, DOI 10.1007/JHEP11(2018)106; arXiv listing: submitted 26 Jul 2018, one version, titled *Gravitating Scalars and Critical Collapse in the Large D Limit* | whole ar5iv text, Secs. 2.1–2.3 and 3.1–3.5 | the leading-order equations (2.8a–c) and the exact oscillaton Eq. (2.9), $`\varphi_0 = \tanh^{-1}(\epsilon e^{-\omega^2r^2/2}\sin(\omega\tau-\tau_0))`$: one frequency; its divergence at $`\epsilon^2e^{-r^2}=1`$, $`r_{\rm div}=\sqrt{2(\epsilon-1)}`$ (2.11), hence $`\gamma = 1/2`$ with the caveat "it remains unclear whether"; the AdS oscillaton, Sec. 3.5, Eq. (3.20), $`\varphi_0 = e^\rho\tanh^{-1}(E_0e^{-\rho}\sin(\tau-\tau_0))`$ | any geometric, rational or Poisson-kernel profile (none of the four words occurs); a DSS profile |
| **Ecker, Ecker, Grumiller**, PRL 136, 191401 (2026), arXiv:2601.14358 | REF_CHECK.md (2026-10-21: DOI 10.1103/qgl5-5l3t); not rechecked | arXiv HTML v1, text | Eq. (20), $`\Delta = \lvert\beta''\rvert/(3\lvert\beta'\rvert)`$ at $`\beta=0`$; Eq. (21), the two-mode example $`\beta = \cos2\pi\tau + \sin(6\pi\tau)/A`$, $`A\approx15.9476`$, $`\Delta=1`$. In EEG_PROFILE.md's notation a two-term truncation, $`\lvert w\rvert = 1/A = 0.0627`$, $`\delta=\pi/2`$ | a geometric series or a Poisson kernel (neither word occurs) |
| **Ecker, Ecker, Grumiller**, arXiv:2611.07007v1 | INSPIRE and the arXiv listing: *Critical collapse remains discretely self-similar at large D*, C. Ecker, F. Ecker, D. Grumiller, submitted 4 Nov 2026, gr-qc, no journal reference | HTML v1, text (the Δ∞ passages again in #346) | Eq. (16), $`\tilde\beta = A_*\,\mathrm{Re}[e^{i\theta}/(1+qe^{i(2\theta+\delta)})]`$ with $`q\approx0.0551`$, $`\delta\approx0.0985`$, $`A_*\approx3.8455`$; its closed form (S58) and norm $`A_*^2/(2(1-q^2))`$ (S60) | the singularity distance, the Poisson-kernel, reciprocal-oscillator or ellipse readings, an antiderivative (none of "pole", "Poisson", "ellip", "reciprocal", "antiderivative" occurs) |
| **Price, Pullin**, PRD 54, 3792 (1996), gr-qc/9601009 | INSPIRE: *Analytic approximations to the space-time of a critical gravitational collapse*, DOI 10.1103/PhysRevD.54.3792, pp. 3792–3799; arXiv listing: submitted 9 Jan 1996 (title spelled "spacetime") | whole ar5iv text, through the references | a "quiescent" and an "oscillatory" region with a moving "transition edge", a flat-spacetime scalar field solution in each, and a qualitative nonlinear matching that gives "the right order of magnitude for the oscillations"; echoing as $`X(r,t) = X(e^\Delta r, e^\Delta t)`$ (Eqs. (12), (13)) | any geometric, rational or Poisson-type profile (none of "geometric", "rational", "Poisson", "pole", "profile" occurs). EEG_PROFILE.md marked this *(unverified)*; it is now read |

**Discrepancies, reported and not fixed.**

- Equation numbers of Rozali–Way. The notes cited the leading-order equations as (9a)–(9c), the oscillaton as Eq. (10)
  and $`r_{\rm div}`$ as Eq. (12). Neither arXiv v1 (the only version) nor the journal has those numbers: both have
  (2.8a–c), (2.9) and (2.11). Corrected in every place found, 21 in eight files (the notes LIT_REVIEW, EEG_PROFILE,
  DINF_ANALYTIC, LARGE_D_WALL, REFEREE_SIM and SUPERCRITICAL, and the docstrings of `oscillaton_lin.py` and
  `rw_oscillaton.py`); what was checked is in REF_CHECK.md. The paper's text has no Rozali–Way equation number.
- The earlier status cells said Rozali–Way's later sections and Price–Pullin's matching section were unread; both texts
  are complete in the ar5iv HTML fetched today.

**Gap statement.** In these four works and in the record already in this note, no geometric, rational or Poisson-kernel
profile of Eq. (16)'s form was found outside arXiv:2611.07007. That is a statement about the four texts read, not a
search of the literature.

## Addendum (2026-12-09, issue #1233): the ratio and series-analysis works behind `hp/taylor_discs.py`

**No novelty claim is made.** None of the works below was read: only their records were checked (REF_CHECK.md, addendum
of this date). The code and its report (`notes/TAYLOR_DISCS.md`) claim the ratio method as Domb and Sykes's and say
nothing about whether method B (a recurrence least squares in s = √(D − 3), written in Prony's idea) is in the
literature.

| Work | Metadata checked | Read | Contains | Does not contain |
|---|---|---|---|---|
| **Domb, Sykes**, Proc. R. Soc. Lond. A 240, 214–228 (1957), doi:10.1098/rspa.1957.0078 | Scilit record, 2026-12-08 | no | not established; used as the source of the ratio method for a radius and an exponent | not established |
| **Hunter, Baker**, Phys. Rev. B 19, 3808 (1979), "Methods of series analysis. III. Integral approximant methods" | record, 2026-12-08 | no | integral approximants (from the title) | whether a ratio method for complex singularities is in it, or in Parts I and II: *(unverified)* |
| **Mercer, Roberts**, SIAM J. Appl. Math. 50, 1547–1565 (1990), doi:10.1137/0150091 | record, 2026-12-08 | no | not established | whether it holds a ratio method for complex singularities: *(unverified)* |
| **Allen**, Technometrics 16, 125–127 (1974) | record, 2026-12-08 | no | not established | whether it defines e_i/(1 − H_ii): *(unverified)* |

## Addendum (2026-12-11): implosion mode counts, the Brownian 1/D series, the cubic NLS profile, the Hunter B fluid

Reads behind the checks of notes/HARMONY.md's implosion, Brownian, NLS and relativistic Hunter sections. "Read" says
how: pages seen directly, or the arXiv HTML read through a fetch tool that extracts passages and numbers (marked
"fetched").

| Work | How read | What it contains | What it does not |
|---|---|---|---|
| **Biasi**, CNSNS 103 (2021) 106014, arXiv:2104.05728v2 | fetched: Sec. 2 (ansatz, Z and τ), Sec. 3.1, 3.2.2, Table 1 | radial perturbations of smooth self-similar Euler implosions in d ≥ 2; (T − t) = T e^(−rτ); Table 1 at d = 3, ℓ = 2/(γ − 1) = 5: r₂ = 1.079404 (±3×10⁻⁶), Ω₁ = 0.78491 (±10⁻⁵); "the number of unstable SLMs of SSs associated with r_n(ℓ) is equal or greater than n−1 for d≥3" | non-radial perturbations; numbers for Ω_j beyond Ω₁ (Fig. 10(d) plots Ω₀–Ω₃ of r₄ without values) |
| **Cicortas, Rodnianski, Sandine**, arXiv:2611.07762 (2026) | fetched: abstract, Sec. 1–2 (first 100k characters) | all known regular isentropic implosions are unstable to shock formation; Corollary 1.3: at least ⌊A⌋ − k unstable directions in C^(k,1), A the regularity threshold | counts of smooth eigenmodes; non-radial perturbations; values of A for γ = 7/5 |
| **Sire, Chavanis**, PRE 66, 046133 (2002), cond-mat/0204303 | fetched (ar5iv): Sec. 3.4 | α_max = 2 + (1/2)D⁻¹ + (11/16)D⁻² + O(D⁻³) (Eq. 119); z = 4 + (41/2 − 6 ln 2)D⁻¹ (Eq. 118); method: iteration of the integral relation (Eq. 105), "can be systematically pursued" | any statement on whether the coefficients are rational; a third order |
| **Donninger, Schörkhuber**, arXiv:2406.16597v3 | pages 1–4 seen directly | Theorem 1.1: Q ∈ L⁴ ∩ Ḣ¹ ∩ C^∞; Theorem 1.4: α = a* + a, a* = 772201763088846/841768781900003, a ∈ [−10⁻¹⁰, 10⁻¹⁰], 2 sup r\|g′\| + sup \|g\| ≤ 1.2×10⁻⁶; p. 4: finite energy only if the e^(−iα\|ξ\|²/2) part vanishes | an enclosure of α narrower than 2×10⁻¹⁰; uniqueness of the profile |
| **Carr, Coley, Goliath, Nilsson, Uggla**, "The state space and physical interpretation of self-similar spherically symmetric perfect-fluid models", gr-qc/9902070 | fetched (ar5iv): searched for Hunter solutions, branch folds or loops, sonic-point eigenvalue ratios, and α in 0.08–0.11 | the sonic line as an eigenvalue problem, with nodes, foci and saddles (Sec. 2.1); a list of transitions with α (Sec. 4), among them "the upper boundary (as defined by OP) of the first overdense subsonic band changes" at α ≈ 0.11 | the Hunter A or B solutions by name; folds, joins or loops of a branch in α; an integer ratio of the sonic eigenvalues |

### Gap statement

- **Not searched:** numerical counts of non-radial implosion modes after 2611.07762, beyond the BCG review's
  references (2208.09445 and the Merle–Raphaël–Rodnianski–Szeftel papers are not reread here).
- **Not read:** the full texts behind the fetched passages; the later sections of 2611.07762 (past 100k characters).
- **Not read:** Ori and Piran (1990), whose overdense bands Carr et al. cite; Harada and Maeda (2001) on the Hunter
  family in general relativity. Whether Ori–Piran's band boundary at α ≈ 0.11 is the fold of the B branch at
  k = 0.10718 (notes/HARMONY.md, "Relativistic Hunter A and B") is not checked.
- So no sentence in the README, the papers or the notes says the non-radial counts, the dyadic coefficients or the
  Hunter B loop are new.

## Addendum (2026-12-15, issue #1153): faster Newton calls and better starts for the low-D walk

**Question.** Which standard methods would make the walk below D 3.011 faster? Two costs set its pace there. Each
Newton call is almost all Jacobian formation: at D 3.0145, M 384, call 1 took 3610.9 s of its 3628.6 s forming the f64
Jacobian (t_jac and t_call in raw I1153-dh610/nh/h22/D3.0145f, the jsonl). And a walk point starts from a copy of an
earlier state, |F| 4.05×10⁻² at D 3.010625 (raw I1153-mm5/frontier/h22/W9, the jsonl's state 0), so two of its three
Newton calls only bring |F| to about 10⁻⁶. The chord steps of `pilot.py --chord_from` (main 6e2e7554) cut a point
from 10124.8 s (D 3.0106875, five calls) to 6378.6 s (D 3.010625, three calls; the wall_s column of
hp/data/delta_tilted_lowD.csv).

**How read.** "Full text": the paper's text read (a PDF converted to text locally, or a lecture page). "Record": a
publisher, repository or catalogue record with its abstract or table of contents, no text. Searches (WebSearch,
2026-12-15): Shamanskii's 1967 paper (in English and in Russian); Kelley's book and the chord method; Allgower and
Georg's Euler–Newton methods; Jacobian-free Newton–Krylov; Krylov subspace recycling; remeshing during continuation in
AUTO-type collocation; Deuflhard's ill-conditioned multiple shooting and his book; Keller's pseudo-arclength chapter;
Hermite-type predictors from solutions and tangents.

| Work | How read | What it contains | Against the walk |
|---|---|---|---|
| **V. E. Shamanskii**, "A modification of Newton's method", Ukrain. Mat. Zh. 19 (1) (1967) 118–122 | not read; the entry as cited by Calabrò–Polsinelli (below); no publisher record found *(unverified)* | the method below, by its later citations | the chord steps after a Newton call are this method, with m set by the halving test (lowD_dd.chord_phase) |
| **F. Calabrò, A. Polsinelli**, "How to get high order without loosing efficiency for the resolution of systems of nonlinear equations: a short review of Shamanskii's m method", arXiv:1609.03328v1 (2016) | full text | one Newton step and m − 1 chord steps with the frozen Jacobian; order m + 1 per outer step (Theorem 2.1) when J(x*) is positive definite and J is Lipschitz; credits Kelley (2003), Sec. 2.4, for the theorem | the theorem's regular root is not ours: J has weak directions down to σ 10⁻¹⁶ at M 384, so the 37% gain is measured, not predicted |
| **D. Bindel**, CS 4220 lecture of 2026-04-13 (Cornell) | full text | chord: e(k+1) = O(e(0) e(k)), cheaper steps that reuse one factorization; Shamanskii: freeze the Jacobian for m steps, e = O(e^(m+1)) per outer step | the chord's contraction is set by the distance from the factorization's point: after a call whose step was 2.2 it stalled at a ratio of 0.58 (W9, raw 82787aa50) |
| **C. T. Kelley**, *Solving Nonlinear Equations with Newton's Method*, SIAM Fundamentals of Algorithms 1 (2003), ISBN 978-0-89871-546-0 | record | chord, Shamanskii, inexact Newton and Newton–Krylov methods with codes | the textbook source for the chord method |
| **C. G. Broyden**, Math. Comp. 19 (1965) 577 (already cited in notes/LARGE_D_WALL.md); **P. Deuflhard**, *Newton Methods for Nonlinear Problems*, Springer SSCM 35 (2004; 2011 reprint) | record (Deuflhard's contents and his NewtonLib page) | QNERR: Broyden's good rank-one update with an error-oriented test (Sec. 2.1.4); a simplified Newton method in each chapter | rank-one updates along the taken steps would correct the frozen Jacobian where the chord stalls; `hp/octo_corrector.py`'s `newton_od` has them at large D (`--od_broyden`), the f64 low-D path does not |
| **E. L. Allgower, K. Georg**, *Introduction to Numerical Continuation Methods*, SIAM Classics 45 (2003; first published 1990) | record (contents) | Euler–Newton predictor-corrector methods, step-length adaptation, predictor-corrector methods using updating, App. 3 "A simple Euler Newton update method" | the walk's predictor is a copy of the state with Δ extrapolated; a tangent predictor costs one solve with the last factorization and the D derivative of F |
| **H. B. Keller**, "Numerical solution of bifurcation and nonlinear eigenvalue problems", in *Applications of Bifurcation Theory*, ed. P. H. Rabinowitz, Academic Press (1977) 359–384 | record | pseudo-arclength continuation (Riks and Wempner had it earlier for finite elements, per its later citations) | no fold is near the walk, so arclength buys nothing here; its tangent predictor is the part that applies |
| **BifurcationKit**, "Periodic orbits based on orthogonal collocation" (documentation) | full text (the passage) | after a mesh adaptation "the solution and the tangent are re-interpolated onto the new mesh and the predictor is updated" | the walk's states each have their own step plan (the valley and last segments' step counts move with D); building a start from several states without putting them on the new plan may be why its max\|F\| is first order in the distance to the nearest state (dh610, raw 86621d21e, a hypothesis under test) |
| **D. A. Knoll, D. E. Keyes**, J. Comput. Phys. 193 (2004) 357–397, doi:10.1016/j.jcp.2003.08.010 | record | Newton–Krylov without the Jacobian: products J·v by differences or directional derivatives, with a preconditioner | would skip the Jacobian that takes 99.5% of a call, with the last factorization as preconditioner; the deflated GMRES step failed its planted check here (2026-12-14, the step went 2.4× its size along the weak pair), so the weak directions are the risk |
| **M. L. Parks, E. de Sturler, G. Mackey, D. D. Johnson, S. Maiti**, SIAM J. Sci. Comput. 28 (2006) 1651–1674, doi:10.1137/040607277 | record | Krylov subspace recycling for sequences of slowly changing systems; fewer products over the sequence | the walk is such a sequence; only useful once a Krylov step works on our weak directions |
| **P. Deuflhard**, Numer. Math. 22 (1974) 289–315, doi:10.1007/BF01406969 | record | damped Newton for nearly singular Jacobians, motivated by multiple shooting | the same problem as the removal of weak directions (`--junk`); his rank reduction is cited in the #527 addendum |

**Recommended tasks, and what came of them (2026-12-15).**
1. Better starts. The plan reading is out: D 3.01475's converged state on D 3.0145's plan, with a third of the valley's
   steps dropped, moves max|F| by 4×10⁻¹⁷ (dh610, raw 9e0b68ab2), so putting states on the new plan (the BifurcationKit
   pattern) is not needed here. Extrapolating the states is: W9's start built by `march_rn.py --build --delta0 quad
   --hold_k 0` from the four walk states above it has max|F| 2.67×10⁻⁴, against 4.05×10⁻² for its copy start (raw
   2f0a50758). With `--hold_k 60` it is 1.28×10⁻³, all of it in the held harmonics. On trial on mm5's lane B. A tangent
   predictor (Allgower–Georg) is not built.
2. Broyden's good update in the f64 chord phase (Broyden 1965; Deuflhard's QNERR), in the recursive inverse form.
   It failed the bar written before its first run, on chord_after_check.py's case (M 48, D 4, one phase after the
   first Newton call): 13 steps to max|F| below 10⁻²⁸ against 23 for the chord, where the bar was at most half; its
   step ratios stay between 0.01 and 0.1 instead of falling. The controls (the update skipped, its sign flipped) fired.
   Not merged.
3. Newton–Krylov without the Jacobian, and Krylov recycling: not now, until a Krylov step is found that the weak
   directions do not throw off.

**References checked.** Calabrò–Polsinelli: arXiv listing and text. Knoll–Keyes, Parks et al. and Deuflhard (1974):
DOI records (bibliographic aggregators and the publisher; Deuflhard's last page is 315 at Springer and 316 at EuDML).
Kelley: catalogue records; its DOI was not found. Allgower–Georg: catalogue records (SIAM Classics 45, 2003). Keller:
BibSonomy record *(page range unverified against the volume)*. Shamanskii 1967: *(unverified)*. Its publisher's site
has his 1966 note (Ukrain. Mat. Zh. 18 (6), 135–140) but no page for the 1967 paper.

**Gap statement.** Not read: the books of Kelley, Deuflhard and Allgower–Georg (contents only), Shamanskii's paper,
AUTO's remeshing code, and the texts of Knoll–Keyes, Parks et al. and Deuflhard (1974). Not searched: methods that cut
the cost of forming the Jacobian itself (column compression by structure, reuse across D). So this addendum gives
candidates and their sources, not evidence that any of them works here.

## Addendum (2026-12-17, issue #378): Hirschmann–Eardley 1995's γ, and Gundlach 1997 on the real DSS as a complex field

**Question.** matter/COMPLEX_CRITICAL.md (#95) proposed two entries: Hirschmann and Eardley's 1995 perturbation paper,
whose γ differs between its arXiv listing and its v3 text, and Gundlach 1997, quoted until now only through his 1998
review. What do the two papers contain, and what does COMPLEX_CRITICAL.md §3's D = 4 result owe to Gundlach?

**How read.** The arXiv e-print sources, fetched with curl on 2026-12-17 (hashes in [REF_CHECK.md](REF_CHECK.md),
addendum of issue #378) and read as LaTeX; quotes are verbatim, with the math in Unicode.
- HE95b: v3's `9506078.tex` (dated 21 Aug 1995), in full; the arXiv listing and its API record; INSPIRE's record.
  Versions 1 and 2 are withdrawn, and their sources answer 404. #95 had read the ar5iv rendering of v3 and the v3 PDF's
  first page (2026-11-08).
- Gundlach 1997, gr-qc/9604019 v1 (`chop2.tex`, dated 8 April 1996): the abstract, Sec. IV C ("The free complex scalar
  field model") and Sec. V C, in full; the rest searched for "complex". #619 had read Sec. IV A and Apps. B and E.
- Gundlach's review, gr-qc/9712084 v3 (`critreview_atmp_rev.tex`): Sec. 4.2 ("CSS and DSS critical solutions").
- Text addressed to an AI agent: none in the three sources.

| Work | Bears on | What it contains | What it does not contain |
|---|---|---|---|
| **E. W. Hirschmann, D. M. Eardley**, *Critical exponents and stability at the black hole threshold for a complex scalar field*, PRD 52, 5850 (1995), gr-qc/9506078 v3, read in full | matter/COMPLEX_CRITICAL.md §2 and §5; matter/CSS.md §4 | **Modes** (Sec. III). Perturbations e^{−iστ} with τ = log(−t): "Eigenvalues in the lower half plane Im σ < 0 belong to unstable (growing) normal modes", and γ = −1/Im σ. **Results** (Sec. VII). Five simple zeros of det A in the lower half plane: the gauge modes σ = 0 and −i, the black-hole mode "σ = −2.58324i ± 0.00002i", which "corresponds [...] to a critical exponent of γ = 0.387111 ± 0.000003", and the pair "σ = ±(3.50224 ± 0.00001) − (0.25867 ± 0.00001)i". The same γ in the abstract ("γ ≈ 0.387111 ± 0.000003"), in Sec. I and in Sec. VIII. The determinant and its count are in the row of the addendum of issue #619. **Discussion** (Sec. VIII). The CSS "appears to be an attractor of codimension 3", and it is "highly plausible" that its oscillatory instability "would evolve nonlinearly toward the original real choptuon". | The value 0.387106 of the arXiv listing's abstract (and of INSPIRE's copy of it). Any dimension other than 4, the κ-model's coupling (that is HE97), and the real DSS solution's perturbations as a complex field. |
| **C. Gundlach**, *Understanding critical collapse of a scalar field*, PRD 55, 695 (1997), gr-qc/9604019 v1, Secs. IV C and V C | matter/COMPLEX_CRITICAL.md §3; notes/GHOST_ADMIXTURE.md §4 | **Sec. IV C.** The free complex scalar's action is that of two real scalars, so the real DSS solves it, and "purely imaginary scalar field perturbations δψ of any purely real solution φ decouple from the purely real perturbations δφ", because the stress tensor is a sum of terms quadratic in each. "These obey the wave equation on the fixed background metric with source φ*, while the corresponding metric perturbations vanish to linear order. I have checked that all these modes are damped." "Details will be given elsewhere." The CSS solution's "not one but three unstable modes" are credited to HE95b, and the real DSS as the complex field's critical solution to Choptuik (private communication). **Sec. V C.** "Allowing for complex scalar field perturbations around the real Choptuik solution does not add any unstable modes." **Abstract.** "My results carry over to the free complex scalar field." | Growth rates of the imaginary sector, the region of λ searched, how the check was made, and any D ≠ 4. |
| **C. Gundlach**, *Critical phenomena in gravitational collapse*, Adv. Theor. Math. Phys. 2, 1 (1998), gr-qc/9712084 v3, Sec. 4.2 | notes/GHOST_ADMIXTURE.md §4, which quotes it | HE95b's CSS "has three modes with Re λ > 0 [HE2] and is therefore not the critical solution". Gundlach 1997 "examined complex scalar field perturbations around Choptuik's real scalar field critical solution and found that only one of them, purely real, has Re λ > 0", which "had been seen already in collapse calculations" (Choptuik, private communication). | More than the 1997 paper's statement. |

### Verdicts

- **HE95b's γ.** The v3 text gives γ = 0.387111 ± 0.000003, the same in all five places. The listing's abstract gives
  γ ≈ 0.387106, which the v3 text does not contain. Where that value comes from is not known: the withdrawn versions
  are not served, and the published APS abstract was not opened (403). Ours, 0.3871055, lies within neither
  (matter/COMPLEX_CRITICAL.md §5).
- **The real DSS as a complex field at D = 4 is Gundlach's.** COMPLEX_CRITICAL.md §3's decoupling, its test-field
  equation and its D = 4 conclusion, no growing mode in the imaginary sector, are in Gundlach 1997, Sec. IV C, stated
  without numbers. COMPLEX_CRITICAL.md §1 and §3 credit him.
- **GHOST_ADMIXTURE.md §4** says "the 1997 paper's body has not been read here, only its abstract and the review".
  Sec. IV C is now read, and it says what the review says it does. Reported, not edited.

### References checked

In [REF_CHECK.md](REF_CHECK.md), addendum of issue #378. All three are OK.

### Gap statement

- **Not read.** The published APS texts of the two papers, the parts of Gundlach 1997 not named above (searched for
  "complex" only) and the rest of the review.
- **Not searched.** Later work on the real DSS's imaginary perturbations (Gundlach's "details elsewhere"), and on the
  complex scalar's critical solution in D > 4.
- **No novelty sentence** was added by this task. The proposed README sentence is in matter/COMPLEX_CRITICAL.md §6.

## Addendum (2026-12-21): the README's list of what is new

The README listed the claims below until 2026-12-21, when it became a list of results; they are kept here, beside
the verdicts that support them.

What is new, in that the literature searched does not have it:

- Δ(D) from D = 3.02 to 5×10⁴, to about 15 digits up to D = 61 and far more past D = 74 ([Values](../README.md#values)),
  and a finite limit Δ∞, against the Δ → 0 conjecture.
- A single formula for Δ(D) and γ(D) for all D ≥ 4, an empirical rational fit. The only earlier fit, Bland et al.'s
  exponential for γ, has a different form and limit.
- Propositions 1–4. The 1/D expansion never fixes the period, the light-cone obstruction has a closed form, and it reads
  as a Stokes multiplier.
- The selection rule (Conjecture 1) and the value of Δ∞ it gives from the D = ∞ equations alone.
- The symmetry argument of Proposition 5 for γ∞ = 1/2 in the discretely self-similar solution.
- The computer-assisted certificate in the one-harmonic model.

## Addendum (2026-12-24, issue #361): solving for a selected solution as a convergent series

**Verdict.** The closest work is Reiterer and Trubowitz (CMP 368, 143 (2019); R1), which proves by a contraction in a
weighted ℓ¹ space of coefficients that the D = 4 echoing solution exists and is analytic across its past light cone,
with no condition imposed there. It differs from the series method of [CONVERGENT_SERIES.md](CONVERGENT_SERIES.md)
in its expansion (Fourier in τ times Chebyshev in ξ on [−1, 1], with power series in ξ avoided on
purpose), in what selects the solution (the decay rate of the space, not the convergence of a series closed from above
at the center), and in its range (D = 4 only, no large-D scaling and no limit in D). For the mechanism alone, the
closest is Leaver (1985; R7): the convergence of a series at the next singular point selects the eigenvalue, through the
minimal solution of a recurrence, in a linear problem.

**Question.** What is published on finding a selected solution as a series whose convergence is the selecting
condition, and on proofs that work in spaces of convergent series? The method is in `notes/CONVERGENT_SERIES.md`
(section 1): the unknowns are ω and all coefficients of the center series of the echoing solution at large D, in powers
of u = ξ² and Fourier modes in θ, the system is closed from above (D_(J+1) = 0) and solved by Newton's method, and the
condition that selects the solution is that the coefficients go to zero. This entry compares it with the closest
published work and sorts what is known. It adds no novelty sentence.

**How.**
- **Searches.** 19 web searches on 2026-12-24 (one in extended mode), then fetches by `curl` from the arXiv e-print
  server (TeX sources), the INSPIRE and Crossref APIs, and author-hosted PDFs. WebFetch was used on four pages (OSTI's
  record of Segur–Kruskal; three PDFs or DOI pages that returned nothing readable). AGENTS.md says the shell reaches no
  website, but on this machine it reached arxiv.org, inspirehep.net and api.crossref.org.
- **Read as LaTeX.** R1 (arXiv v1, 163,346 characters), R2, R3, R4, R5, R9, R13 (v3), R16 and R18 (the dissertation's
  "Related works" and abstract). Quotes from them are verbatim, with the math as in the source.
- **Read as scans, through OCR.** R7 (all 14 pages) and R6 (pages 1–12 of 59), with `rapidocr_onnxruntime` in a
  throwaway environment. The PDFs have no text layer, so quotes from them are OCR text, checked by eye against the
  surrounding sentences, and a symbol may be wrong. The page images were not viewed.
- **Text layer.** R15 (30 pages, `pypdf`).
- **Records only.** R10, R12 (OSTI's abstract), R14, R17.
- **Hashes and commands.** `~/out361lit/read_log.md` on the sprite (SHA-256 of every source), to go into the raw-data
  repository's folder for this issue.
- **Text addressed to an AI agent.** None in the sources read.
- **Inferences** are marked *inferred*.

### Closest works

Columns: what was read; what the work contains that `CONVERGENT_SERIES.md` also has; what the method there has that the
work lacks; a quotation with its place.

| Row | Work | Read | Also in ours | Ours has, it lacks | Quotation (place) |
|---|---|---|---|---|---|
| R1 | **M. Reiterer, E. Trubowitz**, *Choptuik's critical spacetime exists*, Commun. Math. Phys. 368 (2019) 143–186, arXiv:1203.3766 | The whole arXiv v1 TeX was fetched. Read in full: the introduction and its four overviews, the 4D→2D→4D reductions, the definitions of the series spaces and operators, the contraction argument and the constraint ("♯") argument, and the parameter values. Skimmed by statements: the exterior estimates, the sections on data structures and code. The published version was not seen and may differ. | The same solution (D = 4 scalar field, DSS), with the period as an unknown on the footing of the fields (their μ). A Newton–Kantorovich contraction around an approximate solution in a weighted ℓ¹ coefficient space, with the infinite tail handled by the diagonal part. The principal part is "morally" diagonal in the two indices, im/2 + μ(n + 1), with an inverse that is O((m + n)⁻¹), and it is upper triangular in the Chebyshev index n, so it is inverted from high n down (the operators Band and BandI). No boundary data anywhere. Analyticity across the light cone is part of the solution space. | A series in powers at the center (they avoid it). Convergence of that series as the selecting condition. A large-D scaling, any D ≠ 4, a limit in D, and a singular parameter. A route to finite n by an implicit function argument. Their proof is a certificate (80 digits, integer arithmetic, N = 654,375 unknowns, a matrix inverse found by Gaussian elimination and a Neumann series), and ours has none yet. | "it is essential to construct (an open neighborhood of) the past light cone of the singularity" (Introduction, after Fig. 2). "This motivates our use of Chebyshev series instead of power series in ξ" (Overview, setup and analysis). "one does not specify initial data anywhere" (same). "Only once we have checked ‖1−XY‖<1 do we know that the construction in (2a) was actually successful." (Overview, role of the computer). |
| R2 | **C. Gundlach**, *The Choptuik space-time as an eigenvalue problem*, Phys. Rev. Lett. 75, 3214 (1995), arXiv:gr-qc/9507054v2 | TeX in full (about 23,000 characters). | The echoing solution as a nonlinear boundary-value problem with the period Δ as the eigenvalue, periodic in the echoing phase, Fourier modes in that phase. A regular center from an expansion in powers of e^ζ (ζ = ln(r/t) minus a periodic function), whose free data are two periodic functions, and an expansion in powers of ζ at the sonic line to enforce analyticity. Locally unique, found by shooting from both ends and then a relaxation algorithm (Newton-type). The count of free data against boundary conditions. | Convergence of the center series as the condition. All coefficients as unknowns. In the paper the center series only supplies the boundary values at ζ = −∞ (up to one order beyond the leading term). | "Then we can enforce analyticity simply by expanding in powers of ζ." (the paragraph on the sonic line) |
| R3 | **C. Gundlach**, *Understanding critical collapse of a scalar field*, Phys. Rev. D 55, 695 (1997), arXiv:gr-qc/9604019 | TeX (112,723 characters): Sec. II "Formulation as an eigenvalue problem" and Appendix A in full; the rest by headings and by search for "series", "analytic" and "converge". | The same problem as R2. Section II finds that analyticity at the past self-similarity horizon is one condition, F ≡ 0, on a free periodic function. That is a selection by analyticity at a singular point, in a form that resembles a vanishing Stokes multiplier (*inferred*; the paper does not use the word). App. A: the center expansion "can be solved in closed form" in terms of the free data Y₁(τ) and ξ₀(τ), the analog of our free F(θ) with forward-determined coefficients. | A global condition on all orders at the center. A limit D → ∞. The statement that the center series converges beyond the horizon, which the paper does not make. | "the solution is analytic if and only if F vanishes identically" (Sec. II, Formulation as an eigenvalue problem). "The regularity conditions at ζ → −∞ can be solved in closed form." (App. A) |
| R4 | **J. M. Martín-García, C. Gundlach**, *Global structure of Choptuik's critical solution in scalar field collapse*, Phys. Rev. D 68, 024011 (2003), arXiv:gr-qc/0304070 | TeX (125,109 characters): the introduction, the expansion near the Cauchy horizon, and the numerics sections on shooting and the past patch (the passages that name Taylor expansions, Fourier decay and analyticity). The rest by headings and by search. | Fourier in τ and shooting in x with Taylor expansions at the center and at the past light cone. The finding that the Fourier spectrum decays slowly near the center (decay exponent a = 0.28 for f_c) and fast farther out, reading it as evidence of analyticity. | Taylor series as unknowns. Their expansions at the center and the light cone are to second order and serve only to start the integration. | "this exponential decay is the best numerical evidence we have in support of the analytical character of the Choptuik spacetime" (Numerics section, Past patch) |
| R5 | **C. Ecker, F. Ecker, D. Grumiller**, *Analytic discrete self-similar solutions of Einstein–Klein–Gordon at large D*, Phys. Rev. Lett. 136, 191401 (2026), arXiv:2601.14358 | TeX (56,788 characters): abstract, introduction, the summary, and the sections on the NLO solution by search. The supplement by search. Other rows for this paper: §1 and the addendum of #802. | Large D, with a period that is not fixed by the leading orders. Closed-form fields in x at each order in ε = 1/(D − 1). | A series in x at the center. A condition that fixes the period. Their expansion is in ε and a single free function β(τ), and the paper asks whether the 1/D series converges. | "it would be important to understand whether the 1/D series converges and, if so, with which radius of convergence" (Summary and outlook) |
| R6 | **W. Gautschi**, *Computational aspects of three-term recurrence relations*, SIAM Rev. 9, 24–82 (1967) (and, through it, **Pincherle**, whose paper was not seen) | Pages 1–12 of 59 as OCR text (§0, §1 and the start of §2); the rest from #733's addendum (B2, B7, B8). | The minimal solution, "minimal at infinity", unique up to a factor and fixed by one value. Pincherle's theorem: a continued fraction converges exactly when the recurrence has a minimal solution, and then it gives the ratios of that solution. Backward recurrence and the boundary-value form for computing it. A solution selected by a condition at n → ∞, imposed at large n by a zero. | A nonlinear system, with Fourier harmonics and a full-history (convolution) coupling. An eigenvalue ω that enters the diagonal and is solved together with the coefficients. §0 says of minimal solutions of other functional equations that the problem "has not been thoroughly studied" (p. 28). | "The continued fraction (1.14) converges if and only if the recurrence relation (1.11) possesses a minimal solution" (Theorem 1.1 (Pincherle), p. 31). "We call the solutions of this subspace minimal at infinity" (§0, p. 26) |
| R7 | **E. W. Leaver**, *An analytic representation for the quasi-normal modes of Kerr black holes*, Proc. R. Soc. Lond. A 402, 285–298 (1985) | OCR text of all 14 pages (a scan, no text layer). Read: the introduction, Sec. 2 (Schwarzschild) and the start of the Kerr section, which carry the method. The numerical results by search. Equations are partly garbled, so the variable of the series in (5) is read from the prose, which does not name it. | **The mechanism.** A series that represents the solution with the right behavior at the horizon r = 1, with coefficients from a three-term recurrence. The boundary condition at spatial infinity is satisfied exactly for those frequencies at which the series converges. Convergence holds only when the coefficient sequence is the minimal solution of the recurrence, and then the ratio of successive coefficients is a continued fraction, which Leaver calls an "n = ∞ boundary condition". The frequencies are the roots of the characteristic continued fraction. The angular equation is treated the same way: a series about u = −1 whose coefficients must be the minimal solution for the boundary condition at u = +1, with a second continued fraction for the separation constant. The method is credited to Jaffe (1934) for the hydrogen molecule ion and Baber and Hassé (1935), both unread. | Nonlinearity. A second variable. More than three terms. All coefficients and the eigenvalue solved at once by Newton's method, where Leaver solves one scalar equation in ω (and a second for the angular constant). A use at a center, with convergence required beyond a light cone. | "The series in (5) will converge uniformly only if the minus sign is obtained in (9)" (Sec. 2, p. 288, OCR). "Equation (10) may be thought of as an 'n = ∞ boundary condition' on the sequence a_n" (same page, OCR). |
| R8 | **J. C. P. Miller** (1952), **F. W. J. Olver** (1964, 1967), **Olver and Sookne** (1972), **J. Wimp** (1984), DLMF §3.6 | As in #733's addendum (rows B1–B8): Olver 1967 and Gautschi 1997 in part, DLMF §3.6 in full, the others as records. Not re-read here. | Closing a recurrence from above with a zero (y_N = 0) to get the solution that is small at large index, for inhomogeneous equations too (Olver, B4 §3). | A nonlinear or full-history recurrence, and an eigenvalue in the diagonal. #733 found no source for full-history recurrences. | See B4 §3 and B7 (2.14) there. |
| R9 | **O. Costin**, *On Borel summation and Stokes phenomena for rank-1 nonlinear systems of ordinary differential equations*, Duke Math. J. 93, 289–344 (1998), arXiv:math/0608408 | TeX (173,000 characters): the introduction, the statements of the main results and the definition of the Stokes constants. The proofs were not read. | The Borel transform of the formal solution is analytic at the points lλ_j exactly when the Stokes constant S_j vanishes. It assumes nonresonance (a2): the eigenvalues λ_i are linearly independent over ℤ and the Stokes lines distinct (reread 2026-12-26). The M-harmonic system has the eigenvalues 0 and ½ only, each repeated, so the theorem does not cover it. So a vanishing multiplier is a condition on the formal series, the reading in P6_scope.md. | A convergence condition at a regular point. The statement that the formal series converges when every S_j vanishes: not found in this paper (*inferred*: it follows if the Borel transform is then entire of exponential type). The harmonics' multipliers with the weights of (★). | "exceptionally, analytic at p = lλ_j, l ∈ ℕ⁺, iff" the displayed constant S_j is zero (Main results, Theorem on the analytic structure, part (i)) |
| R10 | **B. L. J. Braaksma**, *Multisummability of formal power series solutions of nonlinear meromorphic differential equations*, Ann. Inst. Fourier 42 (3), 517–540 (1992) | Record only (numdam, EuDML). | Formal power series solutions of nonlinear equations are multisummable (a theorem of Écalle, proved here). | (unread) | none |
| R11 | **X. Xie, S. Tanveer**, *Rigorous results in steady finger selection in viscous fingering*, Arch. Ration. Mech. Anal. 166, 219–286 (2003) | Not re-read. §6.2 above records a full reading of the authors' manuscript (#365). | A contraction, uniform in the small parameter ε, for a problem singular in ε, with a selection by the vanishing of a Stokes-type constant. | Their spaces carry algebraic weights, not geometric decay, and the zeros of the Stokes constant are assumed from numerics. §6.2 gives the line-by-line comparison. | From §6.2: "will not compute the Stokes constants S̃(a), but rely on Combescot et al 's numerical computation" (p. 11, as quoted there) |
| R12 | **H. Segur, M. D. Kruskal**, *Nonexistence of small-amplitude breather solutions in φ⁴ theory*, Phys. Rev. Lett. 58, 747–750 (1987) | OSTI's abstract only. | A formal series valid to all orders, and a radiation rate beyond all orders that rules out a true breather. | Anything about a convergence condition. | "phi/sup 4/ theory admits no true breathers in this limit" (OSTI record 6837533, abstract) |
| R13 | **O. M. L. Gomide, M. Guardia, T. M. Seara, C. Zeng**, *On small breathers of nonlinear Klein-Gordon equations via exponentially small homoclinic splitting*, Invent. Math. 240, 661–777 (2025), arXiv:2107.14566 (v3) | TeX (324,938 characters): the abstract, the statements of results in the introduction, the passages on the inner equation, and headings. Proofs not read. | The rigorous version of R12: the obstruction is a Stokes constant C_in of an inner equation, which is independent of the frequency and is nonzero for an open dense set of nonlinearities. A singular perturbation where the problem is analytic in the small amplitude. | A selection through convergence. Their proof goes through analytic continuation of invariant-manifold parameterizations in the complex plane and an inner equation, the multiplier reading. | "This gives a rigorous justification of a formal asymptotic argument by Kruskal and Segur" (abstract) |
| R14 | **H. Segur, S. Tanveer, H. Levine** (eds.), *Asymptotics beyond All Orders*, NATO ASI Series B 284, Plenum (1991) | **Not obtained.** A book of 30 papers; the record only. | – | – | none |
| R15 | **A. Hungria, J.-P. Lessard, J. D. Mireles James**, *Rigorous numerics for analytic solutions of differential equations: the radii polynomial approach*, Math. Comp. 85, 1427–1459 (2016) | The author's draft (30 pages, text layer): abstract, introduction, §2 and §3 by statements, headings of §§4–5. | Unknowns are the coefficients of an analytic function in a weighted ℓ¹ space with a geometric weight ν^\|k\|, a Newton-like operator, a finite block with an "eventually diagonal" tail, and a bound on the radius of analyticity from ν. | Convergence as a selection, an eigenvalue in the diagonal, a singular parameter. Their examples are periodic orbits of the Lorenz system and equilibria of Swift–Hohenberg. | "we adapt the method of radii polynomials to the analytic category" (abstract) |
| R16 | **M. Breden, J.-P. Lessard, J. D. Mireles James**, *Computation of maximal local (un)stable manifold patches by the parameterization method*, Indag. Math. 27, 340–367 (2016), arXiv:1508.02615 | TeX: abstract, Sec. 2, Sec. 3 up to the radii polynomials, headings of the rest. | **The unknown is the whole Taylor series** a_α of an analytic function, truncated at N and set to zero beyond ("completed with 0 for \|α\| ≥ N"), a finite system solved by Newton's method, an approximate inverse that is the exact diagonal (α·λ)⁻¹ for \|α\| ≥ N, and a Newton–Kantorovich contraction in a weighted ℓ¹ space that gives a validated radius. | A solution selected by convergence. Their coefficients are determined forward by the invariance equation, so the truncated system is triangular and the tail only controls the error. No eigenvalue unknown. | "Since the problem is now finite dimensional, we can use Newton's method to compute an approximate zero" (Sec. 3, after the definition of F^[N]) |
| R17 | **R. Castelli, M. Gameiro, J.-P. Lessard**, *Rigorous numerics for ill-posed PDEs: periodic orbits in the Boussinesq equation*, Arch. Ration. Mech. Anal. 228, 129–157 (online 2017), arXiv:1509.08648 | Abstract only. | Time-periodic solutions in "a weighted ℓ¹ Banach space of space-time Fourier coefficients with geometric decay", by the radii polynomial approach. | Everything else (unread). | "a weighted ℓ¹ Banach space of space-time Fourier coefficients with geometric decay" (abstract) |
| R18 | **A. Czechowski**, *Rigorous numerics for a singular perturbation problem*, dissertation, Jagiellonian University (2016), arXiv:1909.06207; with **A. Czechowski, P. Zgliczyński**, SIAM J. Appl. Dyn. Syst. 15, 1615–1655 (2016) | Abstract and the "Related works" subsection of the dissertation. The SIAM paper was not opened. | Existence proved for a whole range ε ∈ (0, ε₀] with an explicit ε₀, for a problem whose solution space changes at ε = 0 (FitzHugh–Nagumo). | A Banach fixed-point map that is a bounded change as ε → 0. Their tools are topological (covering relations, isolating segments). Arioli and Koch (2015), cited there, treat one value, ε = 0.01. | "gives no insight on how to design a computer assisted proof for ε arbitrarily small, positive" (Related works, on Arioli and Koch) |

### R1 against `CONVERGENT_SERIES.md`, line by line

Second column: R1's arXiv v1 text. Third column: sections 1 and 4 of the note. "Inferred" marks a reading of how
the two relate.

| Point | R1 | Ours | Same? |
|---|---|---|---|
| Problem | Einstein and a massless scalar in spherical symmetry, D = 4 (Ric = 2 dφ⊗dφ), the DSS solution | The same system in D = n + 2 at large n, and at D = ∞ | Same system. R1 is D = 4. The note's numbers are D ≥ 30 and D = ∞ |
| Unknowns | μ (with e^{2πμ} the factor by which Θ rescales the null coordinate) and four fields ω₁..ω₄, null derivatives of ζ, φ and the area radius, "an unknown on the same footing as the ω_i" | ω and all coefficients of y, σ, c and η, with Fourier modes | Same shape: the period is an unknown with the fields |
| Gauge | (τ, ξ) with u_± = −(1 ± ξ)e^{−μτ}, unique up to a shift of τ (an overview, "not part of the existence theorem"), and the shift in τ is fixed by Re(v₁₀) = 0 | c = 1 at the center, which does not change Δ | Different gauges, both fix the shift in τ |
| Expansion | Fourier in τ (period 4π) times Chebyshev in ξ (Fourier in arccos ξ), coefficients decaying like κ₁^{−\|m\|}κ₂^{−\|n\|}, κ₁ = 65/64, κ₂ = 5/4 | Power series in u = ξ² times Fourier in θ | Different. Both are coefficient spaces with a geometric weight |
| Point of expansion | None. The analyticity domain is a strip times an ellipse that contains [−1, 1], so \|ξ\| < 41/40 | The center ξ = 0 | Different |
| Why not power series | "a disk with radius bigger than 1 [...] may already contain singularities" | The method needs the radius to exceed the light cone, u = 1/n, so it needs n large enough, and it fails at D = 27 and 24 | Same fact seen from both sides (*inferred*) |
| What closes the problem | A square system: as many equations as unknowns, the constraints ("♯") shown to follow from a second linear elliptic system | Truncation at D_(J+1) = 0, "closed from above"; no light-cone condition | Different |
| What decides analyticity at the light cone | The function space: coefficients with κ₂ > 1 are analytic on an ellipse that reaches past ξ = 1, and "one does not specify initial data anywhere" | The convergence of the series beyond the light cone | Different in form. In both, no condition is imposed at the light cone. |
| Principal part | "morally multiplication by im/2 + μ(n + 1)", with an inverse O((m + n)⁻¹), upper triangular in n | (2j + 1 + iμω)(2j + 2 + iμω) in the denominator, high harmonics help | Same type of diagonal (*inferred*) |
| Certification | Contraction on a ball around a reference with 80-digit dyadic coefficients, integer arithmetic only (GMP), ℓ¹ norms, an approximate inverse of a 654,375-square matrix and a Neumann series, a few thousand CPU hours | None. Section 4 gives a plan and its gaps | Theirs is complete for D = 4 |
| Uniqueness | Not stated formally: "even though we have not formally stated local uniqueness" | Not shown (section 4, item 3) | Same gap |
| Other D, limit in D | None. The text treats D = 4 only. | D ≥ 30 numerically, D = ∞ and the limit are the aim | Ours only |
| Perturbations | "We do not study perturbations." | Not studied | Same |

### Known, must be cited

1. **Reiterer and Trubowitz (R1).** The rigorous existence of Choptuik's solution, analytic across the light cone, as
   a contraction in a weighted ℓ¹ coefficient space with the period an unknown, and a principal part that is diagonal
   up to a triangular shift. Any statement on proving the echoing solution by contraction in a coefficient space is
   theirs at D = 4. (Already in this file, §1.)
2. **Gundlach (R2, R3).** The formulation as an eigenvalue problem, the center expansion with two free periodic
   functions "solved in closed form", and the finding that analyticity at the past self-similarity horizon is one
   condition on a free periodic function. Martín-García and Gundlach (R4) for the Fourier decay at the center as
   evidence of analyticity.
3. **Leaver (R7), with Jaffe (1934) and Baber and Hassé (1935) as he names them.** A series whose convergence at the
   next singular point is the boundary condition, selected through the minimal solution of a recurrence and a
   continued fraction. This is the mechanism of section 1 of the note, in a linear problem.
4. **Gautschi (R6) and Pincherle**, with Olver, Miller and the sources of #733 (R8). Minimal solutions, Pincherle's
   theorem, and closing a recurrence from above with a zero.
5. **Costin (R9) and Braaksma (R10).** The vanishing of a Stokes constant as analyticity of the Borel transform. The
   Stokes reading of the selection condition at D = ∞ rests on them (P6_scope.md).
6. **The radii polynomial and parameterization methods (R15, R16, R17).** Coefficients of an analytic function, or of
   a Fourier series, as unknowns in a weighted ℓ¹ space, a finite block solved by Newton's method, the tail given by
   the diagonal part, a contraction around the numerical solution. The section 4 argument of the note is of this kind.
7. **Segur and Kruskal (R12), Gomide, Guardia, Seara and Zeng (R13).** The exponentially small obstruction as a
   Stokes constant, for breathers.
8. **Xie and Tanveer (R11), as in §6.2.** A contraction uniform in the small parameter for a problem singular in it.

### Same idea in another problem

- **Leaver (R7).** Selection of an eigenvalue by the convergence of a series at the far singular point. In the black
  hole problem it is a linear ODE with a three-term recurrence, in a single variable.
- **Gundlach (R3), Sec. II.** Selection of the solution by analyticity at a singular line, as one condition on a free
  periodic function: the solution is analytic exactly when F vanishes. It is local, at the horizon, and it is the
  condition that every harmonic's multiplier vanish, in the form the note's section 1 avoids.
- **Olver, Gautschi (R6, R8).** A zero at large index for the solution that is small there, for inhomogeneous
  equations as well (B4, B7 of #733), and the first-order case of a recurrence with one homogeneous solution.
- **Xie and Tanveer (R11).** A problem singular in the differential equation (ε²F″ + LF = N) becomes a fixed-point map
  whose linear part is bounded uniformly in ε, with the selection by a Stokes-type constant (§6.2).
- **Breden, Lessard and Mireles James (R16).** All Taylor coefficients as one Newton system, completed by zero above N.
- **Czechowski and Zgliczyński (R18).** An explicit range of the small parameter for a singular problem, by topological
  tools.

### Found in none of the works read

This is a statement about the works above and about the searches, not about the literature.

1. **A series at the center of the echoing solution whose coefficients are all unknowns, with the period, closed from
   above, and convergence as the selecting condition.** R2–R4 use the center series for a few orders as a boundary
   value. R1 uses no power series. R5 expands in 1/D.
2. **The echoing solution at any D other than 4 by a contraction or by a certificate, or a limit D → ∞ of it.** R1 is
   D = 4. R5 is an expansion in 1/D, and its authors list the convergence of that series as open.
3. **The 1/n terms as a bounded change of the backward map in a coefficient space, giving a continuation in 1/n by
   the implicit function theorem.** R11 gets a bound uniform in ε from WKB estimates in spaces with algebraic weights
   and is not computer-assisted, and R18 uses topological tools.
4. **A nonlinear version of Pincherle's theorem or of Miller's algorithm, used to select a solution by convergence.**
   The search (the one on nonlinear recurrences) returned only the linear theory, and Gautschi says of minimal
   solutions beyond three-term recurrences that they have not been thoroughly studied (R6, §0).
5. **A Stokes-multiplier-free selection of the echoing solution.** R1–R5 impose no multiplier condition, and a search
   of their TeX finds none of "Stokes", "Borel", "transseries" or "beyond all orders".
6. **A statement that the formal series at the center converges beyond the light cone when the solution is the echoing
   one.** Not in R1–R5. R3 shows only that the formal series is determined by its free data.

### References checked

Each record was compared with the publisher, arXiv or INSPIRE on 2026-12-24.

| Work | Checked against | Result |
|---|---|---|
| R1, R2, R3, R4, R5 | INSPIRE API (`literature?q=arxiv:...`) | OK: authors, volume and pages as in the table. INSPIRE titles R2 "space-time", arXiv "spacetime". |
| R9 | arXiv abs page; Duke 93 (2) in REF_CHECK.md | OK. The arXiv title is "On Borel summation and Stokes phenomena of nonlinear differential systems", not the Duke title. |
| R7 | Crossref (doi:10.1098/rspa.1985.0119) | OK: Proc. R. Soc. Lond. A 402, 285–298, issued 1985-12-09 |
| R6 | Crossref (doi:10.1137/1009002) | OK: SIAM Rev. 9, 24–82 |
| R10 | Crossref (doi:10.5802/aif.1301); numdam | OK: Ann. Inst. Fourier 42, 517–540 (1992) |
| R12 | Crossref (doi:10.1103/physrevlett.58.747); OSTI | OK: PRL 58, 747–750 (1987-02-23). Crossref has a second entry with the same title at p. 1158, not opened. |
| R13 | Crossref (doi:10.1007/s00222-025-01327-y); arXiv abs | OK: Invent. Math. 240, 661–777 (2025) |
| R15 | Crossref (doi:10.1090/mcom/3046) | OK: Math. Comp. 85, 1427–1459, online 2015-09-28. Volume year 2016 *(unverified)*. |
| R16 | Crossref (doi:10.1016/j.indag.2015.11.001); arXiv abs | OK: Indag. Math. 27, 340–367 |
| R17 | Crossref (doi:10.1007/s00205-017-1186-0); arXiv abs | OK: ARMA 228, 129–157, online 2017-10-22. Volume year 2018 *(unverified)*. |
| R18 | arXiv abs (1909.06207); Crossref (doi:10.1137/15m1007707) | OK: SIAM J. Appl. Dyn. Syst. 15, 1615–1655 (2016). The dissertation is dated June 2016 and was posted in 2019. |
| R11, R14 | REF_CHECK.md (R11); search records from Springer, Colorado and the Max Planck library (R14) | R11 as in REF_CHECK.md. R14: NATO ASI Series B 284, Plenum, 1991; the page count differs between records (389 and 408). |
| Jaffe (1934, Z. Phys.), Baber and Hassé (1935) | Crossref | Baber and Hassé: Proc. Cambridge Philos. Soc. 31, 564–581 (1935), "The two-centre problem in wave mechanics", OK. Jaffe: not found by Crossref *(unverified)*. |
| Pincherle (1894) | Gautschi's reference [45] only | *(unverified)* |

### Gap statement

- **Not obtained.** Segur, Tanveer and Levine (R14), the book. Tanveer (1987) and Xie's needle-crystal papers (JDE 197
  (2004) 349–426 and JDE 216 (2005) 1–31, both in Crossref), where Elsevier's page returned a redirect only. The full
  text of Segur–Kruskal (R12). The published version of R1. Jaffe (1934) and Baber–Hassé (1935), Pincherle (1894),
  Miller (1952), Ramis's papers, and the proofs of R9, R10 and R13.
- **Read in part.** R1: the exterior estimates and the code sections were skimmed, so "read it whole" is not met. R3,
  R4, R5: read where the series at the center, the horizon and convergence are discussed, and the rest by search. R6:
  pages 1–12 of 59. R9 and R13: statements only.
- **Not found.** An explicit theorem that a formal series converges when every Stokes constant vanishes (R9 has the
  Borel-transform version only). A computer-assisted proof for a problem singular in the differential equation that
  turns it into a bounded change of a fixed-point map. Any nonlinear minimal-solution theory. Each of these came back
  empty from the searches above, which are not exhaustive.
- **Not searched.** Papers citing R1 (INSPIRE's cited-by list was not run), Ramis's and Écalle's work on
  summability, Painlevé tritronquée solutions as selection by analyticity, and work on the Kruskal–Segur method for
  other problems.
- **Rounds.** Round 1: the five groups the task names. Round 2: R15 to R18 and R13, from the first-round searches on
  radii polynomials, breathers and singular perturbations. Not iterated to dry.

### Discrepancies and proposed text

1. **The shell can reach arXiv, INSPIRE and Crossref**, against AGENTS.md ("the shell cannot reach websites at all").
   They were used here for sources and records. The AGENTS.md line may be out of date for this machine.
2. **`CONVERGENT_SERIES.md` §4, item 5** says that the closest prior work has not been read. R1–R4 and R7 now have been,
   as far as this entry says. The sentence can be changed to point here. It needs no novelty sentence.
3. **R1's reason for avoiding power series** ("a disk with radius bigger than 1 may already contain singularities")
   bears on the note's §1 "Finite dimension": the note's method needs the light cone, u = 1/n, inside the disk of
   convergence, and fails at D = 24 and 27. That is the same constraint (*inferred*), and the note could cite R1 for it.
4. **No novelty sentence was added.** The facts in "Found in none" are stated as facts about the works read.

## Addendum (2026-12-24, issues #1326 and #361): several echoing solutions, and proofs for every large D

**Closest work, (a): several echoing solutions.** Bizoń, Chmaj and Schmidt (PRL 97, 131101 (2006); L19) predict from a
discrete symmetry, and find in evolutions, a second discretely self-similar solution of Einstein's vacuum equations with
two unstable modes, and write that "it is tempting to conjecture" a countable family with an increasing number of
unstable modes. It differs in the equations (five-dimensional vacuum, triaxial Bianchi IX, not the massless scalar), in
what is solved (an attractor reached by tuning two parameters, not a periodic solution solved for), and in the extent
(one excited solution at one dimension, a conjecture for the rest).

**On the massless scalar itself.** No work read reports, excludes or looks for a second regular discretely self-similar
solution that is smooth at the center and the light cone. The finite-D sources call the first solution unique, locally
unique, "(probably unique)" or expected to be unique, Gundlach 1997 says the solution of his eigenvalue problem is
unique and leaves open only the class with a drifting field (κ ≠ 0), and the 2026 large-D papers say only one exists "in
practice".

**Closest work, (b): proofs for every D above a bound.** Reiterer and Trubowitz (CMP 368, 143 (2019); R1 of the #361
entry): a computer-assisted proof that the first echoing solution exists at D = 4, by a contraction in a weighted ℓ¹
space of Fourier–Chebyshev coefficients. It treats one dimension, counts no growing modes and states no uniqueness. The
nearest proofs that cover infinitely many dimensions with one argument are by hand and for flat Yang–Mills (Bizoń and
Kluszczyński, arXiv:2610.36784; L33: a third self-similar profile in every odd d ≥ 11), and the nearest proofs of a mode
count are Sturm-oscillation arguments for continuously self-similar solutions (Bizoń, CMP 215, 45 (2000); L18). No work
read proves a count of growing modes of a discretely self-similar solution that is not explicit, or any
computer-assisted statement for a whole range of D at once.

**Question.** What is published on (a) more than one spherically symmetric, discretely self-similar solution of the
massless scalar that is smooth at the center and the light cone, with growing modes that increase from one to the
next, and on (b) proofs of the existence of an echoing solution, and of the count of its growing modes, that cover
D = ∞ and every large D at once? Ours: `notes/SECOND_SOLUTION.md` (six solutions at D = 46, echo periods 1.858, 1.853,
1.861, 1.878, 1.903 and 1.932; the second to the first zero of the D = ∞ selection rule), `proof/A_all.md` (existence of
the first solution with every power and every harmonic, at D = ∞ and, by the e = 1/n terms, for large D) and
`proof/A_all_modes.md` (the count of its growing modes at D = ∞ by a determinant count). The first is
reviewed; the second is not finished. This entry sorts the published work against them and adds no novelty sentence.

**Already recorded elsewhere, not repeated.** Cite these by section: the series method and the earlier large-D papers
(§1–§8 and the addenda above, R1–R18 of the #361 entry); Gundlach 1998's mode count by contour integration (#619); the
2025 review, read in full (#380); the CSS families of `SUPERCRITICAL.md` (#359); implosion mode counts, among them Biasi
and Cicortas–Rodnianski–Sandine (2026-12-11 addendum); discrete self-similarity in other fields
(`notes/ECHO_ANALOGUES.md`, "Ranked closest analogues" and §A, §C); Yang–Mills profiles, the AI-assisted root counts and
the unstable-singularity networks (`notes/YANG_MILLS_AI.md` §1 A5 and A6, §2 N1 and N2); countable families as a blind
spot (`notes/DIRECTION_REVIEW.md` §2.3 and §4).

**How.**
- **Searches.** 34 web searches on 2026-12-24 (all in standard mode), 13 INSPIRE queries and 6 cited-by lists
  (Cicortas–Kehle 11, Reiterer–Trubowitz 30, Gundlach 1997 151, the 2007 review 314 of which 250 kept,
  Martín-García–Gundlach 49, Rozali–Way 14), one arXiv API search, and a Semantic Scholar request that returned HTTP
  429. Every query, also those that found nothing, is in `~/out1326lit/read_log.md` on the sprite (to go into the
  raw-data repository's folder for this issue). The cited-by titles were filtered locally for "excit", "famil",
  "second", "countabl" and similar words.
- **Read as LaTeX** (the arXiv e-print, `curl`, 2026-12-24; quotes are verbatim, with the math rendered in Unicode, and
  each was checked by a script against the source). AGENTS.md says the shell reaches no website, but on this machine it
  reached arxiv.org, inspirehep.net, api.crossref.org and export.arxiv.org again.
- **Not obtained:** Choptuik 1993; Straumann and Zhou 1990; Bartnik and McKinnon 1988; Hunter 1977; Celletti and
  Chierchia's papers (records only). Bland's thesis was read in the #1152 addendum above (B1), and not opened again
  here.
- **Text addressed to an AI agent:** none. Six sources state their own AI use; one of them (arXiv:2611.07007) cites this
  repository, see L13.
- **Inferences** are marked *inferred*. "Read" says how deep: *full* is the whole TeX read, *part* means the sections
  named, the rest searched for "excited", "countable", "second", "other", "unique" and "unstable mode".

### (a) The same field: one echoing solution, or more (item 1)

Columns: what was read; what the work contains that `SECOND_SOLUTION.md` also has; what ours has and the work lacks; a
quotation with its place.

| Row | Work | Read | Also in ours | Ours has, it lacks | Quotation (place) |
|---|---|---|---|---|---|
| L1 | **C. Gundlach**, Phys. Rev. D 55, 695 (1997), arXiv:gr-qc/9604019 (R3 above) | TeX (112,723 characters): the sections "Formulation as an eigenvalue problem", "Perturbations, universality, and renormalisation" and "Other self-similar scalar field solutions" read; the rest by search | The echoing solution as a periodic boundary-value problem with the period Δ as the eigenvalue. The count of free data against boundary conditions allows "at most a discrete set". The class is bounded field (κ = 0), real, DSS, with the even–odd symmetry (the metric has even frequencies, the field odd ones), which is the odd-harmonic class of `A_all.md` and of the six solutions (Y has odd harmonics, E and c even ones). One growing mode | A second solution in that class, or a search for one. The paper constructs one and says it is unique there. The only open question it states about more solutions is for the class with κ ≠ 0 (a field that drifts linearly in τ, no even–odd symmetry), "an infinity of new solutions, or no new solutions at all" | "the unique solution of the resulting eigenvalue problem coincides with Choptuik's attractor to numerical precision" (Other self-similar scalar field solutions). "Numerically I have constructed one such solution. Locally it is unique." (Formulation as an eigenvalue problem). "I have found exactly one unstable mode of the critical solution." (Perturbations, universality) |
| L2 | **J. M. Martín-García, C. Gundlach**, Phys. Rev. D 68, 024011 (2003), arXiv:gr-qc/0304070 (R4) | TeX (125,109 characters): Conclusions, the continuation sections, the figure captions, by search | The same problem solved with Fourier modes in τ and shooting in x; the statement that the continuation past the Cauchy horizon with a regular center is unique | A second regular solution. The paper's only remark on other solutions is about spacetime diagrams that "can probably arise in other DSS scalar field solutions", with no solution given | "(although they can probably arise in other DSS scalar field solutions)" (Conclusions) |
| L3 | **C. Gundlach, J. M. Martín-García**, Living Rev. Relativ. 10, 5 (2007), arXiv:0711.4620 | TeX (128,567 characters), by search for "excited", "countable", "other", "second", "unique", "unstable modes" and the passages found | The review's scalar section: the solution found once, with one growing mode; the countable family conjectured for the 4+1 vacuum model (L19) and the 2+1 CSS family (L17) | A second solution of the scalar field | "the conjecture that there is a countable family of DSS solutions with n unstable modes" (Sec. on vacuum 4+1) |
| L4 | **C. Gundlach, D. Hilditch, J. M. Martín-García**, arXiv:2507.07636 (2025) | TeX (265,898 characters), read in full in #380; here by search for the same words | The same statements, a version later, with the Hunter family, the Bizoń families and the quantized-speed families of the fluid and NLS implosions listed (L21, L24, L28 and others) | The scalar field's second solution | "It is conjectured that there is in fact a countable family of DSS solutions with n unstable modes." (Sec. on vacuum Bianchi IX in 4+1) |
| L5 | **E. Sorkin, Y. Oren**, Phys. Rev. D 71, 124005 (2005), arXiv:hep-th/0502034 | TeX by search; the abstract | The echoing period Δ in each dimension 4 ≤ D ≤ 11 (their finite-D scan), the first solution only | A second solution at any D. The search found no word for one. | none (no passage on other solutions) |
| L6 | **J. Bland, B. Preston, M. Becker, G. Kunstatter, V. Husain**, Class. Quantum Grav. 22, 5355 (2005), arXiv:gr-qc/0507088 | TeX by search; the abstract and introduction | γ in 3.5 ≤ D ≤ 14 and the first solution | A second solution | "numerically in terms of a unique, discretely self-similar critical solution which serves as an attractor" (Introduction) |
| L7 | **J. Bland, G. Kunstatter**, Phys. Rev. D 75, 101501 (2007), arXiv:hep-th/0702226; **T. Taves, G. Kunstatter**, Phys. Rev. D 84, 044034 (2011), arXiv:1105.0878; **Bland's thesis** | The two papers: abstracts and a search of the TeX. The thesis was not opened here; the #1152 addendum (B1) read its Ch. 4. | γ and Δ at D = 5 and to D = 7 | A second solution | none |
| L8 | **D. Garfinkle, C. Cutler, G. C. Duncan**, Phys. Rev. D 60, 104007 (1999), arXiv:gr-qc/9908044 | Abstract and a search of the TeX | A DSS critical solution at D = 6 | A second solution | "The critical solution has discrete self-similarity." (abstract) |
| L9 | **M. Rozali, B. Way**, JHEP 11, 106 (2018), arXiv:1807.10283  | TeX (46,317 characters): the sections on oscillatons and on Choptuik scaling | A large-D limit of the scalar collapse with a threshold and γ = 1/2; a remark that CSS solutions of the Roberts family have "more than one growing mode" | Any DSS solution, first or second | "perturbations of the Roberts solution contain more than one growing mode" (Oscillatons and Choptuik Scaling) |
| L10 | **C. R. Clark, G. L. Pimentel**, JHEP 11, 017 (2025), arXiv:2504.10590 | TeX (255,286 characters): Introduction and Section 2 by search | The CSS solution at D = ∞ and its perturbation spectrum, with a statement of the universality picture for DSS | A DSS solution; a second one | "The critical manifold has codimension 1 and contains a single, unique attractor." (Introduction and Summary) |
| L11 | **C. Ecker, F. Ecker, D. Grumiller, T. Jechtl**, SciPost Phys. 20, 176 (2026), arXiv:2602.10185 | TeX (226,874 characters): Sections 1 and 2, the linear-perturbation section and the appendix on the singular branch, by search | The echoing solution as a periodic problem, found by Newton's method from both ends, and continued in D; the singular branch at the horizon is a second solution of the local equations, not a regular one | A second regular solution. They assume there is one, and one growing mode | "In practice, only a single such solution exists, so the CSC and its echoing period Δ are uniquely determined." (Constructing critical spacetime crystals) |
| L12 | **C. Ecker, F. Ecker, D. Grumiller**, Phys. Rev. Lett. 136, 191401 (2026), arXiv:2601.14358 (R5) | TeX (56,788 characters): abstract, summary and outlook, the sections on NLO by search | "An infinite family" of closed-form DSS solutions at large D, labeled by the free function β(τ) and a period Δ that is arbitrary at LO and constrained by one consistency condition at NLO, so it is not a set of distinct echoing solutions. They expect further conditions at higher orders to fix β and Δ, and call that "consistent with the numerical expectation that DSS solutions are unique at finite D". A second branch, with a singular horizon, is not regular | The selection of Δ to all orders, and a ladder | "consistent with the numerical expectation that DSS solutions are unique at finite D" (Summary and outlook). "We construct, in closed analytic form, an infinite family of such solutions" (abstract) |
| L13 | **C. Ecker, F. Ecker, D. Grumiller**, arXiv:2611.07007 (preprint) | TeX (66,230 characters): all but the numerical sections' details | Δ → 1.6439 at D = ∞ (D ≤ 200). The summary asks for instanton corrections. A footnote cites this repository's D ≤ 61 results, and the text calls a Claude-based γ → 1/2 "not yet been verified by human analysis" | A second solution; the selection rule | "This will likely require to add instanton corrections of the form e^(−1/ε) to our power-law expansion in ε." (Summary and outlook) |
| L14 | **S.-H. Lai, W.-Y. Wen**, Phys. Rev. D 114, 124073 (2026), arXiv:2610.04960 | TeX (63,979 characters): abstract and the section on branches, by search | The large-D critical spacetime (the fit for β) and its Polyakov flux | A second solution. Its "branches" are the throat and the singular branch at one phase | "Regularity at the center and the self-similar horizon fixes the DSS-compatible auxiliary-field state." (abstract) |
| L15 | **E. W. Hirschmann, D. M. Eardley**, Phys. Rev. D 52, 5850 (1995), arXiv:gr-qc/9506078 | TeX (37,859 characters): Introduction, abstract | The complex scalar's CSS solution has a growing oscillatory pair besides the real one, so more than one growing mode; they guess it "plausibly" develops into Choptuik's DSS solution | A real field; solutions that are DSS | "Upon perturbing the critical solution for the complex scalar field, we find two growing modes." (Introduction) |
| L16 | **M. W. Choptuik, E. W. Hirschmann, S. L. Liebling, F. Pretorius**, Phys. Rev. D 68, 044007 (2003), arXiv:gr-qc/0305003 | Abstract and the introduction | A second unstable mode of the spherical solution, with ℓ = 2 (evidence in axisymmetric evolutions, in conflict with the perturbative results) | Spherical symmetry only in ours | "The existence of a non-spherical unstable mode is in conflict with previous perturbative results" (abstract) |
| L17 | **D. Garfinkle, C. Gundlach**, Phys. Rev. D 66, 044015 (2002), arXiv:gr-qc/0205107; **J. Jałmużna, C. Gundlach, T. Chmaj**, Phys. Rev. D 92, 124044 (2015), arXiv:1510.02592; **A. V. Frolov**, Phys. Rev. D 56, 6433 (1997), arXiv:gr-qc/9704040 | The first: abstract, Perturbations and Conclusions in full. The others: abstracts and searches of the TeX. | The same field at D = 3 (Garfinkle's CSS family, one per integer n): the n-th has n − 1 growing modes. The 2015 paper: its n = 4 solution has three growing modes, and they conjecture a true solution with one. Frolov: the Roberts CSS solution has a continuous spectrum | A DSS family. Their members are continuously self-similar. | "This means that the CSS background solution with index n has n − 1 unstable (k > 0) modes." (Garfinkle–Gundlach, Perturbations). "The perturbation spectrum is found to be not discrete" (Frolov, abstract) |

### (a) Countable families in other problems (item 2)

Columns as above. A second table, below, answers the four questions for each family.

| Row | Work | Read | Also in ours | Ours has, it lacks | Quotation (place) |
|---|---|---|---|---|---|
| L18 | **P. Bizoń**, Commun. Math. Phys. 215, 45 (2000), arXiv:math-ph/9910026; **P. Bizoń, T. Chmaj, Z. Tabor**, Nonlinearity 13, 1411 (2000), arXiv:math-ph/9912009 | The first: TeX (33,932 characters), abstract, "Proof of Theorem 1" and "Stability". The second: TeX (38,676 characters), abstract and the statements of its two conjectures. | A countable family of self-similar wave maps (3+1 into S³) with the number of unstable modes equal to the index; the first excitation is the critical solution, and the second paper conjectures, from evolutions, that the codimension-one stable manifold of a solution with exactly one instability is the threshold. Shooting for the family | DSS. Gravity. A large-dimension limit. Its mode count uses the time-translation mode as a Sturm comparison function | "it follows by the standard result from Sturm-Liouville theory that there are exactly n positive eigenvalues" (Stability) |
| L19 | **P. Bizoń, T. Chmaj, B. G. Schmidt**, Phys. Rev. Lett. 95, 071102 (2005), arXiv:gr-qc/0506074; **same authors**, Phys. Rev. Lett. 97, 131101 (2006), arXiv:gr-qc/0608102 | The 2006 paper: abstract, introduction, numerics by search. The 2005 paper: search only (no hit for "countable"). | A DSS critical solution of Einstein's equations (five-dimensional vacuum, SU(2) ansatz), and a second DSS solution with two unstable modes, predicted by a discrete symmetry and found in evolutions | The massless scalar; a solved, periodic second solution; a count past two; the echo periods | "a countable family of DSS solutions with increasing number of unstable modes" (Introduction) |
| L20 | **C. Lechner, J. Thornburg, S. Husa, P. C. Aichelburg**, Phys. Rev. D 65, 081501 (2002), arXiv:gr-qc/0112008; **P. Bizoń, A. Wasserman**, Class. Quantum Grav. 19, 3309 (2002) (read later: the addendum of 2026-12-26, issue #1326) | Lechner et al.: TeX (26,249 characters), whole. Bizoń–Wasserman: through Lechner et al. only. | In the SU(2) σ-model with gravity, a countable family of CSS solutions indexed by nodes, the first excitation with one unstable mode, and a DSS solution at large coupling, joined to the CSS one by a bifurcation resembling a heteroclinic loop | The scalar; a DSS ladder | "a countably infinite family of CSS solutions exists" (Introduction) |
| L21 | **P. Bizoń, Z. Tabor**, Phys. Rev. D 64, 121701 (2001), arXiv:math-ph/0105016; **P. Bizoń**, Acta Phys. Polon. B 33, 1893 (2002), arXiv:math-ph/0206004; **P. Bizoń**, arXiv:2611.04861 (2026) | Abstracts; the 2026 paper's abstract and search of the TeX | Yang–Mills in 5+1: a countable family W_n of self-similar solutions with n unstable modes, W_1 the critical one (as quoted in the 2025 review); the 2026 paper: "infinitely many self-similar solutions with an increasing number of unstable modes" | DSS; gravity | "infinitely many self-similar solutions with an increasing number of unstable modes" (abstract of arXiv:2611.04861) |
| L22 | **P. Bizoń, D. Maison, A. Wasserman**, Nonlinearity 20, 2061 (2007), arXiv:math/0702156; **P. Bizoń, P. Breitenlohner, D. Maison, A. Wasserman**, Nonlinearity 23, 225 (2010), arXiv:0905.3834 | Abstracts; the 2010 paper's "Linear stability analysis" by search | A countable family of regular self-similar solutions of the focusing wave equation, the n-th with n + 1 negative eigenvalues (one the gauge mode). Proved with a Sturm oscillation count | DSS; gravity | "the eigenfunction ξ^(n)(x) has n nodes, which in turn" (Linear stability analysis; the sentence ends "exactly n eigenvalues below k² = −1") |
| L23 | **M. S. Volkov, O. Brodbeck, G. V. Lavrelashvili, N. Straumann**, Phys. Lett. B 349, 438 (1995), arXiv:hep-th/9502045; and, as records, Bartnik–McKinnon, Phys. Rev. Lett. 61, 141 (1988); Straumann–Zhou, Phys. Lett. B 237, 353 (1990); Choptuik–Chmaj–Bizoń, Phys. Rev. Lett. 77, 424 (1996), arXiv:gr-qc/9603051 | The 1995 paper: abstract and the node argument. The others: records and search snippets. | The Bartnik–McKinnon solutions: a countable static family of Einstein–Yang–Mills, the n-th with n odd-parity sphaleron-like unstable modes, proved; the even-parity count was not proved then. Total 2n in the literature (search snippet, not read) | A DSS family | "It is proven that there are precisely n odd-parity  sphaleron-like" (abstract) |
| L24 | **H. Maeda, T. Harada**, Phys. Rev. D 64, 124024 (2001), arXiv:gr-qc/0109095; **C. R. Clark, G. L. Pimentel**, arXiv:2612.11914, arXiv:2612.11918 and arXiv:2612.11898 (2026) | The first: abstract and a search. The three 2026 papers as TeX, 2026-12-24: 2612.11914 Secs. 1 to 4 and Appendices B and C whole, A and D skimmed; 2612.11918 whole; 2612.11898 its Table 1, the notes to it and the Hunter and sonic-point text by search. Set against our rule in [SELECTION_PRIOR.md](SELECTION_PRIOR.md). | The Hunter series (Newtonian: highly unstable, with Hunter (A) the one with a single unstable mode), and its relativistic version at D = ∞ in the large-D expansion: a discrete set of central densities η₀₀ from the vanishing of the Stokes jump at the sonic point, found as the roots that stay put of the polynomial a_n(w, η₀₀) from the connecting-region recursion, n up to 250; the first root is FLRW, the second the critical solution (closed form at w = 1/5); the same polynomial method gives the perturbation exponents, k₀ = 2 and γ = 1/2. Formal and numerical, nothing proved; the count of one more growing mode per branch is stated, not argued; DSS and the scalar field appear only as an outlook | A theorem at M = 1 (given Braaksma); DSS; the scalar field. Their selection is at a sonic point with one real unknown, ours at the light cone with a profile and a frequency | "Requiring the associated Stokes jump to vanish selects a discrete family of solutions, ordered by increasing central density." (2612.11914, abstract). "We suspect that identifying the nonperturbative sector and requiring the solution to be analytic across the past self-similarity horizon could determine this remaining freedom" (2612.11914, Sec. 4, last bullet). "Each successive higher central density branch examined beyond GRHA has one additional physical growing mode" (2612.11918, Summary and Outlook) |
| L25 | **F. Merle, P. Raphaël, I. Rodnianski, J. Szeftel**, Ann. Math. 196, 567 (2022), arXiv:1912.10998; **T. Buckmaster, G. Cao-Labora, J. Gómez-Serrano**, Forum Math. Pi 13, e6 (2025), arXiv:2208.09445; **A. Biasi**, CNSNS 103, 106014 (2021), arXiv:2104.05728 | Abstracts; Biasi's and the Cicortas–Rodnianski–Sandine mode counts are in the 2026-12-11 addendum | Smooth self-similar implosions of the Euler equations at a discrete sequence of speeds that accumulates at a critical value | DSS; any mode count (Biasi: at least n − 1 for the n-th, from that addendum) | "for a sequence of quantized speeds accumulating to a critical value" (Merle et al., abstract) |
| L26 | **Y. Wang, ..., T. Buckmaster, J. Gómez-Serrano, ..., C.-Y. Lai** (22 authors), arXiv:2509.14185 (2025); **Y. Wang, T. Léger, C.-Y. Lai, T. Buckmaster**, arXiv:2511.22819 | TeX (the first: abstract, the stability paragraph and the λ-formula); abstract of the second | A numerical ladder of unstable self-similar solutions with the n-th having n unstable modes, for porous media, Boussinesq and 3D Euler with a boundary, and an empirical rule for the blow-up rate against n | DSS; a proof | "For the n-th unstable solution discovered, we find n unstable modes" (Discovery of Unstable Singularities, "Discovery") |
| L27 | **I. Glogić, D. Hilditch, D. Wallauch**, arXiv:2512.16623 (2025) | TeX (252,128 characters): abstract, introduction, Section 1.4, statements of the theorems; the proofs of the resolvent bounds were skimmed | **A countable family of discretely self-similar blow-up solutions, proved to exist for every dimension d ≥ 1, in closed form, with n + 1 non-negative unstable eigenvalues for the n-th profile** (a wave-maps-type equation into S¹, period 2π/n) | Gravity; a real equation with a regular light cone only by construction; the profiles are exact, so no selection problem | "to the best of our knowledge has not been recovered numerically in the physics literature" (Physical motivation, Related results, and Discussion; of the higher-codimension DSS solutions) |

**What the families have in common with the ladder, and where they differ** (*inferred*, from the rows above).

| Family | What selects the members | Growing modes, member to next | Accumulate? | DSS? |
|---|---|---|---|---|
| Wave maps S³ (L18) | Regularity at the light cone, by shooting; the count of nodes | n for the n-th (+1 each) | asymptotic formulas for large n are in L22 (section "Asymptotic formula for b_n and c_n"), not read | no, CSS |
| YM 5+1 (L21) | Regularity at the light cone | n for W_n | not stated in the sources read | no, CSS |
| Focusing cubic wave (L22) | Regularity inside the light cone | n + 1 negative eigenvalues | not stated | no, CSS |
| Bartnik–McKinnon (L23) | Regularity at the center and at infinity | n odd-parity (proved); 2n in total (literature) | not stated in the sources read | no, static |
| Garfinkle in 2+1 (L17) | Regularity at the light cone | n − 1 | not stated | no, CSS |
| Fluid, D = ∞ (L24) | Vanishing Stokes jump at the sonic point | +1 per branch, stated and not argued | not stated; the roots continue into the complex plane beyond the last real one | no, CSS |
| Euler implosions (L25) | Smoothness at the acoustic cone | not counted in the papers read | **yes**, to a critical speed | no, CSS |
| Unstable singularities (L26) | Numerical, a rule for λ | n for the n-th | λ_n tends to 1 in the empirical rule | no, CSS |
| 4+1 and 5D vacuum (L19) | Symmetry; evolutions | two for the second; a conjecture for more | not stated | **yes** |
| S¹ wave map (L27) | Exact profiles | n + 1 non-negative eigenvalues for the n-th | periods 2π/n shrink to zero | **yes** |
| Ours | Zeros of the D = ∞ selection rule | about 2k − 1 for the k-th, where counted | not shown | **yes** |

**The closest analogue of the ladder.** For a discrete selection by the vanishing of one condition at a singular point
at D = ∞, and a ladder of solutions with an increasing number of growing modes: L24 (Clark and Pimentel). For a
discretely self-similar ladder, with a proved existence and a proved count: L27 (Glogić, Hilditch and Wallauch), whose
authors say the higher members have not been seen in the physics literature. For gravity and a conjecture of this
shape: L19 (Bizoń, Chmaj and Schmidt). No row has the three together.

### (b) Proofs (item 3)

| Row | Work | Read | What it proves | Ours has, it lacks | Quotation (place) |
|---|---|---|---|---|---|
| L28 | **S. Cicortas, C. Kehle**, Arch. Ration. Mech. Anal. 250, 37 (2026), arXiv:2412.09540 | TeX (111,378 characters). Read: the abstract, Section 1 whole, the outline of the proof, Section 2 (the data) and the proof of the theorem. The four region sections (the bootstrap estimates) were read by statements and headings only. | See below | See below | "To date, no rigorous construction of discretely self-similar naked singularities has been achieved." (Introduction, The main theorem) |
| L29 | **M. Reiterer, E. Trubowitz**, CMP 368, 143 (2019) (R1) | As in the #361 entry | The first echoing solution at D = 4, analytic across the past light cone, computer-assisted | Other D; the count; the limit D → ∞ | see R1 |
| L30 | **M. Cadiot, A. D. Ionescu, S. Palasek**, arXiv:2610.06678 (2026) | TeX (the abstract, the introduction, Theorem 1 and the reference list; the proofs by headings) | Exact discretely self-similar profiles, periodic in the self-similar time and real-analytic across the light cone, of the *defocusing* wave equation u_tt − Δu + u^p = 0 in (d, p) = (9, 3), (7, 5) and (6, 7), by a computer-assisted Newton–Kantorovich argument in a Banach algebra of Fourier–Chebyshev coefficients, with bounds for the linear inverses uniform in the Fourier index n. All dimensions d ≥ 9 for p = 3 follow from d = 9 by dummy variables and finite speed of propagation | Gravity; a selected solution among several; the count; a bound uniform in the dimension. Each (d, p) is its own computation | "The main analytic ingredients are an exact description of the linear mode operators and uniform bounds for their inverses." (abstract) |
| L31 | **I. Glogić, D. Hilditch, D. Wallauch** (L27) | As in L27 | Existence and nonlinear stability of the whole family, with the co-dimension set by the unstable spectrum, by resolvent bounds and an explicit hypergeometric connection | Gravity; solutions that are not explicit | "first result on the existence and stability of discretely self-similar blowup for a geometric wave equation" (abstract; the full sentence begins "To our knowledge") |
| L32 | **O. Costin, R. Donninger, X. Xia**, Nonlinearity 29, 2451 (2016), arXiv:1411.2947; **O. Costin, R. Donninger, I. Glogić**, Commun. Math. Phys. 351, 959 (2017), arXiv:1604.00303 | Abstracts and the supersymmetric step by search | The mode stability of the Shatah–Turok–Spergel wave map (the only unstable mode is the time shift), and of the explicit wave maps in d ≥ 4, by a supersymmetric factorization that removes the shift mode and an analytic argument | A computer; a discretely self-similar solution; a count above one | "We give a rigorous proof for its mode stability." (abstract of arXiv:1411.2947) |
| L33 | **P. Bizoń, I. Glogić, A. Wasserman**, Phys. Rev. D 114, 064021 (2026), arXiv:2602.00345; **P. Bizoń, R. Kluszczyński**, arXiv:2610.36784; **P. Bizoń**, arXiv:2611.21767 | The first two in `YANG_MILLS_AI.md` N1 and A5. Here: the abstracts of the last two. | Flat Yang–Mills: the smooth self-similar profiles in every odd d ≥ 11 reduce to the zeros of a polynomial (BGW); a third profile exists in every odd d ≥ 11, by an endpoint sign calculation, by hand (BK); and in every even d ≥ 12, by a "nonlinear connection problem" (2611.21767). Uniqueness is open | A computer; gravity; DSS | "Uniqueness remains open in general." (abstract of arXiv:2610.36784) |
| L34 | **P. Biernat, R. Donninger**, Nonlinearity 31, 3543 (2018), arXiv:1610.09496 | TeX: abstract, introduction, the Sturm paragraph | The spectral stability of a self-similar blow-up of the harmonic-map heat flow, with interval arithmetic for the profile and a Sturm oscillation argument for the eigenvalues below −1, where −1 to 0 needs the computer | A DSS solution; a gravity system | "a simple Sturm oscillation argument" (Introduction) |
| L35 | **M. Reiterer**, arXiv:1510.05310 (2015, preprint) | TeX: abstract, introduction | A class of time-periodic linear symmetric hyperbolic equations that are of finite codimension, so only finitely many growing solutions remain, as an abstract version of the numerical observation about Choptuik's spacetime | The number of growing modes; the equation of the echoing solution | "only finitely many independent growing solutions are left" (Introduction, Motivation) |

**What L28 proves, and does not** (Cicortas and Kehle; read as above).
- **Equations.** The spherically symmetric Einstein–scalar system with Ric = 2 dφ ⊗ dφ in 3+1 dimensions
  (spheres of area radius r). No other dimension is treated anywhere in the paper.
- **Region.** The exterior of the past light cone of the singularity: {−1 ≤ u < 0, v ≥ 0}, with future null infinity
  incomplete. The interior is an open problem, stated twice ("It remains an open problem to smoothly attach interior
  fill-ins"). They add that an interior with C² regularity must have a region of mass aspect ratio of order one.
- **Size.** The field and the mass aspect ratio are small: sup |φ| ≪ 1 and sup |μ| ≪ 1 (the smallness depending on Δ),
  with κ = F(−e^(−Δ))/Δ small. They write that these solutions "are fundamentally different from those numerically
  observed by Choptuik", whose mass aspect ratio is not small. The abstract says the same in a parenthesis: "Our
  examples require however that the mass aspect ratio is uniformly small".
- **Period.** Any Δ > 0 ("For any Δ > 0, there exist spherically symmetric exterior-naked singularity
  solutions"). The period is not selected: it is a free parameter of the data on the ingoing cone, with φ a
  periodic seed (*inferred*: no regularity at a center is imposed in the exterior).
- **Self-similarity.** Exact on the ingoing cone only. The solution is "approximately" discretely self-similar away from
  it (their Remark after the theorem). Smooth on the cone and everywhere but the vertex.
- **Method.** Characteristic data, a decomposition into four regions and bootstrap estimates in each. The text
  mentions no computer calculation (the TeX has no occurrence of "computer").
- **Not in the paper:** the interior, uniqueness, growing modes, stability, any D other than 4, and Choptuik's solution.
  It names Reiterer and Trubowitz as the work that constructs a candidate "defined however only in an open
  neighborhood of the causal past of an ingoing cone". It poses the question whether the threshold consists of
  asymptotically DSS naked singularities as open.
- **Later work citing it** (INSPIRE, 11 papers, read by title and abstract): Li, 2508.07655 and 2609.15107 and An,
  2609.04723 (instability of the k-self-similar solutions), Zheng, 2609.33168 (charged naked singularities) and
  2605.16235 (stability of CSS naked singularities), Clark and Pimentel (2504.10590), Wu (2606.17135), Tomašević et al.
  (2509.03584 and 2509.03587), Redondo-Yuste (2607.27343) and the 2025 review. **None constructs the interior or treats
  another D.** The same holds for the 30 papers that cite Reiterer and Trubowitz (INSPIRE, titles, abstracts of those on
  collapse): the ones that use its method are L27 and L30, in other equations. No search found a follow-up (web search
  34).

**The count of growing modes, by method** (the second half of item 3). For a *continuously* self-similar solution the
count is an ODE spectral problem, and the proofs found use: (i) Sturm oscillation with the time-translation mode as a
comparison function (L18, L22; L34 below −1); (ii) a node count of a Schrödinger-type equation (L23, odd parity);
(iii) supersymmetric removal of the translation mode, then an analytic bound on the partner (L32); (iv) interval
arithmetic for the profile, for the remaining eigenvalue range (L34); (v) an exact solution of a hypergeometric
connection problem when the profile is explicit (L27). For a *discretely* self-similar solution (a time-periodic,
non-self-adjoint problem) the sources read contain: L27 (explicit profiles only), L35 (finiteness only), Gundlach 1998
(numerical contour integration, #619) and Gundlach 1997 (a count by computing, L1). **No proof of the count for a
solution that is not explicit was found, and none by the argument principle.** Clark and Pimentel say for their fluid
count that "a rigorous proof would require an exclusion argument for any new relevant modes appearing as n is
increased further" (2612.11918, Universality) and that the recursion "may provide a way to prove" it (Summary).

### (b) Certificates that hold for a whole range up to a singular limit (item 4)

R11, R13 and R15–R18 of the #361 entry stay the list. These are what it lacks.

| Row | Work | Read | What it covers | Ours has, it lacks | Quotation (place) |
|---|---|---|---|---|---|
| L36 | **B. Barker, K. Zumbrun**, Math. Models Methods Appl. Sci. 26, 2451 (2016), arXiv:1601.00837; **B. Barker, J. Humpherys, K. Rudd, K. Zumbrun**, Commun. Math. Phys. 281, 231 (2008), arXiv:0705.4237 | Abstracts; search of the TeX | An Evans function counted by the argument principle with interval arithmetic, for viscous shocks from Mach 1.86 (energy estimates below) to about 1669 (asymptotic analysis expected above), the middle range as a finite set of verified cells. The 2008 paper argues that a proof at every amplitude needs a large-amplitude limit by singular-perturbation analysis plus the numerics | A single computation up to the singular limit; a proof by one bound for a continuum | "the first rigorous numerical proof based on Evans function computations" (Barker–Zumbrun, abstract) |
| L37 | **B. Barker**, J. Differ. Equ. 257, 2950 (2014), arXiv:1401.5371 | Abstract | A proof for roll waves in the small-amplitude (KdV) limit by interval arithmetic, with the parameter space carved into pieces | The same: a finite set of pieces; the limit is a regime, not a point of the proof | "in the small-amplitude KdV limit" (abstract) |
| L38 | **J. Dahne, J.-L. Figueras**, arXiv:2410.05480 (2024, preprint, not found in Crossref) | Abstract, and search of the TeX | Several branches of radial self-similar singular solutions of the NLS and CGL equations, with a count of monotone intervals; analytic bounds at infinity combined with computer-assisted bounds near the origin | DSS; a limit; gravity | "We are also able to control the number of monotone intervals of the profiles" (abstract) |
| L39 | **P. Bizoń, R. Kluszczyński** and **P. Bizoń** (L33) | Abstracts | One argument, by hand, for every odd d ≥ 11 (and, with a connection problem, every even d ≥ 12): the only found existence proof that covers infinitely many dimensions at once | A computer; gravity | "we prove the existence of an additional root" (abstract of arXiv:2610.36784) |
| L40 | **A. Celletti, L. Chierchia**, J. Math. Phys. 28, 2078 (1987); Commun. Math. Phys. 118, 119 (1988) | Search snippets only; the records are in Crossref | Computer-assisted KAM estimates with an explicit threshold ε₀, so the proof holds for every ε ≤ ε₀, down to ε = 0 *(from the snippets, not read)* | A nonlinear PDE, a selected solution | none (not read) |
| L41 | **K. Goldstein, V. Jejjala**, arXiv:2609.21797 (2026, preprint) | Abstract | A computer-assisted existence proof that splits the exterior into a convergent horizon series, a core enclosed by a parameter-dependent Taylor model and an asymptotic stable manifold. One parameter point, not a range | A range; a limit | "a compact core enclosed by a parameter dependent Taylor model with directed rounding" (abstract) |

### Known, must be cited

1. **Reiterer and Trubowitz (L29).** The existence proof for Choptuik's solution at D = 4, computer-assisted.
2. **Cicortas and Kehle (L28).** The only proof of a DSS naked singularity of the Einstein–scalar system, in the
   exterior, with a small field, an arbitrary period, and D = 4. It is not Choptuik's solution, and its authors say so.
3. **Gundlach (L1), Martín-García and Gundlach (L2), the two reviews (L3, L4).** The periodic boundary-value problem,
   the statements that the solution is unique or locally unique, and the countable families stated for other models.
4. **Ecker, Ecker, Grumiller and Jechtl (L11, L12, L13).** The echoing solution at every real D > 3 and its limit
   1.6439 at D = ∞, and the statement that only one regular solution exists in practice.
5. **Bizoń, Chmaj and Schmidt (L19).** A DSS solution of Einstein's equations with two unstable modes and the
   conjecture of a countable family of them.
6. **Glogić, Hilditch and Wallauch (L27).** A proved countable family of DSS blow-up solutions, with the mode count.
7. **Bizoń (L18), Bizoń, Breitenlohner, Maison and Wasserman (L22), Volkov et al. (L23).** Countable families with
   a proved count of unstable modes (Sturm oscillation, a node count).
8. **Clark and Pimentel (L24, L10).** The large-D expansion in which a discrete family is selected by the vanishing of
   a Stokes jump, and the count of its growing modes; and the CSS solution at D = ∞.
9. **Merle–Raphaël–Rodnianski–Szeftel, Buckmaster–Cao-Labora–Gómez-Serrano (L25), Wang et al. (L26).** Discrete
   families of self-similar profiles ordered by instability.
10. **Cadiot, Ionescu and Palasek (L30).** The method of R1 reused for exact DSS profiles of a wave equation.
11. **Costin–Donninger–Xia and Costin–Donninger–Glogić (L32), Biernat–Donninger (L34).** Proofs of mode stability.

### Same idea in another problem

- **A ladder ordered by the number of unstable modes (L18, L21, L22, L23, L24, L26, L27).** The n-th member has n, n + 1
  or 2n unstable modes. Ours has about 2k − 1 where counted, so the step per member differs from every family above, but
  the families of L23 (2n in total) and of L26 differ from each other in the step too.
- **A selection by a vanishing Stokes-type condition at a singular point (L24; R9, R11, R13 above).** In L24 it
  selects the discrete family itself, at D = ∞.
- **A Hopf-type or heteroclinic transition between CSS and DSS (L15, L20, ECHO_ANALOGUES.md).** The complex scalar's
  second growing mode as the seed of a DSS solution, and the σ-model's DSS solution joined to a CSS family at a
  coupling.
- **A computer-assisted existence proof of a DSS profile (L29, L30).** The same space (Fourier–Chebyshev coefficients, a
  weighted ℓ¹ norm), the same type of contraction.
- **Uniform bounds in the mode index (L30, R15).** Bounds for the inverse of the linear operators that are uniform in
  the Fourier index, with the finite block treated numerically and the tail analytically.
- **A count of unstable modes by the argument principle with interval arithmetic (L36),** for shock profiles, and by a
  contour integral without interval arithmetic for the fluid critical solution (#619). Ours (`A_all_modes.md`) counts by
  a determinant of the compact operator K(λ).
- **A single argument for every dimension above a bound (L39),** by hand and for flat Yang–Mills.

### Found in none of the works read

This is a statement about the works above and about the searches, not about the literature. The searches are not
exhaustive: INSPIRE does not index most of the mathematics literature, and the full texts of the papers behind the
snippets were not all read (see the gap statement).

1. **A second regular, discretely self-similar solution of the massless scalar, in any dimension, or a search for one.**
   The finite-D sources call the first solution unique, locally unique, "(probably unique)" or expected to be unique
   (L1, L2, L6, L11, L12); L2 says other DSS scalar solutions may produce other spacetime diagrams, with none given. L1
   asks, for the class with a drifting field (κ ≠ 0), whether there are "an infinity of new solutions, or no new
   solutions at all", and leaves it open.
2. **A ladder of discretely self-similar solutions of a gravitational system with a computed echo period per member,
   or a count of growing modes above two for a DSS solution that is not explicit.** L19 stops at two and conjectures the
   rest; L27 has explicit profiles.
3. **A statement that the growing modes of the excited solutions of the massless scalar increase with the index, or a
   count like 2k − 1.** L24 and L26 have +1 per member for fluids and unstable singularities; L19 has two for the
   second.
4. **A proof that Choptuik's solution has exactly one growing mode,** by any method. The sources read have the numerical
   statements of L1, L2 and L11, and L35's finite codimension.
5. **A computer-assisted existence proof of the echoing solution at a dimension other than 4, or at D = ∞, or for
   every D above a bound.** L29 is D = 4; L30 treats each (d, p) separately; L28 is exterior and D = 4.
6. **A computer-assisted proof of an existence statement that covers infinitely many dimensions with one computation,**
   in any problem. The one argument that covers all odd d ≥ 11 is by hand (L39), the finite checks of L30 are per case,
   and the uniform-in-ε tools are those of R18 and R11.
7. **A proof for the large-D expansion that the 1/D series converges or that its terms are bounded in D.** L12 and L13
   list it as open.
8. **A selection of the echoing solution by the vanishing of a Stokes-type condition at the light cone for the scalar
   field.** L13 expects "instanton corrections"; L24 does it for the fluid at a sonic point.

### References checked

Each record was compared with INSPIRE (`literature?q=arxiv:...`), the arXiv API or Crossref on 2026-12-24; the output is
in `bib_inspire.txt`, `bib_arxiv.txt` and `bib_crossref.txt` on the sprite.

| Work | Checked against | Result |
|---|---|---|
| L1–L4, L5, L6, L7 (both papers), L8, L9, L10, L11, L12, L14, L15, L16, L17 (Garfinkle–Gundlach, Jałmużna et al., Frolov), L19 (both), L20 (Lechner et al.), L23 (Volkov et al.; Choptuik–Chmaj–Bizoń), L24 (Maeda–Harada), L28, L29 | INSPIRE | OK: authors, journal, volume, page, year as in the rows. L4 and L13 have no journal reference. L28 is ARMA 250, 37 (2026). L14 is PRD 114, 124073 (2026). INSPIRE titles L9 "Gravitating scalar stars in the large D limit" against the arXiv "Gravitating Scalars and Critical Collapse in the Large D Limit". L12's INSPIRE title adds "of Einstein-Klein-Gordon". |
| L18, L20 (Bizoń–Wasserman), L21 (Bizoń–Tabor: INSPIRE; the survey: INSPIRE), L22, L25, L32, L34, L36, L37 | Crossref and the arXiv API | OK: Commun. Math. Phys. 215, 45 (2000) (INSPIRE); Nonlinearity 13, 1411 (2000) (Bizoń–Chmaj–Tabor, row L18 text); CQG 19, 3309 (2002); Nonlinearity 20, 2061 (2007); Nonlinearity 29, 2451–2473 (2016); CMP 351, 959 (2017); Nonlinearity 31, 3543 (2018); Ann. Math. 196, 567–778 (2022) (its Crossref title is "On the implosion of a compressible fluid I: Smooth self-similar inviscid profile"; the arXiv title is 1912.10998's); Forum Math. Pi 13, e6 (2025); CNSNS 103, 106014 (2021); M3AS 26, 2451–2469 (2016); CMP 281, 231–249 (2008); JDE 257, 2950–2983 (2014). |
| Bartnik–McKinnon, Straumann–Zhou, Celletti–Chierchia | Crossref | Records OK: PRL 61, 141–144 (1988); PLB 237, 353–356 (1990); J. Math. Phys. 28, 2078–2086 (1987); CMP 118, 119–161 (1988). The papers were not read. |
| L26 (Wang et al., 22 authors), L27, L30, L33 (last two), L35, L38, L41, Bizoń 2611.04861 | arXiv API | Preprints: no journal reference found *(unverified)* beyond the arXiv record. L38's authors on arXiv are Joel Dahne and Jordi-Lluís Figueras. L35: no journal found. |
| Hunter (1977), Pincherle and the CSS family of Bizoń and Wasserman's first paper (PRD 62, 084031 (2000), Crossref) | Crossref (the second) | Hunter *(unverified)*. The PRD 62, 084031 record exists in Crossref and was not opened. |

### Gap statement

- **Not obtained.** Choptuik 1993, Bartnik–McKinnon, Straumann–Zhou, Hunter 1977, Celletti–Chierchia,
  Koike–Hara–Adachi on the relativistic Hunter family. Bland's thesis was read in the #1152 addendum (B1), and not
  opened again here.
- **Read in part.** L28: the four bootstrap sections by statements only. L3, L4, L5, L6, L8: by search. L27: the
  resolvent bounds skimmed. L30, L36, L37, L38: the proofs not read. The papers behind the Bartnik–McKinnon total of 2n
  unstable modes (search snippet) were not read.
- **Not searched.** Full-text search of the mathematics literature that cites Reiterer and Trubowitz or Cicortas and
  Kehle (INSPIRE does not index most of it; Semantic Scholar returned HTTP 429); Choptuik's and Gundlach's talks and the
  thesis literature; computer-assisted proofs in other fields with a large parameter (KAM, renormalization fixed points,
  Feigenbaum for all degrees); the 2+1 and the 4+1 vacuum literature beyond the rows.
- **Rounds.** Round 1: the four groups of the task. Round 2: the families found in the reviews' lists (L22–L24, L27) and
  the citing papers of L28 and L29. Not iterated to dry.

### Discrepancies and proposed text

1. **L13 cites this repository** (a footnote: D ≤ 61, "used the AI Claude") and, for γ → 1/2, a Claude-based result
   that "has not yet been verified by human analysis". Any text on priority for Δ(D) at D ≤ 61 or on γ should be
   checked against that footnote.
2. **L11 states two things that bear on (a):** "only a single such solution exists" in practice, and a continuous family
   in D of the first solution. The first is a statement about what their Newton iteration from the first solution finds,
   not a search for a second.
3. **A sentence "no large-D study of excited solutions is known"** would hold only of the works above for the scalar
   field. It must not cover L24, which has excited CSS branches at D = ∞ for the fluid, or L27, which has a DSS ladder
   (explicit, in a model).
4. **The title of L28's abstract** says "exterior-naked singularities", and the paper says its solutions are different
   from Choptuik's. A sentence in the README or the papers that cites it as "a proof of discrete self-similarity" or "of
   Choptuik's solution" would be wrong; it proves the exterior of a different, small, DSS-on-the-cone family.
5. **`SECOND_SOLUTION.md`'s six solutions disagree with a published statement.** They are in the class (bounded field,
   odd harmonics, *inferred* to be Gundlach's even–odd class, L1) for which L1 says the solution is unique and L11 and
   L12 expect uniqueness. Those are statements from numerics started at the first solution (L11: "in practice"), not
   proofs or searches. The notes and any text should say so, and the *inferred* identification of the two symmetry
   classes should be checked.
6. **No novelty sentence was added.** Items 1–8 of "Found in none" are statements about the works read.

## Addendum (2026-12-24, issue #361, lit3): the earlier work on three certified statements, and three references

**Verdict.** No work read has any of the three statements. For (1), existence of the echoing solution as an exact smooth
spacetime for every real D ≥ 772, the closest work is Reiterer and Trubowitz (CMP 368, 143 (2019); W1): the same
equations, the same kind of proof (a contraction in a weighted ℓ¹ space of Fourier–Chebyshev coefficients, with
certified arithmetic), at D = 4 only. For (2), exactly one growing spherical mode, no work counts the growing modes of
Choptuik's solution at any D. Gundlach lists "prove … codim-1 stability" of the DSS scalar solution as open (talk of
2024; W6). The closest proved counts are of other solutions: Guo, Hadžić, Jang and Schrecker (arXiv:2509.12435; W7)
prove that the Larson–Penston profile, which is continuously self-similar and not explicit, for the isothermal
Euler–Poisson system (Newtonian gravity), has exactly one eigenvalue with non-negative real part, by energy estimates
and interval arithmetic for ODEs. Lanford (computer-assisted, with interval arithmetic: IHES preprint April 1981, Bull.
AMS 1982; W9) proved for the Feigenbaum fixed point of period doubling that the spectrum of its linearization has
exactly one simple eigenvalue outside the unit circle, in an ℓ¹ space of Taylor coefficients: the same kind of statement
as (2), for another problem. Arioli and Koch (2015; W10) count the eigenvalues of a pulse in a
region by an argument principle on an Evans function estimated by computer, and Barker and Zumbrun (2016; W11) do so
with interval arithmetic and Rouché's theorem. None counts by a winding number in a basis of Fourier modes and powers at
once. For (3), the period enclosed, Reiterer and Trubowitz enclose K, half the period, at D = 4 to within 10⁻⁸⁰ (W1). At
D = ∞ the numerical value 1.6439 is in Ecker, Ecker and Grumiller (arXiv:2611.07007; W4), without an enclosure. The
large-D works (Emparan and Herzog, Rozali and Way, Ecker et al., Clark and Pimentel) are formal or numerical, and none
proves a statement at large D or at D = ∞. This entry adds no novelty sentence.

**Question.** What earlier work has the three statements of `proof/A_all.md`, `proof/A_all_modes.md` and
`proof/A_all_spacetime.md`, or the nearest to each? The task's items were: (1) rigorous stability and mode counts for
critical or self-similar solutions; (2) counts of unstable eigenvalues by a winding number or an Evans function with
interval arithmetic; (3) rigorous self-similar collapse at D ≠ 4; (4) large D; (5) three references (Gohberg and Sigal,
Ehlich and Zeller, Trefethen); (6) author sweeps.

**How.**
- **Searches.** 18 web searches on 2026-12-24 (all standard mode), 21 INSPIRE queries (one a cited-by list of
  Reiterer–Trubowitz, 30 records, recid 1094078, and eleven author sweeps), one Semantic Scholar citation list (24
  entries, HTTP 200 this time), arXiv API queries and Crossref lookups. Every web query and the counts are in
  `~/out361lit3/search_log.md` on the sprite; the topics and the empty results are in "Searched and not found" below.
  The shell reached arxiv.org, export.arxiv.org, inspirehep.net, api.crossref.org, mathnet.ru, zbmath.org, chebfun.org,
  par.nsf.gov and some author pages; it did not reach the AMS site (403), Springer (503) or www2.math.uu.se. AGENTS.md
  says the shell reaches no website; as in the entries above, that line is out of date on this machine.
- **Read.** Quotes are verbatim from the text layer or the TeX, with the symbol as extracted. PDFs were read with
  PyMuPDF (text layer), in a throwaway environment outside the repository. Hashes and commands:
  `~/out361lit3/read_log.md` on the sprite (to go into the raw-data repository's folder for this issue).
- **Not obtained.** Ehlich and Zeller's paper itself (Springer returned 503; the zbMATH review was read). Trefethen's
  printed book (the chapter's source file on the book's site was read). Lanford's Bull. AMS paper of 1982 (its 1981 IHES
  preprint and a 1984 survey, both by the same author, were read). Eckmann, Koch and Wittwer 1984, Eckmann and Wittwer
  1985, Koch 2016 (records, abstracts).
- **Text addressed to an AI agent:** none in the sources read.
- **Inferences** are marked *inferred*.

### Closest works

Columns: what was read; what the work has that the three statements also have; what the statements have and the work
lacks; a quotation (at most 25 words) with its place.

| Row | Work | Read | Also in ours | Ours has, it lacks | Quotation (place) |
|---|---|---|---|---|---|
| W1 | **M. Reiterer, E. Trubowitz**, *Choptuik's critical spacetime exists*, CMP 368, 143–186 (2019), arXiv:1203.3766 (R1, L29 above) | TeX of arXiv v1 (`choptuik.tex` in the source archive): the introduction, the statement of the enclosure of K, and the paragraph on perturbations, here; the rest as recorded in R1. The published version was not seen. | (1) The solution exists as an exact analytic spacetime, by a contraction in a weighted ℓ¹ space of Fourier–Chebyshev coefficients, with exact integer arithmetic. (3) The period is enclosed: Θ maps each region of one sign of φ to the next region of the other sign and rescales lengths by e^(−K), and they prove K to within 10⁻⁸⁰ of an 80-digit number (K ≈ 1.72; they compare 2K, i.e. the echoing period, with the numerical 3.445452402(3) of Martín-García and Gundlach). | D ≠ 4: every real D ≥ 772 and D = ∞; the count of growing modes; a bound that holds up to a singular limit. | "We do not study perturbations about the Choptuik spacetime, that are relevant for many of the (conjectured) properties of the solution." (Introduction) |
| W2 | **M. Cadiot, A. D. Ionescu, S. Palasek**, arXiv:2610.06678 (2026) (L30) | As in L30: abstract, introduction, Theorem 1, references. | (1) Exact DSS profiles, real-analytic across the light cone, of a wave equation, by a Newton–Kantorovich argument in Fourier–Chebyshev coefficients with inverse bounds uniform in the Fourier index. Several dimensions come from one computation: all d ≥ 9 for p = 3 follow from d = 9 by dummy variables and finite speed of propagation. | Gravity; a selected solution among several; a dimension range that comes from the large-D scaling and not from adding dummy variables. | "The main analytic ingredients are an exact description of the linear mode operators and uniform bounds for their inverses." (abstract) |
| W3 | **C. Ecker, F. Ecker, D. Grumiller, T. Jechtl**, SciPost Phys. 20, 176 (2026), arXiv:2602.10185 (L11) | As in L11. | (1), (3) The echoing solution and its period, found numerically for continuous D > 3, by Newton's method from both ends. | A proof; an enclosure. | "In practice, only a single such solution exists, so the CSC and its echoing period Δ are uniquely determined." (L11, Constructing critical spacetime crystals) |
| W4 | **C. Ecker, F. Ecker, D. Grumiller**, arXiv:2611.07007 (preprint) (L13) and Phys. Rev. Lett. 136, 191401 (2026), arXiv:2601.14358 (L12) | As in L12 and L13. | (3) Δ → 1.6439 at D = ∞ from numerics to D ≤ 200 (L13). Closed-form fields at each order in 1/D (L12). | A rigorous bound on Δ; convergence of the 1/D series, which L12 lists as open. | "it would be important to understand whether the 1/D series converges and, if so, with which radius of convergence" (L12, Summary and outlook) |
| W5 | **R. Emparan, C. P. Herzog**, Rev. Mod. Phys. 92, 045005 (2020), arXiv:2003.11394; **M. Rozali, B. Way**, JHEP 11, 106 (2018), arXiv:1807.10283 (L9); **R. Emparan, R. Suzuki, K. Tanabe**, JHEP 06, 009 (2013), arXiv:1302.6382; **C. R. Clark, G. L. Pimentel**, JHEP 11, 017 (2025), arXiv:2504.10590 (L10) | Emparan–Herzog: the section "Critical collapse and Choptuik scaling" (about 50 lines of the TeX), in full. Rozali–Way and Clark–Pimentel: as L9 and L10. Emparan–Suzuki–Tanabe: record only. | The large-D scaling as a route to critical collapse; γ → 1/2 at large D from the numerics of Sorkin–Oren and Bland et al. | Any theorem: all four are formal or numerical. | "The behavior with D of the echoing period is less clear" (Emparan–Herzog, Critical collapse and Choptuik scaling) |
| W6 | **C. Gundlach**, *The interplay of mathematics and numerics in understanding naked singularity formation in critical collapse*, talk at the Joint Mathematical Relativity Colloquium, 3 Oct 2024, slides, 18 pp | Text layer; pages 15–18 read, the rest by search for "Reiterer", "codim" and "analytic". | (2) The statement that the mode count is open. Slide 15 lists "Numerical demonstration of codimension-one mode stability" for the DSS solution and "Rei-Tru19 methods could be extended to prove analyticity up to Cauchy horizon and codim-1 mode stability". | A proof of the count. | "DSS spherical scalar: prove naked singularity and and codim-1 stability (in some Sobolev space)" (p. 18, Mathematical, "Things to do"; the repeated "and" is in the slide) |
| W7 | **Y. Guo, M. Hadžić, J. Jang, M. Schrecker**, *Nonlinear stability of the Larson–Penston collapse*, arXiv:2509.12435 (2025, preprint) | TeX (494,584 characters): abstract, the introduction (the paragraphs on mode stability), the statement of Theorem "Mode stability", the outline of its proof and the start of the interval-arithmetic section (lines 370–380, 1747, 2176–2310). The proofs of the energy estimates were not read. | (2) **A proved exact count of growing modes of a self-similar solution that is not explicit,** with a computer: the linearization has exactly one eigenvalue with non-negative real part, λ = 1 (the time shift), shown by a high-order energy method in the low and high frequency regimes and VNODE-LP interval arithmetic for the ODE in the middle range. | Gravity (isothermal Euler–Poisson, not Einstein); DSS (it is CSS); a winding number; Fourier modes. The proof is ODE-based, through Frobenius expansions at the center and the sonic point. | "it has exactly one eigenvalue with non-negative real part given by λ=1" (Theorem, Mode stability) |
| W8 | **R. Donninger**, Bull. Amer. Math. Soc. 61, 659–685 (2024); **O. Costin, R. Donninger, I. Glogić, M. Huang**, CMP 343, 299–310 (2016); **O. Costin, R. Donninger, X. Xia**, Nonlinearity 29, 2451 (2016) (L32) | Records and abstracts (L32), and GHJS's account of them (the introduction of W7, lines 372–378). | Mode stability (the only growing mode is the time shift) proved for explicit self-similar profiles of wave maps and Yang–Mills. | A profile that is not explicit; a computer; DSS. | "if it is a rational function of the self-similar variable" (W7, introduction, on when the technique of these works applies) |
| W9 | **O. E. Lanford III**, *A computer-assisted proof of the Feigenbaum conjectures*, IHES preprint IHES/P/81/17 (April 1981) and Bull. AMS 6, 427–434 (1982); *Computer-assisted proofs in analysis*, Physica A 124, 465–470 (1984); **J.-P. Eckmann, H. Koch, P. Wittwer**, Mem. AMS 47, no. 289 (1984) | The 1981 preprint (13 pp, text layer): §2 (Theorems 1 to 3) and the part of §3 on the norm and on the estimates. The 1984 survey, all six pages. The Bull. AMS paper and the memoir: Crossref records only. The text layers garble Greek letters and operators. | (2) **A proof by computer, with interval arithmetic, that the linearization at a nonlinear fixed point has exactly one expanding eigenvalue** (Theorem 3 of the preprint: hyperbolic with a one-dimensional expanding subspace; the spectrum outside the unit circle is one simple positive eigenvalue δ). This is a count of unstable modes of a critical solution, in a space of Taylor coefficients: even functions of x analytic on {\|x² − 1\| < 2.5}, written 1 − x²h(x²) with h expanded in ((x² − 1)/2.5)ⁿ and the ℓ¹ norm of the coefficients, on which "norms of matrices … are easy to compute in terms of the matrix elements"; the operator is compact. The survey states the sufficient condition (4), a bound on (Γ − e^{iθ})⁻¹(DT(f) − Γ) for all real θ with Γ an approximate operator of known spectrum (rank one, Γe₀ = 4.669 e₀, Γe_n = 0 for n > 0): a Rouché-type condition on the unit circle (*inferred*; the symbols of (4) are garbled in the text layer). | Spacetime; a time-periodic problem; a determinant; a winding number; a bound that holds up to a singular limit. | "the part of the spectrum outside the unit circle consists of a single simple positive eigenvalue δ" (1981 preprint, §2, after Theorem 3) |
| W10 | **G. Arioli, H. Koch**, *Existence and stability of traveling pulse solutions of the FitzHugh–Nagumo equation*, Nonlinear Anal. 113, 51–70 (2015) | The author's PDF (31 pp, text layer): abstract, introduction, §4.2 and §4.3 by search. | (2) A count by the argument principle with computer estimates: for the homoclinic pulse the number of eigenvalues in a region R is found from the Evans function along its boundary. For the periodic pulse the problem is reduced via perturbation theory to estimates on matrices. | A time-periodic background; a determinant of an infinite operator; Einstein's equations. | "we determine the number of eigenvalues in R by estimating the Evans function along the boundary of R and then applying the argument principle" (Introduction, on the homoclinic case) |
| W11 | **B. Barker, K. Zumbrun**, Math. Models Methods Appl. Sci. 26, 2451 (2016), arXiv:1601.00837; **B. Barker**, JDE 257, 2950 (2014) (L36) | The first: abstract, introduction and §2.2 by search (19 pp, text layer of the author's version). The second: abstract (L36). | (2) Counting unstable eigenvalues of a nonlinear wave by the winding number of an Evans function in interval arithmetic: Rouché's theorem gives the winding number of the exact function from that of the computed one when the relative error is below one on the contour. Done for a finite range of shock strengths, with the ends covered by energy estimates and asymptotics. | An infinite basis; a time-periodic problem. | "Provided the relative error in the Evans approximation is strictly less than one everywhere along the contour" (Introduction) |
| W12 | **J. P. Lessard, J. D. Mireles James**, J. Comput. Dyn. 7, 123–158 (2020) | Text layer (36 pp): abstract and introduction (to Problem 2). | (2) Validated Morse indices (counts of unstable eigenvalues) of an infinite-dimensional linear problem in a Chebyshev basis, with truncation bounds. They name the argument principle for the count and say it scales poorly with the dimension of the system. They list earlier validated counts for compact maps (Koch 2016, Mireles James 2017) and for parabolic equilibria. | A nonlinear problem with a time-periodic background; Einstein's equations. | "our method leads to validated counts" (abstract) |
| W13 | **M. Breden, M. Cadiot, A. Zurek**, arXiv:2603.27198 (2026); **M. Cadiot, J.-P. Lessard, J.-C. Nave**, SIAM J. Appl. Dyn. Syst. 23, 1966–2017 (2024), arXiv:2302.12877; **L. van der Aalst, M. Cadiot**, Physica D 493, 135240 (2026), arXiv:2509.16693 | Abstracts. | (2) Existence of a solution and its linear stability (the Morse index or the spectrum's side of the imaginary axis) in one computer-assisted argument, in Gegenbauer or Fourier bases. | The same limits as W12; each treats a stationary or traveling solution. | "This allows for a definitive conclusion regarding the (in)stability of the verified solution" (Breden–Cadiot–Zurek, abstract) |
| W14 | **C. Gundlach**, PRD 55, 695 (1997) (L1); **J. M. Martín-García, C. Gundlach**, PRD 59, 064031 (1999), arXiv:gr-qc/9809059 | L1 as in the #1326 entry. The second: the INSPIRE record only (title "All nonspherical perturbations of the Choptuik space-time decay"). | (2) The count of growing modes of Choptuik's solution, numerically: one. The 1998 paper on the fluid solutions counts by a numerical contour integral (#619, for another system). | A proof. | "I have found exactly one unstable mode of the critical solution." (L1, Perturbations, universality) |
| W15 | **M. Reiterer**, arXiv:1510.05310 (2015) (L35) | As in L35. | (2) A class of time-periodic linear hyperbolic equations with finitely many growing solutions, motivated by Choptuik's spacetime. | The number. | "only finitely many independent growing solutions are left" (L35, Introduction) |
| W16 | **I. Gohberg, E. I. Sigal**, Mat. Sb. 84 (126), 607–629 (1971); Math. USSR-Sb. 13, 603–625 (1971) | The English translation (23 pp, text layer): §2 (definitions, Theorems 2.1 and 2.2) and the start of §6. | The operator Rouché theorem, which `A_all_modes.md` §2 and `A_all_spacetime_review.md` Theorem M use. See "The three references" below. | – | See below. |
| W17 | **M. Gameiro, J.-P. Lessard**, SIAM J. Appl. Dyn. Syst. 16, 687–728 (2017); **R. Castelli, J.-P. Lessard**, SIAM J. Appl. Dyn. Syst. 12, 204–245 (2013), arXiv:1112.4874 | The first: author's PDF (35 pp, text layer), abstract and introduction, and the passages on Floquet exponents by search. The second: abstract. | (2) A time-periodic background, in a weighted Banach space of Fourier coefficients: periodic orbits of the Kuramoto–Sivashinsky PDE by the radii polynomial approach, then the Floquet exponents by an eigenvalue problem solved rigorously. The second solves for the Floquet normal form of a periodic linear ODE, with R and the Fourier coefficients of Q as unknowns, by a fixed point in a space of rapidly decaying coefficients. | A count: the first can prove only that an orbit is unstable (a positive exponent), and the second computes stable and unstable bundles of ODE periodic orbits. A winding number. | "can only prove that some solutions are unstable" (Gameiro–Lessard, Introduction) |

### The three references

**Gohberg and Sigal 1971 (operator Rouché).**
- **Record.** I. C. Gohberg and E. I. Sigal, *An operator generalization of the logarithmic residue theorem and the
  theorem of Rouché*, Matematicheskii Sbornik 84 (126), no. 4, 607–629 (1971); English: Math. USSR-Sbornik 13, no. 4,
  603–625 (1971), DOI 10.1070/SM1971v013n04ABEH003702. Crossref gives "I C Gohberg" and "E I Sigal", Mathnet "Gokhberg".
  Checked against Mathnet (Mi sm3169) and Crossref.
- **Theorem as printed** (Theorem 2.2, English p. 610; the text layer garbles the formulas, so the norm condition is
  read as ‖A⁻¹(λ)S(λ)‖ < 1 for λ ∈ Γ). "Let A(λ) be an operator-valued function which is normal with respect to a simple
  closed rectifiable contour Γ bounding a domain G. If an operator-valued function S(λ) which is finitely meromorphic in
  G and continuous at Γ satisfies the condition [‖A⁻¹(λ)S(λ)‖ < 1 on Γ], then B(λ) = A(λ) + S(λ) is also normal with
  respect to Γ, and M(B(λ); Γ) = M(A(λ); Γ)." Normal with respect to Γ (§2): finitely meromorphic and of Fredholm type
  in G, continuous at Γ, and invertible for all λ in G ∪ Γ except at finitely many points of G, each a normal point.
  M(A; Γ) is the sum of the multiplicities M = N − P (null minus polar multiplicity, §1) over the characteristic values
  and poles in G. For an analytic family P = 0, so it is the number of zeros with multiplicity; for a matrix function
  that is the order of the zeros of its determinant (*inferred* from the definitions).
- **Does our use have the hypotheses?** `A_all_modes.md` §2 takes 1 − K(λ) with K compact and analytic for Re λ > −1: it
  is analytic and of Fredholm type, so normal wrt Γ when invertible on Γ. The theorem is stated with the exact inverse
  and the norm of A⁻¹S. The note's condition is on 1 − X′(1 − K_s), with X′ the bordered inverse of the block and
  K_s = PKP + s(K − PKP). For s = 1 and X′ the exact inverse of 1 − PKP it is ‖A⁻¹(K − PKP)‖ ≤ θ < 1, the hypothesis of
  Theorem 2.2 with A = 1 − PKP and S = −(K − PKP). The note's homotopy argument does not need that: it shows that
  1 − K_s is invertible on Γ for every s, and the count is locally constant in s by Theorem 2.2 applied to neighbors
  (*inferred*; the note does not say so). The weighted ℓ¹ norm in which the column norms are taken is an operator norm
  on that Banach space, as the theorem needs. **The note's "I read secondary statements of it, not the paper"
  (`A_all_spacetime_review.md`, Theorem M) can now say that Theorem 2.2 was read in the English translation.** Theorem M
  uses the same theorem for a perturbation O(e) of K(λ) in operator norm on a fixed contour, which is the form read.
- **Not read:** the proof of Theorem 2.2 beyond its first page (Lemma 6.1 and the factorization theorem it uses).

**Ehlich and Zeller 1964 (a polynomial between Chebyshev points).**
- **Record.** H. Ehlich and K. Zeller, *Schwankung von Polynomen zwischen Gitterpunkten*, Math. Z. 86, 41–44 (1964),
  DOI 10.1007/BF01111276, Zbl 0131.06602. Crossref has Ehlich first, Zeller second; EuDML lists Zeller first. The paper
  was not obtained (Springer: HTTP 503). The statement is from the zbMATH review.
- **Statement as reviewed** (Zbl 0131.06602, case 2): for the zeros of the Chebyshev polynomial T_m,
  x_μ = cos(π(2μ − 1)/2m), and a polynomial P of degree n < m with |P(x_μ)| ≤ 1: "|P(x)| ≤ 1/cos(πn/2m) (x ∈ I)", with
  I = [−1, 1]. The review says the proof substitutes x = cos y, which turns P into a trigonometric polynomial whose
  grid points are equidistant. Case 1 of the paper (equidistant points) is a different bound.
- **Does our use match?** `nk_box.py` uses the nodes cos(π(2k + 1)/2K), k = 0..K − 1, which are the zeros of T_K, with d
  < N. That is case 2: the constant 1/cos(πd/2N) and the hypothesis d < N agree. The note's step to Banach values (apply
  a functional, and for a complex functional take Re(e^{iφ}ℓ∘p), a real polynomial q of the same degree whose values at
  the nodes are at most max |p(x_i)| in size) is right: the maximum of |p| at x* is reached by the real part with the
  phase that makes p(x*) real.
- **Check by computation** (`~/out361lit3/scripts/ez_check.py`, a linear program per evaluation point on 801 points; log
  `ez_check.log`). The largest ratio of sup |p| to the largest |p(x_i)| over real polynomials of degree d at the zeros
  of T_N is below the formula in every case run, and **equal to it for N = 6, d = 3 (1.414214)**, so the constant cannot
  be lowered in general. N = 10, d = 4: 1.211146 against 1.236068. N = 20, d = 15: 1.847759 against 2.613126. The check
  fails when the formula is changed to d − 1 (`--mutate`, N = 10, d = 4: 1.211146 against 1.122326, exit code 1). The
  extreme points cos(kπ/N) give ratios no larger than the zeros in all cases run.
  The check is for the real case only, and for 801 evaluation points, so it is evidence and not a proof.

**Trefethen, *Approximation Theory and Approximation Practice*, Theorem 8.2.**
- **Record.** L. N. Trefethen, SIAM, Philadelphia, 2013; Extended Edition 2019, DOI 10.1137/1.9781611975949 (Crossref).
  The 2013 DOI was not found in Crossref by the number tried.
- **Theorem as printed** in the source file of the chapter (`chap8.m`, the book's site, chebfun.org/ATAP, SHA-256
  42e5252f…; page and edition of the printed copy not seen). **Theorem 8.1** (Chebyshev coefficients of analytic
  functions): "Let a function f analytic in [−1, 1] be analytically continuable to the open Bernstein ellipse E_ρ, where
  it satisfies |f(x)| ≤ M for some M. Then its Chebyshev coefficients satisfy |a₀| ≤ M and |a_k| ≤ 2Mρ^(−k), k ≥ 1."
  **Theorem 8.2** (Convergence for analytic functions): "If f has the properties of Theorem 8.1, then for each n ≥ 0 its
  Chebyshev projections satisfy ‖f − f_n‖ ≤ 2Mρ^(−n)/(ρ − 1) (8.2) and its Chebyshev interpolants satisfy ‖f − p_n‖ ≤
  4Mρ^(−n)/(ρ − 1) (8.3)." The proof cites (4.8), f − f_n = Σ_{k>n} a_k T_k. E_ρ is the ellipse with foci ±1 and the sum
  of its semi-axes equal to ρ (Bernstein ellipse, chapter 8).
- **Our use** (`A_all.md` §7, `nk_box.py`): ε = 2Bϱ^(−d)/(ϱ − 1) for the Chebyshev series cut after degree d. That is
  (8.2) with n = d, M = B, ρ = ϱ, so the constant and the hypotheses agree. Three points: the **coefficient bound is
  Theorem 8.1 and the truncation bound is Theorem 8.2** in this source, so a citation of "Theorem 8.2" is right for ε
  and "Theorem 8.1" is the one for the coefficients; the box [a, b] is mapped to [−1, 1] and the ellipse of the note has
  half axes whose sum is ϱh with h the half width, which is the scaled E_ρ with ρ = ϱ; and the book treats a scalar
  function. For values in a Banach space the note applies a functional of norm 1 to f, which gives a scalar function
  with the same bound on the ellipse and whose Chebyshev coefficients are ℓ of those of f, and then takes the supremum
  over ℓ. That is right and not in the book. B must bound f on the open ellipse and not only on its boundary, which
  holds for an analytic function by the maximum principle. The statement that a different edition numbers the
  coefficient bound 8.2 is made by arXiv:2604.19725 (it cites Theorem 8.2 for |c_k| ≤ 2C/ρ^k); the chapter's source here
  has 8.1. Not resolved, because the printed book was not seen.

### Rigorous self-similar collapse and naked singularities, by dimension and kind of self-similarity (item 3)

Read: abstracts, except where said. "Uniform in D" means one argument or one bound for a range of dimensions that the
statement itself ranges over.

| Work | Equations and D | Self-similarity | Large D, uniform in D | Read |
|---|---|---|---|---|
| Christodoulou, Ann. Math. 140, 607 (1994); 149, 183 (1999) | Spherical Einstein–scalar, D = 4 | Exact, continuous (CSS) | No: D = 4 | Records only |
| Rodnianski, Shlapentokh-Rothman, Geom. Funct. Anal. 28, 755 (2018), arXiv:1705.09674 | Einstein vacuum, local theory, "all spacetime dimensions" | Asymptotically self-similar; exact solutions of Fefferman–Graham type | A local theory in every dimension, not a critical solution and not uniform | Abstract |
| Rodnianski, Shlapentokh-Rothman, Ann. Math. 198, 231 (2023), arXiv:1912.08478 | Einstein vacuum 3 + 1, exterior of a naked singularity | A new self-similarity, not spherical | No | Abstract |
| An, Zhang, Ann. Henri Poincaré 19, 619 (2018), arXiv:1509.07956 | Higher-dimensional vacuum, as R^(3+1) × S², by lifting 4D Einstein–scalar with an exponential potential | CSS (the 4D solutions) | The dimension is fixed by the lift | Abstract |
| Singh, Ann. Henri Poincaré 26, 2355 (2025), arXiv:2210.11325 | Spherical Einstein–scalar, D = 4 | Approximately self-similar, near Christodoulou's | No | Abstract |
| Cicortas, Kehle, ARMA 250, 37 (2026), arXiv:2412.09540 (L28) | Spherical Einstein–scalar, D = 4, exterior | Discretely self-similar on a cone, approximately away from it; small field | No | Read, see L28 |
| Cicortas, Rodnianski, arXiv:2612.15843 | Circular Einstein–scalar, 2 + 1 with Λ < 0 | Not named in the abstract | No | Abstract |
| Guo, Hadžić, Jang, Ann. PDE 9, art. 4 (2023), arXiv:2112.10826 | Einstein–Euler, 3 + 1 | Relativistic Larson–Penston, CSS | No | Abstract |
| Reiterer, Trubowitz (W1) | Spherical Einstein–scalar, D = 4 | Discrete, Choptuik's solution, analytic | No | As W1 |
| Cadiot, Ionescu, Palasek (W2) | Defocusing wave equation, (d, p) = (9, 3), (7, 5), (6, 7) | Discrete | Higher d for p = 3 by dummy variables | As L30 |

Of these only Reiterer–Trubowitz is Choptuik's solution, and none is uniform in D or treats D other than 4 for the
Einstein–scalar system. The one local theory for every dimension (Rodnianski and Shlapentokh-Rothman, 2018) is for the
vacuum equations.

### Known, must be cited

1. **Reiterer and Trubowitz (W1).** Existence of Choptuik's solution at D = 4 by a contraction in a weighted ℓ¹ space,
   and its period (K) enclosed to 10⁻⁸⁰, both computer-assisted. They state that perturbations are not studied.
2. **Guo, Hadžić, Jang, Schrecker (W7).** A proved count of growing modes (exactly one, the time shift) of a
   self-similar profile that is not explicit, with interval arithmetic: the nearest proved count to statement (2).
3. **Lanford (W9), Eckmann, Koch and Wittwer.** A proof by computer that the linearization at a fixed point has exactly
   one unstable eigenvalue, in an infinite coefficient basis (ℓ¹ of Taylor coefficients), with a Rouché-type condition
   on a contour. Koch 2016 (DCDS 36, 7029–7056; its abstract on the author's page: the extension of the renormalization
   operator is hyperbolic at the fixed point "with a single expanding direction", with rigorous bounds on the expanding
   eigenvalue) and Lessard–Mireles James (W12) list later counts for compact operators.
4. **Arioli and Koch (W10), Barker and Zumbrun (W11).** Counts of unstable eigenvalues by the argument principle with an
   Evans function, by computer; and **Gameiro and Lessard (W17)**, Floquet exponents of a periodic orbit in a Fourier
   basis, by which an orbit is proved unstable.
5. **Gohberg and Sigal (W16).** The operator Rouché theorem used by (2) and by Theorem M.
6. **Ecker, Ecker, Grumiller, Jechtl (W3, W4), Rozali and Way, Emparan and Herzog (W5), Clark and Pimentel.** The
   echoing solution at continuous D, its limit at D = ∞ numerically, the large-D expansion, and the statement that the
   dependence of the period on D is less clear.
7. **Gundlach (W6, W14); Martín-García and Gundlach.** The count, numerically (one growing mode); the open problem of a
   proof.
8. **Cadiot, Ionescu and Palasek (W2).** The Reiterer–Trubowitz method reused for exact DSS profiles of a wave equation,
   for several dimensions.
9. **Cicortas and Kehle (L28).** The only proof of DSS naked singularities of Einstein–scalar, in the exterior, not
   Choptuik's.

### Same idea in another problem

- **A count of unstable eigenvalues of the linearization by a bound on an approximate inverse on a contour (W9, W16).**
  Lanford's condition on the unit circle and Theorem 2.2 are the same kind of statement as the `A_all_modes.md` bound on
  the contour Γ: the operator is close to a finite matrix in the weighted ℓ¹ norm, so its count is the matrix's.
- **A proved count by energy estimates plus interval arithmetic for an ODE spectral problem (W7).** Excludes complex
  growing modes by a damping that is strong at large imaginary part, and interval arithmetic in a compact range.
- **A count by the argument principle with an Evans function (W10, W11).** The determinant of a finite matrix there is
  our 4 × 4 block determinant; their space is a space of solutions of an ODE and not a coefficient space.
- **Counts in Chebyshev or Fourier bases (W12, W13).** Validated Morse indices of linear operators, one problem per
  computation.
- **One computation for many dimensions (W2).** All d ≥ 9 follow from d = 9 by dummy variables and finite speed.

### Searched and not found

This is a statement about the works above and about the searches, not about the literature.

1. **A proof that Choptuik's solution has exactly one growing mode, at D = 4 or any D, or a rigorous count of its modes
   after arXiv:1203.3766.** Searched on 2026-12-24 (web, standard): "proof exactly one unstable mode Choptuik critical
   solution discretely self-similar rigorous linear stability computer-assisted"; "Reiterer Trubowitz Choptuik critical
   spacetime unstable modes number of growing modes rigorous follow-up". INSPIRE cited-by of 1203.3766 (30 records) and
   Semantic Scholar (24 entries): titles read. The citing works on collapse are arXiv:2611.07007, 2602.10185,
   2601.14358, 2504.10590, 2412.09540, 2512.16623, 2507.07636 and numerical papers (2509.03584, 2308.03943, 2307.04372
   among them); none counts modes. Semantic Scholar adds arXiv:2603.29544 (the Nirenberg problem, computer-assisted),
   not on collapse. The Gundlach talk (W6) says it is to be done. Reiterer–Trubowitz author sweep on INSPIRE and arXiv
   (a Reiterer; a Trubowitz): nothing on Choptuik after 2019; the later items are on big bang spacetimes
   (arXiv:2005.03395), amplitudes and Lie algebras.
2. **A count of growing modes of a time-periodic (Floquet) or discretely self-similar solution of a nonlinear problem by
   a winding number or an argument principle in an infinite basis.** Searches: "computer-assisted proof exact number of
   unstable eigenvalues winding number determinant Fourier Chebyshev infinite-dimensional validated spectral count";
   "validated numerics Floquet eigenvalue count unstable periodic orbit PDE rigorous Evans function OR argument
   principle Lessard van den Berg Breden"; arXiv API queries on Evans, interval and winding. Found W10–W13, whose
   problems are stationary, traveling or periodic with one variable. Glogić, Hilditch and Wallauch (L27) count for a DSS
   family, with explicit profiles.
3. **A rigorous self-similar solution of the massless scalar in D ≠ 4.** Searches: "self-similar naked singularity
   Einstein scalar field higher dimensions rigorous existence Christodoulou dimension d=5 6 Rodnianski
   Shlapentokh-Rothman Singh An Zhang"; INSPIRE "Einstein-scalar and self-similar" (6 records). Found, by abstract only:
   Christodoulou's CSS family (D = 4), An and Zhang (arXiv:1509.07956, higher-dimensional *vacuum* by lifting 4D CSS
   solutions with an exponential potential), Singh (arXiv:2210.11325, approximately self-similar, D = 4), Singh and
   Zheng (arXiv:2605.16095, stability of the CSS ones), Cicortas and Kehle (D = 4, DSS, exterior), Cicortas and
   Rodnianski (arXiv:2612.15843, 2+1 with a negative Λ, locally naked singularities, no self-similarity named in the
   abstract). None is uniform in D or covers a range of D.
4. **A proof at large D of a critical solution, or of the D → ∞ limit.** Search: "large D limit critical collapse proof
   rigorous Einstein scalar D→∞ limit existence echoing solution Rozali Way Emparan Suzuki Tanabe Ecker Clark Pimentel".
   W5 and W4 are formal or numerical. Emparan–Herzog call the problem a motivation for the scaling.
5. **A rigorous mode count for the Einstein–Euler self-similar solutions or Einstein–Vlasov.** Search: "Einstein-Euler
   self-similar blowup Guo Hadzic Jang stability finite codimension …" and "Einstein-Vlasov self-similar critical
   collapse rigorous mode count …". Guo, Hadžić and Jang prove existence of the relativistic Larson–Penston solution
   (arXiv:2112.10826, Ann. PDE 9 (2023), abstract read) and, with Schrecker, the stability of the Newtonian one (W7).
   For Einstein–Vlasov the search found Gundlach's physics papers on spherical perturbations of static solutions and the
   statement that for massless particles a critical solution would have infinitely many growing modes (snippets only,
   not read). Rendall and Velázquez (Ann. Henri Poincaré 12, 919 (2011), arXiv:1009.2596; 18, 3565 (2017),
   arXiv:1604.06576) prove by shooting the existence of non-smooth self-similar massless Einstein–Vlasov solutions and
   cut them off, and Martín-García and Gundlach (PRD 65, 084026 (2002), gr-qc/0112009) construct the general spherical
   self-similar ones; by their abstracts none counts growing modes.
6. **Who first counted unstable eigenvalues in an infinite basis with a computer.** Search: Lanford, Koch, Lessard (W9,
   W12). The earliest found is Lanford's computer-assisted proof for the Feigenbaum fixed point (IHES preprint of April
   1981, Theorem 3, with interval arithmetic). Earlier counts in other fields were not searched for.
7. **A count by a winding number of an infinite-dimensional determinant in a coefficient basis, in any problem.** Not
   found. The nearest: W10 (argument principle on an Evans function), W16 (the operator theorem), W9 (a Rouché-type
   condition without a determinant).

### References checked

Recorded in [REF_CHECK.md](REF_CHECK.md), the addendum of the same date, with the channel for each.

### Gap statement

- **Not obtained.** Ehlich and Zeller's paper; Trefethen's printed book; Lanford's Bull. AMS version;
  Eckmann–Koch–Wittwer 1984; Eckmann and Wittwer 1985; Koch 2016's text (its abstract was read); the texts of the
  Einstein–Vlasov papers (abstracts were read); Emparan, Suzuki and Tanabe 2013; the proofs of W7's energy estimates and
  the code behind its interval arithmetic.
- **Read in part.** W1 (introduction only here); W5 (Emparan–Herzog's one section); W7 (see its row); W10 (§4.2 and §4.3
  by search); W12 (to Problem 2); W16 (§2 and the start of §6).
- **Found, not read.** Barker, Nguyen, Sandstede, Ventura and Wahl (arXiv:1710.02500, *Computing Evans functions
  numerically via boundary-value problems*, Physica D 367 (2018); the task wrote "Wahl" and the search spelled the fifth
  author "Wayne" in the query only): by its abstract it is a numerical scheme, with a convergence proof for the
  algorithm, and no interval arithmetic or count.
- **Not searched.** Per-author sweeps were run only for Reiterer, Trubowitz, Ecker (both), Grumiller, Jechtl, Hadžić,
  Jang and Schrecker (INSPIRE and the arXiv API; the last three returned nothing on critical collapse in 2025–26 beyond
  W7 and its siblings) and not for Lanford, Koch, Arioli, Barker, Zumbrun, Lessard, Donninger or Gundlach.
- **Rounds.** Round 1: the five groups of the task. Round 2: W7 and W9, which the first round's searches surfaced. Not
  iterated to dry.

### Earlier entries that this one corrects or qualifies

1. **The #1326 entry, "The count of growing modes, by method"** ends with "No proof of the count for a solution that is
   not explicit was found, and none by the argument principle." That holds for a *discretely* self-similar solution. For
   a *continuously* self-similar, non-explicit one W7 has a proof (energy estimates and interval arithmetic), and its
   list of methods (i)–(v) lacks that one. The #361 entry's row "Found in none" 4 ("A proof that Choptuik's solution has
   exactly one growing mode, by any method") still stands.
2. **Counts by computer in a coefficient space predate the #1326 entry's examples** (W9, 1982–84), and the same entry's
   "Same idea in another problem" has none of them.
3. **`proof/A_all_spacetime_review.md`, Theorem M** says "I read secondary statements of it, not the paper": the paper's
   translation was read here (Theorem 2.2).
4. **`proof/A_all.md` §7 and `nk_box.py`** cite "Theorem 8.2" for ε: right for the truncation bound; the coefficient
   bound is Theorem 8.1 in the chapter's source.

## Addendum (2026-12-25, issue #361): additions to "The count of growing modes, by method"

That section and its rows (L-numbers) are above. Its paragraph lacks the two proofs below. This addendum records them
and the older numerical work the count rests on. What was read is stated per row; a source reached only through another
paper is marked so.

| Work | Read | What it contains | What it does not |
|---|---|---|---|
| **Y. Guo, M. Hadžić, J. Jang, M. Schrecker**, *Nonlinear stability of the Larson–Penston collapse*, arXiv:2509.12435 (2025, preprint) | Not reread here. The entry W7 above records the TeX: abstract, the mode-stability paragraphs of the introduction, the statement and outline of the mode-stability theorem and the start of the interval-arithmetic section; the energy-estimate proofs were not read | A proved exact count for a self-similar solution that is not explicit: the linearization has exactly one eigenvalue with non-negative real part, λ = 1, by an energy method in the low and high frequency ranges and VNODE-LP interval arithmetic for the ODE in between | Einstein gravity (isothermal Euler–Poisson); a discretely self-similar solution; a winding number |
| **O. E. Lanford III**, *A computer-assisted proof of the Feigenbaum conjectures*, IHES preprint IHES/P/81/17 (April 1981); Bull. AMS 6, 427–434 (1982) | Not reread here. The entry W9 above records the 1981 preprint's §2 and part of §3 and the 1984 survey; the Bull. AMS paper is a Crossref record only | A proof by computer, with interval arithmetic, that the linearization at a nonlinear fixed point has one simple expanding eigenvalue: the earliest proved count of unstable modes of a critical solution found | Spacetime; a time-periodic problem; a bound that holds up to a singular limit |
| **M. W. Choptuik**, Phys. Rev. Lett. 70, 9 (1993) | Page 1 of the four, as an image (the text layer garbles the symbols); a copy found by search, fetched 2026-12-25. Eqs. (1) to (8) read | Metric (1) with the areal radius r, the proper time of the central observer as time (2), and the equations (3) to (5) for Φ = φ′ and Π = aφ̇/α. Eq. (4), α′/α − a′/a + (1 − a²)/r = 0, is the slicing condition. **Eq. (5), a′/a + (a² − 1)/(2r) − 2πr(Π² + Φ²) = 0, is the Hamiltonian constraint as a first-order equation in r for a**, so a is integrated outward from the center at each time and only the scalar field is evolved. The paper does not call it by that name. Numerical results only; the paper does not count modes | Any count of growing modes or any argument about one; the scalar field is evolved on adaptive finite differences (refs. [4, 7]) |
| **J. M. Bardeen, T. Piran**, Phys. Rep. 96, 205–250 (1983) | Search-result summary of the abstract only (scilit.net); the ADS page did not load. Not read | Einstein's equations for rotating axisymmetric systems in a form for numerical dynamics, with two spatial gauges in topologically spherical coordinates (the radial gauge stressed) and two slicings, maximal and polar | Whether its polar slicing with the areal radius is the one Choptuik (1993) uses: it is not in his reference list (refs. [1] to [9] checked). A mode count |
| **D. S. Goldwirth, T. Piran**, Phys. Rev. D 36, 3575–3581 (1987) | Not read, abstract included (the HUJI record did not load). Described by Clark and Pimentel, arXiv:2612.11898 (read here as the PDF, Sec. 2 and note 7) | "the first published numerical study of this large initial data problem": a Gaussian scalar field with varying amplitude and families suggested by Christodoulou; weak data disperse, strong data form a black hole, no violation of cosmic censorship in the families tried. Their code used Christodoulou's characteristic formulation, data on an outgoing null hypersurface; Choptuik's 1986 thesis found the same division with a Cauchy code, and the two codes were compared (Class. Quantum Grav. 9, 721 (1992)). All of this is Clark and Pimentel's account | Their own text. A mode count; the threshold itself, which Clark and Pimentel say they did not study |
| **C. R. Clark, G. L. Pimentel**, arXiv:2612.11914, 2612.11918, 2612.11898 (2026) | The three are quoted in [SELECTION_PRIOR.md](SELECTION_PRIOR.md) and entry L24 above records what was read; 2612.11898 was also opened here for the passage above | A Stokes jump at the sonic point selects a discrete family of fluid solutions at D = ∞, and each higher branch has one more growing mode; formal and numerical | A proof of the count: they say "a rigorous proof would require an exclusion argument for any new relevant modes" (2612.11918, quoted in the section above) |

So the sources found for the count of growing modes are of two kinds. The proofs (Lanford for a fixed point of a map,
Guo, Hadžić, Jang and Schrecker for a continuously self-similar fluid solution) count in an ODE or Taylor-coefficient
space, with interval arithmetic. The earlier gravitational work (Goldwirth and Piran, Choptuik) is numerical and does
not count modes. None counts the growing modes of a discretely self-similar solution of the Einstein–scalar equations by
a winding number; [A_all_modes.md](../proof/A_all_modes.md) does so at D = ∞, with the status given in
`proof/C_selection.md` 13.0.

## Addendum (2026-12-25, issue #1195): D → 3 in print, and rescaling a field near a special dimension

For [LOW_D_LIMIT.md](LOW_D_LIMIT.md). Two steps of its method and its question, read against the literature: the echo
period Δ as D → 3⁺; the field W = √(D − 3) ω₁ in Reiterer and Trubowitz's variables (n3 = D − 3); the continuation in
ε = √(D − 3). Not read again: what LOW_D_BELOW.md and the #1152 addendum above record as read (Bland's thesis,
Garfinkle, Garfinkle–Gundlach, Pretorius–Choptuik, Jałmużna–Gundlach–Chmaj, Clément–Fabbri) and EEGJ's Sections 6.2
as LOW_D_LIMIT.md §6 records them.

### Verdicts

- **Δ as D → 3⁺.** *The question is in print, and so is a conjecture and a statement that the limit does not exist.*
  EEGJ (arXiv:2602.10185) fit Δ ≈ 3.88 (D − 3)^0.15 to data at D ≈ 3.05, call 0.15 a lower bound, and in Sec. 8.2 say
  "the strict limit D→3 does not exist". EEG's follow-up (arXiv:2611.07007) calls the question open. Bland's thesis has
  one evolution at D 3.02 and a fit that gives Δ(3) = 1.5 ± 0.6. The lowest constructed solution in print is D 3.046
  (EEGJ's data file), the lowest evolution D 3.02 (Bland). Not found in anything read: a value of Δ or γ below D 3.02,
  and a minimum of Δ above D = 3. The table below lists every published Δ and γ at D ≤ 3.1.
- **Step 1, W = √(D − 3) ω₁.** *The licence to rescale fields by powers of D − 3 is in print (EEGJ, Sec. 6), and they
  use it on the Weyl factor.* They set e^ω = a/ε with ε = D − 3 and f ~ ε^β with β free, in the variables of their
  gauge. Not found anywhere: a power ½, the field ω₁ of Reiterer and Trubowitz, a statement that W stays bounded at the
  light cone, or W² as a source in a system regular at ε = 0. That ω₁ is large near D = 3 is not in print either.
  Rescaling the coupling by the vanishing factor is the standard device for a limit at a special dimension: Mann–Ross
  and Grumiller–Jackiw at D → 2, Glavan–Lin at D → 4, Hennigar et al. at D → 3 for Gauss–Bonnet (rows N1–N4). All four
  rescale a coupling and none a matter field. That a rescaled coupling can be moved to a free scalar's normalization is
  a hand argument, not checked against ω₁.
- **Step 2, following a solution in ε = √(D − 3).** *The device is standard, the use is not found.* A coordinate along
  the branch replaces the parameter: Crandall–Rabinowitz (1971, Thm. 1.7, Eq. (1.8); 1977, Thm. 1.11), Keller's
  Method III (read in the #1153 addendum) and Keller's pseudo-arclength continuation (Doedel's slide 22). Bender and
  Orszag, Sec. 7.2, Example 1, rescale a root and expand in ε^(1/3) because integer powers cannot match. No text read
  names "the square root of the parameter as the continuation variable when a field scales with it".

### Closest works

Reads: *full* is the whole text opened; *extraction* is the fetch tool's answer on the page, whose quotes were not
byte-compared (the risk the header of this file names); *text layer* is `pypdf` on the saved PDF (a scan's OCR, with
its errors); *abstract* is the abstract page only.

| Row | Work | Read | Quotation (place) | What it has | What it lacks |
|---|---|---|---|---|---|
| E1 | **C. Ecker, F. Ecker, D. Grumiller, T. Jechtl**, *Critical spacetime crystals in continuous dimensions*, SciPost Phys. 20, 176 (2026), arXiv:2602.10185, INSPIRE 3118614 | arXiv HTML v1, characters 0–200000 of 213010 (extraction), and the data repository at commit f002d0af (full: DeltaList.dat, GammaList.dat, critcoll_data.json) | "at finite D, we are free to rescale our fields by arbitrary powers of D-3" (Sec. 6, first paragraph); "the strict limit D→3 does not exist" (Sec. 8.2, item iii) | Δ at 62 values 3.046 ≤ D ≤ 3.1; Eq. (110) Δ ∝ (D − 3)^α, α ≳ 0.15; the scaling ansatz x ~ ε^δ, e^ω = a/ε (Eq. (111)), f ~ ε^β, Δ ~ ε^(δ−β) (Eq. (115)); the cut at D 3.05 "because in lower dimensions, our algorithm becomes prohibitively costly" (Sec. 8.1) | √ε; ω₁ of Reiterer–Trubowitz (their variables are ω₂, the Weyl factor ω and ψ± with a prefactor √(1/(D−2)), Eq. (29)); a bounded rescaled field; γ below D 3.1 except the text's 0.16 at 3.05; any value below D 3.046 |
| E2 | **C. Ecker, F. Ecker, D. Grumiller**, arXiv:2611.07007v1, INSPIRE 3223940 | whole TeX source (the row of the 2026-11-14 addendum above) | "it would be interesting to revisit the corresponding low-dimensional conjecture, namely ∆ → 0 as D → 3+" (as quoted in LOW_D_LIMIT.md §6; its section not re-read here) | Reiterer–Trubowitz's variables from D = 4 up to D = 200 | any D below 3.5 beyond EEGJ's rows; a rescaled ω₁ |
| E3 | **T. Jechtl**, *High-Performance Computing for Critical Collapse in General Relativity*, Diplomarbeit, TU Wien, 2025-09-15 (supervisor Grumiller, co-supervisor F. Ecker) | text layer, 99 pages, searched for D → 3, "3.0", "D − 3"; Secs. 3 and 4.2.4 read | "Δ(D) was computed across the range D ∈ [3.25, 4.00] in steps of 0.01" (Sec. 4.2.4); "new limits, such as D → 3+ and D → ∞, where the equations of motion simplify" (Introduction) | a C++ port of the Fortran solver; Δ(D) plotted for D ≥ 3.25 with a maximum 3.46676 at D 3.76; "For smaller spacetime dimensions D → 3+ the fields develop increasingly steep gradients near the center" (Sec. 3) | any value below D 3.25; any rescaling |
| E4 | **D. Grumiller**, FWF project PAT1871425, *Gravity in three plus epsilon dimensions*, TU Wien, 2025-10-01 to 2029-09-30 | project page, summary (extraction) | "studying gravity in three plus epsilon dimensions" (summary) | the aim of "a new, Einstein-like theory of gravity" in D = 3 + ε with Newtonian forces and black holes without Λ; ε as a coupling for perturbation theory | any result; the page names no rescaling |
| B1 | **J. Bland, B. Preston, M. Becker, G. Kunstatter, V. Husain**, CQG 22, 5355 (2005), gr-qc/0507088 | ar5iv: abstract, Sec. I footnote 1, Sec. IV, Table I (extraction) | "The equations are however singular at D=3." (Sec. I, footnote 1); "we need to explore the region near D=3 more thoroughly" (Sec. IV) | γ at D = 3.5, 4, 5, 6 (Table I: 0.349 ± 0.003, 0.374 ± 0.002, 0.412 ± 0.004, 0.430 ± 0.003), Δ 3.40, 3.10, 2.98 from D = 4; two fits that bear on D = 3 | any D between 3 and 3.5; why 3.5 is the lowest; a rescaling |
| B2 | **J. B. Bland**, PhD thesis, U. Manitoba (2007) | the #1152 addendum above (B1 there) | "the critical solution ... in three space-time dimensions is, at most, continuously self-similar" (p. 156, as LOW_D_BELOW.md §1.1) | Table 4.4 with D 3.02, 3.05 and 3.1; Δ(3) = 1.5 ± 0.6; γ → about 0.1 | a resolution study; D below 3.02 |
| B3 | **E. W. Hirschmann, A. Wang, Y. Wu**, CQG 21, 1791 (2004), gr-qc/0207121 | abstract (new here; in the #359 ledger it was not read) | "all the analytic, continuously self-similar solutions" (abstract, as the extraction gave it) | the CSS solutions of the 2+1 scalar field | D > 3 |
| B4 | **Z.-H. Xin and X. Zhang**, arXiv:2611.00829; **C. Ecker, F. Ecker, D. Grumiller**, arXiv:2411.09233 | abstracts | "for any spacetime dimension D>3" (2411.09233, abstract) | the NEC-line angle α = 2 arccot(D − 1) for D > 3; interior critical exponents for 4 ≤ D ≤ 9 | D → 3; Δ or γ near it |
| B5 | citing works of E1, E2 and the EEG PRL (INSPIRE, 2026-12-25, `refersto:recid`): **Clark–Pimentel** arXiv:2612.11914, 2612.11918, 2612.11898; **Bridera–Gallo–Mädler** arXiv:2606.13636; **Wu** arXiv:2606.17135, 2610.20705; **Lai–Wen** arXiv:2610.04960 | abstracts (Clark–Pimentel 2612.11898 and 2612.11914, Bridera et al., Wu 2606.17135); titles only (the others) | none: no abstract names D → 3 | large D, n-dimensional affine-null equations (general n), 2+1 and 3+1 semiclassical models (Wu 2606.17135) | D → 3, ω₁, any rescaling of a field by D − 3 |
| B6 | the works of the #1152 addendum above (Pretorius–Choptuik, Garfinkle, Garfinkle–Gundlach, Clément–Fabbri, Jałmużna–Gundlach–Chmaj) and the earlier evolutions (Garfinkle–Cutler–Duncan, Birukou et al., Sorkin–Oren, Taves–Kunstatter, Bland–Kunstatter) | as those entries record; the ranges from `hp/data/gamma_published_compare.csv` | n/a | D = 3 exactly with Λ < 0 (first group); D = 6 (GCD), 4–6 (Birukou), 4–14 (Sorkin–Oren), 4–8 (Taves–Kunstatter), 5 (Bland–Kunstatter) | any D in 3 < D < 4 |
| N1 | **R. B. Mann, S. F. Ross**, *The D → 2 limit of general relativity*, CQG 10, 1405 (1993), gr-qc/9208004 | ar5iv (extraction) | "assuming that the gravitational coupling constant κ_D also vanishes like (1−D/2) in this limit" (text after Eq. (1)) | the coupling rescaled as D → 2, giving a scalar-tensor theory | a rescaled matter field; D → 3 |
| N2 | **D. Grumiller, R. Jackiw**, *Liouville gravity from Einstein gravity*, MIT-CTP-3925, arXiv:0712.3775 | abstract | Liouville gravity arises "in 2+epsilon dimensions as epsilon goes to zero, provided Newton's constant scales with epsilon" (abstract) | the same device, by an author of E1 | D → 3; a matter field |
| N3 | **D. Glavan, C. Lin**, PRL 124, 081301 (2020), arXiv:1905.03601 | abstract | "Gauss-Bonnet term multiplied by a factor 1/(D−4)" (abstract) | the coupling rescaled at D → 4 | D → 3; matter |
| N4 | **R. A. Hennigar, D. Kubizňák, R. B. Mann, C. Pollack**, Phys. Lett. B 808 (2020) 135657, arXiv:2004.12995 | ar5iv: Sec. III (extraction) | (D − 3) α → α, Eq. (32) of Sec. III | the Gauss–Bonnet coupling rescaled at D → 3, a scalar-tensor theory in D = 3 | any matter field rescaled by a power of D − 3 (the extraction found none) |
| C1 | **M. G. Crandall, P. H. Rabinowitz**, J. Funct. Anal. 8, 321–340 (1971); Arch. Rational Mech. Anal. 67, 53–72 (1977) | text layer of both, OCR of scans; the statements of Thm. 1.7 and Thm. 1.11 | F⁻¹(0) ∩ U = {(φ(α), αx₀ + ψ(α)) : \|α\| < a} ∪ {(t, 0)}, Eq. (1.8) (1971) | the branch from a simple eigenvalue and the Hopf branch as smooth (analytic when f is) curves in an amplitude α or s, with the parameter a function of it, not the other way round | a square root of the parameter named as the variable; D → 3 |
| C2 | **H. B. Keller**, *Lectures on Numerical Methods in Bifurcation Problems*, TIFR 79 (1987); **E. J. Doedel**, *Numerical analysis of nonlinear equations*, Kyoto lectures, July 2006 | Keller: read in full (the #1153 addendum, Method III (5.30), §5.27); Doedel: text layer, 50 slides | "This method allows continuation of a branch past folds." (Doedel, slide 22, on Keller's pseudo-arclength continuation) | the branch parametrized by a coordinate along it (slides 18–20: at a regular solution "the solution can locally be parametrized by one of the components of u"); Keller's 1977 chapter is cited, not read | the square-root variable |
| C3 | **C. M. Bender, S. A. Orszag**, *Advanced Mathematical Methods for Scientists and Engineers I* (Springer 1999), Ch. 7 | text layer of the 50-page chapter (a scan; OCR) | "it would not be possible to match powers in an expansion having only integral powers" (Sec. 7.2, Example 1, p. 326) | the rescaling x = δ^(−2/3) y of three roots that run off as the parameter goes to 0, Eqs. (7.2.4)–(7.2.6), and an expansion in δ^(1/3) | a bifurcation context; a branch that is followed numerically |

Opened and set aside: **N. Deppe, L. E. Kidder, M. A. Scheel, S. A. Teukolsky**, arXiv:1802.08682 (3-d evolutions,
D = 4), and **T. W. Baumgarte**, arXiv:1807.10342 (aspherical, D = 4), both text layers of the title pages and
introductions; **M. Hernanz**, a technical report found through alphaxiv (the Choptuik solution and its unstable mode,
D = 4; title page and abstract only; not refereed as far as read); **G. Fodor, P. Forgács, M. Mezei**, PRD 81, 064029
(2010), arXiv:0912.5351 (oscillatons in 1 + D dimensions; abstract only, no D named); **J. G. Russo**, arXiv:2612.06418
(exact 2+1 boson stars with massless complex scalars; abstract only; no D → 3 or critical collapse in the abstract).

### Published Δ and γ at D ≤ 3.1

Written by `hp/published_lowD_table.py` into `hp/data/published_lowD_table.csv` (71 rows; the check against our own
Δ at four D is in the script). What each error is: Bland's ± is a fit error, the range over which the fit's R² stays
within 10⁻⁴ of its maximum (LOW_D_BELOW.md §1.1); EEGJ state no error per row, and 10⁻⁶ is the precision they
quote for their values at the maximum of Δ and at D = 4, applied here to every row. Our own Δ agrees with theirs at
D 3.0475, 3.05, 3.075 and 3.1 to 2.9×10⁻⁹ at most (two codes, so a measure of resolution, not an error bar).

| D | Δ | γ | Source and place | Kind |
|---|---|---|---|---|
| 3 | 1.5 ± 0.6 | about 0.1 | Bland thesis, p. 156 (Fit 9) and Fig. 4.12 | extrapolation of a fit, not a solution |
| 3.02 | 2.083 ± 0.024 | 0.1379 ± 0.0042 | Bland thesis, Table 4.4, p. 149 | evolution, double precision |
| 3.046 to 3.1 | 62 values, 2.454367 to 2.773311; at 3.05, 2.4849271643 | none stated | EEGJ, `DeltaList.dat` | critical solution, spectral method |
| 3.05 | 2.526 ± 0.025 (Bland); 2.48 (EEGJ's text) | 0.1628 ± 0.0008 (Bland); 0.16 (EEGJ's text) | Bland Table 4.4; EEGJ Secs. 8.2–8.3 | evolution; two digits |
| 3.1 | 2.783 ± 0.015 (Bland); 2.7733107046 (EEGJ) | 0.1989 ± 0.0014 (Bland); 0.2005723277 (EEGJ, `GammaList.dat`, its first row) | as above | the two γ differ by 1.2 of Bland's error |

Lowest D of other published values: 3.5 (Bland et al. 2005, γ), 4 (Birukou et al., Sorkin–Oren, Taves–Kunstatter,
Reiterer–Trubowitz and the 2025 review), 6 (Garfinkle–Cutler–Duncan). Our own Δ below D 3.1 (LOW_D_LIMIT.md) is not
published.

### Must be cited

- **EEGJ (E1)** for the question, the data at D ≥ 3.046, Eq. (110), the scaling ansatz, and the statement that fields
  may be rescaled by powers of D − 3 (Sec. 6). **EEG (E2)** for Reiterer–Trubowitz's variables at large D and the open
  question.
- **Bland et al. 2005 (B1)** for "The equations are however singular at D=3" (D = 3.5 the lowest); **Bland's thesis
  (B2)** for the D 3.02 point and Δ(3) = 1.5 ± 0.6.
- **Mann–Ross (N1), Grumiller–Jackiw (N2), Glavan–Lin (N3), Hennigar et al. (N4)** where W = √(D − 3) ω₁ is explained
  as the rescaling of a coupling at a special dimension.
- **Crandall–Rabinowitz (C1), Keller (C2), Bender–Orszag (C3)** where the step in ε = √(D − 3) is named.

### Same idea in another problem

- **D → 2.** Newton's constant scales with D − 2 (N1, N2). **D → 4 and D → 3 with Gauss–Bonnet.** The coupling
  carries 1/(D − 4) or 1/(D − 3) (N3, N4).
- **Large D.** Time is rescaled by √D (Rozali–Way, Eqs. (2.8a)–(2.8c)) and gradients near a double cone are O(√D)
  (Emparan–Suzuki, Eq. (2.6)), both recorded in the entries above: a square root of the dimension, in the other limit.
- **Bifurcation.** The Hopf branch has amplitude s with the parameter a smooth function of s (C1), so s ~ √(μ − μ₀)
  when μ is even in s (a standard property, not in the text read). The pitchfork and fold are the same step.

### Searched and not found

Date 2026-12-25; channels WebSearch (standard and extended), WebFetch on arXiv abs and HTML pages, ar5iv, INSPIRE's
REST interface through WebFetch (records and `refersto:recid:` cited-by lists), `git clone` of EEGJ's data repository
(read as data, nothing run) and a sparse clone of the raw-data repository.

| # | Search words (abridged) | Found |
|---|---|---|
| 1 | critical collapse massless scalar 3 < D < 4 echo period D → 3 | E1, E2, Sorkin–Oren, Bland et al.; no other D < 4 work |
| 2 | non-integer dimension collapse, "between three and four dimensions", γ → 0, D → 3 (extended) | E1 again; no new work |
| 3 | Bland, Kunstatter, Husain follow-up near D = 3 | B1 and its citers; no 2020s evolution |
| 4 | Einstein gravity 3 + ε, ε expansion, Newton constant D − 3, rescaled scalar | N4, N2, the FWF project (E4); 2 + ε asymptotic safety reviews (not read) |
| 5 | D → 3 limit of general relativity, rescaled coupling (extended) | N1, N3, N4; none with a matter field |
| 6 | Tangherlini limit D → 3, logarithmic potential | nothing that takes the limit (the large-D papers use n = D − 3 as the parameter) |
| 7 | boson stars D → 3, 2+1 scalar solitons, Λ = 0 | 2+1 work with Λ < 0, Russo (abstract); no limit from D > 3 |
| 8 | Reiterer–Trubowitz variables near D = 3, ω₁, Fuchsian | E1; nothing else |
| 9 | square root of the parameter as the continuation variable; fold; Keller, Doedel, Kuznetsov | C2, Wikipedia, AUTO lectures; no statement of the device |
| 10 | Crandall–Rabinowitz amplitude, ε = √μ; Seydel turning point transformation; Bender–Orszag fractional powers | C1; Seydel's table of contents (Secs. 2.4–2.5, 5.5.3); C3 |
| 11 | author sweeps: Ecker, Ecker, Grumiller, Jechtl; Bland, Kunstatter; Mann, Hennigar, Kubizňák | E3 (Jechtl's thesis) and the FWF project; nothing new on D → 3 |
| 12 | INSPIRE cited-by of E1, E2 and the EEG PRL (arXiv:2601.14358) | seven records each (B5); none treats D → 3 |

- **Not obtained.** Kuznetsov, *Elements of Applied Bifurcation Theory* (the one PDF found is a scan whose pages are
  images; no section is cited); Cliffe–Spence–Tavener, Acta Numerica 2000 (the link redirects); Keller's 1977 chapter
  (359–384 in Rabinowitz (ed.), *Applications of Bifurcation Theory*; its page numbers are from a bibliographic record);
  Seydel's book (contents only); the full text of E1 past character 200000 of 213010; Lai–Wen 2610.04960 and
  Clark–Pimentel 2612.11918 beyond their titles.
- **Authors swept** (the owed sweeps of the sections above, for the authors of the closest three works): Ecker,
  Ecker, Grumiller, Jechtl; Bland, Kunstatter; Mann, Hennigar, Kubizňák. One web search each and the INSPIRE cited-by
  lists of E1, E2 and the EEG PRL; not Google Scholar and not the authors' own publication lists.
- **Not dry.** Two of the three author sweeps are one query. An INSPIRE author search is not available from the shell.

### Discrepancies and proposed text

- **LOW_D_LIMIT.md §6** says of EEGJ and EEG: "Neither paper has W = √n3 ω₁. Other work was not searched for it." EEGJ,
  Sec. 6, does say fields may be rescaled by powers of D − 3, and applies D − 3 to the Weyl factor; §6 should say so.
  The searches above found no other work with W.
- **`hp/data/published_delta.csv`** lists EEGJ's values from D 3.15 up. Their file holds 62 values at D ≤ 3.1 (3.046 to
  3.1), listed in `hp/data/published_lowD_table.csv`.

## Addendum (2026-12-24, #1326): who solves which constraint, for forms S and A

Read through WebFetch (a small model quoting the page), characters 0 to 100000 of each of the longer three; the rest
of them is unread. The question: which parts of form S are in the published solves.

| work | how the metric function is found | constraint violation | dimension |
|---|---|---|---|
| Gundlach, PRL 75, 3214 (1995), gr-qc/9507054 | "not considered as independent, but reconstructed at each step from the other fields by solving equation" (12), a periodic ODE | "conserved by the four 'evolution equations' above"; no growth rate | 4 |
| Gundlach, PRD 55, 695 (1997), gr-qc/9604019, Sec. II C | "The field a is not evolved in ζ, but reconstructed at each step from the constraint (19)"; no reason given | "propagated by the evolution equations"; no growth rate | 4 |
| Martín-García and Gundlach, PRD 68, 024011 (2003), gr-qc/0304070, Secs. III.A, IV | Eq. (16) is an x-equation for a⁻², Eq. (17) the τ-equation; "again linear in a⁻²"; the text read does not say which is used in the numerics | absent | 4 |
| Ecker, Ecker, Grumiller and Jechtl, SciPost Phys. 20, 176 (2026), arXiv:2602.10185v1, Secs. 3.3, 4.1 | Eq. (32e), ∂_τω = [(f−x)ψ₊² − (f+x)ψ₋²]/(2x) + (D−3)(e^ω−1), "at each integration step in x, Eq. (32e) is solved for" the modes of ω (e^ω = a²); the solution formula is Eqs. (62), (63) | absent | 3.05 to 5.5, equation for every D |

Not found in the parts read: xE_x = −(n−1)a²E for a momentum residual when a is integrated in x, H_τ = (n−1)a²H for a
Hamiltonian residual when a is slaved, the size 1/(n−1) of the slaving's inverse, and any argument from them on which
constraint to impose at which D. So imposing the momentum constraint at each x is prior work, for every D since Ecker et
al.; the statements on error growth are not in these texts as far as read.

**Second pass the same day: the rest of the texts, and three claims.** The remaining characters of all four papers above
were read (Ecker et al. to the end, with Appendices A and B). Nothing on the growth of a violation was found in them.
Two papers of the Vienna authors must be kept apart:

| paper | method | reach |
|---|---|---|
| Ecker, Ecker, Grumiller, Jechtl, arXiv:2602.10185 | "closely follows" the earlier shooting codes; the constraint is solved for the metric at each x, because "it can be solved exactly" there; horizon series in x − 1 to order 2, or 3 from D 4.8; "the closest converged result", then quadratic extrapolation, steps of about 0.01 in D | 3.05 to 5.5 |
| Ecker, Ecker, Grumiller, arXiv:2611.07007 | the Reiterer–Trubowitz system, all fields at once on a Fourier × Chebyshev grid; the Ω₅ equations are not solved; no horizon series; steps of 1/2 in D by linear extrapolation | 4 to 200 |

**Their code** (github.com/EckerChristian/CriticalSpacetimeCrystal at f002d0af, read, not run).
`code/delta/inner/fieldsfromy.f` gets ia2 = 1/a² at every x from a linear periodic equation in τ, "Calculate ia2 from
its constraint: ia2,tau + coeff1 ia2 + coeff2 = 0", with coeff2 = D − 3 and coeff1 = −(D − 3) − (a quadratic in the two
scalar fields). That is the momentum constraint in the form our form S solves. `derivs.f` steps only the two scalar
fields and f (our c) in x, so the Hamiltonian constraint is not integrated. The README calls the code a modified version
of Martín-García and Gundlach's of 2003 (gr-qc/0304070), generalized to every D. The 2003 original was not seen.

| claim | closest prior work read | verdict |
|---|---|---|
| form A: a momentum violation grows like x^−(n−1) | Bondi, van der Burg and Metzner (1962) and Sachs (1962), as told by Winicour, arXiv:0810.1903 Sec. 4.2.1 and arXiv:1105.3493 Eqs. (3.4)–(3.6): with the main equations solved, the Bianchi identity leaves (r² G_A^r)_,r = 0 and (r² G_u^r)_,r = 0 | **the same kind of identity.** On form A's equations ours is x^(n−1) c E = constant in x (checked symbolically; with x^(n−2) it fails). Its use to explain why a critical-collapse solver fails at large D was not found |
| form S: H_τ = (n−1)a²H, so H = 0 by periodicity | Martín-García and Gundlach (2003), Appendix A 2.d, on another metric function in another gauge: its constraint "is homogeneous … so that C cannot be periodic" | the argument is known; its use for the Hamiltonian residual was not found |
| the 1/(n−1) size, hence form S at large D | none | not found |
| a Möbius variable for the horizon series | Lee, Smirnov and Smirnov, arXiv:1709.07525: Möbius transformations of the variable for series near singular points of Feynman integrals | a standard tool; its use at a self-similar horizon was not found |
| a horizon series of very high order | Buckmaster, Cao-Labora and Gómez-Serrano, arXiv:2208.09445 (10000 coefficients at a sonic point); Bizoń, Glogić and Wasserman, arXiv:2602.00345 | known for fluids and Yang–Mills; in critical collapse the orders read are 0 to 3 |
| a jump to a far D from a rescaled solution | both Vienna papers step from D to the next D | not found; the large-D scaling behind it is Rozali and Way's and Ecker et al.'s |

Olabarrieta, Ventrella, Choptuik and Unruh, arXiv:0708.0513, a time evolution, use the momentum constraint "to provide a
replacement for the Hamiltonian constraint in certain strong field instances", where their solver fails. Three web
searches for a paper that compares the two constraints at large D returned none. "Not found" means in these texts and
searches, not that none exists.

## Addendum (2026-12-25, #1326): solutions without an echo

What earlier papers contain on continuously self-similar scalar solutions that are smooth at the center and at the light
cone, and how each was read, is the table in [NEW_MATH.md](NEW_MATH.md), section "Prior work on solutions without an
echo" (Christodoulou 1994, not read; Brady 1994; Zhao 2015; Brady, Choptuik, Gundlach and Neilsen 2002; Harada and Maeda
2003; Clark and Pimentel 2026; Carr and Coley 1998; Sandine 2023; Merle, Raphaël, Rodnianski and Szeftel 2022; Guo,
Hadžić and Jang 2021). The citation lists are in the addendum of 2026-12-26, issue #1326.

## Addendum (2026-12-25, #1326): the curve flow at D = ∞

The link between the D = ∞ equations and curves that move by their curvature in the Minkowski plane, with the papers
read and what each contains, is in [NEW_MATH.md](NEW_MATH.md), section "At D = ∞ the problem is a moving curve"
(Halldórsson, arXiv:1212.0276, Sections 1, 9 and 11 read; Rozali and Way, arXiv:1807.10283, read; Vogiatzi and Zhou,
arXiv:2611.30208, introduction read: entire spacelike curves with bounded slopes, no gravity).

## Addendum (2026-12-25): the comparison sentences of the two rewritten papers

What was read is in the rows named. "Not found" means in these texts, not that none exists.

`paper/math/main.tex`, introduction: "In none of them did we find an existence proof for a range of dimensions or for
the limit, a proved count of modes for the echoing scalar solution, or a second echoing solution."

| Work cited there | Row, and how much was read | Existence for a range of D or the limit | Proved mode count | Second echoing solution |
|---|---|---|---|---|
| Reiterer, Trubowitz, 1203.3766 | R1, W1: arXiv v1 TeX, the proof by its statements | no, D = 4 only | no, the text says it does not study perturbations | no |
| Cadiot, Ionescu, Palasek, 2610.06678 | L30, W2: abstract, introduction, Theorem 1 | for a wave equation at three pairs (d, p), not for gravity | not in the parts read | not in the parts read |
| Ecker, Ecker, Grumiller, 2601.14358 | §1, W4: full text | formal expansion in 1/(D − 1) | no | no |
| Ecker, Ecker, Grumiller, 2611.07007 | L13, W4 | numerical, D ≤ 200, and a fit | no | no |
| Emparan, Herzog, 2003.11394 | W5: the section on critical collapse | no, they call the problem a motivation | no | no |
| Emparan, Suzuki, Tanabe, 1302.6382 | §2: Secs. 1 to 3 | black holes, not collapse | no | no |
| Rozali, Way, 1807.10283 | L9: whole TeX | formal, scalar stars | no | no |
| Clark, Pimentel, 2504.10590 and 2612.11914 | L10, L24: whole TeX; Secs. 1 to 4 and two appendices | formal and numerical, continuous self-similarity | no | no, their families are not echoing |

`paper/physics/main.tex`, Section II D: no earlier report of a second echoing solution of the scalar field in the papers
cited there. The closest are Bizoń, Chmaj and Schmidt (row L19, vacuum in five dimensions; read in part) and Clark and
Pimentel (row L24, fluids). Section III C: neither the comparison of the two constraint violations at large D nor a jump
to a distant D from a rescaled solution was found; the table of the addendum "who solves which constraint, for forms S
and A" has the works read.

## Addendum (2026-12-26, issue #1326): citation lists

Forward citations of the works named in the issue, from INSPIRE (API, `refersto:recid:N`), Semantic Scholar and the
arXiv API, then a title and abstract filter and a scan of the TeX of every candidate. Code: `solver/lit/`
(`cites_fetch.py`, `cites_filter.py`, `tex_fetch.py`, `inspire_search.py`, `curve_search.py`, `bib_check.py`,
`quote_check.py`). Lists, ledgers and the read status are CSV files in the raw-data repository, folder
`I1326-citations-sprite2`. No sentence here says a result is new. "Not found"
means in these texts and lists.

**Channels.** INSPIRE and arXiv worked. Semantic Scholar answered 11 of 14 citation requests and 1 of 14 search requests
(the others HTTP 429). OpenAlex refused every list request: its free daily budget for this network was spent
(reset 07:18 UTC the next day), so its counts were not obtained. No sign-in or payment was used. The requests carried no
name, project or e-mail address (user agent `client`).

### Verdict, one row per statement

| Statement | Closest prior statement, as read | Contains | Does not contain | Wording must change? |
|---|---|---|---|---|
| S1: DSS solutions 1 to 50 and more at D = ∞, 1 to 11 to finite D | Bizoń, Chmaj, Schmidt, PRL 97, 131101, gr-qc/0608102 (abstract and conclusion): "tempting to conjecture that the critical DSS solution is a ground state of a countable family of DSS solutions with increasing number of unstable modes". Same conjecture in the 2007 and 2025 reviews (L3, L4) | A second DSS solution of 5D vacuum gravity with two unstable modes | Any second DSS solution of the scalar field, a list, a period per member, finite D | No. Physics ("no earlier report ... in the papers cited here") stands: no citing paper scanned reports one |
| S2: solution n has 2n − 1 growing modes | Count +1 per member: Clark, Pimentel, arXiv:2612.11918, Summary (fluid, D = ∞, CSS); Bizoń, arXiv:2611.04861 abstract (Yang–Mills, "infinitely many ... with an increasing number of unstable modes"); the 2025 review, from Bizoń–Wasserman (CSS_n has n growing modes). **Step 2:** Baldauf, Sun, arXiv:1808.03936, the theorem "An Abresch–Langer curve Γ_{m,n} has F-index 2n − 5" (Euclidean curve shortening, closed shrinkers, proved) | Counts that grow with the index, one proved at step 2 for another flow | A count for a DSS solution of the scalar field above two, by any method | Physics, on the counts: the CP count is +1 per branch, ours +2 |
| S3: for every real D ≥ 200 a DSS solution exists near Choptuik's (computer-assisted) | Reiterer, Trubowitz, arXiv:1203.3766, "Main result" (Introduction, unnumbered): real analytic (φ, ζ, Q) on M, D = 4, "We do not study perturbations". Cadiot, Ionescu, Palasek, arXiv:2610.06678, Theorem 1: (d, p) = (9,3), (7,5), (6,7), wave equation, all d ≥ 9 for p = 3 by dummy variables | Existence at D = 4; a proof for every dimension above a bound in another equation | Gravity at another D; a range of D; D = ∞ | No. Math stands: no title or abstract of the 30 INSPIRE and 24 Semantic Scholar citers of 1203.3766 states such a result |
| S4: for every real D > 3 infinitely many smooth CSS solutions (proof) | **Bizoń, Wasserman, CQG 19, 3309 (2002), gr-qc/0201046, Theorem 1:** for 0 ≤ α < 1/2 and every n ≥ 0 an analytic solution with n oscillations, by shooting, in the SU(2) sigma model coupled to gravity, D = 4. They write "As far as we know, this is the only case where the existence of a self-similar solution, which was numerically found as the critical solution in gravitational collapse, has been established rigorously." Dai, Duyckaerts, arXiv:2004.08802 (abstract): a countable family of regular self-similar solutions for N ≥ 3, supercritical p (and p ≤ 1 + 4/(N−3) if N ≥ 4), no gravity | Infinitely many analytic CSS solutions with gravity at D = 4; every N ≥ 3 for a wave equation | The massless scalar; any D other than 4; real D | **Yes**: echofree, "Related existence proofs" (see below) |
| S5: D = ∞ is a heat equation along a moving curve; a mode is a test field's mode shifted by 2 | Rozali, Way, arXiv:1807.10283, Eqs. (2.8) (subequations `eq:largedflat`): "the scalar field equation resembles a heat equation with spatial and temporal coordinates swapped". Halldórsson, arXiv:1212.0276, Thm 9.1: curves that dilate and boost | The heat-equation remark. The classification of curves that move by their curvature in R^{1,1} | Any link of the two; a curve that repeats at a discrete scale; a linear stability, eigenvalue or index of a flow in R^{1,1}; the shift by 2 | No. Math cites both |

**S4, what the closest works do.** Frolov (CQG 16, 1999, gr-qc/9806112; read: abstract, Secs. 3 and 4, conclusion)
writes the n-dimensional "one-parameter family of self-similar scalar field solutions", with φ a function of z = −v/u
only (Eq. (soln:metric), no ln t drift), matched to flat space on v = 0, so it has no regular center and is not the
class of echofree. Soda, Hirata (PLB 387, 1996, gr-qc/9605023) is the same κ = 0 class (row K2 of the 2026-12-02
addendum). Neither asks smoothness at a light cone. Zhao's family (NEW_MATH.md) stays the nearest for the class of
echofree.

**S5, the curve side.** Halldórsson's Euclidean classification (arXiv:1007.1617) and Au (arXiv:math/0102088, saddle
point property) were seen in search results only. Baldauf and Sun give the F-index as the Morse index minus n + 2, for
the operator L = Δ + |A|² − ½⟨x, ∇·⟩ + ½, and say (Introduction) that their Jacobi operator has the same number of
negative eigenvalues as the Epstein–Weinstein linear stability operator. Epstein–Weinstein (CPAM 1987) and
Abresch–Langer (JDG 1986) were not obtained (no free copy found).

### What changed in our texts

- paper/echofree, "Related existence proofs": Bizoń and Wasserman, and Dai and Duyckaerts, are cited.
- paper/physics, on the counts of growing modes: the fluid's branches gain one mode each, ours two, and the text says
  so.
- NEW_MATH.md, "Prior work on solutions without an echo", has both works. NEAR_SECOND.md section 5 has Liebling's second
  statement, that for κ ≳ 0.1 "it is the DSS which has multiple unstable modes".
- Unchanged, since no text found contradicts them: paper/math on existence proofs for a range of dimensions and on the
  curve in motion, and paper/physics on earlier reports of a second echoing solution.

### Counts (INSPIRE `refersto:recid:N`, 2026-12-26)

| Work | INSPIRE | Sem. Scholar | Work | INSPIRE | Sem. Scholar |
|---|---|---|---|---|---|
| Rozali–Way 1807.10283 | 14 | 2 | Gundlach 1997 | 151 | |
| Reiterer–Trubowitz 1203.3766 | 30 | 24 | Gundlach 1995 PRL | 124 | |
| Ecker–Ecker–Grumiller 2601.14358 | 7 | 4 | Christodoulou 1994 | 306 | |
| EEGJ 2602.10185 | 7 | 3 | Brady 1995 | 86 | |
| Clark–Pimentel 2504.10590 | 9 | 3 | Guo–Hadžić–Jang 2112.10826 | 18 | |
| Clark–Pimentel 2612.11914, .11918, .11898 | 0, 0, 0 | | Bizoń–Wasserman 2002 | 15 | 15 |
| Bizoń 2000 CMP | 30 | 62 | Bizoń–Wasserman 2000 | 18 | |
| Bizoń–Chmaj–Tabor | not in INSPIRE | 55 | Bizoń–Maison–Wasserman | not in INSPIRE | 58 |
| BCS 2005 / 2006 | 71 / 14 | | Liebling gr-qc/9805043 | 12 | |
| Halldórsson 1212.0276 | not in INSPIRE | 11 | Baldauf–Sun 1808.03936 | not in INSPIRE | 6 |
| Glogić–Hilditch–Wallauch | 1 | | Frolov 1999 / Soda–Hirata | 38 / 25 | |

Merged: 782 distinct citing works; 222 name self-similarity and one of the second word group (title and abstract).
OpenAlex counts (Halldórsson 24, Rozali–Way 15, from single-record calls) were not reproduced as lists.

### Search ledger

| Date | Channel | Query | Count |
|---|---|---|---|
| 2026-12-26 | INSPIRE | 26 citation lists (above); keyword searches on abstracts, 11 queries (`inspire_search.py`) | 3, 0, 5, 5, 21, 2, 7, 7, 0, 4, 1 |
| 2026-12-26 | arXiv API | 14 queries on curve shortening, Minkowski plane, Abresch–Langer, rotating soliton, index, large D (`curve_search.py`) | 1, 4, 0, 5, 4, 0, 1, 0, 0, 0, 2, 0, 0, 1 |
| 2026-12-26 | WebSearch (standard) | 4: Abresch–Langer stability; Minkowski flow stability; critical collapse and curve flow; DSS and curve shortening | none links the two subjects |
| 2026-12-26 | e-prints, arxiv.org | 419 candidates, word list scan; 2 without TeX; 1 refused (HTTP 403) | 206 of the 222 kept scanned |

### Read, and not read

- **Read (part):** gr-qc/0201046 (abstract, introduction, Thm 1); gr-qc/9806112 (Secs. 3, 4, conclusion); gr-qc/9805043
  (abstract, introduction, discussion); 1808.03936 (introduction, all theorem statements); 2004.08802, 0905.3834,
  2211.13699 (abstract, theorem); 1203.3766 (abstract, Main result); 2610.22475, 2612.21206, 2007.13764 (hits).
- **Scanned for the word list only:** the other 400 e-prints. Hits were read for about 30 of them, those on the gravity
  side. The list of kept works with the status of each is `kept_read_status.csv`.
- **Not obtained:** Epstein–Weinstein 1987, Abresch–Langer 1986, Christodoulou 1994, Roberts 1989, the Dias–Santos–Way
  companion of 2610.22475 ("in preparation"), Soda–Hirata (PDF only: abstract), the 16 kept works without TeX.
- **Text addressed to an AI agent:** none seen.
- **References checked** (`bib_check.py`, arXiv API and INSPIRE; Crossref for those not in INSPIRE): gr-qc/0201046 CQG
  19 (2002); gr-qc/0006034 PRD 62, 084031; gr-qc/9806112 CQG 16 (1999); gr-qc/9605023 PLB 387 (1996); 0905.3834
  Nonlinearity 23, 225; gr-qc/9805043 PRD 58, 084015; Baldauf, Sun, Commun. Anal. Geom. 31, 595 (2023); Au, Commun.
  Anal. Geom. 18, 1 (2010); Glogić, Maliborski, Schörkhuber, Nonlinearity 33, 2143 (2020); Bizoń, arXiv:2611.04861 =
  Acta Phys. Polon. B 57, 1 (2026); 2007.13764 = PRD 103, 044016 (2021). *(unverified)* journals: 2004.08802, 1007.1617,
  1510.05310.

## Formulas for the rates of echo-free solutions

Addendum of 2026-12-26, issue #1326. The four statements are those of NO_ECHO_FORMULA.md, NO_ECHO_LARGE_D.md,
NEW_MATH.md and paper/echofree: (1) at D = ∞ the drift rates obey 4/t² + t²/2 − 3/2 = 2j + β₁t + β₃t³ + …, to every
order with no even power of t; (2) the same at every D > 3 with g₁(q)/r + g₃(q)/r³ + …, the g polynomials in q; (3)
infinitely many such solutions, r_j² grows by 2 a step, the profile is close to a special function away from the cone;
(4) the limit equation is that of self-similar curves in the Minkowski plane (Halldórsson). No sentence here says a
result is new. "Not found" means in the texts of the table below. Every query was about the mathematics. Text was
taken from arXiv e-prints and PDFs, NUMDAM, DLMF and APS abstract pages, then searched locally.

### Verdicts

| Claim | Verdict | Closest source read | What is missing there |
|---|---|---|---|
| 1. Odd powers of t only, to every order, at D = ∞ | **Not found** for these equations. A parity rule of the same kind is known for linear eigenvalue problems | Voros 1983 (Secs. 4, 8); Noreen–Olaussen 1209.6242; Liang–Müller-Kirsten quant-ph/0407235; DLMF 28.8.1, 30.9.1 | A nonlinear ODE, smoothness at a light cone, a drift rate. No theorem there covers our equation (see below) |
| 2. Every D > 3, g_k(q) polynomials of degree k | **Not found** | none | any expansion of a count or rate in a second parameter whose coefficients are polynomials |
| 3. Infinitely many; steps of 2; profile near a special function | **Known in part**, in other equations; **not found** for the massless scalar field with gravity | Bizoń 2000; Bizoń–Wasserman 2002; Bizoń–Maison–Wasserman 2007; Bizoń et al. 2010; Dai–Duyckaerts; Clark–Pimentel | the scalar field; a step of 2; a law past the leading term |
| 4. Self-similar curves in the Minkowski plane | **Known in part**: the classification is Halldórsson's. The link to gravity and the smooth members are **not found** | Halldórsson, Thm 1.1 and Sec. 9 (TeX read); Gao–Li–Mao 2105.09482 (intro) | which curves are analytic at the cone time, a discrete family, a growth law |

**Curve flow, question a.** Halldórsson (arXiv:1212.0276, Crelle 704, 2015) lists self-similar space-like curves by
phase portrait. Sec. 1: "the flow is neither purely shortening nor lengthening". His Theorem 9.1 (Sec. 9; the number
is the one our notes use) is the 7 + 18 types of hyperbolic rotation with contraction or expansion. He sorts the
trajectories of the (k, l) system into types by their ends. In its proof: "each of these trajectories crosses the line
k = −l, which corresponds to X crossing the ξ-axis", and for β > 1 also the η-axis. No statement says which curves are
analytic across the cone time. Secs. 6 and 10 say a curve "comes out of this cone ... at t = −1/2" and that the flow
there is not unique ("This non-uniqueness of the flow should not be too surprising"). No discrete family and no growth
law of any parameter occurs in the paper. The other papers found that cite it (Gao, Li, Mao 2105.09482 Sec. 1; Nunes
da Silva, Salinas Reyes 2608.27093 intro; Nunes da Silva, Tenenblat 2101.07916 intro, by search) restate his
classification and treat other flows or surfaces. Semantic Scholar (HTTP 429) and OpenAlex (budget spent) gave no full
citation list.

**Parity, question c.** For −ħ²ψ'' + Vψ = Eψ the Dunham rule ∮S'dz = Nπ has only even orders of the WKB series: "All
odd terms beyond n = 1 in the series for S can be written as the derivative of a function which is single-valued
around the integration contour" (Noreen–Olaussen, Sec. "WKB and Dunham formulas", citing Dunham 1932 and
Bender–Olaussen–Wang 1977). Voros (Sec. 4) notes that ψ is built from an even function of ħ, and (Sec. 8, below Eq.
8.48) that the even-n terms of one expansion cancel "as required by the parity of the expansion". Liang and
Müller-Kirsten write "the entire expansion is invariant under the interchanges q → −q, h² → −h²" and "a property of a
very large class of eigenvalue problems". The tables show it: DLMF 28.8.1 (Mathieu) has the coefficient of h⁻ᵏ a
polynomial in s = 2m + 1 of parity (−1)ᵏ, the terms −2h² and 2sh included, and 30.9.1 (prolate spheroidal) has the
coefficient of γ⁻ᵏ of parity (−1)ᵏ in q (β₀ to β₅ checked). All are linear second-order problems. Our δ′ = Mδ is
linear, but M is built from two solutions of a nonlinear first-order equation, so **no theorem found gives our missing
even powers at once**. The proof in NO_ECHO_FORMULA.md (symmetry (y, ε) → (−y, −ε) of Eq. (3)) is its own, and the
sources show the same mechanism, not the same theorem. I did not derive a map from our rule to Dunham's.

### Sources

| Source | Read | Contains | Does not contain |
|---|---|---|---|
| Bizoń, CMP 215, 45 (2000), math-ph/9910026 | Thm 1, Sec. 3 and its large n remark | countable family of wave maps, n zeros; Eq. (28) E_n/E_(n+1) → e^(2π/√7) | a law past the limit; odd or even powers |
| Bizoń, Acta Phys. Pol. B 33, 1893 (2002), math-ph/0206004 | Secs. 3–4, the limit section | Yang–Mills, a_n; limit potential solved by a Legendre function, Eq. (39); eigenvalues from Γ by Stirling, Eq. (44) | all orders |
| Bizoń 2611.04861 (2026) | abstract, Secs. 1–2 | profiles u_n, n zeros; shared eigenvalue λ = 5 explained | a law for the rates of the family |
| Bizoń, Wasserman, PRD 62, 084031 (2000), gr-qc/0006034; CQG 19, 3309 (2002), gr-qc/0201046 | abstracts, scaling remark, Thm 1 | gravity, D = 4, SU(2) sigma model, countable CSS family, b_n | a counting law for b_n, a series |
| Bizoń, Maison, Wasserman, Nonlinearity 20, 2061 (2007), math/0702156 | Sec. 5 | Eqs. (45), (46): c_(n+1)/c_n → e^(2π/((p−1)ω)), (b_(n+1) − b_∞)/(b_∞ − b_n) → e^(−(p−5)π/(2(p−1)ω)), table to n = 15 | next order |
| Bizoń, Breitenlohner, Maison, Wasserman, Nonlinearity 23, 225 (2010), 0905.3834 | Secs. 3–4 | Eq. (42), c_n = (((n+1)τ/2 − (θ₀ + θ₁))/(A₀T))³ for n ≫ 1 by matching the phases of an elliptic-type oscillation; the n + 1 and a constant offset | a further term, parity |
| Bizoń, Chmaj, Tabor, Nonlinearity 17, 2187 (2004), math-ph/0311019; Biernat, Bizoń, CMP 338, 1443 (2015), 1409.8214; Donninger, CPAM 64, 1029 (2011), 1003.0707 (abstract) | searched for large n laws | families by dimension, stability of the ground state f₀ | any law (none found) |
| Dai, Duyckaerts, 2004.08802 | abstract, Remark 1.6 | countable family, every N ≥ 3; u_n → u_∞ for large n | rate law |
| Choi, Huang, 2403.16641 | intro | says a series of authors, among them Budd–Qi 1989, Lepin 1990 and Troy 1987, proved countably many radial solutions for p_S < p < p_JL | the originals' laws |
| Sandine, CMP 405 (2024), 2310.18870 | Secs. 1–2 | Hunter family, ρ_k meets y⁻² k + 1 times; sonic points | an asymptotic law, a count formula past k |
| Breitenlohner, Maison, CMP 171, 685 (1995), gr-qc/9405014 | abstract, Sec. 1 | the limit of the Bartnik–McKinnon family (b_n → b_∞) is extremal Reissner–Nordström | a law of b_n |
| Nguyen, Wang, Zhang, 2503.02263 | intro | Keller–Segel, infinitely many profiles, large n limit, cites Naito–Senba for the n → ∞ description | all orders |
| Clark, Pimentel, 2504.10590, 2612.11914, 2612.11918 | abstracts, introductions, grep | D = ∞ fluid: discrete family by vanishing Stokes jump, "one additional" mode each, Hunter hierarchy | scalar; a formula for the list; parity |
| Hirschmann, Eardley, PRD 51, 4198 (1995), gr-qc/9412066 | Secs. II–IV in part | complex scalar CSS, φ = (−t)^(iω) f, a single ω = 1.9154446; "a unique solution (or perhaps a discrete set of solutions)"; real case ω = 0 only the flat FLRW | a list of ω, a count |
| Brady, PRD 51, 4168 (1995), gr-qc/9409035 | Secs. 2, App. C | real scalar CSS, every κ; "continuous infinity of solutions with a regular origin" and a one-parameter family of continuations past the null hypersurface (z = 1/2) | which members are smooth, a list |
| Wu, 2610.20705 (2026) | abstract, intro | quantum growth at large D, CSS and DSS | any rate list |
| Voros, Ann. IHP A 39, 211 (1983), NUMDAM | Secs. 4, 8 by search | even in ħ; parity of the expansion | nonlinear problems |
| Noreen, Olaussen, PRL 111, 040402 (2013), 1209.6242; Liang, Müller-Kirsten, quant-ph/0407235 *(journal unverified)* | Secs. 2–3; Sec. 3 | Dunham rule and parity statements quoted above | our equation |
| DLMF 28.8, 30.9 (dlmf.nist.gov) | the formulas | Mathieu and spheroidal eigenvalue series | an all-order theorem |
| Bender, Olaussen, Wang, PRD 16, 1740 (1977); Dunham, Phys. Rev. 41, 713 (1932) | APS abstract pages only | WKB to all orders, x^N to 12th order, a weak conjecture on the terms; Dunham's formula | the text: *not obtained* (paywall) |

**Not obtained.** Christodoulou 1994 and Roberts 1989 (JSTOR, Springer; no free copy); Breitenlohner, Forgács, Maison,
CMP 163, 141 (1994) (Project Euclid answered with a bot challenge; no copy); Bartnik–McKinnon 1988; Troy 1987; Lepin
1990; Budd–Qi 1989; Herrero–Velázquez (no free copy found); Hunter 1977, Larson 1969, Penston 1969; Guderley 1942,
Lazarus 1981 and Lazarus–Richtmyer LA-6823 (a web search found only numerical exponents and approximations, no
expansion); Naito–Senba 2012; Epstein–Weinstein 1987. A reading of the closed forms of these is open.

**Search ledger (2026-12-26).** 9 web searches in standard mode (Halldórsson citers; Bender–Olaussen–Wang; Bizoń's
families; Breitenlohner–Forgács–Maison; Budd–Qi; Herrero–Velázquez; Voros; Guderley; "n-th solution asymptotics") and
19 arXiv API queries (authors and titles of the families, large D and echoing, the Minkowski plane and curve flow).
The Guderley exponent came up only as numbers. No paper found states a law of the rates of a self-similar family past
its leading term. The curve-flow queries gave three papers besides Halldórsson (2105.09482, 2109.02191, 2101.07916),
and 2608.27093 came from its subject. None treats smoothness at the cone time. The BOW and Dunham pages were read
through a page summarizer, so their abstracts are paraphrased here.

### What our papers may say, and whom they must cite

- **Claim 1.** Say that the expansion's parity was found and proved here for these equations, that the same pattern of
  parity in a large parameter is known for linear eigenvalue problems (Dunham; Voros; DLMF 28.8 and 30.9), and that no
  result that covers our nonlinear problem was found. Cite Voros, Noreen–Olaussen, DLMF. Do not call it a consequence
  of Dunham.
- **Claim 2.** Say nothing about earlier work; none was found. The polynomial form in q is derived in our notes.
- **Claim 3.** Infinitely many smooth solutions are known for wave maps (Bizoń), with gravity at D = 4 for the sigma
  model (Bizoń–Wasserman), for wave equations (Bizoń et al.; Dai–Duyckaerts) and for D = ∞ fluids (Clark–Pimentel).
  Leading laws for the parameters (a geometric ratio, or a linear law of the cube root with an offset) are in Bizoń
  2000 and Bizoń et al. 2007 and 2010. No source gives a law to all orders or a step of 2. Closeness of large-n
  profiles to a limit solution is in Dai–Duyckaerts Remark 1.6 and Bizoń 2002; a closed-form limit is in Bizoń 2002
  (Legendre).
- **Claim 4.** Cite Halldórsson for the list of curves. Write "mean curvature flow of curves in the Minkowski plane",
  not "curve shortening": he says the flow is "neither purely shortening nor lengthening". The statements that the
  members are the curves that expand and boost, that they are the ones analytic at the cone time, and that they form a
  discrete family are ours, and he does not say them.
- **Real scalar with gravity.** Brady (continuous family, all κ) and Hirschmann–Eardley (one complex solution, no
  list) are the nearest. Neither lists drift rates or counts them.

## Addendum (2026-12-27): what the recent papers name as open

Twelve papers of September 2025 to December 2026, from arXiv searches on critical collapse, discrete self-similarity,
naked singularities and large D; the sections named are what was read. This says which questions others ask, not what
is new here.

| Question | Who asks it, where | What we have |
|---|---|---|
| Does Δ → 0 as D → 3⁺? | EEGJ, arXiv:2602.10185, Sec. 8.2, conjecture 4; EEG, arXiv:2611.07007, outlook ("substantially higher spectral resolution") | Δ falls to 1.917 near D 3.00115, then rises to 2.966 at D 3.0000055853 ([LOW_D_LIMIT.md](LOW_D_LIMIT.md)); the limit is not known |
| Does γ → 0 as D → 3⁺, and how fast? | EEGJ, Sec. 8.2, conjecture 5; their lowest D is 3.05 | γ down to D 3.0000097 in `solver/rt/data/rt_modes.csv`; it is lowest, 0.0681, near D 3.0000111 and rises below ([GAMMA.md](../GAMMA.md) 1.4) |
| Does γ → 1/2 at large D? | EEGJ, conjecture 2; EEG: "has not yet been verified by human analysis" | γ to D 32,000 ([GAMMA.md](../GAMMA.md)); the growing mode at D = ∞ is certified |
| Δ∞ and the other large-D numbers "from first principles" | EEG, outlook: "an outstanding analytical challenge"; they expect corrections e^(−1/ε) | Δ∞ certified to 8.7×10⁻¹⁹; no closed form found ([README](../README.md#closed-forms-tested-and-excluded)) |
| The solution between the past light cone and the Cauchy horizon, and its smoothness there | EEG, outlook (D = 4: C¹, not C²); EEGJ, Sec. 8.3 ("straightforward numerically"; asks about every D and simplifications at large and small D − 3) | solutions 1 to 11 between D 3.075 and 150: the field goes like y^(1+ε), 1 + ε = (D − 2)/2 divided by 1 − x with x ≤ 0.011 ([CAUCHY_HORIZON.md](CAUCHY_HORIZON.md)); D = 4 agrees with Martín-García and Gundlach 2003, Eq. (63) |
| Solutions whose scalar field also grows by a constant per echo (winding) | EEGJ, Sec. 8.3 | none branches off the echo-free solutions r₁ to r₄ in the cases searched, D 4.5 to ∞ ([WINDING_MODES.md](WINDING_MODES.md)); none branches off echoing solutions 1 to 10 at D = ∞, nor off solution 1 at D = 4, 70, 100, 200, 1114 and 10,000 |
| Is the critical solution the threshold, as a theorem? | Gundlach, Hilditch, Martín-García, arXiv:2507.07636, Sec. VII; Cicortas, Rodnianski, arXiv:2612.15843, Fig. 7: a codimension-1 threshold as a conjectural picture, 2 + 1 dimensions with Λ < 0 | the count of growing spherical modes ([MODE_COUNT.md](MODE_COUNT.md)); linear only |
| One critical solution or several without spherical symmetry (vacuum) | Baumgarte, Gundlach, Hilditch, arXiv:2606.27431: "no evidence for a unique critical solution" | nothing |

- **Nearest to our data:** the first four. The fifth starts from states that are stored here, since a solve ends at the
  past light cone and the exterior is an evolution from it.
- **Several solutions of the scalar field in one D** are not asked about in these papers' outlooks.
- Also read for their outlooks: Pretorius, arXiv:2612.21206; Dias, Gundlach, Santos, Way, arXiv:2610.22475; Wu,
  arXiv:2610.20705 and arXiv:2606.17135; Bambague et al., arXiv:2610.01964; Redondo-Yuste, Aurrekoetxea,
  arXiv:2607.27343; Clark, Pimentel, arXiv:2612.11898. Not read in full: arXiv:2612.15843.

## Addendum (2026-12-28, issue #1326): the period law

The question: what is in print on six statements behind [EVEN_SPACING.md](EVEN_SPACING.md) sections 4 and 7 and
[LIMIT_CURVE_SECOND.md](LIMIT_CURVE_SECOND.md). Ours: the periods of echoing solutions 3 to 11 step by about
15.3 (D − 2)^(−3/2) at D 7 to 9, and Δ√n tends to one curve F(k/n) with its least 17.58 near k/n = 0.24. No sentence
here says a result is new, and "the works read do not have it" names the works. Stored sections are cited, not
searched again: the addenda of 2026-12-24 (issues #1326 and #361), 2026-12-26 (citation lists; formulas for the
rates) and 2026-12-27, [SELECTION_PRIOR.md](SELECTION_PRIOR.md), [ECHO_ANALOGUES.md](ECHO_ANALOGUES.md). Locators of
the form "Sec. 4.5.1" for Lechner's thesis are inferred from the order of its `\include` lines (the preface is
unnumbered), so chapter 4 is its "Self-similar solutions" chapter.

### Verdict, one row per statement

| # | Statement | Closest work, as read | What it has | What it does not have | Must be cited? |
|---|---|---|---|---|---|
| 1 | A numbered list of echoing solutions of one matter model at one D, with periods | Bizoń, Chmaj, Schmidt, PRL 97, 131101 (2006), gr-qc/0608102 | Introduction: "tempting to conjecture ... a countable family of DSS solutions with increasing number of unstable modes"; Numerics: a second DSS solution, Δ₂ ≈ 0.395, two unstable modes (5D vacuum, triaxial Bianchi IX) | the scalar field; a third member; a list of periods; any D but 5 | yes (already in the papers) |
| 1 | same, in another problem | Aichelburg, Bizoń, Tabor, CQG 23, S299 (2006), gr-qc/0512136, "The model"; Glogić, Hilditch, Wallauch, arXiv:2512.16623 (L27) | a countable list CSS_n numbered by nodes, n unstable modes (sigma model with gravity, D = 4); a countable DSS list in every dimension with periods 2π/n (S¹ wave map, proved, not re-read here) | an echo in the sigma-model list (one DSS solution only: Lechner's thesis, Sec. 4.4.7); the scalar field with gravity; periods that grow | yes, as "same idea in another problem" |
| 1 | the scalar field at large D | Ecker, Ecker, Grumiller, PRL 136, 191401 (2026), arXiv:2601.14358, Intro and "Properties of leading order solution" | "an infinite family of DSS solutions" at leading order: "any periodic function β(τ) with any echoing period Δ solves our equations"; Summary: expects "DSS solutions are unique at finite D" | a numbered list; periods fixed one by one; an excited solution | yes, as the contrast: their family is a continuum, ours a list |
| 2 | Periods growing by a fixed step per number, or without bound near a static or CSS solution | Lechner, Thornburg, Husa, Aichelburg, PRD 65, 081501 (2002), gr-qc/0112008; Lechner's thesis, gr-qc/0507009, Sec. 4.5.1 | Δ = 2T + T_turn, T = −(1/λ) ln A₀ + const, A₀ ∼ η − η_c, so Δ = −(2/λ) ln(η − η_c) + const; it lingers at the two CSS fixed points ±φ_CSS (one unstable mode, λ ≈ 5.14); a fit within 7% of 2/λ | a number k; any step per number; a static solution that is not CSS; large D | yes, for any text on why a period grows near a self-similar solution |
| 2 | evenly spaced after a power | Bizoń, Breitenlohner, Maison, Wasserman, Nonlinearity 23, 225 (2010), arXiv:0905.3834, Sec. 4 | c_n^(1/3) linear in n + 1, from an amplitude condition and a phase condition that each member adds a fixed phase to | periods; echoing; D | yes, as the nearest "two conditions, phase grows by a fixed amount per member" |
| 3 | A law joining k with D (period × √(D − 2) against k/(D − 2)) | none | Rozali, Way, JHEP 11 (2018) 106, Sec. 2.2: time rescaled τ = √D t, equations free of D, Eq. (2.8); Emparan, Herzog, RMP 92, 045005, Sec. X.C: "The behavior with D of the echoing period is less clear"; Ecker, Ecker, Grumiller arXiv:2611.07007, Sec. 4: Δ of solution 1 to D = 200, Δ ≈ 1.6439 + 10.37/D | any excited solution at large D; any function of k/n | Rozali–Way and the two Ecker papers: yes, as the large-D setting; no source for the curve |
| 4 | A condition on exponentially small disturbances that picks a countable list | Kruskal, Segur, Stud. Appl. Math. 85, 129 (1991); Combescot et al. PRL 56, 2036 (1986), Phys. Rev. A 37, 1270 (1988); Chapman, Eur. J. Appl. Math. 10, 513 (1999) | selection by the vanishing of an exponentially small term at a singularity of the complex continuation (finger, needle crystal) | self-similar collapse; curve flows; a center pole and a light-cone pole | yes: Kruskal–Segur and the two finger papers (see below) |
| 4 | two poles that lie on each other when a small parameter is 0 | Trinh, Chapman, Nonlinearity 28, 1229 (2015), arXiv:1403.7182, Secs. 1, 5, 7 | two singularities that coalesce, late terms "exponential-over-power" in place of factorial-over-power; the Saffman–Taylor late terms stay factorial-over-power | a quantization condition; a center and a cone; collapse | yes, as the nearest for the two-pole step |
| 5 | Growing modes of the n-th member | see the table of counts below | +1 per member (one wave map family, sigma-model CSS, Yang–Mills, fluid at D = ∞), n + 1 negative eigenvalues of the cubic wave equation; two for the second DSS solution of 5D vacuum | +2 per member, or 2n − 1, for any list | yes, each as the count of its model |
| 6 | The center's exact curve | Halldórsson, J. reine angew. Math. 704 (2015), 209–243, arXiv:1212.0276, Sec. 11 | sin y = e^(−t) sin x, t > 0, "in some sense the Minkowski analogue of the Euclidean Grim Reaper wave"; "comes out of the triangle wave at t = 0" | a link to gravity; an echo | yes; LADDER_LAW.md quotes it correctly except that the curve is **not** self-similar (below) |

### Statement 1 and 2: what the sigma-model papers have

**Lechner, Thornburg, Husa, Aichelburg** (PRD 65, 081501; TeX read whole; no numbered sections). In the self-gravitating
SU(2) σ-model a single DSS solution exists for η ≥ η_c ≈ 0.17, and its period Δ rises sharply as η falls (Fig. 1).
The paragraph that begins "When the DSS evolution is close to one of the CSS fixed points" gives the law: the unstable
mode of the CSS solution grows from A₀ to a fixed size in T = −(1/λ) ln A₀ + const; this happens twice per cycle;
so Δ = 2T + T_turn, and with A₀ ∼ η − η_c and a constant T_turn, Δ = −(2/λ) ln(η − η_c) + const. A fit on η from 0.1726
to 0.195 has a maximum error of 0.3% and a slope within about 7% of 2/λ for λ ≈ 5.14. What the period lingers at: the
CSS first excitation and its negative, joined to the DSS cycle in "a heteroclinic loop bifurcation", conjectured.
The Introduction states that a countable family of CSS solutions exists, indexed by nodes, and that the one-node
member has one unstable mode.

**Lechner's thesis** (gr-qc/0507009; the TeX read in Sec. 4.5.1, in the DSS construction and stability sections of
chapter 4 and in the chapter 5 summary). The same argument with more steps: Δ = 2T + 2T_rem, the amplitude Ã₀ at the
moment the stable modes have shrunk to ε, T = −(1/λ₁) ln Ã₀ + (1/λ₁) ln(ε/‖y‖), and Δ(η) = −(2/λ₁) ln(η − η_C) + const.
The fit gives a = 0.36278, so λ₁ = 5.51298 against the computed 5.14282 (7%). A footnote says "This argument was pointed
out by C. Gundlach ... on the basis that a second unstable mode of the CSS solution appears at the bifurcation". For a
homoclinic loop the thesis cites Strogatz (textbook, not read) for a period of order ln(η − η_C). Sec. 4.4.7: the DSS
solution has one unstable mode for η ≥ 0.18, and the Discussion chapter gives λ ≈ 9.0. The thesis has one DSS solution
and no list of them.

**Aichelburg, Bizoń, Tabor** (CQG 23, S299; TeX read whole; sections unnumbered). "The model": CSS_n, n = 0, 1, …
exist for 0 ≤ η < 0.5; "the 'ground state' CSS₀ is stable while the excitations CSS_n have exactly n unstable modes"
(cited to Bizoń; Bizoń and Wasserman). "Numerical results", Fig. 3: Δ = a ln|η − η_c| + const with η_c = 0.1701 and
a = −0.389 = −2/λ_CSS. Table 1 and the next display: parameters p_n converge with
(p_n − p*)/(p_{n+1} − p*) ≈ exp(Δ/2γ_DSS), a Shil'nikov picture, "Interpretation". The evenly spaced quantity here is
ln(p_n − p*), by one period of the DSS solution per member, and it is a property of data near one solution, not of
a list of solutions.

**Against our law.** The EVEN_SPACING.md section 2 test (a), "2 ln F / rate" with a saddle passage, has the form of
Lechner's T. The derivation there is the usual one for a saddle. The step 15.3 (D − 2)^(−3/2), the dependence on a
discrete k and on D, and the lingering at a static scale-invariant solution (Wyman IIa) are not in these texts.
Frolov (PRD 61, 084006, gr-qc/9908046; abstract only) gets Δ = √2 π from the growing
perturbation of the Roberts CSS solution at D = 4, which is again the period of one solution.

**Bizoń, Breitenlohner, Maison, Wasserman** (Nonlinearity 23, 225; Secs. 4 and 5 read). Sec. 4 matches a solution
started at x = 0 with one started at x = ∞: "two conditions matching amplitudes and phases", c_n^(1/3) A₀ = b_n^(2/3) A₁
and a sum of t-intervals; the result for n ≫ 1 is c_n = (((n + 1)τ/2 − (θ₀ + θ₁))/(A₀ T))³. So the n-th member adds a
fixed phase τ/2 at each end, and c_n^(1/3) is linear in n. The earlier entry (2026-12-26) gives this as Eq. (42), and
the equation number was not rechecked. Sec. 5: "L_n has exactly n + 1 negative eigenvalues". The equation is a cubic
wave equation, the solutions are CSS, and the parameter is a shooting parameter, not a period. The condition
is a Sturm-type phase count of an ODE, with no exponentially small term.

### Statement 3: the large-D works

**Rozali, Way** (arXiv:1807.10283, TeX read: Introduction, Secs. 2.2, 2.3 and the Conclusions). Sec. 2.2: "we move to
the time coordinate τ = √D t", leading equations Eq. (2.8) free of D, "the scalar field equation resembles a heat
equation with spatial and temporal coordinates swapped". Sec. 2.3: the exact solution φ₀ = tanh⁻¹(ε e^(−ω²r²/2)
sin(ωτ − τ₀)), γ = 1/2, and "Our solutions, however, do not exhibit self symmetry of any sort". Conclusions: "The metric
we have chosen cannot have the continuous or discrete self-similarity exhibited by the finite D critical solution".
So the √D of √(D − 2) in Δ√n is their time scaling, and no echo or period is in the paper.

**Emparan, Herzog** (arXiv:2003.11394, RMP 92, 045005; Sec. X.C "Critical collapse and Choptuik scaling", which the
entry of 2026-10-21 marks as unread, read now). It gives γ ≈ (1/2)(1 − 1/D) from the numerics of Sorkin–Oren and
Bland et al. and writes: "The behavior with D of the echoing period is less clear, since this quantity is in general
hard to extract numerically". It describes Rozali–Way's solution as "not self-similar, and it is not a collapse".

**Ecker, Ecker, Grumiller** (arXiv:2601.14358 and 2611.07007; TeX searched for the word list, the passages named read):
the leading-order family above; in 2611.07007 Δ against D to 200, the fit Δ ≈ 1.6439 + 10.37/D, a footnote that credits
this repository for solutions to D = 61, and no excited solution (the entries of 2026-12-26 and 2026-12-27 record the
rest). **Ecker, Ecker, Grumiller, Jechtl** (SciPost Phys. 20, 176): the conjecture Δ → 0, which 2611.07007 (abstract,
Sec. 4) says its data are "incompatible with". **Emparan, Suzuki, Tanabe**: a 2026-12 INSPIRE query for their
critical-collapse papers returned only arXiv:1802.08191 (non-uniform black strings), none on collapse. **Bland et al.**
(CQG 22, 5355) and **Sorkin, Oren** (PRD 71, 124005): γ(D) and Δ(D) up to D ≈ 14, from the stored entries. **Clark,
Pimentel** (arXiv:2504.10590): CSS at D = ∞ only. The works read do not have a law that joins the number of an echoing
solution with D, or any excited echoing solution at large D.

### Statement 4: which works are the method, and the two poles

For the two conditions of EVEN_SPACING.md section 7 (size: a principal value is zero; phase: half turns about two poles
add to 2πk) the sources, with what was read:

| Work | Read | What it gives the two conditions | Must be cited? |
|---|---|---|---|
| Kruskal, Segur 1991 | stored entries (DINF_ANALYTIC, PROOF.md 3); not reread | selection by an exponentially small term that must vanish at a singularity of the continuation | yes |
| Combescot et al. 1986 (PRL 56, 2036), 1988 (PRA 37, 1270); Hong, Langer 1986 | records only | the same for the Saffman–Taylor finger | yes (both PRL papers), as in SELECTION_PRIOR.md 4 |
| Saffman, Taylor 1958 | record only | the finger | yes, as the problem |
| Chapman, King, Adams 1998; Chapman 1999 (Eur. J. Appl. Math. 10, 513) | abstract of the 1999 paper (page of the author's group and the journal listing) | surface tension selects a discrete set of fingers; exponentially small terms switched on across Stokes lines | yes |
| Berry 1989 (Proc. R. Soc. A 422, 7) | abstract through search results; record by Crossref | a Stokes line is crossed smoothly, with the error function form: the "half turn above a pole" of EVEN_SPACING.md section 7 has this form | yes, for the half turn |
| Trinh, Chapman 2015 | Introduction and Discussion read; Sec. 5 skimmed | two singularities close to each other; the late terms are no longer factorial-over-power; Sec. 7 says the Saffman–Taylor problem stays factorial-over-power because its late terms couple only over a distance of order ε | yes, for the coalescence |
| Bizoń et al. 2010, Sec. 4 | read | an amplitude condition and a phase condition that give a list, in a Sturm setting | yes |
| Dunster, arXiv:2510.24104 | abstract only | a linear equation whose turning point coalesces with a double pole, uniform Bessel approximations | no, until read |
| Dunham 1932, Voros 1983, Noreen–Olaussen 2013 | the entry of 2026-12-26 | the 2πk (Bohr–Sommerfeld) form of a phase condition, with half turns | yes, as there |

**Self-similar collapse and curve flows.** Three web searches for exponentially small selection together with
self-similar blow-up, a sonic point or a light cone, and with curve shortening or mean curvature flow returned no work
that has it. The nearest is Clark and Pimentel's fluid at D = ∞ (SELECTION_PRIOR.md), where the jump sits at one
sonic point. **Two poles, one at the center and one at a light cone.** No work read has this pair. Trinh and Chapman
have two coalescing singularities in a linear forced problem with no selection; Clark and Pimentel have one surface.
The reading of the pair as a pole and a cone, and the choice of both half turns above, are in LIMIT_CURVE_SECOND.md
section 1 and are assumed there.

### Statement 5: counts of growing modes, by model

| Model | Member | Growing modes | Source, as read |
|---|---|---|---|
| Einstein–SU(2) σ-model, CSS, D = 4 | CSS_n, n = 0, 1, … | n; CSS₀ stable | Aichelburg, Bizoń, Tabor, "The model"; Lechner's thesis, Sec. 4.3 (ground state stable, first excitation one) |
| same, DSS | the one DSS solution | 1 (λ ≈ 9.0) | Lechner's thesis, Sec. 4.4.7 and the Discussion chapter |
| Yang–Mills 5 + 1, CSS | W_n | exactly n, "apart from the unphysical zero mode" | Bizoń, Acta Phys. Polon. B 33, 1893 (2002), math-ph/0206004, Sec. 4 (TeX sentence read) |
| Wave maps into S³, CSS | n-th | n (Sturm) | Bizoń 2000, as in L18 (stored) |
| Focusing cubic wave, CSS | n-th | n + 1 negative eigenvalues, one a gauge mode | Bizoń et al. 2010, abstract and Sec. 5 |
| Einstein–Yang–Mills, static | Bartnik–McKinnon n-th | n odd-parity; 2n in all, from the literature | Volkov et al., L23 (stored; the 2n is a search snippet) |
| 5D vacuum, triaxial, DSS | DSS₁, DSS₂ | 1, 2 | Bizoń, Chmaj, Schmidt, Numerics and "Heuristics" |
| Perfect fluid, D = ∞, CSS | each higher branch | one more | Clark, Pimentel, arXiv:2612.11918, Summary and Outlook: "has one additional physical growing mode"; Sec. 5 ends "A rigorous proof would require an exclusion argument" |
| Massless scalar, DSS, finite D | solution k = 2, 3, 4, 5 | 3, 5, 7, 9 (2k − 1) | [MODES_FINITE_D.md](MODES_FINITE_D.md) Sec. 2, float64, not a certificate |

The works read give +1 per member, or n + 1 with a gauge mode. The 5D vacuum pair fits this too: the first member has
one unstable mode and the second has two (PRL 97, 131101, introduction). A count of 2n − 1 for a list is not in them.

### Statement 6: the center's curve

LADDER_LAW.md step 1 quotes: "Halldórsson's exact solution sin y = e^(−t) sin x [1, Theorem 11.1]", "in some sense
the Minkowski analogue of the Grim Reaper wave", and "starts at his t = 0 from the triangle wave". Checked against the
TeX of arXiv:1212.0276 (the same version v2 that the note names):

| Item in the note | The paper | Verdict |
|---|---|---|
| Title: Self-similar solutions to the mean curvature flow in the Minkowski plane R^{1,1} | same | matches |
| Journal | Crelle: J. reine angew. Math. 704 (2015), 209–243, DOI 10.1515/crelle-2013-0054 (Crossref: online 2013-07-12, print 2015-07-01) | the note gives arXiv only; add the journal |
| Theorem 11.1 | Sec. 11 "Other exact solutions" opens: "five simple exact solutions to the flow that are not self-similar"; Theorem 11.1 lists four, the last sin y = e^(−t) sin x, t > 0 | number matches |
| "in some sense the Minkowski analogue of Grim Reaper wave" | "in some sense the Minkowski analogue of the Euclidean Grim Reaper wave" | quote drops "Euclidean" |
| "from the triangle wave at t = 0" | "comes out of the triangle wave at t = 0, leaving each corner like the expanding hyperbola", periodic in x with period 2π, tends to the x-axis as t → ∞ | matches |
| **Class of curves** (the issue text: "self-similar curves in the Lorentz plane") | **Not self-similar.** The classification of self-similar space-like solutions is Theorem 1.1 (Secs. 5 to 10), with 3 + 6 + 1 + 3 + 18 + 7 + 5 + 3 translation, expansion, contraction, rotation and mixed types; the curve of the note is outside it | **the note is right and the issue text is not** |

The paper finds the curve by the ansatz k² = A(θ) + B(t) in the PDE k_t = k² k_θθ − k³ (end of Sec. 11): "k² =
−cosh 2θ + coth 2t, t > 0: X is (after rescaling) the solution sin y = e^(−t) sin x, t > 0". The center of LADDER_LAW.md
has the form κ² t²/ω² = a(S) − B cosh 2φ, which is this ansatz. The Euclidean wave it continues is cited there as
Broadbridge, Vassiliou, SIGMA 7 (2011), 052, and King, Philos. Trans. R. Soc. A 358 (2000), 3–19 (entries of the
bibliography of 1212.0276, not read). Halldórsson's Euclidean classification is Trans. AMS 364 (2012), 5285–5309,
Crossref-verified here, not read.

### Works read, and works seen only as an abstract or a search result

| Work | Read |
|---|---|
| gr-qc/0112008 (Lechner et al.), gr-qc/0512136 (Aichelburg, Bizoń, Tabor) | TeX, whole |
| gr-qc/0507009 (Lechner's thesis) | TeX of 14 files; Sec. 4.5.1, the DSS results and stability sections, the abstract, the Zusammenfassung and the Discussion chapter; the other chapters searched for "heteroclinic", "logarithm", "unstable mode" |
| arXiv:1212.0276 (Halldórsson) | TeX: Sec. 1 with Theorem 1.1, Sec. 9 first theorem, Sec. 11 whole; the others by section list |
| arXiv:1807.10283 (Rozali, Way) | TeX: Introduction, Secs. 2.2, 2.3, Conclusions |
| arXiv:2003.11394 (Emparan, Herzog) | TeX: Sec. X.C whole |
| arXiv:0905.3834 (Bizoń et al.) | TeX: abstract, Sec. 4 formulas, Sec. 5 first lines |
| arXiv:1403.7182 (Trinh, Chapman) | TeX: Introduction and Discussion; section list |
| gr-qc/0608102, math-ph/0206004, gr-qc/0201046, gr-qc/9908046, arXiv:2612.11918, 2601.14358, 2611.07007 | TeX, word-list hits with their paragraphs (list: several, excited, countable, unstable mode, period, family) |
| Abstract or search result only | Berry 1989; Chapman 1999; Combescot et al.; Dunster arXiv:2510.24104 and 2504.19405; Strogatz (as cited by the thesis); Olver, Asymptotics and Special Functions (a search for its chapter on turning points and poles returned papers that cite it, not the chapter) |
| Not obtained | Kruskal–Segur 1991 (record only); Saffman–Taylor 1958; Broadbridge–Vassiliou; King 2000 |

Text addressed to an AI agent: none seen.

### References checked

`python3 solver/lit/ref_list_check.py OUT.csv` compares year, journal, volume and first page of 27 entries (the works
above, with the three selection papers) with INSPIRE or Crossref: exit 0, 27 of 27 equal. Two corrections came out of
it: the DOIs written from memory for Chapman 1999 and Berry 1989 (10.1017/S0956792599003915 and 10.1098/rspa.1989.0010)
were other papers (Eur. J. Appl. Math. 10, 477; Proc. R. Soc. A 421, 227), and the right ones are
10.1017/s0956792599003848 and 10.1098/rspa.1989.0018. With `--mutate=planted`, which adds Lechner et al. with the year
2003 and the journal PRL, it exits 1. Two titles differ between arXiv and the journal and are not errors: Rozali, Way
(arXiv "Gravitating Scalars and Critical Collapse in the Large D Limit", JHEP "Gravitating scalar stars in the large D
limit") and Trinh, Chapman (arXiv "... problems with coalescing singularities", Nonlinearity "Exponential asymptotics
with coalescing singularities"). INSPIRE has no record of Halldórsson, Trinh–Chapman or Dunster; `bib_check.py` reports
the first two as missing. Not journal-verified: arXiv:2611.07007, arXiv:2510.24104 (no journal version found).

### Search ledger (2026-12-28)

| Channel | Query | Result |
|---|---|---|
| WebSearch (standard) | Berry, "Uniform asymptotic smoothing of Stokes's discontinuities" | the record; Crossref confirms Proc. R. Soc. A 422, 7–21 |
| WebSearch | exponential asymptotics, selection of a countable family of self-similar solutions, Stokes constant, blow-up | Trinh–Chapman; Costin et al.; no selection of a family |
| WebSearch | excited DSS solutions, massless scalar, second echoing solution | Gundlach 1997; Frolov; EEG 2601.14358; none on excited solutions |
| WebSearch | period of higher self-similar solutions and unstable modes | Aichelburg, Bizoń, Tabor; Bizoń, Chmaj, Schmidt; none on periods |
| WebSearch | large D, echoing period against dimension, excited solutions | EEGJ; EEG; Sorkin–Oren; Emparan–Herzog; none on excited solutions |
| WebSearch | period near a homoclinic bifurcation, logarithm | arXiv nlin/0411047 and others: T ∝ −(1/λ) ln of the distance to the bifurcation |
| WebSearch | Saffman–Taylor selection, Stokes lines, Chapman 1999 | the abstract; Andersen, Lustri (arXiv:2403.08671) |
| WebSearch | curve shortening or mean curvature flow with exponentially small selection | none |
| WebSearch | Olver, turning point and pole, coalescing | Dunster 2025 papers |
| WebSearch | Stokes phenomenon, two coalescing regular singular points, quantization | Bohr–Sommerfeld rigor papers; none for two poles |
| WebSearch | self-similar blow-up selected beyond all orders, sonic point or light cone | thin-film and Burgers papers; none |
| WebSearch | Chapman, Kruskal, Segur, dendrite selection | review of dendrite selection; none with a countable list from a cone |
| INSPIRE (7) | DSS and date after 2026-12-15 (0); critical collapse and date after 2026-12-15 (2, unrelated); large D and self-similar after 2026-11-01 (1, arXiv:2612.11898); echoing and excited after 2026-06-01 (0); DSS or echoing period with large D or higher dimension (4: 2611.07007, 2610.04960, 2602.10185, 2601.14358); large D, collapse, scalar (5); Emparan, Suzuki, Tanabe on critical collapse (1: black strings) | nothing new since 2026-12-26 |
| INSPIRE, Crossref, arXiv API | records of the 27 entries (`ref_list_check.py`) and of 10 ids (`bib_check.py`) | as above |
| arXiv e-prints (15) | the TeX of the works read | as above |

### Discrepancies and proposed text

- The issue text calls Halldórsson's curves "self-similar"; the curve of LADDER_LAW.md is one of his non-self-similar
  exact solutions (Sec. 11). LADDER_LAW.md [1] names arXiv only; the journal is Crelle 704 (2015), 209–243.
- EVEN_SPACING.md [1], [2] cite "Franzin, Smolić, Class. Quantum Grav. (2021)"; the record is CQG 38, 115004,
  "Stationary spacetimes with time-dependent real scalar fields". [3] Frolov, arXiv:gr-qc/9908046, is "Continuous
  selfsimilarity breaking in critical collapse", PRD 61, 084006 (2000). Both are in section 4 of that note, which now
  says so.
- The table of section 1 marks Emparan–Herzog Sec. X.C unread; it is read above (it has no period law).
- Wording for a text that mentions the mechanism: "When the period of a self-similar solution grows without bound as a
  parameter tends to a bifurcation value, it grows like −(2/λ) ln(η − η_c), because the solution lingers near a
  continuously self-similar one with a single growing mode of rate λ (Lechner et al. 2002; Aichelburg, Bizoń, Tabor
  2006). The works read do not have a growth of the period with the number of the solution."
- Cite for the method: Kruskal–Segur 1991, Combescot et al. 1986, Hong–Langer 1986, Chapman 1999, Berry 1989 (half
  turns), Trinh–Chapman 2015 (coalescing singularities), Bizoń et al. 2010, Sec. 4 (two conditions, a list).

## Addendum: the exponent at a light cone, rates as multiples of it, and connection formulas (#1326, 2026-12-28)

For [CONNECTION_LAWS.md](CONNECTION_LAWS.md). The question: is the exponent (n/2 − λ)/(1 − x) at a self-similar light
cone in print, are growth rates that are whole multiples of 1 − x, and is there a formula that carries a wave across?
n = D − 2, x is the mean of the field's squared slope along the cone in that note's scale.

**Answer.** The exponent is in print at D = 4 for a test wave without an echo (C1), and its geometric half, 1 − x as a
surface gravity, for solutions with and without an echo (C2). Rates that are whole multiples of 1 − x are in print at
D = 3 (C3), where the paper gives them as m/(2n) and does not name the cone's surface gravity. No text read has general
D, a complex rate, or the rough part's size for a disturbance of a gravitating solution.

| Row | Work | Read | What it has | What it lacks |
|---|---|---|---|---|
| C1 | **J. Singh**, *High regularity waves on self-similar naked singularity interiors: decay and the role of blue-shift*, arXiv:2402.00062 (2024) | TeX: the introduction's blue-shift part and its proposition on exterior perturbations, in full; the rest by search | D = 4, Christodoulou's CSS metrics, a spherical test wave with ∂_vφ ∼ v^(α−1) outside the cone: self-similar bounds for α ≥ 1/(1 − k²), else ∂_vφ/∂_v r ∼ abs(u)^(−1−k²+(1−k²)(α−1)). That is the rate λ = 1 − (1 − k²)α, the lemma at n = 2, x = k² | gravity's own disturbance (called an expectation there); echoes; other D |
| C2 | **C. Gundlach, D. Hilditch, J. M. Martín-García**, *Critical Phenomena in Gravitational Collapse*, arXiv:2507.07636 (2025) | TeX: "Surface gravity of the similarity and Cauchy horizons of CSS and DSS spacetimes" in full, the blue-shift passage; read in full for #380 | D = 4. A coordinate v̂ = V^ν is regular across the horizon; ν − 1 = −(mean of 2m/(r − 2m)); for a scalar field ν = 1 − 4πG⟨φ_τ²⟩, so ν is 1 − x; ν = 1 − k² for Christodoulou's solutions, 0.6138 for Choptuik's past cone; a DSS test field blows up like (−U)^(ν−2) on average | the exponent of a disturbance of any rate; other D |
| C3 | **D. Garfinkle, C. Gundlach**, *Perturbations of an exact solution for 2+1 dimensional critical collapse*, Phys. Rev. D 66, 044015 (2002), arXiv:gr-qc/0205107 | TeX in full | D = 3, no Λ, one solution per whole number n. Growing rates k = m/(2n), m = 2 to n − 1 and 2n − 1; near the cone δφ has the power x^(n−m), x = w. `cone_law.py d3` checks that 1 − x of our scale is 1/(2n) | D above 3; it does not say that 1/(2n) belongs to the cone |
| C4 | **P. Bizoń, P. Breitenlohner, D. Maison, A. Wasserman**, Nonlinearity 23, 225 (2010), arXiv:0905.3834 | TeX: Secs. 4 and 5 by search (Sec. 4 read for EVEN_SPACING.md) | The cubic wave equation: a list of self-similar solutions by matched expansions, two conditions for amplitude and phase; the linearized operator at the n-th has n + 1 negative eigenvalues, by Sturm's theorem | gravity; echoes; the eigenvalues at large n |
| C5 | **P. R. Brady, M. W. Choptuik, C. Gundlach, D. W. Neilsen**, *Black-hole threshold solutions in stiff fluid collapse*, Class. Quantum Grav. 19, 6359 (2002), arXiv:gr-qc/0207096 | as read for NEW_MATH.md | D = 4: smooth members at 4πκ² = 1/3 and 0.577 with 0 and 1 growing modes; `cone_law_d3.py` gives 0.5761 and one | the other numbers; other D |
| C6 | **R. Ghoshal, S. Maulik, N. Kundu, S. Bhattacharjee**, *Particle creation in self-similar charged Vaidya spacetime*, arXiv:2612.14637 (2026) | TeX by search for "surface gravity" | The wave equation's exponent at a homothetic horizon is its conformally invariant surface gravity | a scalar field's own collapse; rates |
| C7 | **J. Li, T. Li**, *Interior gravitational perturbations to naked singularities of a scalar field*, arXiv:2609.15107 (2026) | TeX: abstract and introduction by search | D = 4, k-self-similar: instability in every Hölder class below k²/(1 − k²), without spherical symmetry | rates; other D |
| C8 | **A. J. M. Medved, D. Martin, M. Visser**, Class. Quantum Grav. 21, 1393 (2004), arXiv:gr-qc/0310009; **T. Padmanabhan**, Class. Quantum Grav. 21, L1 (2004), arXiv:gr-qc/0310027 | search extracts only | Static black holes: highly damped quasinormal modes are spaced by the horizon's surface gravity. The same kind of statement as rates spaced by 1 − x | self-similar solutions; growing modes |
| C9 | **O. Morikawa, S. Ogawa**, *Exact WKB method for radial Schrödinger equation*, J. Phys. A 59, 145202 (2026), arXiv:2510.11766 | TeX: abstract, introduction | The origin (a regular singular point) adds the phase l + ½ to the quantization condition, as a small-circle monodromy: the role of n/2 in J = N − n/2 | two singular points with a turning point between them at a complex place |
| C10 | **H. P. Halldórsson**, J. reine angew. Math. 704, 209 (2015), arXiv:1212.0276 | Sec. 11 for EVEN_SPACING.md; search extracts here | The curve of LADDER_LAW.md; length can grow or fall in the Minkowski plane | averages over a period; area and chord laws |

**Not found:** a D-dimensional form of C1 or C2, a rule for the rates of echoing solutions, a connection formula with a
disturbance's rate in it. **Not read:** Christodoulou 1994 (no open copy); the Painlevé connection papers that the
search returned (titles only).

| Channel | Query | Result |
|---|---|---|
| WebSearch (standard) | self-similar horizon, surface gravity, mode rates | C2, C6; nothing on rates as its multiples |
| WebSearch | Gundlach, Martín-García, global structure, fine structure | gr-qc/0304070, gr-qc/0306001 (by search) |
| WebSearch | connection formula, regular singular points, exact WKB, double pole, quantization | C9; difference equations (1604.01690); double wells (2008.00379) |
| WebSearch | curve shortening flow in the Minkowski plane, conserved quantities | C10; boundary-value papers; no averages over a period |
| WebSearch | countable self-similar families, large index, growing modes | C4; gr-qc/0201046; 2504.10590; 2601.14358 |
| WebSearch | perturbation modes at a homothetic horizon, multiples, higher D | C6; Nolan's Vaidya papers; no rates |
| WebSearch | Singh, blue-shift | C1; arXiv:2605.16095, 2605.16235, C7 |
| WebSearch | CSS scalar spectrum, multiples of 1 − k² | Frolov gr-qc/9704040 (Roberts, continuous spectrum); C3 through its citation |
| WebSearch | Garfinkle, Gundlach, rates m/(2n), higher dimensions | C3; no extension to higher D |
| WebSearch | Painlevé connection, sine of an exponent, large n | exact-WKB papers on Painlevé I to III; not read |
| WebSearch | Cauchy horizon, higher D, Hölder exponent (D − 2)/2 | arXiv:2607.07134 (D = 4, by its abstract); no general D |
| WebSearch | quasinormal modes, spacing by surface gravity | C8 |
| arXiv API (Crossref for some) | records of C1 to C9 | equal to the entries above; C1, C2, C6, C7 have no journal version there; C10 as recorded for EVEN_SPACING.md |

## Addendum (2026-12-30, issue #1329): Cauchy–Kovalevskaya for a regular singular point

The question: does the series in s of the finite-D solution converge
([proof/A_series_convergence.md](../proof/A_series_convergence.md))? Free sources only. No claim that the result is new.

| Work | Read | What it contains | What it does not contain |
|---|---|---|---|
| **R. Gérard, H. Tahara**, Publ. RIMS 29, 121–151 (1993) | its main theorem as restated in **H. Tahara**, arXiv 2110.08433, section 1 | nonlinear Fuchsian equations `(t∂_t)^m u = F` with F holomorphic: exactly one holomorphic solution when no characteristic exponent is a positive integer | systems, and a radius |
| **H. Yamane**, arXiv math/0601308 | section 4 | `t v_tt + 2 v_t` = a quadratic nonlinearity, solved by that theorem for analytic v(0, x) | systems |
| **M. S. Baouendi, C. Goulaouic**, Comm. Pure Appl. Math. 26, 455–475 (1973) | secondary sources only (Belarbi, Mechab, EJDE 2009) | linear Cauchy problems with a characteristic initial hypersurface; the model `t u_tt = u_xx` | nonlinear equations; the 1973 text itself was not read |
| **S. Kichenassamy**; **A. D. Rendall**, arXiv gr-qc/0109011, gr-qc/0004044, 1709.09710 | introductions | Fuchsian form `t∂_t u + N(x) u = t f(...)` applied to singularities | two derivatives along the surface |

Our wave equation alone has the form of the first row once its start is subtracted. The three equations together are not
covered by the theorem as stated, so the note proves convergence for the system, with an explicit radius. Convergence
itself is what the theory leads one to expect.

## Addendum (2026-12-30, issue #1326): for the paper on the family of solutions

Read for [paper/family](../paper/family/main.tex). Full texts by PDF extraction, unless said otherwise.

| Source | Read | Has | Does not have |
|---|---|---|---|
| M. Hernanz, *Critical collapse of a scalar field: the Choptuik solution, its unstable mode and the threshold hypersurface*, technical report, 22 December 2026 ([alphaXiv](https://www.alphaxiv.org/abs/2612.choptuik-scalar-field-collapse)) | Sec. 1 in full, the rest by search | D = 4, computer-assisted: the solution within 2.3×10⁻¹⁹ of a computed one, Δ in [3.445452402227821, 3.445452402227822], exactly one growing mode (multiplier in [100.1487, 100.1582] per half echo), and the threshold near the solution as an analytic hypersurface of data. "We do not prove that it is the only solution with these properties." About 9 processor hours | another echoing solution; another D; that the two sides of the hypersurface collapse and disperse (it says so) |
| E. A. Gonçalves, *Exactly one unstable mode: a computer-assisted spectral count for Choptuik's critical spacetime under spherically symmetric perturbations*, preprint, version 3, December 2026 ([Zenodo](https://doi.org/10.5281/zenodo.25547669)) | abstract, Secs. 1.1 to 1.3 | D = 4, in Reiterer and Trubowitz's form: one growing mode, rate in [2.674040, 2.674115] | as above |
| E. A. Gonçalves, *A computer-assisted existence proof for the critical solution of scalar-field collapse in five dimensions*, preprint, 23 December 2026 ([Zenodo](https://doi.org/10.5281/zenodo.25582424)) | Secs. 1, 4.3, 7, 8 and the references | the critical solution exists at D = 5, Δ = 3.2217019446 ± 4.7e-8, about 8,706 hours of CPU time; Table 4, not rigorous, has Δ and γ at 28 dimensions from 3.5 to 12 with Ecker, Ecker and Grumiller's equations. It compares them with this repository (commit acc0d60d) and finds 16 Δ equal to 3.6e-13 and 14 γ to 8.5e-9. The table is in `hp/data/published_goncalves_d5.csv` | a solution other than the first; dimensions below 3.5; a count of modes at D = 5 |
| J. Matuzas, *Choptuik's mass law for a Gaussian pulse: a computer-assisted proof*, preprint, 24 December 2026 ([Zenodo](https://doi.org/10.5281/zenodo.25605047)) | abstract, Sec. 1 | the power law of the mass for four pulses at D = 4, with γ = 0.3739607160125741 ± 1e-16 | another dimension; another echoing solution |
| C. M. Bender, A. Fring, J. Komijani, *Nonlinear eigenvalue problems*, J. Phys. A 47, 235204 (2014), arXiv:1401.6161 | abstract, introduction | y' = cos(πxy): the n-th critical initial value grows like (2^(5/6)) √n, by an analog of the WKB rule | self-similar collapse; exponentially small terms as the condition |
| M. V. Berry, *Stokes' phenomenon; smoothing a Victorian discontinuity*, Publ. Math. IHÉS 68, 211 (1988) ([Numdam](https://www.numdam.org/item/PMIHES_1988__68__211_0)) | Secs. 1, 2 | how a small exponential appears across a Stokes line | a condition that selects solutions |
| S. J. Chapman, Eur. J. Appl. Math. 10, 513 (1999) | abstract only ([author's page](https://people.maths.ox.ac.uk/chapman/Publications/Abstracts/heleshaw.shtml)) | "Small surface tension is known to select a discrete family"; the exponentially small terms "are responsible for finger selection" | collapse |

Kruskal and Segur (1991) and Combescot et al. (1986, 1988) were not found in a free copy. The paper cites the first for
the method only. None of the works above has a list of echoing solutions of the scalar field.

## Addendum (2026-12-30, issue #1335): for the paper on light rings and ripples

Read for [paper/light](../paper/light/main.tex). "Page" means the arXiv page with its abstract.

| Source | Read | Has | Does not have |
|---|---|---|---|
| J. M. Martín-García, C. Gundlach, gr-qc/9809059 | introduction, results, tables I and II, conclusion | at D = 4 all non-spherical modes decay, l = 2 most slowly (−0.02 + 0.55i) | another D |
| M. W. Choptuik, E. W. Hirschmann, S. L. Liebling, F. Pretorius, gr-qc/0305003 | abstract, conclusion | slow growth of an l = 2 part, a split into two centers; whether it survives a finer grid is left open | another D |
| T. W. Baumgarte, arXiv:1807.10342 | abstract, introduction, the comparison with perturbation theory, one figure read off | small distortions decay, large ones grow, D = 4 | another D |
| C. Gundlach, T. W. Baumgarte, D. Hilditch, arXiv:2404.15839 | abstract, introduction, conclusions | decay at about the forecast rate up to moderate sizes; growth is put above max \|δψ\| ≈ 0.1 | another D |
| C. Gundlach, gr-qc/9906124; J. Celestino, T. W. Baumgarte, arXiv:1805.10442 | pages | perfect fluids: growing non-spherical modes at some equations of state, confirmed in simulations | a scalar field |
| A. Ianniccari et al., arXiv:2404.02801; S. Hod, arXiv:2409.07517 | full text ([RING_THRESHOLD.md](RING_THRESHOLD.md), section 2) | the threshold set against the first light ring of a spacetime held still | light followed through a collapse |
| P. V. P. Cunha, E. Berti, C. A. R. Herdeiro, arXiv:1708.04211 | abstract, setup, first part of the proof | light rings in pairs in stationary spacetimes | a changing spacetime |
| J. Solanki, V. Perlick, arXiv:2201.03274 | page | the photon sphere of a black hole whose mass changes linearly in time | a scalar field |
| J. Keir, arXiv:1404.7036; V. Cardoso et al., arXiv:0812.1806 | pages | slow decay of waves where a stable ring holds light; light rings and short waves | a shrinking ring |

None of them has a light ring in an echoing solution, or a disturbance of Choptuik's solution at real D below 4.

## Addendum (2026-12-30, issue #1335): resonances of rays and orbits in time-periodic spacetimes

Read for [RING_RESONANCES.md](RING_RESONANCES.md). "Page" means the arXiv page with its abstract. The closest of these
is Bošković and others: it has the resonance of a driven orbit in a periodic spacetime, for massive particles.

| Source | Read | Has | Does not have |
|---|---|---|---|
| M. Bošković, F. Duque, M. C. Ferreira, F. S. Miguel, V. Cardoso, arXiv:1806.07331 | introduction, Sec. IV | orbits of massive particles in spherical, time-periodic metrics (a toy star, oscillatons): the metric forces the small radial or vertical oscillation of a circular orbit; resonance where the forcing frequency meets the orbit's own, and the instabilities of the Mathieu equation; no resonance excited in oscillatons; light appears for the redshift only | rings of light, a count of them, two periodic orbits meeting as the amplitude changes the frequency |
| L. Bernard, V. Cardoso, T. Ikeda, M. Zilhão, arXiv:1905.05204 | abstract, the passages on closed null geodesics | nearly closed light paths of a period of about 2π around a black hole binary, found numerically | a resonance condition, the number of such paths as a parameter changes |
| N. Aimar, C. F. B. Macedo, J. L. Rosa, D. Rubiera-Garcia, arXiv:2512.23800 | page | light deflection and oscillating circular orbits of oscillatons; deflection nearly blind to the time dependence | resonances of light (not in the abstract) |

The methods are textbook ones and are not new here: the averaging of a periodically forced Hamiltonian by Lie transforms
(A. Deprit, Celest. Mech. 1, 12 (1969), *(unverified beyond the publisher's record)*) and by the Magnus expansion
(S. Blanes, F. Casas, J. A. Oteo, J. Ros, arXiv:0810.5488, page), and the fold of an anharmonic oscillator under a
periodic force.

Searched (2026-12-30): light rings with time-periodic spacetime, resonance, Poincaré-Birkhoff and stroboscopic map;
photon orbits of oscillating boson stars; light rings of a black hole binary. No paper found that counts light rings by
resonances. A search, not a survey.

## Addendum (2026-12-30, issue #1326): counting modes by a condition between singularities

Read for [MODE_COUNT_RULE.md](MODE_COUNT_RULE.md), which finds the modes of an averaged equation as the zeros of a
Stokes multiplier and solves for them by a condition between two turning points.

**The closest work.** D. Bensimon, P. Pelcé, B. I. Shraiman, *Dynamics of curved fronts and pattern selection*,
J. Physique 48, 2081 (1987), [HAL](https://hal.science/jpa-00210655), read in full. It has, for Saffman–Taylor fingers
and for needle crystals: short-wavelength perturbations of a front in the WKB approximation; a discrete set of unstable
localized modes fixed by a condition like Bohr and Sommerfeld's, the integral of the difference of two wavenumbers
between two complex singularities (their eq. 7 and 8); selection of the front by the presence of a mode of zero growth
in that set; and from the same condition, the n-th selected state (n = 0, 1, …) has n unstable tip-splitting modes. It
quotes numerical work of Kessler and Levine and of Tanveer that found this count. So the structure "one condition
between singularities selects the solution and counts its unstable modes, one more for each solution" is theirs, for
those problems. It does not treat collapse, a self-similar time dependence, or a chain of complex growth rates. Its
constant comes from an inner problem that it does not solve.

| Source | Read | What it is used for here |
|---|---|---|
| S. Tanveer, *Analytic theory for the linear stability of the Saffman–Taylor finger*, Phys. Fluids 30, 2318 (1987), doi:10.1063/1.866122 | abstract | stability of the selected fingers, the eigenvalues set by transcendentally small terms |
| D. A. Kessler, H. Levine, *Theory of the Saffman–Taylor "finger" pattern* I and II, Phys. Rev. A 33, 2621 and 2634 (1986) | not read | the numerical count that Bensimon et al. quote |
| A. Voros, *The return of the quartic oscillator. The complex WKB method*, Ann. Inst. H. Poincaré A 39, 211 (1983) ([Numdam](https://www.numdam.org/item/AIHPA_1983__39_3_211_0)) | not read | exact quantization conditions from complex WKB |
| S. J. Chapman, J. R. King, K. L. Adams, *Exponential asymptotics and Stokes lines in nonlinear ordinary differential equations*, Proc. R. Soc. Lond. A 454, 2733 (1998) | not read | reading Stokes switching from the late terms |
| F. W. J. Olver, *Second-order linear differential equations with two turning points*, Phil. Trans. R. Soc. A 278, 137 (1975) | not read | the uniform form for two turning points that may merge |
| M. V. Berry, C. J. Howls, *Hyperasymptotics for integrals with saddles*, Proc. R. Soc. Lond. A 434, 657 (1991) | not read | late terms of one expansion set by another singularity |
| S. J. Chapman, *Large-order perturbation theory of linear eigenvalue problems*, arXiv:2509.14763 | abstract | the divergence of eigenvalue series |

Not found: a WKB or Stokes-multiplier count of the unstable modes of an echoing (discretely self-similar) solution.
The searches were by web search on 2026-12-30 and were not exhaustive.

## Addendum (2026-12-31, issue #1326): the reversal formula and its exact solution

Read for [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md). The question: is the exact solution of that note in print? It is
ds² = r²\[(dθ² − dχ²)/(n − 1) + dΩ_n²\] with rⁿ = cosh χ e^{sθ}, φ = −(θ + s ln cosh χ)/(√2 n), s² = n + 1, n = D − 2.
It goes from the static scale-invariant solution to that solution's time reverse.

**Answer.** In print, for every D: Kol 2005, Eq. (3.10), as the reduction of the empty double cone (row R6, found on
2027-01-02). At D = 4 it is also the line that joins two critical points in Christodoulou's paper (row R10) and the
orbit of Brady's system at 4πκ² = 1/3 that joins his two stationary points (*checked symbolically*:
`reversal.py family`). In D dimensions it is an orbit of Zhao's system that joins his two fixed points (row R3). Neither
writes it out in the parts read. The static end is in print at D = 4 (Hayward, Brady) and in D dimensions (Zhao). The
family with the constant c was not found in the texts read. The search was not exhaustive.

**The value 4πκ² = 1/3.** It is Christodoulou's k² = 1/3, with k² = 1/(n + 1) in D dimensions. His solutions have
0 \< k² \< 1/3 (as Singh and Zheng quote him), so this is the end of that range. There the solution with a regular
center is the flat uniform collapse, and its 2m/r on the past cone is 1/4 = k²/(1 + k²) (*checked symbolically*).

| Row | Work | Read | What it has | What it lacks |
|---|---|---|---|---|
| R1 | **S. A. Hayward**, *An extreme critical space-time: echoing and black-hole perturbations*, CQG 17, 4021 (2000), gr-qc/0004038 | Abstract, Sec. II, start of Sec. III | The static homothetic solution at D = 4, r = e^ρ, φ = τ, ds² = e^{2ρ}(dΩ² + 2dρ² − 2dτ²). With the Roberts class and its time inverse it forms a two-parameter family "actually given by Brady". Linear perturbations only | a time-dependent exact solution that joins the static one to its time reverse; higher D |
| R2 | **P. R. Brady**, PRD 51, 4168 (1995), gr-qc/9409035 | the text by search; the classification, the stationary solution and Sec. IV | ψ = h(r/abs(u)) − κ ln abs(u). Classes split at 4πκ² = 1. In closed form: the stationary solution (3.1) and κ = 0. For 0 < 4πκ² < 1 the solutions are discussed numerically and qualitatively. Regular ones reach a surface Γ, at abs(∇r)² = 1/(1 + 4πκ²) on 2r = abs(u) ∂_u r, where uniqueness fails and a one-parameter family of continuations starts | a closed form at 4πκ² = 1/3 |
| R3 | **W. Zhao**, arXiv:1503.00666 | row K1 of issue #359 above; Sec. 2 and App. B read on 2027-01-02 | the D-dimensional κ ≠ 0 autonomous system and its fixed points, which hold the static solution and its reverse; in its normalization this solution has k² = (D − 2)/(D − 1) (checked at D = 4, 5 and 7, addendum of 2027-01-02) | an explicit orbit of that class |
| R4 | **V. Husain, E. A. Martinez, D. Núñez**, *Exact solution for scalar field collapse*, PRD 50, 3783 (1994), gr-qc/9402021 | full text | D = 4: ds² = (at + b)(−f²dt² + f⁻²dr²) + R²dΩ², f² = (1 − 2c/r)^α, α = ±√3/2. A conformal Killing vector ∂_t; the Janis–Newman–Winicour solution with a fixed exponent, times a factor in time. The same kind of construction as here (a time factor on a static seed) | a different seed; no passage from a static solution to its reverse |
| R5 | **C. Gundlach, D. Hilditch, J. M. Martín-García**, arXiv:2507.07636 | Sec. III.E and a text search for static, homothetic, time reversal | Sec. III.E "Toy models": the Roberts family, a transition within Wyman's solution (Oliveira-Neto and Takakura), Husain et al., Hayward, Clément and Fabbri | a transition from the static scalar solution to its reverse |
| R6 | **B. Kol**, *Choptuik scaling and the merger transition*, JHEP 10 (2006) 017, [hep-th/0502033](https://arxiv.org/abs/hep-th/0502033) | Secs. 2 and 3 in full (2027-01-02), the rest by search | **The exact reversal in every D**, Eq. (3.10), as the reduction along z of the double cone continued to −dt² + cosh²t dz². With t = χ and ρ = e^(θ/s) it is the metric above ([REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) section 1) up to a constant factor, and his Φ is −2√n φ up to a constant (*checked* twice by numbers at D = 4, 5 and 7). He gives it as an example of a collapse that is symmetric in time | the rate along a light ray, the two static ends, DSS solutions near it, the family in c |
| R7 | **A. V. Frolov**, gr-qc/9704040, gr-qc/9806112 | rows K3 and K9 of issue #359; not reread | the perturbations of the critical Roberts solution, and the κ = 0 family above D = 4, with the first integral ẏ² = y² − 2 + c₁y^{−2(n−3)} (its Eq. (12), its n = D), the same form as ours at κ = 0 | κ ≠ 0; this solution |
| R8 | **J. Singh**, arXiv:2210.11325 | Abstract, Sec. 1.1, Theorem 3, the field equations (R_μν = 2∂_μφ∂_νφ) | Christodoulou's solutions, k² ∈ (0, 1/3): φ ∈ C^{1,k²/(1−k²)}, sharp on the past cone, where 2m/r = k²/(1 + k²). "The case with k ≠ 0 does not lend itself to analytical expressions" | the value k² = 1/3 itself |
| R9 | **W. Zheng**, arXiv:2605.16235 | Abstract and the introduction's part on k | "Christodoulou's original construction of k-self-similar naked singularities [15] applies for all 0 < k² < 1/3" | the same |
| R10 | **D. Christodoulou**, *Examples of naked singularity formation in the gravitational collapse of a scalar field*, Ann. of Math. 140, 607 (1994) | in full (2026-12-31; the entries above that say "not read" are older) | D = 4. (1.1): an autonomous system for α and θ = r ∂_rφ. Critical points P₁, P₋₁ (the static solution and its reverse, θ = ±1) and P₀. Theorem 3.1: "in the case k² = 1/3, S₋₁⁺ and U₁⁻ coincide with the straight line joining P₋₁ and P₁". **That line is the reversal at D = 4**: on it dθ/ds = −(1 − θ²)(√3 + θ) (`reversal.py line`). P. 624 to 625: at k² = 1/3 the interior solution is analytic and is −dτ² + τ^(2/3) dx², φ = −ln τ/√3. The examples of naked singularities have 0 < k² < 1/3 | the rate, the metric or φ along the line; D ≠ 4; an echoing solution |

**Not read:** Brady, CQG 11, 1255 (1994); Oliveira-Neto and Takakura; Clément
and Fabbri's 3+1 and 2+1 papers beyond their records (gr-qc/0101073, 0109002, 0109009, 0112023 are 2 + 1 dimensional by
their abstracts).

| Channel | Query | Result |
|---|---|---|
| INSPIRE, 2027-01-02 | papers that cite Kol, hep-th/0502033 (record 676109) | 31, all abstracts read, no full text. None names a scalar field that reverses between two static or self-similar solutions, the double cone continued in time, or a DSS solution that stays near a static one. Closest: Clark and Pimentel (2504.10590), Asnin, Kol and Smolkin (hep-th/0607129), Kalisch et al. (1706.02323), all in this file. Papers that do not cite Kol are not covered |
| WebSearch | exact solution, cosh, √3, massless scalar collapse, Hayward, Clément, Fabbri | R1; 2 + 1 dimensional papers |
| WebSearch | Husain, Martinez, Núñez | R4 |
| WebSearch | Clément, Fabbri, higher dimensions, self-similar scalar | 2 + 1 dimensional papers |
| WebSearch | conformally static scalar field solution, cosh t | R4 and its relatives |
| WebSearch | Brady exact solution, self-similar scalar | R2 |
| WebSearch | Abdolrahimi and others, exact scalar collapse | general hits; none with this solution |
| WebSearch | κ² = 1/3 exact self-similar scalar | none; arXiv:2601.14358 is on large-D DSS, another subject |
| WebFetch | gr-qc/0004038, 9409035, 9402021; arXiv:2507.07636 | R1, R2, R4, R5 |
| WebSearch, WebFetch | Christodoulou k² = 1/3, k-self-similar | R8, R9 |
| WebSearch, extended | conformal to a flat plane times a sphere, homothetic, cosh, √3, passage between static solutions | none with this solution |
| WebSearch, extended | Oliveira-Neto and Takakura; Clément and Fabbri, extreme static scalar solution | gr-qc/0307053; nothing further by Clément and Fabbri |
| Text read | gr-qc/0307053 (Oliveira-Neto and Takakura) | r and the field depend on v/u alone, so the field does not shift under scaling: another solution |
| Text search | gr-qc/9802065 (several scalar fields) | sigma models with two fields; not found there |
| WebSearch, extended | echoing as a sequence of static solutions and their time reverses, boosts, long periods (the chain of [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) section 8) | none with this picture |
| WebSearch, extended | heteroclinic chains and echoing solutions of a scalar field | none |
| Text search, sections 2.2 and B read | arXiv:1503.00666 (Zhao) | the two static points of the homothetic system in D dimensions, and passages from them to black holes or naked singularities; no solution that joins the two is written down |
| WebSearch, text read in part | the damped switching of a magnet with one easy axis | arXiv:1106.4002 (Bazaliy), Appendix D: dθ/dt = −α(ω₀ cos θ + h) sin θ for a field along the axis, the law of the reversal with cos θ = g; arXiv:1312.4904 (Coffey, Kalmykov, Titov) on the thermal case. Neither has gravity in it |
| WebSearch, extended | k² = 1/3 in closed form, higher dimensions, orbit between critical points | R8, R9, R10; the three-dimensional case only |
| WebSearch, extended | echoing solutions near continuously self-similar or static ones | arXiv:2412.09540 (Cicortas and Kehle), searched: periodic exterior solutions of small mass, smooth on the past cone; not these |
| WebSearch, extended | homothetic Kantowski–Sachs with a massless scalar in D dimensions | none with this solution |
| WebSearch, extended | the law of a Kasner inversion with the curvature of the sphere | hairy black holes, fitted or numerical; none with the curvature of the sphere. With an electric field in its place, rows M1 and M2 of the addendum of 2027-01-02 have this law |
| WebSearch, extended | singular points of Choptuik's solution at complex time | arXiv:1203.3766 (Reiterer and Trubowitz), p. 6: the complex extension "may have" singularities "(e.g. poles)"; no place is given |
| WebSearch, extended | an echoing solution as pieces of static or self-similar ones | gr-qc/9908046 (Frolov), a perturbation of the Roberts solution; none with a reversal |
| WebSearch, extended | 1/√(D − 1) and a pole at the center | none |

## Addendum (2026-12-31, issue #1331): the uniform collapse, and a threshold that ends on it

**Question.** What do Christodoulou and Brady write about the spatially uniform collapse (flat homogeneous cosmology
with a massless scalar, a ∝ \|T\|^(1/(n+1)), φ ∝ ln\|T\|) and about a threshold of collapse that passes through it?
[WHICH_SOLUTION.md](WHICH_SOLUTION.md) section 12 finds that the stay after the last echo of a tuned run is that
collapse.

**How.** Only the repository's own copies, plus two searches on 2026-12-31 (standard mode). No page fetch tool was
available, so every source below that is not K6 or K9 was read as a search result's title and snippet only.
- **Read:** K6 and K9 of the addendum of 2026-12-02 (Brady 1995, Secs. I–III.A; the others as recorded there).
- **Abstract only (search snippets):** Brady, PRD 51, 4168 (1995), gr-qc/9409035, beyond Secs. I–III.A; Brady,
  Choptuik, Gundlach and Neilsen, CQG 19 (2002), gr-qc/0207096.
- **Not read, record only:** Christodoulou, Ann. Math. 140 (1994) 607–653 and 149 (1999) 183–217, math/9901147.
- **Text addressed to an AI agent.** None.

| Work | Read | What it contains for this question | What it does not contain |
|---|---|---|---|
| Brady 1995 | Secs. I–III.A; abstract of the rest | Classes of the κ family split at 4πκ² = 1; the abstract: the first class has a nonsingular origin, the second has black holes and naked singularities with the critical evolution between them. The exact stationary solution has constant (∇r)², unlike the uniform collapse here, whose (∇r)² = 1 − p²r²/T² varies with r. | The uniform collapse by name, as an end state of a tuned run (Secs. I–III.A); Secs. III.B on unread |
| Christodoulou 1994, 1999 | Records only | Cited by K1 and K5 for solutions "scale invariant of type k" and for the κ ≠ 0 family | Everything else: not read |
| BCGN 2002 | Snippets | A stiff-fluid critical solution of continuous self-similarity, one growing mode, γ ≈ 0.94, with an apparent horizon in its scalar-field reading | A threshold through a uniform solution; the snippets say nothing of one |

**Gap statement.** No source above states that a threshold of the scalar field ends on the uniform collapse, or that it
does not. That is an absence in the snippets and in Secs. I–III.A of one paper, not in the literature. The closest
unread works are Brady 1995 Secs. III.B on, and Christodoulou 1994, whose full texts a session with a page fetch tool
should read before any statement of priority is made.

## Addendum (2027-01-01, issue #1335): light rings of continuously self-similar collapse

For the section "Origin of the rings" of [paper/light](../paper/light/main.tex). Two extended web searches: light rings
or photon spheres in self-similar collapse with a homothetic vector field, and infinitely many light rings of a
self-similar scalar field. Nothing was found on light rings of the regular self-similar scalar solutions or of the
critical fluid.

| Source | Read | Has | Does not have |
|---|---|---|---|
| J. Solanki, V. Perlick, arXiv:2201.03274 | page (cited already) | the photon sphere of a Vaidya black hole from its homothetic vector field | a scalar field, a fluid |
| *Dynamical photon spheres in charged black holes and naked singularities*, Eur. Phys. J. C (2024), [10.1140/epjc/s10052-024-12945-w](https://link.springer.com/article/10.1140/epjc/s10052-024-12945-w) | search result only | the same for Bonnor–Vaidya, naked singularities too | a scalar field, a fluid |
| Brans–Dicke naked singularity, [arXiv:2505.23204](https://arxiv.org/pdf/2505.23204) | search result only | photon rings in growing number, each exponentially closer to the last: images of one photon sphere | more than one light ring |
| C. R. Evans, J. S. Coleman, Phys. Rev. Lett. 72, 1782 (1994) | record (Crossref) | the critical solution of the radiation fluid is continuously self-similar | light rings |

The paper makes no claim of novelty for that section.

## Addendum (2027-01-01, issue #1326): a search made without these notes, for the paper on the family

**Question.** Did anyone compute, conjecture or rule out further DSS solutions of the Einstein-scalar equations, or a
family of them? The search was made before this file was read, then compared with it. The findings it led to are in
[FAMILY_REFEREE.md](FAMILY_REFEREE.md).

**Answer.** No work found has a second DSS solution of these equations, in any dimension. Nobody rules it out: Gundlach
(1995) calls a global search "desirable, but not possible with the present algorithm", and Hernanz (2026) writes "We do
not prove that it is the only solution with these properties".

### The closest works

| Work | Read | Has | Does not have |
|---|---|---|---|
| P. Bizoń, T. Chmaj, B. G. Schmidt, PRL 97, 131101 (2006), [gr-qc/0608102](https://arxiv.org/abs/gr-qc/0608102) | in full | 5D vacuum, triaxial: a second DSS solution, Δ₂ ≈ 0.395, rates 6.67 and 6.03. "it is tempting to conjecture that the critical DSS solution is a ground state of a countable family of DSS solutions with increasing number of unstable modes". Also: Gundlach's method "is not useful in searching for new solutions" (Introduction) | a scalar field; a third solution |
| C. R. Clark, G. L. Pimentel, [arXiv:2612.11914](https://arxiv.org/abs/2612.11914) and [2612.11918](https://arxiv.org/abs/2612.11918) (7 December 2026) | the second in full; the first by its statements on selection and the discrete family (Secs. 2 to 4) | perfect fluids at D = ∞. The sonic point moves into the center, the series in u grows like factorials, and "Requiring this jump to vanish selects the central density and restricts the possible spacetimes to be in a discrete family". The zeros of the n-th coefficient give the values. "Each successive higher central density branch examined beyond GRHA has one additional physical growing mode" (2612.11918, Summary). One growing mode, k₀ = 2, is the same at every root | a DSS solution; the higher branches themselves (announced) |
| S. L. Liebling, PRD 58, 084015 (1998), [gr-qc/9805043](https://arxiv.org/abs/gr-qc/9805043) | in full | a complex scalar field: for special data, "spiral", one tuned parameter reaches the CSS solution "despite the fact that it has more than one unstable mode" (abstract; Sec. III gives the reason: the data already suppress the other modes) | a real scalar field |
| E. W. Hirschmann, D. M. Eardley, PRD 52, 5850 (1995), [gr-qc/9506078](https://arxiv.org/abs/gr-qc/9506078) | Secs. VI, VII by search | that CSS solution has one real growing mode and a complex-conjugate pair, so three, as solution 2 has | |
| S. A. Hayward, CQG 17, 4021 (2000), [gr-qc/0004038](https://arxiv.org/abs/gr-qc/0004038) | Secs. I to V, VII | the static scale-invariant solution at D = 4 and its static perturbation k = 1 ± √3 i, "with echoing in ρ of period Δ = 2π/√3 = 3.62 . . . which is within about 5% of the value 3.44 obtained numerically by Choptuik" (Sec. IV) | the same in D dimensions, 4π/√(n(8 − n)) with n = D − 2, which R017 of [relations.csv](../relations.csv) compares with our steps without naming Hayward; a further DSS solution |
| C. Gundlach, PRL 75, 3214 (1995), [gr-qc/9507054](https://arxiv.org/abs/gr-qc/9507054) | in full | the count of free data, "we expect solutions to be locally unique, with a discrete spectrum"; "A global search for all solutions that may exist is desirable, but not possible with the present algorithm" | a second solution |
| X. Sun, *Choptuik critical solution as a fixed point of an evolution map, and its ℓ = 0 Floquet spectrum*, preprint, October 2026, [Zenodo](https://doi.org/10.5281/zenodo.23645466) | Secs. I to V; the rest by search | the state that an evolution on outgoing cones returns to minus itself after half a period, by Newton–Krylov iteration with Δ as an unknown, started from periods of 2.60 to 4.40; Δ = 3.445452403(4); one growing mode; the slowest decaying rate −0.895 ± 0.010 | another solution; D ≠ 4 |
| C. Ecker, F. Ecker, D. Grumiller, [arXiv:2611.07007](https://arxiv.org/abs/2611.07007) (4 November 2026) | in full up to the perturbation theory of the supplement | Δ(∞) ≈ 1.6439 from a fit on 160 ≤ D ≤ 200; "a second (singular) solution branch approaches the critical solution" at large D | a second regular solution |
| C. Ecker, F. Ecker, D. Grumiller, T. Jechtl, SciPost Phys. 20, 176 (2026), [arXiv:2602.10185](https://arxiv.org/abs/2602.10185) | Secs. 2, 4.1 and App. B in part | "In practice, only a single such solution exists"; "it turns out that for any D there exists a unique solution"; App. B: the singular branch at the light cone, (1 − x)^δ with δ growing with D | a search |
| C. Ecker, F. Ecker, D. Grumiller, PRL 136, 191401 (2026), [arXiv:2601.14358](https://arxiv.org/abs/2601.14358) | the section on the leading order and the outlook | "any periodic function β(τ) with any echoing period Δ solves our equations of motion"; "the numerical expectation that DSS solutions are unique at finite D" | isolated solutions |
| I. Glogić, D. Hilditch, D. Wallauch, [arXiv:2512.16623](https://arxiv.org/abs/2512.16623) | abstract, Sec. 1 to Theorem 1.3 | a countable family of DSS solutions of a wave-map equation, in closed form, the n-th of codimension n − 1 | gravity |
| M. Hernanz, technical report, December 2026, [alphaXiv](https://www.alphaxiv.org/abs/2612.choptuik-scalar-field-collapse) | abstract, parts of Secs. 1 and 7 | one growing mode at D = 4, with computer assistance | another solution |
| C. Gundlach, D. Hilditch, J. M. Martín-García, [arXiv:2507.07636](https://arxiv.org/abs/2507.07636) | searched for families, uniqueness and several growing modes | the families in print: CSS solutions of the σ-model, Yang–Mills, wave maps, the cubic wave equation and 2 + 1 dimensions; for DSS only the conjecture of Bizoń and others | |

**Opened, not closer:** F. Pretorius, arXiv:2612.21206 (vacuum, axisymmetric: bifurcation between approximately DSS
episodes; read to Sec. III). M. Cadiot, A. Ionescu, S. Palasek, arXiv:2610.06678 (DSS solutions of a defocusing wave
equation, by continuation from rotating solutions; Secs. 1, 3 by search). P. Bizoń, arXiv:2611.04861 (all excited
Yang–Mills solutions share the rate 5; abstract and Sec. 1). By abstract: S. Cicortas and I. Rodnianski,
arXiv:2612.15843; S.-H. Lai and W.-Y. Wen, arXiv:2610.04960; C.-H. Wu, arXiv:2610.20705; D. Bambague and others,
arXiv:2610.01964; Ó. Dias and others, arXiv:2610.22475; the Zenodo preprints 25566023 (Matuzas), 24226610 (exterior of
Choptuik's spacetime), 25795301 (Mehennaoui), 25582424 and 25547669 (Gonçalves, by search).

### What this file lacked or had wrong

- **Sun (2026) was missing.** It is the method of the fifth program, which [FLOW_PERIOD.md](FLOW_PERIOD.md) describes
  without a reference for the method.
- **Hayward's period 2π/√3** was missing from row R1 (addendum of 2026-12-31), which says "Linear perturbations only".
- **Liebling (1998)** was known from its abstract only ([NEAR_SECOND.md](NEAR_SECOND.md)). Read in full, it
  contradicts any sentence that a one-parameter family reaches only solutions with one growing mode.
- **Gundlach's sentence on a global search** was missing from row R2, which has the paper in full.
- **Clark and Pimentel's rule** was here and in [SELECTION_PRIOR.md](SELECTION_PRIOR.md), with a sentence for the
  papers, but the paper on the family does not have it.

### Searches

| Channel (2027-01-01 UTC) | What | Result |
|---|---|---|
| arXiv API | abstracts with "discretely self-similar", "discrete self-similarity", "critical collapse", "Choptuik"; "self-similar" in gr-qc and hep-th; all since June 2026 | the works above |
| arXiv API | DSS with family, countable or infinitely many; self-similar with excited or unstable modes; critical solutions of codimension two; echoing | the works above |
| INSPIRE | everything since March 2026 that cites Gundlach 1995 or 1997 (12 and 20 records) | as above |
| Zenodo API | "Choptuik"; "discretely self-similar"; "self-similar" with "Einstein-scalar" | Sun, Gonçalves, Matuzas and others; none with a second solution |
| GitHub | repositories on Choptuik, critical collapse, discrete self-similarity | none with a second solution |
| Web search, extended mode | eight queries on a second, excited or higher DSS solution, families, several growing modes, theses | none |

**Not covered:** alphaXiv has no search that was usable, Google Scholar was not opened, theses were searched on the web
only. Paid articles were read from their arXiv versions. No text addressed to an AI agent was seen.

## Addendum (2027-01-01, issue #1326): families of self-similar solutions, the kink instability and nonspherical evolutions

Read in their sources for the introduction of the paper on the family, after a review of the paper asked for them.

| Work | What it says | Cited for |
|---|---|---|
| Garfinkle 2001 (gr-qc/0008023) | closed CSS solutions of a massless scalar field with gravity in 2+1 dimensions, one for each integer | a family for the same matter |
| Garfinkle, Gundlach 2002 (gr-qc/0205107) | "the CSS background solution with index n has n-1 unstable (k>0) modes" | one growing mode more for each member |
| Hara, Koike, Adachi 1996 (gr-qc/9607010, a preprint without a journal reference) | "a series of self-similar solutions (specified by the number of zeros of V)" in a perfect fluid. Members 1, 3, 5 and 7 have 1, 4, 5 and 4 growing modes, and the count is not complete | a family with more growing modes, not "one more each" |
| Harada, Maeda 2001 (gr-qc/0101064) | "there is only a discrete set of solutions which are analytic at the sonic point". It names Ori and Piran (1990) for it | the discrete family in relativistic fluids |
| Maeda, Harada 2001 (gr-qc/0109095) | "each Hunter solution has the same number of unstable modes as the number of oscillations" | one more for each member, Newtonian fluid |
| Bizoń, Wasserman 2002 (gr-qc/0201046) | Theorem 1: for every n ≥ 0 an analytic self-similar wave map coupled to gravity with n oscillations | the proof of that family |
| Olabarrieta, Ventrella, Choptuik, Unruh 2007 (0708.0513) | a DSS critical solution for each angular number l, the period falls with l | DSS solutions for other matter |
| Ori, Piran 1988 (Mon. Not. R. Astron. Soc. 234, 821, read in full) | Newtonian isothermal collapse: the N-th derivative of a perturbation at the sonic point grows at (N + 1)V′ − N, Eq. (22). "This analysis does not imply, however, that a 'kink' will actually develop". Also: "only a discrete family of secondary-direction and saddle solutions" | the kink instability. It is 1 − a s of [KINK_RATE.md](KINK_RATE.md) with a = 1 − V′, s = N + 1. The introduction has the two inequalities for V′ the other way round than Sec. 5 |
| Harada, Maeda 2004 (gr-qc/0311014) | a jump in the second derivative at the similarity horizon of a CSS solution of this scalar field grows at 8πκ² − 1 | the kink instability. It is n/2 − a s of [KINK_RATE.md](KINK_RATE.md) at s = 2, with a = 1 − 4πκ² |
| Choptuik, Hirschmann, Liebling, Pretorius 2003 (gr-qc/0305003) | "indications of a growing, non-spherical mode", left open in the continuum limit | nonspherical evolutions at D = 4 |
| Baumgarte 2018 (1807.10342) | small deformations decay, large ones "become unstable and grow" | the same |

Not read: Ori and Piran (1990), Hunter (1977), Christodoulou (1994). The publishers' pages refused.

No work read has a second DSS solution of the Einstein equations with a real massless scalar field. Ecker, Ecker,
Grumiller and Jechtl (2602.10185, section 4.1) state that for any D there is a unique one.

## Addendum (2027-01-01, issue #1326): prior work for the paper on the reversals

Read for a short paper on the reversals of the field ([REVERSAL_FORMULA.md](REVERSAL_FORMULA.md),
[CENTER_POLE.md](CENTER_POLE.md)). It adds to the addendum of 2026-12-31. Page numbers are those of the PDF.

### Christodoulou's type k

| Row | Work | Read | What it has | What it lacks |
|---|---|---|---|---|
| P1 | **D. Christodoulou**, CPAM 46, 1131 (1993) | **not read**: no free copy found (the publisher answers 403; OpenAlex and Semantic Scholar list it as closed). Crossref and zbMATH records (Zbl 0853.35122) | By Christodoulou's own later summary (Ann. of Math. 149, 183, p. 184), bounded variation solutions, which "at each point in the center of symmetry" are "locally scale invariant" | by the two rows below, its explicit solutions have k = 0, so they cannot hold the reversal (*inferred*: the paper was not seen) |
| P2 | **I. Rodnianski, Y. Shlapentokh-Rothman**, arXiv:1912.08478 | Sec. 1.1 (pp. 6–9), pp. 19–22, text search of the rest | p. 7: "In Section 2 of [Chr93] Christodoulou analyzed a natural class of scale-invariant solutions and showed that it is possible to write them all down explicitly", scale-invariant being k = 0. Theorems 1.1 and 1.2 quote Chr94: "Let 0 < k² < 1/3". Its one comparison, p. 22: "the parameter κ as being (roughly) the analogue of k²/2" | the reversal, 1/(D − 1), that orbit, complex time. Vacuum, 3 + 1 |
| P3 | **Y. Shlapentokh-Rothman**, arXiv:2204.09891 | pp. 3, 6, 7, text search of the rest | p. 3: Christodoulou's construction relies on "a certain 'k-self-similarity' to a two dimensional autonomous system"; p. 6: shared "qualitative features" | any value of k²; the reversal, 1/(D − 1), complex time. Vacuum, 3 + 1 |
| P4 | **J. Singh**, arXiv:2210.11325 | Sec. 1.1, Theorem 3, App. A in part, text search of the rest | p. 5: "The case with k ≠ 0 does not lend itself to analytical expressions for the solution." p. 67: "we will work exclusively with k ∈ R+ satisfying k² ∈ (0, 1/3)". p. 67: "the so called scale-invariant solutions with k = 0 can be written down explicitly". p. 73: 2m/r near the past cone is k²/(1 + k²) + O(abs(z)^(1 − 3k²)), with "1 − 3k² > 0" used | the value k² = 1/3, the reversal, 1/(D − 1), complex time |

At D = 4 the reversal has k² = 1/3 and a closed form, so P4's sentence on k ≠ 0 is about the range that paper uses.

### Singularities at complex time of a computed solution

[CENTER_POLE.md](CENTER_POLE.md) section 3 reads the pole twice: from the Fourier coefficients and from a rational fit.

| Row | Work | Read | What it has | What it lacks |
|---|---|---|---|---|
| P5 | **C. Sulem, P.-L. Sulem, H. Frisch**, J. Comput. Phys. 50, 138 (1983) | **not read** (closed at the publisher, no repository copy by OpenAlex). Crossref record; P8 and P10 | The reading from the Fourier coefficients: "examination of the rate of decay of the Fourier coefficients" (P10, p. 6) gives the height and the power of the nearest singularity | not seen |
| P6 | **Y. Nakatsukasa, O. Sète, L. N. Trefethen**, SIAM J. Sci. Comput. 40, A1494 (2018), arXiv:1612.00337 | Abstract, introduction | The AAA algorithm. p. 1: rational approximation extracts "information about poles" beyond the set where the function is known | relativity |
| P7 | **P. M. Lushnikov, D. A. Silantyev, M. Siegel**, J. Nonlinear Sci. 31, 82 (2021), arXiv:2010.01201 | Abstract, pp. 24–25, 33–36 | AAA applied to computed blow-up solutions. p. 36: AAA "simply provides a set of poles" for a branch cut, which moves with the precision | relativity; the time variable |
| P8 | **Y. Nakatsukasa, L. N. Trefethen**, *Applications of AAA rational approximation*, Acta Numerica 35, 459 (2026), arXiv:2510.16237 | Sec. 6 in part, Sec. 14 in part, text search | p. 58: "use numerical analytic continuation to move from real to complex variables"; lists Sulem, Sulem and Frisch among the studies of complex singularities. Sec. 6: a branch point shows as a line of interlacing zeros and poles | relativity |

Two to cite: P5 for the reading from the Fourier coefficients and P6 for the rational fit. P8 is the third, if a
sentence on computed solutions of differential equations is wanted.

### The name of the point

The point of [CENTER_POLE.md](CENTER_POLE.md) has the leading term c/(ln T − u₀) and, beside it, a cut
x^((D−3)/(D−1)) (A + B ln x). For D > 3 the rest after the leading term goes to 0 there.

| Row | Work | Read | Its words for such a point |
|---|---|---|---|
| P9 | **D. Viswanath, S. Şahutoğlu**, SIAM Review 52, 294 (2010), arXiv:0901.4968 | pp. 1–3 | Lorenz system in complex time, leading term P/(t − t₀). Title: "complex singularities". p. 2: "of none these types" (pole, algebraic or logarithmic branch point) "but are given by psi series representations". p. 3: such singularities "were called pseudopoles by Hille" |
| P10 | **M. Fasondini, J. R. King, J. A. C. Weideman**, Nonlinearity 37, 105005 (2024), arXiv:2308.03452 | pp. 5–10, 25 | p. 8: the log term means "the singularity is actually a branch point. However, the double-pole nature of the dominant term in (9) significantly precedes this". p. 25: "movable logarithmic branch point singularities (which have the behaviour of second-order poles to leading order, however)". p. 9: "leading-order simple pole nature of the singularity" |

- **So:** call it a branch point, or a singularity, whose leading term is a simple pole. "Pole" alone is wrong
  for D > 3, since the point is not isolated. "Pseudopole" is used for integer powers with logarithms,
  which is not this case.
- **"Residue":** P10 uses it once for the coefficient of a 1/ζ term inside such an expansion (p. 8), which is not its
  leading term. No text read uses it for the leading term. It is safe if defined, as the coefficient of 1/(ln T − u₀):
  the rest vanishes at the point for D > 3, so that coefficient is the limit of the integral over a small circle.

### The homogeneous collapse beside the leading term

The leading term F → ∓1/√(D − 1) · 1/(ln T − u₀) is that of the isotropic Kasner solution with a massless scalar: in D
spacetime dimensions and with R_μν = ∂_μφ ∂_νφ, a ∝ t^(1/(D − 1)) and φ = q ln t with q² = (D − 2)/(D − 1). The field of
this repository is φ/√(2(D − 2)), which gives √2 dφ/d ln t = ±1/√(D − 1). The algebra is checked symbolically for
D = 4 to 9.

| Row | Work | Read | Has | Lacks |
|---|---|---|---|---|
| P11 | **T. Damour, M. Henneaux, A. D. Rendall, M. Weaver**, Ann. Henri Poincaré 3, 1049 (2002), [gr-qc/0202069](https://arxiv.org/abs/gr-qc/0202069) | Secs. 1, 2.2, 2.3, 4 | eq. (2.14), φ = A ln t + B, with Σp_a = 1 (2.17) and Σp_a² + A² = 1 (2.20), "the famous Kasner conditions when the dilaton is present" (PDF p.14); Sec. 4 takes them to any D ≥ 3 | the isotropic values are not written out (they follow); no self-similar solution, no complex time |
| P12 | **T. Damour, M. Henneaux, H. Nicolai**, Class. Quantum Grav. 20, R145 (2003), [hep-th/0212256](https://arxiv.org/abs/hep-th/0212256) | Sec. 3.2 | the D-dimensional diagonal Kasner solution with a dilaton: eqs. (3.24), (3.25), (3.27), (3.28); a review | the same |
| P13 | **V. A. Belinskii, I. M. Khalatnikov**, Sov. Phys. JETP 36, 591 (1973) | Sec. 2 (2027-01-02, from the journal's archive, e_036_04_0591.pdf) | by P11's reference [14], the D = 4 source for the scalar field; (2.6) to (2.9) as [CENTER_POLE.md](CENTER_POLE.md) quotes them, for a metric and a field that depend on time alone | D ≠ 4; complex time |

**To cite.** P11 for the exponent and the field's coefficient in D dimensions, with P13 as the D = 4 origin.

### Echoing solutions as long stays and passages

**Since 2024: none found.** No work found since 2024 describes a DSS solution of gravity with a scalar field as long
rests at a self-similar or static state with passages between them.

**Before 2024: the picture is known, in another model.** In the self-gravitating SU(2) σ-model at D = 4, the DSS
critical solution stays near the continuously self-similar (CSS) solution and near its negative in turn, and its period
diverges as the coupling η falls to about 0.17. The repository has P14 elsewhere
([matter/LITERATURE.md](../matter/LITERATURE.md), finding F1221 of [FINDINGS.md](../FINDINGS.md), and the paper in
`paper/lowd`). This file and the notes on the reversal did not have it.

| Row | Work | Read | Has | Lacks |
|---|---|---|---|---|
| P14 | **C. Lechner, J. Thornburg, S. Husa, P. C. Aichelburg**, PRD 65, 081501 (2002), [gr-qc/0112008](https://arxiv.org/abs/gr-qc/0112008) | in full | "episodic self-similarity": "φ ≈ +φ_CSS and φ ≈ −φ_CSS episodes always alternate". The period is Δ = 2T + T_turn, with T_turn "the time spent in the (nonlinear) turnover from one of ±φ_CSS to the other", and Δ = −(2/λ) ln(η − η_c) + const. A "global heteroclinic bifurcation" (pp. 2 to 4) | the massless scalar; D ≠ 4; a sequence of solutions at fixed coupling; the turnover in closed form |
| P15 | **P. C. Aichelburg, P. Bizoń, Z. Tabor**, CQG 23, S299 (2006), [gr-qc/0512136](https://arxiv.org/abs/gr-qc/0512136) | pp. 1 to 6 | confirms the divergence of Δ; calls it a "homoclinic loop bifurcation" and conjectures a Shil'nikov bifurcation (p. 6) | the same |
| P16 | **C. Gundlach, D. Hilditch, J. M. Martín-García**, [arXiv:2507.07636](https://arxiv.org/abs/2507.07636) | p. 16 | the review's account: "the overall DSS includes episodes of approximate CSS", of increasing length, and "the duration of the CSS epochs, and hence the overall DSS period Δ diverges" | nothing of it for the massless scalar |
| P17 | **R. H. Price, J. Pullin**, PRD 54, 3792 (1996), [gr-qc/9601009](https://arxiv.org/abs/gr-qc/9601009) | abstract, Sec. 1 | Choptuik's solution split into a "quiescent" and an "oscillatory" region with a moving "transition edge", each close to a flat-space scalar field | these are regions of spacetime, not successive stays; no higher solutions |

**So for the paper.** Do not present as new the picture of an echoing solution as two long stays, at a self-similar
state and at its negative, joined by a turnover. Cite P14 and P15 for it. What P14 to P16 do not have is the massless
scalar in any D, a sequence of solutions in one theory, and a turnover along an exact solution.

**Opened, not closer:** H. Yang and L. Zou, arXiv:2207.04373 (DSS as a limit cycle of the renormalization group; the
passage to CSS is in parameter space). F. Pretorius, arXiv:2612.21206 (vacuum: approximately DSS episodes between
bifurcations). J. Thornburg and others, gr-qc/0012043 (a two-page form of P14). C. Ecker and others,
arXiv:2611.07007, 2601.14358 and 2602.10185, searched for plateaus, static states and heteroclinic orbits, with no
passage on any.

### Searches of this addendum

| Channel (2027-01-01 UTC) | What | Result |
|---|---|---|
| Wiley, OpenAlex, Semantic Scholar, INSPIRE, Crossref, zbMATH | Christodoulou 1993 by DOI and title | records only; the publisher answers 403 and no open copy is listed |
| Web search, extended | the 1993 title with "pdf" | no copy |
| Web search, standard | the 1993 paper's scale-invariant solutions; the 1994 paper's "type k" | no copy of 1993 |
| Annals site, zbMATH | Christodoulou 1994 | record; read before (row R10) |
| Web search, standard; Crossref; OpenAlex | Sulem, Sulem, Frisch, a free copy | none |
| Crossref, arXiv API | records of the method and naming works | P5 to P10 |
| INSPIRE; journal archive (jetp.ras.ru) | Belinskii and Khalatnikov 1973 | record on INSPIRE; the archive did not answer |
| Web search, extended | DSS collapse as transitions between static or CSS states with long plateaus | nothing of that form |
| Web search, extended | higher DSS solutions with quasi-static phases, heteroclinic cycles, large echoing period | nothing of that form |
| arXiv API, since 2024 | "critical collapse", "discretely self-similar", "Choptuik" in abstracts (94 records), and with "static", "plateau", "limit cycle", "heteroclinic", "transition", "Kasner" | nothing of that form |
| INSPIRE, since 2024 | the same words; all that cites Choptuik 1993 (294) and Gundlach 1995 or 1997 (43) | nothing of that form |
| INSPIRE, since 2024 | all that cites P14 or P15 (5) | P16 and four others; none has such stays for the massless scalar |
| arXiv API, all years | "episodic self-similarity", "Shilnikov", "heteroclinic loop" | P14, and Lechner's thesis, gr-qc/0507009 (not read) |
| Web search, extended | "episodic self-similarity", heteroclinic loop in critical collapse | P14, P15, gr-qc/0012043; nothing newer |

The arXiv and INSPIRE records were screened by title and abstract with a list of words, not read one by one. A work
that describes the stays in other words could be missed. Google Scholar was not opened. No text addressed to an AI agent
was seen.

The queries behind the counts above, and the ids of their hits, are in folder `I1326-polelit-m3` of
[choptuik-large-d-raw2](https://github.com/nmoinvaz/choptuik-large-d-raw2) (e9c09059).

### Bibliography check

Checked in the form of [REF_CHECK.md](REF_CHECK.md). An OK is about the record, not about the work having been read.

| Key | Verdict | Finding and source |
|---|---|---|
| Christodoulou 1993 (CPAM 46, 1131–1220, doi:10.1002/cpa.3160460803) | OK, not read | Crossref |
| Christodoulou 1994 (Ann. Math. 140, 607–653, doi:10.2307/2118619) | OK | Crossref, zbMATH 0822.53066 |
| Brady 1995 (Phys. Rev. D 51, 4168–4176, doi:10.1103/PhysRevD.51.4168) | OK | Crossref, INSPIRE gr-qc/9409035 |
| Hayward 2000 (Class. Quantum Grav. 17, 4021–4030, doi:10.1088/0264-9381/17/19/304) | OK | INSPIRE gr-qc/0004038 |
| Shlapentokh-Rothman, arXiv:2204.09891 | OK as a preprint | arXiv API, INSPIRE: no journal reference in either |
| Sulem, Sulem, Frisch 1983 (J. Comput. Phys. 50, 138–161, doi:10.1016/0021-9991(83)90045-1) | OK, not read | Crossref |
| Nakatsukasa, Sète, Trefethen 2018 (SIAM J. Sci. Comput. 40, A1494–A1522, doi:10.1137/16M1106122) | OK | Crossref |
| Lushnikov, Silantyev, Siegel 2021 (J. Nonlinear Sci. 31, 82, doi:10.1007/s00332-021-09737-x) | OK | Crossref, arXiv:2010.01201 |
| Nakatsukasa, Trefethen 2026 (Acta Numerica 35, 459–601, doi:10.1017/S0962492925100263) | OK | Crossref, arXiv:2510.16237 |
| Viswanath, Şahutoğlu 2010 (SIAM Review 52, 294–314, doi:10.1137/090753474) | OK | Crossref, arXiv:0901.4968 |
| Fasondini, King, Weideman 2024 (Nonlinearity 37, 105005, doi:10.1088/1361-6544/ad700b) | OK | Crossref, arXiv:2308.03452 |
| Belinskii, Khalatnikov 1973 (Sov. Phys. JETP 36, 591–597) | OK, Sec. 2 read | INSPIRE |
| Damour, Henneaux, Rendall, Weaver 2002 (Ann. Henri Poincaré 3, 1049–1111, doi:10.1007/s000230200000) | OK | Crossref, INSPIRE gr-qc/0202069 |
| Damour, Henneaux, Nicolai 2003 (Class. Quantum Grav. 20, R145–R200, doi:10.1088/0264-9381/20/9/201) | OK | Crossref, arXiv:hep-th/0212256 |
| Lechner, Thornburg, Husa, Aichelburg 2002 (Phys. Rev. D 65, 081501, doi:10.1103/PhysRevD.65.081501) | OK | Crossref, INSPIRE gr-qc/0112008 |
| Aichelburg, Bizoń, Tabor 2006 (Class. Quantum Grav. 23, S299–S306, doi:10.1088/0264-9381/23/16/S01) | OK | Crossref, INSPIRE gr-qc/0512136 |
| Price, Pullin 1996 (Phys. Rev. D 54, 3792–3799, doi:10.1103/PhysRevD.54.3792) | OK | Crossref, arXiv:gr-qc/9601009 |

Singh and Rodnianski, Shlapentokh-Rothman (exterior) are already in REF_CHECK.md.

The footnote `[^brady]` of [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md) and [REVERSAL_CORE.md](REVERSAL_CORE.md) gives
another title. The records have *Self-similar scalar field collapse: naked singularities and critical behavior*, as the
bibliographies in `paper/` do.

## Addendum (2027-01-02, issue #1326): the law of one reversal in other fields

**Question.** Where does dg/dτ = (1 − g²)(s + g) already stand, and does somebody tie a self-similar collapse to the
switching of a magnet?

**Answer.** The same equation stands in three fields, two of them gravity with a scalar field: inside black holes (M1,
M2), in cosmology with an exponential potential (M3, M4), and for a magnet (M5). None of the works is about
self-similar or critical collapse in the parts read, and no source was found that ties such a collapse to a magnet. The
search was not exhaustive. Any cubic with three real zeros, between two neighboring ones, takes this form after a linear
change of the variable and the clock, with one number s. So the shared equation alone shows no physical relation.

| Row | Work | Read | What it has | What it lacks |
|---|---|---|---|---|
| M1 | **S. A. Hartnoll, G. T. Horowitz, J. Kruthoff, J. E. Santos**, *Diving into a holographic superconductor*, arXiv:2008.12786 | Sec. 4.5, Eqs. (28) to (37) | "Kasner inversion": a scalar field and an electric field inside a black hole with flat horizon, D = 4. Eq. (32) is the closed solution of ψ from α₀ to 1/α₀. It obeys dψ/d ln z = −ψ(ψ − α₀)(ψ − 1/α₀) (*checked numerically at 30 digits*), the law of the reversal with ψ = (g + s)/√n, α₀² = (s − 1)/(s + 1), ln z = nτ (*checked symbolically*). So w = −2 ln α₀ | self-similar collapse; a field that reverses (ψ keeps its sign); α₀ is free there and fixed by D here |
| M2 | **W. Li, M. Van de Moortel**, *Kasner bounces and fluctuating collapse inside hairy black holes with charged matter*, arXiv:2302.00046; **W. Li**, arXiv:2304.04802 | Eqs. (1.31), (3.19), (8.6) and Sec. 1.5; of the second the page on the inversion | spherical symmetry, charged scalar field: dΨ/dR = −Ψ(Ψ − α)(Ψ − 1/α) + F, R = ln(r₋/r), F proved small; α unstable, 1/α stable | the same |
| M3 | **E. Dudas, N. Kitazawa, A. Sagnotti**, *On climbing scalars in string theory*, arXiv:1009.0874 | Secs. 1, 2.1 | a scalar with the potential e^{2γϕ} in an expanding flat universe of any D, Eqs. (2.6), (2.9). With v = ϕ̇/ȧ: dv/da = −(1 − v²)(v + γ) (*checked symbolically*), the law with s = γ, τ = −a. For γ > 1 the field climbs, turns once and descends, in closed form, Eq. (2.15). They credit J. G. Russo, hep-th/0403010 (abstract and introduction read), for the solutions | collapse from a center; self-similarity |
| M4 | **E. J. Copeland, A. R. Liddle, D. Wands**, [gr-qc/9711068](https://arxiv.org/abs/gr-qc/9711068) | Eqs. (5) to (10), Table I | D = 4, Eq. (6). Without a fluid x² + y² = 1 and dx/dN = (1 − x²)(λ√(3/2) − 3x) (*inferred* from Eq. (6), *checked symbolically*): the law with g = −x, s = λ/√6, τ = −3N. No fixed point between x = ±1 for λ² > 6 | the same; the reduced equation is not written there in the parts read |
| M5 | **Ya. B. Bazaliy**, arXiv:1106.4002 | Appendix D | the magnet: θ̇ = −α(ω₀ cos θ + h) sin θ and its switching time. He credits R. Kikuchi, J. Appl. Phys. 27, 1352 (1956), for no field and Uesaka et al., Phys. Stat. Solidi 189, 1023 (2002), for any field along the axis (neither read) | gravity |

**Zhao's system and the exact reversal.** Read for row R3. Zhao's (2.11) to (2.13) hold for any shift k and any
dimension. The exact reversal satisfies (2.11), (2.12) and (2.14) at k² = (D − 2)/(D − 1) to 10⁻³⁰ at D = 4, 5 and 7 (z
taken from (2.13); control k² = 1/2 at D = 4 misses by 0.1), and joins his two fixed points (2.17). He does not write
that orbit. He calls the fixed points "conformally flat"; do not repeat it, a flat plane times a sphere is not.

| Channel | Query | Result |
|---|---|---|
| WebSearch, extended | self-similar collapse of a scalar field and the switching of a magnet, Landau-Lifshitz | none that ties the two |
| WebSearch, extended | passage between kinetic states of a scalar with an exponential potential | M3 and relatives |
| WebSearch, extended | self-similar collapse and cosmology with an exponential potential, static solution joined to its time reverse | Coley and He, CQG 19, 3901 (2002): two fields with exponential potentials, orbits from static to static models, no closed form in the abstract. Abstract read, the paper **not read** (closed) |
| WebSearch | reversal along a null cone, Kasner inversion, echoing | M2; none with an echoing solution |

**Records** (arXiv, 2027-01-02): M1 is SciPost Phys. 10, 009 (2021). M2 is Ann. PDE 11, 3 (2025); W. Li alone is Ann.
PDE 11, no. 1 (2025). M3 is Phys. Lett. B 694, 80 (2010). M5 has the DOI 10.1063/1.3639305.

## Addendum, 2027-01-02: the exponent at the light cone and the static solution

For Secs. I, II and VI of [paper/reversal](../paper/reversal/main.tex). The first three works have rows above; these add
what was read for the part of a field that is not analytic on the past light cone.

| Work | Read | What it has | What it lacks |
|---|---|---|---|
| **C. Ecker et al.**, arXiv:2602.10185 (v2) | Secs. 2.4 (end), 4.1, App. B up to Eq. (157), 2027-01-02 | Sec. 4.1: "As in D = 4, it turns out that for any D there exists a unique solution for a specific value of the echoing period ∆"; Sec. 2: "In practice, only a single such solution exists". D from 3.05 to 5.5. **App. B, Eq. (156): the exponent of the singular branch at the cone**, equal to p − 1 with p = (D − 2)Δ/(4W) | a search for other solutions; higher solutions; the area |
| **C. Ecker, F. Ecker, D. Grumiller**, arXiv:2611.07007 | the supplement on the singular branch, 2027-01-02 | the same exponent as (D − 4 + f)/(2 − f); "a unique solution" of their system; the second branch is singular at the cone, no further DSS solution | the same |
| **C. Ecker, F. Ecker, D. Grumiller**, arXiv:2601.14358 | the leading order, Eq. (20), outlook, 2027-01-02 | "an infinite family": at leading order in 1/D any periodic function with any period; the next order ties the period to its shape; "the numerical expectation that DSS solutions are unique at finite D" | isolated solutions at finite D; static stays |
| **A. Banijamali, B. Fazlpour, V. Faraoni**, *Wyman's "other" scalar field solution, Sultana's generalization, and their Brans-Dicke and R² relatives*, arXiv:1905.07023 | Secs. I, II to Eq. (2.8) | **the static solution at D = 4, in areal form**: ds² = −κr²dt² + 2dr² + r²dΩ², φ = φ₀t, Eqs. (1.1), (1.2), ascribed to Wyman 1981. It is Hayward's ds² = e^{2ρ}(2dρ² − 2dτ² + dΩ²) with r = e^ρ and another unit of t | self-similarity; its time reverse; D ≠ 4 |
| **M. Wyman**, *Static spherically symmetric scalar fields in general relativity*, Phys. Rev. D 24, 839 (1981), doi:10.1103/PhysRevD.24.839 | **not read**; record at Crossref; through 1905.07023 | the first place named for the static solution | (unread) |

The factor e^(−W) by which the distance from the cone shrinks in half a period is known too: it is e^(−2πμ) in Eq. (3)
of arXiv:2611.07007, after Reiterer and Trubowitz (both sides give 1.0575046 for solution 1 at D = 4). Not found in
these works: the odd multiples of π/W in the imaginary part, which come from φ → −φ, and the growth of the power with
the number of the solution.
