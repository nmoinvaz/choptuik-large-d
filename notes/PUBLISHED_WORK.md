# Our values against published work, point by point

Moved verbatim from README.md on 2026-12-21, where it stood under "Relation to published work"; the README keeps a
table of the comparisons and links here. The comparison with Ecker, Ecker & Grumiller's next-to-leading-order
condition is in [LARGE_D.md](../LARGE_D.md#relation-to-ecker-ecker--grumiller). Every published value is set against
ours in [`hp/data/delta_published_compare.csv`](../hp/data/delta_published_compare.csv).

This comes from a literature search (October 2026). The references are in
[Further references](#further-references) and in the README's footnotes.

- **D = 4.** The published values are Δ = 3.445452402(3) (Martín-García & Gundlach, PRD 68, 024011 (2003); see also
  Gundlach, PRD 55, 695 (1997)) and γ = 0.373961 ± 10⁻⁶ (Ecker, Ecker, Grumiller & Jechtl 2026, who also give Δ =
  3.445453). The formula's 3.4454524 and 0.3739610 agree to about 10⁻⁸ and 10⁻⁷. The double-double solver gives Δ =
  3.4454524022278213499715 at M = 192 τ points on 15 shooting nodes. The changes from M = 80 to 96, 128, 160 and 192 are
  −1.3×10⁻¹¹, −9.0×10⁻¹⁴, −2.8×10⁻¹⁸ and +1.1×10⁻²², and the last is the error estimate, an estimator and not a bound
  (`hp/data/lowD_highM/lift_D4_points.jsonl`).
- **The maximum below D = 4.** Ecker et al. 2026, Eq. (70), give D = 3.755726 ± 10⁻⁶, Δ = 3.466772 ± 10⁻⁶. The
  double-double points here give D = 3.755725, Δ = 3.46677169, in agreement within their ±10⁻⁶.
- **D = 5: a resolution effect in the published value.** Ecker et al. 2026 give Δ = 3.22176, γ = 0.41322, which are
  5.8×10⁻⁵ and 9.3×10⁻⁵ above the values here.
  - Our Δ(5) = 3.2217019446 comes from two independent codes, which agree to 2×10⁻¹⁰ (`hp/compare/dd_D5.py`, log in
    `hp/compare/dd_D5.log`). They are the f64 solver at 31, 39 and 47 Fourier modes, extrapolated geometrically in the
    mode count (3.221701945 ± 7×10⁻¹¹, the size of that extrapolation step, an estimate and not a bound,
    `solver/data_all.py`), and the double-double solver at M = 48 and 64 collocation points (3.22170194461806,
    3.22170194462672), which agree with each other to 10⁻¹¹. The f64 value lies 1.5×10⁻¹⁰ above the M = 64 value,
    about twice its estimate.
  - Their published data ([github.com/EckerChristian/CriticalSpacetimeCrystal](https://github.com/EckerChristian/CriticalSpacetimeCrystal), compared by `python3 hp/compare/cmp_ecker.py ../ecc` on the clone above) show their D = 5 value still moving by −1.66×10⁻⁴ between 256 and 512 modes, toward ours. That is in the range above D ≈ 4.8 where their paper notes that the light-cone expansion order has to be increased.
  - Their offset from our values grows smoothly with D, from 2.7×10⁻⁷ at D = 4 to 5×10⁻⁴ at D = 5.5. The first is within
    their stated ±10⁻⁶, and ours matches Martín-García & Gundlach to 7×10⁻⁹ there.
  - Their γ list has no points for 4.79 < D < 5.49, the range where they report that their perturbation method fails. So
    their γ(5) is not a direct computation in the published data. Ours, 0.41312694 (stable to 10⁻⁷ across resolutions),
    agrees with Bland & Kunstatter's 0.4131 ± 0.0001.
  - There is no difference of convention, since at D = 3.7 the two agree to 8×10⁻⁸.
- **Below D = 4.** The double-double solver gives Δ(3.7) = 3.46520048 ± 3×10⁻⁸ and γ(3.7) = 0.34865019 ± 8×10⁻⁸,
  converged in the τ resolution (48, 64 and 80 points) and in the node layout ([notes/LOW_D.md](LOW_D.md)). Its
  first node is moved to x = 0.005 and its last to 0.8, because the series there converge ever more slowly as D falls.
  Ecker et al. (2026) give 3.4652005 and 0.3486503 there. The f64 points below D = 4 (47 Fourier modes) are 2–5×10⁻⁶
  high in Δ. At D = 3.5 the double-double solver gives γ = 0.3223856, which moves by 3.8×10⁻⁹ from M = 96 to 128 in τ,
  in agreement with Ecker et al.'s 0.32239 and not with Bland et al.'s 0.349 ± 0.003. The modes needed grow from about
  73 at D = 4 to about 110 at 3.5 and several hundred near 3.05. At D = 3 the scalar decouples from gravity in these
  equations, so the family cannot reach a regular D = 3 limit.
- **Large D.** Ecker, Ecker & Grumiller (2026) and Ecker et al. (2026) conjecture Δ → 0 as D → ∞. Bland's 2007 PhD
  thesis (University of Manitoba) hypothesizes Δ∞ = 5/2, which the data exclude (Δ(14) = 2.29 and decreasing). The
  double-double points give a finite Δ∞ ([The formula](../README.md#the-formula)) if Δ is analytic in 1/D. Up to D = 61
  they show no sign of a turn toward 0, but they cannot exclude non-analytic behaviour beyond the data. γ∞ = 1/2 agrees
  with the conjectures there, and it is not new.
- **Earlier formulas.** No earlier formula for Δ(D) was found ([notes/LIT_REVIEW.md](LIT_REVIEW.md), addendum).
  - For γ, Bland et al. (2005) fitted γ ≈ 0.466(1 − e^{−0.408 D}) on 3.5 ≤ D ≤ 14, a different form whose limit, 0.466,
    is not 1/2.
  - Sorkin and Oren (2005) read their D ≤ 11 values as γ reaching a maximum and Δ a minimum around D = 11–13. The points
    here show neither, as Δ decreases and γ increases monotonically to D = 61.
  - Emparan and Herzog's review fits the published values by γ ≈ ½(1 − 1/D) (RMP 92, 045005 (2020), Sec. X.3). At D =
    20–60 it misses the values here by 1.3–3.1×10⁻³, and its large-D deficit, 1/(2D), is two-thirds of the computed
    0.758/(D − 2) (raw `I200-mac/identity_check.py`, #200).
  - Taves and Kunstatter (2011) give values for D = 4–8 without a formula.
  - Kol's 2π/Δ = √((10 − D)/(D − 2)) (2005) is for the black-string merger, not for scalar collapse.
  - The rational formula here is an empirical fit, a ratio of polynomials with 11 fitted coefficients for Δ and 9 for γ,
    not a law derived from the equations. What it adds is one function for all D ≥ 4 that matches the points to their
    precision and predicts the double-double points it never saw up to D = 61.
- **The large-D theory.**
  - Ecker, Ecker & Grumiller 2026 already have that at leading order any periodic profile with any period solves the
    equations (Proposition 1).
  - Donninger (2008) analysed the free wave equation in similarity coordinates in 3+1, which contains the D = 4 case of
    Proposition 2. Its light-cone coefficient follows from Gauss's connection formula once the mode equation is
    recognised as hypergeometric.
  - Proposition 4 is an instance of standard late-order (Dingle) analysis.
  - The inner equations are, up to a change of variables, Rozali and Way's leading-order large-D system (2018), whose
    heat-equation character they noted. Proposition 5 is the discretely self-similar counterpart of their estimate γ =
    1/2.
  - Ecker, Ecker & Grumiller's next-to-leading-order condition is discussed in
    [LARGE_D.md](../LARGE_D.md#relation-to-ecker-ecker--grumiller).

## Further references

Cited in the README or the notes without a footnote there:

- B. Kol, *Choptuik scaling and the merger transition*, JHEP 10 (2006) 017,
  [hep-th/0502033](https://arxiv.org/abs/hep-th/0502033).
- S.-H. Lai and W.-Y. Wen, *Polyakov backreaction in large D discretely self-similar collapse*,
  [arXiv:2610.04960](https://arxiv.org/abs/2610.04960).
- R. Emparan and C. P. Herzog, *The large D limit of Einstein's equations*, RMP 92, 045005 (2020),
  [arXiv:2003.11394](https://arxiv.org/abs/2003.11394).
- NIST Digital Library of Mathematical Functions, §2.11 and §13.7 ([dlmf.nist.gov](https://dlmf.nist.gov)).
