# Review of the paper on the family of solutions, as a referee would write it (#1326)

Written by Claude under Nathan Moinvaziri's direction. The paper is [paper/family](../paper/family/main.tex) at commit
b51ddd48e, 10 pages. The prior work read for it is in [LIT_REVIEW.md](LIT_REVIEW.md), addendum of 2027-01-01. The
checks are `solver/newmath/family_referee.py`.

**Verdict.**

1. **The main result was not found in print.** No work read or found has a second discretely self-similar (DSS) solution
   of the Einstein-scalar equations, in any dimension. The closest are Bizoń, Chmaj and Schmidt (a second DSS solution
   in five-dimensional vacuum, and the conjecture of a countable family), and Clark and Pimentel (further continuously
   self-similar solutions of a fluid at D = ∞, one more growing mode each).
2. **The solutions at D = 4 are right** (*numerical evidence*). A program written for this review evolves the stored
   solutions 1 to 6 over half a period. The median miss falls 13 to 123 times with every four more points per domain. It
   gives the growth rates of Table V to all printed digits.
3. **Five things must change before submission** (findings 1 to 5): one claim is false as worded, two omissions concern
   prior work and the range of the scaling law, one table rests on a formula that is not printed, and six references do
   not exist yet.

The diffs below replace exact strings of `main.tex`. Applied together they compile, and the paper stays at 10 pages.

## 1. Must fix

**Finding 1. A one-parameter family can reach a solution with three growing modes** (abstract, pages 4 and 7). Liebling
(Phys. Rev. D 58, 084015) tuned one parameter and reached a CSS solution of a complex scalar field with three growing
modes. His data are special: they already suppress the other two. In the same way, data in which two of the three modes
are already absent would reach solution 2. The statement is true for generic families. The abstract also rests it on the
count at D = ∞ alone, while the count at D = 4 is now there.

```diff
- growing spherical modes for $k\le\Nmodes$. By this count only Choptuik's among them can be the critical solution of a one-parameter family of spherical data.
+ growing spherical modes for $k\le\Nmodes$, and at $D=4$ for $k\le5$. Among these only Choptuik's can be the critical solution of a generic one-parameter family of spherical data.
```

```diff
- so none of them is reached by tuning one parameter.
+ so tuning one parameter of generic data reaches none of them.
```

```diff
- A one-parameter family of spherical initial data can therefore reach only a solution with one growing mode.
+ A generic one-parameter family of spherical initial data can therefore reach only a solution with one growing mode. Special families can reach others: with one tuned parameter Liebling reached a CSS solution of a complex scalar field that has three growing modes~\cite{HirschmannEardley1995,Liebling1998}.
```

```diff
+ \bibitem{HirschmannEardley1995} E. W. Hirschmann and D. M. Eardley, Critical exponents and stability at the black hole threshold for a complex scalar field, Phys.\ Rev.\ D \textbf{52}, 5850 (1995), arXiv:gr-qc/9506078.
+ \bibitem{Liebling1998} S. L. Liebling, Multiply unstable black hole critical solutions, Phys.\ Rev.\ D \textbf{58}, 084015 (1998), arXiv:gr-qc/9805043.
```

**Finding 2. The selection rule at D = ∞ is Clark and Pimentel's too** (pages 2 and 5). They expand a self-similar fluid
at large D, where the sonic point moves into the center. The series then grows like factorials for a general central
density. They require that this growth vanishes and solve "the next coefficient is zero" at rising order
(arXiv:2612.11914, Secs. 2.2 and 3.2; arXiv:2612.11918, Eqs. (14) to (17)). That is the paper's rule with one real
unknown. The paper cites them for the fluid only. [SELECTION_PRIOR.md](SELECTION_PRIOR.md) proposes such a sentence; it
did not reach this paper.

```diff
- We require that it converges, and this selects the periods (Fig.~\ref{fig:select}, top).
+ We require that it converges, and this selects the periods (Fig.~\ref{fig:select}, top). Clark and Pimentel select the CSS solutions of perfect fluids at large $D$ by the same requirement~\cite{ClarkPimentel2026a}.
```

```diff
- Perfect fluids at $D=\infty$ have a discrete family of CSS solutions too~\cite{ClarkPimentel2026b}, and so does the scalar field~\cite{echofree}.
+ Perfect fluids at $D=\infty$ have a discrete family of CSS solutions too~\cite{ClarkPimentel2026a}. Each higher one examined has one more growing mode~\cite{ClarkPimentel2026b}. The scalar field also has such a family~\cite{echofree}.
```

```diff
- known from viscous fingering and crystal growth~\cite{KruskalSegur1991,Chapman1999}.
+ known from viscous fingering and crystal growth~\cite{KruskalSegur1991,Chapman1999} and from the collapse of perfect fluids~\cite{ClarkPimentel2026a}.
```

```diff
+ \bibitem{ClarkPimentel2026a} C. R. Clark and G. L. Pimentel, To infinity and beyond: The perfect fluid critical spacetime, arXiv:2612.11914 (2026).
```

**Finding 3. The scaling law does not hold at D = 4, and the paper does not say so** (pages 4 to 6, Fig. 5). Solutions 2
to 5 at D = 4 have k/(D − 2) = 1 to 2.5. Figure 5 ends near 1.1. The text says that the law's large-k/n limit makes the
periods equally spaced and leaves the reader to compare. The law computed again from App. A:

| D | solved steps, 2–3, 3–4, 4–5 | steps of F | limit 16/n^(3/2) | limit over the last step | solution 5: solved, from F |
|---|---|---|---|---|---|
| 4 | 3.629, 3.687, 3.677 | 4.72, 5.04, 5.24 | 5.657 | +54 % | 18.69, 32.72 |
| 5 | 2.623, 2.628, 2.650 | 2.33, 2.53, 2.67 | 3.079 | +16 % | 13.82, 19.68 |
| 6 | 1.848, 1.875, 1.896 | 1.37, 1.53, 1.63 | 2.000 | +5 % | 10.47, 14.17 |
| 12 | 0.494, 0.485, 0.480 | 0.02, 0.20, 0.28 | 0.506 | +5 % | 4.36, 6.09 |

```diff
- For high members the echoing period obeys a scaling law,
+ For high members in high dimensions the echoing period obeys a scaling law,
```

```diff
- The scaling law of Sec.~\ref{sec:law} at leading order does not give this, since its function $F$ is curved there.
+ The scaling law of Sec.~\ref{sec:law} does not explain this. At leading order its steps are unequal, too small for $D\ge6$ and too large at $D=4$.
```

```diff
- In the second limit $F$ is linear, and the periods at a fixed dimension are equally spaced.
+ In the second limit $F$ is linear, and the law gives equally spaced periods at a fixed dimension, $16/n^{3/2}$ apart. The computed step from solution 4 to 5 is smaller than this by $5\%$ at $D=6$ and by $35\%$ at $D=4$.
```

```diff
- The scaling law fails for low solutions and for large $k/n$.
+ The scaling law fails for low solutions and for large $k/n$. It does not apply at $D=4$, where solutions 2 to 5 have $k/n=1$ to $2.5$: for solution 5 the leading order gives $32.7$ instead of $18.7$.
```

```diff
- Circle: its minimum.}
+ Circle: its minimum. Solutions 2 to 5 at $D=4$ lie outside the plot, at $k/(D-2)=1$ to $2.5$.}
```

**Finding 4. Table III rests on a formula that the paper does not print** (page 9). Appendix A names a script. A referee
cannot repeat the table, and it is the only test of the law that was written down in advance. The formula in the paper's
own symbols is below. It was programmed again from these lines alone and gives all ten entries of Table III within 0.01
%.

```diff
- \emph{Next-to-leading order.} It contains the first harmonic of the perturbation and its exact form outside the light cone, a hypergeometric function (\file{solver/inner_conv/limit_next.py}).
+ \emph{Next-to-leading order.} The first harmonic of the perturbation adds $i\omega/(S-mC^2)$ to the right side of Eq.~\eqref{eq:exponent}. Outside the light cone the perturbation is a hypergeometric function, whose connection formula gives Gamma functions. With $C_\infty=C(\infty)$ and
+ \begin{equation}
+  J=\lim_{R\to\infty}\Bigl[\int_{-S_0}^{R}\frac{dS}{S-mC^2}-\ln\frac{R}{mC_\infty^2}\Bigr]
+ \end{equation}
+ on the same path as $I$, the two conditions are
+ \begin{gather}
+  \mathrm{Re}\,L=a_k,\qquad \mathrm{Im}\,L=2\pi\,[k+b(\omega)],\\
+  L=-\omega^2I-i\omega J+\tfrac{\pi\omega}2\nonumber\\
+  \quad{}-i\,\mathrm{Im}\ln\bigl[2^{i\omega}\,\Gamma(\tfrac{n+1}2+i\omega)\,\Gamma(-i\omega)\bigr] .\nonumber
+ \end{gather}
+ The constants $a_k$ and $b(\omega_k)$ are the values at the solutions of $D=\infty$, and $b$ is interpolated in $\omega$.
```

**Finding 5. Six references are papers that no referee can read** ([echofree], [math], [physics], [lowd], [light],
[reversal]). The paper uses them for results, not for background: the derivation of its variables, the meaning of D = ∞,
the existence of a formal series for every period, two "proved" mode counts, the equivalence with a test field, the
exact solution of Eq. (9) and the growing nonspherical mode below D = 3.973. "Others study" also reads as other authors.
Post at least [math] and [echofree] first, and cite the repository by a commit or an archived DOI. If that is not
possible, move what is used into an appendix and take the other claims out.

```diff
- Others study Choptuik's solution at every dimension~\cite{physics}, close to $D=3$~\cite{lowd} and under nonspherical perturbations~\cite{light}.
+ Further papers in preparation study Choptuik's solution at every dimension~\cite{physics}, close to $D=3$~\cite{lowd} and under nonspherical perturbations~\cite{light}.
```

## 2. Should fix

**Finding 6. The fifth program's method is published** (page 8). Sun finds Choptuik's solution as "the state that a
standard null-coordinate evolution code returns to minus itself after half a period", by Newton's method with Δ as an
unknown (October 2026). The paper describes its fifth program in nearly these words.

```diff
- looks for a profile that returns as its negative after half a period. The first two
+ looks for a profile that returns as its negative after half a period. Sun computed Choptuik's solution in this way~\cite{Sun2026}. The first two
```

```diff
+ \bibitem{Sun2026} X. Sun, Choptuik critical solution as a fixed point of an evolution map, and its $\ell=0$ Floquet spectrum, preprint (2026), \url{https://doi.org/10.5281/zenodo.23645466}.
```

**Finding 7. Hayward's paper is missing** (pages 3 and 4). At D = 4 he describes the same static solution and finds that
a static perturbation of it is periodic in ln r with Δ = 2π/√3 = 3.63, which he compares with Choptuik's 3.44. The steps
between the paper's periods at D = 4 are 3.63 to 3.69. Any reader who knows his paper will take that for the
explanation. It is not: in D dimensions that period is 4π/√(n(8 − n)), which is 3.24 at D = 5 and 3.14 at D = 6, against
steps of 2.63 and 1.88 (`static`; R017 of [relations.csv](../relations.csv) has the
comparison, without Hayward). Say so. The static solution at D = 4 is Wyman's (1981), as Ref. [23] itself states.

```diff
- and a scalar field linear in the static time~\cite{FranzinSmolic2021}. The higher
+ and a scalar field linear in the static time~\cite{Wyman1981,FranzinSmolic2021}. The higher
```

```diff
- We have no explanation for either.
+ We have no explanation for either. At $D=4$ the steps, $3.63$ to $3.69$, are close to $2\pi/\sqrt3=3.63$, the period that Hayward found for a perturbation of the static solution of Ref.~\cite{FranzinSmolic2021} and compared with Choptuik's~\cite{Hayward2000}. In other dimensions this fails: at $D=6$ that perturbation has the period $3.14$, and the steps are $1.85$ to $1.90$.
```

```diff
+ \bibitem{Wyman1981} M. Wyman, Static spherically symmetric scalar fields in general relativity, Phys.\ Rev.\ D \textbf{24}, 839 (1981).
+ \bibitem{Hayward2000} S. A. Hayward, An extreme critical space-time: echoing and black-hole perturbations, Class.\ Quantum Grav.\ \textbf{17}, 4021 (2000), arXiv:gr-qc/0004038.
```

**Finding 8. "We have no explanation" is out of date** (pages 4 and 7). [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md) has one
of the two relations that would fix the spacing, and with the solved rate at the center it gives the step to 0.5 % at D
= 4. [GROWTH_LOW_D.md](GROWTH_LOW_D.md), section 5, has a formal reason why each further solution adds two modes. The
repository is cited, so a referee can find both. Two sentences with their status would do; they need the author's
choice.

**Finding 9. Δ(∞) = 1.6439 was published before** (page 3). Ecker, Ecker and Grumiller (arXiv:2611.07007, Eq. (9))
extrapolated it from D ≤ 200. Table I gives 1.643893745 without naming them.

```diff
- Choptuik's solution has the smallest and is solution 1.
+ Choptuik's solution has the smallest and is solution 1. Ecker, Ecker and Grumiller had found its period at $D=\infty$, $1.6439$, by extrapolation from $D\le200$~\cite{EckerEckerGrumiller2026b}.
```

**Finding 10. Two questions every expert will ask at D = 4 have no answer in the text** (page 4). First: is solution 2
the singular branch that Ecker and others describe at the light cone (arXiv:2602.10185, App. B)? It is not, since both
programs use power series there. Second: may there be solutions outside the family? [FLOW_PERIOD.md](FLOW_PERIOD.md),
section 4, says that nobody looked.

**Correction, 2027-01-02.** "It is not" and the proposed "excludes" say too much: a truncated power series can contain a
small part of a singular solution (arXiv:2602.10185, App. B). The tests against it are starts with another period, which
return, and more powers at the cone: with 50, 60 and 64 of them the periods of solutions 1 to 5 change by less than
10⁻⁹, and that of solution 6 by 2.2×10⁻⁸ at most, where the grid changed too.

```diff
- Solution 5 comes from one of them, on three grids.
+ Solution 5 comes from one of them, on three grids. Both programs expand the solution in powers at the light cone. This excludes the singular solutions that the equations allow there~\cite{EckerEtAl2026}. We did not search at $D=4$ for solutions outside this family.
```

**Finding 11. The new count of growing modes: right, but three facts are missing** (page 7, Table V). (a) Which
perturbations: those with the field's own symmetry and those without it. All growing modes have it. (b) "Very slow
growth" has no number. (c) Solution 2's rates are in no table, though the text counts them. The third program also
solves the same form of the equations as the program that found solution 5, so the two are not independent, and a
coarser third grid gives 0.438 in place of 0.418 for the slowest mode. The second diff is for `values.tex`, which
`make_values.py` writes.

```diff
- A third program linearizes the evolution inside the past light cone and finds all rates at once, complex ones included, except those of very slow growth. At $D=4$ it gives three, five, seven and nine growing modes for solutions 2 to 5, all with real rates. Two grids agree on each of them.
+ A third program linearizes the evolution inside the past light cone. It finds all rates above about $0.2$ at once, real and complex, for perturbations that change sign after half a period and for those that do not. At $D=4$ it gives three, five, seven and nine growing modes for solutions 2 to 5. All have real rates and change sign after half a period, and two grids agree on each to $10^{-5}$.
```

```diff
  \newcommand{\tabrates}{%
+ 1 & 4 & $2.67$ \\
+ 2 & 4 & $1.11$, $1.76$, $2.88$ \\
```

**Finding 12. The open question is quoted from the wrong place** (page 1). Gundlach's letter of 1995 says it better than
"Locally it is unique": "A global search for all solutions that may exist is desirable, but not possible with the
present algorithm." The sentence on 782 works "by title and abstract only" tells a referee that the search was shallow.

```diff
- Gundlach constructed one and added: ``Locally it is unique.'' Ecker,
+ Gundlach constructed one, which is locally unique. He called a global search ``desirable, but not possible with the present algorithm''~\cite{Gundlach1995}. Ecker,
```

```diff
- A search of 782 works that cite the papers closest to ours, most of them by title and abstract only, found no second DSS solution of these equations~\cite{repo}.
+ We found no second DSS solution of these equations in the literature. Reference~\cite{repo} lists what we searched.
```

```diff
+ \bibitem{Gundlach1995} C. Gundlach, The Choptuik spacetime as an eigenvalue problem, Phys.\ Rev.\ Lett.\ \textbf{75}, 3214 (1995), arXiv:gr-qc/9507054.
```

**Finding 13. The continuum at large D is wider than stated** (page 1). "any periodic function β(τ) with any echoing
period Δ solves our equations of motion" (arXiv:2601.14358).

```diff
- one for every period~\cite{EckerEckerGrumiller2026}.
+ one for every period and every periodic profile~\cite{EckerEckerGrumiller2026}.
```

## 3. Optional

**Finding 14.** Figure 4 draws solution 2 at D = 4.13, although a solution at D = 4 is stored. Use it.

**Finding 15.** Other families share one growing mode among all members, as the rate 2 does here: the Yang–Mills
solutions of Bizoń (arXiv:2611.04861, λ = 5) and the fluids of Clark and Pimentel (k₀ = 2 at every root). One clause in
Sec. VII.

**Finding 16.** No period at D = 4 is an odd multiple of another one, so none is a shorter solution counted twice. One
sentence in Sec. IV.

**Finding 17.** Say why the evolutions near solution 2 were made at D = 12 and not at D = 4.

**Finding 18.** "No expert has reviewed the work yet" invites a rejection and is no result. The disclosure of AI use can
stand in the acknowledgments. The journal's rule on this was not checked *(unverified)*.

## 4. Checks made for this review

`python3 solver/newmath/family_referee.py CMD`. It shares no code with the paper's programs.

| CMD | what it does | result | control, exits 1 |
|---|---|---|---|
| `equations` | Ricci tensor of Eq. (3) at n = 2 and 3 against Eqs. (5) to (8) | all four hold exactly | `--mutate=epsilon` |
| `close SOLUTION.txt` | evolves a stored solution on outgoing light cones to minus itself after half a period | below | `--mutate=source`, `--mutate=period` |
| `modes SOLUTION.txt` | the linearized half period, all spherical perturbations of both symmetries | below | `--expect` with another number |
| `law` | F from App. A | least value 17.58 at 0.236 (paper 17.58 at 0.24) | `--mutate=pole` |
| `forecasts` | Table III from finding 4's formula | ten of ten within 0.01 % | `--mutate=harmonic` |
| `static` | the static solution and its perturbation in D dimensions | dφ/d ln r = 1/√2 at every D | `--mutate=mass` |

**Closing at D = 4.** Median miss of a piece of the half period, with N points in each Chebyshev domain. The solutions
are those of raw I1326-flow-mm5 and I1326-flow-low-mm5. The evolution uses Christodoulou's equation, as the paper's
fifth program does; the grid, the time steps and the code are others.

| solution | N = 12 | N = 16 | N = 20 | N = 24 | N = 28 |
|---|---|---|---|---|---|
| 1 | 2.6×10⁻⁵ | 9.1×10⁻⁷ |  |  |  |
| 2 | 7.7×10⁻⁶ | 8.9×10⁻⁸ | 3.3×10⁻⁹ |  | 2.5×10⁻¹² |
| 3 | 3.9×10⁻⁶ | 5.9×10⁻⁸ | 8.7×10⁻¹⁰ |  |  |
| 4 | 3.1×10⁻⁶ | 7.2×10⁻⁸ | 7.5×10⁻¹⁰ |  |  |
| 5 | 1.5×10⁻⁶ | 2.1×10⁻⁸ | 2.0×10⁻¹⁰ | 6.8×10⁻¹² |  |
| 6 | 1.3×10⁻⁶ | 1.6×10⁻⁸ | 1.3×10⁻¹⁰ | 1.0×10⁻¹¹ | |
| 2, source 10⁻⁴ too large | 1.8×10⁻⁵ | 1.6×10⁻⁵ | 1.6×10⁻⁵ |  |  |
| 2, half period 10⁻³ too long | 5.8×10⁻⁵ | 5.7×10⁻⁵ | 5.7×10⁻⁵ |  |  |

The largest miss of a piece falls too, for solution 6 from 2.1×10⁻³ at N = 12 to 7.4×10⁻⁷ at N = 24, and for solution 5
from 2.5×10⁻³ to 1.6×10⁻⁶. With the source 10⁻⁴ too large or the half period 10⁻³ too long the median of solution 6
stays at 6.4×10⁻⁵ and 4.6×10⁻⁵ on every grid. Its state is that of raw I1326-flow6-mm5.

**The strongest gravity at D = 4.** The largest 2m/r inside the past light cone, over a whole period, and the radius at
which it lies, in units of the cone's (`solver/newmath/largest_gravity.py`, `largest_gravity.csv`). A horizon has
2m/r = 1.

| solution | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| largest 2m/r | 0.53283 | 0.54953 | 0.54830 | 0.54756 | 0.54708 | 0.54677 |
| radius / cone | 0.42 | 0.23 | 0.076 | 0.023 | 0.0071 | 0.0022 |

From solution 2 on the strength hardly changes, and its place moves inward. Two grids agree to 1×10⁻⁶ for solutions 1
and
2. The others rest on one grid.

**Growth rates at D = 4.** Every growing mode changes sign after half a period, as the field does. The rates that are no
modes (0 twice, and the rate at which light rays leave the cone: 0.61, 0.34, 0.23, 0.18 and 0.14 for solutions 1 to 5)
are left out.

| solution | this program | paper |
|---|---|---|
| 1 | 2.67405 | 2.674 |
| 2 | 2.87742 1.76137 1.11295 | not in a table |
| 3 | 3.09253 2.19063 1.67934 1.12753 0.71263 | 3.09 2.19 1.68 1.13 0.71 |
| 4 | 3.21270 2.44203 2.01391 1.55810 1.20377 0.82792 0.52790 | 3.21 2.44 2.01 1.56 1.20 0.83 0.53 |
| 5 | 3.28791 2.60842 2.23543 1.83975 1.53106 1.20751 0.93901 0.65247 0.41766 | 3.29 2.61 2.24 1.84 1.53 1.21 0.94 0.65 0.42 |

Solutions 2, 3 and 5 were counted on two grids (N = 18, and N = 22 with 26 points next to the cone:
`--N=22 --Nc=26 --last=0.4 --ratio=1.8`, with `--m=14` for solution 5). The rates of solutions 2 and 3 agree within
3×10⁻⁵, those of solution 5 within 1×10⁻⁴ and the slowest within 0.0023. For solution 5 the coarser grid also gives
three false numbers, a pair at 0.58 and one at 0.49. On the finer one they are gone: nine modes, the cone's own rate
0.139, and nothing else above 0.02. So the new row of Table V holds.

**A third road, for solution 1 only.** Equations (5) to (8) were also solved with Chebyshev points in ln(1 + s/h), s =
u/u_e(θ), and harmonics of θ, Newton's method for all fields and ω, and no condition at the cone. Solution 1 comes out
with Δ − 3.4454524022 = −1.4×10⁻⁵ and +6×10⁻⁸ on two grids. Solution 2 did not converge at D = 4, 6 or 7: one direction
at the cone is nearly free in double precision. This says nothing on solution 2.

**What was not checked:** solutions 6 to 11, the counts at D = ∞, the series of Sec. VI, the search at D = ∞ that left
14 % undecided, and every result of the papers in preparation. `check_paper.py` passes (exit 0), and its control
`--mutate=digit` fails.

## 5. What is over-explained and under-explained

For a reader of Physical Review D who knows critical collapse. Pages are those of the PDF.

**Can go.**

| page | what | why |
|---|---|---|
| 2 | four of five sentences on mean curvature flow | only the picture and Appendix A need it |
| 4 | "We find no indication that the family ends ..." | said in the abstract and in Sec. VIII |
| 5 | Bender, Fring, Komijani | another problem with the same power; no step uses it |
| 7 | modes with an averaged metric, 0.15 and 14 % | no conclusion rests on it |
| 8 | "With more harmonics and more powers ..." | stands in Table I and in Sec. II |
| 8 | which 64 and 4 solutions were left out; four truncation errors | the repository lists them |

```diff
- It has a geometric interpretation~\cite{math}. A curve in the Minkowski plane moves along its normal with a speed equal to its curvature. This motion is called mean curvature flow. The scalar field gives the direction of the curve, the proper time at fixed $r$ is the length along it, and $r^2$ is the time of the motion, up to constant factors. A DSS solution is a curve that repeats itself on smaller scales.
+ Its solutions are curves in the Minkowski plane that move along their normal with a speed equal to their curvature, with $r^2$ as the time, and a DSS solution is a curve that repeats itself on smaller scales~\cite{math}.
```

```diff
- We find no indication that the family ends, but solutions up to number \Ntop{} do not show that it is infinite. We looked
+ We looked
```

```diff
-  In a simple nonlinear equation studied by Bender, Fring
- and Komijani the $k$-th eigenvalue grows like $\sqrt k$~\cite{BenderFringKomijani2014}. So does $\omega$ here: at $D=\infty$
+  At $D=\infty$ the condition on the phase gives
```

```diff
- \bibitem{BenderFringKomijani2014} C. M. Bender, A. Fring and J. Komijani, Nonlinear eigenvalue problems, J.\ Phys.\ A \textbf{47}, 235204 (2014), arXiv:1401.6161.

```

```diff
-  Most of the pattern does not depend on the oscillation of the metric: with $c$ replaced by its average over one period, the linear equations have modes that lie within $0.15$ of the computed rates. With the average taken from the exact solution of Appendix~\ref{app:law} instead of the numerical one, the steps between neighboring rates come out within $14\%$.

```

```diff
-  With more harmonics and more powers each period changes by less than one unit in the last printed digit.

```

```diff
-  We leave out 64 solutions of the first program for $k=4$ to 6, which deviate from converged ones by up to $1.6\times10^{-3}$ for lack of points in time or of harmonics, and four of the second for $k=5$ between $D=6$ and 6.8, which deviate by up to $1.0\times10^{-4}$.
+  We leave out 68 solutions with too few harmonics or points in time. They deviate from converged ones by up to $1.6\times10^{-3}$ and are listed in Ref.~\cite{repo}.
```

```diff
- agree at every order to $\AgreeOne$, $\AgreeTwo$, $\AgreeThree$ and $\AgreeFour$ for solutions 1 to 4, and to $10^{-6}$ for 5 to 7.
+ agree at every order to $\AgreeOne$ for solution 1 and to $10^{-6}$ or better for the others.
```

**A reader would be stuck.**

| page | what | why |
|---|---|---|
| 2 | c, b and E in Eq. (3) | no meaning given; c is the speed of light, b holds the mass |
| 2 | "three periodic functions at the center and on the cone, counted together" | which ones |
| 3 | A in Fig. 2 | defined a page later |
| 3 | "two perturbations must cancel" | the argument comes two pages later |
| 4 | "None branches off solutions 1 to 10" | reads as a proof |
| 4 | Eq. (9) | holds for one direction of the reversal only |
| 6, 7 | "a determinant", "made with matrices", "one matrix size" | of what |
| 8 | "the forms of Choptuik and of Gundlach" | our names; the five programs are easier as a table |
| 9 | next-to-leading order | finding 4 |

```diff
- A DSS solution is one for which $c$, $E$ and
+ Radial light rays have the coordinate speed $c$, and $c=b=1$ at the center. At $D=4$ one has $1-1/b=2m/r$ with the mass $m$. A DSS solution is one for which $c$, $E$ and
```

```diff
- At finite $D$ the free data are three periodic functions at the center and on the cone, counted together, and $\omega$. Matching the solutions that start from the two gives as many conditions, once the phase is fixed. This count, which is not a proof, suggests isolated solutions.
+ At finite $D$ the free data are one periodic function at the center, $Y(0,\theta)$, two at the cone, its position and the field along it, and the number $\omega$. The solutions that start from the two places must agree between them, which gives three periodic functions of conditions. The origin of $\theta$ is free and removes one number from the data. So there are as many unknowns as conditions, as in Gundlach's count~\cite{Gundlach1995}. This suggests isolated solutions but proves nothing.
```

```diff
- for given frequency $\omega$ and amplitude $A$. Each color
+ for given frequency $\omega$ and amplitude $A$ of the first harmonic of $Y$ at the center. Each color
```

```diff
- In the argument of Sec.~\ref{sec:law} two perturbations must cancel. Their relative phase, taken at the computed solutions, grows by about one turn from each to the next.
+ A solution exists where two small perturbations cancel (Sec.~\ref{sec:law}), and each further turn of their relative phase gives one more solution. Taken at the computed solutions this phase grows by about one turn from each to the next.
```

```diff
- None branches off solutions 1 to 10 at $D=\infty$.
+ We found none that branches off solutions 1 to 10 at $D=\infty$.
```

```diff
- without a free parameter.
+ without a free parameter. This is for a reversal from $g=-1$ to $1$. The opposite one follows it with $-g$ in place of $g$.
```

```diff
- The rates are the zeros of a determinant.
+ With finitely many powers of $u$ and harmonics of $\theta$ the linear equations become a matrix, and the rates are the zeros of its determinant.
```

```diff
- Second column: the lowest $D$ at which the count $2k-1$ was made with matrices.
+ Second column: the lowest $D$ at which the count $2k-1$ was made from the determinant.
```

```diff
- The counts for solutions 4 and 5 rest on one matrix size.
+ The counts for solutions 4 and 5 rest on one number of powers and harmonics.
```

```diff
- with five programs: one for the forms of Choptuik and of Gundlach~\cite{physics}, one for the
- coordinates of Reiterer and Trubowitz~\cite{ReitererTrubowitz2019}, the power series, a grid in the logarithm of the radius, and one that evolves
+ with five programs (Table~\ref{tab:programs}): one that matches solutions from the center and from the cone, in two forms that differ in the field equation used for the metric, one for the
+ coordinates of Reiterer and Trubowitz~\cite{ReitererTrubowitz2019}, the power series, a grid in the logarithm of the radius, and one that evolves
```

```diff
- the forms of Choptuik and of Gundlach with each other at \NtwoForms.
+ the two forms of the first with each other at \NtwoForms.
```

```diff
- \appendix
+ \begin{table}[t]
+ \caption{The programs for finite $D$: solutions and the range of $D$ in which each was used.}
+ \label{tab:programs}
+ \begin{ruledtabular}
+ \begin{tabular}{lll}
+ program & $k$ & $D$ \\ \hline
+ center and cone matched & 1 & 3.006 to $10^5$ \\
+  & 2 to 6 & 6.2 to 8000 \\
+ Reiterer--Trubowitz coordinates & 1 & 3.000006 to 140 \\
+  & 2 to 5 & 3.00009 to 25 \\
+ power series & 2 to 11 & 7.6 to 6454 \\
+ grid in $\ln r$ & 3 to 11 & 4.5 to 25 \\
+ evolution inside the cone & 1 to 5 & 4 to 7.5 \\
+ \end{tabular}
+ \end{ruledtabular}
+ \end{table}
+ 
+ \appendix
```

**Figures and tables.**

| item | judgment |
|---|---|
| Fig. 1 | the result in one picture. Keep |
| Fig. 2 | top: the selection rule, needed. Bottom: keep, with A explained |
| Fig. 3 | bottom panel tests Eq. (12). The top one repeats Table I and the right edge of Fig. 1. Drop the top |
| Fig. 4 | the only picture of a new solution, and the weakest. Show solutions 1 to 5 at D = 4, and move it to Sec. I or II |
| Fig. 5 | extend to k/(D − 2) = 2.5 and mark D = 4 (finding 3) |
| Fig. 6 | the top panel repeats Fig. 1. Keep the bottom |
| Fig. 7 | keep. Table V is better as a second panel: real rates at D = 4 beside those at D = ∞ |
| Fig. 8, Table IV | one detail of solution 2 and a list of where pairs merge. One sentence can replace both, or keep the top panel of Fig. 8 |
| Table II, Table III | keep; III needs finding 4 |
| missing | a profile of solution 2 beside solution 1, for example 2m/r on the light cone |

## 6. What would make it stronger

| rank | what | cost |
|---|---|---|
| 1 | post [math] and [echofree], and archive data and code under a DOI, before submission (finding 5) | no computing; the two papers must be ready |
| 2 | solution 5 at D = 4 by the Reiterer–Trubowitz program. It is the one headline number with a single source, and this review's evolution shares its equation | solution 4 took 8 minutes at M = 128; solution 5 needs more harmonics and a good initial guess |
| 3 | a search at D = 4 for solutions outside the family: many initial guesses for the evolution program, or a phase count as at D = ∞ | days of computing |
| 4 | the spacing at fixed D, with what is known of it (finding 8) | one paragraph |
| 5 | Fig. 4 for all five solutions at D = 4, Fig. 5 to k/(D − 2) = 2.5 | an hour; the data are stored |

## 7. Starting from the published file alone

`solver/newmath/restart_harmonics.py` builds a start from `solution_harmonics.csv`, the file that goes with the paper,
and solves with the referee's program. Solutions 2 and 3 come back in all ten printed decimals of the period
(`restart_periods.csv`), and the field at the center and the radius of the cone agree within the file's own estimates
(`restart_functions.csv`). Solution 4 was not reproduced: no run of Newton's method converged, since the program's
Jacobian in double precision is too coarse there. Nothing in the file was found wrong.

What somebody meets who starts from the file:

- It holds the center and the cone, not the inside. The equation for the field's outgoing derivative on the cone is
  needed and is not in the file's README.
- Solution 3 needs 200 points or more in the radius and arithmetic beyond double precision. Solution 2 needs the latter
  for the last two decimals.
- The referee's program is in no repository, so this check cannot be repeated from here alone.
