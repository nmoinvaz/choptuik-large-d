# Referee's report on paper/math (draft of December 2026)

Read: `paper/math/main.tex` at 293769e89, 785 lines, 9 pages, before any note or program it rests on. Line numbers are
those of that file. The paper was not edited. My programs are `solver/newmath/paper_review_math_*.py`. They share no
code with the paper's programs, except where a line below says that they read a stored center.

**Verdict.** I found no false theorem. Theorems 1 to 5 and 9, Corollary 6 and Propositions 7 and 8 stand with the
repairs below. One proof has a gap (finding 1), three numbers or statements about the checks are wrong as printed (3, 4,
9), two proofs use balls that the text does not name (2), and three sentences about earlier work must change (10 to 12).

Severity: **A** a step of a proof is missing, or a statement is wrong as printed. **B** the text claims more than was
run or shown. **C** credit. **D** unclear, or small.

## A. Gaps and wrong statements

**1. Line 648, "Its mirror image is itself, so it is real". A, gap.** On the cylinder of lambda modulo 2i omega the
points with Im lambda = omega are their own mirror images too. So the mirror alone does not make the third mode real.
The gap closes by continuity from e = 0. (Your note `A_all_modes_box.md` has this argument, the paper lost it.) Text:

```latex
One mode $\lambda(e)$ lies to the right of it at $e=0$, so one does at every $e$. It is simple, so it moves continuously
with $e$. Its mirror image is itself modulo $2i\omega$, so it lies on $\operatorname{Im}\lambda=0$ or on
$\operatorname{Im}\lambda=\omega$. These two lines stay a distance $\omega$ apart, and $\lambda(0)=2$. So $\lambda(e)$ is
real for every $e$.
```

**2. Lines 591 and 546-548, "the balls of Theorem 2". A, wrong as printed, now closed.** `cone_range.py` did not use the
balls of Table I on the first three ranges. It used later runs with other centers and the radii 8.26e-15, 1.31e-14 and
2.71e-13. The step to D = infinity uses the first of these too. `proof/A_finite_D.md` section 6 says of the two sets:
"That the two runs hold one solution is not checked". I checked it (`paper_review_math_joins.py`, ball arithmetic on the
stored centers, `paper_review_math_joins.csv`). At every e of a range the two centers are at most 5.8e-17, 6.2e-17 and
7.0e-17 apart. That is far below the radii, so the smaller ball lies in the larger one. Its controls `--mutate=shift`
and `--mutate=swap` exit 1. The same holds for the balls behind Theorem 4. Text for line 591, first sentence:

```latex
On the first three ranges we use later runs with the smaller radii $8.26\times10^{-15}$, $1.31\times10^{-14}$ and
$2.71\times10^{-13}$. At every $e$ their centers are at most $7.0\times10^{-17}$ from those of Table~\ref{tab:boxes}, so
their balls lie inside and hold the same solutions. Interval arithmetic over these balls and that of the fourth range, in
twelve pieces that cover all $e$ in $[0,1/198]$, gives
```

The step to D = infinity needs no later run at all. The center of Table I's own first range is at e = 0 also 1.05e-15
from the center at D = infinity. Text for lines 546-548:

```latex
At $e=0$ the center of the first range is $1.05\times10^{-15}$ from that of the run at $D=\infty$. So that run's ball, of
radius $1.4\times10^{-18}$, lies in the ball of radius $6.14\times10^{-13}$, and the curve ends at the solution of
Eq.~\eqref{eq:Dinf}.
```

**3. Line 398, "has 225 stored solutions". A, wrong number: 224.** `hp/data/delta_all.csv` has 224 rows with 200 <= D <=
6292/21. The 225th value is the paper's own certificate at a single D (`proof/A_all.md` line 499: "one of them the
single certificate of section 6"; `A_all_box4_review.md` says the same). It is not from the separate solver.
`check_paper.py` misses this, because it compares the number with a sentence of the note. Text: "has 224 stored
solutions".

**4. Line 220, "Its small constant is the radius of the ball". A, wrong.** The radius is 6.14e-13, the constant is
5.32e-13. The constant is the error of Delta at D plus its error at infinity, each at most Delta^2/(2 pi) times the
radius. Also "the stored derivative" (line 219) and `box_rate.py` take the largest of 201 sampled values, not a bound. I
closed that: `paper_review_math_rate.py` encloses 2 pi omega'/omega^2 over balls that cover all of [0, 1/2000]. The
slope is at most 10.37529120 and the two errors add up to at most 5.2983e-13. So Eq. (1) holds as printed. The controls
`--mutate=slope` (a factor 1.00001) and `--mutate=radius` (1.01) exit 1. Text for lines 219-220:

```latex
In Eq.~\eqref{eq:rate} the first term bounds the change of the center's period, whose derivative with respect to
$1/(D-2)$ is at most $10.3753$ on the whole range. The second is the sum of the errors of the period at $D$ and at
$D=\infty$.
```

**5. Lines 469-470 and 478, reality in Lemma 11. A, wrong hypothesis.** "It is real if V commutes with the reflection"
is not what the proof uses. V plays no part. What is needed is that F commutes with the reflection and that x_0 is real,
as line 459 says of x_0. The Lean theorem `lemma2_real` has exactly these hypotheses, so line 478, "state this", is not
right either. The lemma also never says that F is twice differentiable. Text:

```latex
Let $F$ be twice differentiable on the ball $|x-x_0|\le\delta$. [...] Then $F$ has exactly one zero with
$|x-x_0|\le\delta$. If $F$ commutes with the reflection
$(Y_{j,\mu},\omega)\mapsto(\overline{Y_{j,-\mu}},\overline\omega)$, the zero is real.
```

and after the proof: "The map of Eq. (F) commutes with the reflection, since the multipliers of A and B at -mu are the
conjugates of those at mu when omega is conjugated." The rest of the lemma is right: V is onto because V F'(x_0) is
invertible, and a finite matrix plus the identity that is onto is invertible. Every other hypothesis is used.

**6. Lines 596-598, "A changes by a factor of size at most e". A, wrong as printed.** The factor is 1 + e(2j+1). It has
no bound in j. The operator A changes by e(2j+1)/(2j+1+i mu omega), whose norm is at most e. Finding 7 has the text.

**7. Lines 596-600, proof of Corollary 6. A, two properties are not proved.** The argument for the zeros is right. I
checked each step: ||I(1-H)|| <= rho e_1 is exact, the change in omega costs at most e/(2 omega) per derivative, and the
second solution uses rho = 1/36, which the proof does not say. Missing: property 2 (analyticity), property 4 (the
curvature needs Y(0,theta) not identically 0, and |Y_{0,1}| >= 2.719 is a number of the first solution), and why
different periods mean different spacetimes. Text for the whole proof:

```latex
\emph{Proof of Corollary~\ref{cor:second}.} Take one of the two solutions at $e=0$ with its center, its matrix $V$ and its
$\rho$, which is $\frac{41}{1024}$ or $\frac1{36}$. Compare $F$ at small $e>0$ with $F$ at $e=0$ on a ball a little larger
than that of Lemma~\ref{lem:contraction}, for complex arguments. $A$ changes by an operator of norm at most $e$. $H$
changes by an operator that is not small, but $E$ enters $F$ only through $IE$ and in terms with a factor $e$ or $e_1$, and
$\norm{I(1-H)}\le\rho e_1$. So $F$ changes by $O(e)$ on the larger ball, and by Cauchy's estimate so do its first two
derivatives on the smaller one. The inequalities of Lemma~\ref{lem:contraction} are strict and $V$ is bounded, so they
survive. This gives one real zero at every large $n$, at a distance $O(1/n)$ from its limit. The proofs above then give
properties 1 to 3, since $\sup c$ stays bounded and $em^2\to0$. For property 4, $\norm Y$ stays near its value at $e=0$,
which is not $0$. So $Y\ne0$, and $Y(0,\theta)$ is not identically $0$ by Proposition~\ref{prop:formal}. Finally, the first
solution has $Y_{0,1}\ne0$, so $\Delta$ is its least period. This is near $1.644$, and the second solution has a period
near $1.496$. So the two spacetimes differ. \qed
```

**8. Lines 545 and 642, "continuous in e". A, reason missing at e = 0.** H is not continuous in norm at e = 0: its
factor on u^j tends to 0 as j grows for every e > 0 and is 1 at e = 0. F and K(lambda) are still continuous, by the
estimate of Corollary 6. Text for line 545: "In each range x_0, V and F are continuous in e, so the zero is. (At e = 0
the operator H is not continuous in norm. It enters F only through IH and in terms with a factor e, and ||I(1-H)|| <=
rho e_1.)" and at line 642 "and so is K(lambda) in norm, for the same reason".

## B. More claimed than run or shown

**9. Line 403, "compares every number printed here with the file it comes from". B.** `check_paper.py` covers numbers
with three or more digits. Several of them it compares with a sentence or a table row of a note, not with a program's
output: the runs at D = infinity (line 509) and for the second solution (line 511), Theorem 9, the 225 of finding 3 and
"to +-4.7e-20". That is how the 225 passed. I ran it: exit 0, 47 lines ok, all nine mutations exit 1. Text:

```latex
\file{paper/math/check\_paper.py} compares every printed number of three or more digits with the stored output or, for the
runs at $D=\infty$ and Theorem~\ref{th:trunc}, with the note that records it.
```

**10. Lines 97-102, "In none of them did we find an existence proof for a range of dimensions". B and C, not true.**
Cadiot, Ionescu and Palasek write in their abstract: "for p = 3 we construct blow-up solutions in all dimensions d >= 9,
for p = 5 we treat all dimensions d >= 7, while for p = 7 we treat all dimensions d >= 6". They find the profiles for
(d,p) = (9,3), (7,5) and (6,7) and add variables on which the solution does not depend. Glogic, Hilditch and Wallauch
(arXiv:2512.16623, cited there) construct "for every dimension d >= 1, a countable family of discretely self-similar
blowup solutions" of a wave-map-type equation and prove their stability "with precise co-dimension determined by the
unstable spectrum". Nearest in the field equations is Cicortas and Kehle, Arch. Ration. Mech. Anal. 250, 37 (2026),
arXiv:2412.09540. They construct echoing solutions of the same Einstein-scalar system in the region outside the past
light cone, smooth on the cone. They leave open the interior fill-in. The paper has the inside and not the outside, so
the reader needs this reference, also at line 377. I read the abstracts of the last two, not the papers. Text for lines
97-102:

```latex
We compared these statements with the closest works we found. Reiterer and Trubowitz~\cite{ReitererTrubowitz2019} treat
$D=4$. For the same field equations Cicortas and Kehle~\cite{CicortasKehle2026} construct echoing solutions outside the past
light cone, smooth on it, with a small mass ratio. They leave the inside open. For nonlinear wave equations there is more.
Glogi\'c, Hilditch and Wallauch~\cite{GlogicHilditchWallauch2025} construct echoing solutions of a wave-map-type equation in
every dimension and count their unstable directions. Cadiot, Ionescu and Palasek~\cite{CadiotIonescuPalasek2026} prove that
echoing profiles exist for three pairs of dimension and power, with a contraction in Fourier--Chebyshev coefficients, and
deduce blow-up in every higher dimension. The works on collapse at large $D$ are formal or numerical, among them Clark and
Pimentel's on continuously self-similar scalar and fluid collapse~\cite{ClarkPimentel2025,ClarkPimentel2026}. In none of
these works did we find, for gravitational collapse, an existence proof for a range of dimensions or for the limit, a proved
count of modes for the echoing solution, or a second echoing solution.
```

**11. Line 393 and Table IV, what rests on one program. B.** The text names only 200 <= D <= 240.1. Theorem 4 for D >=
2002 rests on one program too, `mode_box.py`. The "reviewer's checks" are a count in double precision at three values of
e (`A_all_modes_box_review.md` section 8), which is not a second certificate. I found no second certified program for
the count at D = infinity either. Table IV should name the files behind "reviewer's program" and "reviewer's checks":
`review_cone_range.py`, `mode_box_review.py`, `trunc_review2_check.py`. It should have a row "Corollary 6, by hand", and
the second program for Eq. (1) is now `solver/newmath/paper_review_math_rate.py`. Text for line 393:

```latex
\item \emph{One program only.} The branch between $D=200$ and $240.1$ and the mode count of Theorem~\ref{th:modes} rest on
one program each. For the count, a separate program in ordinary double precision finds the same numbers at three $D$.
```

**12. Lines 243-244, gamma tends to 1/2. C, no credit.** The value is not new. Rozali and Way get 1/2 for scalar stars
at large D and say that "studies of critical collapse in higher dimensions suggest that gamma -> 1/2 in the large D
limit". The numbers they point to are those of Bland et al. The second Ecker paper's fit is also only half quoted at
line 67: it is "Delta = 1.6439 + 10.37/D - O(1/D^2)", so the 10.3753 of Eq. (1) has a numerical forerunner. Texts:

```latex
% line 67
and found numerically, up to $D=200$, the fit $\Delta\approx1.6439+10.37/D$~\cite{EckerEckerGrumiller2026b}.
% after line 244
Numerical work in up to 14 dimensions had pointed to this value~\cite{BlandEtAl2005,SorkinOren2005}, and Rozali and Way found
it for scalar stars at large $D$, without a link to the echoing solution~\cite{RozaliWay2018}.
```

References, checked at Crossref: J. Bland, B. Preston, M. Becker, G. Kunstatter and V. Husain, Class. Quantum Grav. 22,
5355 (2005), arXiv:gr-qc/0507088; E. Sorkin and Y. Oren, Phys. Rev. D 71, 124005 (2005), arXiv:hep-th/0502034. (Sorkin
and Oren themselves read a maximum of gamma near D = 11 to 13 from their data, so cite them for the numbers, not for the
limit.)

**13. Lines 42-44, "exactly one growing mode ... apart from the two shifts of the coordinates". B.** The mode lambda = 0
comes from rescaling t and r. It is not a shift, and by line 226 it does not grow. Text: "For $D\ge2002$ the solution
has, besides the shift of time, exactly one growing spherical mode that is analytic up to and across the past light
cone. Its rate tends to $2$, so the critical exponent, defined as the inverse of this rate, tends to $1/2$."

**14. Lines 373-374, "nothing between. The range 4 < D < 200 is open". B, two sentences that disagree.** D = 175 and 150
lie in that range, and 3 < D < 4 is open too. Text: "For $3<D<200$ there is a proof only at $D=4$
\cite{ReitererTrubowitz2019} and, by one program, at $D=150$ and $175$. The computed solution continues there without a
gap."

**15. Lines 153 and 261, "an explicit ball". B.** The reader cannot find the ball. The paper never says where the
centers are. `data/nk_box1.json` to `nk_box4.json` hold the polynomial of omega but not that of Y. The full centers lie
in the raw-data repository, which the paper does not cite, in five folders (the header of `paper_review_math_joins.py`
lists them). Text, in Appendix G: "The centers, as polynomials in $e$, are the files \file{...} of Ref.~\cite{rawdata}",
with their hashes.

**16. Line 216, "the solution contains the past light cone of its singular point". B, one step short.** Lemma 12 gives a
periodic ray with 1 <= x <= m. It does not say that this ray is the past light cone, since there could be several. One
more sentence closes it. Text after the proof of Lemma 12:

```latex
A ray with $x>m$ has $\omega x'\ge x-m$. So $x-m$ grows at least like $1/|t|$, and the ray leaves $\Omega$ before $t=0$. A ray
with $x<1$ falls to the center before $t=0$. So all rays in $\Omega$ that reach $t=r=0$ stay in $1\le x\le m$. The outermost
of them is again periodic, and it is the past light cone of that point.
```

**17. Lines 365-367, "The scheme goes back to Lanford". C.** Lanford is right for the contraction with an approximate
inverse and a computer. A whole interval of a parameter at once, in weighted l^1 spaces of coefficients, with Chebyshev
series, has its own literature: S. Day, J.-P. Lessard and K. Mischaikow, Validated continuation for equilibria of PDEs,
SIAM J. Numer. Anal. 45, 1398 (2007); J.-P. Lessard and C. Reinhardt, Rigorous numerics for nonlinear differential
equations using Chebyshev series, SIAM J. Numer. Anal. 52, 1 (2014) (both checked at Crossref, not read). Text to add:
"Contractions that are uniform in a parameter, in weighted sums of Fourier or Chebyshev coefficients, are an established
method~\cite{DayLessardMischaikow2007,LessardReinhardt2014}."

**18. Lines 399-402, the hypotheses of the Lean theorem. B.** The list leaves out three hypotheses of `certificate`:
F(e,x) is continuous in e at each fixed x, F is differentiable on the balls, and V is the identity plus a finite-rank
operator. Table I also prints kappa and the radius only, not R. Text: "Its hypotheses are the bounds R, kappa and C on
the four ranges, that F is differentiable in the ball and continuous in e, that the center and V are continuous in e and
V is the identity plus an operator of finite rank, and the three distances at the joins." I read the statements:
`certificate`, `certificate_inf`, `lemma2`, `lemma2_real` and `proposition1` say what the paper says, apart from
findings 5 and 18, and none of the three files has a `sorry`. I did not build them.

## D. Small, in the merged text (cc0d5af06)

None of these touches a theorem. Text is given where a change is worth making.

**19. Table I, the last column.** Two ranges meet at D = 2002, 771.2 and 299.6, and the printed radius is the better of
the two. The heading "at the lower end of the range" lets the reader take it for the radius of that row.

**20. Lemma 13, "the projection on the block".** The block of Appendix C contains omega, and K(lambda) acts on Y only.
Text: "Let Pi be the projection on the coefficients of the block, without omega".

**21. Class 2 at e > 0.** The factor 1/(2J+5) also gets + e, and the terms from the change of E are added. Text: "At
$e>0$ every factor $1/(2k+1)$ is replaced by $1/(2k+1)+e$, and the terms from the change of $E$ are added."

**22. "about n > 60".** This is ||c||^2/rho = 58.98 for the rho of the runs. A smaller rho gives another number. Text:
"about $n>60$ for the $\rho$ used here".

**23. Lemma 10.** The proof divides by omega, so it needs omega > 0, and E has to be the solution of Eq. (Efix) near P.
Both hold in every ball of the paper.

**24. Lines 554-555, "bounded by norms, which are monotone in simple estimates between nodes".** I could not tell from
the text what is meant. The program (`nk_box.py`, `grow`) enlarges the norms at each node so that they hold up to
halfway to its neighbors. Text: "The far columns are bounded by products of norms of the fields. At each node these
norms are enlarged so that they hold up to halfway to the next node."

**25. "For real omega one has ||A|| <= 1 + e".** Class 3 and the bound C use complex omega. The program uses the bounds
for complex omega. One sentence would say so.

**26. Reference to Koike, Hara and Adachi.** The title goes on: "...of radiation fluid: A renormalization group (linear
perturbation) analysis".

## What the papers agent corrected in this report

- Finding 6: with a complex omega, A changes by O(e), not by at most e.
- Finding 2: the radii used later are 8.343e-15, 1.323e-14 and 2.737e-13.
- I missed one wrong number: `cone_range.py` covers the light cone with 4 x 32 = 128 intervals, where the draft said
  twelve pieces.

## What I checked, and how

| what | how | result |
|---|---|---|
| Eqs. (5) to (8), the coordinates, the light cone | sympy from the metric (`paper_review_math_eqs.py`); its control exits 1 | right |
| the period at D = infinity | my own Newton in double precision, then at 170 and 240 bits (`paper_review_phys_limits.py`) | 1.64389374512535751372286940942906, inside both balls |
| periods at D = 2002, 1000, 300 and 200 | my own Newton at e > 0 (`paper_review_math_num.py`) | agree with Tables I and II |
| the second solution | my own solve from (A, omega) alone | 1.49602278100773744864615, inside the ball |
| the slope 10.375286 | my own derivative at D = infinity: 10.37528 | right |
| the limit n > 60 | norm of c squared over rho: 58.98 | right for this rho |
| the joins of the four ranges | the stored centers, read again (`paper_review_math_joins.py`) | right |
| three modes, rates 0, 1 and 2 | my own winding number, on my own field (`paper_review_phys_modes.py`) | right |
| three growing modes of the second solution | the same: 2 and 2.2069764 +- 1.1873819i | right |
| Theorem 9, every odd M | `trunc_cut.csv`: 91 rows, all close, largest constant 0.7791. My own solves at M = 41 and 61 agree with their rows | right |
| Lemmas 10 to 13, Corollary 6, the proof of Theorem 7 | by hand | findings 1 to 8, 20, 21 and 23 |
| the Lean statements | read, not built | findings 5 and 18 |
| the interval programs | read, not run again. The certificates near n = 60 to 200 rest on `nk_box.py` alone (finding 11) | |
