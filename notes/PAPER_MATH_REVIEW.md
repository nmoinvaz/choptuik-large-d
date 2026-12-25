# Referee's report on paper/math (draft of December 2026)

Read: `paper/math/main.tex` at 293769e89, 785 lines, 9 pages, before any note or program it rests on. Line numbers are
those of that file. The paper was not edited. My programs are `solver/newmath/paper_review_math_*.py`. They share no code
with the paper's programs, except where a line below says that they read a stored center.

**Verdict.** I found no false theorem. Theorems 1 to 5 and 9, Corollary 6 and Propositions 7 and 8 stand with the repairs
below. One proof has a gap (finding 1), three numbers or statements about the checks are wrong as printed (3, 4, 9), two
proofs use balls that the text does not name (2), and three sentences about earlier work must change (10 to 12).

Severity: **A** a step of a proof is missing, or a statement is wrong as printed. **B** the text claims more than was run
or shown. **C** credit. **D** unclear, or small.

## A. Gaps and wrong statements

**1. Line 648, "Its mirror image is itself, so it is real". A, gap.** On the cylinder of lambda modulo 2i omega the points
with Im lambda = omega are their own mirror images too. So the mirror alone does not make the third mode real. The gap
closes by continuity from e = 0. (Your note `A_all_modes_box.md` has this argument, the paper lost it.) Text:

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
7.0e-17 apart. That is far below the radii, so the smaller ball lies in the larger one. Its controls `--mutate=shift` and
`--mutate=swap` exit 1. The same holds for the balls behind Theorem 4. Text for line 591, first sentence:

```latex
On the first three ranges we use later runs with the smaller radii $8.26\times10^{-15}$, $1.31\times10^{-14}$ and
$2.71\times10^{-13}$. At every $e$ their centers are at most $7.0\times10^{-17}$ from those of Table~\ref{tab:boxes}, so
their balls lie inside and hold the same solutions. Interval arithmetic over these balls and that of the fourth range, in
twelve pieces that cover all $e$ in $[0,1/198]$, gives
```

The step to D = infinity needs no later run at all. The center of Table I's own first range is at e = 0 also 1.05e-15 from
the center at D = infinity. Text for lines 546-548:

```latex
At $e=0$ the center of the first range is $1.05\times10^{-15}$ from that of the run at $D=\infty$. So that run's ball, of
radius $1.4\times10^{-18}$, lies in the ball of radius $6.14\times10^{-13}$, and the curve ends at the solution of
Eq.~\eqref{eq:Dinf}.
```

**3. Line 398, "has 225 stored solutions". A, wrong number: 224.** `hp/data/delta_all.csv` has 224 rows with
200 <= D <= 6292/21. The 225th value is the paper's own certificate at a single D (`proof/A_all.md` line 499: "one of them
the single certificate of section 6"; `A_all_box4_review.md` says the same). It is not from the separate solver.
`check_paper.py` misses this, because it compares the number with a sentence of the note. Text: "has 224 stored solutions".

**4. Line 220, "Its small constant is the radius of the ball". A, wrong.** The radius is 6.14e-13, the constant is
5.32e-13. The constant is the error of Delta at D plus its error at infinity, each at most Delta^2/(2 pi) times the
radius. Also "the stored derivative" (line 219) and `box_rate.py` take the largest of 201 sampled values, not a bound.
I closed that: `paper_review_math_rate.py` encloses 2 pi omega'/omega^2 over balls that cover all of [0, 1/2000]. The slope
is at most 10.37529120 and the two errors add up to at most 5.2983e-13. So Eq. (1) holds as printed. The controls
`--mutate=slope` (a factor 1.00001) and `--mutate=radius` (1.01) exit 1. Text for lines 219-220:

```latex
In Eq.~\eqref{eq:rate} the first term bounds the change of the center's period, whose derivative with respect to
$1/(D-2)$ is at most $10.3753$ on the whole range. The second is the sum of the errors of the period at $D$ and at
$D=\infty$.
```

**5. Lines 469-470 and 478, reality in Lemma 11. A, wrong hypothesis.** "It is real if V commutes with the reflection" is
not what the proof uses. V plays no part. What is needed is that F commutes with the reflection and that x_0 is real, as
line 459 says of x_0. The Lean theorem `lemma2_real` has exactly these hypotheses, so line 478, "state this", is not right
either. The lemma also never says that F is twice differentiable. Text:

```latex
Let $F$ be twice differentiable on the ball $|x-x_0|\le\delta$. [...] Then $F$ has exactly one zero with
$|x-x_0|\le\delta$. If $F$ commutes with the reflection
$(Y_{j,\mu},\omega)\mapsto(\overline{Y_{j,-\mu}},\overline\omega)$, the zero is real.
```

and after the proof: "The map of Eq. (F) commutes with the reflection, since the multipliers of A and B at -mu are the
conjugates of those at mu when omega is conjugated." The rest of the lemma is right: V is onto because V F'(x_0) is
invertible, and a finite matrix plus the identity that is onto is invertible. Every other hypothesis is used.

**6. Lines 596-598, "A changes by a factor of size at most e". A, wrong as printed.** The factor is 1 + e(2j+1). It has no
bound in j. The operator A changes by e(2j+1)/(2j+1+i mu omega), whose norm is at most e. Finding 7 has the text.

**7. Lines 596-600, proof of Corollary 6. A, two properties are not proved.** The argument for the zeros is right. I
checked each step: ||I(1-H)|| <= rho e_1 is exact, the change in omega costs at most e/(2 omega) per derivative, and the
second solution uses rho = 1/36, which the proof does not say. Missing: property 2 (analyticity), property 4 (the
curvature needs Y(0,theta) not identically 0, and |Y_{0,1}| >= 2.719 is a number of the first solution), and why different
periods mean different spacetimes. Text for the whole proof:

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

**8. Lines 545 and 642, "continuous in e". A, reason missing at e = 0.** H is not continuous in norm at e = 0: its factor on
u^j tends to 0 as j grows for every e > 0 and is 1 at e = 0. F and K(lambda) are still continuous, by the estimate of
Corollary 6. Text for line 545: "In each range x_0, V and F are continuous in e, so the zero is. (At e = 0 the operator H
is not continuous in norm. It enters F only through IH and in terms with a factor e, and ||I(1-H)|| <= rho e_1.)" and at
line 642 "and so is K(lambda) in norm, for the same reason".
