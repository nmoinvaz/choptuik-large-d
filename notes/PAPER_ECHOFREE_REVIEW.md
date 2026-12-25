# Referee's report on paper/echofree (draft of December 2026)

> One control is still running on dh610-fedora: the cover with five neighboring rows of discs left out. It must end with
> EXIT 1 (`~/Source/out-paperrev/ctl_gap.log`, GAPSTATUS below). The cover itself is complete.

Read: `paper/echofree/main.tex` at fcd0d272d, 772 lines, 13 pages, before any note or program it rests on. Line
numbers are those of that file. The paper was not edited. Every formula was derived again and every number computed
again with the programs `solver/newmath/paper_review_*.py`, which share no code with the paper's programs. What was
not checked is listed at the end.

**Outcome.** No theorem, proposition or lemma of the paper is false, and I found no step that fails beyond repair. Two
printed statements are wrong and need a changed sentence (findings 1, 2). The constants of one proof are wrong, but
the proof stands with the right ones (3). Figure 2 does not show what its caption says (4). Two more numbers are wrong
in the last digit or rounded the wrong way (5, 6). The gaps (7 to 13) are closed by the sentences given here. One
paper is missing that is closer in method than any that is cited (22).

## Numbers then and now

The report uses the numbers of the one-column draft it read. The two-column paper counts theorems, propositions, lemmas
and the remark in one sequence, and has Roman section and table numbers. The labels in `main.tex` did not change.

| Then | Now |
|---|---|
| Sections 1, 1.3, 2, 3, 4 | I, I C, II, III, IV |
| Appendices A to F | the same |
| Theorems 1, 2, 3 | the same |
| Proposition 2.1 | Proposition 4 |
| Lemma A.1, Lemma A.2, Proposition A.3 | Lemma 5, Lemma 6, Proposition 7 |
| Proposition B.1 | Proposition 8 |
| Proposition C.1 | Proposition 9 |
| Lemma D.1, Lemma D.2, Remark D.3 | Lemma 10, Lemma 11, Remark 12 |
| Lemma E.1, Proposition E.2 | Lemma 13, Proposition 14 |
| Equations (1.1) to (1.4) | (1) to (4) |
| Equations (2.1) to (2.3) | (5) to (7) |
| Equations (3.1) to (3.5) | (8) to (12) |
| Equations (A.1), (B.1), ... (E.4) | (A1), (B1), ... (E4) |
| Tables 1, 2 | Tables I, II |
| Figures 1, 2, 3 | the same |

## Findings

Grades: *wrong* (the printed statement is false), *gap* (true, but the text does not prove it), *unclear*, *typo*.

### Wrong

**1. Table 1, line 236. Wrong.** "4, 5: all R_l > 0". At D = 5 (n = 3) and N = 2 the number R_2 is 0: the identity of
line 421 has the factor (4 - n)N - 2, which is 0 there. This is the flat cosmology, N = (n+1)/2 = 2. Theorem 3(a)
itself is right, since it asks for l > 2/(4-n) = 2. Exact fractions at D = 5: R_2 = 0 and R_3 to R_6 > 0
(`paper_review_members.py`).

```diff
-4, 5 & all $R_\ell>0$ & by hand (Theorem~\ref{thm:real}(a))\\
+4, 5 & $R_\ell>0$ for every $\ell\ge2$, or $\ell\ge3$ at $D=5$ & by hand (Theorem~\ref{thm:real}(a))\\
```

**2. Abstract, lines 51 to 53. Wrong as it reads.** "In large dimensions there is exactly one for each large integer
m, at k^2 N = m + 3/4 + o(1)". In a fixed dimension the offset does not tend to 0 as m grows. It tends to about b/(2
sqrt n), for example 0.0144 at n = 1000. Theorem 2 has it right: theta -> 0 as nk^2 -> infinity, and nk^2 < n.

```diff
-large dimensions there is exactly one for each large integer $m$, at $k^2N=m+\frac34+o(1)$, where
-$N=(D-2)/(2(1-k^2))$ is the exponent of the term that is not smooth. For $D\ge7$ the proof in whole dimensions is
+large dimensions there is exactly one for each large integer $m$, at $k^2N=m+\frac34$ up to an error that is small when
+$(D-2)k^2$ is large. Here $N=(D-2)/(2(1-k^2))$ is the exponent of the term that is not smooth. For $D\ge7$ the proof in whole dimensions is
```

**3. Appendix E, lines 685, 709, 710. Wrong constants, the conclusion holds.** The bound |1/(1+u)^2 - 1| needs
|u|(2 + |u|)/(1 - |u|)^2, since |2 + u| <= 2 + |u|. The program used 2 - |u| (now corrected on `wip/theorem-c`). My own
derivation gives: the ball goes into itself with 0.29977 < 0.3, |h+1| <= 10.6122/|omega| and then 9.0991/|omega|, and
|E| <= 24.5735/|omega|^2. The corrected program has 0.2998, 10.61, 9.098848 and 24.572551, so the two agree.
Its printed 24.57 and 84.6 are rounded inward (24.572551 and 84.571102). Rounded outward the numbers are:

```diff
-  \Bigl|\Theta-\frac\pi4\Bigr|\le0.2685+0.3057=0.5742<\frac\pi4=0.7853\dots
+  \Bigl|\Theta-\frac\pi4\Bigr|\le0.2685+0.3067=0.5752<\frac\pi4=0.7853\dots
@@
-\item At the end of the ray $\re\omega\le-84.6$, $\im\omega\le36.8$ and $|\omega|\ge91.0$. On the path $|h+1|\le9.08/|\omega|$.
-\item $|E|\le24.53/|\omega|^2$, so $\int|E||\dd\omega|\le24.53\bigl(\frac1{84.6}+\frac2{\pi n}\bigr)\le0.3057$.
+\item At the end of the ray $\re\omega\le-84.5$, $\im\omega\le36.8$ and $|\omega|\ge91.0$. On the path $|h+1|\le9.10/|\omega|$.
+\item $|E|\le24.58/|\omega|^2$, so $\int|E||\dd\omega|\le24.58\bigl(\frac1{84.5}+\frac2{\pi n}\bigr)\le0.3067$.
```

`check_paper.py` line 47 has 24.53, 0.3057 and 0.5742 written in and must change with them.

**4. Figure 2, lines 191 to 197. The curve is not C(N).** Lemma A.2 defines C(N) by the limit w -> 0. The plot shows
(solution - analytic curve)/w^N at one finite w, 0.35 of the radius of convergence, which changes with N
(`no_echo_plane.py`, `gap`). The zeros and the signs are right. The heights are 12 to 45 percent too small:

| N | C(N)/(R/2), limit | plotted |
|---|---|---|
| 2.02 | -51.49 | -45.08 |
| 2.6 | 14.32 | 9.78 |
| 3.7 | 42.67 | 27.33 |
| 4.5 | 15.55 | 8.54 |
| 5.05 | -19.83 | -11.94 |

Either plot the limit (`paper_review_numbers.py rough` has it, from w = 10^-4 in 300 bits), or say it in the caption:

```diff
-\caption{$D=4$: the coefficient $C(N)$ of the term that is not smooth, each branch divided by its strength
-$\frac12R_\ell$ at the left integer. Every zero is a smooth member.}
+\caption{$D=4$: the difference between the solution from the center and the analytic curve at a small $w$, divided by
+$w^N$ and, on each branch, by $\frac12R_\ell$ at the left integer. It has the sign and the zeros of $C(N)$. Every zero is a
+smooth member.}
```

**5. Lines 119, 310, 715: b = 0.91026. Wrong in the last digit.** The slope of the phase at n = infinity gives b =
-(2/pi) dTheta/d eps = 0.910272. It is stable to six digits over eps = 0.0015 to 0.024 (Theta - pi/4 is odd in eps, so
the extrapolation is in eps^2). The value 0.91026 comes from fits to members at D = infinity. Nothing else changes:
the figure's 0.08 and the -0.0452 stay. Print 0.9103, or 0.91027.

**6. Line 498: "1.383". Rounded inward.** The program's largest value is 1.383197 (mine 1.383050). A bound must be
printed as 1.384. The first number, 2.249, is right (theirs 2.248769, mine 2.247862).

```diff
-Over all $n$ from 5 to 1000 the bound is at most $2.249$ in the first case and $1.383$ in the other two together.
+Over all $n$ from 5 to 1000 the bound is at most $2.249$ in the first case and $1.384$ in the other two together.
```

### Gaps

**7. Appendix C, item 3, lines 495, 496. Gap.** The text does not say that a new product counts twice. The products of
rest_j are labelled: an index triple stands for all its orders. A product with indices (p, m, m) has a child (p, m,
m+1) at j + 1, reached by raising either of its two largest indices. So from the next j on it stands for two products
of the earlier kind. My count is a weight of at most 6 for each {p, m, m}, against 3 orders. The corrected program
does this. The old text and the old program did not.

```diff
-\item \emph{$j\ge2J$, the new terms.} A product that does not come from an earlier one has two equal largest indices. It
- enters once and then falls. All of these together are at most two geometric series, whose ratios the program computes.
+\item \emph{$j\ge2J$, the new terms.} A product that does not come from an earlier one has two equal largest indices.
+ Either of the two may be the one that is raised at the next step, so it is counted twice. Then it falls as in item 2.
+ For $i>J$ also $r_i\le4qi+2$. So all of these together are at most two geometric series, whose ratios the program
+ computes.
```

**8. Appendix C, item 2, lines 491 to 494. Gap (small).** Two facts are used and not said. The factor (j+2)/(j+1)
belongs to the majorant (j+1)/3 [T^3]_(j+1), in which a_1 is replaced by t_1 = 2. And mu_i > 0 is needed for every
index that a largest index can have, i >= (2J+1)/3. The program computes it. One sentence is enough:

```diff
- (for $i\le J$) and $l_i$ (beyond). Keep the two smaller indices of a product and raise $m$ and $j$ by one. Its bound
+ (for $i\le J$) and $l_i$ (beyond). It is positive for $i\ge\frac23J$, which holds every largest index. Bound $|\rest_j|$ by
+ $\frac{j+1}3\sum|t_pt_st_m|$. Keep the two smaller indices of a product and raise $m$ and $j$ by one. Its bound
```

**9. Equation (3.4), line 224. Gap.** At S(n) = 0 the formula says a_j = 0 for every large j. That is false at the
zeros 6.1098, 8.1678 and 10.2054, where a_j grows more slowly. Also S(n) and c_n are fixed only as a product. One
change repairs both, and line 643 becomes shorter:

```diff
-a_j=S(n)\Bigl(\frac4n\Bigr)^{j}\Gamma\bigl(j+2-\tfrac n2\bigr)\bigl(c_n+O(1/j)\bigr),\qquad c_n>0 .
+a_j=\Bigl(\frac4n\Bigr)^{j}\Gamma\bigl(j+2-\tfrac n2\bigr)\bigl(S(n)+O(1/j)\bigr)\qquad(j>\tfrac n2) .
@@
-\eqref{eq:growth} holds with $S(n)c_n=\frac s\pi(\frac4n)^{2-n/2}$. So $S(n)=0$ exactly if $f_1$ is real on the bottom line.
+\eqref{eq:growth} holds with $S(n)=\frac s\pi(\frac4n)^{2-n/2}$. So $S(n)=0$ exactly if $f_1$ is real on the bottom line.
```

**10. Lemma E.1, lines 639 to 647. Gap.** It uses "the solution f_1 of Step 2" for every n > 1. Step 2 asks for lambda
>= 2M >= 256, and here lambda = n. For smaller n the solution comes from item 1 of Appendix F, where Lemma D.1 holds
with d = |omega| (kappa = infinity: a disc of radius |omega| around a point above the slit meets only the bottom line
or only the slit). Equation (3.4) for small n, and Theorem 3(b), need this.

```diff
-$\zeta\approx-\frac1{2w}\to\infty$. The solution $f_1$ of Step 2 is real on the upper side of the slit, that is for $w<0$.
+$\zeta\approx-\frac1{2w}\to\infty$. The solution $f_1$ of Step 2 is real on the upper side of the slit, that is for $w<0$.
+It exists for every $n>1$, since Lemma~\ref{lem:koebe} holds with $d=|\omega|$ above the slit (Appendix~\ref{app:real}, item 1).
```

**11. Appendix E, line 678. Gap.** "At eps = 0 the symmetry gives Theta = pi/4". The symmetry gives h_c = conj(h_1) on
the ray, so arg(h_c - h_1) is pi/2 or -pi/2, and Theta is pi/4 or -3pi/4 modulo 2 pi. Which one is a computed sign: at
the tip y_1(0) = 0.784 and y_c(0) = 0.784 i, which gives +pi/2. It decides the sign of S(n), not S(n) != 0.

```diff
-At $\varepsilon=0$ the symmetry gives $\Theta=\frac\pi4$ on the ray $\arg s=\frac\pi4$. On the bottom line $\arg z=\arg\zeta=\pi$ and
+At $\varepsilon=0$ the symmetry makes $h_c-h_1$ imaginary on the ray $\arg s=\frac\pi4$, and the computed values at the tip
+give its sign. So $\Theta=\frac\pi4$ there. On the bottom line $\arg z=\arg\zeta=\pi$ and
```

**12. Proposition E.2, item 2, line 696. Gap.** "Its three outer edges ... lie where the contraction holds." The
region of Step 2 is x - y <= -2M = -32 with M = 16. At eps = -0.0317 the corner x = -36, y = 0 of G has omega = -33.6
- 8.4i, so x - y = -25.2, which is outside. The contraction still holds there, because it needs only |omega| >= M on
the diagonal path, that is x - y <= -sqrt(2) M = -22.7. The program tests that weaker condition. The text should state
it, and say that G is drawn in s^4/4 and not in omega (both are called x + iy).

**13. Step 7, lines 619 to 622. Gap (tiny).** Cauchy's estimate bounds dB/dL' inside the disc |L' - L| <= 1, not up to
its edge. Two members may differ by up to 2 sup|theta|, so take 2 sup|theta| <= 1/2, which is free.

```diff
-$2\sup|\theta|<1$, so one such disc holds both. Since $\delta$ is real and not zero on the top line at a member, $m$ is the
+$2\sup|\theta|<\frac12$, so half of one such disc holds both. Since $\delta$ is real and not zero on the top line at a member, $m$ is the
```

### Claims against evidence

**14. Abstract, lines 54, 55: "They share only the equation". Too strong.** Both parts go through Propositions A.3 and
B.1, through (3.4), and through the same library (FLINT). What shares only the equation is the two computations of the
sign.

```diff
-computer-assisted. One part treats $7\le D\le1002$ and the other $D\ge998$. They share only the equation, and they agree
-where they overlap. We do not study the future of the singularity, and what we say on stability is numerical.
+computer-assisted. One part treats $7\le D\le1002$ and the other $D\ge998$. The two compute one sign in unrelated ways, and
+they agree where they overlap. We do not study the future of the singularity, and what we say on stability is numerical.
```

**15. Section 6, lines 344, 345: "must then fail. All of them do". Too strong for one program.** With a fault planted
in the recursion (`no_echo_whole_D.py --mutate=index` or `linear`), the bounds of Proposition C.1 still pass. At n =
50 to 53 two of the four n are even printed "certified". The run fails only because the sign is compared with a
forecast in floating point. So this program does not see a wrong recursion by its own proof. My second program
compares a_1 to a_14 with exact fractions and stops there. Say: "A fault in the recursion is seen by the sign, and by
exact fractions in the second program."

**16. Section 6, lines 339 to 341. Out of date.** The reader has finished these parts, and a second program for the
ball computations now exists (`paper_review_balls.py`, see below).

**17. Lines 305, 306, growing modes. Unclear.** Every member also has the rate 1, the shift of time. Row j has j + 1
growing rates if it is counted. The text should say "apart from the rate 1, which is a shift of t".

**18. Lines 282 to 284. Unclear.** "The first five" are rows 0 to 4. Row 5 of Table 2 was not in that comparison. My
values confirm all six rows, and agree with the second method to all its printed digits (14 or more).

**19. Lines 310, 311: "It is not derived". It can be derived, to first order.** Put y = 1 + w = nu^(-1/4) s and 1 - psi
= nu^(1/4) u with nu = n/k^2. Then (2.3) becomes u' = F (1 + (k/sqrt n)(2s/u + (1/kappa)/u^2) + second order), with F =
(su - 1)/u^2 and 1/kappa = (1 - k^2)/k^2. So to first order theta = (k/sqrt n)(A + B/kappa) with two numbers A and B
that depend on nothing. For 1/kappa = -1/2 the first order is only a change of variables, u -> u + e T and s -> s + e xi
with

    T = -1/(2u) + (5/4) s - (1/2) s^2 u + (1/4) u^3,    xi = -s^3/4,    e = k/sqrt n.

Both are real, keep the slow curve su = 1 far from the tip, and change sign once more than u and s under s -> is, u ->
-iu. So ln(u_c - u_1) changes only by real multiples of s^6, s^2, s^-2 and so on, with no constant, and no angle is left
over. Hence A - B/2 = 0, and

    theta = 2A (1 - k^2/2)/(k sqrt n) to first order, b = 2A.

From the tip in double precision A = 0.4551361 and B = 0.9102722, computed separately (`paper_review_factor.py`, which
also checks the identity by computer algebra; `--mutate` takes 1/kappa = -1/3 and exits 1). This b agrees with the slope
of the phase in finding 5. The size of the rest, O(1/(nk^2)), is still numerical: I did not bound the second order.

```diff
-\emph{The next term.} Numerically $\theta=b\,(1-\frac{k^2}2)/(k\sqrt n)+O(1/(nk^2))$ with $b=0.9103$. The factor
-$1-\frac{k^2}2$ is read off computed values at $k\to0$ and $k\to1$. It is not derived.
+\emph{The next term.} With $1+w=\nu^{-1/4}s$, $1-\psi=\nu^{1/4}u$ and $\nu=n/k^2$, \eqref{eq:planar} is
+\[
+  u'=\frac{su-1}{u^2}\Bigl(1+\frac k{\sqrt n}\Bigl(\frac{2s}u+\frac1{\kappa u^2}\Bigr)+\dots\Bigr),\qquad
+  \frac1\kappa=\frac{1-k^2}{k^2}.
+\]
+So to first order $\theta=\frac k{\sqrt n}(A+\frac B\kappa)$ with two numbers $A$ and $B$. At $\frac1\kappa=-\frac12$ the first order is
+a change of the variables $s$, $u$ by real polynomials in $s$, $u$, $\frac1u$, and it turns no angle. So $B=2A$ and
+$\theta\approx b\,(1-\frac{k^2}2)/(k\sqrt n)$ with $b=2A=0.91027$, a computed number. The rest is numerically $O(1/(nk^2))$.
```

### Earlier work

**20. Lines 133 to 137, Clark and Pimentel. Unclear credit.** I read the paper. Their range is 0 < w < 1 for the
equation of state, so the stiff fluid w = 1 is the limit and not a member of the range. They also expand at large D
and find the discrete list by asking that a Stokes jump vanishes. That is the idea of the number s in Lemma E.1, and
they should be named there too. The quotation is right. The full sentence ends "at present".

**21. Line 81. Unclear.** BCGN print k^2 as 4 pi kappa^2 = 0.577 (approximately). The paper's own table has 0.576132.
A reader will ask. Write "at k^2 = 0.577 (0.576132 in Table 2)".

**22. Lines 138 to 144. The closest work in method is not cited. Gap in credit.** Buckmaster, Cao-Labora and
Gomez-Serrano, *Smooth imploding solutions for 3D compressible fluids*, Forum Math. Pi 13 (2025), e6,
arXiv:2208.09445. Their Theorem 1.2: for gamma = 7/5 and every large odd n there is a smooth self-similar implosion
with r_n < r < r_(n+1), where r_j is the value at which the j-th Taylor coefficient at the sonic point has the
denominator 0. The proof has the plan of Theorem 1, closer than MRRS: a sign change between two neighboring
resonances, the sign of the late coefficients from the limit problem, the first 10000 coefficients in interval
arithmetic, an induction on ratios for the rest, and continuity in the parameter (their Section 1.4 and Lemma 5.1).
The project knows the paper (notes/DINF_ANALYTIC.md, notes/LIT_REVIEW.md). What is different here: gravity, one planar
equation for every dimension, all whole dimensions, and the phase argument.

```diff
 that their coefficient is not zero. Here that number is a function of the dimension, and most of our work goes into it.
+Buckmaster, Cao-Labora and G\'omez-Serrano \cite{BCG} find a smooth implosion between every two large neighboring
+resonances of one parity, for one gas. As in Appendix~\ref{app:balls}, a computer bounds the first coefficients and an
+induction the rest.
@@
+\bibitem{BCG} T. Buckmaster, G. Cao-Labora and J. G\'omez-Serrano, \emph{Smooth imploding solutions for 3D compressible
+fluids}, Forum Math. Pi \textbf{13} (2025), e6, \href{https://arxiv.org/abs/2208.09445}{arXiv:2208.09445}.
```

**23. Line 144, Bizon.** He also proves that the number of unstable modes of the j-th map is j, which is what line 323
asks for here. One clause would help the reader.

**24. Lines 765, 766.** Sandine's paper has appeared: Commun. Math. Phys. 405 (2024), 248. The other entries agree
with Crossref (Arb, Arnold, Bizon, Brady, BCGN 6359-6375, Christodoulou, GHJ, MRRS). SymPy, Zhao, GHM and
Clark-Pimentel were compared with arXiv or the project's record only.

### Unclear and typos

**25. Line 424: "the first step is strict at j = 2". Wrong word.** At j = 2 the first inequality is an equality, since
[(w+psi)^2 psi']_2 has only the kept term. The second is strict.

```diff
-$[(w+\psi)^2\psi']_j$. Then $R_j\ge((j-1)\kappa s^2-(2N+1-j))a_{j-1}\ge2N(j-2)a_{j-1}$, and the first step is strict at $j=2$. So
+$[(w+\psi)^2\psi']_j$. Then $R_j\ge((j-1)\kappa s^2-(2N+1-j))a_{j-1}>2N(j-2)a_{j-1}$ if $a_{j-1}>0$. So
```

**26. Lines 73 to 78 and Lemma A.2. Unclear.** Integers N are left out. There the general term is w^N ln w, and a
member can sit at an integer: row 0 does in every odd dimension (N = 2 at D = 5, N = 3 at D = 7, which is in Table 2).
So "which rates k give C = 0" is not the whole question. Say "an integer N needs a separate look; the flat cosmology
has one when D is odd".

**27. Remark D.3, lines 625 to 630. Unclear.** The equation at D = infinity is never written, and the reader is not
told what takes the place of "regular at the center", since the center and the cone are now both at zeta = 0. It is
the limit of (D.2) at kappa = 0 with 2L = lambda, and f_c is its solution with h -> -1 as zeta -> 0 from above. Two
sentences would do.

**28. Proof of Proposition B.1, line 452. Unclear.** J_0 is not introduced. "Let the hypothesis hold beyond J_0" is
missing.

**29. Lemma A.1, line 376. Unclear.** "The other exponent is -(n+1)/2" does not say in which variable. It is 1/y^2.

**30. Letters with several meanings.** s: the sum index (B.1), 1 + a_1 (line 419), the Stokes number (642), the
integration variable (546), the scaled tip variable (660). p: the derivative (159), an index (434), (a_1 - a_2)/2
(518). a: the metric, the coefficients, a_1 to a_3 of Step 0. m: the derivative (357), an index (453), the label of a
member. q: 1/n and the metric function of (A.1). epsilon: 1/N, n^(-1/2), and a small number in Appendix F. y: 1 + w,
Im omega, the scaled K. The text warns of two of them (lines 503 and 520). The worst for a reader is y with s in
Appendix E, item 2, next to x + iy.

**31. Figure 1.** The legend shows the rule as a dot while the plot shows a line. The sign for infinity on the axis is
much smaller than the other labels.

## Statements

*As written*: every line was derived again and holds. *With a fix*: the finding named must be applied.

| statement | verdict | how |
|---|---|---|
| Theorem 1, D = 4, 5 | proved as written | hand; exact R_l |
| Theorem 1, D = 6 | proved as written | hand |
| Theorem 1, 7 <= D <= 1002 | proved with a fix (6, 7) | own ball program, every n from 5 to 1000 |
| Theorem 1, D >= 998 | proved with a fix (3, 11, 12) | own ball program: ray, sector and constants |
| Theorem 2 | proved with a fix (13) | hand |
| Theorem 3(a) | proved with a fix (25) | hand; symbolic |
| Theorem 3(b), all but D >= 998 | proved with a fix (10) | hand |
| Theorem 3(b), D >= 998 | proved with a fix (3, 10) | own ball program |
| Proposition 2.1 | proved as written | symbolic, from the metric's Ricci tensor |
| Lemma A.1, Lemma A.2, Proposition A.3 | proved as written | hand |
| Proposition B.1 | proved as written | hand |
| Proposition C.1 | proved with a fix (6, 7, 8) | hand; own ball program |
| Lemma D.1, Lemma D.2 | proved as written | hand; symbolic |
| Remark D.3 | holds, needs its definitions (27) | hand; members at D = infinity computed |
| Lemma E.1 | proved with a fix (9, 10) | hand |
| Proposition E.2 | proved with a fix (3, 11, 12) | hand; own ball program |

## Numbers

All from my own programs, on the Mac and on dh610. Each program has a planted fault that makes it exit 1.

| printed | place | my value | verdict |
|---|---|---|---|
| R_2 to R_5 at D = 4 | l. 207-210 | 12, 405/2, 42560/9, 8859375/64 | right |
| Table 2, 24 members, N and k^2 | l. 295-300 | every printed digit; the stored values of the second method (D = 4, 7, 12, rows 0 to 4) agree to all their 14 digits | right |
| no member is missing from Table 2 | l. 286 | one sign change per interval up to row 5 or 6, at D = 4, 7, 12, 22, in steps of 1/24 in N | right |
| no member with k^2 < 1/3 at D = 4 | l. 131 | none for 1.02 < N < 3/2, same steps | right |
| 5e-10 between the two methods | l. 284 | largest 4.9e-10, all of it in the first method's rounding | right |
| rule within 0.08 of every dot | l. 125 | largest 0.0722 (D = 4, m = 4) | right |
| members at D = infinity (Figure 1) | l. 120 | nk^2/2 = 0.5, 1.316289, 2.216529, 3.152698, 4.107818, 5.074258 | right |
| zeros of S(n) | l. 320 | 4, 6.109773852, 8.167782495, 10.205442178 | right |
| those zeros are not exceptions of Theorem 3(b) | l. 320 | the two solutions at k = 1 differ at all four | right |
| signs of S(n) by n mod 4 | l. 245 | + for n = 0, 3 and - for n = 1, 2 mod 4 at every n from 5 to 1000 | right |
| bounds 2.249 and 1.383 | l. 498 | 2.247862 and 1.383050 | finding 6 |
| Theta - pi/4 = -0.0452 at n = 1000 | l. 715 | -0.045231 | right |
| b = 0.91026 | l. 119, 310, 715 | 0.910272, by two computations | finding 5 |
| 0.2685 on the ray | l. 685, 691 | 0.2004 in 128 pieces | right, not sharp |
| 24.53, 9.08, 84.6, 0.3057, 0.5742 | l. 685-710 | 24.5735, 9.0991, 84.571, 0.3066, 0.5751 | finding 3 |
| 0.575, 0.0465, 0.31, 0.2, 1.25, 36.8, 91.0 | l. 705-709 | 0.5723, 0.04725, 0.3069, 0.1931, 1.2291, 35.66, 92.59 | right |
| Figure 2 | l. 191 | zeros right, heights not C(N) | finding 4 |
| row j has j growing modes, all real | l. 305 | 12 members (10 of the 27), rates equal to five digits | right, see 17 |
| a horizon beyond the cone in D = 4, 5, 7, 12, 16 | l. 308 | a^2 blows up at 1.21 to 4.46 times the cone's x in 17 members | right |

**The second program for dimensions 7 to 1002** is `paper_review_balls.py`. It has the hypotheses of Proposition C.1 but
counts the products by labels, one by one, and compares a_1 to a_14 with exact fractions. All 996 cases n = 5 to 1000
pass, with the paper's signs: the bound is at most 2.247862 in the first case and 1.383050 in the other two, both at n =
1000. The table is `paper_review_balls.csv` (2.3 hours of one core, dh610). Controls that exit 1: n = 4 (a_J is not
separated from 0); `--mutate sign`, a wrong sign in the recursion, stopped by the exact fractions; `--mutate coef` and
`--mutate short`, stopped by the induction.

**The second program for D >= 998** is `paper_review_tip.py`. On the ray it steps from midpoints with Cauchy's
remainder. For the sector it needs one value of eps only: the solution is bounded on the edge of G for every eps in
[-0.0317, 0.0317], by the ray, the axis and the contraction. By the maximum principle it is bounded inside, so the eps
without a singular point form a closed set. The set is also open. So it is enough to cover G at eps = 0. This would also
shorten item 2 of the proof. The cover closes: from the tip, 50811 discs on 233 rays, each with a Picard bound at 420
bits, leave none of the 1369 boxes of G uncovered (19 minutes of one core, dh610). Controls that exit 1: `--mutate sign`
on the ray, `--mutate rate` in the constants, `--mutate pole` (a pole put at |s| = 2.5, arg s = pi/8: 210 boxes
uncovered), and `--mutate gap` (five neighboring rows left out): GAPSTATUS. Leaving out one row makes no hole, since the
discs overlap.

## Not checked

- **Christodoulou 1994** was not read (not on arXiv). The range 0 < k^2 < 1/3 is confirmed by a second paper only
  (arXiv:1008.4238), and the statement on the cone by the review the draft names (GHM), which I read.
- **Arnold's book** was not read. I used the theorems of Poincare and Poincare-Dulac with a parameter as they are
  commonly stated. The paper should give the section numbers.
- **Zhao, Brady, Sandine, GHJ, Bizon, Clark-Pimentel, MRRS**: the abstract, the introduction and the places cited, not
  the whole papers. The Arb and SymPy papers were not opened.
- **Growing modes**: I repeated 10 of the 27 cases, and two more at D = 16. All rates agree to the five digits I
  print. My box is 0.03 < Re < 6, |Im| < 8, in double precision. Not repeated: row 0, D = 6, D = infinity, row 3 at D
  = 5 and 12, and row 2 at D = 22.
- **"Out the same, bit for bit, on two of them"** (line 342): I did not repeat the reruns on other machines.
- **The planted errors of the paper's programs** (line 344): I ran 17, all of `no_echo_whole_D.py`, `no_echo_tip.py`,
  `no_echo_proof.py` and `check_paper.py`. All exit 1, and the runs without a fault exit 0. Not run: those of
  `no_echo_large_D.py`, `no_echo_large_D_review.py`, `no_echo_plane.py` and `no_echo_modes.py`.
- **The programs behind the paper** were read after my own derivation, not checked line by line. My programs replace
  them for the claims in the table above.
- **FLINT** is shared by both sets of ball programs.
- **How large l must be** in Theorem 1, and lambda_0 in Theorem 2: the paper gives no value and I looked for none.

## A shorter item 2 of Proposition E.2

The lemma below replaces the four families of paths and the 32 pieces of eps by a cover at eps = 0. The part to be
careful with is the first remark in the proof: a bounded edge alone does not exclude a singular point inside.

```latex
\begin{lemma}\label{lem:sector}
Let $I=[-0.0317,0.0317]$ and $s_0=96^{1/4}$, the corner $\frac14s^4=24$ of $G$. For $\varepsilon\in I$ let $y_\varepsilon$ be the
solution of \eqref{eq:short} that $h_1$ gives on the axis near $s_0$. Suppose that there is a number $Y$ such that, for every
$\varepsilon\in I$,
\begin{enumerate}
\item $y_\varepsilon$ continues along the axis from $s_0$ to the tip and from there along the ray to $\frac14s^4=-36$, and
 $|y_\varepsilon|\le Y$ on this path;
\item the three outer edges of $G$ lie where $h_1$ is defined by the contraction, and $|s/(1+Ah_1)|\le Y$ on them;
\end{enumerate}
and that $y_0$ has no singular point in $G$. Then no $y_\varepsilon$, $\varepsilon\in I$, has a singular point in $G$. So the
solution that leaves the tip along the ray is $h_1$ where the ray leaves $G$.
\end{lemma}
\begin{proof}
On $G$ one has $|\varepsilon s^2|<0.42$, so the right side of \eqref{eq:short} is analytic near $G$ for every bounded $y$. By
Picard's theorem there is a $\rho>0$, free of $\varepsilon$, such that a solution with $|y(s_1)|\le Y$ at a point $s_1$ of $G$ is
analytic and at most $2Y$ in modulus on $|s-s_1|<\rho$. Take $\rho$ so small that the $\rho$-neighborhood $G_\rho$ of $G$ has no
hole. Let $E$ be the set of all $\varepsilon\in I$ for which $y_\varepsilon$ is analytic on $G$.

\emph{A bound inside.} Let $\varepsilon\in E$. On the axis and on the ray $|y_\varepsilon|\le Y$ by (1). Along the outer edges
$y_\varepsilon$ and $s/(1+Ah_1)$ solve the same equation and agree at $s_0$, so they agree, and $|y_\varepsilon|\le Y$ by (2). So
$|y_\varepsilon|\le Y$ on the whole edge of $G$, and by the maximum principle on $G$. The maximum principle needs
$\varepsilon\in E$: a function with a pole in $G$ can be bounded on the edge. What the bound excludes is that a singular point
enters $G$ while $\varepsilon$ moves, because $y_\varepsilon$ would have to become large inside before.

\emph{$E$ is closed.} Let $\varepsilon_k\in E$ tend to $\varepsilon$. The $y_{\varepsilon_k}$ are analytic on $G_\rho$ and at most $2Y$. By
Montel's theorem a subsequence converges, locally uniformly, to a solution of \eqref{eq:short} for $\varepsilon$. Its value at $s_0$
is $y_\varepsilon(s_0)$, since the solution of \eqref{eq:contraction} is continuous in $\varepsilon$. So it is $y_\varepsilon$, and
$\varepsilon\in E$.

\emph{$E$ is open} in $I$, because solutions depend continuously on $\varepsilon$ and on the value at $s_0$ along all paths of
bounded length in $G$, and $G$ has no hole. Since $0\in E$ and $I$ is connected, $E=I$. On the ray and on the edge $x=-36$ there
is then one function, which is the last claim.
\end{proof}
```

What a program has to prove for it, and what mine finds:

| hypothesis | value |
|---|---|
| (1) both solutions on axis and ray, 128 pieces of 0 <= eps <= 0.0317 (eps and -eps by the symmetry) | Y = 4.49 |
| (2) on the edges Re omega >= 16, or Im omega >= 16, or Re omega - Im omega <= -16 sqrt 2 | holds, 24 pieces of I |
| (2) size on the edges: abs(s) <= 3.61, abs(s^4) >= 88, abs(A h) <= 0.021 | at most 3.69 |
| y_0 has no singular point in G | proved: 50811 discs on 233 rays, 0 of 1369 boxes of G uncovered |

Item 1 of the paper's proof already gives (1). So only the last line is new work, at one value of eps.

## Second reading: the corrected draft 0e025f07b

I read the changed places only. *Yes* means that the new text is right as it stands.

| finding or change | verdict |
|---|---|
| 1 Table 1; 2 abstract; 3 constants 9.10, 24.58, 84.5, 0.3067, 0.5752 | yes |
| 4 Figure 2, caption | yes; the axis label is still C(N), diff A |
| 5 b = 0.9103; 6 bounds 2.250 and 1.384 | yes (2.249 would do: the largest value is 2.248769) |
| 7, 8 Appendix C, items 2 and 3 | yes |
| 9 equation (3.4) and Lemma E.1; 10 f_1 for every n | yes; "above the slit" should be "on Omega_1", diff B |
| 11 Theta = pi/4; 13 Step 7; 14 abstract | yes |
| 12 edges of G | **no**, diff C |
| 15 to 18 Section 6, rate 1, rows 0 to 4 | yes; "the referee's program" is not introduced, see the last section |
| 20 to 24 earlier work and references | yes |
| 25, 26, 28, 29 | yes |
| 27 Remark D.3 | yes; "The cone is zeta = 0" is now said twice |
| Theorem 3(b): the set lies between 6 and 998 | yes, with one sentence missing in the proof, diff D |
| "it holds no integer" (after Theorem 3) | yes, by Theorem 1, and so computer-assisted. Say so |
| 17 zeros of S(n) up to D = 42, none in the set (Section 5) | yes, by my own code: 17 zeros for 4 < n <= 40, and at each the two solutions at k = 1 differ |
| Appendix F, item 4: M >= 128 + pi n/2 | yes |
| Appendix F, item 4: abs(h_c + 1) <= exp(Re(omega - omega_b))/4 + C/d | yes |
| "all 996 cases were run again" (Section 6) | yes, on the author's word (a sprite, 19:05 UTC); I have not seen that log. It fits: the corrected program is on main (79e530b14), the table there is the same file, and the doubled terms are below 1e-28 |
| page 7 holds seven lines, page 15 half a list | the page break before Appendix A costs a page |

**Why item 4 is right.** Left of omega_b the integral equation reads e(omega) = e(omega_b) e^(omega - omega_b) + the
integral of e^(omega - s) b, with |b| <= 34/d. That gives the second condition. The rate of delta that is left out is at
most C/d (|h_c + 1| + |h_1 + 1| + 1/d). The first part of |h_c + 1| has a bounded integral, since the exponential does.
The rest is C/d^2, whose integral over a path of length of order L is bounded, since d is at least the smaller of
|omega| and pi L/2. For h_1 the estimate of Step 2 needs |y| <= |x| and x <= -2M, and on the bottom line |y| = pi n/2.
This is what M >= 128 + pi n/2 is for. The upright part lies in the region of item 3 as soon as 4M >= |Re omega_b| + pi
n/2, which can be met because omega_b is chosen first and does not depend on kappa.

**Diff A**, `plot_rough_part.py`, the label of the vertical axis:

```diff
-"C(N), coefficient of the term that is not smooth"
+"(solution − analytic curve) / wᴺ, at a small w"
```

**Diff B:**

```diff
-It exists for every $n>1$, since Lemma~\ref{lem:koebe} holds with $d=|\omega|$ above the slit (Appendix~\ref{app:real}, item 1).
+It exists for every $n>1$, since Lemma~\ref{lem:koebe} holds with $d=|\omega|$ on $\Omega_1$ (Appendix~\ref{app:real}, item 1).
```

**Diff C.** The new sentence puts all three edges, the axis and the ray where Re omega - Im omega <= -16 sqrt 2. That
holds for the edge x = -36 and the ray only. The edge x = 24 and the axis lie where Re omega >= 16 (at least 19.9), and
the edge y = 22 where Im omega >= 16 (at least 17.0) or left of the diagonal. My diff was missing in the first reading,
so this is the sentence:

```diff
-$0\le y\le22$. (These $x$ and $y$ belong to $\frac14s^4$, not to $\omega$.) Its three outer edges, and the axis and the ray beyond
-it, lie where $\re\omega-\im\omega\le-16\sqrt2$, and the contraction of Step 2 needs no more than that. Four families of paths
+$0\le y\le22$. (These $x$ and $y$ belong to $\frac14s^4$, not to $\omega$.) On its three outer edges, and on the axis and the ray
+beyond it, $\im\omega\ge16$, or $\im\omega\ge0$ and $\re\omega\ge16$, or $\re\omega-\im\omega\le-16\sqrt2$. The contraction of Step 2 needs
+no more than that, since its path then keeps $|\omega|\ge16$. Four families of paths
```

**Diff D**, the end of Appendix F, item 5:

```diff
- tip, where the two solutions differ. So there is no exception with $n\ge996$.\qed
+ tip, where the two solutions differ. So there is no exception with $n\ge996$. There is none with $n\le4$ by part (a) and
+ Proposition~\ref{prop:late}.\qed
```

## Third reading: 778ee8ba0

Diffs A to D are in the source as I wrote them. Three things are left, none in the mathematics:

1. **The PDF is older than the source.** `echofree.pdf` was last committed at 0e025f07b, so it lacks diffs B, C and D.
2. **Figure 2 still has the old axis label.** The label was changed in `plot_rough_part.py`, but `rough_part.svg` and
   `rough_part.pdf` were last committed at fcd0d272d and say "C(N), coefficient of the term that is not smooth".
3. **The branch holds the uncorrected ball program.** On wip/paper-echo-free `no_echo_whole_D.py` counts the new terms
   once, while Appendix C, item 3 says twice. The corrected program is 79e530b14 on main. Rebase the branch on main
   before the paper is read against its programs. The table does not change.

## A sentence for Section 6

The cover ended with EXIT 0, so this can be used as it stands:

```latex
\item \emph{A second pair of programs.} A referee, another agent, derived the formulas again and wrote two programs of its own
 (\repo{paper\_review\_balls.py}, \repo{paper\_review\_tip.py}). The first proves Proposition~\ref{prop:balls} again for all 996
 values of $n$, with another count of the products, and compares $a_1$ to $a_{14}$ with exact fractions. The second proves
 the bounds of Proposition~\ref{prop:tip} again, with other steps along the ray, another argument for the sector and its
 own constants. Both pairs use the same ball arithmetic. Propositions~\ref{prop:between} and~\ref{prop:late} and
 Lemma~\ref{lem:stokes}, which turn the sign into the theorem, were read again but have no program.
```
