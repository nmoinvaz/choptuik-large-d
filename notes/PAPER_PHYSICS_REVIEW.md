# Referee's report on paper/physics (draft of December 2026)

Read: `paper/physics/main.tex` at 5edfaa3f2, 474 lines, 6 pages, with its check program and `values.tex`, before the
notes. Line numbers are those of that file. The paper was not edited. My programs are
`solver/newmath/paper_review_phys_*.py`. While I wrote this, the papers agent applied findings 1 to 3 and 12 (cb47a5a54). I
read the new lines too, and they are right.

**Verdict.** The equations are right: I derived (6) to (10) again from the metric. The periods, the exponents and the
limit hold, and the limit can now be stated without an assumption (finding 4). Section III.B gives the wrong cause for
its main piece of evidence and must be rewritten (1). One sentence on Gundlach's form is false (2). The comparison with
Ref. [12] leaves out the 121 rows that disagree (3).

Severity: **A** wrong as printed. **B** more is claimed than was run or shown. **C** credit. **D** unclear, or small.

## A. Wrong as printed

**1. Lines 242-245, the stop at D = 259.9. A, wrong cause.** The text gives the fold at 259.9, and the parting of the two
forms by 3.5e-8 at D = 253 and 0.049 at 259.9, as what the growing violation does. The repository says otherwise. That run
summed the series at the light cone to order 130 at every D. The exponent of the unwanted solution, n/2 + 2.6, passes 130
near D = 257, and the cut then removes the condition of analyticity.

| D | order minus exponent | period, order 130 minus order 135, both in Choptuik's form |
|---|---|---|
| 249.01 | 3.9 | +3.3e-9 |
| 252.61 | 2.1 | -3.0e-7 |
| 256.95 | -0.1 | -2.7e-4 |
| 258.07 | -0.7 | -3.5e-3 |

The table is `notes/LARGE_D_BASICS.md` section 5, D3. `notes/WALLS.md` says "the cut is most of the wall". A run at order
293 in the same form goes past 259.9. So these numbers say nothing on the momentum constraint. Appendix A of the paper
itself names this difficulty as one of "every form".

There is clean evidence, and it is better than the fold:

- *One state, both forms, the same orders* (`hp/data/form_pivots.csv`, raw `I1088-dh610/out/cond.log`). The largest pivot
  of the linear system is 4.9e5, 1.1e13, 1.2e28 and 6.4e44 at D = 50, 100, 200 and 245.56 in Choptuik's form. In
  Gundlach's it is 23, 406, 1564 and 875. The growth follows 0.7^-(n-1), and 0.7 is the last node.
- *One guess at D = 250, both forms* (issue #1088, F271). The residual of the start is 1.5e-11 in Gundlach's form and
  1e192 in Choptuik's.
- *Which error does it* (`notes/LIT_GAPS_DSS.md` 2.1, `solver/lit_gaps_dss/pole_mc.py`, D = 68). A relative change of
  1e-8 in a at the light cone, which breaks the momentum constraint, reduces the radius of convergence of the series there
  from 0.585 to 0.214. The series is needed at 0.3. A change of 1e-2 in m with a computed again from the constraint leaves
  0.404.
- *The second stop, D = 265.08* (F386, issue #1087). At D = 263.5987 Choptuik's form, order 293, has its period 4.4e-7
  from the fit of direct solves. Gundlach's form on the same nodes, orders and held harmonics has it at 7e-12. Orders 250
  to 350 change nothing. Gundlach's form with these held harmonics passes 265.08 without a fold. This comparison isolates
  the form at D = 263.6. It does not at 265.08, where the nodes and the series variable differ too, as the issue says.

Text for lines 242-245:

```latex
The solver then has to start very close to the solution, and closer with each dimension. At $D=68$ a relative change of
$10^{-8}$ in $a$ alone at the light cone cuts the radius of convergence of the power series there from $0.585$ to
$0.214$, in $1-x^2$, and the series is needed at $0.3$. A change of $10^{-2}$ in $m$ leaves the radius at $0.404$, if $a$
is computed again from the momentum constraint. The linear system shows the same growth. At $D=245.56$ its largest pivot
is $6.4\times10^{44}$ in this form and $875$ in Gundlach's, for the same state and the same orders. Started from the same
guess at $D=250$, the two forms have the residuals $10^{192}$ and $1.5\times10^{-11}$.

With continuation in $D$ we could follow this form to $D=265.08$. At $D=263.6$ its period is off by $4\times10^{-7}$, and
that of Gundlach's form, on the same nodes and with the same orders, by $7\times10^{-12}$. Where both forms are resolved
they agree: to $4.1\times10^{-12}$ at $155$ dimensions from $74$ to $228$.
```

If a sentence on 259.9 stays, it belongs to Appendix A, "The light cone":

```latex
A run with the fixed order $130$ stopped at a fold at $D=259.9$, just after $\sigma$ had passed $130$. With order $293$
the same run goes on.
```

`check_paper.py` pins the old numbers under "forms", so its pin and its mutation change with the text.

**2. Lines 265-266, "nothing is left that grows like x^-n toward the center". A, false.** The scalar field has such a
solution in every form. At a = c = 1 and small x, Eq. (pm) reads x p' = p - (n/2)(p + m), x m' = m - (n/2)(p + m). Its
exponents are 1 and -(n - 1), and the second belongs to p = m, which is the static field phi ~ x^-(n-1). The repository
knows it: `notes/FACTORED_FORM_S.md` ("E grows like x^-n"), `notes/LARGE_D_INNER.md` ("the fast scalar mode x^-n"). It also
decides the period, by the condition that it is absent at the center. What Gundlach's form removes is the second growing
solution, that of the metric. The reader will ask why one of the two hurts and the other does not, so the text must say
that the one that remains is a property of the solution and is held by the regularity at the center. Text:

```latex
An error in $p$, $m$ or $c$ enters the metric divided by $n$. The violation of the constraint, which grows like
$x^{-(n-1)}$, is gone. The scalar field still has a solution that grows like this, the one that is singular at the center.
It is part of the problem in every form: the period is the one for which it is absent.
```

**3. Line 298, "The 20 periods of Ref. [12] agree with ours to 2.5e-6". A, a selection.** Table 3 of Ref. [12] lists 258
periods from D = 3.05 to 5.5, not 20. The 20 stored in `hp/data/published_delta.csv` all have D at most 4. I read the
whole table and compared it with ours (interpolated where we have no row).

| D | rows | largest difference |
|---|---|---|
| 3.05 to 4 | 130 | 2.6e-6 |
| above 4, to 4.3 | 6 | 2.1e-6 |
| above 4.3, to 4.5 | 13 | 9.6e-6 |
| above 4.5, to 5 | 70 | 6.1e-5 |
| above 5, to 5.5 | 39 | 5.1e-4 |

The papers agent then read the same table on its own. The two readings have the same 258 dimensions, and no value differs.
Its file is the one kept.

At D = 5 they print 3.22176 +- 1e-5 and 0.41322 +- 1e-5. We have 3.2217019 and 0.4131269, six and nine of their errors
away. The authors' later paper settles it without our data. I fitted one polynomial to Table 3 at D from 3.6 to 4.3 and to
Ref. [14] from D = 5.75 to 9, 10 or 12, 22 fits with residuals below 2e-6 (`paper_review_phys_table3.py`, which reads
`hp/data/published_table3_eegj.csv`; its control `--mutate=shift` exits 1). They give 3.22170 (from 3.22167 to 3.22173) at
D = 5 and 3.10968 at 5.5. Ours are 3.221702 and 3.109683, theirs 3.221761 and 3.110196. So Table 3 is off there, and the
cause is known: both papers say that their expansion at the light cone, cut at low order, cannot tell the analytic
solution from the singular one as D grows. Text for line 298:

```latex
\item \emph{Published values.} Of the $258$ periods in Table~3 of Ref.~\cite{EckerEtAl2026}, those up to $D=4.3$ agree with
ours to $2.6\times10^{-6}$. Above it the difference grows, to $5.9\times10^{-5}$ at $D=5$ and $5.1\times10^{-4}$ at
$D=5.5$. The later values of Ref.~\cite{EckerEckerGrumiller2026b}, from $D=5.75$ on, agree with ours, and a polynomial
through both sets of published values below $D=4.3$ and above $5.75$ passes through our periods at $D=5$ and $5.5$ to
$3\times10^{-5}$ and $9\times10^{-6}$.
```

The 237 values of Ref. [14] are the complete list in the file of the comparison, and its counts are right: 225 agree to
4.8e-6, the 12 others lie between D = 21 and 27. All 48 values between D = 5.75 and 20.5 agree to the rounding, 5e-7.
Figure 1 draws the 20 stored points of Ref. [12] only, so the reader does not see the difference either.

**4. Lines 66 and 119-126, the limit. A for the error, and the assumption can go.** "The error is the spread of twelve
fits, times 2.7" is not what the program does. `hp/data/ladder_fit_real.json` has half the spread h = 1.78e-24 and the
standard error of the central fit s = 2.18e-24. The error is 2.7154 times the larger, which is s. The spread would give
4.8e-24.

The value itself is better than the text says. I solved the equations at D = infinity directly
(`paper_review_phys_limit.py`, python-flint, 170 bits). It does not use the program of the 20 solves or of the fit:

| M | J | theta points | last power | last harmonic | Delta |
|---|---|---|---|---|---|
| 41 | 120 | 96 | 4.9e-30 | 9.0e-11 | 1.6438937451253575137228694094290632659 |
| 61 | 170 | 128 | 1.9e-41 | 3.0e-15 | 1.6438937451253575137228694094290632738 |

Here M is the highest harmonic of the field, J the highest power of u, and the series are scaled by rho = 41/1024. The two
agree to 8e-36. The value is 4.1e-25 above Eq. (1), 0.07 of its error, and 2.8e-19 inside the certified ball. A third
program has it too: row 1 of `solver/inner_conv/data/ladder_law_solutions.csv` (origin/wip/i1326-rule, M 49, J 70)
gives 1.6438937451253575137228694, the same distance 4.09e-25. The control `--mutate=weight` changes one coefficient by
1e-20 of itself and exits 1. Text for lines 119-126, and "if Delta is a power series in 1/D" goes in line 66:

```latex
Put $n=D-2$. At $D=\infty$ the equations have a limit that can be solved by itself~\cite{math}. It gives
\begin{equation}
 \Dinf=1.64389374512535751372286940942906327,
\label{eq:limit}
\end{equation}
where 41 and 61 harmonics agree in every digit shown. The value lies inside the proved interval
$1.643893745125357514\pm8.7\times10^{-19}$ of Ref.~\cite{math}. The solves at finite $D$ lead to the same number. Twenty of
them between $D=250$ and $8000$, fitted by polynomials in $1/D$, $1/(D-1)$ and $1/(D-2)$, give
$1.643893745125357513722869\pm5.9\times10^{-24}$. The error is $2.7$ times the standard error of the fit, with the factor
measured on synthetic data with a known limit. The first correction is $\Delta\approx\Dinf+10.375286/n$.
```

## B. More claimed than run or shown

**5. Line 105, "We solved for the critical solution at 2727 values of D". B.** 196 of the 2727 rows have the method "fit":
they lie between D = 217 and 5657 and are values of the fit in 1/D, as Appendix A says. 35 more, near D = 3, are graded
preliminary. Text:

```latex
We solved for the critical solution at 2531 values of $D$, not all of them integers.
```

`make_values.py` should count the rows whose method is not "fit". Appendix A can then say "196 further values".

**6. Lines 38-39 and 70, "at least seven further echoing solutions", "at least eight". B.** The paper's own grades do not
support the words "at least". Solution 7 has no solved point (12 preliminary, 1 not resolved), solution 8 has one
preliminary point and no limit, and solution 5 has two solved points. If the new values of tonight do not raise the
grades, the abstract should count the solved ones:

```latex
We find at least five further echoing solutions, and preliminary signs of two more.
```

The limits at D = infinity are stronger, and they carry the claim now. At first they came from one program
(`ladder_law_solutions.csv`). I solved them again with a program of my own (`paper_review_phys_limits.py`, results in
`paper_review_phys_limits.csv`). The section "The limits, solved again" at the end has the table and says what the two
programs share.

**7. Table II, "computed for D: 3.00005 to 8000" for solution 2. B, a gap.** There is no solve between D = 12 and 36. The
rows below were found from the side of low D with another program and form, so the reader should know why the two parts are one
solution. They are, as far as I can see: one polynomial of degree 16 in 1/(D - 1) passes through all solved rows from
D = 4.2 to 60 to 5e-9, and the count of growing modes is three on both sides (D = 8 and 55). The row at D = 6.5 (Gundlach,
48 points, graded preliminary) lies 3.8e-5 off that curve and should be replaced or dropped. Text for the caption:

```latex
Solution 2 has no solve between $D=12$ and $36$. One smooth curve fits both parts to $5\times10^{-9}$.
```

**8. Lines 264-265, the bound 1/(n - 1 + min q). B, its condition is missing, and it fails at D = 4.** The proof needs
n - 1 + min q > 0 (`notes/SLAVING_BOUND.md`, Lemma 1). Here q >= 0 where x >= c, but between the center and the light cone q is
negative in narrow windows of tau. On stored states of the critical solution (`paper_review_phys_minq.py`, values in
`paper_review_phys_minq.csv`; controls `sign` and `metric` exit 1):

| D | min q | n - 1 + min q | (n - 1) times the largest norm of the inverse |
|---|---|---|---|
| 4 | -1.812 | -0.81221 | 0.9943 |
| 4.25 | -1.376 | -0.12625 | 0.9885 |
| 4.5 | -1.080 | 0.41962 | 0.9929 |
| 5 | -0.715 | 1.2854 | 0.9968 |
| 6 | -0.375 | 2.6254 | 0.9990 |
| 10 | -7.61e-2 | 6.9239 | 0.9999 |
| 45.0507 | -8.32e-4 | 42.05 | 0.9996 |
| 100 | -7.55e-5 | 97 | 0.9999 |
| 250 | -4.82e-6 | 247 | 1.0000 |
| 1000 | -7.54e-8 | 997 | 1.0000 |

So the condition holds from about D = 4.3 up, and min q is about -75/n^3 at large D. At D = 4 and 4.25 the formula gives a
negative number and says nothing. The inverse is harmless there too: its measured norm stays below 1/(n - 1) at every D
in the table. (The windows are narrow. A minimum over the 64 or 96 stored angles misses them at large D: at D = 1000 it
reads -2.9e-8 in place of -7.5e-8.) Text:

```latex
inverse has $L^2$ norm at most $1/(n-1+\min q)$ if $n-1+\min q>0$. This holds on the critical solution for $D\ge4.5$: there
$\min q=-1.08$ at $D=4.5$, $-0.076$ at $D=10$, $-7.6\times10^{-5}$ at $D=100$ and $-7.5\times10^{-8}$ at $D=1000$. At $D=4$
it does not, since $\min q=-1.81$, and the bound says nothing.
```

**9. Lines 285-287, "Every printed number of three or more digits, and every mode count, is compared with its file". B.**
Several are compared with a sentence of a note, of METHODS.md, README.md or of the math paper: the held-out solves (2e-22),
the check at 80 digits (1e-33), the 224 stored solutions, the two later solves, the first solution's counts at D = 30, 45
and 61. And a list `FREE` of fourteen numbers is exempt. 225 for 224 came through this way. Text:

```latex
Every printed number of three or more digits, and every mode count, is compared with its file, or with the note that
records it, by \file{paper/physics/check\_paper.py} in Ref.~\cite{repo}.
```

**10. Line 356, "Gundlach ... 48-64 points". B, small.** Six of the best rows have 32 points (D = 250, 300, 360, 432, 519
and 1414). It is "32--64".

**11. Line 193, "one, at D = 4, 30, 45 and 61". B.** `notes/MODE_COUNT.md` has D = 61 at one resolution only, and its
box covers 0 < Re lambda < 6.6. Text: "one, at $D=4$, $30$ and $45$, and at $D=61$ at one resolution".

## C. Credit

**12. Lines 37 and 107, the largest period. C, missing.** The maximum is a result of Ref. [12]: "D_crit = 3.755726 +- 1e-6:
Delta = 3.466772 +- 1e-6" (its Eq. (70), Sec. 5.2). The paper prints the same with more digits and names nobody. Text for
line 107:

```latex
The period is largest at $D=3.755725$, where it is $3.46677169$. Ref.~\cite{EckerEtAl2026} found this maximum, at
$D=3.755726(1)$ with $\Delta=3.466772(1)$.
```

In the abstract: "The period has its known maximum, $3.4668$, at $D=3.756$."

**13. Lines 57-58, "Evolutions gave them to a few percent for 3.5 <= D <= 14". C, wrong range.** Bland's thesis, which the
sentence cites, goes down to D = 3.02: Table 4.4 has ten rows from 3.02 to 4, the lowest with Delta = 2.083 +- 0.024 and
gamma = 0.1379 +- 0.0042 (`notes/LIT_REVIEW.md`, row B1). So evolutions saw the fall below the maximum first. They came
closer to D = 3 than the direct solves of Ref. [12]. Our value at 3.02 is 2.2033, five of his errors higher. The figure
does not show these points, and the caption cites the thesis. Text:

```latex
Evolutions gave them to a few percent for $3.02\le D\le14$~\cite{...}. Bland's thesis~\cite{Bland2007} has the lowest
dimensions, and already shows $\Delta$ and $\gamma$ falling toward $D=3$.
```

**14. Lines 134-135, the value 1/2. C.** Ref. [12] states it as a conjecture and refers to Emparan and Herzog, Rev. Mod.
Phys. 92, 045005 (2020), arXiv:2003.11394. Their Sec. X.C writes: "as D grows large, gamma approaches the value 1/2. In
fact, the data are well approximated by" (1 - 1/D)/2, from the exponents of Sorkin and Oren and of Bland et al. They are
not cited here. Bland et al. extrapolate to 0.466, but Bland's thesis goes further: gamma(infinity) = 0.493 +- 0.007 from D up to 14 (its Eqs. 4.43 to 4.45),
and it proposes 1/2. I read pp. 159 to 161. The fit in Fig. 2 of Rozali and Way is Bland's. The merged paper credits all of them. First text:

```latex
The value $1/2$ was expected. Emparan and Herzog read it off the exponents known up to $D=14$~\cite{EmparanHerzog2020},
Rozali and Way found it for scalar stars at large $D$~\cite{RozaliWay2018}, and Ref.~\cite{EckerEtAl2026} conjectures it.
```

**15. Lines 202-204, "Gundlach writes of 'the unique solution'". C, exact but one-sided.** Both quotations are exact:
Gundlach, arXiv p. 14, "the unique solution of the resulting eigenvalue problem coincides with Choptuik's attractor to
numerical precision", and Ref. [12], p. 8, "In practice, only a single such solution exists, so the CSC and its echoing
period Delta are uniquely determined." But neither excludes a second one, and both say so on the page before. Gundlach, p. 7:
"One would therefore expect this boundary value problem to have at most a discrete set of solutions. Numerically I have
constructed one such solution. Locally it is unique." Ref. [12], p. 7: regularity "reduces the continuum of solutions to a
discrete set of allowed echoing periods". Quoting only the first halves makes them say more than they did. Text:

```latex
For the scalar field we found no earlier report of a second echoing solution in the papers cited here. Both
Gundlach~\cite{Gundlach1997} and Ref.~\cite{EckerEtAl2026} expect a discrete set of solutions from the count of free data
and conditions, and both found one: Gundlach writes that ``locally it is unique'', and Ref.~\cite{EckerEtAl2026} that ``in
practice, only a single such solution exists''.
```

**16. Credits that I checked and that stand.** Koike, Hara and Adachi (gamma from the growing mode). Gundlach 1995 and 1997
(the constraint solved for a at each x, his Eq. (19); one mode at D = 4; gamma = 0.374 +- 0.001). Martin-Garcia and Gundlach
(3.445452402(3), their Eq. (58); a from a linear equation in tau with a^-2; the argument on a homogeneous equation with
periodic solutions is their case j, for the metric function C). Ref. [12] (the step in x with its Eq. (32e), the range 3.05
to 5.5, the exponent "alpha >~ 0.15" as a lower bound, Delta -> 0 as D -> 3 as conjecture 4). Ref. [14] (up to D = 200). Bizon,
Chmaj and Schmidt (a second echoing solution, two growing modes, the conjectured family). Clark and Pimentel, whose words are
"each successive higher central density branch examined ... has one additional physical growing mode": add "of the branches
they examined". Winicour (the Bianchi identity as an equation in r for the constraint, his Eqs. around (40)). Ida (no black hole,
under the dominant energy condition). Hirschmann and Eardley (the argument principle).

## D. Unclear, or small

**17. "Strength" has two meanings.** In lines 49 to 52 it is the parameter eta of the data. In line 71, the caption of
Table II and line 184 it is the size of the field at the center, which the paper never defines. Text for line 184: "Each
has a larger first harmonic of the field at the center than the one before", or the quantity that was used.

**18. Terms that a reader cannot resolve.** "Choptuik, tilted" (Table III) is never explained. "Three forms": the list
names the third only, by its authors. "Points" in Table III and "harmonics" in the text count the same thing in two ways,
and the rule is not given. "Held" harmonics appear before the text says why any are held.

**19. Line 238, "That is a factor of 1.6e29".** Say "at least a factor of": the exponent has a^2 >= 1 in it.

**20. Line 154, "has no black holes".** Ida's theorem assumes the dominant energy condition. Text: "has no black holes if
the matter satisfies the dominant energy condition~\cite{Ida2000}, as the scalar field does".

**21. Line 327, "We ask that phi changes sign after half a period".** This restricts the search, and the reader of Sec. II D
should know it. Text to add there: "All our solutions change the sign of the field after half a period. We did not look for
others."

**22. Line 206, "whose members have one growing mode more each time".** Clark and Pimentel say it of the branches that they
examined. Add these words.

**23. Lines 307-310, the acknowledgments. A question for Nathan, not for the text.** They name three people and say what
they said in private. Each should have agreed to that sentence before the paper goes out.

**24. Figure 2, left.** Curves 3 to 8 have no labels there and lie on each other. "Curves 3 to 8 as on the right" in the
caption is enough.

## The last reading, dc6eef858 and cc0d5af06

I read dc6eef858 again as a whole and sent eight items for this paper. They are settled on main (fbeb81046, cf691172b, a7e98750c):

| item | outcome |
|---|---|
| 1. the bound on the inverse needs n - 1 + min q > 0 | the text gives the eleven dimensions where it was checked, and says that the bound says nothing at D = 4 |
| 2 to 7. wording and credit | in |
| 8. what the test of the smooth curve uses | the text reads "through its periods"; the coordinator checks which points the test uses |

Section II D of cc0d5af06 is new. I compared its text, Table II and Figure 2 with `ladder_law_solutions.csv` and
`ladder_law_count.csv`. Every period is rounded correctly, and the sentence on the count of zeros claims no more than was run.
Nothing is wrong there.

## The limits, solved again

Each solution starts from two numbers, A and omega, rounded to four or five digits. A is the size of the first harmonic of
Y(0, theta). No stored field of the ladder is read, by itself or as a check on the way. The table is
`paper_review_phys_limits.csv`, last run of each solution (`paper_review_phys_limits.py`).

LIMITSTABLE

"Decimals that stand" is the number of decimals that the last change in the harmonics and the last change in the powers
leave alone. It is an estimate, not a bound.

What the two programs share:

- the equations at D = infinity;
- the start numbers A and omega, which I rounded from the ladder's rows;
- the size of the variable u (the ladder's column a), and the rule of `notes/LADDER_LAW.md` for the least number of powers. My
  changes in J test that rule: when the period was set free at too few powers, the solve went to a wrong root;
- the idea of a held solve: A and omega are fixed, one equation is left open, and only then is the period set free.

What they do not share: any code, the variable (powers of u here, of u/(u + a) there), the arithmetic (python-flint at 240
bits for the residual here), and the linear algebra (elimination power by power from the top, here in double-double).

LIMITSSENTENCE

**Modes at D = infinity**, on my own fields (`paper_review_phys_modes.py`, table `paper_review_phys_modes.csv`). Two counts that
must agree: the winding number of the determinant, and the eigenvalues found by Arnoldi's method.

MODESTABLE

A warning for anyone who repeats this: the count is very sensitive to rounding from solution 3 on. With coefficients from
transforms in double precision my own program first gave 8 to 10 growing modes for solution 3 and 10 for solution 4, with whole winding numbers. The
false ones moved with J and M. With coefficients at 240 bits and the elimination in double-double they are gone.

## What I checked, and how

| what | how | result |
|---|---|---|
| Eqs. (A1), (6) to (10) | sympy, from the wave equation and the two constraints (`paper_review_phys_eqs.py`); controls `sign`, `slicing` exit 1 | right |
| the exponent -(n - 1) of p + m at the center | the same program | right, finding 2 |
| the limit, Eq. (1) | direct solve at D = infinity, two truncations (`paper_review_phys_limit.py`); control exits 1 | right, finding 4 |
| 10.375286/n | my own derivative at D = infinity, 10.37529; the differences at D = 1e4 and 1e5 | right |
| periods at D = 1000, 400, 200 | my own solver, 10 digits | right |
| Eq. (2) and gamma in Table I | 1/gamma at D = 1000 and 1e4 less two terms, times n^3: 517.8 and 525.0, against the fit's third term 525.8 | right |
| modes of solutions 1, 2, 3 at D = infinity | my own winding numbers, every step at most 1 radian (`paper_review_phys_modes.py`) | MODESRESULT |
| Table II, the crossing, the peak, the minimum, 22%, 31, 5.2, 4.0 and 1.4 digits, 2^97 | recomputed from `solutions_all_D.csv` | right |
| Appendix B | both formulas from the printed constants: 3.7e-6 and 2.8e-7 for Delta, 2.6e-7 for gamma | right |
| the citations | arXiv texts of thirteen papers, opened by me | findings 12 to 16 |
| not checked | the solves near D = 3, the solutions 4 to 8 at finite D, the counts at D = 8, 55 and 65, Lean | |
