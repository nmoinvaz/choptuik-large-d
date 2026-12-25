# Referee's report on paper/physics (draft of December 2026)

Read: `paper/physics/main.tex` at 5edfaa3f2, 474 lines, 6 pages, with its check program and `values.tex`, before the
notes. Line numbers are those of that file. The paper was not edited. My programs are
`solver/newmath/paper_review_phys_*.py`.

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
| 4 to 4.3 | 6 | 2.2e-6 |
| 4.3 to 4.5 | 14 | 9.6e-6 |
| 4.5 to 5 | 71 | 6.1e-5 |
| 5 to 5.5 | 40 | 5.1e-4 |

At D = 5 they print 3.22176 +- 1e-5 and 0.41322 +- 1e-5. We have 3.2217019 and 0.4131269, six and nine of their errors
away. The authors' later paper settles it without our data. I fitted one polynomial to Table 3 at D from 3.6 to 4.3 and to
Ref. [14] from D = 5.75 to 9, 10 or 12, 25 fits with residuals below 2e-6. They give 3.22170 (from 3.22167 to 3.22173) at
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
4.8e-6, the 12 others lie between D = 21 and 27. All 47 values between D = 5.75 and 20.5 agree to the rounding, 5e-7.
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
