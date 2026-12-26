# The limits and the growing modes at D = infinity, by a second program

At D = infinity the repository has 60 solutions that repeat with a period: 1 to 50 and every fifth from 55 to 100
(`solver/inner_conv/data/ladder_law_solutions.csv`, `notes/LADDER_LAW.md`). This note solves solutions 1 to 11 again and
counts the growing modes of 1 to 5 again, with programs written for the review of the physics paper. They share no code
with the repository's solvers, and they read none of its stored fields.

**Result.** All eleven periods agree with the repository's within the last changes of the two programs. The growing
modes number 1, 3, 5, 7 and 9 for solutions 1 to 5, which is 2n - 1. The winding number and the eigenvalues give the
same count each time.

Status: numerical evidence. The changes and misses below are estimates of the error, not bounds.

## What is shared, and what is not

Shared:

- the equations at D = infinity;
- the start numbers, rounded from the repository's rows: A (the size of the first harmonic of Y at the center) to four
  decimals, and omega over the omega of solution 1 to four decimals (five for 8 to 11). The omega of solution 1 is not
  rounded. So each solve is a second method, not a second search. The last columns of the first table say how far A and
  omega moved from there;
- the scale of the variable u, which is 0.75 times the repository's column a for 1 to 7 and 0.61 times for 8 to 11;
- its rule for the least number of powers. My two sizes in J test that rule;
- the idea to solve first with A and omega held and one equation left open.

Not shared: any code, the variable (powers of u here, of u/(u + a) there), the arithmetic (the equations are evaluated
at 240 bits with python-flint here) and the linear algebra (elimination power by power from the top, in double-double).

## The periods

M is the number of the highest harmonic and J the number of powers. "a" is the scale of the variable u in each program.

| n | period, second program | M | J | a | last change in M | in J | decimals that stand | repository's period | M | J | a | difference | A moved by | omega moved by |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1.643893745125357513722869 | 49 | 84 | 0.0558 | 1.0e-35 | 1.0e-35 | 24 | 1.643893745125357513722869 | 49 | 70 | 0.07438 | +9.4e-27 | +5.3e-06 | +0.0e+00 |
| 2 | 1.496022781007737448646148 | 49 | 90 | 0.035475 | 7.3e-28 | 7.0e-35 | 24 | 1.496022781007737448646148 | 49 | 70 | 0.04728 | -4.9e-26 | +1.1e-05 | +1.6e-04 |
| 3 | 1.385298617681463145339 | 49 | 102 | 0.026625 | 6.0e-22 | 1.1e-29 | 20 | 1.385298617681463145339 | 49 | 70 | 0.03548 | +3.6e-22 | -3.5e-05 | -1.1e-04 |
| 4 | 1.298614210723507008 | 49 | 123 | 0.021525 | 1.1e-18 | 1.9e-33 | 17 | 1.298614210723503847 | 49 | 70 | 0.02868 | +3.2e-15 | +4.8e-05 | -6.5e-05 |
| 5 | 1.2282123363690376 | 49 | 134 | 0.01815 | 2.1e-16 | 9.9e-29 | 15 | 1.2282123363690320 | 49 | 80 | 0.02419 | +5.6e-15 | -4.4e-05 | +1.7e-04 |
| 6 | 1.16941764478511 | 49 | 155 | 0.01575 | 3.0e-14 | 1.8e-32 | 13 | 1.16941764478509 | 41 | 90 | 0.02099 | +2.6e-14 | +7.1e-05 | +5.2e-04 |
| 7 | 1.119251903445 | 49 | 165 | 0.01395 | 6.5e-13 | 9.0e-29 | 11 | 1.119251903446 | 41 | 98 | 0.01857 | -9.7e-13 | +1.8e-04 | +5.5e-04 |
| 8 | 1.07571926 | 41 | 173 | 0.012525 | 1.9e-08 | 1.1e-24 | 7 | 1.07571926 | 41 | 90 | 0.02053 | -2.6e-11 | +6.3e-04 | -2.3e-04 |
| 9 | 1.03742450 | 41 | 173 | 0.0114 | 3.6e-08 | 4.5e-13 | 7 | 1.03742450 | 41 | 97 | 0.01866 | +3.4e-11 | +1.0e-05 | +4.6e-06 |
| 10 | 1.0033578 | 41 | 192 | 0.010425 | 2.6e-07 | 4.5e-17 | 6 | 1.0033578 | 41 | 104 | 0.01710 | +6.1e-10 | -5.0e-05 | +8.8e-06 |
| 11 | 0.9727669 | 41 | 192 | 0.0096 | 6.4e-08 | 9.9e-10 | 6 | 0.9727669 | 41 | 110 | 0.01580 | +1.9e-09 | +4.6e-05 | -1.8e-05 |

- **Solutions 4 and 5** differ from the repository's rows by 3.2e-15 and 5.6e-15. Those are the changes that the
  repository's own table gives for 30 more powers, so its rows are short of powers there, not wrong.
- **Harmonics limit solutions 6 and up.** The last change in J is far smaller than the last change in M in each row.
- **Solution 8** did not settle with 49 harmonics: the steps stayed near 1e-8. Double-double in the Newton matrix is not
  enough there.
- **Solution 9** stalled at 5e-10 when A and omega were set free. It is closed by held solves instead: A and omega move
  by a secant method until the open equation, evaluated at 240 bits, is met. Solution 10 is closed in the same way.
- **Too few powers give a wrong root.** With 33 harmonics, solution 10 closes at J = 172, 182 and 192 on periods that
  differ by 1.2e-8 and 1.2e-13, and with 41 harmonics by 3.4e-11 and 4.5e-17. At J = 162 it goes to the period 1.00367,
  which is 3e-4 from the repository's 1.00336 (A still moved by 1e-5 when I stopped that run). The open equation then
  has almost no hold on A and omega: at the start values it is 1.3e-16 at J = 162 and 5e-3 at J = 192. So a period
  counts here only if two values of J give it.
- **Solution 11** needs the most powers. The walk from solution 10 ended on a field that is not near a solution, so the
  start is the parabola in n through this program's own fields of 8, 9 and 10 (`--trend=160`), at the rounded A and
  omega. With 33 harmonics, 182 powers close on 0.9727623, which is 4.6e-6 from the repository's period: too few powers,
  as at J = 162 for solution 10. With 192 powers the period is 0.972767009554 and with 202 it is 0.972767010549. These
  two are 9.9e-10 apart, and they close the solution.
- **The harmonics explain the rest for solution 11.** With 33 harmonics its period is 6.6e-8 above the repository's,
  which has 41. With 41 harmonics here (192 powers) it is 0.972766946453, and 1.9e-9 above. The repository's own table
  gives 3.1e-9 for more powers.

## The growing modes

A mode grows as exp(rate times tau). Every solution also has the two shifts, with rates 0 and 1, which are not counted,
and the rate 2. These three values are exact, so the largest miss of them measures the error of each run. Each count is
made twice: by the winding number of the determinant around the strip -0.1 < Re < 20, and by the eigenvalues themselves.

| n | J | M | a | winding number | growing modes | rate, second program | rate, repository | difference | repository's J, M | largest miss of 0, 1, 2 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 55 | 15 | 0.0558 | 3.00 | 1 | 2.0000000 | 2.0000000 | 0e+00 | 60, 31 | 0e+00 |
| 2 | 60 | 15 | 0.035475 | 5.00 | 3 | 2.2069764 +- 1.1873819 i | 2.2069765 +- 1.1873819 i | 9e-08 | 60, 45 | 3e-06 |
| | | | | | | 1.9999999 | 2.0000000 | 1e-07 | 60, 45 | 3e-06 |
| 3 | 75 | 17 | 0.026625 | 7.00 | 5 | 2.7578042 +- 2.2803648 i | 2.7578042 +- 2.2803650 i | 2e-07 | 80, 45 | 2e-05 |
| | | | | | | 2.1670124 +- 1.1495272 i | 2.1670133 +- 1.1495269 i | 9e-07 | 80, 45 | 2e-05 |
| | | | | | | 1.9999986 | 2.0000000 | 1e-06 | 80, 45 | 2e-05 |
| 4 | 85 | 21 | 0.021525 | 9.00 | 7 | 3.2904242 +- 3.3450524 i | 3.2904242 +- 3.3450524 i | 3e-08 | 100, 35 | 1e-05 |
| | | | | | | 2.7203511 +- 2.2276436 i | 2.7203511 +- 2.2276435 i | 1e-07 | 100, 35 | 1e-05 |
| | | | | | | 2.1392736 +- 1.1260863 i | 2.1392731 +- 1.1260866 i | 6e-07 | 100, 35 | 1e-05 |
| | | | | | | 2.0000003 | 2.0000000 | 3e-07 | 100, 35 | 1e-05 |
| 5 | 100 | 21 | 0.01815 | 11.0 | 9 | 3.8145308 +- 4.3906601 i | 3.8145309 +- 4.3906600 i | 2e-07 | 124, 31 | 4e-05 |
| | | | | | | 3.2531259 +- 3.2853742 i | 3.2531250 +- 3.2853737 i | 1e-06 | 124, 31 | 4e-05 |
| | | | | | | 2.6927845 +- 2.1923465 i | 2.6927829 +- 2.1923509 i | 5e-06 | 124, 31 | 4e-05 |
| | | | | | | 2.1183596 +- 1.1099711 i | 2.1183739 +- 1.1099760 i | 2e-05 | 124, 31 | 4e-05 |
| | | | | | | 1.9999822 | 2.0000000 | 2e-05 | 124, 31 | 4e-05 |

The repository's values for solutions 4 and 5 are those of `proof/A_all_modes_second.md`. I read them after my own
eigenvalues of both solutions were done.

**The rule for a step of the winding count.** A step along the path counts only if it turns the phase by at most a
quarter circle, each of its halves does so too, and the halves add up to the whole. Otherwise both halves are tried. The
first version halved a step only when it turned by more than 1 radian by itself. That is not enough: a turn of nearly a
full circle looks like a small one. It gave 10 and 8 zeros for solution 5, where there are 11, because one side of the
strip passes 0.06 from the rate 3.253 - 3.285 i. The planted test (`--planted`) repeats this on known zeros. With the
new rule it counts 11 on seven strips, with 6 to 48 points a side. With the old rule (`--mutate=oldrule`) it finds 9 or
10 on six of them and exits 1.

All five winding numbers in the table are made with the new rule, that of solution 5 on the strip that failed. The old
rule gave 11 for solution 5 too, on the strip around Im = 0 (`--shift=0`), whose sides pass 0.7 from the nearest rate.

**A warning on rounding.** With coefficients from transforms in double precision the same program first gave 8 to 10
growing modes for solution 3 and 10 for solution 4, with whole winding numbers. The false ones moved with J and M.
Coefficients at 240 bits and the elimination in double-double removed them.

## Commands

From `solver/newmath`, with python-flint, scipy and multidouble (`requirements-dd.txt`). DIR is an empty folder for the
fields.

```
python3 paper_review_phys_limits.py --to=7 --matrix=49 --runs=10:33,10:41,22:41,34:41,34:49 --save=DIR --csv=limits_1to7.csv
python3 paper_review_phys_limits.py --from=8 --to=8 --matrix=41 --runs=10:33,10:41,22:41 --save=DIR --csv=limits_8.csv
python3 paper_review_phys_limits.py --from=9 --to=9 --close --move=1e-13 --matrix=41 --runs=0:33,0:41,12:41 --save=DIR --csv=limits_9.csv
python3 paper_review_phys_limits.py --from=10 --to=10 --close --extra=40 --move=1e-13 --matrix=41 --runs=10:33,20:33,0:41,10:41,20:41 --save=DIR --csv=limits_10.csv
python3 paper_review_phys_limits.py --from=11 --to=11 --trend=160 --exact --close --tries=40 --path=150:33,172:33,182:33 --move=1e-13 --matrix=41 --runs=10:33,20:33,10:41,20:41 --save=DIR --csv=limits_11.csv
python3 paper_review_phys_modes.py DIR --sol=1 --J=55 --M=15
python3 paper_review_phys_modes.py DIR --sol=2 --J=60 --M=15
python3 paper_review_phys_modes.py DIR --sol=3 --J=75 --M=17
python3 paper_review_phys_modes.py DIR --sol=4 --J=85 --M=21
python3 paper_review_phys_modes.py DIR --sol=5 --J=100 --M=21 --near=0,1,2,2.12+1.11j,2.69+2.19j,3.25+3.29j,3.8+4.4j
python3 paper_review_phys_modes.py --planted
python3 second_program_tables.py
```

The last command prints the two tables from `paper_review_phys_limits.csv` and `paper_review_phys_modes.csv` and exits 1
if a difference is larger than the errors allow.

Controls, which must exit 1: `--to=2 --mutate=second` and `--to=2 --mutate=start --most=40` of the first program, and
its `nofloor` (below); `--mutate=half`, `step` and `quarter` of the second, and `--planted --mutate=oldrule`;
`--mutate=limit`, `mode` and `order` of the tables.

A held solve has to end below 1e-34 or at the floor of its steps. One that uses up its 60 steps fails. The control of
this rule needs a stored field and takes a minute. The first two commands must exit 0 and the last must exit 1:

```
python3 paper_review_phys_limits.py --to=1 --runs=10:21 --save=DIR
python3 paper_review_phys_limits.py --again=1 --close --bits=186 --runs=60:21 --move=1e-13 --save=DIR
python3 paper_review_phys_limits.py --again=1 --close --bits=186 --runs=60:21 --move=1e-13 --save=DIR --mutate=nofloor
```

**Where the rows come from.** Solutions 1 to 7 are one run of the final program (50 minutes on 3 threads). Solutions 8
to 11 were continued from this program's own stored fields, one size after the other, with the options of the commands
above but not by one command from start to end. All the controls named above have run, and each exits 1: `second` moves
the periods of 1 and 2 by 1.4e-5 and 9.8e-6, and with `start` the open equation of solution 2 does not close.

**A control that could not fail.** The first control of the periods took 1/4 as 1/4 (1 + 1e-4) in the exponent, and it
passed. It has to: the change only rescales Y. A moved by -5e-5 of itself and the periods of 1 and 2 stayed the same to
all 31 digits printed, which is a check of the program, but not a control. The control `second` changes a term that no
rescaling removes.
