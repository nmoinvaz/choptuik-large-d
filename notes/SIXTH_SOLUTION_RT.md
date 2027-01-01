# The sixth echoing solution in Reiterer and Trubowitz's coordinates (#1326)

**Verdict.** The shooting solver does not carry solution 6 below D 7.4 on its own. At D 7.4 it started from a converged
log-grid state and returned 8.8740149987726, which is 1.6×10⁻¹⁰ from the flow program's value on its second grid. At D
7.2 it started from a predicted state, and two starts ended SOLVED at 9.246608112 and 9.246605972, 3.9×10⁻⁵ and 3.7×10⁻⁵
above the flow program's 9.2465691850, with printed row errors of 1.5×10⁻⁹ and 5.6×10⁻⁹. So the walk stops at D 7.2, and
no D 7, 6 or 5 value and no score of the cone, w or f is given. *Numerical evidence.*

## 1. Forecast

Written before any solve; the script and its output are in the raw folder `I1326-s6low-dh370`. Two rules:

- A: the polynomial in 1/(D−2) through the 5 stored solution-6 points nearest in that variable.
- B: solution 5's period times the ratio solution 6 / solution 5, the ratio a polynomial in 1/(D−2) through the 5
  nearest D stored for both. Solution 5 below D 6 is itself a polynomial extrapolation.

| D | rule A | rule B |
|---|---|---|
| 7 | 9.6539 | 9.6529 |
| 6.5 | 10.8553 | 10.8493 |
| 6 | 12.3937 | 12.3588 |
| 5.5 | 14.3867 | 14.1898 |
| 5 | 16.9407 | 15.9285 |

## 2. The milestone: D 7.4 and 8 on 96 points

Log-grid states mapped by `solver/rt/log_to_rt.py` (96 points, nodes 0.042, 0.165, 0.28, 0.385, 0.49, 0.595, 0.7, 0.81,
0.915) and solved with
`rtshoot newton --kc=192 --ks=320 --weak=224 --tau_c=1e-9 --full=1 --fast=1 --iter=12`
`--noise=1e-12,1e-16,1e-19 --curve=1e-8 --pass=3e-5 --tol=3e-5`
(stage a). Start B is start A with μ multiplied by 1 + 5.9×10⁻⁶, which moves the period of the start by +1.0×10⁻⁵ (max
|F| 1.2×10⁻⁵, constraint 1.2×10⁻⁶). *Numerical evidence.*

| D | start | Δ | minus stored | rows error | constraint | time | peak GB |
|---|---|---|---|---|---|---|---|
| 7.4 | log-grid state | 8.8740149987726 | +1.6×10⁻¹⁰ | 1.1×10⁻⁶ | 3.1×10⁻¹² | 1:48:15 | 1.8 |
| 7.4 | B, period +1.0×10⁻⁵ | 8.8740149987943 | +1.8×10⁻¹⁰ | 1.1×10⁻⁶ | 3.1×10⁻¹² | 1:49:40 | 1.8 |
| 8 | log-grid state | 7.9279553716095 | +1.5×10⁻⁸ | 8.6×10⁻⁷ | 1.4×10⁻¹² | 2:39:08 | 1.8 |

The two starts at D 7.4 meet to 2.1×10⁻¹¹. "Rows error" is the solver's own error by the rows, which at noise 10⁻¹⁹ is
the width of the prior (about 10⁻⁶), not a bound on Δ. Three threads each at D 7.4, two at D 8, one process each.

A second stage (noise 10⁻¹⁹ to 10⁻²⁶, `--tol=1e-9 --pass=1e-9`) was started and stopped. At D 7.4 it spent 4 h in 14 and
16 steps at noise 10⁻¹⁹ and moved Δ by 10⁻⁹ to 8×10⁻⁹ (A 8.8740149977, B 8.8740150004). At D 8 it reached noise 10⁻²²
with Δ = 7.9279553786 (+2.2×10⁻⁸ from the stored period, rows error 2.1×10⁻⁷). So the stored D 8 period holds to
2.2×10⁻⁸ either way.

D 7.6 has no state in either raw repository, and the D 8 state used is the one of macbook layout, not the one behind the
stored period.

## 3. The walk below D 7.4

Every point ends at noise 10⁻¹⁹ (stage a). The start is a Lagrange polynomial in ln(D − 2) through the log-grid states
of D 7.4, 8, 8.25, 8.5, 8.8, 9.1, 9.4 and 9.7 mapped to 96 points, and, below D 7.2, the solved state above (no state at
D 7.6 or 7.8 exists). It is not tapered. *Numerical evidence.*

| D | start | max \|F\| of the start | Δ | rows error | time |
|---|---|---|---|---|---|
| 7.2 | ln(D − 2) | 3.5×10⁻⁵ | 9.246608112082 | 1.5×10⁻⁹ | 5:11:52 |
| 7.2 | 1/D, taper 12 | 2.1×10⁻⁵ | 9.246605971960 | 5.6×10⁻⁹ | 5:32:51 |

The forecast of the ratio to solution 5 was 9.2467, which is 9×10⁻⁵ above the solve; the last step at noise 10⁻¹⁹ moved Δ by
1.6×10⁻¹².

The two D 7.2 solves both end SOLVED and their last steps at noise 10⁻¹⁹ move Δ by 1.6×10⁻¹² and 8.5×10⁻¹², but they
differ by 2.1×10⁻⁶. Each moved 1.6×10⁻⁵ and 9×10⁻⁶ from its start (9.246592 and 9.246597). So at noise 10⁻¹⁹ with
tolerance 3×10⁻⁵ the weak directions stay near the start, and D 7.2 is not a settled value: the rule "two starts within
10⁻⁷" fails by a factor 20. The D 7.4 starts met to 2×10⁻¹¹ because they began from a converged log-grid state.
*Numerical evidence.*

## 4. The flow program at D 7.2 and 7.4

`solver/newmath/flow_period` solves the same period from a different function (the flow of H on light rays). The
solution is the same, and the two programs share no code. Its first grid G1 has 20, 24 and 18 points and order 50, its
second G2 26, 30 and 22 and order 60 (`flow_period_solves.csv`). The flow states of solution 6 that I used are all G1.
D 7.2 starts from the polynomial in D through the flow states at D 7.05, 7.15, 7.25, 7.35, 7.4 and 7.5 (period
9.246569176358 at the start). Both solves end **NOT SOLVED** by the program's own rule: the next correction of the
state is 10⁻¹⁶ to 2×10⁻¹⁵ and the goal is 10⁻¹⁷. The residual is 10⁻²⁵ and the period moves by less than 2×10⁻¹⁷ in
the last step. The rule was not loosened. *Numerical evidence.*

| D | program | period | minus G2 |
|---|---|---|---|
| 7.2 | flow, G1 | 9.246569173447 | −1.2×10⁻⁸ |
| 7.2 | flow, G2 | 9.246569185009 | 0 |
| 7.2 | RT start A (before the solve) | 9.246592 | +2.3×10⁻⁵ |
| 7.2 | RT start B (before the solve) | 9.246597 | +2.8×10⁻⁵ |
| 7.2 | RT solve A, rows error 1.5×10⁻⁹ | 9.246608112082 | +3.9×10⁻⁵ |
| 7.2 | RT solve B, rows error 5.6×10⁻⁹ | 9.246605971960 | +3.7×10⁻⁵ |
| 7.4 | flow, G1 | 8.874014986445 | −1.2×10⁻⁸ |
| 7.4 | flow, G2 | 8.874014998610 | 0 |
| 7.4 | stored log-grid period, error 2.8×10⁻¹¹ | 8.874014998613 | +2.6×10⁻¹² |
| 7.4 | RT solve from the log-grid state | 8.874014998773 | +1.6×10⁻¹⁰ |

The ± here are differences between grids and between starts, not bounds. At D 7.2 the solver left its start: the solves
moved 1.6×10⁻⁵ and 9×10⁻⁶ and ended farther from the flow value than the starts were (2.3×10⁻⁵ and 2.8×10⁻⁵). They
moved in the same direction and by different amounts, so the two differ by 2.1×10⁻⁶. The true miss is 2.6×10⁴ and
6.6×10³ times the printed row error. My forecast of the second start, two values within 10⁻⁷, failed by a factor 20, and
the start independence that solution 5 showed at D 6 did not hold here either.

The flow program was also started from the RT states A and B (`flow_period.py start`). It does not take them: the series
residual of the start is 0.18, each Newton step is refused (step 0.000) and the period wanders to 9.24698. Only A on G1
was run. The RT state is not a smooth enough start for the series on the light cone.

## 5. What the stored periods of solution 6 rest on

The stored periods of solution 6 at D 7.4 and up are log-grid solves (`hp/data/points_log_s6_s11.csv`). My RT solves at
D 7.4 and 8 began from those states and kept them, so their agreement (1.6×10⁻¹⁰ and 1.5×10⁻⁸) shows that the start was
a solution and is no second determination. The flow program on G2 is the independent one: at D 7.4 it is 2.6×10⁻¹² from
the stored period. Every RT value below D 7.4 rests on an RT start and is off by 4×10⁻⁵ at D 7.2.
