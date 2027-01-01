# The sixth echoing solution in Reiterer and Trubowitz's coordinates (#1326)

**Verdict.** Not yet reached; see the sections below as they are filled.

## 1. Forecast

Written before any solve; the script and its output are in the raw folder `I1326-s6low-dh370`. Two rules:

- A: the polynomial in 1/(D−2) through the 5 stored solution-6 points nearest in that variable.
- B: solution 5's period times the ratio solution 6 / solution 5, the ratio a polynomial in 1/(D−2) through the 5 nearest
  D stored for both. Solution 5 below D 6 is itself a polynomial extrapolation.

| D | rule A | rule B |
|---|---|---|
| 7 | 9.6539 | 9.6529 |
| 6.5 | 10.8553 | 10.8493 |
| 6 | 12.3937 | 12.3588 |
| 5.5 | 14.3867 | 14.1898 |
| 5 | 16.9407 | 15.9285 |

## 2. The milestone: D 7.4 and 8 on 96 points

Log-grid states mapped by `solver/rt/log_to_rt.py` (96 points, nodes 0.042, 0.165, 0.28, 0.385, 0.49, 0.595, 0.7, 0.81,
0.915) and solved with `rtshoot newton --kc=192 --ks=320 --weak=224 --tau_c=1e-9 --full=1 --fast=1 --iter=12
--noise=1e-12,1e-16,1e-19 --curve=1e-8 --pass=3e-5 --tol=3e-5` (stage a). Start B is start A with μ multiplied by 1 + 5.9×10⁻⁶,
which moves the period of the start by +1.0×10⁻⁵ (max |F| 1.2×10⁻⁵, constraint 1.2×10⁻⁶). *Numerical evidence.*

| D | start | Δ | minus stored | rows error | constraint | time | peak GB |
|---|---|---|---|---|---|---|---|
| 7.4 | log-grid state | 8.8740149987726 | +1.6×10⁻¹⁰ | 1.1×10⁻⁶ | 3.1×10⁻¹² | 1:48:15 | 1.8 |
| 7.4 | B, period +1.0×10⁻⁵ | 8.8740149987943 | +1.8×10⁻¹⁰ | 1.1×10⁻⁶ | 3.1×10⁻¹² | 1:49:40 | 1.8 |
| 8 | log-grid state | 7.9279553716095 | +1.5×10⁻⁸ | 8.6×10⁻⁷ | 1.4×10⁻¹² | 2:39:08 | 1.8 |

The two starts at D 7.4 meet to 2.1×10⁻¹¹. "Rows error" is the solver's own error by the rows, which at noise 10⁻¹⁹ is the
width of the prior (about 10⁻⁶), not a bound on Δ. Three threads each at D 7.4, two at D 8, one process each.

A second stage (noise 10⁻¹⁹ to 10⁻²⁶, `--tol=1e-9 --pass=1e-9`) was started and stopped. At D 7.4 it spent 4 h in 14 and 16
steps at noise 10⁻¹⁹ and moved Δ by 10⁻⁹ to 8×10⁻⁹ (A 8.8740149977, B 8.8740150004). At D 8 it reached noise 10⁻²² with
Δ = 7.9279553786 (+2.2×10⁻⁸ from the stored period, rows error 2.1×10⁻⁷). So the stored D 8 period holds to 2.2×10⁻⁸ either way.

D 7.6 has no state in either raw repository, and the D 8 state used is the one of macbook layout, not the one behind the stored period.

## 3. The walk below D 7.4

Every point ends at noise 10⁻¹⁹ (stage a). The start is a Lagrange polynomial in ln(D − 2) through the log-grid states of
D 7.4, 8, 8.25, 8.5, 8.8, 9.1, 9.4 and 9.7 mapped to 96 points, and, below D 7.2, the solved state above (no state at D 7.6
or 7.8 exists). It is not tapered. *Numerical evidence.*

| D | start | max \|F\| of the start | Δ | rows error | time |
|---|---|---|---|---|---|
| 7.2 | ln(D − 2) | 3.5×10⁻⁵ | 9.246608112082 | 1.5×10⁻⁹ | 5:11:52 |
| 7.2 | 1/D, taper 12 | 2.1×10⁻⁵ | 9.246605971960 | 5.6×10⁻⁹ | 5:32:51 |

The forecast of the ratio to solution 5 was 9.2467 (−9×10⁻⁵ from the solve); the last step at noise 10⁻¹⁹ moved Δ by 1.6×10⁻¹².

The two D 7.2 solves both end SOLVED and their last steps at noise 10⁻¹⁹ move Δ by 1.6×10⁻¹² and 8.5×10⁻¹², but they
differ by 2.1×10⁻⁶. Each moved 1.6×10⁻⁵ and 9×10⁻⁶ from its start (9.246592 and 9.246597). So at noise 10⁻¹⁹ with
tolerance 3×10⁻⁵ the weak directions stay near the start, and D 7.2 is not a settled value: the rule "two starts within
10⁻⁷" fails by a factor 20. The D 7.4 starts met to 2×10⁻¹¹ because they began from a converged log-grid state. *Numerical
evidence.*
