# Integer relations for the limits Delta_k and the echo-free beta (#1098)

**Verdict:** not run yet. This version fixes the search; no result has been seen.

## Bases (fixed before the search)

Three kinds, 15 linear, 15 multiplicative and 9 algebraic bases. t is the target. Constants: pi, e, ln 2, sqrt 2, Gamma(1/4) = g14, Gamma(1/3) = g13, zeta(3), Catalan, j01 and j11 (first zeros of J_0 and J_1); pi2, pi3, ln2sq, piln2 are pi^2, pi^3, (ln 2)^2, pi ln 2. No constant is added after a result.

| basis | k | vector |
|---|---|---|
| L01 | 3 | t, 1, pi |
| L02 | 4 | t, 1, pi, pi2 |
| L03 | 3 | t, 1, sqrt2 |
| L04 | 3 | t, 1, ln2 |
| L05 | 4 | t, 1, pi, ln2 |
| L06 | 4 | t, 1, pi, sqrt2 |
| L07 | 3 | t, 1, zeta3 |
| L08 | 3 | t, 1, catalan |
| L09 | 3 | t, 1, e |
| L10 | 4 | t, 1, j01, j11 |
| L11 | 4 | t, 1, g14, g13 |
| L12 | 5 | t, 1, pi, zeta3, catalan |
| L13 | 6 | t, 1, pi, ln2, sqrt2, zeta3 |
| L14 | 5 | t, 1, pi, pi2, pi3 |
| L15 | 7 | t, 1, pi, ln2, pi2, piln2, ln2sq |
| M01 | 3 | log t, log 2, log pi |
| M02 | 4 | log t, log 2, log 3, log pi |
| M03 | 6 | log t, log 2, log 3, log 5, log 7, log pi |
| M04 | 5 | log t, log 2, log 3, log pi, log e |
| M05 | 5 | log t, log 2, log 3, log pi, log ln2 |
| M06 | 5 | log t, log 2, log 3, log pi, log g14 |
| M07 | 5 | log t, log 2, log 3, log pi, log g13 |
| M08 | 5 | log t, log 2, log 3, log pi, log zeta3 |
| M09 | 5 | log t, log 2, log 3, log pi, log catalan |
| M10 | 5 | log t, log 2, log 3, log pi, log j01 |
| M11 | 5 | log t, log 2, log 3, log pi, log j11 |
| M12 | 6 | log t, log 2, log 3, log pi, log j01, log j11 |
| M13 | 6 | log t, log 2, log 3, log pi, log g14, log g13 |
| M14 | 7 | log t, log 2, log 3, log 5, log pi, log zeta3, log catalan |
| M15 | 7 | log t, log 2, log 3, log pi, log e, log ln2, log zeta3 |
| A2 | 3 | 1, t, t^2 |
| A3 | 4 | 1, t, t^2, t^3 |
| A4 | 5 | 1, t, t^2, t^3, t^4 |
| A5 | 6 | 1, t, t^2, t^3, t^4, t^5 |
| A6 | 7 | 1, t, t^2, t^3, t^4, t^5, t^6 |
| A7 | 8 | 1, t, t^2, t^3, t^4, t^5, t^6, t^7 |
| A8 | 9 | 1, t, t^2, t^3, t^4, t^5, t^6, t^7, t^8 |
| A6even | 4 | 1, t^2, t^4, t^6 |
| A8even | 5 | 1, t^2, t^4, t^6, t^8 |

## Digits kept (fixed before the search)

Delta_k: the last size of solution k in `paper_review_phys_limits.csv`. Its error is the larger of `change` (the move from the next smaller size) and `minus_ladder` (another program's value). A target keeps the most digits d for which that error, propagated to first order, is at most half a unit of the last kept digit. beta_n: all digits in `no_echo_beta.csv` (the `spread` is smaller than the last digit); the sign of beta_5 is dropped. `hp/data/dinf_window.csv` does not exist here.

| target | digits | value | error |
|---|---|---|---|
| Delta_1 | 26 | 1.6438937451253575137228694 | 9.43e-27 |
| Delta_2 | 26 | 1.496022781007737448646148 | 4.94e-26 |
| Delta_3 | 21 | 1.38529861768146314534 | 6.00e-22 |
| Delta_4 | 15 | 1.29861421072351 | 3.16e-15 |
| Delta_5 | 14 | 1.228212336369 | 5.61e-15 |
| omega_1 | 26 | 3.8221359049580500853896954 | 2.19e-26 |
| omega_2 | 25 | 4.19992622234479848035301 | 1.39e-25 |
| omega_3 | 21 | 4.53561797217092723594 | 1.96e-21 |
| omega_4 | 14 | 4.8383771371784 | 1.18e-14 |
| omega_5 | 14 | 5.1157158425509 | 2.34e-14 |
| omega_1^2 | 26 | 14.608722875969492475314301 | 1.68e-25 |
| omega_2^2 | 25 | 17.6393802731394496419996 | 1.16e-24 |
| omega_3^2 | 21 | 20.5718303894799140705 | 1.78e-20 |
| omega_4^2 | 14 | 23.409893321571 | 1.14e-13 |
| omega_5^2 | 14 | 26.170548581727 | 2.39e-13 |
| Delta_1/Delta_2 | 26 | 1.0988427221796800129006931 | 4.26e-26 |
| Delta_2/Delta_3 | 22 | 1.079928011125565362089 | 4.68e-22 |
| Delta_1/Delta_3 | 21 | 1.18667103550330400524 | 5.14e-22 |
| beta_1 | 40 | 0.9102721693394650799301819764659909278987 | 5.00e-41 |
| beta_3 | 40 | 0.1013234477446201307399478390892574807029 | 5.00e-41 |
| beta_5 | 40 | 0.01136373688974282370820207323281260809997 | 5.00e-42 |
