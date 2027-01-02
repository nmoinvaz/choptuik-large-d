# Does smoothness on the past light cone fix how the center climbs before a reversal? (#1326)

Notation of [FLIP_WAVE.md](FLIP_WAVE.md). Work in progress; section 2 was written and committed before any search.

## 1. What must be absent outside (*by hand*, outside the field is small)

Beside the exact reversal the small field Φ obeys a linear wave equation in the plane (U, v), v = 0 the past light cone.
A half period takes U to U e^(w₀), v to v e^(−w₀) and Φ to −e^(−nh/2) Φ. So what is not smooth at v = 0 is a sum

Σ a_q v^(λ_q) (1 + O(Uv)), λ_q = (nh/2 + iπ(2q + 1))/w₀, q = 0, 1, 2, …

Each term runs in along the rays v = const. That is the wave that must be absent. Allowed is all that is smooth there: the wave of the center, what the field at rest and the reversals throw back of it, and the tails of the later reversals.

- **Where it is read.** The flux against the weight v^(−λ_q)(1 + …), less the tails, is −2λ_q w₀ a_q on every curve.
- **The tails count at q = 0 only:** 0.3 to 0.6 of the sum of the absolute parts there, 3×10⁻⁵ at q = 1, 10⁻⁹ at q = 2.
- **All powers ask for the whole course.** One complex number for each q is as much as one real function over half a
  period. So the course from reversal to reversal, h and the place v are asked for together.

## 2. Forecast, 2027-01-02, before the first search

Seen before: the solved courses of solutions 4 to 6, the measure on them and on wrong climbs, and its singular values at
solution 4 for 19 bumps in the field and the place of the cone: 1.8, 1.0, 0.57, 0.37, 0.25, 0.22, 0.09, 0.07, … per
unit of √2φ, where the measure at the solved course is 0.012. So eight or nine numbers are fixed to 0.05 or better.

1. **Climb alone,** fall of solution 6, D 4: F from 2.5 to 0.5 before the reversal within 0.1 of the solved one; L =
   6.84 within 3 %; F′ at the reversal 47 ± 3.
2. **Everything free,** F as a pole pair of the known strength 1/√(D − 1) and four odd harmonics, so 11 numbers with h
   and v, from a start that misses by 10 %: h within 0.5 %, v within 0.03, L within 4 %, the least rate within 0.05.
3. **It fails** to fix more than about ten numbers: with six harmonics the last ones stay where they start.

## 2b. Second forecast, 2027-01-02, before the condition at the pole was read on any course

Seen before: from the calculated fall and from the solved side the search ends at L = 5.1 to 5.4 and 6.7 to 6.8 (solution
4, D 4, solved 6.60) with as little left over. Condition (by hand, *formal*): with t = T − T_s, T_s the time of the pole,
√2 dφ/dT − 1/(s t) holds no whole power of t. In τ the rate next to its pole is then (1/s)(1/u − 1/2 + …), so the part of F
that stays finite there has to be −1/(2s).

1. The solved course meets it within 3 % of 1/s as far as the family can tell; the search that ended at L = 5.4 misses it
   by more than 20 %. The planted course misses it too, by 5 to 50 %, since it was made without it.
2. With the condition as two more equations both starts end within 2 % of each other, at L = 6.7 ± 0.2, v = 1.20 ± 0.02.
3. h and the climb at 1 before the reversal move by less than 0.1 and 5 %.
