# Integer relations for the limits Delta_k and the echo-free beta (#1098)

**Verdict.** No closed form found. In 819 searches (39 bases, 21 targets) both programs agree that no relation of height
up to the chance limit Hmax exists, except one: Delta_4 against the quartic `3 29 -31 104 -76` (height 104, below). It
is not accepted, and more digits of Delta_4 refute it. The bases are in the next section, the heights excluded in the
table of Power. This is numerical evidence from two programs, not a proof.

`python3 solver/newmath/integer_relations.py run solver/newmath/integer_relations.csv --procs=4 --random=200` writes the
CSV, a row per basis and target, in 14 minutes (exit 0; a second run gives the same file). `summary` prints the counts.

## Bases (fixed in commit 261ef8730 before any search)

15 linear, 15 multiplicative and 9 algebraic. Constants: π, e, ln 2, √2, g14 = Γ(1/4), g13 = Γ(1/3), ζ(3), G (Catalan),
j01 and j11 (first zeros of J₀ and J₁); π², π³, (ln 2)², π ln 2 as products. k is the number of integers.

- Linear, over (t, 1, ...), k = 2 + the list: L01 π; L02 π, π²; L03 √2; L04 ln 2; L05 π, ln 2; L06 π, √2; L07 ζ(3);
  L08 G; L09 e; L10 j01, j11; L11 g14, g13; L12 π, ζ(3), G; L13 π, ln 2, √2, ζ(3); L14 π, π², π³;
  L15 π, ln 2, π², π ln 2, (ln 2)².
- Multiplicative, over (log t, log 2, ...), t = a product of powers of the constants, k = 1 + the list:
  M01 2, π; M02 2, 3, π; M03 2, 3, 5, 7, π; M04 to M11 2, 3, π and one of e, ln 2, g14, g13, ζ(3), G, j01, j11;
  M12 2, 3, π, j01, j11; M13 2, 3, π, g14, g13; M14 2, 3, 5, π, ζ(3), G; M15 2, 3, π, e, ln 2, ζ(3).
- Algebraic, a polynomial in t with powers 0..n: A2 to A8 (k = n + 1); A6even 0, 2, 4, 6; A8even 0, 2, 4, 6, 8.

## Targets and digits kept

The 21 targets, with their digits (`targets` prints the values): Delta_1 26, Delta_2 26, Delta_3 21, Delta_4 15, Delta_5
14; omega_k = 2π/Delta_k 26, 25, 21, 14, 14; omega_k² 26, 25, 21, 14, 14; Delta_1/Delta_2 26, Delta_2/Delta_3 22,
Delta_1/Delta_3 21; beta_1, beta_3, beta_5 (sign of beta_5 dropped) 40.

For Delta_k the last size of solution k in `paper_review_phys_limits.csv`, with the error the larger of `change` and
`minus_ladder`, propagated to first order. The digits are the most for which that error is at most half a unit of the
last kept one. Delta_1 (26) is 2.8×10⁻¹⁹ from the certified center of proof/A_all.md, inside its ± 8.7×10⁻¹⁹; the digits
beyond that enclosure are numerical. `hp/data/dinf_window.csv` does not exist in this checkout. beta: the 40 digits of
the file (the `spread` column is smaller than the last digit).

## Power

With d digits and k integers up to H, (2H)^k 10^-d relations are expected by chance. Hmax is the largest H with fewer
than 0.001; a relation is accepted only at height ≤ Hmax/100 (a margin of 100 in height, 100^k in chance). Cells are
Hmax / Hacc:

| k | d=14 | d=15 | d=21 | d=22 | d=25 | d=26 | d=40 |
|---|---|---|---|---|---|---|---|
| 3 | 2320 / 23 | 5000 / 50 | 500000 / 5000 | 1077217 / 10772 | 10772173 / 107721 | 23207944 / 232079 | 1077217345015 / 10772173450 |
| 4 | 281 / 2 | 500 / 5 | 15811 / 158 | 28117 / 281 | 158113 / 1581 | 281170 / 2811 | 889139705 / 8891397 |
| 5 | 79 / 0 | 125 / 1 | 1990 / 19 | 3154 / 31 | 12559 / 125 | 19905 / 199 | 12559432 / 125594 |
| 6 | 34 / 0 | 50 / 0 | 500 / 5 | 733 / 7 | 2320 / 23 | 3406 / 34 | 733899 / 7338 |
| 7 | 18 / 0 | 25 / 0 | 186 / 1 | 258 / 2 | 694 / 6 | 965 / 9 | 96534 / 965 |
| 8 | 11 / 0 | 15 / 0 | 88 / 0 | 118 / 1 | 281 / 2 | 374 / 3 | 21084 / 210 |
| 9 | 8 / 0 | 10 / 0 | 50 / 0 | 64 / 0 | 139 / 1 | 179 / 1 | 6457 / 64 |

- 135 of the 819 rows have Hacc = 0 (14 to 15 digits with k ≥ 5, 21 digits with k ≥ 8, and so on): they exclude to Hmax
  but could not have accepted anything. All of Delta_4, Delta_5, omega_4, omega_5 and their squares (14 to 15 digits)
  have little power: for them only k = 3 and 4 bases reach Hacc ≥ 2.
- The formula counts a relation and its negative twice. Random numbers (`calibrate --random=300`) have a relation of
  height ≤ H, where the formula says 0.3, in 31 to 42 of 300 for the linear and multiplicative bases and 89 to 92 of 300
  for A3; so the chance count is right to a factor of about 2 for the algebraic kind and conservative for the others.
- Over the 819 rows the formula's chance at Hmax sums to 0.81. One near miss was found.

## Near miss

| basis | target | digits | relation | height | chance | Hacc |
|---|---|---|---|---|---|---|
| A4 | Delta_4 | 15 | 3 + 29 t − 31 t² + 104 t³ − 76 t⁴ = 0 | 104 | 3.9×10⁻⁴ | 1 |

Both programs return it, so it holds at 15 digits within the test's tolerance. Its height is 100 times Hacc, so it does
not count. A relation that is chance at this height is expected about once in the table (0.81).

**More digits refute it.** The 15 digits come from `minus_ladder`, 3.2×10⁻¹⁵, which is the error of the other program's
value. The last two sizes of `paper_review_phys_limits.csv`, 41 and 49 harmonics, agree on Delta_4 to 1.1×10⁻¹⁸. The
polynomial's root lies 3.2×10⁻¹⁴ away. `python3 solver/newmath/integer_relations.py nearmiss
solver/newmath/integer_relations.csv` prints both numbers (exit 0; `--mutate=root`, which puts the root in the place of
Delta_4, exits 1).

No other row has a relation at any height ≤ Hmax.

## Controls

- **Planted truths.** For each of the 273 (basis, digits) pairs and each kind, relations of height 10, 100, 1000 (and
  Hmax/4 when that is above 1000) are planted in numbers cut to the digits of the targets (a random relation; algebraic:
  an irreducible polynomial and one of its real roots), and both programs must return exactly that relation, when the
  height is below Hmax (otherwise `n/a`). 0 of 273 pairs failed. `check` runs them alone, exit 0.
- **Mutations.** `check --mutate=lastdigit` (the last kept digit of each planted number moved by 5) exits 1 with 266 of
  273 pairs failing; the 7 left are algebraic pairs at 14 to 21 digits where the derivative factor of the tolerance
  exceeds 5 units. `check --mutate=cap` (search height cut to 1/20 of the planted) exits 1 with 272 failing (the one
  left, A8 at 14 digits, has only `n/a`).
- **Random numbers.** 200 random numbers of the same digits for each pair (54 600 searches): 0 accepted. 68 near misses
  (55 expected by the formula: 5 linear, 12 multiplicative, 51 algebraic, most near 1 or 2 where powers of t − 1 are
  tiny). 4 disagreements, all algebraic: 2 numbers near 1 and 2 with two different valid relations (one returned by
  each program), and 2 relations at the chance limit (height 219 of Hmax 258; 10 of 10) that LLL found and PSLQ
  missed. So PSLQ is not complete near Hmax; a find by either program counts as a disagreement. The real rows have 0.
- **Two programs.** `mpmath.pslq` (a candidate failing the exact bound is retried at 1/4 of the tolerance) and
  `flint.fmpz_mat.lll`. A relation is valid if |Σ m_i F_i| ≤ u Σ |m_i F_i'(t)| (u the last kept digit's unit), and is
  accepted only if both return it, its height ≤ Hacc, and both return it again with the last 4 digits dropped.
- The exclusion is the programs' result, not a proof: LLL is not guaranteed to find the shortest vector, and the digit
  counts are first-order propagations of `change` and `minus_ladder`, which are disagreements, not enclosures. Only
  Delta_1 to 18 digits has an enclosure.
