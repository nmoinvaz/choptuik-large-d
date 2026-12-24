# Are the echoing solutions sheets of one function of complex D? (#1326, #1236)

**Verdict.** No pair of solutions is shown to be joined. *Numerical evidence*.

| Pair | Verdict |
|---|---|
| 1 and 2 | no joint branch point where planted ones are found (region G below); elsewhere undecided |
| 1 and 3 | the same |
| 2 and 3 | undecided, by the rule set before the real run |

A join here is a square-root branch point at a complex e\* (e = 1/(D − 2)) that both solutions have, with
(Δᵢ + Δⱼ) and (Δᵢ − Δⱼ)² regular there. The planted joins carry a jump the size of the pair's real difference. Region G
is the set of planted places where the quadratic approximants (section 2) find such a join, with the conjugates:

| \|e\*\| | \|D\* − 2\| | Angles of e\* at which a planted join is found |
|---|---|---|
| 0.01, 0.02 | 100, 50 | 20°, 60°, 90°, 130°, 160° |
| 0.05, 0.1, 0.2 | 20, 10, 5 | 20°, 60°, 90° |
| 0.3, 0.45 | 3.3, 2.2 | 20°, 60° |

For 1 and 3, whose difference is 1.7 times larger, the joins at |e\*| up to 0.2 were planted with their own jump and are
found at the same angles. The 0.3 and 0.45 rows were planted with the jump of 1 and 2 only.

G is a set of planted points, not a proof for the area between them. It does not cover:

- the negative real axis of e. The one singularity of Δ₁ known near the data besides its cut at D = 3 is there, near
  e = −0.055 (#1098; its type is open, F292). Neither method finds a join planted at −0.0547 or −0.2, so whether that
  singularity joins two solutions is not tested.
- the left half plane beyond |e\*| = 0.02, and |e\*| above 0.45.
- jumps much smaller than the real difference. A jump 10⁻² or less of it is found only in a narrow wedge near the
  positive real axis.

Task step 5 (the same with A) applies only to a "joined", and there is none.

## 1. The rows and their accuracy

Leave-one-out misses, from `accuracy`:

| Solution | D | Rows | Median | Largest |
|---|---|---|---|---|
| 1 | 3 to 4 | 41 | 1×10⁻⁹ | 2×10⁻⁶ |
| 1 | 4 to 6 | 8 | 4×10⁻⁸ | 1×10⁻⁷ |
| 1 | 6 to 12 | 30 | 7×10⁻¹³ | 9×10⁻¹⁰ |
| 1 | 12 to 36 | 283 | 2×10⁻¹⁷ | 6×10⁻¹⁴ |
| 1 | 36 to 74 | 1792 | 3×10⁻¹⁷ | 1×10⁻¹² |
| 1 | 74 to 300 | 356 | 7×10⁻²⁵ | 8×10⁻¹⁶ |
| 1 | above 300 | 36 | 4×10⁻²² | 3×10⁻¹⁰ |
| 2 | 36 to 74 | 6 | 4×10⁻¹¹ | 3×10⁻¹⁰ |
| 2 | 74 to 170 | 4 | 2×10⁻¹² | 3×10⁻¹² |
| 2 | 170 to 8000 | 15 | 2×10⁻¹³ | 6×10⁻¹³ |
| 3 | 47 to 74 | 7 | 8×10⁻¹⁰ | 3×10⁻⁸ |
| 3 | 74 to 170 | 5 | 7×10⁻¹¹ | 9×10⁻¹¹ |
| 3 | 170 to 1291 | 11 | 7×10⁻¹¹ | 3×10⁻¹⁰ |

Solution 1's error in a row is its stored `err`, at least 10⁻¹⁵ and at least the median miss of the rows around it. For
solutions 2 and 3 it is the leave-one-out miss. Solution 3's rows also carry a truncation error from the omitted
harmonic. 13 of its 23 rows store its size, up to 6×10⁻⁸. It is smooth in D, so no test on the rows can see it.

## 2. Three tests

- **Quadratic approximants** (mpmath): P f² + Q f + R = 0 fitted to one function, in a variable that maps both cuts
  (e ≥ 1 and the negative axis) away. A branch point is a zero of Q² − 4PR off the real axis that recurs.
- **Poles of rational approximants** (python-flint), in the same kind of variable, for Δ₁, Δ₂, Δ₃, s = Δᵢ + Δⱼ and
  p = (Δᵢ − Δⱼ)². It shares only the reader with the first test.
- **The degree of the difference**: the lowest polynomial degree that fits Δᵢ − Δⱼ on the rows of solution j. A join
  near those rows makes the difference singular there. A planted join counts as excluded when it does not fit at 2
  degrees above the real difference's, with and without the plant's pole (below).

A branch point found by the first two counts only if it recurs both without and with Gaussian noise of 10⁻¹⁴ added to
the rows. That rule and the third test were added after the first real run.

A plant has the real D values and the real errors, with noise of that size. Its two sheets are built on the stored cut
formula of Δ₁ (#1206). Their difference is the real difference's straight line in e times
√((1 − e/e\*)(1 − e/ē\*)), divided by 1 + e/|e\*| to hold down its growth. That divisor puts a pole at −|e\*|, so the
near and strong grids were also run without it, with the same angles found by the first test.

## 3. What the planted tables show

- The first rule set, that the second root of an approximant of Δ₁ forecasts Δ₂, fails: the second sheet is never
  recovered. It was withdrawn before any real row was read. No verdict rests on a forecast.
- Unrelated functions with the same cut give no point that survives the noise rule.
- Functions with branch points at different places give the first function's own point. So a point found in Δ₁ alone
  cannot say which pair it joins, and would read "undecided".
- The quadratic approximants give a false point in 1 of 105 planted tables of Δ₁. The rational poles do so in 42 of
  105, mostly along the cut they draw from a branch point.
- The 25-row tables (Δ₂, and p) find none of 12 planted points by either test. So a "joined" could not have been
  confirmed from them.

## 4. What the real rows show

- **Quadratic approximants on Δ₁.** Without noise, two points near e = 0.0272 + 0.0057i and 0.0142 + 0.0019i. Noise
  of 10⁻¹⁴ removes both, while joins planted at the same two places survive noise of 10⁻¹⁰. They come from the rows'
  fine structure. Δ₂ and Δ₃ give no point.
- **Rational poles.** Δ₁ gives one point, −0.232 + 0.042i, without noise only. p for solutions 1 and 3 gives one at
  0.189 + 0.178i with and without noise. The sparse tables find no planted point, and Δ₁ shows no branch point there,
  so it carries no weight.
- **Forecasts.** The second root says nothing about the other solution: in all six directions the typical accepted
  fit's second root is as far from the other solution as the first solution is.
- **Differences.** Δ₁ − Δ₂, Δ₁ − Δ₃ and Δ₂ − Δ₃ fit polynomials of degree 10, 8 and 7. Planted joins of the real
  jump size are excluded out to:

| Pair | All of 10°, 45°, 90°, 135°, 170° | Some angles |
|---|---|---|
| 1, 2 | \|e\*\| ≤ 0.02 | 10°, 45° at 0.03 |
| 1, 3 | \|e\*\| ≤ 0.01 | 10°, 45° at 0.02 |
| 2, 3 | \|e\*\| ≤ 0.005 | 10°, 45°, 90° at 0.01 |

This agrees with G near the data. It also speaks for 2 and 3, where the earlier rule gave no reading: no join with a
jump like theirs within 0.005 of e = 0. The verdict there stays "undecided", since this test came after the real run.

The real crossings at D 44.42, 46.49 and 49.18 are not joins: the solutions differ there.

## 5. Reproduce

From the repository root, with mpmath and python-flint. Each command uses at most 4 processes and ran in under 10
minutes on an M5 Pro that was shared with other jobs; the longest, a strong grid with noise, took 9.9. `RUNS` is any
directory.

```
python3 hp/solution_sheets.py check                                    # --mutate=sheet|noise|branch|smooth exit 1
python3 hp/solution_sheets.py accuracy --out=RUNS/accuracy.csv
python3 hp/solution_sheets.py plants --grid=G --floor=F --out=RUNS/plants_G_F.csv
python3 hp/solution_sheets.py plants --grid=G --floor=F --shape=bare --out=RUNS/plants_G_bare_F.csv
python3 hp/solution_sheets.py plants --grid=G --floor=F --pair=13 --out=RUNS/plants_G_13_F.csv
python3 hp/solution_sheets.py real --out=RUNS/real.csv
python3 hp/solution_sheets.py difference --pair=P --out=RUNS/difference_P.csv
python3 hp/solution_sheets.py table --runs=RUNS
python3 hp/solution_sheets.py score
```

- `plants` without options: G is strong, far, weak, weaker, near, named, echo or sparse, F is 0 or 1e-14. Sparse runs
  at F 0 only; echo also at 1e-10.
- `--shape=bare` and `--pair=13`: G is near or strong.
- `difference`: P is 12, 13 or 23.
- `table` writes [`hp/data/solution_sheets.csv`](../hp/data/solution_sheets.csv), and `score` prints this note's numbers
  from it.
