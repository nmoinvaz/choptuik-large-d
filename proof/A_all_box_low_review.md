# Review of the second certificate for every real e in [1/2000, 9/2500] (#361, #89, P2)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-24. Under review: section 14 of
[A_all_box_second.md](A_all_box_second.md), `solver/inner_conv/nk_box_second.py` (sha256 7c2be774, the program that made
all 32 records) at 76b82bd53, and the records of I361-box-lower-macm3 (raw-data commit 39377f3ad). My programs, in
`solver/inner_conv`: `nk_box_low_check.py` (shares only the centre files), `nk_box_low_lean.py` (the program's intervals
in less memory) and `nk_box_low_faults.py`. Logs, records and `forecast.md`: folder I361-box-low-review-sprite of the
raw-data repository. Points 1 to 8 below follow the task's steps.

## Verdict

**The claim stands for every real D ≥ 279.8**, indeed for every real e in [0, 9/2500], so every D ≥ 2 + 2500/9 = 279.78.
I found no wrong bound and no interval that fails. I found three gaps in the argument (none changes a number) and two
wordings, ranked at the end.
Not done, so the claim rests there on the stored records and on my own program: (a) the J = 72 intervals ([21/6250,
9/2500]) were not rerun, because the program needs 11.2 GB and my three attempts to start a lean run of one were refused
by the sprite's permission check (the J = 60 ones were allowed); (b) the three centres were not made again (13 to 16
minutes each on the Mac), and nothing depends on them being reproducible, since every defect is exact. The certificate
stays *certified* with the trusted code of section 11; `nk_box_low_check.py` is a second implementation of the checks
that matter, not a proof.

| point | result |
|---|---|
| 1 forecast | all 6 items held: no wrong bound; gaps in what `cover` checks and in "one family"; memory stops the J = 72 rerun |
| 2 the new options | none enters a bound except through numbers that bound every t of the interval; no fault found |
| 3 the joins | criterion proved from the lemma; both covers flip exactly at its threshold; every control exits 1 |
| 4 reruns | 2 intervals, every number equal to the record to 2.3×10⁻¹⁰ relative, the strings equal; J = 72 not rerun |
| 5 own numbers | 4 values of e, none a node, 20 columns each: largest ratio 0.870, the block part within 0.3 to 1.5% of its bound |
| 6 stored Δ | 45 of 45 rows inside, 0 of 45 when shifted; two rows by hand at gaps of 5.5×10⁻²² and 3.7×10⁻²² |
| 7 planted faults | 17 faults in copies of two covers, all caught; 5 in the Lebesgue bound: 2 caught, 3 harmless |
| 8 the text | the tables of section 14 equal the CSV; two wordings (findings 4, 5) |

## 2. The new options (`git log -p` on `nk_box_second.py`)

`52beb06e8` is the reviewed file (it equals 83eee7bdd). Four commits follow; the first column is what each changes.

| change | enters a bound? | a bound for every e of the interval? |
|---|---|---|
| `centre --amin --cdeg --JC` and `shift_to` (2061371ed) | no: the centre is data, its defects are exact integers; `shift_to` has s = 2(e − a_min)/(b_max − a_min) − 1 and t = (e − m)/h, which I re-derived; a wrong shift could only raise Y₀ | the defects are polynomials in t with exact integer coefficients, and Σ\|coefficients\| bounds them for every t |
| `load_centre` takes ρ, J_C, M_C from the file (2061371ed) | yes, through ρ; `cover` asserts that two joined parts have the same ρ (all 5/128) | the same ρ is used by every record of a part |
| `--rdisc` (2061371ed) | yes: τ, d, M of Lemma 4 | the disc is \|e − m\| ≤ rdisc as an exact Fraction (`er = m + h Fraction(r)`); q < 1 and ε₁(2J+4) < 1 are `SystemExit` tests; at the J = 72 top interval ε₁(2J+4) = 0.605, d = 2.53 (the record's 2.5305) |
| `--ratio` (0fc83c536) | yes: the tail (ρ/ρ′)^(J_w+1−q) C′ and Lemma 1 at ρ′ | C′ is Lemma 3 at ρ′ and a unit h at power q has ρ′-norm (ρ′/ρ)^q, so the tail holds for every t; at 11/10, J_w = 160, q ≤ 73: (10/11)^88 = 2.3×10⁻⁴; Lemma 1 at ρ′ raises if it does not close; ratio ≤ 1 is refused |
| `--pd` (ec85a5242) | yes: the exponent PD + 1 of τ, Λ, γ_{2PD+20}, the number of products | Lemma 5 holds for t in [−1, 1] at any degree; every PD in the program is the variable; Λ recomputed below |
| `radius_test` in `cover`, `near_top`, the `--probe` assert (2ead8974e) | `radius_test` adds a check; the others print | the test is the note's two inequalities at r_min and r_max, in arb, so it holds on [r_min, r_max] |

*Λ.* The records' Lebesgue constants are 2.292633 (7 + 1 nodes) and 2.438706 (9 + 1). The maximum of Σ\|ℓᵢ\| on 2×10⁶
points is 2.287016 and 2.428829, so the program's values are 0.25% and 0.41% above the maximum, which is at t = ±1.
Markov's inequality (degree PD, so (n − 1)² of the program with n = PD + 1 nodes) is right for any PD: on a piece where
the signs of the ℓᵢ are fixed, Σ sᵢℓᵢ is a polynomial bounded by Λ on all of [−1, 1], and \|L′\| ≤ PD² Λ. Faults of that
function: `nk_box_low_faults.py lebesgue mean|scale` exit 1 (0.68 and 0.90 of the maximum); `markov49`, `coarse` and
`nomarkov` give the same maximum within 0.2% and exit 0: the maximum is at the end point t = ±1, which the grid holds,
so those three faults change nothing here. Λ is right; the Markov term is a safeguard that these nodes do not need.

## 3. The joins

**Criterion, from the lemma.** For an interval [a, b] and every t in [−1, 1] the lemma gives: for every r in [r_min,
r_max] the map v ↦ v − A†F(x̄ + v) is a contraction of the ball of radius r (ratio Z + Z₂r < 1) into itself. So F(·, e)
has exactly one zero x(e) in that ball, and \|x(e) − x̄(t)\| ≤ r_min. Let e* = b of the left interval = a of the right
one, both exact rationals. F is the same map for both, in the same space, norm and gauge Y(0,1) + Y(0,−1) = 0. Then
\|x_L(e*) − x̄_R(−1)\| ≤ r_min(L) + \|x̄_L(1) − x̄_R(−1)\|. If this is ≤ r_max(R), the zero x_L(e*) of F(·, e*) lies in
the ball where x_R(e*) is the only zero, so x_L(e*) = x_R(e*). `cover` evaluates \|x̄_L(1) − x̄_R(−1)\| = Σ over (p, μ)
of the modulus of the difference of the integer arrays (ρᵖ is already in them) plus \|Δω\|; both centres are the cut
polynomials the intervals used.

| check | result |
|---|---|
| the 31 joins, stored records | within a centre ≤ 2.2×10⁻²⁵; at 1/2000 5.9×10⁻²⁴, at 13/10000 2.5×10⁻¹⁶ (degree 11 against 13), at 21/6250 5.6×10⁻²⁴; the tightest margin r_max(R)/(r_min(L) + d) is 3.40 at e = 2753/850000, then 6.65, 8.19 |
| range 3b's centre moved in ω (or Y(0, ±1)) by r_max(R) − 0.5 r_min(L) = 9.76×10⁻¹² | both covers exit 1 at e = 21/6250 ("NOT shown") |
| the same by r_max(R) − 1.5 r_min(L) = 8.49×10⁻¹² | both exit 0 (the covers are not over-strict; the threshold is sharp for ω and for Y) |
| first record, last record, a middle record deleted; one `a` or one `b` moved by 10⁻¹² | both covers exit 1 (their message: gap or overlap; mine: missing file, a, b not the k-th, gap) |
| `nk_box_second.py cover --mutate=gap\|join\|radius` | exit 1, 1, 1 |
| toy cover, 12 cases of known answer (`nk_box_low_faults.py none`) | both covers give the expected answer on all 12 |

Those centres with ω or Y moved are made-up inputs (`nk_box_low_check.py perturb`, records re-tagged with the new hash),
not certificates. The criterion is sound and the 31 joins hold with margin ≥ 3.4; the only part of "one family" it does
not give is continuity inside an interval (finding 2).

## 4. Reruns (`nk_box_low_lean.py`, same arithmetic, two methods replaced by text so that memory is lower)

The program needs 7.4, 8.4 and 11.2 GB for the three new ranges (raw logs; my limit is 6 GB). The wrapper forms the
interpolant's sums once, frees the nodes' arrays before the absolute recursion and forms the products' blocks again
instead of keeping ten of them; `--spill` puts the interpolant on disk. On a small block (J = 12, M = 11) its record
equals the program's in every key but the time. Peak resident set: 3.70 GB (interval 6 of 7, J = 60, J_w = 130) and 4.62
GB (interval 16 of 17, J = 60, J_w = 160); J = 72 would be about 5.5 GB by scaling, which I did not risk.

| interval | here | raw record (macm3, Accelerate) |
|---|---|---|
| [2753/850000, 21/6250] (largest Z) | Z 0.956737761830, Y₀ 4.17198730×10⁻¹⁴, Z₂ 1.63598809×10¹⁰, r_min 1.2686791×10⁻¹², r_max 2.6417659×10⁻¹² | Z equal to 1.3×10⁻¹³ relative; every other float to 2.5×10⁻¹¹ but the term `main` of Y₀ (4×10⁻²³, 2×10⁻¹⁰); the Δ strings equal |
| [83/70000, 13/10000] | Z 0.7249756679294, Y₀ 7.8909292×10⁻¹³, r_max 6.8002700×10⁻¹¹ | every float within 1.1×10⁻¹²; strings equal |

My two runs of the first interval (4 and 8 BLAS threads) differ in 41 keys in the last digits. The four records of [0,
1/2000] equal the reviewed ones bit for bit except the program's hash, the times, `amin`/`rho`/`rhop`/`bmax`/`rdisc`,
`near_top` and the probe fields.

## 5. My own numbers (`nk_box_low_check.py sample`, shares only the centre files)

Fixed-point fields (python-flint, 192 bits) at the exact rational e from the centre polynomial cut at degree 7 in t as
the program does; the derivative as a linear recursion in float64, tested against a difference quotient of the fixed
point (7×10⁻¹⁵, and 3×10⁻¹⁵ for ω); A the polynomial through the exact inverses of the block at four Chebyshev nodes;
window of harmonics 151; rows to 140. Each row is one e, none a node (my check refuses \|t − node\| < 10⁻³).

| e | interval, J | ‖F‖ = ‖A F‖ | Y₀ of the record | (J+1, 1) column: mine of bound | block part: mine of bound | largest other ratio |
|---|---|---|---|---|---|---|
| 1.284171×10⁻³ | [83/70000, 13/10000], 60 | 2.3×10⁻¹⁶ | 7.9×10⁻¹³ | 0.6305 of 0.7250 (0.870) | 0.3920 of 0.3931 | 0.82 (far in j) |
| 2.661203×10⁻³ | [1119/425000, 2341/850000], 60 | 1.1×10⁻¹⁸ | 3.6×10⁻¹⁴ | 0.7590 of 0.8858 (0.857) | 0.4890 of 0.4962 | 0.82 |
| 3.265690×10⁻³ | [2753/850000, 21/6250], 60 | 1.1×10⁻¹⁸ | 4.2×10⁻¹⁴ | 0.8209 of 0.9567 (0.858) | 0.5372 of 0.5451 | 0.82 |
| 3.393592×10⁻³ | [21/6250, 171/50000], 72 | 1.0×10⁻¹⁸ | 1.5×10⁻¹⁴ | 0.6943 of 0.8245 (0.842) | 0.4410 of 0.4429 | 0.83 |

Per row the 20 columns are: ω; (0,1), (0,3), (1,1), (10,7), (30,25), (J−1,51), (J,1), (J,51) in the block (ratios ≤
0.136, mostly 10⁻⁸: A is the exact inverse of D there); (5,53), (40,91) beside it in harmonics (≤ 0.052); (J+1, 1),
(J+1, 3), (J+1, 11), (J+1, 91); far in power (J+2, 1), (J+6, 1), (J+20, 5) (0.82–0.83, 0.78–0.80, 0.65–0.71); far in
harmonics (7,103), (20,121) (≤ 0.14). All 80 are below the record's bound; where the record lists the column
(`near_top`) I compare its block and tail parts too. **The column (61,1) (J = 72: (73,1)) limits Z as the note says.**
My tail is 0.24 to 0.28 of the program's 0.33 to 0.41: the program's absolute-value recursion is a majorant, so there is
room of about 0.1 in Z; the block part has none worth speaking of (0.3 to 1.5%). ‖F‖ is 3×10⁻⁴ to 3×10⁻⁵ of Y₀ (the
2.3×10⁻¹⁶ of the first row is the cut of the centre at power 70): Y₀ is the bound of what the stored c̄, Ē, Z̄ hide
(section 12), as before. Mutations of the sample, each exit 1: `noinv` (ratio 7.6), `stale` (the inverse taken at t + 2:
16.2), `drope` (‖A F‖ 0.51), `shiftw` (ω moved by 2×10⁻⁹: ‖A F‖ 2.0×10⁻⁹). A fault that moves a bound by less than these
slacks is not caught by this check.

## 6. The stored Δ

`nk_box_second_delta.py --parts=…` exits 0: 45 of 45 rows (38 of `delta_all.csv`, 7 of `nk_runs.csv`) lie in the
enclosures; `--mutate=shift` finds 0 of 45 and exits 1. The stored values agree with the centre to 10⁻²² while the
enclosures are 10⁻¹³ wide. By hand (`nk_box_low_check.py delta`, D from its decimal as `Fraction(Decimal(D))`, the four
parts as `Fraction(float(part))`, ω of the centre at e = 1/(D − 2) exactly): D = 300.0 (`direct`; interval [2753/850000,
21/6250], the largest Z) stored 1.6781710154008715, centre 1.6781710154008715, gap 5.49×10⁻²², radius 5.69×10⁻¹³; D =
2828.4271247461903 (`ladder_fit`; [1/4000, 3/8000]) stored 1.6475584210121734, gap 3.69×10⁻²², radius 1.35×10⁻¹²;
reading that D as `float(D)` moves Δ by 1.3×10⁻¹⁹, far below the radius. With the stored values × (1 + 10⁻⁸) the check
exits 1.

## 7. Planted faults

`nk_box_low_faults.py FAULT` plants a fault in a copy of `nk_box_second.py` (or `mine:FAULT` in `nk_box_low_check.py`)
and runs the toy cases; exit 1 = caught. Caught (exit 1): in their cover `om_dropped`, `y_dropped`, `rmin_dropped`,
`rmin_right`, `rmin_twice`, `gap_off`, `top_off`, `radius_off`, `sha_off`, `joins_off`; in mine `om_dropped`,
`rmin_dropped`, `rmin_right`, `gap_off`, `top_off`, `radius_off`, `sha_off`. `none` exits 0 for both. In my cover
`gap_off` needed three checks removed because the missing file and the k-th-of-cut tests also catch a gap: the cover is
redundant there, not weaker. The program's own `cover --mutate=gap|join|radius` and mine (`gap`, `first`, `last`,
`endpoint`, `join`, `radius`), `table --mutate=value`, `delta --mutate=shift`, `selftest --mutate=drope`: all exit 1.
The CSV maker: `--check` exit 0; `--mutate=stale|gap|value` exit 1.

## 8. The text of section 14

`nk_box_low_check.py table` reads the two tables and the CSV: every printed Z, Y₀, Z₂, r_min is at or above the largest
in its range and r_max at or below the smallest, each within 1% (`--mutate=value` exits 1), and the counts 4, 7, 17, 4
and the sizes (J, J_c, J_w, L, ρ′/ρ, disc, p) agree; the degrees 11, 11, 13, 11 and 7.8, 7.4, 8.4, 11.2 GB agree with
the centres and the raw logs. The "What did not close" numbers (Z = 1.041 at (61,1); Y₀ = 1.97×10⁻¹³ against about
5.7×10⁻¹⁴ allowed, "3.5 times"; q = 0.78, 0.88, 1.00) agree with the raw logs.

## Findings, most serious first

Wrong bound: none.

*Gap in the argument*

1. **Section 10 states the join criterion and does not prove it.** The proof is the paragraph of point 3. Proposed,
   after the sentence "both balls hold the same solution":
   ```diff
   +Proof: at e* both intervals give the same map F(·, e*) in the same space. The left zero lies within r_min(left) of its centre
   +and so within r_min(left) + ‖x̄_left − x̄_right‖ ≤ r_max(right) of the right centre, where the right zero is the only one.
   ```
2. **"it is one family in e" (section 14) is not shown inside an interval.** On each interval the zero is the fixed
   point of a contraction with constant Z + Z₂r < 1 uniform in t, and v ↦ v − A†F(x̄ + v) is continuous in t (F is
   rational in e with nonvanishing denominators), so the zero is continuous in t. Add that sentence before "one family".
   With the joins it gives one continuous family on [0, 9/2500] through the solution of
   [A_all_second.md](A_all_second.md) at e = 0.
3. **`cover` takes a record on its centre hash alone** and rebuilds the centre with the program's own constants, so a
   record made with another KDEG would join on the wrong polynomial. All 32 records have KDEG 7 (my cover checks it).
   Proposed:
   ```diff
    if r["centre_sha256"] != h: say(f"[{r['a']}, {r['b']}] was run with another centre"); ok = False
   +if r.get("KDEG") != KDEG: say(f"[{r['a']}, {r['b']}] was cut at another degree"); ok = False
   ```

*Wording*

4. Section 10 and the status line still say `[0, 1/2000]` and "it is not reviewed". The title's "D = 279.8" is 279.78
   rounded up, the safe side; say "D ≥ 2 + 2500/9".
5. "Where it stops" could add that the tail of Z has a slack of about 0.1 (point 5): the first thing to try before a
   larger J.
