# Review of A_all_modes_box: the count of growing modes at every large D (#361)

Reviewed: [A_all_modes_box.md](A_all_modes_box.md) sections 1 to 4 and `solver/inner_conv/mode_box.py` (sha256
ac5c21eabd5c, the file that made the first records), `moved_by`, added to `fields` at commit 35f2d8cbf, and
`mode_path.py` as of c0a566823. The two notes it rests on have their own reviews, not repeated here.

## Verdict

**The line Re −0.1 was not complete at 22:00 UTC.** It reached Im λ = 3.215 of 3.822. (Completed since, and
checked with this review's program: [A_all_modes_box.md](A_all_modes_box.md) section 5.)

No fault found in points 1 to 6 and 8 that changes a count or a bound's validity.

| point | subject | verdict |
|---|---|---|
| 1 | section 2, the argument | right, but badly explained |
| 2 | the operator at e > 0 | right |
| 3 | the fields' error terms | right |
| 4 | the bordered inverse | right, but badly explained |
| 5 | what `heavy` leaves out | right, but badly explained |
| 6 | the paths that leave the box | right, but badly explained |
| 7 | the records | Re 1.5 right; Re −0.1 incomplete; two field files allowed |
| 8 | an independent count | right: 3 at a = −0.1 and 1 at a = 1.5 |
| 9 | faulty copies | right: none of 8 gives the unchanged numbers; 5 still pass the strip |

## 1. The argument

The cylinder, the right edge, the Fredholm claim, Lemma 1, the two lines and the reality of the third mode hold.

- K(λ + 2iω) is K(λ) conjugated by multiplication with e^{2iθ}, at every e.
- Columns beyond finitely many powers and harmonics have norms below 1. So 1 − K is invertible plus finite rank on the
  half plane Re λ ≥ a.
- One point right of Re λ = 1.5 that is its own mirror image lies on Im λ = 0 or Im λ = ω. It moves continuously with e
  and the two lines stay apart, so it stays real.

Two repairs of the text:

1. **Section 1 leaves out "with odd harmonics".** `A_all_modes.md` says h has odd harmonics. The program works on those
   only, and the counts 3 and 1 are counts for them. On all harmonics every mode would be counted twice per period.
   Smallest change: "A perturbation with odd harmonics is a mode exactly when h = K h; those with even harmonics are
   those with odd ones at λ + iω."
2. **Continuity in e is argued for A and B only.** H(e) = (1 − e)/(1 + e(2j + 1)) is not continuous in norm at e = 0:
   H_j(e) → 0 as j → ∞ while H_j(0) = 1. The conclusion still holds, because d enters K only through I d, and
   ‖I (H(e) − H(0))‖ ≤ ρe. The other terms with e (Z₁, R₁, e₁uE Y) are O(e) in norm. Smallest change: that sentence.

**What follows.** With Theorem M ([A_all_spacetime_review.md](A_all_spacetime_review.md)) and the D = ∞ count, "one
physical growing mode for every D of the box" follows once both lines are done, for spherical perturbations in 𝒜_ρ.

**A second box** needs an e shared with a counted box, the same solution there from both certificates (their uniqueness
balls overlap), and its own fields, lines and sides. The note's one sentence should name the second condition.

## 2. The operator

Derived from the divergence form of [A_all.md](A_all.md): K, A, B, H, Y₁, Z₁, R₁ are as in the note. My own float64 code
(`mode_box_review.py`) makes E, c, Z and the linearizations itself. It agrees with `mode_box.Node` to 2.1e-16 at three λ
and two e. With the change of E left out (`--mutate=noE`) they differ by 0.17 to 0.20 and the check fails.

## 3. The fields

Each of the five terms bounds what it says: the dropped orders in y, the states' balls and rounding with the Lebesgue
constants, the ellipse bound at 12 nodes, H frozen above the box, and the radius.

**Remark.** `fields` reads no certificate: the radius is typed (`--radius=`). It was checked here by hand. The 12
coefficients of ω in `data/nk_box1.json` (radius 6.14e-13, closes) equal those of the center used
(`out-361mbrev/center.log`). Smallest change: `fields` reads the radius from that file and compares ω.

**`moved_by`, the radius term (right).** It takes the same recursion as `nk_point.grow`, in 50 digits and without the
allowance 1e-12·base for rounding.

- The recursion bounds differences of majorants with nonnegative coefficients, so upper bounds of the norms in give an
  upper bound out. The norms put in are: the rigorous state's, with their remainders, grown over the whole box. The k in
  Z(d) is right: |Z′ − Z| ≤ (k − 1)Z + k δW/ρ.
- The step for d is increasing and convex. So step(d) ≤ d with a chord slope of at most 0.99 on [d, 1.01d] gives one
  fixed point in [0, d] and a contraction there. The old +1e-9 is not needed.
- As a test, `mode_box_review.py moved` changes one coefficient of Y, or ω, by 1e-7 and computes the fields again. At e
  = 0 and 1/2000 no field moves more than the bound. The bound over the largest change is 1.00 for Y₁ and 2.2 to 6.3 for
  the other nonzero fields. With the bound halved (`--mutate=low`) it fails. This is float64 evidence, not a proof.
- One weak spot, since repaired: k = 1/(1 − 1.01R/ω) was formed in float64, and at R = 1e-15 it came out too small.
  Commit 7e407acdf adds 1e-15 to k. The fields in `out-361/mb2` were started before that. At their R = 5e-14, k − 1 =
  1.3323e-14 where 1.3123e-14 is needed, only because the rounding goes up: the 1.01 alone leaves 1.1e-16.

## 4. The bordered inverse

Checked: ν; the skipped small orders; `reg`; the Schur formula; the equations of `columns_left` and `rows_left`,
including the row adjoint of B; residual to error; the aliasing between the nodes; the rounding of s's enclosure and of
the dropped orders. The exact part of `xmul` has grids coarse enough that its partial sums are float64 numbers.

Three things the note or the program should say:

1. **A weighted step is used and not stated.** The program divides each residual by a weight at a node of y, takes the
   largest, and multiplies by the Lebesgue constant La. The weights depend on y, so the factor needed is max_y Σ_n
   |L_n(y)| v(y_n)/v(y), not the Lebesgue constant. For v = 1 + e(2j + 1) it is 2.3873, and the program's La is 2.4228.
   So it holds, by the 1% margin in La (1.46% to spare). Without that margin, at the constant itself (2.3619), it would
   not (`weights`, `--mutate=tight` fails). Smallest change: a comment at `lebesgue`, or no division by 1 + e(2j + 1) at
   all: on row 1 of the line that raises s's error by 0.10% and the strip still passes (copy `repair` of point 9).
2. **K̄ is the operator on the finite box.** The note's "K̄ the operator of the fields" reads as the full operator. The
   paths that leave the box are added afterwards (`cut`).
3. **The aliasing weight 1.3h** covers (2j + 1)h/(|D₁| − r) for r ≤ 0.13, which is how the lines were run
   (`--rmax=0.13`). The default `--rmax` is 0.2 and the cap 0.29 + Re λ allows r = 0.19, where the factor is 1/(0.9 −
   0.19) = 1.41. It touches only the aliasing terms. Smallest change: 1.3 → 1.5.

## 5. What `heavy` leaves out

Right: Cauchy's estimate in x takes the factors on the larger disc; the ellipse bound in y is that of a degree 3
interpolant; the iteration's error is q³d₀ at order 0 and q/(1 − q) of one step above; 3e-7 is above float32's 2.4e-7;
the short fields are covered by the difference of the two operator norms. The constants in the code are not explained.

## 6. Paths that leave the box

Derived on paper first. A path from a harmonic |μ| ≥ z with shifts s_i ends at |m| ≥ z − Σ|s_i|. Let T(t) bound the
weight of all paths with Σ|s_i| ≥ t, and χ(m) the largest column of X′A at harmonics ≥ m, which does not increase. The
paths that end in the block weigh at most

```math
\sum_{m\ \text{odd}}^{M}\big(\chi(m)-\chi(m+2)\big)\,T(z-m),\qquad \chi(M+2)=0 .
```

The program's `into` is this sum. A path may leave and return any number of times, because only Σ|s_i| is used. The
tails' convolutions, the cut Neumann series, `outside` and the right edge of `sides` also hold. The note says "the same
sums over paths" and nothing about χ. Smallest change: the two sentences above.

## 7. The records

`join`, run again on the records as they stood at 22:00 UTC:

| line | records | reaches Im λ | ω up to | largest column | result |
|---|---|---|---|---|---|
| Re 1.5 | 17 | 3.830 | 3.822 | 0.755 | no mode |
| Re −0.1 | 13 and 5 | 3.215 | 3.822 | 0.958 | **not shown**: incomplete |

So at 22:00 UTC the certificates give one mode right of Re λ = 1.5 for every D ≥ 2002. They do not yet give the count of
three right of −0.1, and so not "one physical growing mode". At 23:46 UTC the line Re −0.1 reached 3.391, with one gap
from 3.320 to 3.350.

**Reruns** by the unchanged program (`mode_box_review_mutants.py`):

| strip | result |
|---|---|
| Re 1.5, record 11 | passes, with the record's numbers exactly |
| Re −0.1, record 2 of the `mb2` fields | passes, the same |
| Re 1 from −0.04, r = 0.05 (about the mode λ = 1) | refused: a near column is 9.0 |
| the same disc at Re 1.5 | passes, so it is the mode that refuses |

**Two field files are allowed.** Each disc proves 1 − K(λ, e) invertible for every e of the box, at the solution its
fields were made about. Two things are needed:

- Each radius is certified. The first is in `data/nk_box1.json`. The second, 5e-14, is above the 8.3e-15 of
  `nk/box1p/join33.log`, which closes. Rerun with the code that made its samples, the join prints the same. That code is
  older than 83eee7bdd, and `nk_box.py margin` was not run on box1p. On the center `box1c` of the same box it found a
  rise of 1.0000313 at the 8 nodes of largest e, of 1.02 allowed (`nk/margin1.log`). Smallest change: run it on box1p.
- Both zeros are the same solution, over the same box of e. The centers' distance plus 8.3e-15 is 8.4e-15, and the first
  zero is unique within 9.0e-10 (`mode_box_review.py cover --cert2`). The radius in which a zero is unique is the
  certificate's own r, 6.14e-13 for this box, not (1 − Z)/C, since C holds on the ball of r only (`nk_box.py join`,
  [A_all.md](A_all.md) 7; r_max in [A_all_box_second.md](A_all_box_second.md) 10). 8.4e-15 is below it.

`mode_box.py join` refuses two field files. `mode_path.py` accepts them but checks only the box's ends and one file's
hash, and a field file does not record its center. Smallest change: `mode_path.py` matches every file's hash, box and
radius, and `fields` stores the hash of `poly.json`. ac5c21eabd5c and 6fe8b216c208 differ in `fields` alone.

## 8. An independent count

`mode_box_review.py count` forms the block of 1 − K(λ, e) from the box's Y and ω only and follows the phase of its
determinant round the rectangle of the cylinder, in float64. It shares with the program the center `poly.json` and the
equations. It shares no code.

| e | a = −0.1 | a = 1.5 |
|---|---|---|
| 0 | 3 | 1 |
| 1/4000 | 3 | 1 |
| 1/2000 | 3 | 1 |

Controls: a = 0.5 gives 2, a = 2.5 gives 0, and three faulty copies at e = 1/4000, a = −0.1 give 1, 2 and 8, not 3.

The norm of (1 − K)⁻¹ on the block agrees with the records' X at five points of each line, at e = 1/4000: within 0.059%
at a = −0.1 and 0.001% at a = 1.5, with J = 30 (at J = 20 the first is 3.9% off). The counts there are 3 and 1 at both
J. With `--mutate=noE` the norm is off by 80% and fails. This is numerical evidence, not a bound.

## 9. Faulty copies

One strip (Re −0.1, Im 0 to 0.126) by `mode_box.py` and by copies of it (`mode_box_review_mutants.py`). The unchanged
program gives the record's numbers exactly. `near` and `wide` are two of the column bounds, which must stay below 1;
`es` is the error of s.

| copy | change | strip | near | wide | es |
|---|---|---|---|---|---|
| none | | passes | 0.6428 | 0.8594 | 4.41e-15 |
| `rows` | a sign in `rows_left` | refused | 7.1e6 | 1.1725 | 4.49e-15 |
| `alias0` | aliasing set to 0 | passes | 0.6428 | 0.8594 | 3.37e-15 |
| `chi` | χ replaced by its last value | passes | 0.6276 | 0.8438 | 4.41e-15 |
| `radius0` | fields built with radius 0 | passes | 0.6329 | 0.8494 | 4.41e-15 |
| `halfe` | half the e-range | passes | 0.5896 | 0.7976 | 4.13e-15 |
| `energy` | energy equation off | passes | 0.5977 | 0.8156 | 4.41e-15 |
| `inverse` | X′ times 2.1 | refused | stops at ν = 1.37 | | |
| `half` | λ left out of B | refused | 0.9763 | 1.1968 | 4.46e-15 |

No copy gives the same numbers. Five still pass. Four only shrink a bound, which a strip with room to spare cannot show.
The fifth, `energy`, is a wrong operator whose columns stay below 1. `check`, on the modes 0 and 1, catches it (1.5e-6
against 1.1e-15). The script's own control, an unchanged copy listed as faulty (`--mutate=null`),
fails.

## Commands

From `solver/inner_conv`, with P = `/Users/nathan/Source/out-361/nk/box1/poly.json` and R a copy of a record file. P2 is
`out-361/nk/box1p/poly.json`, F1 and F2 are `out-361/mb/f1.npz` and `out-361/mb2/f1.npz`, R1 and R2 are the records of
the line Re −0.1 made with them, and R15 those of Re 1.5. J2 is what `nk_box.py join 0 1/2000 12 out-361/nk/box1p 60 31
33 --rho=41/1024 --Jc=130 --Mc=71 --M2=101 --dN=80` prints, run in a copy of `out-361/boxcode14`.

```sh
python3 mode_box_review.py back P; python3 mode_box_review.py node P; python3 mode_box_review.py norms P R --J=30
python3 mode_box_review.py count P --e=1/4000 --a=-0.1 --want=3      # and --a=1.5 --want=1
python3 mode_box_review.py weights /Users/nathan/Source/out-361/mb/f1.npz
python3 mode_box_review.py moved P --code=mode_box.py --e=1/4000
python3 mode_box.py join /Users/nathan/Source/out-361/mb/f1.npz /Users/nathan/Source/out-361/mb/b1_p15.jsonl --re=1.5
python3 mode_box_review.py cover P R1 R2 --re=-0.1 --fields=F1.npz --cert=data/nk_box1.json --fields2=F2.npz \
    --poly2=P2 --cert2=J2
python3 mode_box.py fields 0 1/2000 12 /Users/nathan/Source/out-361/nk/box1b 60 31 f0.npz --radius=0 --rho=41/1024 \
    --Jc=130 --Mc=71 --M2=101 --procs=3
python3 mode_box_review_mutants.py /Users/nathan/Source/out-361/mb/f1.npz R --row=1 --out=mut --fields0=f0.npz
python3 mode_box_review_mutants.py one mut mode_box_base F1.npz 1 -0.04 0.05 --M2=71 --dm=26 --want=refused
python3 mode_box_review_mutants.py F1.npz R15 --row=11 --only=base --out=mut15
python3 mode_box_review_mutants.py F2.npz R2 --row=2 --only=base --out=mut2
python3 mode_box.py check F1.npz 30 17          # and with --mutate=energy
```
