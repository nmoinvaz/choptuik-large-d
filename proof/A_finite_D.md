# A certified solution at finite D: what exists, and what Corollary C still needs (#89)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-24 (issue #89). Status words as in
[AGENTS.md](../AGENTS.md).

**Status:** *certified* at D = 300, 1000, 10000 and 100000 (computer-assisted, with the trusted code of section 3). This
note and the one-dimension use of the second program are reviewed once, by an independent program of the reviewer's own
([A_finite_D_review.md](A_finite_D_review.md)): the enclosures reproduce at D = 1000 and 300 in every digit that does
not come from a float64 matrix product, and the author's records at 10⁴ and 10⁵ are read by the point script, not rerun.
The script that joins the results is not reviewed past that: its constants 10⁻⁹ and 10⁻²⁴ are argued, not proved, and
the review lists four changes it proposes (its section 8). Section 14 of [A_all_box_second.md](A_all_box_second.md),
which gives D down to 279.8, has its own review ([A_all_box_low_review.md](A_all_box_low_review.md)).

## In short

- At each of the four dimensions two programs prove that a discretely self-similar solution exists, and it is the same
  solution. Its period Δ is enclosed, and our stored Δ lies inside.
- The same holds as one family for every real D ≥ 299.62 (both programs) and down to D = 279.8 (one program).
- This does not close Corollary C. #89 asked for a D near 40 to 60, inside the basin of Theorem B's construction.
  Neither is done.

## 1. Statements

The system is that of [A_all.md](A_all.md) 1, with every harmonic, e = 1/(D − 2) and x = (Y, ω), in the weighted ℓ¹
norm of section 2 there with ρ = 41/1024.

**One D.** At each D below the system has a real solution within r_min of an explicit center, and no other within r_max.
Z is the contraction number (below 1 is needed).

| D | Z | r_min | r_max | Δ = 2π/ω | (stored Δ − midpoint)/radius |
|---|---|---|---|---|---|
| 100000 | 0.5070 | 8.69×10⁻¹⁴ | 3.76×10⁻¹⁰ | 1.64399749514006941681 ± 3.8×10⁻¹⁴ | 3.9×10⁻¹⁰ |
| 10000 | 0.5145 | 8.90×10⁻¹⁴ | 3.46×10⁻¹⁰ | 1.64493098975030440859 ± 3.9×10⁻¹⁴ | 3.4×10⁻¹⁰ |
| 1000 | 0.5914 | 1.15×10⁻¹³ | 1.53×10⁻¹⁰ | 1.65424085414589171646 ± 5.1×10⁻¹⁴ | 1.1×10⁻⁹ |
| 300 | 0.8136 | 4.09×10⁻¹³ | 1.49×10⁻¹¹ | 1.67817101540087149599 ± 1.9×10⁻¹³ | 6.9×10⁻¹⁰ |

Each ± is the radius of a rigorous enclosure, holding the rounding of the printed digits. The stored Δ
(`hp/data/delta_all.csv`, double-double, 32 or 48 harmonics) lies inside all four. It is also within 1.3×10⁻²² of each
midpoint. That agreement is *numerical evidence*: the certificate says nothing finer than its radius.

**Every D ≥ 279.8.** For every real e in [0, 9/2500] the system has a real solution near an explicit center, unique in
an explicit ball, and it is one family in e ([A_all_box_second.md](A_all_box_second.md) 12 and 14; ρ = 5/128). For D ≥
6292/21 = 299.62 the first program says the same ([A_all.md](A_all.md) 7).

## 2. What a solution says about spacetime

The theorem of [A_all_spacetime.md](A_all_spacetime.md) 5 applies if the certificate holds and e c_max² < ρ. Then there
is a spherically symmetric solution of Einstein's equations with a massless scalar field that is discretely self-similar
with the enclosed Δ, regular at the center, smooth across its past light cone, singular at (0, 0) and the only one in
its ball.

c_max is at most the norm of the field c. At the four centers ‖c‖ is 1.52 to 1.54, and e‖c‖² is at most 7.8×10⁻³
against ρ = 0.040. The change of c between center and solution, a distance of at most 4.1×10⁻¹³, is not bounded by any
line of code; the condition has a factor of 5 to spare. The singularity needs Y(0, ·) ≢ 0: |Y(0, 1)| is 2.72 or 2.73.

## 3. What is certified, by which code

| code, in `solver/inner_conv` | what it does here | review |
|---|---|---|
| `nk_box_second.py` (second program) | an interval of e of zero width: the certificates of section 1 | over intervals: [A_all_box_second_review.md](A_all_box_second_review.md), no wrong bound. The zero-width edit and section 14 there: none |
| `nk_point.py` (first program) | its own certificate at the same D, rerun | [A_all_finite_review.md](A_all_finite_review.md), which calls its bounds *numerical evidence* from one reading; the code has changed since |
| `nk_box_second_point.py` | reads both, the stored Δ and the box records; writes `data/nk_box_second_point.csv` | none |

**Trusted:** python-flint 0.9.0 with FLINT 3.6.0, the standard error bound of float64 matrix products (numpy 2.5.4 with
Apple Accelerate here) and IEEE arithmetic. The bounds are those of the reviewed notes.

**The join test** is the one `cover` uses: if ‖x̄₁ − x̄₂‖ + r_min(1) ≤ r_max(2), both balls hold the same solution.

| D | centers apart | first program's r | its zero in our ball | our zero in its ball | box center apart |
|---|---|---|---|---|---|
| 100000 | 9.9×10⁻¹² | 7.4×10⁻¹¹ | yes | yes | 2.8×10⁻¹⁶ |
| 10000 | 1.0×10⁻¹¹ | 1.6×10⁻¹⁰ | yes | yes | 2.8×10⁻¹⁶ |
| 1000 | 9.6×10⁻¹⁶ | 1.2×10⁻¹¹ | yes | yes | 2.6×10⁻¹⁶ |
| 300 | 1.0×10⁻¹³ | 4.1×10⁻¹¹ | no (our ball is smaller) | yes | 4.2×10⁻²⁴ |

One direction is enough to make the two solutions equal. The Δ enclosures overlap at all four. The solution of the
certificate over intervals of e (the box) is also the same one at all four.

**Shared by the two programs**, so that an error there passes both: the equations; Newton–Kantorovich in a weighted ℓ¹
algebra with an approximate inverse and Cauchy's estimate for the second derivative; the norm (ρ = 41/1024 was chosen to
match); python-flint; float64 matrix products; `conv.py` for the starting guess; the author (both written by Claude);
and in these runs the machine. The second program was written without reading the first. The join script reads the first
program's output.

## 4. Running it

From `solver/inner_conv`, with the raw-data repository cloned beside the checkout:

```
R=../../../choptuik-large-d-raw
python3 nk_box_second.py centre --amin=1/298 --bmax=1/298 --cdeg=0 --JC=80 --rho=41/1024 --out=e_300.json.gz
python3 nk_box_second.py interval 0 --cut=1 --pd=0 --J=72 --Jw=160 --L=151 --ratio=11/10 --centre=e_300.json.gz --out=box300
python3 nk_point.py $R/I89-macm3/in/v_300.json 300 66 31 --Jc=110 --Mc=61 --M2=121 --rho=41/1024 --save=c_300.json
L=$R/I361-box-lower-macm3
python3 nk_box_second_point.py --run=$R/I89-macm3 --check --box="$R/I361-box-second-macm3/centre.json.gz:$L/box_r0:4,$L/centre_r1.json.gz:$L/box_r1:7,$L/centre_r2b.json.gz:$L/box_r2b:17,$L/centre_r3b.json.gz:$L/box_r3b:4"
```

On an Apple M3, one thread each: a center takes 2 to 4 minutes, a certificate 7 to 9 minutes and 4.8 GB, and the first
program 5 to 23 minutes. **Controls** of the last command, without `--check`. Each exits 1 and fails at all four D:
`--mutate=stored` (stored Δ moved by 10 radii: outside), `--mutate=e` (center at e(1 + 10⁻⁶): no join, with the first
program or the box), `--mutate=overlap` (first program's Δ moved away: the enclosures do not overlap) and
`--mutate=cone` (‖c‖ times 100: e‖c‖² is above ρ).

## 5. What is missing for Corollary C

**Of what #89 asked.** Nothing on the full equations at D = 40 to 60: the lowest certified D is 279.8 here, and 200 with
the first program alone ([A_all.md](A_all.md) 6). At D = 50 only the M = 3 truncation is certified
([FACTORED_FORM_S.md](../notes/FACTORED_FORM_S.md) 13). That the solution is in the basin of Theorem B's construction is
not shown. The reviews are only those marked in section 3.

**Beyond a certificate at D = 300.** Items 1 to 7 are the links of [P7_scope.md](../notes/P7_scope.md) 1.

1. **Theorem A(∞):** the selection condition of the inner problem, every harmonic, has one simple zero near ω∞. Open.
2. **Theorem B for these equations** with an explicit n₀. It is *certified* only for the one-harmonic model, which the
   solution certified here does not solve.
3. **n₀ ≤ n at the certified D.** n₀ = e^{62.5} for M = 1, against n = 298 here.
4. **A certified finite-D solution:** this note, at D ≥ 279.8, with the reviews of section 3.
5. **The solution lies in Theorem B's uniqueness class** at that n. Not started.
6. **Theorem B's solutions form one branch in n.** Not stated.
7. **Braaksma's summability theorem.** Assumed.
8. Corollary C speaks of the solutions computed for D = 8.25 to 67.77. The certified family stops at D = 279.8, so that
   they are on it is *numerical evidence* only. Without Theorem B, the family already gives a certified Δ at D = ∞ (its
   e = 0), and what is missing is the continuation from D = 279.8 down to that range.
9. "Critical" means one growing mode. The count is *certified* at D = ∞, and holds for all D above a bound that has no
   value ([A_all_modes.md](A_all_modes.md)).
