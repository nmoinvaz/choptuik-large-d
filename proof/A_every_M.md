# A_every_M: Theorem A(M) at M = 9 and at every M that a program closes (#360)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Code:
`solver/inner_conv/every_m_compare.py`, `every_m_fine.py`; CSVs `solver/inner_conv/data/every_m_compare*.csv` and
`nk_cut_second_fine.csv`; raw output in `I360-everyM-dh610/` of the raw-data repository.

**Reviewed** ([A_every_M_review.md](A_every_M_review.md)): the chain stands, conditional as stated below; its
corrections are in this text. The review's line numbers are those of the text it read.

## Verdict

**At M = 9 the M-harmonic system at D = ∞ has a solution a* whose series converges** (*certified* by two programs, the
second reviewed at M = 9, [A_cut_second_review.md](A_cut_second_review.md)). **Given the conditions of the section after
next, a* is a simple zero of the Stokes jump:** y⁺ ≡ y⁻ there, S(a*) = 0, the real Jacobian DS(a*) is nonsingular, and
a* is an isolated zero of S modulo the phase (*conditional*). The same holds at each M of the table that a program
closes. It is weaker than Theorem A(M ≤ 7) in one respect: **no radius of uniqueness in the data is given**, except at
M ≤ 7, where the box of Theorem A(M) supplies one and the new zero lies in it.

| M | by | what is certified |
|---|---|---|
| 1, 3, 5, 7 | Theorem A(M) (boxes), and both programs | the zero is unique in X_c and simple; the second program's ball lies inside X_c, and the first program's ω in its enclosure (below) |
| odd 9 to 25 | both programs | existence, simple, isolated; Δ of the two programs agrees (`every_m_compare_programs.csv`) |
| odd 27 to 181, 199, 259 | the first program, one run each ([A_all_truncation.md](A_all_truncation.md) 9.2, `solver/inner_conv/data/trunc_cut.csv`) | the same |
| odd 135 to 259 | Theorem T′, reviewed ([A_all_truncation2_review.md](A_all_truncation2_review.md)) | the same, given the conditions |
| odd ≥ 261 | Theorem T, reviewed | the same, given the conditions |

## What S is

Theorem A(M) takes S(x) = J_D(ξ₁; x), the Stokes jump at a point ξ₁ of the path, for x = (A, ω/ω∞, B₃, C₃, …, B_M, C_M)
in a box X_c, and proves one simple zero there ([A_lemmas_M.md](A_lemmas_M.md) §6). Its zero set is {y⁺ ≡ y⁻}.
[A_simple_zero.md](A_simple_zero.md) §1 takes S(a) = f(u₁; a), the fast part of the jump at one small u₁. For M ≤ 7 it
is 𝔐(a)·J_D with 𝔐(a) invertible (lemma 6a): the same zero set, and the same Jacobian rank at a zero. For M = 9 there is
no lemma 6a, that step is not shown, and nothing here is said of J_D at a point ξ₁. The data of a program's centre are
the same M + 1 numbers (ten at M = 9). "Simple" means the real (M + 1) × (M + 1) Jacobian is nonsingular; by
A_simple_zero §6 that is DF(x*) injective on the program's series space.

## The conditions, by name

1. **H1**, Braaksma's theorem for the M-harmonic system ([A_stokes_link.md](A_stokes_link.md) §1.4), as in Theorem A(M).
2. **H1 for the doubled system** (A_simple_zero §2). Theorem A(M ≤ 7) does not need it. Without it a program's zero
   still has y⁺ ≡ y⁻ (item 1), but the Jacobian's nonsingularity is not proved.
3. **B3_borel Lemma B4.P** ([B3_borel.md](B3_borel.md) §7.2), *proved* given H1.
4. **The model.** The program's system is the model of A_lemmas_M §1: [A_cut_second.md](A_cut_second.md) §1 Lemma M
   (*proved*, reviewed; `nk_cut_second_model.py` exit 0, `--mutate=early --product=cY` exit 1) for the second
   program, A_all_truncation §11 and Lemma 0 for the first.
5. **Small u₁ and real data.** u₁ ≤ 1/(16K) and below the series' radius (A_simple_zero, Lemma C), and real data, so
   that Z⁻ is the conjugate of Z⁺ (A_simple_zero §1). Levinson's theorem is not needed: it serves the D3 reading of S
   only.
6. **The closing inequality** of each program (Z + C·r < 1) and its code; each ran once at each M. The second program is
   reviewed ([A_cut_second_review.md](A_cut_second_review.md); not its §12 and §13), and its table is rebuilt.

Nothing in the theorem at M = 9 is unconditional. Theorem A(M ≤ 7) is conditional on item 1 alone.

## No radius

A zero of F in the series-norm ball of radius r_max (3.3×10⁻¹⁰ to 1.1×10⁻⁹, the table below) is unique. A zero of S near
a* has a series that converges, but its norm at ρ is not bounded by anything the certificate gives: the formal series
Ŷ(a) is determined by a, and nothing here bounds ‖Ŷ(a) − Ŷ(a*)‖ for a near a*. So the ball does not turn into a box in
the data (A_cut_second §12). The review found that no such bound exists: the series of a datum moved by 10⁻⁶ has partial
norms that grow to 7×10⁷³ by power 120, and DS(a*) at M = 9 has condition number 2×10¹⁹ after scaling its rows and
columns ([A_every_M_review.md](A_every_M_review.md) §5). A_simple_zero §7 gives isolation through DS(a*) injective, with
no bound on D²S. The radius r_min is a different thing: the program's zero lies within r_min of its centre, and each
datum within r_min.

| M | r_min at 2⁻¹⁶⁰, block 130 | Z | r_max | r_min at 2⁻¹²⁸, block 60 (stored) |
|---|---|---|---|---|
| 1 | 3.2×10⁻⁴⁰ | 0.191 | 3.3×10⁻¹⁰ | 7.9×10⁻²⁶ |
| 3 | 1.1×10⁻⁴⁰ | 0.266 | 1.1×10⁻⁹ | 5.3×10⁻²⁰ |
| 5 | 1.3×10⁻⁴⁰ | 0.277 | 7.9×10⁻¹⁰ | 4.7×10⁻¹⁹ |
| 7 | 1.4×10⁻⁴⁰ | 0.281 | 7.5×10⁻¹⁰ | 2.0×10⁻¹⁸ |
| 9 | 1.5×10⁻⁴⁰ | 0.283 | 7.5×10⁻¹⁰ | 6.7×10⁻¹⁸ |

(`nk_cut_second_fine.csv`; the stored table is `nk_cut_second.csv`, rerun here to the same rows.) The stored r_min is
a floor of the grid 2⁻¹²⁸ at M ≥ 7, not of the block: the block residuals are 10⁻³⁸ and the weights of the sums reach
3×10⁶, and at block 100 and 130 on the same grid r_min stays at 7×10⁻³¹. `every_m_fine.py` moves a centre to 2⁻¹⁶⁰
and polishes it, with the program's text and sha256 unchanged. This is not the setting of the stored table.

## Identification with Theorem A(M), M = 1, 3, 5, 7 (`every_m_compare.py box`, `old`)

The new zero equals Theorem A(M)'s x* if its ball lies in X_c, since S has one zero there, and S(a*) = 0 by item 1.
The check is in chart coordinates, ball in ball arithmetic, outer and inner widths apart. Ratios are |x|/half-width:

| M | outer ratio | inner ratio (whole ball) | centre point alone | set |
|---|---|---|---|---|
| 1 | 0.117 | 0 | 0 | box ±10⁻⁹ |
| 3 | 1.5×10⁻¹⁵ | 3.2×10⁻²⁵ | 3.9×10⁻³² | first-order chart, 10⁻¹⁰ and 4×10⁻¹⁶ |
| 5 | 1.4×10⁻²² | 1.3×10⁻¹³ | 2.9×10⁻²² | X_c = p(X), 9×10⁻¹⁹ and 10⁻²⁶ |
| 7 | 1.4×10⁻²⁵ | 1.4×10⁻⁷ | 2.4×10⁻¹⁶ | X_c = p(X), 10⁻¹⁵ and 10⁻³⁰ to 10⁻³³ |

All four balls are inside (`box --require_inner`; without that flag the inner widths are enforced at M = 1 and 3
only). At the stored setting M = 5 and 7 are not: the ball of r_min = 2×10⁻¹⁸ is wider than the
inner widths (ratio 4.8×10⁸ and 2×10¹⁵), while the centre point alone is inside (1.4×10⁻¹², 1.4×10⁻⁶). At block 100 M =
7 still fails (ratio 893). `old` gives ALL INSIDE against the printed enclosures of A(M) at the fine setting. The first
program's ω/ω∞ is inside the same enclosures (margin 0.22 at M = 5, 0.34 at M = 7). So A_stokes_link Corollary 4(b)
applies at M = 1, 3, 5, 7: the program's zero is Theorem A(M)'s zero (item 1). **No such check exists at M = 9**:
Theorem A(9) has no box.

## M = 9

Both programs were rerun at M = 9 (dh610, one thread each, `nice -n 19`).

| program | command (from `solver/inner_conv`) | result | time, memory |
|---|---|---|---|
| second, stored setting | `nk_cut_second.py table --probe 3` (M = 1 to 9) | closes, r_min 6.7×10⁻¹⁸ at M = 9, rows equal the stored CSV | 67 s, 0.48 GB |
| second, fine | `every_m_fine.py cut2_J130/centre_M9.json … --S 160 --Jw 200` | closes, Z 0.283, r_min 1.5×10⁻⁴⁰ | 93 s, 1.4 GB |
| first | `nk_point.py START inf 60 9 --Jc=130 --Mc=9 --cut=9 --M2=9 --rho=41/1024 --goal=1e-20 --goal=1e-30 --dN=70` | closes, Z 0.724, r = 1.3×10⁻²² | 216 s, 0.10 GB |

**The command line of A_all_truncation §9.2 for 9 ≤ M < 35 (block M − 4, M2 = 2M + 2, goal 1e-20) does not close at
M = 9** (Z = 3503), and the stored row used another. The flags above are those of the stored log
(`I361-cutrev-sprite/tablelogs/M9.log`).

Δ = 2π/ω: second program 1.643894663426293851867156 ± 4.6×10⁻²⁵; first 1.643894663426293851867 ± 2.1×10⁻²². They
agree (|difference| 1.6×10⁻²², radii 2.1×10⁻²²; `every_m_compare_programs_m9.csv`).

**The selection rule's zero** is `hier.py`'s M = 9 solution: `newton_p3_320.json` of `I360-macm3/m9` (60 digits, a
Newton iterate, no enclosure) and `inner_stokes/data/zeros_by_M.csv` (doubles: ω/ω∞ 0.99999944435229691, A
2.7192041244383933). Against the ball of the second program at the stored setting (r_min 6.7×10⁻¹⁸, a loose bar), all
ten data agree: the largest difference is 2.7×10⁻²⁴ (A), then 1.3×10⁻²⁴ (ω), and B₃ to C₉ lie between 3×10⁻²⁹ and
7×10⁻²⁶; the doubles agree to 5.2×10⁻¹⁷ (A) and 1.2×10⁻¹⁷ (ω). The agreement of two zeros of S to 10⁻²⁴, without an
enclosure of the second, shows they are one zero numerically. It is *numerical evidence*, not a uniqueness statement (no
box at M = 9).

**A different zero must fail.** `--mutate=plant` puts the second solution at M = 9 (A 3.6686, ω/ω∞ 1.0990) in place of
the selection: exit 1. `--mutate=m7` (the M = 7 zero) exit 1; `shift` (ω + 10⁻⁹) and `sign` (B₃ → −B₃) exit 1.

## The controls of the M = 5 run (A_M2.md §5), and M = 9

A counterpart is the same kind of check on the new programs, not a repeat. Exit codes were read in this session.

| M = 5 control (A_M2 §5) | M = 9 on the new programs | exit |
|---|---|---|
| C² self-test (`lin2`, `psiR`, `remJ`) | no counterpart: no Lohner step and no second variation | |
| D2 (`d2check`; `fd`, `w0`, `chart`) | no counterpart: no D2, no start series | |
| Krawczyk C0 to C8 | the program's own Z + C·r < 1: `--mutate=wshift`, `ainv`, `drop`, `early`, `late` | 1 each; clean 0 |
| probe of the tail columns | `--probe 3` with `tabs`, `farj` | 1 each |
| independent assembly (`certify_M_recheck.py`) | the two programs share no code; `nk_cut_second_compare.py`; `--mutate shift` | 0; 1 |
| independent model | `nk_cut_second_model.py`; `--mutate=early --product=cY` | 0; 1 |
| first program | `trunc_cut_check.py START_9.npz`; `--mutate=leibniz`, `full` | 0; 1, 1 |
| planted truth M = 1, 3 | M = 1, 3, 5, 7 balls in A(M)'s sets; `old --mutate=shift, sign, swap, transcribe`; `box --require_inner --mutate=shift, sign, swap` (it refuses `transcribe`) | 0; 1 each |
| planted zero at M = 9 | `m9 --mutate=plant, m7, shift, sign`; `programs --mutate=shift` | 1 each |

`--mutate=beyond` of the first program was not run. The #360 comments naming the controls were not read.

## What is not given

1. A radius of isolation in the data at any M above 7. It needs a modulus of the series Y(a) in the series norm, or a
   box by the older route. So "the selection rule's zero" and a* are identified numerically only (to 2.7×10⁻²⁴).
2. Conditions 1 to 3 are theorems about the system that are used and not proved here.
3. A second program above M = 25: the runs at odd M from 27 to 133 are by the first program alone, once each.
