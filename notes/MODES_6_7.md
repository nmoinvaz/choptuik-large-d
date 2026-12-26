# Growing modes of echoing solutions 6 and 7 at D = ∞, counted on a test field (#1330)

**Verdict.** Solution 6 has 11 growing spherical modes and solution 7 has 13, besides the two shifts 0 and 1
(*numerical evidence*, float64). The pattern 2n − 1 of solutions 1 to 5 holds for both.

**Tensor-type gravitational waves grow on both.** The l = 2 wave has the rate L − 4 for a spherical rate L
([A_all_modes_shift.md](../proof/A_all_modes_shift.md), section 3). Solution 6 has one growing pair, 0.3319 ± 5.3225i.
Solution 7 has two, 0.8439 ± 4.7806i and 0.2982 ± 5.3579i (*numerical evidence*). Every such wave decays on solutions 1
to 5. Vector-type and scalar-type waves were not studied.

## Method

A spherical mode of rate L is a mode of a massless test field on the same solution with rate λ = L − 2, except L = 1
(*proved* in [A_all_modes_shift.md](../proof/A_all_modes_shift.md)). No metric is perturbed.

[mode_field.py](../solver/inner_conv/mode_field.py) writes the test field's equation in v = u/(u + a):

```
(λ + 2θ + iμω) χ = c Q,  (λ + 2θ + 1 + iμω) Q = 2c dχ/du,  d/du = (1 − v)²/a d/dv,  θ = v(1 − v) d/dv.
```

No change of center is needed, the series in v converge at fewer powers, and float64 is enough. The program for
solutions 1 to 5 worked at u = 0 and needed double-double. The pencil has order N = (J + 1)(M + 1) and is block
Hessenberg in the powers, so det M(z) comes from one Hessenberg elimination.

- **List.** The eigenvalues of the dense matrix, of size 2N, with Re λ ≥ −2.1 and |Im λ| ≤ top·ω, each refined by
  Newton, at two radial scalings.
- **Count.** The winding number of det M around that rectangle, closed on the right beyond every eigenvalue, from 48 and
  from 96 pieces a side.
- **Copies.** The test field also has λ = −2, −1, 0 at Im λ = ±ω, which are no spherical modes. The rectangle holds
  them, and it holds twice any eigenvalue whose |Im λ| is within the margin of ω. So the list is longer than the count
  of spherical rates.

The states of solutions 6 and 7 are `e25/n6.txt` and `e25/n7.txt` of raw folder I1326-law-mm5.

## Controls: solutions 1 to 5

Times and memory are of the larger block, on 2 processes. Each list matched its walks from 48 and from 96.

| solution | blocks (J, M) | N | growing modes | largest change | from the known rates | list | each walk | memory |
|---|---|---|---|---|---|---|---|---|
| 1 | (40, 21), (60, 31) | 1952 | 1 | 1.5×10⁻¹⁵ | 1.6×10⁻¹⁴ | 44 s | 20, 36 s | 0.9 GB |
| 2 | (50, 25), (60, 31) | 1952 | 3 | 8.4×10⁻¹⁵ | none on file | 47 s | 23, 35 s | 0.9 GB |
| 3 | (60, 29), (70, 31) | 2272 | 5 | 8.3×10⁻¹⁴ | 4.6×10⁻⁹ | 65 s | 34, 48 s | 1.2 GB |
| 4 | (70, 29), (80, 31) | 2592 | 7 | 2.1×10⁻¹¹ | 2.2×10⁻¹⁰ | 92 s | 59, 68 s | 1.6 GB |
| 5 | (80, 29), (90, 31) | 2912 | 9 | 2.0×10⁻⁹ | 1.9×10⁻⁸ | 135 s | 92, 89 s | 2.0 GB |

"Largest change" is that of a growing rate between the two blocks. Every new check has a mutation that exits 1: `check
--mutate=term`, `spectrum --mutate=q` and `shift`, `walk --mutate=scale` and `drop`, `table --mutate=mode` and `count`.

## Solutions 6 and 7

| solution | blocks (J, M) | N | list and winding, 48 and 96 | growing modes | largest change | list | each walk | memory |
|---|---|---|---|---|---|---|---|---|
| 6 | (90, 31), (110, 35) | 3996 | 21, 21, 21 | 11 | 7.2×10⁻⁹ | 338 s | 161, 169 s | 3.7 GB |
| 7 | (100, 33), (110, 37) | 4218 | 23, 23, 23 | 13 | 1.9×10⁻⁸ | 400 s | 275, 333 s | 4.1 GB |

Solution 6 ran on 3 processes and solution 7 on 2. The changes are differences between the two blocks, not bounds. The
growing spherical rates L, at the larger block:

- Solution 6: 4.3318788 ± 5.3224787i, 3.7788972 ± 4.3273590i, 3.2238462 ± 3.2424763i, 2.6711645 ± 2.1672216i,
  2.1017842 ± 1.0981503i and 2.
- Solution 7: 4.8439374 ± 4.7806295i, 4.2982089 ± 5.3578791i, 3.7496318 ± 4.2797131i, 3.1998385 ± 3.2103492i,
  2.6534581 ± 2.1485199i, 2.0881292 ± 1.0890695i and 2.
- The fastest rate is 4.331878816 on solution 6 at both blocks, and 4.843937403 on solution 7 at both. From solution 1
  on, the fastest rises by 0.207, 0.551, 0.533, 0.524, 0.517, 0.512.
- The rates 0, 1 and 2 come out within 5.4×10⁻⁷ on solution 6 and 1.8×10⁻⁶ on solution 7.
- Solution 7 at top = 1.05 put a copy of the 4.298 pair 0.025 below the top side. Both lists then printed FAIL, though
  the walks counted 23 = 23. The runs above use `--top=1.08`.
- The theorem leaves out L = 1. The test field has λ = −1 there, and it is taken as the shift of time, as the controls
  bear out. The second program counts it once on solution 6.

## Second program

[paper_review_phys_modes.py](../solver/newmath/paper_review_phys_modes.py) solves the spherical equations with the
perturbed metric, on its own solution 6. It shares no repository code with mode_field.py, and it does not use the shift
theorem. At (J, M) = (115, 21) it counts winding 13 on −0.1 < Re L < 20, so 11 growing, and lists the same 13 rates
(exit 0, 35 min, 1.6 GB). Its growing rates differ from those above by at most 1.3×10⁻⁴, its shifts by 7.2×10⁻⁴. Its
`--near` points were the rates above to two decimals. Without them it listed 6 of the 13.

## Review

[A_all_modes_shift_review2.md](../proof/A_all_modes_shift_review2.md) computed the test field's rates with a program of
its own ([mode_shift_review2.py](../solver/inner_conv/mode_shift_review2.py)), on the same stored states. It finds the
12 rows of solution 6 to 2.1×10⁻⁸ and the 14 of solution 7 to 2.4×10⁻⁷, and no other eigenvalue in the rectangle. In a
second radial variable solution 6's four fastest pairs come out to 8.4×10⁻⁵. There five more pairs appear that move with
the size of the matrix, so one size alone does not give a count.

## What is not shown

The counts are float64 results at two sizes of a truncated matrix, not certified, and nothing is shown for the infinite
operator. Solution 7 has no count from the spherical equations themselves. Nothing here holds at
finite D; 2n − 1 for every n is a *conjecture*.

## Reproducing

From `solver/inner_conv`, with a clone of the raw-data repository beside this one, one thread a process
(`OPENBLAS_NUM_THREADS=1`). The first command makes the table's check with no solve. The rest redo solution 6;
solution 7 is the same with its blocks and `--top=1.08`.

```sh
python3 mode_field.py table ../../../choptuik-large-d-raw/I1330-mm5 --csv=data/mode_field.csv --check
mkdir -p STATES
tar -xJf ../../../choptuik-large-d-raw/I1326-law-mm5/law_states.tar.xz -C STATES e25/n6.txt
python3 mode_field.py spectrum STATES/e25/n6.txt --J=110 --M=35 --out=OUT/s6 --procs=3
for p in 48 96; do
  python3 mode_field.py walk STATES/e25/n6.txt --list=OUT/s6/spectrum_J110_M35.json --out=OUT/s6 --pieces=$p --procs=3
done
```
