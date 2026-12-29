# Growing modes of echoing solutions 6 to 11 at D = ∞, counted on a test field (#1330)

**Verdict.** Solutions 6 to 11 have 11, 13, 15, 17, 19 and 21 growing spherical modes, besides the two shifts 0 and 1
(*numerical evidence*, float64). So solution n has 2n − 1 of them for every n from 1 to 11.

**Tensor-type gravitational waves grow from solution 6 on.** A wave of angular number l has the rate L − 2 − l for a
spherical rate L ([A_all_modes_shift.md](../proof/A_all_modes_shift.md), section 3). Below is the number of growing
waves, a conjugate pair counting as two, with the fastest rate in brackets (*numerical evidence*). Every such wave
decays on solutions 1 to 5. Vector-type and scalar-type waves were not studied.

| solution | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|
| fastest spherical rate L | 4.331879 | 4.843937 | 5.351770 | 5.856136 | 6.357586 |
| l = 2 | 2 (0.332) | 4 (0.844) | 6 (1.352) | 8 (1.856) | 10 (2.358) |
| l = 3 | 0 | 0 | 2 (0.352) | 4 (0.856) | 6 (1.358) |
| l = 4 | 0 | 0 | 0 | 0 | 2 (0.358) |

## Method

A spherical mode of rate L is a mode of a massless test field on the same solution with rate λ = L − 2, except L = 1
(*proved* in [A_all_modes_shift.md](../proof/A_all_modes_shift.md)). No metric is perturbed.
[mode_field.py](../solver/inner_conv/mode_field.py) writes its equation in v = u/(u + a), with d/du = (1 − v)²/a d/dv
and θ = v(1 − v) d/dv: (λ + 2θ + iμω) χ = c Q and (λ + 2θ + 1 + iμω) Q = 2c dχ/du. No change of center is needed, the
series converge at fewer powers, and float64 is enough, where the program for solutions 1 to 5 needed double-double.

The pencil has order N = (J + 1)(M + 1) and is block Hessenberg in the powers. The list is the eigenvalues of the dense
matrix (size 2N) with Re λ ≥ −2.1 and |Im λ| ≤ top·ω, refined by Newton at two radial scalings. The count is the winding
number of det M around that rectangle, closed beyond every eigenvalue on the right, from 48 and from 96 pieces a side.
The test field also has λ = −2, −1, 0 at Im λ = ±ω, which are no spherical modes of dφ (the one at 0 is the constant
shift of φ, [WINDING_MODES.md](WINDING_MODES.md) 3.1), and any eigenvalue within the margin of ω is held twice. So the
list is longer than the count of spherical rates.

## States

Paths are in the raw-data repository, `newton/nodes` of `I1326-ninth-mm5` for 8 and 9 and `nodes10` of `I1326-s10-win2`
for 10. Each state's ω gives the known period. Solutions 6 and 7 are `e25/n6.txt` and `e25/n7.txt` of
`I1326-law-mm5/law_states.tar.xz`.

| solution | state | second state (another a or J) |
|---|---|---|
| 8 | `s8h/s8_Dinf_M49_J170_a0.0205.txt` | `s8h/s8_Dinf_M49_J170_a0.0225.txt` |
| 9 | `s9n0/s9_Dinf_M57_J170_a0.028.txt` | `s9a/s9_Dinf_M41_J130_a0.028.txt` |
| 10 | `s10_Dinf_M57_J250_a0.0171022.txt` | `s10_Dinf_M49_J210_a0.0177863.txt` |

## Counts

Solutions 1 to 5 are the controls. "Change" is that of a growing rate between the two blocks. "Against" is the distance
from the known rates (1, 3 to 5) or from a second state at the larger block (8 to 10). Neither is a bound.

| solution | blocks (J, M) | N | list, 48, 96 | growing | change | against | list | each walk | memory |
|---|---|---|---|---|---|---|---|---|---|
| 1 | (40, 21), (60, 31) | 1952 | 9, 9, 9 | 1 | 1.5×10⁻¹⁵ | 1.6×10⁻¹⁴ | 44 s | 20, 36 s | 0.9 GB |
| 2 | (50, 25), (60, 31) | 1952 | 11, 11, 11 | 3 | 8.4×10⁻¹⁵ | | 47 s | 23, 35 s | 0.9 GB |
| 3 | (60, 29), (70, 31) | 2272 | 13, 13, 13 | 5 | 8.3×10⁻¹⁴ | 4.6×10⁻⁹ | 65 s | 34, 48 s | 1.2 GB |
| 4 | (70, 29), (80, 31) | 2592 | 15, 15, 15 | 7 | 2.1×10⁻¹¹ | 2.2×10⁻¹⁰ | 92 s | 59, 68 s | 1.6 GB |
| 5 | (80, 29), (90, 31) | 2912 | 17, 17, 17 | 9 | 2.0×10⁻⁹ | 1.9×10⁻⁸ | 135 s | 92, 89 s | 2.0 GB |
| 6 | (90, 31), (110, 35) | 3996 | 21, 21, 21 | 11 | 7.2×10⁻⁹ | | 338 s | 161, 169 s | 3.7 GB |
| 7 | (100, 33), (110, 37) | 4218 | 23, 23, 23 | 13 | 1.9×10⁻⁸ | | 400 s | 275, 333 s | 4.1 GB |
| 8 | (100, 35), (110, 39) | 4440 | 23, 23, 23 | 15 | 3.7×10⁻⁸ | 2.1×10⁻¹⁰ | 458 s | 256, 320 s | 4.6 GB |
| 9 | (110, 37), (120, 41) | 5082 | 27, 27, 27 | 17 | 7.1×10⁻⁸ | 2.5×10⁻⁸ | 673 s | 402, 601 s | 6.0 GB |
| 10 | (120, 43), (130, 45) | 6026 | 29, 29, 29 | 19 | 1.7×10⁻⁸ | 1.4×10⁻⁸ | 1550 s | 1068, 1243 s | 8.4 GB |
| 11 | (130, 47), (140, 51) | 7332 | 31, 31, 31 | 21 | 1.1×10⁻⁵ | 1.5×10⁻⁵ | 1227 s | 1255, 1340 s | |

Times and memory are of the larger block, on 2 processes (3 for solution 6). Solution 11 ran on
another machine with one program (raw folder `I1326-modes11-macm3`), and its rates were forecast
([CONNECTION_LAWS.md](CONNECTION_LAWS.md) 8). The rates are in
[mode_field.csv](../solver/inner_conv/data/mode_field.csv). Every new check has a `--mutate` that exits 1.

- From solution 1 on, the fastest rate rises by 0.207, 0.551, 0.533, 0.524, 0.517, 0.512, 0.508, 0.504, 0.501.
- At the larger block the rates 0, 1 and 2 come out within 5.4×10⁻⁷, 1.8×10⁻⁶, 6.8×10⁻⁸, 4.8×10⁻⁷ and 5.3×10⁻⁶ on
  solutions 6 to 10.
- Solutions 7 and 9 use `--top=1.08`: at 1.05 solution 7 had a copy of a pair 0.025 below the top side.
- The theorem leaves out L = 1. The test field has λ = −1 there, and it is taken as the shift of time, as the controls
  bear out. The second program counts it once on solution 6.

## Second program

[paper_review_phys_modes.py](../solver/newmath/paper_review_phys_modes.py) (its rows for solutions 6 and 7:
[paper_review_phys_modes_6_7.csv](../solver/newmath/paper_review_phys_modes_6_7.csv)) solves the spherical equations
with the perturbed metric, on its own solutions 6 and 7. It shares no repository code with mode_field.py, and it does
not use the shift theorem.

- Solution 6 at (J, M) = (115, 21): winding 13 on −0.1 < Re L < 20, so 11 growing, and the same 13 rates in its list
  (exit 0, 35 min, 1.6 GB). The growing rates differ from those above by at most 1.3×10⁻⁴, the shifts by 7.2×10⁻⁴. Its
  `--near` search points were the rates above to two decimals. Without them it listed 6 of the 13.
- Solution 7 at (130, 25): winding 15 on the same strip, so 13 growing (64 min, 2.5 GB). There is no independent list:
  searches from grids over the rectangle had printed no rate when the task ended. The run that counted searched near 0,
  1 and 2 only, so it exits 1 on its list-equals-winding line.
- That count's field stopped at a solve step of 8×10⁻²², short of the 10⁻³² target. A rerun at M = 41 reached
  2×10⁻³³, with a period within 9.6×10⁻¹⁴ of the ladder's. The count was not redone on it.

## Review

[A_all_modes_shift_review2.md](../proof/A_all_modes_shift_review2.md) computed the test field's rates with a program of
its own ([mode_shift_review2.py](../solver/inner_conv/mode_shift_review2.py)), on the same stored states. It finds the
12 rows of solution 6 to 2.1×10⁻⁸ and the 14 of solution 7 to 2.4×10⁻⁷, and no other eigenvalue in the rectangle. In a
second radial variable solution 6's four fastest pairs come out to 8.4×10⁻⁵. There five more pairs appear that move with
the size of the matrix, so one size alone does not give a count.

The same program then took solutions 8, 9 and 10, in the states' own radial variable, on the states of the table above:

| solution | J, M | eigenvalues with Re L > 0.2 | in no row of the table | growing | largest distance |
|---|---|---|---|---|---|
| 8 | (100, 35), (110, 39) | 18, 18 | 0, 0 | 15 | 3.1×10⁻⁷ |
| 9 | (110, 37), (120, 41) | 20, 20 | 0, 0 | 17 | 1.5×10⁻⁵ |
| 10 | (120, 43), (130, 45) | 22, 22 | 0, 0 | 19 | 5.6×10⁻⁶ |

Eigenvalues are taken mod 2iω. The two programs share the states and the shift theorem, and no code. The numbers are in
[mode_shift_recount.csv](../solver/inner_conv/data/mode_shift_recount.csv), the lists in raw `I1330-surface-modes8`
(choptuik-large-d-raw2). The equation for Q without its +1 (`--mutate=q`) exits 1 on solution 8.

## What is not shown

The counts are float64 results at two sizes of a truncated matrix, not certified, and nothing is shown for the infinite
operator. For solutions 8 to 10 both programs use the shift theorem and the same states. Solution 7's count from the
spherical equations has one size and no list. Nothing here holds at finite D; 2n − 1 for every n is a *conjecture*.

## Reproducing

From `solver/inner_conv`, one thread a process (`OPENBLAS_NUM_THREADS=1`), with the raw-data repository cloned beside
this one. The first command checks the table with no solve. The rest redo solution 8, and the others likewise.

```sh
python3 mode_field.py table ../../../choptuik-large-d-raw/I1330-mm5 --csv=data/mode_field.csv --check
mkdir -p STATES
git -C ../../../choptuik-large-d-raw show \
  origin/main:I1326-ninth-mm5/newton/nodes/s8h/s8_Dinf_M49_J170_a0.0205.txt > STATES/s8.txt
python3 mode_field.py spectrum STATES/s8.txt --J=110 --M=39 --out=OUT/s8 --procs=2
for p in 48 96; do
  python3 mode_field.py walk STATES/s8.txt --list=OUT/s8/spectrum_J110_M39.json --out=OUT/s8 --pieces=$p --procs=2
done
```
