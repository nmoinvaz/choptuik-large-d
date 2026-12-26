# Growing modes of echoing solutions 6 to 10 at D = ∞, counted on a test field (#1330)

**Verdict.** Solutions 6 to 10 have 11, 13, 15, 17 and 19 growing spherical modes, besides the two shifts 0 and 1
(*numerical evidence*, float64). So solution n has 2n − 1 of them for every n from 1 to 10.

**Tensor-type gravitational waves grow from solution 6 on.** A wave of angular number l has the rate L − 2 − l for a
spherical rate L ([A_all_modes_shift.md](../proof/A_all_modes_shift.md), section 3). Below is the number of growing
waves, a conjugate pair counting as two, with the fastest rate in brackets (*numerical evidence*).

| solution | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|
| fastest spherical rate L | 4.331879 | 4.843937 | 5.351770 | 5.856136 | 6.357586 |
| l = 2 | 2 (0.332) | 4 (0.844) | 6 (1.352) | 8 (1.856) | 10 (2.358) |
| l = 3 | 0 | 0 | 2 (0.352) | 4 (0.856) | 6 (1.358) |
| l = 4 | 0 | 0 | 0 | 0 | 2 (0.358) |

Every such wave decays on solutions 1 to 5. Vector-type and scalar-type waves were not studied.

## Method

A spherical mode of rate L is a mode of a massless test field on the same solution with rate λ = L − 2, except L = 1, 2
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

## States

Paths are in the raw-data repository. Each ω gives the known period of its solution.

| solution | state | second state (another a or J) |
|---|---|---|
| 6, 7 | `e25/n6.txt`, `e25/n7.txt` of `I1326-law-mm5/law_states.tar.xz` | none |
| 8 | `I1326-ninth-mm5/newton/nodes/s8h/s8_Dinf_M49_J170_a0.0205.txt` | the same folder's `a0.0225` |
| 9 | `I1326-ninth-mm5/newton/nodes/s9n0/s9_Dinf_M57_J170_a0.028.txt` | `nodes/s9a/s9_Dinf_M41_J130_a0.028.txt` |
| 10 | `I1326-s10-win2/nodes10/s10_Dinf_M57_J250_a0.0171022.txt` | `s10_Dinf_M49_J210_a0.0177863.txt` there |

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
--mutate=term`, `spectrum --mutate=q` and `shift`, `walk --mutate=scale` and `drop`, `table --mutate=mode`, `count` and
`state2`.

## Solutions 6 to 10

| solution | blocks (J, M) | N | list, 48, 96 | growing | largest change | second state | list | each walk | memory |
|---|---|---|---|---|---|---|---|---|---|
| 6 | (90, 31), (110, 35) | 3996 | 21, 21, 21 | 11 | 7.2×10⁻⁹ | | 338 s | 161, 169 s | 3.7 GB |
| 7 | (100, 33), (110, 37) | 4218 | 23, 23, 23 | 13 | 1.9×10⁻⁸ | | 400 s | 275, 333 s | 4.1 GB |
| 8 | (100, 35), (110, 39) | 4440 | 23, 23, 23 | 15 | 3.7×10⁻⁸ | 2.1×10⁻¹⁰ | 458 s | 256, 320 s | 4.6 GB |
| 9 | (110, 37), (120, 41) | 5082 | 27, 27, 27 | 17 | 7.1×10⁻⁸ | 2.5×10⁻⁸ | 673 s | 402, 601 s | 6.0 GB |
| 10 | (120, 43), (130, 45) | 6026 | 29, 29, 29 | 19 | 1.7×10⁻⁸ | 1.4×10⁻⁸ | 1550 s | 1068, 1243 s | 8.4 GB |

The changes are differences between two blocks, or between two states at the larger block. They are not bounds. Solution
6 ran on 3 processes and the others on 2. The rates are in [mode_field.csv](../solver/inner_conv/data/mode_field.csv).

- From solution 1 on, the fastest rate rises by 0.207, 0.551, 0.533, 0.524, 0.517, 0.512, 0.508, 0.504, 0.501.
- At the larger block the rates 0, 1 and 2 come out within 5.4×10⁻⁷, 1.8×10⁻⁶, 6.8×10⁻⁸, 4.8×10⁻⁷ and 5.3×10⁻⁶ on
  solutions 6 to 10.
- At top = 1.05 solution 7 had a copy of a pair 0.025 below the top side. Both lists then printed FAIL, though the walks
  counted 23 = 23. Solutions 7 and 9 use `--top=1.08`.
- The theorem leaves out L = 1 and 2 (mod iω). The test field has λ = −1 and 0 there, and they are taken as the shift
  and the known mode of rate 2, as the controls bear out. The second program counts each once on solution 6.

## Second program

[paper_review_phys_modes.py](../solver/newmath/paper_review_phys_modes.py) solves the spherical equations with the
perturbed metric, on its own solution 6. It shares no repository code with mode_field.py, and it does not use the shift
theorem. At (J, M) = (115, 21) it counts winding 13 on −0.1 < Re L < 20, so 11 growing, and lists the same 13 rates
(exit 0, 35 min, 1.6 GB). Its growing rates differ from those above by at most 1.3×10⁻⁴, its shifts by 7.2×10⁻⁴. Its
`--near` points were the rates above to two decimals. Without them it listed 6 of the 13.

## What is not shown

The counts are float64 results at two sizes of the block, not certified, and not reviewed. They rest on the shift
theorem, whose proof has not been read by a second person. Solutions 7 to 10 have no second program. Nothing here holds
at finite D; 2n − 1 for every n is a *conjecture*.

## Reproducing

From `solver/inner_conv`, with a clone of the raw-data repository beside this one, one thread a process
(`OPENBLAS_NUM_THREADS=1`). The first command makes the table's check with no solve. The rest redo solution 8; 6, 7, 9
and 10 are the same with their states, blocks and top.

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
