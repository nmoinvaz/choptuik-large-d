# Growing modes of echoing solutions 6 and 7 at D = ∞, counted on a test field (#1330)

**Verdict.** Solution 6 has 11 growing spherical modes and solution 7 has 13 (*numerical evidence*, float64). The
pattern 2n − 1 of solutions 1 to 5 holds for both.

**Gravitational waves grow on both.** The l = 2 tensor wave has the rate L − 4 for a spherical rate L
([A_all_modes_shift.md](../proof/A_all_modes_shift.md), section 3). Solution 6 has one growing pair, 0.3319 ± 5.3225i.
Solution 7 has two, 0.8439 ± 4.7806i and 0.2982 ± 5.3579i (*numerical evidence*). Every wave decays on solutions 1 to 5.
This is what section 3 of that note forecast for solution 6.

## Method

A spherical mode of rate L is a mode of a massless test field on the same solution with rate λ = L − 2, except L = 1, 2
(*proved* in [A_all_modes_shift.md](../proof/A_all_modes_shift.md), not reviewed). So the modes can be counted on a fixed
background, with no perturbed metric.

[mode_field.py](../solver/inner_conv/mode_field.py) writes the test field's equation in v = u/(u + a), straight from a
ladder state:

```
(λ + 2θ + iμω) χ = c Q,    (λ + 2θ + 1 + iμω) Q = 2c dχ/du,    d/du = (1 − v)²/a d/dv,    θ = v(1 − v) d/dv.
```

No change of center is needed, the series in v converge at fewer powers, and float64 is enough. The program for solutions
1 to 5 worked at u = 0 and needed double-double. The pencil has order (J + 1)(M + 1) and is block Hessenberg in the
powers, so det M(z) comes from one Hessenberg elimination.

- **List.** The eigenvalues of the dense matrix with Re λ > −2.1 and |Im λ| ≤ top·ω, each refined by Newton, at two
  radial scalings.
- **Count.** The winding number of det M around that rectangle, closed on the right beyond every eigenvalue, from 48 and
  from 96 pieces a side.
- **Copies.** The test field also has λ = −2, −1, 0 at Im λ = ±ω. These are no spherical modes. The rectangle holds them,
  and it holds twice any eigenvalue whose |Im λ| is within the margin of ω. So the list is longer than the count of
  spherical rates.

The states are `e25/n6.txt` and `e25/n7.txt` of raw folder I1326-law-mm5.

## Controls: solutions 1 to 5

CONTROLS

Each block's time and memory are in the raw folder's logs.

Every new check has a mutation that exits 1: `check --mutate=term`, `spectrum --mutate=q` and `shift`, `walk
--mutate=scale` and `drop`, `table --mutate=mode` and `count`. A walk from 4 pieces a side still counted right, so it is
no control.

## Solutions 6 and 7

| solution | blocks (J, M) | order | list and winding, 48 and 96 | growing modes | largest change of a growing rate |
|---|---|---|---|---|---|
| 6 | (90, 31), (110, 35) | 3996 at the larger | 21, 21, 21 | 11 | 7.2×10⁻⁹ |
| 7 | (100, 33), (110, 37) | 4218 at the larger | 23, 23, 23 | 13 | 1.9×10⁻⁸ |

The changes are differences between the two blocks, not bounds. The growing spherical rates L, at the larger block:

| solution 6 | solution 7 |
|---|---|
| 4.3318788 ± 5.3224787i | 4.8439374 ± 4.7806295i |
| 3.7788972 ± 4.3273590i | 4.2982089 ± 5.3578791i |
| 3.2238462 ± 3.2424763i | 3.7496318 ± 4.2797131i |
| 2.6711645 ± 2.1672216i | 3.1998385 ± 3.2103492i |
| 2.1017842 ± 1.0981503i | 2.6534581 ± 2.1485199i |
| 2 | 2.0881292 ± 1.0890695i |
|  | 2 |

- The fastest rate is 4.331878816 on solution 6 at (90, 31) and at (110, 35), and 4.843937403 on solution 7 at
  (100, 33) and at (110, 37). From solution 1 on, the fastest rises by 0.207, 0.551, 0.533, 0.524, 0.517, 0.512.
- The rates 0, 1 and 2 come out within 5.4×10⁻⁷ on solution 6 and 1.8×10⁻⁶ on solution 7.
- Solution 7 at top = 1.05 put a copy of the 4.298 pair 0.025 below the top side. Both lists then printed FAIL, though
  the walks counted 23 = 23. The runs above use `--top=1.08`.
- The theorem leaves out L = 1 and 2 (mod iω). The test field has λ = −1 and 0 there, and they are taken as the shift and
  the known mode of rate 2, as the controls bear out. The second program checks this on solution 6.

## Second program

## What is not shown

- The counts are float64 results at two sizes of the block. They are not certified.
- The shift theorem is *proved* but not reviewed. The count rests on it.
- Nothing here holds at finite D.
- That 2n − 1 holds for every n is a *conjecture*.

## Reproducing

From `solver/inner_conv`, with the states unpacked into `STATES` and a task folder `RAW` of the raw-data repository:

The table of rates, from the raw folder, with no solve:

```sh
python3 mode_field.py table ../../../choptuik-large-d-raw/I1330-mm5 --csv=data/mode_field.csv --check
```

Solution 6 again, one thread a process (`OPENBLAS_NUM_THREADS=1`); solution 7 likewise with its blocks and `--top=1.08`:

```sh
mkdir -p STATES
tar -xJf ../../../choptuik-large-d-raw/I1326-law-mm5/law_states.tar.xz -C STATES e25/n6.txt
python3 mode_field.py spectrum STATES/e25/n6.txt --J=110 --M=35 --out=OUT/s6 --procs=3
for p in 48 96; do
  python3 mode_field.py walk STATES/e25/n6.txt --list=OUT/s6/spectrum_J110_M35.json --out=OUT/s6 --pieces=$p --procs=3
done
```
