# Solution 6 at the center, and the reversals against the exact one (#1326)

Written by Claude under Nathan Moinvaziri's direction.

At the center, T is the proper time left, $`F = \sqrt2\,d\phi/d\ln T`$ is the rate of the field, and beside each
reversal F has a singularity at complex time $`\ln T = u_0 \pm i\delta`$ ([CENTER_POLE.md](CENTER_POLE.md)). On the
past light cone of the singularity, $`g = \sqrt2\,d\phi/d\ln r`$ and $`\tau = -\ln r`$, with r the areal radius. The
exact reversal is $`dg/d\tau = (1-g^2)(\sqrt{D-1}+g)`$ ([REVERSAL_FORMULA.md](REVERSAL_FORMULA.md)).

![The rate of g against g on the light cone at D = 3.5, 4, 5 and 6, solutions 1 to 6, with the exact curve](../solver/newmath/reversal_panels.svg)

![How far each solution's reversal is from the exact one, against the dimension](../solver/newmath/reversal_departure.svg)

**Verdict.** All of it is *numerical evidence*.

1. **Solution 6 has the residue 1/√(D − 1).** At D = 4, 4.5, 5, 6 and 7 the finest grid's residue is within 7.3×10⁻⁴
   of it, and within 7×10⁻⁵ from D = 4.5 up.
2. **Its number K = δ√(F₊F₋) is that of the other solutions.** It is within 0.33 % of each of solutions 2 to 5 at the
   same D.
3. **Its reversal on the light cone has the exact area at D = 4.** The area is within 6.7×10⁻⁶ of 2 arcoth √3.
4. **The higher the solution, the closer its reversal is to the exact one.** This holds at every D from 3.2 to 8, for
   all 45 pairs that are next to each other among the solutions solved there.
5. **The higher solutions here are 4 and up.** Solutions 1 and 2 are nowhere within 6 % of the exact reversal, and
   solution 3 passes 1 % at 27 of its 44 states.

A sentence for a paper: *At the solved states from D = 3.35 to 5.5, solutions 4, 5 and 6 reverse along the exact
solution to within 0.6 % of its largest rate, with no fitted number, and to within 3.7 % up to D = 8.*

## 1. Reading a flow state

Solution 6 exists only as states of the flow program ([FLOW_PERIOD.md](FLOW_PERIOD.md)). `center_pole_sixth.py` takes
F at the center from `flow_period.center` and gives it to the two readings of `center_pole.py`. It runs the program's
`track` at `rtol=1e-15`: at the default 1e-12 the harmonics past Kδ = 16 are noise.

The intended known case, solution 5 at D = 4, is in one program only: the other one has no state of solution 5 below
D = 6. The known cases are four others.

| solution, D | grids | δ against the other program, of itself | residue less the other program's |
|---|---|---|---|
| 3, 4 | 2, 3 | 1.8×10⁻⁵, 4×10⁻⁶ | +2.0×10⁻³, −9.6×10⁻⁴ |
| 4, 4 | 1, 2 | 1.2×10⁻⁵, 2.2×10⁻⁵ | +1.2×10⁻², +2.6×10⁻³ |
| 5, 6.25 | 2, 3 | 4×10⁻⁷, 8×10⁻⁷ | +1.9×10⁻⁵, +3.3×10⁻⁵ |
| 5, 7 | 2, 3 | 6×10⁻⁷, 7×10⁻⁷ | +4.1×10⁻⁵, +6.6×10⁻⁵ |

The residue at D = 4 is limited by the flow grid. The harmonics of F on each grid, against those of the other
program's state, differ by these amounts of themselves:

| solution, grid | Kδ = 4 | 8 | 12 | 16 | 20 |
|---|---|---|---|---|---|
| 3, 2 | 4.8×10⁻⁶ | 1.2×10⁻⁵ | 4.2×10⁻⁵ | 3.6×10⁻⁴ | 2.2×10⁻³ |
| 3, 3 | 4.8×10⁻⁶ | 9.7×10⁻⁶ | 1.3×10⁻⁵ | 1.5×10⁻⁵ | 1.2×10⁻⁴ |
| 4, 1 | 2.4×10⁻⁵ | 1.7×10⁻⁴ | 2.1×10⁻³ | 1.2×10⁻² | 5.6×10⁻² |
| 4, 2 | 2.1×10⁻⁵ | 4.7×10⁻⁵ | 8.0×10⁻⁵ | 3.8×10⁻⁴ | 2.4×10⁻³ |

So a residue from a flow state at D = 4 is good to about 10⁻³ on the finest grid, and δ to about 10⁻⁵.

## 2. Solution 6

The finest grid at each D. The ± is the change of the value between two orders of the cut's expansion, or a tenth of
the fit's formal error if that is larger. It is not a bound. "Area" is the integral of 1 − g² over half a period on
the light cone, less 2 arcoth √(D − 1).

| D | grid | δ | residue × √(D − 1) | K√(D − 1) | area |
|---|---|---|---|---|---|
| 4 | 3 | 0.163278 ± 1×10⁻⁶ | 0.99874 ± 5×10⁻⁴ | 1.14985 | −6.7×10⁻⁶ |
| 4.5 | 3 | 0.208697 ± 8×10⁻⁷ | 0.99992 ± 6×10⁻⁴ | 1.18713 | +3.2×10⁻⁵ |
| 5 | 3 | 0.238164 ± 8×10⁻⁷ | 0.99989 ± 4×10⁻⁴ | 1.21454 | −1.1×10⁻⁴ |
| 6 | 2 | 0.270746 ± 2×10⁻⁶ | 0.99996 ± 6×10⁻⁴ | 1.25361 | +1.6×10⁻³ |
| 7 | 2 | 0.284047 ± 2×10⁻⁶ | 0.99985 ± 5×10⁻⁴ | 1.28129 | +9.4×10⁻³ |

The area leaves 2 arcoth √(D − 1) as D grows, as in the other solutions. The values at D = 4 and 5 agree with
[F1426](../FINDINGS.md#f1426).

Solution 5 below D = 6 is read the same way: residue × √(D − 1) = 0.99928 at D = 4 and 0.99942 at D = 4.5.
[center_pole_sixth.csv](../solver/newmath/center_pole_sixth.csv) has every row.

## 3. The departure from the exact reversal

The departure of a state is the largest |dg/dτ − (1 − g²)(√(D − 1) + g)| on its rising reversal, each at the state's
own g, as a share of the largest exact rate. Nothing is aligned or fitted. [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md)
section 3 gives the same difference, not as a share, at D = 3.5, 4, 5 and 6; here it is at every solved D.

| solution | states | D | largest | over 1 % | over 3 % | over 10 % |
|---|---|---|---|---|---|---|
| 1 | 12 | 3.3 to 8 | 65.9 % at D 3.3 | all | all | all |
| 2 | 14 | 3.2975 to 7 | 11.8 % at D 7 | all | all | D 7 |
| 3 | 44 | 3.2 to 7.9 | 5.4 % at D 7.9 | 27: D ≤ 3.45 and D ≥ 4.4 | 6, from D 6.4 | none |
| 4 | 31 | 3.35 to 8 | 3.6 % at D 8 | 4, from D 6 | D 8 | none |
| 5 | 25 | 4 to 8 | 2.5 % at D 8 | 8, from D 6.5 | none | none |
| 6 | 6 | 4 to 8 | 1.7 % at D 8 | D 8 | none | none |

Between solved states, solution 4 passes 1 % between D 5.5 and 6, solution 5 between 6.42 and 6.5, and solution 6
between 7 and 8. Solution 4 passes 3 % between D 7 and 8.

What would make the claim false, and what is not covered:

- **Solutions 1 to 3.** "One exact reversal" does not describe 1 and 2, and describes 3 to a few percent only.
- **Growth with D.** From D = 5.3 up the departure of solutions 3 to 6 grows with D. Nothing here is past D = 8.
- **Low D.** From D = 3.2 to 3.35 no solution above 3 is solved, and solution 3 is 1.1 to 1.3 % off there.
- **The limit.** That the departure goes to zero with the solution number is not shown.

The states come from three places, named per row in
[reversal_departure.csv](../solver/newmath/reversal_departure.csv): the other program's states (`rt`), hp's cone
samples in `cone_data.csv` (`polar`), and flow states (`flow`). The table takes them in that order where a D has two.
Solution 1 at D = 3.5 is read from its M = 32 state. The M = 96 state stored for the light-ring page fails
`quiet_interval.py`'s clock check by 6×10⁻⁹.

The flow program's `track` does not print φ on the light cone.
[center_pole_sixth_cone.patch](../solver/newmath/center_pole_sixth_cone.patch) adds it as a fifth column, on a copy of
the crate.

## 4. Checks

| check | exit | decisive line |
|---|---|---|
| `center_pole_sixth.py known` | 0 | δ at the four known cases |
| `known --mutate=clock` | 1 | no reading |
| `center_pole_sixth.py residue` | 1 | D = 4 misses by up to 1.2×10⁻² (section 1) |
| `residue --mutate=clock` | 1 | no reading |
| `center_pole_sixth.py tails` | 0 | every grid to 10⁻⁴ at Kδ = 4, finer grids closer at 16 and 20 |
| `tails --mutate=clock` | 1 | harmonics off by 1.0 |
| `center_pole_sixth.py score` | 0 | residue, K and area of solution 6 |
| `score --mutate=dim`, `s_n`, `k` | 1 | the residue, the area, K each fail |
| `reversal_panels.py states` | 0 | g² from φ and from the metric differ by 1.1×10⁻¹¹ on 34 flow states |
| `states --mutate=dim` | 1 | 0.21 |
| `reversal_panels.py check` | 0 | 11 misses of `reversal_speed.csv` within 4.9×10⁻⁵, 17 states of both programs within 0.001 % |
| `check --mutate=shift`, `swap` | 1 | both fail |
| `reversal_panels.py plot --check` | 0 | both graphs match the CSV files |
| `plot --check --mutate=stale` | 1 | both out of date |

The known cases test the reader against a second program. The flow states and the other program's states share the
equations and no code. The `rt` and `polar` rows are read with the modules of `reversal.py`.

## 5. Reproduce

From the repository's root, with `requirements.txt` installed and `OPENBLAS_NUM_THREADS=1`.

```sh
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
cargo build --release --manifest-path solver/newmath/flow_period/Cargo.toml

mkdir -p /tmp/sixth
git -C ../choptuik-large-d-raw2 archive origin/main I1326-flow-low-mm5/sol I1326-flow-mm5/sol I1326-flow6-mm5/sol \
    I1326-growthdd/states I1326-quiet-mm5/s4_D4_M192.rts | tar -x -C /tmp/sixth
git -C ../choptuik-large-d-raw archive origin/main I1326-lowd-mm5/rt/rtwalk/s3/nodes128/4.rts | tar -x -C /tmp/sixth
python3 solver/newmath/center_pole_sixth.py read /tmp/sixth
python3 solver/newmath/center_pole_sixth.py known /tmp/sixth
python3 solver/newmath/center_pole_sixth.py residue /tmp/sixth      # exit 1
python3 solver/newmath/center_pole_sixth.py tails /tmp/sixth
python3 solver/newmath/center_pole_sixth.py score

mkdir -p /tmp/flowcone/solver/newmath
cp -R solver/newmath/flow_period /tmp/flowcone/solver/newmath/
(cd /tmp/flowcone && git apply "$OLDPWD"/solver/newmath/center_pole_sixth_cone.patch)
cargo build --release --manifest-path /tmp/flowcone/solver/newmath/flow_period/Cargo.toml
python3 solver/newmath/reversal_panels.py states ../choptuik-large-d-raw ../choptuik-large-d-raw2 \
    /tmp/flowcone/solver/newmath/flow_period/target/release/flow_period
python3 solver/newmath/reversal_panels.py check
python3 solver/newmath/reversal_panels.py table
python3 solver/newmath/reversal_panels.py plot --check
```

The raw-data commits read here are c88f06e8e (raw) and e9c09059b (raw2). The logs of these runs are in raw2's folder
`I1326-pole6-m3`, at commit 88f968a6.
