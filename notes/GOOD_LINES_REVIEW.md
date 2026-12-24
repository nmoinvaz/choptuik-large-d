# GOOD_LINES_REVIEW: a review of GOOD_LINES.md (#1326)

A review of [GOOD_LINES.md](GOOD_LINES.md) at 23d3f80cf and of `hp/good_lines.py`. Written 2026-12-24 by Claude
(Anthropic) under Nathan Moinvaziri's direction. The reviewer did not write the note and is a Claude session like its
author. Status words as in [AGENTS.md](../AGENTS.md). The note and its program are unchanged; section 6 proposes diffs.

## Verdict

The statement is true (*proved*, by an argument written before the note's proof was read). The note's proof is right
apart from one unstated step, and its family is a smooth coordinate system with $`\partial x/\partial x_0 \gt 0`$
(*proved*), which the note does not claim. A second program finds the same lines (*numerical evidence*). A PASS of
`good_lines.py` covers only the lines it samples, inside the state's nodes, not the whole region.

## 1. The statement, proved directly

$`c \gt 0`$ is smooth, $`c(\theta,1)=1`$, and $`P_\lambda(x_0)`$ is the value at $`\theta = 2\pi`$ of
$`\omega x_\theta = x-\lambda c`$ from $`x_0`$. $`P_\lambda`$ rises strictly with $`x_0`$ and falls strictly with
$`\lambda`$. A ray that reaches $`x=0`$ counts as $`P_1 \lt x_0`$.

**Pointwise form.** A closed line with $`x-c \lt \omega x_\theta \lt x+c`$ passes through $`(0,x_0)`$,
$`0 \lt x_0 \lt 1`$, if and only if $`P_1(x_0) \lt x_0`$. Only if: the ingoing ray from that point stays below the line,
whose slope is larger wherever they meet, so after one period it is below $`x_0`$. If:
$`P_0(x_0) = x_0 e^{2\pi/\omega} \gt x_0`$, and for $`0 \lt \lambda \lt 1`$ the field points down at $`x=0`$ and up at
$`x=1`$, so an exit is never undone. One $`\lambda`$ in $`(0,1)`$ therefore closes the line.

$`P_1(x)-x`$ is negative near 0 and can change sign only at a closed ingoing ray. So there is no closed ray exactly
when every point lies on such a line. This needs neither filling nor non-crossing for "only if".

**Coordinates.** With no closed ray, $`\partial P_\lambda/\partial\lambda \lt 0`$ makes $`\lambda(x_0)`$ smooth on $`[0,1]`$,
with $`\lambda(0)=0`$ and $`\lambda(1)=1`$. The derivative $`y = \partial x/\partial x_0`$ solves

```math
\omega y_\theta = (1-\lambda c_x)\,y - \lambda'(x_0)\,c, \qquad y(0)=y(2\pi)=1 .
```

If $`\lambda' = 0`$, $`y`$ is an exponential. Otherwise all zeros of $`y`$ cross in the same direction, which a
periodic function cannot do. So $`y \gt 0`$, and $`(\theta,x_0) \to (\theta,x)`$ is a diffeomorphism of the strip.

**$`\lambda`$ is not monotone.** For $`c`$ independent of $`\theta`$ the lines are $`x`$ = const, $`\lambda = x/c(x)`$,
which need not rise. So $`\lambda`$ is not a coordinate, and lines may share it. It rises on the solved fields below.

**Half period, horizon.** $`c`$ has period $`\pi`$. The return map over $`2\pi`$ is that over $`\pi`$ applied twice,
with the same fixed points, so the lines have period $`\pi`$. $`P_1(1)=1`$ with slope
$`\exp((2\pi/\omega)(1-\langle c_x(\cdot,1)\rangle))`$, so no closed ray inside forces
$`\langle c_x(\cdot,1)\rangle \le 1`$.

## 2. The note's proof, line by line

| the note | finding |
|---|---|
| only if: maximum of the line label on the ray, then tangency | right; uses filling and non-crossing, which section 1 does not need |
| $`x=0`$ is fallen, $`x=1`$ risen; $`P_0 = e^\Delta x_0`$ | right for $`0 \lt \lambda \lt 1`$, with $`\Delta = 2\pi/\omega`$ |
| $`\lambda=1`$ falls because $`P_1-x_0`$ is continuous while the ray stays above 0 | one step unstated: the surviving starts form an interval $`(a,1)`$, and $`P_1 \to 0`$ at $`a`$, so the sign is negative there |
| one $`\lambda`$ per point, no crossing | right |
| $`\partial P_\lambda/\partial\lambda \lt 0`$ makes $`\lambda(x_0)`$ smooth | right; it does not give $`\partial x/\partial x_0 \gt 0`$ (section 1 does) |
| the two factors on a line; they vanish only at the horizon | right |
| the center, the horizon, the limit $`\lambda \to 1`$ | right |

## 3. `hp/good_lines.py`

1. **Highest mode.** `fine` pads the spectrum without halving mode $`M/2`$. On the second solution at D 7.5 (M 64) the
   refined $`c`$ misses its own data by 5.0×10⁻⁶, that mode's amplitude (halved: 4.4×10⁻¹⁶). No result depends on it.
2. **Range.** The $`P_1`$ test and the lines start only in $`[1.35\,\xi_0, 0.8\,\xi_{end}]`$, inside the state's end
   nodes: $`x_0`$ from 0.047 to 0.56 for that solution. A PASS says nothing near the center or the horizon.
3. **Cap.** $`\lambda`$ is bisected in $`[0,1]`$. With a closed ray inside, a line needing $`\lambda \gt 1`$ (here
   1.0009) comes out unclosed (miss 2.5×10⁻³). The FAIL is right; the printed `1.000` is the cap.
4. **Linear interpolation** of $`c`$ in $`x`$ is its error against the second program: a ten times finer grid lowers the
   difference about a hundredfold. It is far below the margins.
5. **Untested test.** No `--mutate` makes "none cross" fail. Curves leaving the data are dropped, and only the printed
   count shows it (all runs here kept 80).

The note's row "second solution, D 7.5, M 96" names no state file, and I found no such state in the raw data. The M 64
state of `I1326-dh370/scan`, converted to form A, gives 0.0568 and 0.2182 against the note's 0.0567 and 0.2183.

## 4. A second program: `hp/good_lines_col.py`

It solves for $`x`$ at $`2M+1`$ angles and $`\lambda`$ together by Newton, with a Fourier derivative and a cubic spline
in $`x`$. It shares with `good_lines.py` numpy, the field files (made by its `made` and `read`) and the tilt formula
$`X = \xi + 16 s^2 (1-s)^2 h`$, copied. Differences are the largest over 24 lines.

| field | least margin, $`x`$ = const | on the lines | $`\lambda`$ | difference in $`\lambda`$ | in $`x/x_0`$ | $`\lambda`$, fine grid |
|---|---|---|---|---|---|---|
| planted (exact answer) | −0.513 | 0.473 | 0.055 to 0.524 | 6.8×10⁻⁶ | 1.1×10⁻⁶ | 6.9×10⁻⁸ |
| made patch | −0.202 | 0.121 | 0.048 to 0.879 | 3.2×10⁻⁵ | 1.9×10⁻⁵ | 3.3×10⁻⁷ |
| second solution, D 7.5, M 64 | 0.057 | 0.218 | 0.126 to 0.782 | 1.6×10⁻⁶ | 2.1×10⁻⁶ | 1.5×10⁻⁸ |
| first solution, D 7.5, M 96 | 0.111 | 0.187 | 0.024 to 0.814 | 9.6×10⁻⁷ | 1.2×10⁻⁶ | not run |
| made, closed ray inside | −10.0 | −3.3 | up to 1.0009 | 9.2×10⁻⁴ | 4.2×10⁻³ | not run |

On the planted field its own errors are 1.5×10⁻¹⁰ in $`\lambda`$ and 9.6×10⁻¹¹ in $`x/x_0`$. The least
$`\partial x/\partial x_0`$ is 0.67 or more (0.21 on the closed-ray field). An ingoing ray integrated by scipy from six
starts falls exactly where $`\lambda \lt 1`$ (5 of 6 on the closed-ray field). Controls, each exit 1: `--mutate=half`
(field shifted by a half period), `sign` ($`\lambda`$ negated), `coarse` (9 angles).

## 5. Literature

- Gundlach and Martín-García, gr-qc/0306001, Sec. III.B (ar5iv text), after "CSS lines are timelike for $`A<0`$, null
  for $`A=0`$, and spacelike for $`A>0`$": "If the sign of $`A`$ changes with $`\tau`$ along a DSS line, the line can be
  moved (“straightened out”) until $`A`$ is either strictly positive, strictly negative or zero for all $`\tau`$. In the
  following we always assume that the spacetime is covered by one global coordinate patch with this property. This can
  always be done". This is the closest statement found: asserted without proof, with no criterion and no family.
- Martín-García and Gundlach, gr-qc/0304070, Sec. II: "We also make all SSHs into lines of constant $`x`$ where
  $`A=0`$", and in the 4D solution "the $`x`$ lines are at first timelike". A closed ingoing ray is an SSH in their
  sense.
- Minguzzi, *The boundary of the chronology violating set*, arXiv:1603.08190, Lemma 2.8: a class's future boundary "is
  closed, achronal, and generated by future lightlike rays"; the classes are credited to Carter. So the bounding of
  closed timelike curves by null rays is classical causality theory.
- Dirmeier, arXiv:1103.5960: on a conformally flat cylinder, whether the closed direction of the flat metric is
  timelike, lightlike or spacelike decides the step of the causal ladder.
- Wikipedia, *Taut foliation*: a Reeb component "would act like a 'dead-end' from which a transverse curve could never
  escape". Closed lines across the ingoing rays are closed transversals, and a closed ray is the obstruction.

Not read: S. E. Goodman, *Closed leaves in foliations of codimension one*, Comment. Math. Helv. 50 (1975) 383 (EuDML
record only). The mathematics is classical: return maps of a periodic first-order equation, the implicit function
theorem, closed transversals. The family $`\omega x_\theta = x - \lambda c`$ and the criterion for self-similar collapse
were not found in these sources, which is not a claim that they are new. The two Gundlach and Martín-García passages
belong in [LIT_REVIEW.md](LIT_REVIEW.md), which this review does not edit.

## 6. Proposed diffs

`hp/good_lines.py`: halve the highest mode, and let the ordering test fail (run on a copy: patch and second solution
PASS as before, `--mutate=cross` FAIL, exit 1):

```diff
-    fine = lambda a: irfft(np.pad(rfft(a, axis=1), ((0, 0), (0, N // 2 - M // 2))), N, axis=1) * N / M  # noqa: E731
+    half = np.r_[np.ones(M // 2), 0.5]
+    fine = lambda a: irfft(np.pad(rfft(a, axis=1) * half, ((0, 0), (0, N // 2 - M // 2))), N, axis=1) * N / M  # noqa: E731
@@
     P = run(x0, lam) if kw.get("mutate") != "straight" else np.repeat(x0[None], N // 2 + 1, 0)
+    if kw.get("mutate") == "cross":
+        P[:, [40, 41]] = P[:, [41, 40]]
```

`notes/GOOD_LINES.md`: end the proof with "$`\partial x/\partial x_0 \gt 0`$, and $`\lambda`$ need not be monotone in
$`x_0`$ (GOOD_LINES_REVIEW.md 1)". In Check, add that `good_lines.py` samples starts inside the state's nodes only, so
it says nothing near the center or the horizon, and name the state file.

## Reproduce

From `hp/`, with `$R` a clone of the raw-data repository; the number is the exit code of the line's last command.

    python3 good_lines_col.py planted /tmp/planted.npz && python3 good_lines.py check /tmp/planted.npz --lines=/tmp/planted_lines.npz   # 0
    python3 good_lines_col.py solve /tmp/planted.npz --exact --against=/tmp/planted_lines.npz           # 0; with --mutate=coarse: 1
    python3 good_lines.py made /tmp/patch.npz && python3 good_lines.py check /tmp/patch.npz --lines=/tmp/patch_lines.npz               # 0
    python3 good_lines_col.py solve /tmp/patch.npz --against=/tmp/patch_lines.npz             # 0; with --mutate=half or --mutate=sign: 1
    python3 good_lines.py made /tmp/closed.npz --closed && python3 good_lines.py check /tmp/closed.npz --lines=/tmp/closed_lines.npz   # 1
    python3 good_lines_col.py solve /tmp/closed.npz --against=/tmp/closed_lines.npz                                                    # 1
    python3 good_lines_col.py field $R/I1326-dh370/scan/full/lift/M64_knone_D7.5_d5/jump_s_D7.5000.npz /tmp/second.npz                 # 0
    python3 good_lines_col.py field $R/I1231-macm3e/states/lift1231e_D7.5000_M96.npz /tmp/first.npz                                    # 0
    python3 good_lines_col.py fine /tmp/patch.npz /tmp/patch_fine.npz                                   # 0; then check and solve as above
    python3 good_lines_col.py nyquist /tmp/second.npz                                                                                  # 1
