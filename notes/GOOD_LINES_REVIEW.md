# GOOD_LINES_REVIEW: a review of GOOD_LINES.md, and where an ingoing ray would close (#1326)

A review of [GOOD_LINES.md](GOOD_LINES.md) at 23d3f80cf and of `hp/good_lines.py`, written 2026-12-24 by Claude
(Anthropic) under Nathan Moinvaziri's direction. The reviewer did not write the note and is a Claude session like its
author. Status words as in [AGENTS.md](../AGENTS.md). The changes of section 7 have since been made.

## Verdict

- The statement is true (*proved*, before the note's proof was read). The note's proof is right apart from one unstated
  step. Its family is a smooth coordinate system, $`\partial x/\partial x_0 \gt 0`$ (*proved*), which the note does not
  claim. A second program finds the same lines. A PASS of `good_lines.py` covers only the lines it samples.
- No state read has a closed ingoing ray, and no form that passes a test on hidden points sends either solution to one
  above D = 3 (*numerical evidence*). For the first solution the states reach D 3.0088. For the second they stop at D 7,
  and a straight line in 1/(D−2), which fails that test on the first solution, puts a closed ray at D 3.55 to 3.75.

## 1. The statement, proved directly

$`c \gt 0`$ is smooth, $`c(\theta,1)=1`$, and $`P_\lambda(x_0)`$ is $`x`$ at $`\theta = 2\pi`$ for
$`\omega x_\theta = x-\lambda c`$ from $`x_0`$, rising with $`x_0`$ and falling with $`\lambda`$.

**Pointwise form.** A closed line with $`x-c \lt \omega x_\theta \lt x+c`$ passes through $`(0,x_0)`$,
$`0 \lt x_0 \lt 1`$, if and only if $`P_1(x_0) \lt x_0`$. Only if: the ingoing ray from that point stays below the line,
whose slope is larger wherever they meet. If: $`P_0(x_0) = x_0 e^{2\pi/\omega} \gt x_0`$, and for
$`0 \lt \lambda \lt 1`$ the field points down at $`x=0`$ and up at $`x=1`$, so an exit is never undone. One $`\lambda`$
in $`(0,1)`$ therefore closes the line. $`P_1(x)-x`$ is negative near 0 and changes sign only at a closed ingoing ray,
so there is no closed ray exactly when every point lies on such a line.

**Coordinates.** With no closed ray, $`\partial P_\lambda/\partial\lambda \lt 0`$ makes $`\lambda(x_0)`$ smooth,
with $`\lambda(0)=0`$, $`\lambda(1)=1`$. The derivative $`y = \partial x/\partial x_0`$ solves
$`\omega y_\theta = (1-\lambda c_x)\,y - \lambda'(x_0)\,c`$ with $`y(0)=y(2\pi)=1`$. If $`\lambda' = 0`$, $`y`$ is an
exponential. Otherwise all zeros of $`y`$ cross in the same direction, which a periodic function cannot do. So
$`y \gt 0`$: a diffeomorphism of the strip. $`\lambda`$ need not rise (for $`c`$ of $`x`$ alone it is $`x/c`$).

**Half period, horizon.** $`c`$ has period $`\pi`$ and the return map over $`2\pi`$ is that over $`\pi`$ twice, so the
lines have period $`\pi`$. $`P_1(1)=1`$ with slope $`\exp((2\pi/\omega)(1-\langle c_x(\cdot,1)\rangle))`$, so no closed
ray inside forces $`\langle c_x(\cdot,1)\rangle \le 1`$.

## 2. The note's proof, line by line

Every step is right (sides, one $`\lambda`$ per point, no crossing, smoothness, the factors on a line, center, horizon).
Two remarks. (a) "Only if" uses filling and non-crossing, which section 1 does not need. (b) At $`\lambda=1`$ one step
is unstated: the surviving starts form an interval $`(a,1)`$ with $`P_1 \to 0`$ at $`a`$, so $`P_1-x_0 \lt 0`$ there.

## 3. `hp/good_lines.py`

1. `fine` pads the spectrum without halving mode $`M/2`$: on the second solution at D 7.5 (M 64) the refined $`c`$
   misses its own data by 5.0×10⁻⁶ (halved: 4.4×10⁻¹⁶). No result depends on it.
2. The lines start only in $`[1.35\,\xi_0, 0.8\,\xi_{end}]`$: $`x_0`$ from 0.047 to 0.56 for that solution.
3. No `--mutate` makes "none cross" fail, and curves leaving the data are dropped.

The note's "second solution, D 7.5, M 96" names no state. The M 64 one of `I1326-dh370/scan`, converted to form A, gives
0.0568 and 0.2182 against the note's 0.0567 and 0.2183.

## 4. A second program: `hp/good_lines_col.py`

It solves for $`x`$ at $`2M+1`$ angles and $`\lambda`$ together by Newton, with a Fourier derivative and a cubic spline
in $`x`$. It shares with `good_lines.py` numpy, its field files and its tilt formula. Differences over 24 lines:

| field | least margin, $`x`$ = const | on the lines | $`\lambda`$ | difference in $`\lambda`$ | in $`x/x_0`$ | $`\lambda`$, fine grid |
|---|---|---|---|---|---|---|
| planted (exact answer) | −0.513 | 0.473 | 0.055 to 0.524 | 6.8×10⁻⁶ | 1.1×10⁻⁶ | 6.9×10⁻⁸ |
| made patch | −0.202 | 0.121 | 0.048 to 0.879 | 3.2×10⁻⁵ | 1.9×10⁻⁵ | 3.3×10⁻⁷ |
| second solution, D 7.5, M 64 | 0.057 | 0.218 | 0.126 to 0.782 | 1.6×10⁻⁶ | 2.1×10⁻⁶ | 1.5×10⁻⁸ |
| first solution, D 7.5, M 96 | 0.111 | 0.187 | 0.024 to 0.814 | 9.6×10⁻⁷ | 1.2×10⁻⁶ | not run |
| made, closed ray inside | −10.0 | −3.3 | up to 1.0009 | 9.2×10⁻⁴ | 4.2×10⁻³ | not run |

Own errors on the planted field: 1.5×10⁻¹⁰ in $`\lambda`$. The differences are `good_lines.py`'s linear interpolation in
$`x`$. Least $`\partial x/\partial x_0`$: 0.67 (0.21, closed ray). Controls, exit 1: `--mutate=half`, `sign`, `coarse`.

## 5. Literature

- Gundlach and Martín-García, gr-qc/0306001, III.B (ar5iv): "If the sign of $`A`$ changes with $`\tau`$ along a DSS
  line, the line can be moved (“straightened out”) until $`A`$ is either strictly positive, strictly negative or zero
  for all $`\tau`$. [...] This can always be done". The closest statement found: no proof, criterion or family.
- Martín-García and Gundlach, gr-qc/0304070, II: "We also make all SSHs into lines of constant $`x`$ where $`A=0`$".
- Minguzzi, arXiv:1603.08190, Lemma 2.8: a chronology class's future boundary "is closed, achronal, and generated by
  future lightlike rays". Dirmeier, arXiv:1103.5960, treats closed causal curves on a conformally flat cylinder.
  Wikipedia, *Taut foliation*: a Reeb component is "like a 'dead-end' from which a transverse curve could never escape".

The mathematics is classical (return maps, implicit function theorem, closed transversals). The family and criterion for
self-similar collapse were not found in these sources, which is not a claim that they are new. Not read: Goodman,
Comment. Math. Helv. 50 (1975) 383. The relativity passages belong in [LIT_REVIEW.md](LIT_REVIEW.md), not edited here.

## 6. Where an ingoing ray would close

$`P_1`$ is now over one period $`\pi`$ of $`c`$. $`P_1/x_0 \to 1`$ at the horizon, so its supremum says nothing. The
measure is the drop $`\ln[x_0(1-P_1)/((1-x_0)P_1)]`$, least over $`x_0`$ and eight phases: a ray closes iff it is
$`\le 0`$. At the horizon $`(1-P_1)/(1-x_0) \to e^{\pi\kappa/\omega}`$ ("ratio"),
$`\kappa = 1-(D-3)\langle a_h^2-1\rangle`$. The drop is least there in every state. `hp/ingoing_ray.py` (made fields:
$`P_1`$ off by 3.5×10⁻¹⁴) writes `hp/data/ingoing_ray.csv`; "max" is the largest $`P_1/x_0`$, at $`x_0 = 0.999`$.

| D, first | κ | drop | ratio | max | D, second | κ | drop | ratio | max |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.934 | 0.815 | 2.259 | 0.99874 | 80 | 0.863 | 0.735 | 2.085 | 0.99891 |
| 30.07 | 0.826 | 0.812 | 2.252 | 0.99875 | 44 | 0.783 | 0.732 | 2.079 | 0.99892 |
| 10 | 0.680 | 0.857 | 2.357 | 0.99864 | 36 | 0.751 | 0.732 | 2.080 | 0.99892 |
| 6 | 0.627 | 0.943 | 2.568 | 0.99843 | 12 | 0.544 | 0.789 | 2.202 | 0.99880 |
| 4 | 0.614 | 1.058 | 2.879 | 0.99812 | 10 | 0.507 | 0.819 | 2.267 | 0.99873 |
| 3.5 | 0.625 | 1.070 | 2.915 | 0.99809 | 8 | 0.462 | 0.870 | 2.387 | 0.99861 |
| 3.2 | 0.649 | 1.005 | 2.731 | 0.99827 | 7.5 | 0.449 | 0.890 | 2.434 | 0.99857 |
| 3.05 | 0.688 | 0.854 | 2.350 | 0.99865 | 7 | 0.435 | 0.913 | 2.492 | 0.99851 |
| 3.02 | 0.708 | 0.780 | 2.181 | 0.99882 | | | | | |
| 3.0088 | 0.721 | 0.738 | 2.092 | 0.99891 | | | | | |

Errors, as largest changes: 4.2×10⁻¹¹ in the drop over $`x_0 \le 0.9`$ (fewer nodes, more points and steps); 3.9×10⁻⁸ at
the horizon between truncations M. No D 40 state was read. The second solution at D 6.75 and 6.375 (M 48) is left out:
$`c`$ from neighboring nodes differs by 1.0×10⁻⁴ and 2.8×10⁻⁴, above a bar set after the first such states were read.

**Toward D = 3.** Each form is fitted to a solution's five lowest D, with all five and with each left out
(`hp/data/plot_ingoing_ray.py`, figure `hp/data/ingoing_ray.svg`). The test fits the first solution at D 7 to 30 and
compares κ at D 3.2 to 4; its bar, 0.2, was chosen after the numbers were seen. Ranges are spreads, not error bounds.

| form | test miss | κ at D 3, first | drop at D 3, first | κ at D 3, second | drop at D 3, second |
|---|---|---|---|---|---|
| linear in D | 0.060 | 0.715 to 0.727 | 0.717 to 0.755 | 0.342 to 0.357 | 0.983 to 1.028 |
| quadratic in D | 0.067 | 0.728 to 0.735 | 0.700 to 0.713 | 0.296 to 0.310 | 1.114 to 1.201 |
| linear in ln(D−2) | 0.176 | 0.716 to 0.727 | 0.716 to 0.752 | 0.179 to 0.187 | 1.172 to 1.228 |
| quadratic in ln(D−2) | 0.089 | 0.728 to 0.735 | 0.699 to 0.712 | 0.237 to 0.244 | 1.570 to 1.638 |
| linear in 1/(D−2), fails | 0.835 | 0.717 to 0.728 | 0.715 to 0.749 | −0.493 to −0.347 | 1.892 to 1.920 |

The first solution's $`\kappa`$ rises again toward D = 3: $`\langle a_h^2-1\rangle`$ grows to 31.5 at D 3.0088, and
$`(D-3)\langle a_h^2-1\rangle`$ stays near 0.28. The second's $`\kappa`$ falls all the way down to D 7, and its drop
rises only because $`\Delta`$ grows. So the second solution is weakly decided; states below D 7 would decide more.

## 7. Proposed diffs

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

`notes/GOOD_LINES.md`: end the proof with "$`\partial x/\partial x_0 \gt 0`$; $`\lambda`$ need not be monotone
(GOOD_LINES_REVIEW.md 1)". In Check, name the state file and say that only starts inside its nodes are sampled.

## Reproduce

Part 1: `good_lines_col.py`'s docstring. Section 6, from `hp/`, with the clone in `../../choptuik-large-d-raw`
(`git clone https://github.com/nmoinvaz/choptuik-large-d-raw`):

    python3 ingoing_ray.py planted                          # 0; with --mutate=k or --mutate=sign: 1
    python3 ingoing_ray.py table ../../choptuik-large-d-raw # 0; `state` with --mutate=node, kappa or slope: 1
    python3 data/plot_ingoing_ray.py                        # 0; with --mutate=low or --mutate=line: 1
