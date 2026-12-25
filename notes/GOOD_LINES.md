# Lines on which form A can be integrated inside the light cone (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).
[GOOD_LINES_REVIEW.md](GOOD_LINES_REVIEW.md) reviews the statement and the program: it proves the statement on its own
and finds the same lines with a second program.

Form A's $`p`$ equation has the factor $`x(x-c)`$ in front of $`p_x`$. It vanishes where a line of constant $`x`$ is
tangent to an ingoing radial ray, $`dx/d\tau = x-c`$ ([LOW_D_CONTINUE.md](LOW_D_CONTINUE.md)). The first solution meets
this at D 3.0431, the second near D 5.4 (extrapolated). This note says which other lines work, and when there are any.

## Statement (*proved*)

Let $`c(\theta,x) \gt 0`$ be smooth for $`0 \le x \le 1`$, with period $`2\pi`$ in $`\theta = \omega\tau`$ and
$`c(\theta,1) = 1`$. Call a line $`x(\theta)`$ good if it closes after one period and

```math
x-c \;\lt\; \omega\,x_\theta \;\lt\; x+c \qquad (1)
```

on all of it. The region $`0 \lt x \lt 1`$ is filled by good lines that do not cross if and only if no ingoing ray
inside it closes after one period. The lines can then be taken as the closed solutions of

```math
\omega\,x_\theta = x-\lambda\,c(\theta,x), \qquad 0 \lt \lambda \lt 1,\quad \lambda \text{ constant on each line.} \qquad (2)
```

*Proof.* (Only if.) Let an ingoing ray $`X`$ close. The label of the lines, restricted to $`X`$, has a maximum, since
$`X`$ is compact. There the line is tangent to $`X`$, so $`\omega x_\theta = \omega X_\theta = x-c`$, against (1).

(If.) Follow (2) from $`x_0`$ for one period and call the end point $`P_\lambda(x_0)`$. A line that reaches $`x = 0`$
counts as fallen, since its slope there is $`-\lambda c/\omega \lt 0`$ for $`\lambda \gt 0`$. One that reaches
$`x = 1`$ counts as risen, since its slope there is $`(1-\lambda)/\omega \gt 0`$ for $`\lambda \lt 1`$. Neither can come
back. $`P_\lambda(x_0)`$ falls strictly as $`\lambda`$ rises, because $`c \gt 0`$.

- $`P_0(x_0) = e^{\Delta}x_0 \gt x_0`$.
- $`\lambda = 1`$ is an ingoing ray. It stays below $`x = 1`$, which is itself a ray. For small $`x_0`$ it falls. By
  assumption $`P_1(x_0) \ne x_0`$ on $`(0,1)`$, and $`P_1(x_0)-x_0`$ is continuous as long as the ray stays above 0, so
  $`P_1(x_0) \lt x_0`$ for every $`x_0`$ whose ray does. The others have $`P_1`$ at 0 and count as fallen. The starts
  that survive form an interval $`(a,1)`$, with $`P_1 \to 0`$ at $`a`$, so the sign there is the same.

So exactly one $`\lambda`$ in $`(0,1)`$ closes the line through $`x_0`$. The same holds from any point of the region, so
every point lies on one such line. Two of them do not cross: with one $`\lambda`$ they would be the same solution of
(2). With $`\lambda_1 \lt \lambda_2`$ the first has the larger slope at every crossing, so it can cross only upward,
while two closed lines cross an even number of times. $`\partial P_\lambda/\partial\lambda \lt 0`$ makes
$`\lambda(x_0)`$ smooth, and $`\partial x/\partial x_0 \gt 0`$ along each line, so the lines are smooth coordinates.
$`\lambda`$ need not rise with $`x_0`$ (GOOD_LINES_REVIEW.md, section 1). ∎

On (2) the two factors of form A become

```math
x-c-\omega x_\theta = -(1-\lambda)\,c, \qquad x+c-\omega x_\theta = (1+\lambda)\,c ,
```

so they vanish only at the horizon, where $`\lambda = 1`$. A closed ingoing ray inside it would be a second null surface
invariant under the self-similarity. LOW_D_CONTINUE.md expected this from an average over $`\theta`$ (*inferred*).

## Check (*numerical evidence*)

`hp/good_lines.py` finds the lines by bisection in $`\lambda`$ and tests (1), the closing and the order on them. It
starts them only between the state's nodes ($`x_0`$ from 0.047 to 0.56 at D 7.5), so a PASS says nothing nearer the
center or the horizon.

| field | least $`(c-x+\omega x_\theta)/c`$, $`x`$ = const | on the lines (2) | result |
|---|---|---|---|
| second solution, D 7.5, M 64, from `I1326-dh370/scan` | 0.0568 | 0.2182 | PASS |
| made field, $`c \lt x`$ on a patch | −0.2024 | 0.1209 | PASS |
| the same with `--mutate=straight` | −0.2024 | −0.2019 | FAIL, as it should |
| made field with a closed ingoing ray inside (`--closed`) | −10.0 | −3.3 | FAIL, as it should |

From `hp/`:

    python3 good_lines.py made /tmp/patch.npz && python3 good_lines.py check /tmp/patch.npz                  exit 0
    python3 good_lines.py check /tmp/patch.npz --mutate=straight        (or --mutate=cross)                  exit 1
    python3 good_lines.py made /tmp/closed.npz --closed && python3 good_lines.py check /tmp/closed.npz       exit 1
    python3 good_lines.py read STATE.npz FIELD.npz && python3 good_lines.py check FIELD.npz                  needs hp's kernel

## What it is for

The solver's tilt $`x = \xi+h(\theta)\beta(\xi)`$ (`hp/tilt_span.py`) is one shape for all lines of a segment. On the
second solution it is estimated to run out of room near D 4. The lines (2) have the most natural room, one $`\lambda`$
each, and exist down to the D where an ingoing ray closes. The solver does not use them yet. No state read has such a
ray, and the first solution shows no sign of one down to D = 3. The second is decided weakly, since its states stop at D
7 (*numerical evidence*, GOOD_LINES_REVIEW.md, section 6).
