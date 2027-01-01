# flow_cascade: a run of the flow from a stored discretely self-similar solution plus modes, in double-double

A copy of [flow_period](../flow_period/README.md) with three more commands. Results and what they show: [notes/CASCADE_DD.md](../../../notes/CASCADE_DD.md).
The tuning and the readouts are `../cascade_dd.py`.

| command | what it does |
|---|---|
| `polish IN OUT [tol= it= refine=]` | Newton's method for the state on the frozen steps of `IN.fr`, to a tolerance below `solve`'s; stops at the rounding floor |
| `modes IN OUT` | the half-period map with the sign of the return, as f64 hi then lo, little endian |
| `run IN vec=F coef=c0,.. smax= [refine= out= lvec= theta= nmin= trace=1 mutate=sign]` | the field from piece 0 plus the sum of coef·vec, on the frozen steps, to s = smax; with `lvec` it stops at the first half period where the first mode amplitude passes `theta` and prints every amplitude |

`run` writes `OUT.rec`, `OUT.dev` and `OUT.states` and prints `END outcome s clock steps n min_f x refined_pieces n`. `mutate=sign` turns
the horizon test around and must end every run at its first step.

## Build

```
cd solver/newmath/flow_cascade && cargo build --release
```
