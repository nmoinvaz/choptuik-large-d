# A_all_box_numbers: where Lean's numbers for the four boxes come from (#1329, #361)

## The numbers

[`nk_box_numbers.py`](../solver/inner_conv/nk_box_numbers.py) writes `solver/inner_conv/data/nk_box_numbers{1..4}.json`
and `nk_box_extra.json`, which `lean/tools/gen_nk_box_numbers.py` reads (its docstring is the schema). No box is run
again: each node is `nk_box.py`'s own `Box.sample` without the columns of 1 − X′F′. Commands: the script's docstring.

- `own`, `R`, `tV`, `tF`, `high`, `wide`, `n`: copied from the run's `s<N>_<i>.npz`; all are upper bounds.
- `q`, `k`, `TE`, `tE`: not stored there; the floats the run's code forms again.
- `Z`, `R`: the ellipses and their bound B from the stored samples; their join gives `nk_box<n>.json`'s Z and R.
- `ydist`: the Y part of the distance of the certified centers of neighboring boxes at their shared end, rounded up.
- `rec_vs_box1`: the distance of the D = ∞ record's center from box 1's at e = 0, plus 2⁻⁵² |Y| for float64 rounding.

Controls: at every node of boxes 1 to 3 the ten norms, w0 and e equal the stored ones bit for bit; in boxes 1, 3 and 4,
which store X′, so do XA, R, tV, tF and B, and box 2's tF and tV follow from one |X′|. Box 4's samples were made on
Windows AMD64. On arm64 macOS its norms differ from them by at most 1.3e-15 at 10 of 55 nodes, and
[`nk_box_norms.py`](../solver/inner_conv/nk_box_norms.py) repeats them there; the json's `control` lists the nodes run.

`python3 lean/tools/gen_nk_box_numbers.py` takes q from qbRat, ε₁ from that q, τ scaled to that radius and c₀ with the
allowance dN 2⁻³⁰. Boxes 1 and 3 pass, and `lean/DSS/NKBoxNumbers.lean` holds them. It exits 1 on the X′F column of box
2 (2.40369e-12 against the stored R = 2.39e-12) and of box 4 (1.47374e-14 against 1.47e-14).
